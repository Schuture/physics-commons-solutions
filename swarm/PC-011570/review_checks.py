"""Recompute the small controls for §§3.1–3.2 using the production projector.

Run with --write to refresh data/review_checks.json. By default compare to
the shipped data without changing them. All calculations use the original
(unweighted) compatibility S. No glass configurations are needed.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import scipy.linalg as la

import benchmark_synthetic as bench
import decomp_methods as dm

DATA = Path(__file__).resolve().parent / "data" / "review_checks.json"
CUTS = (1.5, 2.0, 3.0)
SEEDS = range(5)


def _solve(S, M, dim):
    """Compare SVD against the generalized problem with one node pinned.

    Pinning picks one representative modulo translations for *both*
    quadratic forms. Only the unpinned, orthonormal harmonic eigenvectors
    enter the spectral weights.
    """
    ev, E = la.eigh(M)
    assert abs(ev[:dim]).max() < 1e-10 and ev[dim] > 1e-10
    ev, E = ev[dim:], E[:, dim:]
    a = dm.bond_space_weights_dense(S, ev, E, lam_cuts=CUTS, return_bases=True)
    G = (S.T @ S).toarray()
    lam, Y = la.eigh(G[dim:, dim:], M[dim:, dim:])
    np.testing.assert_allclose(lam[::-1], a["lams"], atol=2e-10, rtol=2e-10)
    np.testing.assert_allclose(np.median(lam), a["lam_ph"], atol=1e-11, rtol=0)
    for k in CUTS:
        keep = lam > k * np.median(lam)
        rank = a["M_Q"][k]
        assert rank == int(keep.sum())
        for key in ("w_A_d", "w_A_v"):
            np.testing.assert_allclose(a[key][k].sum(), rank, atol=1e-9, rtol=0)
        # b is proportional to S y. Reconstruct its raw dipole from the
        # independent generalized solve and compare the projector diagonal.
        if rank:
            X = G[:, dim:] @ Y[:, keep]
            Q, _ = la.qr(X, mode="economic")
            raw = np.sum((Q.T @ E)**2, axis=0)
        else:
            raw = np.zeros(len(ev))
        np.testing.assert_allclose(raw, a["w_A_d"][k], atol=2e-9, rtol=0)
    return np.sqrt(ev), E, a, lam, G, Y


def host(sigma, seed):
    pos, _, _, S, stiffness, M0 = bench.build_triangular_network(16, 16, sigma, seed)
    w, _, a, lam, _, _ = _solve(S, M0.toarray(), 2)
    assert len(lam) == 510
    assert lam[0] >= 1 / stiffness.max() - 1e-10
    assert lam[-1] <= 1 / stiffness.min() + 1e-10
    grid = np.linspace(0.05, 1.65, 161)
    measurements = {}
    for k in CUTS:
        row = {"rank": a["M_Q"][k]}
        for which in ("d", "v"):
            weights = a["w_A_" + which][k]
            m = bench.metrics_vs_truth(w, np.zeros_like(w), weights, grid,
                                       0.055, len(pos), 0.20, 1.25)
            row["integral_" + which] = m["int_est"]
            # Optional check without smoothing. Do not mix conventions.
            row["direct_" + which] = float(weights[(w >= 0.2) & (w <= 1.25)].sum() / len(pos))
        measurements[str(k)] = row
    return {"seed": seed, "sigma_k": sigma, "N": len(pos), "d": 2,
            "n_positive": len(lam), "k_min_sample": float(stiffness.min()),
            "lambda_bound": 1 / (1 - sigma), "lambda_med": a["lam_ph"],
            "lambda_max": float(a["lams"][0]),
            "lambda_max_over_med": float(a["lams"][0] / a["lam_ph"]),
            "cuts": measurements}


def uniform_plant(dim):
    # Full host-to-plant coupling with unit stiffness. Use two small boxes.
    seed = 1
    if dim == 2:
        pos, box, pairs, S, _, M0 = bench.build_triangular_network(16, 16, 0., seed)
        plant, nd = bench.plant_quadrupole_defects_2d, 9
    else:
        pos, box, pairs, S, _, M0 = bench.build_fcc_network(4, 0., seed)
        plant, nd = bench.plant_quadrupole_defects_3d, 4
    M, D, _ = plant(pos, box, pairs, M0, nd, 1., seed=seed + 101)
    w, E, a, lam, G, Y = _solve(S, M, dim)
    np.testing.assert_allclose(D.T @ D, np.eye(nd), atol=1e-11)
    Pdiff = M - G
    np.testing.assert_allclose(Pdiff, D @ (D.T @ Pdiff @ D) @ D.T, atol=1e-11)
    distinct = np.abs(lam - 1.) > 1e-8
    assert distinct.sum() == nd  # specific fixtures only
    # Independent check on each raw direction for all positive non-unit lambda,
    # including any below the usual selection threshold.
    B = S[:, dim:] @ Y[:, distinct]
    X = S.T @ B
    X /= np.linalg.norm(X, axis=0)
    leak = np.linalg.norm(X - D @ (D.T @ X), axis=0)
    assert leak.max() < 1e-9
    Q, _ = la.qr(X, mode="economic")
    truth = np.sum((D.T @ E)**2, axis=0)
    recovered = np.sum((Q.T @ E)**2, axis=0)
    np.testing.assert_allclose(recovered, truth, atol=1e-9, rtol=0)
    return {"dim": dim, "N": len(pos), "N_d": nd, "seed": seed,
            "sigma_k": 0., "gamma_h": 1., "positive_nonunit": int(distinct.sum()),
            "max_relative_raw_residual": float(leak.max()),
            "max_abs_weight_error_all_nonunit": float(np.max(abs(recovered - truth))),
            "lambda_nonunit": lam[distinct].tolist(),
            "rank_by_cut": {str(k): a["M_Q"][k] for k in CUTS}}


def resonance():
    """Check both signed branches directly, with labels e_+ and e_- fixed."""
    rows = []
    for t in (-.5, -.25, -.1, -.02, .02, .1, .25, .5):
        for L in (100., 1000., 10000.):
            M = np.array([[1., t], [t, 1.]])
            S = np.diag([1., np.sqrt(L)])
            _, b = la.eigh(S @ la.solve(M, S.T))
            x = S.T @ b[:, -1]
            E = np.array([[1., 1.], [1., -1.]]) / np.sqrt(2.)  # plus, minus
            num = (E.T @ (x / la.norm(x)))**2
            mu = (1 + L + np.sqrt((L - 1)**2 + 4*L*t*t)) / 2
            a = t / (mu - 1)
            exact = 0.5 + np.array([-1., 1.]) * a / (1 + a*a)
            np.testing.assert_allclose(num, exact, atol=2e-15, rtol=0)
            coeff = L * (num[1] - .5) / t
            assert abs(coeff - 1) < 1.1/L
            rows.append({"t": t, "Lambda": int(L), "w_plus": float(num[0]),
                         "w_minus": float(num[1]), "scaled_correction": float(coeff)})
    return rows


def compare(actual, expected, key=""):
    """Allow eigensolver roundoff in the saved real-valued diagnostics."""
    if isinstance(actual, dict):
        assert actual.keys() == expected.keys(), key
        for k in actual:
            compare(actual[k], expected[k], key + "/" + k)
    elif isinstance(actual, list):
        assert len(actual) == len(expected), key
        for j, x in enumerate(actual):
            compare(x, expected[j], key + "/" + str(j))
    elif isinstance(actual, float):
        np.testing.assert_allclose(actual, expected, rtol=1e-9, atol=1e-10, err_msg=key)
    else:
        assert actual == expected, key


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the small control data")
    args = parser.parse_args()
    hosts = []
    for sigma in (.35, .50, .70):
        group = [host(sigma, seed) for seed in SEEDS]
        hosts.extend(group)
        for k in CUTS:
            rows = [h["cuts"][str(k)] for h in group]
            integrals = [r["integral_d"] for r in rows]
            print(f"sigma={sigma:.2f} kappa={k:.1f} ranks={[r['rank'] for r in rows]} "
                  f"I_d=[{min(integrals):.6f}, {max(integrals):.6f}]")
    plants = [uniform_plant(d) for d in (2, 3)]
    for p in plants:
        print(f"{p['dim']}D unit host N={p['N']}, nonunit={p['positive_nonunit']}, "
              f"max relative residual={p['max_relative_raw_residual']:.2e}")
    out = {"hosts": hosts, "uniform_plants": plants, "resonance": resonance()}
    if args.write:
        DATA.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
        print("Wrote", DATA.name)
    else:
        compare(out, json.loads(DATA.read_text()))
        print("Small numerical controls match the saved values.")


if __name__ == "__main__":
    main()
