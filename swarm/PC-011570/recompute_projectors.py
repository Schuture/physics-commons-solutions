"""Rebuild the ten synthetic projector tests with an independent eigensolver.

Only the original SVD summaries and comparison methods are read from the
benchmark JSON. Model parameters, seeds and matrices come from the builders.
All harmonic modes, target and projector weights, ranks, PR, overlap traces
and additivity residuals are recomputed. Use benchmark_synthetic.py for a
full rerun including acoustic and pseudoharmonic comparisons.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import scipy.linalg as la

import benchmark_synthetic as bench
import decomp_methods as dm

DATA = Path(__file__).resolve().parent / "data"
CUTS = (1.5, 2., 3., 5., 8.)
COLUMNS = ["omega", "true", "A_d_15", "A_d_2", "A_v_2", "PR"]


def calculate(args):
    dim, _, sigma, nd, gamma, seed, _, name = args
    pos, _, _, S, M, F = bench.build_case(*args[:6])
    n = len(pos)
    ev, E = la.eigh(M)
    assert abs(ev[:dim]).max() < 1.e-10 < ev[dim]
    w = np.sqrt(ev[dim:])
    E = E[:, dim:]
    np.testing.assert_allclose(F.T @ F, np.eye(nd), atol=1.e-11)
    weights = {"omega": w, "true": np.clip(np.sum((F.T @ E)**2, axis=0), 0, 1),
               "PR": dm.participation_ratios(E, dim)}
    np.testing.assert_allclose(weights["true"].sum(), nd, atol=1.e-9, rtol=0)

    # Fix one node in both forms to select a representative modulo translations.
    # For Y.T M Y = I, the unit bond eigenvector is S Y / sqrt(lambda).
    # G Y spans the same raw subspace, and M^(1/2) Y is the right singular vector.
    G = (S.T @ S).toarray()
    lam, Y = la.eigh(G[dim:, dim:], M[dim:, dim:])
    assert lam[0] > 1.e-10
    median = float(np.median(lam))
    ranks, overlap = {}, {}
    for k in CUTS:
        keep = lam > k * median
        rank = ranks[str(k)] = int(keep.sum())
        if rank:
            Q, _ = la.qr(G[:, dim:] @ Y[:, keep], mode="economic")
            ov = Q.T @ E
            v = (Y[:, keep].T @ E[dim:]) * w[None, :]
            np.testing.assert_allclose(v @ v.T, np.eye(rank), atol=1.e-9, rtol=0)
            overlap[str(k)] = float(np.sum((F.T @ Q)**2))
            raw = np.sum(ov**2, axis=0)
            right = np.sum(v**2, axis=0)
        else:
            raw = right = np.zeros_like(w)
            overlap[str(k)] = 0.
        for method, x in (("A_d", raw), ("A_v", right)):
            assert x.min() >= 0 and x.max() < 1. + 1.e-9
            np.testing.assert_allclose(x.sum(), rank, atol=1.e-9, rtol=0)
            tag = "15" if k == 1.5 else str(int(k))
            weights[f"{method}_{tag}"] = np.clip(x, 0., 1.)
    return weights, {"label": name, "dim": dim, "N": n, "N_d": nd, "seed": seed,
                     "sigma_k": sigma, "gamma_h": gamma, "A_M_Q": ranks,
                     "A_lam_ph": median, "A_lam_max": float(lam[-1]),
                     "A_d_overlap_trace": overlap}


def compare_and_update(case, weights, info, curves):
    """Test against the SVD data before adding the extra diagnostics."""
    for k in ("label", "dim", "N", "N_d", "sigma_k", "gamma_h", "A_M_Q"):
        assert case[k] == info[k], (case["label"], k)
    np.testing.assert_allclose(case["A_lam_ph"], info["A_lam_ph"], atol=1.e-10, rtol=0)
    n, w, y = info["N"], weights["omega"], weights["true"]
    grid = np.linspace(.05, 1.65, 161) if info["dim"] == 2 else np.linspace(.05, 1.85, 181)
    sigma = case["sigma_w"]
    for key, x in weights.items():
        if key == "PR":
            key, x = "pr_010", (x < .1).astype(float)
        if key not in case["methods"]:
            continue
        metrics = bench.metrics_vs_truth(w, y, x, grid, sigma, n, case["w_lo"], case["w_hi"])
        for m, val in metrics.items():
            old = case["methods"][key][m]
            if old is None:
                assert np.isnan(val)
            else:
                np.testing.assert_allclose(val, old, atol=2.e-9, rtol=1.e-10,
                                           err_msg=f"{info['label']}/{key}/{m}")
    def density(x):
        return dm.kde_spectrum(w, x, grid, sigma, norm=n)
    total = density(np.ones_like(w))
    errors = []
    for key in ("A_d_15", "A_d_2"):
        x = weights[key]
        errors.append(np.max(abs(density(x) + density(1. - x) - total)))
    assert max(errors) < 1.e-10
    case["max_conservation_err"] = float(max(errors))
    for key in ("seed", "A_lam_max", "A_d_overlap_trace"):
        case[key] = info[key]
    if info["label"] == "2D_L32_sk035_g100":
        curves["D_Q_A_d_15"] = density(weights["A_d_15"]).tolist()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out-dir", type=Path, default=DATA)
    args = p.parse_args()
    args.out_dir.mkdir(exist_ok=True, parents=True)
    payload = json.loads((DATA / "synthetic_benchmark.json").read_text(),
                         parse_constant=lambda _: None)
    cases = bench.benchmark_cases()
    assert len(cases) == len(payload["cases"]) == 10
    arrays = {}
    for params, case in zip(cases, payload["cases"]):
        print("Solving", params[-1], flush=True)
        weights, info = calculate(params)
        compare_and_update(case, weights, info, payload["main_curves"])
        arrays[info["label"]] = np.column_stack([weights[key] for key in COLUMNS])
        print("Matched SVD metrics, ranks", info["A_M_Q"], flush=True)
    payload["mode_columns"] = COLUMNS
    payload["provenance"] = (
        "SVD method summaries and comparison baselines from the submitted benchmark. "
        "recompute_projectors.py recomputed the projector statistics with a pinned generalized "
        "eigensolver and compared them with these summaries. The mode arrays, overlap traces, "
        "largest response eigenvalues, A_d_15 curve and additivity residuals use this second solve. "
        "benchmark_synthetic.py regenerates all methods using the SVD.")
    np.savez_compressed(args.out_dir / "synthetic_modes.npz", **arrays)
    (args.out_dir / "synthetic_benchmark.json").write_text(
        json.dumps(payload, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
