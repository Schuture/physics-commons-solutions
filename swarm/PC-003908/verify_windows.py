#!/usr/bin/env python3
"""Uncapped, direct reanalysis of the low-Tp size comparison from coordinates.

This check uses a single larger shift-invert solve from below zero, the
all-pairs Python Hessian, QR of the explicit T and L waves and OMP on
dense projected columns. It does not call the production wave bank, Gram
pursuit, spectral stitching or sampling routine. The spatial segmentation
and clamped-disk construction are shared with the main analysis.
"""

import argparse
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import pandas as pd
from scipy.sparse.linalg import eigsh
from analyze_modes import (
    build_pw_basis,
    build_clamped_dictionary,
    build_periodic_neighbors,
    estimate_r_nn,
    segment_cores,
    neighbor_means,
    omp_decompose,
)
from mechanics import read_coordinates, reconstruct
from inspect_mode import records
from reproduce import ROOT, ensembles, posted_reference
from audit_posted import SIZES, COUNTS, slopes

LABELS = tuple(f"pipl_lo_{n}" for n in SIZES)
KEY = ["cfg_id", "bin_fb", "mode_idx"]
BINS = (0.5, 1.0)
INDICATORS = [
    "omega",
    "f_pw",
    "f_res",
    "f_qlv_omp",
    "M_pw",
    *COUNTS,
    "K_omp_abs",
    "K_omp_1pct",
    "K_cc_abs",
    "K_ws_abs",
]


def spectral_window(H, edge):
    # Increase k until frequencies actually extend past the right endpoint.
    k = max(32, H.shape[0] // 64)
    while k < H.shape[0] - 1:
        vals, U = eigsh(
            H,
            k=k,
            sigma=-1.0e-3,
            which="LM",
            tol=1.0e-11,
            v0=np.random.default_rng(914).standard_normal(H.shape[0]),
        )
        order = vals.argsort()
        vals, U = vals[order], U[:, order]
        if np.max(abs(vals[:2])) > 1.0e-7 or vals[2] <= 1.0e-6 or np.min(np.diff(vals[2:])) < 1.0e-9:
            raise ArithmeticError("translation, duplication or stability check")
        if vals[-1] > edge**2:
            return np.sqrt(vals[2:]), U[:, 2:]
        k *= 2
    raise ArithmeticError("failed to bracket the window")


def direct_projection(cfg, cutoff, D):
    # Construct the dense residualized dictionary once for a given wave set.
    _, _, Q = build_pw_basis(cfg, cutoff)
    A = D.toarray()
    A -= Q @ (D.T @ Q).T
    norms = np.linalg.norm(A, axis=0)
    allowed = norms > 0.35
    inv = np.zeros_like(norms)
    inv[allowed] = 1 / norms[allowed]
    A *= inv
    return Q, (A, norms, allowed)


def all_rows(label, cid, recorded):
    cfg = read_coordinates(label, cid)
    ref = posted_reference(label)
    n, L = cfg["N"], cfg["L"]
    a0 = L / np.sqrt(n)
    H, _, _, info = reconstruct(cfg)
    cT = a0 * np.sqrt(info["G"])
    ws, vecs = spectral_window(H, 1.1 * ref)
    D, xy, _ = build_clamped_dictionary(cfg, H, w_ref=ref)
    adj, _ = build_periodic_neighbors(cfg, estimate_r_nn(cfg))
    avg = neighbor_means(adj)
    dk = 2 * np.pi / L
    threshold = 3 * np.log(D.shape[1]) / n
    shell = None
    rows = []
    for b in BINS:
        indices = np.flatnonzero(abs(ws / (ref * b) - 1) <= 0.1)
        for j in indices:
            omega = ws[j]
            v = vecs[:, j]
            err = np.linalg.norm(H @ v - omega**2 * v)
            if err > 1.0e-7:
                raise ArithmeticError("eigenvector residual")
            cutoff = max(1.05 * dk, 1.5 * omega / cT)
            new_shell = int((cutoff / dk) ** 2)
            if new_shell != shell:
                Q, cache = direct_projection(cfg, cutoff, D)
                shell = new_shell
            r = v - Q @ (Q.T @ v)
            rel = segment_cores(r, cfg, adj, avg=avg)
            full = segment_cores(r, cfg, adj, normalize_by_fres=False, avg=avg)
            fit = omp_decompose(v, Q, D, xy, L, a0, D_proj_cache=cache)
            w = np.asarray(fit["weights"])
            key = (cid, int(j))
            saved = b == 1.0 and key in recorded
            if saved:
                rec = recorded[key]
                if fit["sel_idx"] != rec["atom_ids"]:
                    raise ValueError(f"atom mismatch {label} {key}")
                np.testing.assert_allclose(w, rec["loo_weights"], rtol=0, atol=1.0e-7)
                for kind in ("cc", "ws"):
                    if list(rel["centers_" + kind]) != rec[kind + "_centers"]:
                        raise ValueError(f"patch center mismatch {label} {key}")
            rows.append(
                dict(
                    label=label,
                    N=n,
                    cfg_id=cid,
                    bin_fb=b,
                    mode_idx=int(j),
                    omega=omega,
                    eig_resid=err,
                    M_pw=Q.shape[1],
                    f_pw=fit["f_pw"],
                    f_res=fit["f_res"],
                    f_qlv_omp=fit["f_qlv"],
                    K_cc=rel["K_cc"],
                    K_ws=rel["K_ws"],
                    K_eff_ws=rel["K_eff_ws"],
                    K_omp=fit["K_omp"],
                    K_eff_omp=fit["K_eff_omp"],
                    K_omp_abs=int(sum(w >= threshold)),
                    K_omp_1pct=int(sum(w >= 0.01)),
                    K_cc_abs=full["K_cc"],
                    K_ws_abs=full["K_ws"],
                )
            )
    return rows


def check(label, df, params):
    # Reconstruct the published subsample rule from each complete ordered list.
    recorded = pd.read_csv(ROOT / f"{label}_modes.csv")
    original = recorded[recorded.bin_fb.isin(BINS)].set_index(KEY).sort_index()
    cap = int(params["modes_per_bin"])
    if not (df.label.eq(label).all() and df.N.eq(int(params["N"])).all()):
        raise ValueError("label or size mismatch")
    if df.duplicated(KEY).any() or df.cfg_id.nunique() != int(params["n_cfg"]):
        raise ValueError("duplicated mode or missing sample")
    picked = []
    for _, g in df.groupby(["cfg_id", "bin_fb"]):
        g = g.sort_values("mode_idx")
        if not np.all(np.diff(g.mode_idx) == 1):
            raise ValueError("noncontiguous spectrum")
        picked.extend(
            g.index[(np.arange(cap) * (len(g) - 1) // (cap - 1))].tolist()
            if len(g) > cap
            else g.index.tolist()
        )
    sampled = df.loc[picked].set_index(KEY).sort_index()
    pd.testing.assert_index_equal(sampled.index, original.index)
    for k in INDICATORS:
        tol = 0 if (k.startswith("K_") and not k.startswith("K_eff_")) or k == "M_pw" else 1.0e-7
        np.testing.assert_allclose(sampled[k], original[k], rtol=0, atol=tol)
    df["in_main_sample"] = df.index.isin(picked).astype(int)
    print(
        f"{label} verified {len(picked)} sampled rows among {len(df)} total, "
        f"max |delta f_pw| {abs(sampled.f_pw - original.f_pw).max():.3g}, "
        f"max |delta f_fit| {abs(sampled.f_qlv_omp - original.f_qlv_omp).max():.3g}",
        flush=True,
    )
    return df


def summarize(frames, out):
    rows = []
    for frame in frames:
        for b, g in frame.groupby("bin_fb"):
            rows.append(
                dict(
                    label=g.label.iloc[0],
                    N=g.N.iloc[0],
                    bin_fb=b,
                    n_cfg=g.cfg_id.nunique(),
                    n_modes=len(g),
                    n_sampled=g.in_main_sample.sum(),
                    **g[INDICATORS].mean().to_dict(),
                )
            )
    table = pd.DataFrame(rows)
    table.to_csv(out / "uncapped_summary.csv", index=False)
    fits = slopes(table, "uncapped")
    fits.to_csv(out / "uncapped_scaling.csv", index=False)
    print(fits.to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--labels", nargs="+", choices=LABELS, help="produce only the named uncapped tables")
    ap.add_argument(
        "--tables_only", action="store_true", help="verify and summarize saved uncapped rows"
    )
    ap.add_argument("--outdir", type=Path, default=ROOT)
    args = ap.parse_args()
    out = args.outdir
    out.mkdir(exist_ok=True, parents=True)
    frames = []
    for label in LABELS:
        if args.labels and label not in args.labels:
            continue
        params = ensembles()[label]
        path = out / f"{label}_uncapped.csv"
        if args.tables_only:
            data = pd.read_csv(path)
            flag = data.in_main_sample.to_numpy().copy()
            data = check(label, data, params)
            np.testing.assert_array_equal(flag, data.in_main_sample)
        else:
            rows = []
            saved = records(ROOT, label)
            for cid in range(int(params["n_cfg"])):
                part = all_rows(label, cid, saved)
                rows.extend(part)
                print(f"{label} c{cid} finished {len(part)} modes", flush=True)
            data = check(label, pd.DataFrame(rows), params)
            data.to_csv(path, index=False)
        frames.append(data)
    if len(frames) == len(LABELS):
        summarize(frames, out)


if __name__ == "__main__":
    main()
