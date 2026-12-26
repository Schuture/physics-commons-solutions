#!/usr/bin/env python3
"""Reconstruct one peak mode and its fitted fields from coordinates.

This path uses the all-pairs Python Hessian, a single targeted eigenpair
solve, direct QR and dense pursuit. It checks the exported coefficients
and leave-one-out weights. No generator build is required.
"""

import argparse
import gzip
import json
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
    omp_decompose,
)
from mechanics import read_coordinates, reconstruct
from reproduce import ROOT, ensembles


def records(folder, label):
    with gzip.open(folder / (label + "_components.jsonl.gz"), "rt") as f:
        return {(r["cfg_id"], r["mode_idx"]): r for r in map(json.loads, f)}


def choose(df, cid, idx=None, window=1.0):
    d = df[(df.cfg_id == cid) & (df.bin_fb == window)]
    if idx is not None:
        d = d[d.mode_idx == idx]
    if d.empty:
        raise ValueError(f"no such mode for configuration {cid}, window {window}")
    return d.loc[(d.om_over_wBP - window).abs().idxmin()]


def replay(cfg, H, mechanics, row, saved):
    N, L = cfg["N"], cfg["L"]
    a0 = L / np.sqrt(N)
    cT = np.sqrt(mechanics["G"] / (N / L**2))
    # Use the saved omega only to locate the target. The mode is recomputed.
    vals, vecs = eigsh(
        H,
        k=3,
        sigma=row.omega**2 + 1.0e-6,
        which="LM",
        tol=1e-11,
        v0=np.random.default_rng(3643).standard_normal(2 * N),
    )
    k = np.argmin(abs(vals - row.omega**2))
    om = np.sqrt(vals[k])
    psi = vecs[:, k]
    psi = psi * np.sign(psi[np.argmax(abs(psi))])
    kc = max(1.5 * om / cT, 1.05 * 2 * np.pi / L)
    qt, ql, Q = build_pw_basis(cfg, kc)
    projected = Q @ (Q.T @ psi)
    r = psi - projected
    adj, _ = build_periodic_neighbors(cfg, estimate_r_nn(cfg))
    rel = segment_cores(r, cfg, adj)
    tot = segment_cores(r, cfg, adj, normalize_by_fres=False)
    D, centers, _ = build_clamped_dictionary(cfg, H, w_ref=row.w_ref)
    info = omp_decompose(psi, Q, D, centers, L, a0)
    selected = info["sel_idx"]
    if selected != saved["atom_ids"]:
        raise ValueError("direct OMP selection mismatch")
    for kind in ("cc", "ws"):
        if not np.array_equal(rel["centers_" + kind], saved[kind + "_centers"]):
            raise ValueError("spatial center mismatch")
        np.testing.assert_allclose(rel["weights_" + kind], saved[kind + "_weights"], atol=1.0e-7, rtol=0)
    np.testing.assert_allclose(
        centers[selected], np.array(saved["atom_centers"]).reshape(-1, 2), atol=1.0e-9
    )
    # Resolve arbitrary eigenvector signs at the largest-amplitude DOF.
    A = D[:, selected].toarray()
    if len(selected):
        A *= np.sign(A[np.argmax(abs(A), axis=0), np.arange(A.shape[1])])
        A -= Q @ (Q.T @ A)
        A /= np.linalg.norm(A, axis=0)
    coef = np.linalg.lstsq(A, r, rcond=None)[0]
    atoms = A * coef
    fit = atoms.sum(axis=1)
    rest = r - fit
    rss = float(rest @ rest)
    # Brute-force deletion and refit, independent of the inverse-Gram formula.
    drops = []
    for i in range(len(selected)):
        sub = np.delete(A, i, axis=1)
        left = r - sub @ np.linalg.lstsq(sub, r, rcond=None)[0]
        drops.append(float(left @ left) - rss)
    drops = np.asarray(drops)

    def maxerr(x, y):
        return float(np.max(np.abs(np.asarray(x) - np.asarray(y)), initial=0.0))

    checks = dict(
        omega_error=abs(om - row.omega),
        eigen_residual=np.linalg.norm(H @ psi - om**2 * psi),
        projection_error=abs(projected @ projected - row.f_pw),
        T_error=abs(np.linalg.norm(qt.T @ psi) ** 2 - row.f_T),
        L_error=abs(np.linalg.norm(ql.T @ psi) ** 2 - row.f_L),
        fit_error=abs(fit @ fit - row.f_qlv_omp),
        rss_error=abs(rss - row.f_unexpl_omp),
        coefficient_error=maxerr(coef, saved["coefficients"]),
        drop_error=maxerr(drops, saved["loo_weights"]),
        norm_error=abs(projected @ projected + fit @ fit + rss - 1.0),
    )
    if max(checks.values()) > 1.0e-7:
        raise ValueError(f"failed mode replay {checks}")
    expected = dict(
        K_omp=len(selected),
        K_cc=rel["K_cc"],
        K_ws=rel["K_ws"],
        K_cc_abs=tot["K_cc"],
        K_ws_abs=tot["K_ws"],
        M_pw=Q.shape[1],
        M_dict=D.shape[1],
        K_omp_abs=int((drops >= 3 * np.log(D.shape[1]) / N).sum()),
        K_omp_1pct=int((drops >= 0.01).sum()),
    )
    for key, value in expected.items():
        if int(row[key]) != value:
            raise ValueError(f"{key} mismatch {row[key]} versus {value}")
    arrays = dict(
        x=cfg["x"],
        y=cfg["y"],
        L=L,
        psi=psi,
        projected=projected,
        residual=r,
        fit=fit,
        unexplained=rest,
        atom_fields=atoms,
        coefficients=coef,
        loo_weights=drops,
        atom_ids=selected,
        atom_centers=centers[selected],
        cc_particles=rel["centers_cc"],
        ws_particles=rel["centers_ws"],
    )
    return checks, arrays


def plot_mode(arr, row, out):
    import matplotlib

    matplotlib.use("Agg")
    from matplotlib import pyplot as plt
    from matplotlib.colors import Normalize

    n = int(row.N)
    x, y, L = arr["x"], arr["y"], arr["L"]
    a0 = L / np.sqrt(n)
    fig, axes = plt.subplots(2, 2, figsize=(9.6, 10.5))
    fig.subplots_adjust(top=0.919, bottom=0.092, left=0.045, right=0.965, hspace=0.21, wspace=0.06)
    fig.suptitle(
        f"Configuration {int(row.cfg_id)}, mode {int(row.mode_idx)}    •    "
        rf"$N={n}$, $\omega/\omega_{{\rm ref}}={row.om_over_wBP:.5f}$",
        fontweight="bold",
        fontsize=15,
        y=0.984,
    )
    panels = [
        ("psi", "A   Eigenvector", 1),
        ("projected", "B   Plane-wave projection", 1),
        ("residual", "C   Residual", 2),
        ("fit", "D   Dictionary fit", 2),
    ]
    for ax, (key, title, gain) in zip(axes.flat, panels):
        v = arr[key].reshape(-1, 2)
        strength = np.linalg.norm(v, axis=1) * np.sqrt(n)
        scale = 0.57 * gain * a0 * np.sqrt(n)
        ax.set_aspect("equal")
        ax.set(xlim=(-0.25 * a0, L + 0.25 * a0), ylim=(-0.25 * a0, L + 0.25 * a0), xticks=[], yticks=[])
        ax.set_facecolor("#f9fbfd")
        ax.quiver(
            x,
            y,
            scale * v[:, 0],
            scale * v[:, 1],
            strength,
            cmap="viridis_r",
            norm=Normalize(0.0, 1.45),
            angles="xy",
            scale_units="xy",
            scale=1,
            units="width",
            width=0.0026,
            pivot="mid",
            headlength=3.4,
            headaxislength=3.3,
            headwidth=2.9,
            minlength=0.55,
        )
        ax.set_title(title, loc="left", weight="bold", fontsize=12, pad=8)
        ax.set_title(f"weight {np.sum(v * v):.4f}", loc="right", fontsize=10, pad=8)
        for spine in ax.spines.values():
            spine.set_color("#9aaaba")
        if key == "residual":
            ids = arr["cc_particles"]
            ax.scatter(x[ids], y[ids], s=158, facecolors="none", edgecolors="#cf4418", lw=1.6)
        if key == "fit":
            xy = arr["atom_centers"]
            ax.scatter(xy[:, 0], xy[:, 1], s=158, facecolors="none", edgecolors="#cf4418", lw=1.6)
    fig.text(
        0.5,
        0.048,
        "Rings mark "
        + str(int(row.K_cc))
        + " connected-component maxima (C) and "
        + str(int(row.K_omp))
        + " selected disk centers (D).",
        ha="center",
        fontsize=11,
    )
    fig.text(
        0.5,
        0.025,
        "Arrows in C and D are magnified 2×. Darker arrows indicate larger displacements.",
        ha="center",
        fontsize=10,
    )
    fig.savefig(out, dpi=160)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--label", choices=list(ensembles()), default="pipl_lo_1024")
    p.add_argument("--cfg_id", type=int, default=0)
    p.add_argument(
        "--mode_idx", type=int, help="default: closest sampled mode to reference in peak window"
    )
    p.add_argument("--figure", type=Path, help="write a displacement plot to this file")
    p.add_argument("--fields", type=Path, help="write all reconstructed fields to this npz")
    p.add_argument("--folder", type=Path, default=ROOT, help="folder of mode and component tables")
    p.add_argument("--archive", type=Path, default=ROOT / "configurations.zip")
    args = p.parse_args()
    label, cid = args.label, args.cfg_id
    cfg = read_coordinates(label, cid, args.archive)
    H, _, _, mech = reconstruct(cfg)
    df = pd.read_csv(args.folder / (label + "_modes.csv"))
    row = choose(df, cid, args.mode_idx)
    saved = records(args.folder, label)[(cid, int(row.mode_idx))]
    checks, arr = replay(cfg, H, mech, row, saved)
    print(
        label,
        row[
            [
                "cfg_id",
                "mode_idx",
                "omega",
                "f_pw",
                "f_res",
                "K_cc",
                "K_ws",
                "K_omp",
                "K_omp_abs",
                "K_omp_1pct",
                "f_qlv_omp",
                "f_unexpl_omp",
            ]
        ].to_dict(),
    )
    print("Differences or residuals", checks)
    print("Direct leave-one-out drops", arr["loo_weights"])
    if args.fields:
        np.savez_compressed(args.fields, **arr)
    if args.figure:
        plot_mode(arr, row, args.figure)


if __name__ == "__main__":
    main()
