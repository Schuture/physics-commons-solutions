"""Exact target statistics on the binary ionized mask M = 1[x_HII > 1/2].

Conventions (closed cubical complex K(M) in R^3, non-periodic survey volume):
  - Each voxel with M[i,j,k] == 1 represents the closed unit cube
    [i, i+1] x [j, j+1] x [k, k+1] and all its vertices, edges, and faces.
  - beta_0(M): number of 26-connected components of M.
  - beta_2(M): number of bounded cavities in R^3 \\ K(M), equal by Alexander
    duality to (# of 6-connected components of complement padded by 1 exterior
    voxel layer) - 1.
  - chi(M) = N_0 - N_1 + N_2 - N_3: exact Euler characteristic of K(M).
  - beta_1(M) = beta_0(M) + beta_2(M) - chi(M): exact Euler-Poincare identity
    in R^3 (since beta_k = 0 for k >= 3).

Verified against gudhi.CubicalComplex(top_dimensional_cells=1-M) to 0 integer error.

Size statistic:
  - Exact 3D Euclidean distance transform (scipy.ndimage.distance_transform_edt)
    from every ionized cell (M == 1) to the nearest neutral boundary cell
    (M == 0) inside the observed volume, in physical comoving Mpc.
"""

from __future__ import annotations

import math
from typing import Dict, Tuple

import numpy as np
from scipy.ndimage import distance_transform_edt, label

STRUCT_26 = np.ones((3, 3, 3), dtype=np.int8)
STRUCT_6 = np.zeros((3, 3, 3), dtype=np.int8)
STRUCT_6[1, 1, 1] = 1
STRUCT_6[0, 1, 1] = STRUCT_6[2, 1, 1] = 1
STRUCT_6[1, 0, 1] = STRUCT_6[1, 2, 1] = 1
STRUCT_6[1, 1, 0] = STRUCT_6[1, 1, 2] = 1

EDT_HIST_EDGES = np.array([0.0, 4.0, 8.0, 12.0, 18.0, 26.0, 40.0, 100.0], dtype=np.float64)

TARGET_NAMES = [
    "edt_mean",
    "edt_std",
    "edt_p_gt4p5",
    "edt_q75",
    "edt_q90",
    "edt_q95",
    "log_b0",
    "log_b1",
]


def exact_cubical_betti_3d(mask: np.ndarray) -> Tuple[int, int, int, int]:
    """Compute exact (beta_0, beta_1, beta_2, chi) of the closed cubical complex K(mask) in R^3."""
    m = np.asarray(mask, dtype=bool)
    if not m.any():
        return 0, 0, 0, 0
    if m.all():
        return 1, 0, 0, 1

    # beta_0: 26-connected components of foreground
    _, beta0 = label(m, structure=STRUCT_26)

    # beta_2: bounded cavities via Alexander duality (6-connected complement)
    comp = np.pad(~m, pad_width=1, mode="constant", constant_values=True)
    _, n_comp = label(comp, structure=STRUCT_6)
    beta2 = int(n_comp) - 1

    # Exact cell counts N_3 (cubes), N_2 (faces), N_1 (edges), N_0 (vertices)
    nx, ny, nz = m.shape
    n3 = int(m.sum())

    # Faces (x-normal, y-normal, z-normal) via union of adjacent cube pairs
    f_x = np.zeros((nx + 1, ny, nz), dtype=bool)
    f_x[:-1, :, :] |= m
    f_x[1:, :, :] |= m

    f_y = np.zeros((nx, ny + 1, nz), dtype=bool)
    f_y[:, :-1, :] |= m
    f_y[:, 1:, :] |= m

    f_z = np.zeros((nx, ny, nz + 1), dtype=bool)
    f_z[:, :, :-1] |= m
    f_z[:, :, 1:] |= m
    n2 = int(f_x.sum() + f_y.sum() + f_z.sum())

    # Edges (parallel to x, y, z) via union of up to 4 incident cubes
    e_x = np.zeros((nx, ny + 1, nz + 1), dtype=bool)
    e_x[:, :-1, :-1] |= m
    e_x[:, 1:, :-1] |= m
    e_x[:, :-1, 1:] |= m
    e_x[:, 1:, 1:] |= m

    e_y = np.zeros((nx + 1, ny, nz + 1), dtype=bool)
    e_y[:-1, :, :-1] |= m
    e_y[1:, :, :-1] |= m
    e_y[:-1, :, 1:] |= m
    e_y[1:, :, 1:] |= m

    e_z = np.zeros((nx + 1, ny + 1, nz), dtype=bool)
    e_z[:-1, :-1, :] |= m
    e_z[1:, :-1, :] |= m
    e_z[:-1, 1:, :] |= m
    e_z[1:, 1:, :] |= m
    n1 = int(e_x.sum() + e_y.sum() + e_z.sum())

    # Vertices via union of up to 8 incident cubes
    v = np.zeros((nx + 1, ny + 1, nz + 1), dtype=bool)
    v[:-1, :-1, :-1] |= m
    v[1:, :-1, :-1] |= m
    v[:-1, 1:, :-1] |= m
    v[1:, 1:, :-1] |= m
    v[:-1, :-1, 1:] |= m
    v[1:, :-1, 1:] |= m
    v[:-1, 1:, 1:] |= m
    v[1:, 1:, 1:] |= m
    n0 = int(v.sum())

    chi = n0 - n1 + n2 - n3
    beta1 = int(beta0) + beta2 - chi
    return int(beta0), int(beta1), int(beta2), int(chi)


def exact_cubical_betti_3d_gudhi(mask: np.ndarray) -> Tuple[int, int, int]:
    """Independent verification wrapper using gudhi.CubicalComplex."""
    import gudhi

    m = np.asarray(mask, dtype=bool)
    if not m.any():
        return 0, 0, 0
    # top_dimensional_cells=0 for M==1, 1 for M==0; filter <= 0.5
    vals = np.where(m, 0.0, 1.0)
    cc = gudhi.CubicalComplex(top_dimensional_cells=vals)
    cc.compute_persistence(homology_coeff_field=2, min_persistence=0.0)
    b = cc.betti_numbers()
    # gudhi returns Betti numbers at infinity (end of filtration = whole box);
    # read intervals born at 0 and dying at 1 or inf!
    pers = cc.persistence()
    counts = [0, 0, 0]
    for dim, (birth, death) in pers:
        if dim <= 2 and birth <= 0.5 and death > 0.5:
            counts[dim] += 1
    return counts[0], counts[1], counts[2]


def compute_mask_targets(x_hii: np.ndarray, dx_cmpc: float, threshold: float = 0.5) -> Dict[str, object]:
    """Compute all EDT bubble-size and cubical Betti targets on x_HII > threshold."""
    mask = np.asarray(x_hii) > threshold
    nx, ny, nz = mask.shape
    vol_100 = (nx * ny * nz * (dx_cmpc ** 3)) / (100.0 ** 3)
    f_ion = float(mask.mean())

    b0, b1, b2, chi = exact_cubical_betti_3d(mask)
    b0_dens = b0 / vol_100
    b1_dens = b1 / vol_100
    b2_dens = b2 / vol_100

    if not mask.any():
        edt_vals = np.zeros(1, dtype=np.float64)
        hist = np.zeros(len(EDT_HIST_EDGES) - 1, dtype=np.float64)
    elif mask.all():
        # Rare degenerate case; capped at half box size
        edt_vals = np.array([0.5 * min(mask.shape) * dx_cmpc], dtype=np.float64)
        hist, _ = np.histogram(edt_vals, bins=EDT_HIST_EDGES)
        hist = hist.astype(np.float64) / hist.sum()
    else:
        edt_3d = distance_transform_edt(mask, sampling=(dx_cmpc, dx_cmpc, dx_cmpc))
        edt_vals = edt_3d[mask]
        hist, _ = np.histogram(edt_vals, bins=EDT_HIST_EDGES)
        hist = hist.astype(np.float64) / max(1, hist.sum())

    q10, q25, q50, q75, q90, q95 = np.quantile(edt_vals, [0.10, 0.25, 0.50, 0.75, 0.90, 0.95])
    edt_mean = float(edt_vals.mean())
    edt_std = float(edt_vals.std())
    edt_p_gt4p5 = float(np.mean(edt_vals > 4.5))

    vec = np.array(
        [
            edt_mean,
            edt_std,
            edt_p_gt4p5,
            float(q75),
            float(q90),
            float(q95),
            math.log1p(b0_dens),
            math.log1p(b1_dens),
        ],
        dtype=np.float64,
    )
    return {
        "vector": vec,
        "names": TARGET_NAMES,
        "f_ion": f_ion,
        "x_hii_mean": float(np.mean(x_hii)),
        "edt_mean": edt_mean,
        "edt_std": edt_std,
        "edt_p_gt4p5": edt_p_gt4p5,
        "edt_q10": float(q10),
        "edt_q25": float(q25),
        "edt_q50": float(q50),
        "edt_q75": float(q75),
        "edt_q90": float(q90),
        "edt_q95": float(q95),
        "edt_hist": hist,
        "beta0": b0,
        "beta1": b1,
        "beta2": b2,
        "chi": chi,
        "b0_dens": b0_dens,
        "b1_dens": b1_dens,
        "b2_dens": b2_dens,
    }
