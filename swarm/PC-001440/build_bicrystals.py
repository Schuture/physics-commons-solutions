"""BCC Fe generation for the slab cells. The grain matrices and repeats
are in general_gb_study.py. Run prepare_cells.py to save the cells.
"""

from __future__ import annotations
from typing import Tuple

import numpy as np
from scipy.spatial import cKDTree


def generate_bcc_oriented_slab(
    e1_int: Tuple[int, int, int],
    e2_int: Tuple[int, int, int],
    e3_int: Tuple[int, int, int],
    a0: float,
    nx: int = 1,
    ny: int = 1,
    nz: int = 1,
    z_min: float = 0.0,
    z_max: float | None = None,
    z_shift: float = 0.0,
    tol: float = 1e-6,
) -> Tuple[np.ndarray, np.ndarray]:
    """Generate BCC atoms inside an orthogonal supercell aligned with integer crystal vectors
    e1 (x), e2 (y), e3 (z). Returns (positions [N,3], box_lengths [3]).

    Automatically confirms mutual orthogonality of (e1, e2, e3).
    """
    v1 = np.array(e1_int, dtype=int)
    v2 = np.array(e2_int, dtype=int)
    v3 = np.array(e3_int, dtype=int)
    assert np.dot(v1, v2) == 0 and np.dot(v1, v3) == 0 and np.dot(v2, v3) == 0, (
        f"Vectors not orthogonal: {v1}, {v2}, {v3}"
    )
    assert np.linalg.det(np.vstack([v1, v2, v3])) > 0, "Frame must be right-handed"

    Lx_u = float(np.linalg.norm(v1))
    Ly_u = float(np.linalg.norm(v2))
    Lz_u = float(np.linalg.norm(v3))
    Lx = nx * Lx_u * a0
    Ly = ny * Ly_u * a0
    Lz = nz * Lz_u * a0

    # Rotation matrix whose rows are unit vectors along v1, v2, v3
    R = np.vstack([v1 / Lx_u, v2 / Ly_u, v3 / Lz_u])

    # Bounding box in original BCC crystal coordinates (in units of a0)
    corners_loc = np.array([
        [ix * nx * Lx_u, iy * ny * Ly_u, iz * nz * Lz_u]
        for ix in (0, 1) for iy in (0, 1) for iz in (0, 1)
    ])
    corners_cryst = corners_loc @ R  # R^T maps local -> crystal, row @ R == R^T @ col
    lo = np.floor(corners_cryst.min(axis=0)).astype(int) - 1
    hi = np.ceil(corners_cryst.max(axis=0)).astype(int) + 1

    gx, gy, gz = np.meshgrid(
        np.arange(lo[0], hi[0] + 1),
        np.arange(lo[1], hi[1] + 1),
        np.arange(lo[2], hi[2] + 1),
        indexing="ij",
    )
    base = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()]).astype(float)
    bcc_pts = np.vstack([base, base + 0.5])  # in units of a0
    loc = bcc_pts @ R.T  # in units of a0 in oriented box

    sx, sy, sz = nx * Lx_u, ny * Ly_u, nz * Lz_u
    mask = (
        (loc[:, 0] >= -tol) & (loc[:, 0] < sx - tol)
        & (loc[:, 1] >= -tol) & (loc[:, 1] < sy - tol)
        & (loc[:, 2] >= -tol) & (loc[:, 2] < sz - tol)
    )
    pos = loc[mask] * a0
    # Wrap tiny negative coordinates and clamp IEEE-754 np.mod(-1e-17, L) == L back to 0.0
    box = np.array([Lx, Ly, Lz])
    pos[:, 0] = np.mod(pos[:, 0], Lx)
    pos[:, 1] = np.mod(pos[:, 1], Ly)
    pos[:, 2] = np.mod(pos[:, 2] + z_shift, Lz)
    pos = np.where(pos >= box - 1e-12, 0.0, pos)

    # Deduplicate periodic boundaries strictly
    pos = deduplicate_periodic(pos, box, d_min=0.4 * a0)
    if z_max is not None:
        pos = pos[(pos[:, 2] >= z_min - 1e-6) & (pos[:, 2] <= z_max + 1e-6)]
    return pos, box


def deduplicate_periodic(pos: np.ndarray, box: np.ndarray, d_min: float) -> np.ndarray:
    """Remove duplicate atoms closer than d_min under full 3D PBC."""
    tree = cKDTree(np.mod(pos, box), boxsize=box)
    pairs = tree.query_pairs(r=d_min)
    drop = set()
    for i, j in pairs:
        if i not in drop and j not in drop:
            drop.add(j)
    keep = np.array([i for i in range(len(pos)) if i not in drop], dtype=int)
    return pos[keep]
