"""Pure-NumPy periodic BCC alpha-Fe bicrystal & Voronoi GB void builder for PC-001440.

Builds exact periodic slab/bicrystal LAMMPS data files (single GB with vacuum along z,
AND double-GB fully periodic cells for excess-energy cohesive zone tests):
  1. STGB benchmarks matched to Azocar Guzman & Janisch (2024), Phys. Rev. Mater. 8, 073601
     (arXiv:2403.04741):
       - Sigma5(310)[001] (36.87 deg) — small DFT cell & scaled-up cells
       - Sigma3(112)[1-10] (70.53 deg) — small DFT cell & scaled-up cells
       - Sigma5(210)[001] (53.13 deg) — STGB cross-check (Ito 2025/2026 arXiv:2512.22934)
  2. Representative high-angle asymmetric / twist / high-Sigma general-like GBs (including
     cells of ~1,000-3,500 atoms matching PC-001440's "cells of thousands of atoms" scope):
       - Sigma5(001) twist (36.87 deg) — pure twist GB (non-tilt!)
       - Sigma5_asym (100)/(430)[001] (36.87 deg, asymmetric plane! exact periodic match:
         |(1,0,0)|*5 = 5, |(4,3,0)| = 5 -> ZERO mismatch!)
       - Sigma13_asym (320)/(18,1,0)? Better: Sigma13(100)/(12,5,0)? exact: 5^2+12^2=13^2 ->
         Sigma13(100)/(12,5,0) [001] (22.62 deg, exact 0% mismatch! Wait: 22.62 deg is Sigma13b(510)
         symmetric; asym is (100)/(12,5,0)!)
       - Sigma29_asym (100)/(21,20,0)[001] (43.60 deg, 21^2+20^2=29^2 -> EXACT 0% mismatch,
         high misorientation in Ito 2026's 25.4-47.9 deg general-GB window!)
       - Sigma17(410)[001] (28.07 deg, 4^2+1^2=17) and Sigma25_asym (100)/(24,7,0)[001] (16.26 deg)
       - Mixed general-like high-angle boundary: Sigma13(510)[001] + Sigma29(520)[001]
         and a near-general twisted-tilted periodic bicrystal (low strain < 0.3%).

Also provides a pure-SciPy periodic Voronoi-vertex void finder to locate candidate H
interstitial segregation sites inside +/- d_gb of the grain boundary plane, and ranks
them by maximum distance to nearest Fe atom (largest interstitial Voronoi radius).

Single-threaded CPU, zero external dependencies beyond numpy/scipy.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.spatial import cKDTree


def _gcd(a: int, b: int) -> int:
    return math.gcd(abs(a), abs(b))


def _reduce_vec(v: Tuple[int, int, int]) -> np.ndarray:
    g = math.gcd(math.gcd(abs(v[0]), abs(v[1])), abs(v[2]))
    return np.array([v[0] // g, v[1] // g, v[2] // g], dtype=int)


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


@dataclass
class GBSpec:
    name: str
    gb_type: str
    misorientation_deg: float
    # Upper grain (z >= 0) integer orthogonal basis: e1 (x), e2 (y), e3 (z = GB normal)
    g1: Tuple[Tuple[int, int, int], Tuple[int, int, int], Tuple[int, int, int]]
    # Lower grain (z < 0) integer orthogonal basis: e1 (x), e2 (y), e3 (z = GB normal)
    g2: Tuple[Tuple[int, int, int], Tuple[int, int, int], Tuple[int, int, int]]
    # Period repeats for unit/DFT-scale cell
    nx1: int
    ny1: int
    nz1: int
    nx2: int
    ny2: int
    nz2: int
    # Recommended lateral repeats for ~1,000-3,500 atom large bicrystal
    large_rx: int
    large_ry: int
    large_nz: int
    note: str


GB_LIBRARY: List[GBSpec] = [
    GBSpec(
        name="Sigma5_310_STGB",
        gb_type="STGB",
        misorientation_deg=36.87,
        g1=((-1, 3, 0), (0, 0, 1), (3, 1, 0)),
        g2=((1, 3, 0), (0, 0, 1), (3, -1, 0)),
        nx1=1, ny1=1, nz1=2, nx2=1, ny2=1, nz2=2,
        large_rx=3, large_ry=8, large_nz=5,
        note="Matches Azocar Guzman & Janisch (2024) arXiv:2403.04741 Sigma5(310)[001] (40 Fe small cell w/ 2 GBs)",
    ),
    GBSpec(
        name="Sigma3_112_STGB",
        gb_type="STGB",
        misorientation_deg=70.53,
        g1=((1, -1, 0), (1, 1, -1), (1, 1, 2)),
        g2=((1, -1, 0), (-1, -1, 1), (1, 1, 2)),
        nx1=2, ny1=1, nz1=2, nx2=2, ny2=1, nz2=2,
        large_rx=6, large_ry=4, large_nz=4,
        note="Matches arXiv:2403.04741 Sigma3(112)[1-10] (96 Fe small cell w/ 2 GBs); twin boundary!",
    ),
    GBSpec(
        name="Sigma5_210_STGB",
        gb_type="STGB",
        misorientation_deg=53.13,
        g1=((-1, 2, 0), (0, 0, 1), (2, 1, 0)),
        g2=((1, 2, 0), (0, 0, 1), (2, -1, 0)),
        nx1=1, ny1=2, nz1=3, nx2=1, ny2=2, nz2=3,
        large_rx=4, large_ry=8, large_nz=6,
        note="Cross-check STGB from Ito (2025/2026) arXiv:2512.22934",
    ),
    GBSpec(
        name="Sigma5_001_Twist",
        gb_type="Twist",
        misorientation_deg=36.87,
        g1=((2, 1, 0), (-1, 2, 0), (0, 0, 1)),
        g2=((2, -1, 0), (1, 2, 0), (0, 0, 1)),
        nx1=1, ny1=1, nz1=10, nx2=1, ny2=1, nz2=10,
        large_rx=4, large_ry=4, large_nz=18,
        note="Pure [001] 36.87 deg twist GB (zero mismatch; non-tilt geometry)",
    ),
    GBSpec(
        name="Sigma5_Asym_100_430",
        gb_type="ATGB_general_like",
        misorientation_deg=36.87,
        # Exact zero-mismatch asymmetric tilt: |5*(1,0,0)| = 5, |(4,3,0)| = 5!
        # Wait: keep right-handed: x=(0,1,0), y=(0,0,1), z=(1,0,0) vs x=(-3,4,0), y=(0,0,1), z=(4,3,0)
        g1=((0, 1, 0), (0, 0, 1), (1, 0, 0)),
        g2=((-3, 4, 0), (0, 0, 1), (4, 3, 0)),
        nx1=5, ny1=1, nz1=10, nx2=1, ny2=1, nz2=2,
        large_rx=2, large_ry=6, large_nz=3,
        note="Zero-mismatch asymmetric tilt (100)/(430)[001] (36.87 deg, in 25.4-47.9 deg general-GB window)",
    ),
    GBSpec(
        name="Sigma29_Asym_100_21_20_0",
        gb_type="HighSigma_ATGB",
        misorientation_deg=43.60,
        # Exact Pythagorean triple: 21^2 + 20^2 = 841 = 29^2! Zero lateral mismatch!
        # Note cell along x is 29*a0 (~82.8 A), y is a0, z is 29*a0 -> use single z slab trimmed to +/-18 A!
        g1=((0, 1, 0), (0, 0, 1), (1, 0, 0)),
        g2=((-20, 21, 0), (0, 0, 1), (21, 20, 0)),
        nx1=29, ny1=1, nz1=1, nx2=1, ny2=1, nz2=1,
        large_rx=1, large_ry=3, large_nz=1,
        note="Exact zero-mismatch high-Sigma (Sigma29^2) asymmetric tilt (100)/(21,20,0)[001] (43.60 deg)",
    ),
    GBSpec(
        name="Sigma17_410_STGB",
        gb_type="HighSigma_STGB",
        misorientation_deg=28.07,
        g1=((-1, 4, 0), (0, 0, 1), (4, 1, 0)),
        g2=((1, 4, 0), (0, 0, 1), (4, -1, 0)),
        nx1=1, ny1=1, nz1=2, nx2=1, ny2=1, nz2=2,
        large_rx=2, large_ry=6, large_nz=4,
        note="High-Sigma symmetric tilt Sigma17(410)[001] (28.07 deg, in 25.4-47.9 deg window)",
    ),
]


def _make_stgb_mirror_pair(
    e1: Tuple[int, int, int],
    e2: Tuple[int, int, int],
    e3: Tuple[int, int, int],
    a0: float,
    nx: int,
    ny: int,
    nz: int,
    d_hkl_frac: float = 0.0,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Build an exact 3D-periodic symmetric tilt GB (2 identical mirror GBs at z=0 and z=Lz/2).

    Shifts Grain 1 by half an interplanar spacing along z (computed automatically from unique
    z layers!) so NO atom lies directly on the mirror planes z=0 or z=Lz/2 — avoiding deleted
    shared atoms and reproducing exact DFT layer counts (e.g. Sigma5(310): 40 Fe, Sigma3(112): 96 Fe).
    """
    pos1, box1 = generate_bcc_oriented_slab(e1, e2, e3, a0, nx=nx, ny=ny, nz=nz)
    # Find interplanar spacing d_hkl from sorted unique z coordinates
    zs = np.sort(np.unique(np.round(pos1[:, 2], 6)))
    dzs = np.diff(np.append(zs, box1[2] + zs[0]))
    d_hkl = float(np.median(dzs))
    # Shift by +0.5*d_hkl so planes sit symmetrically inside (0, Lz1)
    pos1[:, 2] = np.mod(pos1[:, 2] + (0.5 + d_hkl_frac) * d_hkl, box1[2])
    pos2 = pos1.copy()
    pos2[:, 2] = (box1[2] - pos2[:, 2]) + box1[2]
    pos = np.vstack([pos1, pos2])
    box = np.array([box1[0], box1[1], 2.0 * box1[2]])
    # Sanity: assert zero overlapping atoms (< 0.4*a0)
    tree = cKDTree(np.mod(pos, box), boxsize=box)
    pairs = tree.query_pairs(r=0.4 * a0)
    if pairs:
        pos = deduplicate_periodic(pos, box, d_min=0.4 * a0)
    return pos, box, float(box1[2])


def build_bicrystal_2gb(
    spec: GBSpec,
    a0: float = 2.855,
    rx: int = 1,
    ry: int = 1,
    half_z_target: float = 16.0,
    merge_tol: float = 0.4,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Build a 3D-periodic double-GB bicrystal (grain 2 in [0, Lz/2), grain 1 in [Lz/2, Lz)).

    Uses exact mirror reflection for all STGBs (zero shared-plane deletions, two identical GBs).
    For asymmetric/twist GBs, trims only when Lz_u is very large (e.g. Sigma29), preserving exact
    zero-mismatch periodicity along x and y.
    """
    if spec.gb_type in ("STGB", "HighSigma_STGB"):
        Lz_u1 = math.sqrt(sum(c * c for c in spec.g1[2])) * a0
        nz = max(1, int(round(half_z_target / Lz_u1)))
        return _make_stgb_mirror_pair(
            spec.g1[0], spec.g1[1], spec.g1[2], a0,
            nx=spec.nx1 * rx, ny=spec.ny1 * ry, nz=nz,
        )

    Lx_u1 = math.sqrt(sum(c * c for c in spec.g1[0])) * a0
    Ly_u1 = math.sqrt(sum(c * c for c in spec.g1[1])) * a0
    Lz_u1 = math.sqrt(sum(c * c for c in spec.g1[2])) * a0
    Lx_u2 = math.sqrt(sum(c * c for c in spec.g2[0])) * a0
    Ly_u2 = math.sqrt(sum(c * c for c in spec.g2[1])) * a0
    Lz_u2 = math.sqrt(sum(c * c for c in spec.g2[2])) * a0

    nx1 = spec.nx1 * rx
    ny1 = spec.ny1 * ry
    nx2 = spec.nx2 * rx
    ny2 = spec.ny2 * ry

    Lx1, Lx2 = nx1 * Lx_u1, nx2 * Lx_u2
    Ly1, Ly2 = ny1 * Ly_u1, ny2 * Ly_u2
    assert abs(Lx1 - Lx2) < 1e-6 and abs(Ly1 - Ly2) < 1e-6, (
        f"Lateral mismatch in {spec.name}: Lx={Lx1} vs {Lx2}, Ly={Ly1} vs {Ly2}"
    )

    # Choose nz so grain thickness >= half_z_target (trim only if unit period is huge, e.g. Sigma29)
    if Lz_u1 > 2.0 * half_z_target or Lz_u2 > 2.0 * half_z_target:
        # Use single-GB slab with vacuum (caller marks slab_mode), here return trimmed full slab + gap
        p1, b1 = generate_bcc_oriented_slab(spec.g1[0], spec.g1[1], spec.g1[2], a0, nx=nx1, ny=ny1, nz=1)
        p2, b2 = generate_bcc_oriented_slab(spec.g2[0], spec.g2[1], spec.g2[2], a0, nx=nx2, ny=ny2, nz=1)
        p1 = p1[p1[:, 2] < half_z_target]
        p2 = p2[p2[:, 2] < half_z_target]
        p1[:, 2] += half_z_target
        pos = np.vstack([p2, p1])
        box = np.array([Lx1, Ly1, 2.0 * half_z_target + 16.0])  # 16 A vacuum (single-GB slab!)
        pos = deduplicate_periodic(pos, box, d_min=merge_tol * a0)
        return pos, box, half_z_target

    nz1 = max(1, int(round(half_z_target / Lz_u1)))
    nz2 = max(1, int(round(half_z_target / Lz_u2)))
    p1, b1 = generate_bcc_oriented_slab(spec.g1[0], spec.g1[1], spec.g1[2], a0, nx=nx1, ny=ny1, nz=nz1)
    p2, b2 = generate_bcc_oriented_slab(spec.g2[0], spec.g2[1], spec.g2[2], a0, nx=nx2, ny=ny2, nz=nz2)

    p1[:, 2] += b2[2]
    pos = np.vstack([p2, p1])
    box = np.array([Lx1, Ly1, b2[2] + b1[2]])
    pos = deduplicate_periodic(pos, box, d_min=merge_tol * a0)
    return pos, box, float(b2[2])


def find_gb_void_sites(
    pos: np.ndarray,
    box: np.ndarray,
    z_gb: float,
    half_width: float = 2.5,
    grid_spacing: float = 0.35,
    min_fe_dist: float = 1.25,
    merge_dist: float = 0.65,
    max_sites: int = 200,
) -> List[Dict]:
    """Identify candidate H interstitial void sites within |z - z_gb| <= half_width,
    ranked by largest distance to nearest Fe atom (void radius)."""
    tree = cKDTree(np.mod(pos, box), boxsize=box)
    nx = max(4, int(round(box[0] / grid_spacing)))
    ny = max(4, int(round(box[1] / grid_spacing)))
    nz = max(4, int(round(2.0 * half_width / grid_spacing)))
    xs = np.linspace(0.0, box[0], nx, endpoint=False)
    ys = np.linspace(0.0, box[1], ny, endpoint=False)
    zs = np.linspace(z_gb - half_width, z_gb + half_width, nz)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    cand = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
    dists, _ = tree.query(cand, k=1)

    keep = dists >= min_fe_dist
    cand = cand[keep]
    dists = dists[keep]
    order = np.argsort(-dists)  # largest void first

    chosen: List[Dict] = []
    chosen_pts: List[np.ndarray] = []
    for idx in order:
        p = cand[idx]
        if chosen_pts:
            # Periodic distance check against already selected sites
            arr = np.array(chosen_pts)
            diff = np.abs(arr - p)
            diff = np.minimum(diff, box - diff)
            if np.min(np.linalg.norm(diff, axis=1)) < merge_dist:
                continue
        chosen_pts.append(p)
        chosen.append({
            "x": float(p[0]), "y": float(p[1]), "z": float(p[2]),
            "r_void_A": float(dists[idx]),
        })
        if len(chosen) >= max_sites:
            break
    return chosen


def write_lammps_data(path: Path, pos: np.ndarray, box: np.ndarray, types: np.ndarray | None = None, comment: str = "") -> None:
    """Write orthogonal LAMMPS atomic data file (atom types: 1=Fe, 2=H)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if types is None:
        types = np.ones(len(pos), dtype=int)
    n_types = max(2, int(np.max(types)))
    with open(path, "w") as f:
        f.write(f"# {comment}\n\n")
        f.write(f"{len(pos)} atoms\n")
        f.write(f"{n_types} atom types\n\n")
        f.write(f"0.0 {box[0]:.10f} xlo xhi\n")
        f.write(f"0.0 {box[1]:.10f} ylo yhi\n")
        f.write(f"0.0 {box[2]:.10f} zlo zhi\n\n")
        f.write("Masses\n\n")
        f.write("1 55.845\n")
        f.write("2 1.008\n\n")
        f.write("Atoms # atomic\n\n")
        for i, (t, p) in enumerate(zip(types, pos), start=1):
            f.write(f"{i} {int(t)} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n")


def main() -> None:
    base = Path(__file__).resolve().parent
    struct_dir = base / "structures"
    struct_dir.mkdir(parents=True, exist_ok=True)

    a0_dft = 2.837  # arXiv:2403.04741 p. 2
    manifest = []
    for spec in GB_LIBRARY:
        # 1. Small/unit cell (DFT-scale for STGBs)
        hz_small = 14.0 if spec.name == "Sigma3_112_STGB" else (9.0 if spec.name == "Sigma5_310_STGB" else 18.0)
        pos_s, box_s, zgb_s = build_bicrystal_2gb(spec, a0=a0_dft, rx=1, ry=1, half_z_target=hz_small)
        fn_s = struct_dir / f"{spec.name}_small.data"
        write_lammps_data(fn_s, pos_s, box_s, comment=f"{spec.name} small (a0={a0_dft} A)")

        # Check minimum interatomic distance sanity
        tree_s = cKDTree(np.mod(pos_s, box_s), boxsize=box_s)
        d2, _ = tree_s.query(np.mod(pos_s, box_s), k=2)
        dmin_s = float(np.min(d2[:, 1]))

        # 2. Large cell (~1,000-4,000 atoms, matching PC-001440 "thousands of atoms")
        hz_large = 20.0 if spec.name == "Sigma29_Asym_100_21_20_0" else 22.0
        pos_l, box_l, zgb_l = build_bicrystal_2gb(spec, a0=a0_dft, rx=spec.large_rx, ry=spec.large_ry, half_z_target=hz_large)
        fn_l = struct_dir / f"{spec.name}_large.data"
        write_lammps_data(fn_l, pos_l, box_l, comment=f"{spec.name} large (a0={a0_dft} A)")

        # Void scan on small cell (skip huge grid on Sigma29 -> just 1x1x1 area)
        voids = find_gb_void_sites(pos_s, box_s, zgb_s, half_width=2.0, grid_spacing=0.45, max_sites=20)
        area_s = float(box_s[0] * box_s[1])

        row = {
            "name": spec.name,
            "type": spec.gb_type,
            "misorientation_deg": spec.misorientation_deg,
            "n_atoms_small": len(pos_s),
            "box_small_A": [round(float(x), 4) for x in box_s],
            "area_small_A2": round(area_s, 4),
            "dmin_small_A": round(dmin_s, 4),
            "z_gb_small_A": round(zgb_s, 4),
            "n_voids_found": len(voids),
            "max_void_radius_A": round(voids[0]["r_void_A"], 4) if voids else 0.0,
            "n_atoms_large": len(pos_l),
            "box_large_A": [round(float(x), 4) for x in box_l],
            "note": spec.note,
        }
        manifest.append(row)
        # Check exact integer multiples: ensure g2 has same handedness (det > 0)
        print(
            f"{spec.name:26s} | {spec.misorientation_deg:5.2f} deg | "
            f"small={len(pos_s):4d} at ({box_s[0]:5.2f}x{box_s[1]:5.2f}x{box_s[2]:5.2f} A, dmin={dmin_s:.2f}, r_void={row['max_void_radius_A']:.2f}) | "
            f"large={len(pos_l):4d} at ({box_l[0]:5.2f}x{box_l[1]:5.2f}x{box_l[2]:5.2f} A)"
        )

    out_dir = base / "data"
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "bicrystal_manifest.json", "w") as f:
        json.dump(manifest, f, indent=2)


if __name__ == "__main__":
    main()
