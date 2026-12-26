"""LAMMPS helpers, bulk T reference, crystallographic facets and void seeds.

Calling this file checks the posted bulk reference. The single-H surface
search is now in search.py. All paths are relative to this package.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, Tuple

import numpy as np
from scipy.spatial import cKDTree

from build_bicrystals import generate_bcc_oriented_slab

EV_A2_TO_JM2 = 16.02176634
EV_A3_TO_GPA = 160.2176634

ROOT = Path(__file__).resolve().parents[1]
POTENTIALS = {
    "pace": ("pace", str(ROOT / ".tmp/pace_weights/output_potential.yace")),
    "nqc": ("pace", str(ROOT / ".tmp/pace_weights/FeH_NQC_PACE.yace")),
    "wen": ("eam/fs", str(ROOT / ".tmp/pc01440/potentials/FeH_Wen.eam.fs")),
    "kumar": ("eam/fs", str(ROOT / ".tmp/pc01440/potentials/Fe_H_Kumar2023.eam.fs")),
}


def _safe_kdtree(pos: np.ndarray, box: np.ndarray) -> cKDTree:
    """Build periodic cKDTree avoiding IEEE-754 np.mod(-1e-17, L) == L boundary crash."""
    p = np.mod(pos, box)
    p = np.where(p >= box, 0.0, p)
    return cKDTree(p, boxsize=box)


def make_lmp(pot_name: str, box: np.ndarray, pos: np.ndarray, types: np.ndarray, pbc: str = "p p p"):
    """Create quiet, single-threaded LAMMPS instance loaded with atoms and potential."""
    from lammps import lammps
    style, path = POTENTIALS[pot_name]
    lmp = lammps(cmdargs=["-log", "none", "-screen", "none"])
    lmp.commands_list([
        "units metal",
        "dimension 3",
        f"boundary {pbc}",
        "atom_style atomic",
        "atom_modify map yes",
        f"region box block 0.0 {box[0]:.12f} 0.0 {box[1]:.12f} 0.0 {box[2]:.12f}",
        "create_box 2 box",
        "mass 1 55.845",
        "mass 2 1.008",
    ])
    # Batch create atoms cleanly via numpy ctypes
    n = len(pos)
    c_types = (types.astype(np.int32)).tolist()
    c_pos = pos.astype(np.float64).ravel().tolist()
    lmp.create_atoms(n, list(range(1, n + 1)), c_types, c_pos)
    if style == "pace":
        lmp.commands_list([
            "pair_style pace",
            f'pair_coeff * * "{path}" Fe H',
        ])
    else:
        lmp.commands_list([
            "pair_style eam/fs",
            f'pair_coeff * * "{path}" Fe H',
        ])
    lmp.commands_list([
        "neighbor 2.0 bin",
        "neigh_modify every 1 delay 0 check yes",
    ])
    return lmp


def eval_energy(pot_name: str, box: np.ndarray, pos: np.ndarray, types: np.ndarray, pbc: str = "p p p") -> float:
    lmp = make_lmp(pot_name, box, pos, types, pbc=pbc)
    try:
        lmp.command("run 0 post no")
        return float(lmp.get_thermo("pe"))
    finally:
        lmp.close()


def relax_atoms(
    pot_name: str,
    box: np.ndarray,
    pos: np.ndarray,
    types: np.ndarray,
    pbc: str = "p p p",
    relax_box_mode: str | None = None,  # None | 'iso' | 'z' | 'aniso'
    ftol: float = 1e-6,
    maxiter: int = 1000,
) -> Tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Minimize energy; returns (pe, new_box, new_pos, stress_GPa_6)."""
    lmp = make_lmp(pot_name, box, pos, types, pbc=pbc)
    try:
        if relax_box_mode == "iso":
            lmp.command("fix br all box/relax iso 0.0 vmax 0.002")
        elif relax_box_mode == "z":
            lmp.command("fix br all box/relax z 0.0 vmax 0.002")
        elif relax_box_mode == "aniso":
            lmp.command("fix br all box/relax aniso 0.0 vmax 0.002")
        lmp.command("min_style cg")
        lmp.command(f"minimize 0.0 {ftol} {maxiter} {maxiter * 10}")
        pe = float(lmp.get_thermo("pe"))
        # Extract box & positions
        xlo, xhi = float(lmp.get_thermo("xlo")), float(lmp.get_thermo("xhi"))
        ylo, yhi = float(lmp.get_thermo("ylo")), float(lmp.get_thermo("yhi"))
        zlo, zhi = float(lmp.get_thermo("zlo")), float(lmp.get_thermo("zhi"))
        new_box = np.array([xhi - xlo, yhi - ylo, zhi - zlo], dtype=float)
        # Gather by id so order matches input
        x_arr = lmp.numpy.extract_atom("x")
        id_arr = lmp.numpy.extract_atom("id")
        new_pos = np.empty_like(pos)
        for k in range(len(pos)):
            idx = int(id_arr[k]) - 1
            new_pos[idx] = x_arr[k] - np.array([xlo, ylo, zlo])
        # Stress in bar -> GPa (negative of pressure = Cauchy stress, so tension > 0)
        # LAMMPS pzz > 0 is compression, so sigma_zz = -pzz
        stress_gpa = np.array([
            -float(lmp.get_thermo("pxx")),
            -float(lmp.get_thermo("pyy")),
            -float(lmp.get_thermo("pzz")),
            -float(lmp.get_thermo("pxy")),
            -float(lmp.get_thermo("pxz")),
            -float(lmp.get_thermo("pyz")),
        ]) * 1e-4
        return pe, new_box, new_pos, stress_gpa
    finally:
        lmp.close()


def validate_bulk(pot_name: str) -> Dict:
    # Start near a0=2.855 A, 4x4x4 supercell (128 Fe)
    pos0, box0 = generate_bcc_oriented_slab((1, 0, 0), (0, 1, 0), (0, 0, 1), 2.855, 4, 4, 4)
    types0 = np.ones(len(pos0), dtype=int)
    pe_fe, box_eq, pos_eq, _ = relax_atoms(pot_name, box0, pos0, types0, relax_box_mode="iso")
    a0 = float(box_eq[0] / 4.0)
    e_coh = pe_fe / len(pos0)

    # Isolated H2 molecule (r=0.750 A — NQC-PACE anchor!)
    h2_box = np.array([15.0, 15.0, 15.0])
    h2_pos = np.array([[7.5, 7.5, 7.5], [7.5, 7.5, 8.25]])
    pe_h2_075 = eval_energy(pot_name, h2_box, h2_pos, np.array([2, 2], dtype=int))
    pe_h2_rel, _, h2_rel_pos, _ = relax_atoms(pot_name, h2_box, h2_pos, np.array([2, 2], dtype=int))
    r_h2 = float(np.linalg.norm(h2_rel_pos[1] - h2_rel_pos[0]))

    # Bulk H in T site (0.5, 0.25, 0)*a0 and O site (0.5, 0.5, 0)*a0
    pos_T = np.vstack([pos_eq, [[2.5 * a0, 2.25 * a0, 2.0 * a0]]])
    pos_O = np.vstack([pos_eq, [[2.5 * a0, 2.5 * a0, 2.0 * a0]]])
    ty_H = np.append(types0, 2)
    pe_T, _, _, _ = relax_atoms(pot_name, box_eq, pos_T, ty_H)
    pe_O, _, _, _ = relax_atoms(pot_name, box_eq, pos_O, ty_H)
    e_ins_T = pe_T - pe_fe
    e_ins_O = pe_O - pe_fe
    e_sol_T_halfH2 = e_ins_T - 0.5 * pe_h2_rel
    dE_OT = e_ins_O - e_ins_T

    return {
        "pot": pot_name,
        "a0_A": a0,
        "E_coh_eV": e_coh,
        "E_H2_0p75_eV": pe_h2_075,
        "E_H2_rel_eV": pe_h2_rel,
        "r_H2_A": r_h2,
        "E_ins_T_eV": e_ins_T,
        "E_ins_O_eV": e_ins_O,
        "E_sol_T_eV": e_sol_T_halfH2,
        "dE_OT_eV": dE_OT,
    }


# ---------------------------------------------------------------------------
# Orientation matrices and repeats of the separate single-H facet tests
# ---------------------------------------------------------------------------

SURFACE_SPECS = {
    "(100)": ((1, 0, 0), (0, 1, 0), (0, 0, 1), 3, 3, 6),
    "(110)": ((0, 0, 1), (1, -1, 0), (1, 1, 0), 3, 2, 4),
    "(111)": ((1, -1, 0), (1, 1, -2), (1, 1, 1), 2, 1, 4),
    "(112)": ((1, -1, 0), (1, 1, -1), (1, 1, 2), 2, 2, 3),
    "(310)": ((-1, 3, 0), (0, 0, 1), (3, 1, 0), 1, 3, 2),
    "(210)": ((-1, 2, 0), (0, 0, 1), (2, 1, 0), 1, 3, 3),
    "(410)": ((-1, 4, 0), (0, 0, 1), (4, 1, 0), 1, 3, 2),
    "(430)": ((-3, 4, 0), (0, 0, 1), (4, 3, 0), 1, 3, 1),
}


def build_stgb_raw_grains(
    e1: Tuple[int, int, int],
    e2: Tuple[int, int, int],
    e3: Tuple[int, int, int],
    a0: float,
    nx: int,
    ny: int,
    nz: int,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Generate a single grain slab with planes shifted symmetrically off z=0 and z=Lz1.
    Returns (pos1, box1, d_hkl)."""
    pos1, box1 = generate_bcc_oriented_slab(e1, e2, e3, a0, nx=nx, ny=ny, nz=nz)
    zs = np.sort(np.unique(np.round(pos1[:, 2], 6)))
    dzs = np.diff(np.append(zs, box1[2] + zs[0]))
    d_hkl = float(np.median(dzs))
    pos1[:, 2] = np.mod(pos1[:, 2] + 0.5 * d_hkl, box1[2])
    return pos1, box1, d_hkl


def assemble_2gb_shifted(
    pos1: np.ndarray,
    box1: np.ndarray,
    dx_frac: float,
    dy_frac: float,
    z_gap: float,
    mirror: bool = True,
    pos2_in: np.ndarray | None = None,
    box2_in: np.ndarray | None = None,
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Assemble 2-GB periodic cell with relative in-plane shift (dx, dy) and normal gap z_gap per GB."""
    if mirror:
        p2 = pos1.copy()
        p2[:, 2] = box1[2] - p2[:, 2]
        Lz2 = box1[2]
    else:
        assert pos2_in is not None and box2_in is not None
        p2 = pos2_in.copy()
        Lz2 = box2_in[2]

    p1 = pos1.copy()
    p1[:, 0] = np.mod(p1[:, 0] + dx_frac * box1[0], box1[0])
    p1[:, 1] = np.mod(p1[:, 1] + dy_frac * box1[1], box1[1])
    p1[:, 2] += Lz2 + z_gap
    p2[:, 2] += 0.5 * z_gap
    pos = np.vstack([p2, p1])
    box = np.array([box1[0], box1[1], Lz2 + box1[2] + 2.0 * z_gap])
    return pos, box, float(Lz2 + z_gap)


def find_h_voids_in_gb(pos: np.ndarray, box: np.ndarray, z_gb: float, n_sites: int, half_w: float = 1.6, merge_d: float = 1.0) -> np.ndarray:
    """Rank interstitial voids near z = z_gb by distance to nearest Fe atom."""
    tree = _safe_kdtree(pos, box)
    nx = max(8, int(round(box[0] / 0.25)))
    ny = max(8, int(round(box[1] / 0.25)))
    nz = max(8, int(round(2.0 * half_w / 0.25)))
    xs = np.linspace(0.0, box[0], nx, endpoint=False)
    ys = np.linspace(0.0, box[1], ny, endpoint=False)
    zs = np.linspace(z_gb - half_w, z_gb + half_w, nz)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    cand = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
    dists, _ = tree.query(cand, k=1)
    order = np.argsort(-dists)
    chosen = []
    for idx in order:
        if dists[idx] < 1.25:
            break
        p = cand[idx]
        if chosen:
            arr = np.array(chosen)
            df = np.abs(arr - p)
            df = np.minimum(df, box - df)
            if np.min(np.linalg.norm(df, axis=1)) < merge_d:
                continue
        chosen.append(p)
        if len(chosen) >= n_sites:
            break
    return np.array(chosen)



if __name__ == "__main__":
    cached = json.loads((Path(__file__).parent/"data/bulk_cache.json").read_text())
    for pot, old in cached.items():
        row = validate_bulk(pot)
        print(json.dumps(row))
        for k, val in row.items():
            if k != "pot":
                assert abs(val - old[k]) < 5e-6, (pot, k, val, old[k])
