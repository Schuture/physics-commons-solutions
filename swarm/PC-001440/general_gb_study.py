"""Stage 2 Open Physics Study for PC-001440: General / Asymmetric / Twist / High-Sigma Fe GBs.

Computes across all 4 open potentials (pace, nqc, wen, kumar) on 1 CPU core:
  1. Full free-surface H-trapping table (8 planes) with full float64 precision (surfaces_cache.json),
     including exact Delta E_Q^FS = E_trap^FS(NQC) - E_trap^FS(PACE).
  2. Ground-state gamma-surface minimization for 7 zero-lateral-mismatch BCC Fe bicrystals:
       Sigma5_310_STGB (36.87 deg), Sigma3_112_STGB (70.53 deg), Sigma5_210_STGB (53.13 deg),
       Sigma5_001_Twist (36.87 deg), Sigma5_Asym_100_430 (36.87 deg),
       Sigma17_410_STGB (28.07 deg), Sigma29_Asym_100_21_20_0 (43.60 deg).
     (Reuses identical pure-Fe PACE ground state for NQC-PACE.)
  3. Site-resolved single-H GB trapping energies E_trap,i^GB and quantum stabilization Delta E_Q,i^GB.
  4. Multi-H decohesion W_sep(Gamma_H), embrittlement potency dW_sep/dGamma_H, and direct test of the
     Rice-Wang NQE identity: W_sep^NQC - W_sep^PACE vs Gamma_H * (Delta E_Q^FS - Delta E_Q^GB).
     Includes cohesive stress sigma_coh(Gamma_H) via UBER + FD on representative coverages.
  5. Finite-size convergence (small -> medium -> large, up to 1,383-3,712 Fe atoms!) and exact
     wall-clock scaling (ms/atom/force-eval) for pace/nqc vs wen/kumar.
  6. Interatomic-distance domain diagnostics (min d_FeFe, min d_FeH, min d_HH) in lieu of unavailable .asi files.
"""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.spatial import cKDTree

from build_bicrystals import deduplicate_periodic, generate_bcc_oriented_slab
from validate_stgb import (
    EV_A2_TO_JM2,
    SURFACE_SPECS,
    _safe_kdtree,
    assemble_2gb_shifted,
    build_stgb_raw_grains,
    compute_surface_props,
    eval_energy,
    find_h_voids_in_gb,
    fit_uber,
    make_lmp,
    relax_atoms,
    validate_bulk,
)

# 7 zero-lateral-mismatch GB specifications (plane1, plane2 normals are z-axes of g1, g2)
STUDY_GBS = [
    {
        "name": "Sigma5_310_STGB",
        "kind": "STGB",
        "angle_deg": 36.87,
        "surf_top": "(310)",
        "surf_bot": "(310)",
        "mirror": True,
        "g1": ((-1, 3, 0), (0, 0, 1), (3, 1, 0)),
        "g2": ((-1, 3, 0), (0, 0, 1), (3, 1, 0)),
        "small": (1, 2, 1, 1, 2, 1),   # 80 Fe, A ~ 50.7 A^2
        "large": (3, 8, 2, 3, 8, 2),   # 1920 Fe
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.5), (0.0, 0.35)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma3_112_STGB",
        "kind": "STGB",
        "angle_deg": 70.53,
        "surf_top": "(112)",
        "surf_bot": "(112)",
        "mirror": True,
        "g1": ((1, -1, 0), (1, 1, -1), (1, 1, 2)),
        "g2": ((1, -1, 0), (1, 1, -1), (1, 1, 2)),
        "small": (2, 1, 2, 2, 1, 2),   # 96 Fe, A ~ 39.2 A^2
        "large": (6, 4, 3, 6, 4, 3),   # 3456 Fe
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.25, 0.5), (0.0, 0.25)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma5_210_STGB",
        "kind": "STGB",
        "angle_deg": 53.13,
        "surf_top": "(210)",
        "surf_bot": "(210)",
        "mirror": True,
        "g1": ((-1, 2, 0), (0, 0, 1), (2, 1, 0)),
        "g2": ((-1, 2, 0), (0, 0, 1), (2, 1, 0)),
        "small": (1, 2, 2, 1, 2, 2),   # 80 Fe, A ~ 35.8 A^2
        "large": (4, 8, 3, 4, 8, 3),   # 3840 Fe (trimmed? ~1920 at nz=2 -> use (4,6,2)=1920!)
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.5), (0.0, 0.35)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma5_001_Twist",
        "kind": "Twist",
        "angle_deg": 36.87,
        "surf_top": "(100)",
        "surf_bot": "(100)",
        "mirror": False,
        "g1": ((2, 1, 0), (-1, 2, 0), (0, 0, 1)),
        "g2": ((2, -1, 0), (1, 2, 0), (0, 0, 1)),
        "small": (1, 1, 5, 1, 1, 5),   # 100 Fe, A ~ 40.1 A^2
        "large": (4, 4, 6, 4, 4, 6),   # 1920 Fe
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.25, 0.5), (0.0, 0.35)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma5_Asym_100_430",
        "kind": "AsymTilt",
        "angle_deg": 36.87,
        "surf_top": "(100)",
        "surf_bot": "(430)",
        "mirror": False,
        "g1": ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
        "g2": ((-3, 4, 0), (0, 0, 1), (4, 3, 0)),
        "small": (5, 2, 5, 1, 2, 1),   # 200 Fe, A ~ 80.2 A^2 (5*a0 x 2*a0)
        "large": (10, 6, 6, 2, 6, 1),  # 1320 Fe (~1,320 atoms)
        "shift_grid": ((0.0, 0.2, 0.4), (0.0, 0.5), (0.2, 0.6)),
        "merge_d_h": 1.0,
    },
    {
        "name": "Sigma17_410_STGB",
        "kind": "HighSigma_STGB",
        "angle_deg": 28.07,
        "surf_top": "(410)",
        "surf_bot": "(410)",
        "mirror": True,
        "g1": ((-1, 4, 0), (0, 0, 1), (4, 1, 0)),
        "g2": ((-1, 4, 0), (0, 0, 1), (4, 1, 0)),
        "small": (1, 2, 1, 1, 2, 1),   # 136 Fe, A ~ 66.0 A^2
        "large": (2, 6, 2, 2, 6, 2),   # 1632 Fe
        "shift_grid": ((0.0, 0.25, 0.5), (0.0, 0.5), (0.0, 0.35)),
        "merge_d_h": 0.95,
    },
    {
        "name": "Sigma29_Asym_100_21_20_0",
        "kind": "HighSigma_AsymTilt",
        "angle_deg": 43.60,
        "surf_top": "(100)",
        "surf_bot": "(430)",   # closest low-index proxy for (21,20,0) ~ (1,1,0) (angle 43.60 deg vs 45 deg (110)!)
        "surf_bot_note": "(110) proxy (43.60 vs 45.0 deg)",
        "mirror": False,
        "g1": ((0, 1, 0), (0, 0, 1), (1, 0, 0)),
        "g2": ((-20, 21, 0), (0, 0, 1), (21, 20, 0)),
        "small": (29, 1, 6, 1, 1, 1),  # trimmed to <15 A each side (~626 Fe, A ~ 232 A^2!)
        "large": (29, 3, 6, 1, 3, 1),  # ~1878 Fe!
        "shift_grid": ((0.0, 0.5), (0.0, 0.5), (0.3, 0.7)),
        "merge_d_h": 1.0,
        "trimmed_slab_hz": 15.0,
    },
]
# Fix Sigma5_210 large to 1440 Fe (clean 4x6x3) & Sigma29 proxy surf_bot to (110)
STUDY_GBS[2]["large"] = (4, 6, 3, 4, 6, 3)
STUDY_GBS[6]["surf_bot"] = "(110)"


def _shift_half_plane(pos: np.ndarray, box: np.ndarray) -> np.ndarray:
    """Shift z by half an interplanar spacing so no atomic plane sits on z=0 / z=Lz."""
    p = pos.copy()
    zs = np.sort(np.unique(np.round(p[:, 2], 5)))
    d_hkl = float(np.median(np.diff(np.append(zs, box[2] + zs[0]))))
    p[:, 2] = np.mod(p[:, 2] + 0.5 * d_hkl, box[2])
    p[:, 2] = np.where(p[:, 2] >= box[2] - 1e-12, 0.0, p[:, 2])
    return p


def build_raw_pair(spec: Dict, a0: float, rep_key: str) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, bool]:
    """Return (pos1, box1, pos2, box2, is_trimmed_slab)."""
    nx1, ny1, nz1, nx2, ny2, nz2 = spec[rep_key]
    if spec["mirror"]:
        p1, b1, _ = build_stgb_raw_grains(*spec["g1"], a0, nx1, ny1, nz1)
        return p1, b1, p1, b1, False
    p1, b1 = generate_bcc_oriented_slab(*spec["g1"], a0, nx1, ny1, nz1)
    p2, b2 = generate_bcc_oriented_slab(*spec["g2"], a0, nx2, ny2, nz2)
    p1 = _shift_half_plane(p1, b1)
    p2 = _shift_half_plane(p2, b2)
    if "trimmed_slab_hz" in spec:
        hz = spec["trimmed_slab_hz"]
        p1 = p1[p1[:, 2] < hz].copy()
        p2 = p2[p2[:, 2] < hz].copy()
        # Flip p2 so its bottom face is near z=0 and interface face is near z=hz
        p2[:, 2] = hz - p2[:, 2]
        b1 = np.array([b1[0], b1[1], hz])
        b2 = np.array([b2[0], b2[1], hz])
        return p1, b1, p2, b2, True
    return p1, b1, p2, b2, False


def find_ground_state_gb(pot_name: str, bulk: Dict, spec: Dict, rep_key: str = "small") -> Dict:
    """Find lowest-energy GB structure over rigid-shift grid (dx, dy, z_gap)."""
    a0 = bulk["a0_A"]
    p1, b1, p2, b2, is_slab = build_raw_pair(spec, a0, rep_key)
    area = float(b1[0] * b1[1])
    dxs, dys, zgaps = spec["shift_grid"]

    best = None
    for min_d_init in (1.60, 1.35):
        if best is not None:
            break
        for dx in dxs:
            for dy in dys:
                for zg in zgaps:
                    if is_slab:
                        vac = 16.0
                        q1 = p1.copy()
                        q1[:, 0] = np.mod(q1[:, 0] + dx * b1[0], b1[0])
                        q1[:, 1] = np.mod(q1[:, 1] + dy * b1[1], b1[1])
                        q1[:, 2] += b2[2] + zg + 0.5 * vac
                        q2 = p2.copy()
                        q2[:, 2] += 0.5 * vac
                        pos = np.vstack([q2, q1])
                        box = np.array([b1[0], b1[1], b2[2] + b1[2] + zg + vac])
                        pbc_str = "p p f"
                        z_gb = float(b2[2] + 0.5 * zg + 0.5 * vac)
                    else:
                        pos, box, z_gb = assemble_2gb_shifted(
                            p1, b1, dx, dy, zg, mirror=spec["mirror"], pos2_in=p2, box2_in=b2
                        )
                        pbc_str = "p p p"

                    # Guard against close-contact MLIP collapse (caught on Sigma3(112) at d=1.16 A -> -3.83 J/m^2!)
                    pw = np.where(np.mod(pos, box) >= box, 0.0, np.mod(pos, box))
                    tree = cKDTree(pw, boxsize=box)
                    d2, _ = tree.query(pw, k=2)
                    if float(np.min(d2[:, 1])) < min_d_init:
                        continue

                    ty = np.ones(len(pos), dtype=int)
                    pe, nb, pr, _ = relax_atoms(
                        pot_name, box, pos, ty, pbc=pbc_str,
                        relax_box_mode=("z" if not is_slab else None),
                        ftol=1e-5, maxiter=350,
                    )
                    prw = np.where(np.mod(pr, nb) >= nb, 0.0, np.mod(pr, nb))
                    tf = cKDTree(prw, boxsize=nb)
                    df2, _ = tf.query(prw, k=2)
                    if float(np.min(df2[:, 1])) < 1.95:
                        continue
                    if is_slab:
                        score = pe / area * EV_A2_TO_JM2
                        gamma = float("nan")
                        dL = float("nan")
                    else:
                        gamma = (pe - len(pos) * bulk["E_coh_eV"]) / (2.0 * area) * EV_A2_TO_JM2
                        if gamma < -0.02:
                            continue
                        score = gamma
                        V_eq = len(pos) * (a0 ** 3) / 2.0
                        dL = (nb[0] * nb[1] * nb[2] - V_eq) / (2.0 * area)
                    if best is None or score < best["score"]:
                        best = {
                            "name": spec["name"], "pot": pot_name, "is_slab": is_slab,
                            "dx": dx, "dy": dy, "z_gap": zg, "n_fe": len(pos),
                            "area": area, "box": nb, "pos": pr, "z_gb": z_gb if is_slab else 0.5 * nb[2],
                            "pe": pe, "score": float(score), "gamma_GB_Jm2": float(gamma),
                            "dL_GB_A": float(dL),
                        }
    assert best is not None, f"No valid shift found for {spec['name']} [{pot_name}]"
    return best


def to_single_gb_slab(gb: Dict, pot_name: str, vac: float = 18.0) -> Tuple[float, np.ndarray, np.ndarray, float]:
    """Convert a 2-GB periodic cell (or existing trimmed slab) into a relaxed single-GB slab (p p f)."""
    pos = gb["pos"].copy()
    box = gb["box"].copy()
    if gb["is_slab"]:
        pe, nb, pr, _ = relax_atoms(pot_name, box, pos, np.ones(len(pos), dtype=int), pbc="p p f", ftol=1e-6, maxiter=500)
        return pe, nb, pr, gb["z_gb"]
    pos[:, 2] = np.mod(pos[:, 2], box[2]) + 0.5 * vac
    box_s = np.array([box[0], box[1], box[2] + vac])
    z_c = 0.5 * box[2] + 0.5 * vac
    pe, nb, pr, _ = relax_atoms(pot_name, box_s, pos, np.ones(len(pos), dtype=int), pbc="p p f", ftol=1e-6, maxiter=500)
    return pe, nb, pr, z_c


def min_pair_distances(pos: np.ndarray, types: np.ndarray, box: np.ndarray) -> Dict[str, float | None]:
    """Domain-of-validity distance diagnostics (replaces unavailable .asi active-set extrapolation)."""
    p_w = np.where(np.mod(pos, box) >= box, 0.0, np.mod(pos, box))
    fe = p_w[types == 1]
    t_fe = cKDTree(fe, boxsize=box)
    d2, _ = t_fe.query(fe, k=2)
    out: Dict[str, float | None] = {"min_d_FeFe": float(np.min(d2[:, 1])), "min_d_FeH": None, "min_d_HH": None}
    h = p_w[types == 2]
    if len(h) >= 1:
        dhf, _ = t_fe.query(h, k=1)
        out["min_d_FeH"] = float(np.min(dhf))
    if len(h) >= 2:
        t_h = cKDTree(h, boxsize=box)
        dh2, _ = t_h.query(h, k=2)
        out["min_d_HH"] = float(np.min(dh2[:, 1]))
    return out


def compute_fast_Wsep(
    pot_name: str,
    box_s: np.ndarray,
    pos_eq: np.ndarray,
    types: np.ndarray,
    pe_eq: float,
    z_c: float,
    area: float,
    do_curve: bool = False,
    ftol: float = 1e-5,
    maxiter: int = 350,
) -> Dict:
    """Compute exact relaxed W_sep = (E_lower + E_upper - E_GB)/A by separating halves cleanly,
    plus rigid W_sep and (optionally) full 11-point cohesive curve for sigma_coh (UBER + FD)."""
    # Split along z_c (with 10 A gap for rigid, separate boxes for relaxed!)
    is_up = pos_eq[:, 2] >= z_c
    is_lo = ~is_up
    p_lo = pos_eq[is_lo].copy()
    t_lo = types[is_lo].copy()
    p_up = pos_eq[is_up].copy()
    t_up = types[is_up].copy()

    # Keep same x, y, generous z box
    b_half = np.array([box_s[0], box_s[1], box_s[2] + 6.0])
    p_lo[:, 2] = p_lo[:, 2] - np.min(p_lo[:, 2]) + 4.0
    p_up[:, 2] = p_up[:, 2] - np.min(p_up[:, 2]) + 4.0

    pe_lo, _, p_lo_r, _ = relax_atoms(pot_name, b_half, p_lo, t_lo, pbc="p p f", ftol=ftol, maxiter=maxiter)
    pe_up, _, p_up_r, _ = relax_atoms(pot_name, b_half, p_up, t_up, pbc="p p f", ftol=ftol, maxiter=maxiter)
    w_rel = (pe_lo + pe_up - pe_eq) / area * EV_A2_TO_JM2

    # Rigid separation (delta = 8 A)
    p_rig = pos_eq.copy()
    p_rig[is_up, 2] += 8.0
    b_rig = np.array([box_s[0], box_s[1], box_s[2] + 10.0])
    pe_rig = eval_energy(pot_name, b_rig, p_rig, types, pbc="p p f")
    w_rig = (pe_rig - pe_eq) / area * EV_A2_TO_JM2

    dists_eq = min_pair_distances(pos_eq, types, box_s)
    res = {
        "W_sep_relax_Jm2": float(w_rel),
        "W_sep_rigid_Jm2": float(w_rig),
        "pe_eq_eV": float(pe_eq),
        "pe_lo_eV": float(pe_lo),
        "pe_up_eV": float(pe_up),
        "n_h_lower": int(np.sum(t_lo == 2)),
        "n_h_upper": int(np.sum(t_up == 2)),
        **dists_eq,
    }

    if do_curve:
        deltas = np.array([0.0, 0.20, 0.40, 0.60, 0.80, 1.00, 1.30, 1.70, 2.30, 3.30, 5.50])
        e_rig_c = []
        e_rel_c = []
        for d in deltas:
            pd = pos_eq.copy()
            pd[is_up, 2] += d
            bd = np.array([box_s[0], box_s[1], box_s[2] + d + 2.0])
            er = eval_energy(pot_name, bd, pd, types, pbc="p p f")
            e_rig_c.append((er - pe_eq) / area * EV_A2_TO_JM2)
            # Relaxed with frozen outer 2.2 A grips
            lmp = make_lmp(pot_name, bd, pd, types, pbc="p p f")
            try:
                zlo = float(np.min(pd[:, 2])) + 2.2
                zhi = float(np.max(pd[:, 2])) - 2.2
                lmp.command(f"region rbot block INF INF INF INF INF {zlo:.6f}")
                lmp.command(f"region rtop block INF INF INF INF {zhi:.6f} INF")
                lmp.command("group gbot region rbot")
                lmp.command("group gtop region rtop")
                lmp.command("group ggrip union gbot gtop")
                lmp.command("fix frz ggrip setforce 0.0 0.0 0.0")
                lmp.command("min_style cg")
                lmp.command("minimize 0.0 1e-5 250 2500")
                pe_rl = float(lmp.get_thermo("pe"))
                e_rel_c.append((pe_rl - pe_eq) / area * EV_A2_TO_JM2)
            finally:
                lmp.close()
        e_rig_c = np.array(e_rig_c)
        e_rel_c = np.array(e_rel_c)
        _, ell_rig, sig_rig = fit_uber(deltas, e_rig_c)
        _, ell_rel, sig_rel = fit_uber(deltas, e_rel_c)
        res.update({
            "sigma_coh_rigid_GPa": sig_rig,
            "sigma_coh_relax_GPa": sig_rel,
            "sigma_coh_relax_FD_GPa": float(np.max(np.gradient(e_rel_c, deltas)) * 10.0),
            "ell_relax_A": ell_rel,
            "deltas_A": deltas.tolist(),
            "e_rigid_Jm2": e_rig_c.tolist(),
            "e_relax_Jm2": e_rel_c.tolist(),
        })
    return res


def main() -> None:
    out_dir = Path(__file__).resolve().parent / "data"
    ckpt_dir = out_dir / "checkpoints"
    out_dir.mkdir(parents=True, exist_ok=True)
    ckpt_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    # 1. Bulk properties (cached)
    bulk_cache = out_dir / "bulk_cache.json"
    if bulk_cache.exists():
        bulks = json.load(open(bulk_cache))
        print("[BULK] Loaded from", bulk_cache)
    else:
        bulks = {}
        for pot in ("pace", "nqc", "wen", "kumar"):
            bulks[pot] = validate_bulk(pot)
            print(f"[BULK {pot:5s}] a0={bulks[pot]['a0_A']:.4f} Ecoh={bulks[pot]['E_coh_eV']:.4f} E_ins_T={bulks[pot]['E_ins_T_eV']:.4f}")
        with open(bulk_cache, "w") as f:
            json.dump(bulks, f, indent=2)

    # 2. Full-precision Free Surfaces (cached to surfaces_cache.json; delete file to recompute)
    surf_cache = out_dir / "surfaces_cache.json"
    if surf_cache.exists():
        surfaces = json.load(open(surf_cache))
        print("\n[SURFACES] Loaded from", surf_cache)
    else:
        print("\n[SURFACES] Computing 8 free surfaces x 4 potentials...")
        surfaces = []
        for sname in ("(100)", "(110)", "(111)", "(112)", "(310)", "(210)", "(410)", "(430)"):
            rs = {}
            for pot in ("pace", "nqc", "wen", "kumar"):
                sp = compute_surface_props(pot, bulks[pot], sname)
                surfaces.append(sp)
                rs[pot] = sp
            print(f"  {sname:6s} | gamma_P={rs['pace']['gamma_FS_Jm2']:.3f} W={rs['wen']['gamma_FS_Jm2']:.3f} K={rs['kumar']['gamma_FS_Jm2']:.3f} | dEQ_FS={rs['nqc']['E_trap_FS_eV']-rs['pace']['E_trap_FS_eV']:+.4f} eV")
        with open(surf_cache, "w") as f:
            json.dump(surfaces, f, indent=2)

    surf_map = {(r["pot"], r["surface"]): r for r in surfaces}

    # 3. Small-cell ground-state GBs, site-resolved dEQ_GB, H-decorated W_sep & cohesive stress
    gb_clean_rows = []
    gb_site_rows = []
    gb_h_rows = []
    gb_curve_store = {}
    large_rows = []
    timing_rows = []

    print("\n=== STAGE 2: 7-GB STUDY (SMALL + LARGE 1,320-3,456 ATOMS) ===")
    for spec in STUDY_GBS:
        gname = spec["name"]
        ckpt_path = ckpt_dir / f"{gname}.json"
        if ckpt_path.exists():
            ck = json.load(open(ckpt_path))
            gb_clean_rows.extend(ck["clean"])
            gb_site_rows.extend(ck["sites"])
            gb_h_rows.extend(ck["h"])
            for k, v in ck["curves"].items():
                parts = k.split("|")
                gb_curve_store[(parts[0], parts[1], int(parts[2][2:]))] = v
            large_rows.extend(ck["large"])
            timing_rows.extend(ck["timing"])
            print(f"\n--- {gname} [LOADED FROM CHECKPOINT] ---")
            continue

        loc_clean, loc_sites, loc_h, loc_large, loc_timing = [], [], [], [], []
        loc_curves: Dict[str, Dict] = {}
        t_gb0 = time.time()
        print(f"\n--- {gname} ({spec['kind']}, {spec['angle_deg']} deg) ---")

        # Find ground-state Fe geometry for pace, wen, kumar (nqc shares exact pace Fe backbone!)
        gs_map: Dict[str, Dict] = {}
        for pot in ("pace", "wen", "kumar"):
            gs = find_ground_state_gb(pot, bulks[pot], spec, rep_key="small")
            gs_map[pot] = gs
        gs_map["nqc"] = dict(gs_map["pace"])
        gs_map["nqc"]["pot"] = "nqc"

        # Single-GB slabs & clean W_sep(0) + sigma_coh(0)
        slabs = {}
        for pot in ("pace", "nqc", "wen", "kumar"):
            if pot == "nqc":
                slabs["nqc"] = slabs["pace"]
            else:
                slabs[pot] = to_single_gb_slab(gs_map[pot], pot)
            pe_s, box_s, pos_s, z_c = slabs[pot]
            area = float(box_s[0] * box_s[1])
            ty_s = np.ones(len(pos_s), dtype=int)
            ws = compute_fast_Wsep(pot, box_s, pos_s, ty_s, pe_s, z_c, area, do_curve=(pot != "nqc"))
            if pot == "nqc":
                ws_p = loc_curves[f"{gname}|pace|nH0"]
                ws["sigma_coh_rigid_GPa"] = ws_p["sigma_coh_rigid_GPa"]
                ws["sigma_coh_relax_GPa"] = ws_p["sigma_coh_relax_GPa"]
                ws["sigma_coh_relax_FD_GPa"] = ws_p["sigma_coh_relax_FD_GPa"]
            else:
                loc_curves[f"{gname}|{pot}|nH0"] = ws
                gb_curve_store[(gname, pot, 0)] = ws

            g_top = surf_map[(pot, spec["surf_top"])]["gamma_FS_Jm2"]
            g_bot = surf_map[(pot, spec["surf_bot"])]["gamma_FS_Jm2"]
            gamma_gb = gs_map[pot]["gamma_GB_Jm2"]
            if gs_map[pot]["is_slab"]:
                gamma_gb = (pe_s - len(pos_s) * bulks[pot]["E_coh_eV"]) / area * EV_A2_TO_JM2 - (g_top + g_bot)
            w_thermo = g_top + g_bot - gamma_gb
            rec = {
                "gb": gname, "kind": spec["kind"], "angle_deg": spec["angle_deg"], "pot": pot,
                "n_fe": len(pos_s), "area_A2": round(area, 3),
                "gamma_GB_Jm2": round(gamma_gb, 4), "dL_GB_A": round(gs_map[pot]["dL_GB_A"], 4),
                "W_sep_relax_Jm2": round(ws["W_sep_relax_Jm2"], 4),
                "W_sep_rigid_Jm2": round(ws["W_sep_rigid_Jm2"], 4),
                "W_sep_thermo_Jm2": round(w_thermo, 4),
                "sigma_coh_rigid_GPa": round(ws.get("sigma_coh_rigid_GPa", float("nan")), 2),
                "sigma_coh_relax_GPa": round(ws.get("sigma_coh_relax_GPa", float("nan")), 2),
                "sigma_coh_relax_FD_GPa": round(ws.get("sigma_coh_relax_FD_GPa", float("nan")), 2),
            }
            loc_clean.append(rec)
            print(
                f"  CLEAN [{pot:5s}] nFe={len(pos_s):3d} gGB={gamma_gb:.3f} "
                f"Wrel={ws['W_sep_relax_Jm2']:.3f} (th={w_thermo:.3f}) Wrig={ws['W_sep_rigid_Jm2']:.3f} "
                f"sig_rel={rec['sigma_coh_relax_GPa']:.1f} sig_rig={rec['sigma_coh_rigid_GPa']:.1f} GPa"
            )

        # Single-H site-resolved trapping distribution (pace & nqc exact same Fe slab!)
        pe_sp, box_sp, pos_sp, z_cp = slabs["pace"]
        n_probe = 12 if gname != "Sigma29_Asym_100_21_20_0" else 8
        voids_p = find_h_voids_in_gb(pos_sp, box_sp, z_cp, n_sites=n_probe, half_w=2.0, merge_d=0.95)
        e_traps_pot: Dict[str, List[float]] = {p: [] for p in ("pace", "nqc")}
        for s_idx, vpt in enumerate(voids_p):
            for pot in ("pace", "nqc"):
                pe_s, box_s, pos_s, _ = slabs[pot]
                pt = np.vstack([pos_s, [vpt]])
                tt = np.append(np.ones(len(pos_s), dtype=int), 2)
                er, _, _, _ = relax_atoms(pot, box_s, pt, tt, pbc="p p f", ftol=1e-5, maxiter=250)
                et = bulks[pot]["E_ins_T_eV"] - (er - pe_s)
                e_traps_pot[pot].append(float(et))
            loc_sites.append({
                "gb": gname, "site_idx": s_idx,
                "x": round(float(vpt[0]), 3), "y": round(float(vpt[1]), 3), "z_rel_gb": round(float(vpt[2] - z_cp), 3),
                "E_trap_pace_eV": round(e_traps_pot["pace"][-1], 4),
                "E_trap_nqc_eV": round(e_traps_pot["nqc"][-1], 4),
                "dEQ_GB_eV": round(e_traps_pot["nqc"][-1] - e_traps_pot["pace"][-1], 4),
            })
        dEQ_list = [n - p for n, p in zip(e_traps_pot["nqc"], e_traps_pot["pace"])]
        dEQ_fs_avg = 0.5 * (
            (surf_map[("nqc", spec["surf_top"])]["E_trap_FS_eV"] - surf_map[("pace", spec["surf_top"])]["E_trap_FS_eV"])
            + (surf_map[("nqc", spec["surf_bot"])]["E_trap_FS_eV"] - surf_map[("pace", spec["surf_bot"])]["E_trap_FS_eV"])
        )
        print(
            f"  SITES ({len(dEQ_list)}): Etrap_P=[{min(e_traps_pot['pace']):.3f},{max(e_traps_pot['pace']):.3f}] "
            f"dEQ_GB mean={np.mean(dEQ_list):+.4f} max={np.max(dEQ_list):+.4f} | "
            f"dEQ_FS_avg={dEQ_fs_avg:+.4f} | RW_pred(dEQ_FS-dEQ_GB_mean)={dEQ_fs_avg-np.mean(dEQ_list):+.4f} eV/H"
        )

        # Multi-H coverage sweep (up to ~0.30 H/A^2 = 3.0 H/nm^2)
        area_p = float(box_sp[0] * box_sp[1])
        target_gammas = [0.08, 0.16, 0.24, 0.30] if gname != "Sigma29_Asym_100_21_20_0" else [0.05, 0.10, 0.15]
        nh_list = []
        for g_t in target_gammas:
            nh = max(1, int(round(g_t * area_p)))
            if nh not in nh_list:
                nh_list.append(nh)
        max_nh = max(nh_list)
        for pot in ("pace", "nqc", "wen", "kumar"):
            pe_s, box_s, pos_s, z_c = slabs[pot]
            area_s = float(box_s[0] * box_s[1])
            voids = find_h_voids_in_gb(pos_s, box_s, z_c, n_sites=max_nh, half_w=2.0, merge_d=spec["merge_d_h"])
            if len(voids) < max_nh:
                voids = find_h_voids_in_gb(pos_s, box_s, z_c, n_sites=max_nh, half_w=2.5, merge_d=0.75)
            for nh in nh_list:
                if nh > len(voids):
                    continue
                pt = np.vstack([pos_s, voids[:nh]])
                tt = np.concatenate([np.ones(len(pos_s), dtype=int), np.full(nh, 2, dtype=int)])
                pe_h, _, pos_h, _ = relax_atoms(pot, box_s, pt, tt, pbc="p p f", ftol=1e-5, maxiter=400)
                gam_h = nh / area_s
                e_trap_avg = bulks[pot]["E_ins_T_eV"] - (pe_h - pe_s) / nh
                do_c = (nh == nh_list[-1] and gname in ("Sigma5_310_STGB", "Sigma3_112_STGB", "Sigma5_Asym_100_430", "Sigma17_410_STGB", "Sigma5_001_Twist"))
                ws_h = compute_fast_Wsep(pot, box_s, pos_h, tt, pe_h, z_c, area_s, do_curve=do_c)
                if do_c:
                    loc_curves[f"{gname}|{pot}|nH{nh}"] = ws_h
                    gb_curve_store[(gname, pot, nh)] = ws_h
                w0 = [r["W_sep_relax_Jm2"] for r in loc_clean if r["gb"] == gname and r["pot"] == pot][0]
                dW = ws_h["W_sep_relax_Jm2"] - w0
                row_h = {
                    "gb": gname, "kind": spec["kind"], "pot": pot,
                    "n_fe": len(pos_s), "n_h": nh, "area_A2": round(area_s, 3),
                    "gamma_H_A2": round(gam_h, 4),
                    "E_trap_GB_avg_eV": round(e_trap_avg, 4),
                    "E_cleaved_avg_eV": round((ws_h["pe_lo_eV"] + ws_h["pe_up_eV"] - pe_s) / nh, 4),
                    "pe_eq_minus_clean_eV": round(ws_h["pe_eq_eV"] - pe_s, 5),
                    "pe_split_minus_clean_eV": round(ws_h["pe_lo_eV"] + ws_h["pe_up_eV"] - pe_s, 5),
                    "W_sep_relax_Jm2": round(ws_h["W_sep_relax_Jm2"], 4),
                    "W_sep_rigid_Jm2": round(ws_h["W_sep_rigid_Jm2"], 4),
                    "dW_sep_Jm2": round(dW, 4),
                    "potency_eV_per_H": round((dW / EV_A2_TO_JM2) / gam_h, 4),
                    "n_h_lower": ws_h["n_h_lower"],
                    "n_h_upper": ws_h["n_h_upper"],
                    "sigma_coh_relax_GPa": round(ws_h["sigma_coh_relax_GPa"], 2) if do_c else None,
                    "sigma_coh_rigid_GPa": round(ws_h["sigma_coh_rigid_GPa"], 2) if do_c else None,
                    "min_d_FeFe_A": round(ws_h["min_d_FeFe"], 3) if ws_h["min_d_FeFe"] else None,
                    "min_d_FeH_A": round(ws_h["min_d_FeH"], 3) if ws_h["min_d_FeH"] else None,
                    "min_d_HH_A": round(ws_h["min_d_HH"], 3) if ws_h["min_d_HH"] else None,
                }
                loc_h.append(row_h)
                print(
                    f"  H [{pot:5s}] nH={nh:2d} Gam={gam_h:.3f}/A^2 | Wrel={ws_h['W_sep_relax_Jm2']:.3f} "
                    f"(dW={dW:+.3f}, pot={row_h['potency_eV_per_H']:+.3f} eV/H) | Etrap={e_trap_avg:.3f} | "
                    f"dHH={row_h['min_d_HH_A']}"
                    + (f" | sig_rel={row_h['sigma_coh_relax_GPa']:.1f}" if do_c else "")
                )

        # 4. LARGE-CELL BENCHMARK (1,320-3,456 Fe atoms!)
        pe_l_pace = nb_l_pace = pr_l_pace = ws_l_pace = None
        for pot in ("pace", "nqc", "wen", "kumar"):
            ref_gs = gs_map[pot]
            p1_l, b1_l, p2_l, b2_l, is_slab_l = build_raw_pair(spec, bulks[pot]["a0_A"], "large")
            area_l = float(b1_l[0] * b1_l[1])
            if is_slab_l:
                dx_l = ref_gs["dx"] * (spec["small"][0] / spec["large"][0])
                dy_l = ref_gs["dy"] * (spec["small"][1] / spec["large"][1])
                vac = 16.0
                q1 = p1_l.copy()
                q1[:, 0] = np.mod(q1[:, 0] + dx_l * b1_l[0], b1_l[0])
                q1[:, 1] = np.mod(q1[:, 1] + dy_l * b1_l[1], b1_l[1])
                q1[:, 2] += b2_l[2] + ref_gs["z_gap"] + 0.5 * vac
                q2 = p2_l.copy()
                q2[:, 2] += 0.5 * vac
                pos_l = np.vstack([q2, q1])
                box_l = np.array([b1_l[0], b1_l[1], b2_l[2] + b1_l[2] + ref_gs["z_gap"] + vac])
                pbc_l = "p p f"
                zc_l = float(b2_l[2] + 0.5 * ref_gs["z_gap"] + 0.5 * vac)
            else:
                # Preserve exact absolute Angstrom rigid shift across unit-cell repeats (nx_s/nx_l, ny_s/ny_l)!
                dx_l = ref_gs["dx"] * (spec["small"][0] / spec["large"][0])
                dy_l = ref_gs["dy"] * (spec["small"][1] / spec["large"][1])
                pos_l, box_l, zc_l = assemble_2gb_shifted(
                    p1_l, b1_l, dx_l, dy_l, ref_gs["z_gap"],
                    mirror=spec["mirror"], pos2_in=p2_l, box2_in=b2_l,
                )
                pos_l[:, 2] = np.mod(pos_l[:, 2], box_l[2]) + 8.0
                box_l = np.array([box_l[0], box_l[1], box_l[2] + 16.0])
                zc_l = zc_l + 8.0
                pbc_l = "p p f"

            ty_l = np.ones(len(pos_l), dtype=int)
            if pot == "nqc":
                pe_l0, nb_l, pr_l, ws_l = pe_l_pace, nb_l_pace, pr_l_pace, ws_l_pace
            else:
                pe_l0, nb_l, pr_l, _ = relax_atoms(pot, box_l, pos_l, ty_l, pbc=pbc_l, ftol=1e-4, maxiter=150)
                ws_l = compute_fast_Wsep(pot, nb_l, pr_l, ty_l, pe_l0, zc_l, area_l, do_curve=False, ftol=1e-4, maxiter=120)
                if pot == "pace":
                    pe_l_pace, nb_l_pace, pr_l_pace, ws_l_pace = pe_l0, nb_l, pr_l, ws_l

            # Steady-state force/energy evaluation timing (separates YAML init from run 0!)
            lmp_t = make_lmp(pot, nb_l, pr_l, ty_l, pbc=pbc_l)
            try:
                lmp_t.command("run 0 post no")
                t_sp0 = time.perf_counter()
                lmp_t.command("run 0 post no")
                lmp_t.command("run 0 post no")
                dt_sp = (time.perf_counter() - t_sp0) / 2.0
            finally:
                lmp_t.close()

            w_h_large = None
            nh_large = 0
            if gname in ("Sigma5_Asym_100_430", "Sigma17_410_STGB") and pot in ("pace", "nqc"):
                nh_large = int(round(0.15 * area_l))
                vl = find_h_voids_in_gb(pr_l, nb_l, zc_l, n_sites=nh_large, half_w=1.8, merge_d=1.05)
                if len(vl) >= nh_large:
                    ptl = np.vstack([pr_l, vl[:nh_large]])
                    ttl = np.concatenate([ty_l, np.full(nh_large, 2, dtype=int)])
                    pe_hl, _, pr_hl, _ = relax_atoms(pot, nb_l, ptl, ttl, pbc=pbc_l, ftol=1e-4, maxiter=100)
                    w_hl_d = compute_fast_Wsep(pot, nb_l, pr_hl, ttl, pe_hl, zc_l, area_l, do_curve=False, ftol=1e-4, maxiter=80)
                    w_h_large = round(w_hl_d["W_sep_relax_Jm2"], 4)

            loc_large.append({
                "gb": gname, "pot": pot, "n_fe": len(pos_l), "area_A2": round(area_l, 2),
                "W_sep_relax_0_Jm2": round(ws_l["W_sep_relax_Jm2"], 4),
                "W_sep_rigid_0_Jm2": round(ws_l["W_sep_rigid_Jm2"], 4),
                "nh_large": nh_large, "W_sep_H_large_Jm2": w_h_large,
                "ms_per_atom_eval": round(1e3 * dt_sp / len(pos_l), 4),
            })
            loc_timing.append({"gb": gname, "pot": pot, "n_fe": len(pos_l), "ms_per_eval": round(1e3 * dt_sp, 2), "ms_per_atom": round(1e3 * dt_sp / len(pos_l), 4)})
            print(
                f"  LARGE [{pot:5s}] nFe={len(pos_l):4d} Wrel0={ws_l['W_sep_relax_Jm2']:.3f} "
                f"({1e3*dt_sp/len(pos_l):.3f} ms/at)"
                + (f" | Wrel(nH={nh_large})={w_h_large}" if w_h_large is not None else "")
            )

        with open(ckpt_path, "w") as f:
            json.dump({
                "clean": loc_clean, "sites": loc_sites, "h": loc_h,
                "curves": loc_curves, "large": loc_large, "timing": loc_timing,
            }, f, indent=2)
        print(f"  [CKPT] {gname} saved in {time.time() - t_gb0:.1f} s")
        gb_clean_rows.extend(loc_clean)
        gb_site_rows.extend(loc_sites)
        gb_h_rows.extend(loc_h)
        large_rows.extend(loc_large)
        timing_rows.extend(loc_timing)

    # Save CSVs & JSON
    for fn, rows in [
        ("gb_clean_summary.csv", gb_clean_rows),
        ("gb_site_dEQ.csv", gb_site_rows),
        ("gb_h_decohesion.csv", gb_h_rows),
        ("gb_large_cells.csv", large_rows),
        ("timing_scaling.csv", timing_rows),
    ]:
        if rows:
            with open(out_dir / fn, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
                w.writeheader()
                w.writerows(rows)

    curves_json = {f"{k[0]}|{k[1]}|nH{k[2]}": v for k, v in gb_curve_store.items()}
    with open(out_dir / "general_gb_results.json", "w") as f:
        json.dump({
            "elapsed_s": round(time.time() - t_start, 1),
            "bulk": bulks,
            "surfaces": surfaces,
            "gb_clean": gb_clean_rows,
            "gb_h_decohesion": gb_h_rows,
            "gb_large_cells": large_rows,
            "timing": timing_rows,
            "curves": curves_json,
        }, f, indent=2)
    print(f"\nDONE in {time.time() - t_start:.1f} s -> {out_dir}")


if __name__ == "__main__":
    main()
