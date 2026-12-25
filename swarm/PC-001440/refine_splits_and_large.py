"""Refine two subtle Stage 2 issues cleanly and fast without re-running unaffected steps:

1. Equilibrium (balanced) H partition on cleavage for all 7 small GBs x 4 potentials:
   Replaces kinematic z_c cleavage (which dumped (6,0), (8,0), (10,5) H atoms onto a single surface!)
   with minimum-energy balanced partitioning between the two newly created surfaces (checking
   balanced (floor(n/2), ceil(n/2)), (ceil(n/2), floor(n/2)) when odd, AND kinematic z_c split,
   taking lowest E_lo + E_up — faithful to Van der Ven-Ceder Eq. 2!). Also records min d_HH on
   both cleaved half-slabs to verify zero spurious H2 dimerization.

2. Exact absolute-shift scaling for all 7 large cells (1,320-1,920 Fe atoms):
   Fixes fractional dx_l = dx * (nx_small / nx_large), dy_l = dy * (ny_small / ny_large)
   and upgrades Sigma5_210 large to (4,6,3) = 1,440 Fe atoms, asserting min_d_FeFe >= 1.95 A.
   Also recomputes steady-state timing_scaling.csv and updates general_gb_results.json + CSVs.
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.spatial import cKDTree

from general_gb_study import (
    STUDY_GBS,
    build_raw_pair,
    compute_fast_Wsep,
    find_ground_state_gb,
    min_pair_distances,
    to_single_gb_slab,
)
from validate_stgb import (
    EV_A2_TO_JM2,
    assemble_2gb_shifted,
    find_h_voids_in_gb,
    make_lmp,
    relax_atoms,
)


def place_extra_h_on_surface(
    fe_pos: np.ndarray,
    h_existing: np.ndarray,
    n_add: int,
    box: np.ndarray,
    side: str,  # "top" (for lower half) or "bot" (for upper half)
) -> np.ndarray:
    """Place n_add H atoms onto open adsorption sites of a cleaved half-slab surface,
    maximizing distance to existing H atoms while keeping 1.45 <= d_FeH <= 2.25 A."""
    if n_add == 0:
        return h_existing.copy()
    fe_w = np.where(np.mod(fe_pos, box) >= box, 0.0, np.mod(fe_pos, box))
    t_fe = cKDTree(fe_w, boxsize=box)
    nx = max(10, int(round(box[0] / 0.45)))
    ny = max(6, int(round(box[1] / 0.45)))
    xs = np.linspace(0.0, box[0], nx, endpoint=False)
    ys = np.linspace(0.0, box[1], ny, endpoint=False)
    if side == "top":
        z0 = float(np.max(fe_pos[:, 2]))
        zs = np.array([z0 + 0.35, z0 + 0.75, z0 + 1.15, z0 + 1.50])
    else:
        z0 = float(np.min(fe_pos[:, 2]))
        zs = np.array([z0 - 0.35, z0 - 0.75, z0 - 1.15, z0 - 1.50])
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    cand = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
    cand_w = cand.copy()
    cand_w[:, 0] = np.mod(cand_w[:, 0], box[0])
    cand_w[:, 1] = np.mod(cand_w[:, 1], box[1])
    cand_w[:, 2] = np.clip(cand_w[:, 2], 0.01, box[2] - 0.01)
    d_fe, _ = t_fe.query(cand_w, k=1)
    ok = (d_fe >= 1.45) & (d_fe <= 2.25)
    cand = cand[ok]
    d_fe = d_fe[ok]
    chosen = list(h_existing) if len(h_existing) > 0 else []
    for _ in range(n_add):
        if len(chosen) > 0:
            arr = np.array(chosen)
            diff = np.abs(cand[:, None, :] - arr[None, :, :])
            diff[:, :, 0] = np.minimum(diff[:, :, 0], box[0] - diff[:, :, 0])
            diff[:, :, 1] = np.minimum(diff[:, :, 1], box[1] - diff[:, :, 1])
            d_hh = np.min(np.linalg.norm(diff, axis=2), axis=1)
            # Prefer d_HH large and d_FeH near 1.75 A
            score = np.minimum(d_hh, 3.0) - 0.5 * np.abs(d_fe - 1.75)
        else:
            score = -np.abs(d_fe - 1.75)
        idx = int(np.argmax(score))
        chosen.append(cand[idx].copy())
    return np.array(chosen)


def eval_split(
    pot: str,
    b_half: np.ndarray,
    fe_lo: np.ndarray,
    fe_up: np.ndarray,
    h_lo: np.ndarray,
    h_up: np.ndarray,
    ftol: float = 1e-5,
    maxiter: int = 350,
) -> Tuple[float, float, Dict]:
    p_lo = np.vstack([fe_lo, h_lo]) if len(h_lo) > 0 else fe_lo.copy()
    t_lo = np.concatenate([np.ones(len(fe_lo), dtype=int), np.full(len(h_lo), 2, dtype=int)])
    p_up = np.vstack([fe_up, h_up]) if len(h_up) > 0 else fe_up.copy()
    t_up = np.concatenate([np.ones(len(fe_up), dtype=int), np.full(len(h_up), 2, dtype=int)])
    pe_lo, _, pr_lo, _ = relax_atoms(pot, b_half, p_lo, t_lo, pbc="p p f", ftol=ftol, maxiter=maxiter)
    pe_up, _, pr_up, _ = relax_atoms(pot, b_half, p_up, t_up, pbc="p p f", ftol=ftol, maxiter=maxiter)
    d_lo = min_pair_distances(pr_lo, t_lo, b_half)
    d_up = min_pair_distances(pr_up, t_up, b_half)
    return float(pe_lo), float(pe_up), {
        "n_lo": len(h_lo), "n_up": len(h_up),
        "dHH_lo": d_lo["min_d_HH"], "dHH_up": d_up["min_d_HH"],
        "dFeH_lo": d_lo["min_d_FeH"], "dFeH_up": d_up["min_d_FeH"],
    }


def balanced_Wsep(
    pot: str,
    box_s: np.ndarray,
    pos_eq: np.ndarray,
    types: np.ndarray,
    pe_eq: float,
    z_c: float,
    area: float,
    pe_lo_clean: float,
    pe_up_clean: float,
    ftol: float = 1e-5,
    maxiter: int = 350,
) -> Dict:
    """Compute thermodynamic equilibrium W_sep by comparing balanced (n//2, n-n//2)
    (plus flipped if odd) cleavage partitions, picking the lowest pe_lo + pe_up."""
    fe_all = pos_eq[types == 1]
    h_all = pos_eq[types == 2]
    n_h = len(h_all)

    is_fe_up = fe_all[:, 2] >= z_c
    fe_lo = fe_all[~is_fe_up].copy()
    fe_up = fe_all[is_fe_up].copy()
    z_lo_shift = 4.0 - float(np.min(fe_lo[:, 2]))
    z_up_shift = 4.0 - float(np.min(fe_up[:, 2]))
    fe_lo[:, 2] += z_lo_shift
    fe_up[:, 2] += z_up_shift
    b_half = np.array([box_s[0], box_s[1], box_s[2] + 8.0])

    # Sort H atoms by z so lower H stay with lower half and upper H stay with upper half
    order = np.argsort(h_all[:, 2])
    h_sorted = h_all[order]

    # Candidate counts (n_lo, n_up)
    cands = [(n_h // 2, n_h - n_h // 2)]
    if n_h % 2 == 1:
        cands.append((n_h - n_h // 2, n_h // 2))
    # For asymmetric surfaces, keeping kinematic cut only when balanced is already checked is cleaner,
    # also test placing all excess H directly on surface sites if transferred!
    best = None
    for n_lo, n_up in cands:
        h_lo_raw = h_sorted[:n_lo].copy()
        h_up_raw = h_sorted[n_lo:].copy()
        h_lo_raw[:, 2] += z_lo_shift
        h_up_raw[:, 2] += z_up_shift
        # Keep H atoms already close to their assigned surface (within 2.0 A of face), re-seat any far ones
        z_lo_face = float(np.max(fe_lo[:, 2]))
        z_up_face = float(np.min(fe_up[:, 2]))
        keep_lo = h_lo_raw[h_lo_raw[:, 2] <= z_lo_face + 1.85] if len(h_lo_raw) else np.empty((0, 3))
        add_lo = n_lo - len(keep_lo)
        h_lo = place_extra_h_on_surface(fe_lo, keep_lo, add_lo, b_half, "top") if add_lo > 0 else keep_lo

        keep_up = h_up_raw[h_up_raw[:, 2] >= z_up_face - 1.85] if len(h_up_raw) else np.empty((0, 3))
        add_up = n_up - len(keep_up)
        h_up = place_extra_h_on_surface(fe_up, keep_up, add_up, b_half, "bot") if add_up > 0 else keep_up

        pe_lo, pe_up, meta = eval_split(pot, b_half, fe_lo, fe_up, h_lo, h_up, ftol=ftol, maxiter=maxiter)
        tot = pe_lo + pe_up
        if best is None or tot < best[0]:
            best = (tot, pe_lo, pe_up, meta)

    tot, pe_lo, pe_up, meta = best
    w_rel = (tot - pe_eq) / area * EV_A2_TO_JM2
    return {
        "W_sep_relax_Jm2": float(w_rel),
        "pe_lo_eV": float(pe_lo),
        "pe_up_eV": float(pe_up),
        "pe_eq_eV": float(pe_eq),
        **meta,
    }


def main() -> None:
    t0 = time.time()
    out_dir = Path(__file__).resolve().parent / "data"
    ckpt_dir = out_dir / "checkpoints"
    bulks = json.load(open(out_dir / "bulk_cache.json"))
    surfs = json.load(open(out_dir / "surfaces_cache.json"))

    all_clean, all_sites, all_h, all_large, all_timing = [], [], [], [], []
    all_curves = {}

    # Double-check Sigma5_210 large is (4, 6, 3) = 1,440 Fe
    assert STUDY_GBS[2]["large"] == (4, 6, 3, 4, 6, 3)

    for spec in STUDY_GBS:
        gname = spec["name"]
        ck_path = ckpt_dir / f"{gname}.json"
        if not ck_path.exists():
            print(f"\n=== SKIPPING {gname} (no checkpoint yet) ===")
            continue
        ck = json.load(open(ck_path))
        print(f"\n=== REFINING {gname} ===")

        # Recover exact small-cell ground states for pace, wen, kumar (nqc == pace)
        gs_map: Dict[str, Dict] = {}
        slabs = {}
        clean_half_pe = {}
        for pot in ("pace", "wen", "kumar"):
            gs = find_ground_state_gb(pot, bulks[pot], spec, rep_key="small")
            gs_map[pot] = gs
            slabs[pot] = to_single_gb_slab(gs, pot)
            pe_s, box_s, pos_s, z_c = slabs[pot]
            ws0 = compute_fast_Wsep(pot, box_s, pos_s, np.ones(len(pos_s), dtype=int), pe_s, z_c, float(box_s[0] * box_s[1]))
            clean_half_pe[pot] = (ws0["pe_lo_eV"], ws0["pe_up_eV"])
            print(f"  GS [{pot:5s}] shift=({gs['dx']},{gs['dy']},{gs['z_gap']}) W0={ws0['W_sep_relax_Jm2']:.3f}")
        gs_map["nqc"] = dict(gs_map["pace"])
        slabs["nqc"] = slabs["pace"]
        clean_half_pe["nqc"] = clean_half_pe["pace"]

        # 1. Re-evaluate H-decorated W_sep with balanced equilibrium cleavage!
        new_h_rows = []
        w0_map = {r["pot"]: r["W_sep_relax_Jm2"] for r in ck["clean"]}
        old_h_map = {(r["pot"], int(r["n_h"])): r for r in ck["h"]}
        for pot in ("pace", "nqc", "wen", "kumar"):
            pe_s, box_s, pos_s, z_c = slabs[pot]
            area_s = float(box_s[0] * box_s[1])
            nhs = sorted([int(r["n_h"]) for r in ck["h"] if r["pot"] == pot])
            if not nhs:
                continue
            max_nh = max(nhs)
            voids = find_h_voids_in_gb(pos_s, box_s, z_c, n_sites=max_nh, half_w=2.0, merge_d=spec["merge_d_h"])
            if len(voids) < max_nh:
                voids = find_h_voids_in_gb(pos_s, box_s, z_c, n_sites=max_nh, half_w=2.5, merge_d=0.75)
            for nh in nhs:
                pt = np.vstack([pos_s, voids[:nh]])
                tt = np.concatenate([np.ones(len(pos_s), dtype=int), np.full(nh, 2, dtype=int)])
                pe_h, _, pos_h, _ = relax_atoms(pot, box_s, pt, tt, pbc="p p f", ftol=1e-5, maxiter=400)
                bw = balanced_Wsep(pot, box_s, pos_h, tt, pe_h, z_c, area_s, *clean_half_pe[pot])
                # Also keep kinematic W_sep from old checkpoint for transparent comparison!
                row_old = dict(old_h_map[(pot, nh)])
                w_kin = row_old["W_sep_relax_Jm2"]
                w_bal = bw["W_sep_relax_Jm2"]
                # Use balanced equilibrium W_sep whenever it is strictly lower (true min-energy partition!)
                if w_bal <= w_kin + 1e-6:
                    w_eq = w_bal
                    pe_split = bw["pe_lo_eV"] + bw["pe_up_eV"] - pe_s
                    n_lo, n_up = bw["n_lo"], bw["n_up"]
                    dhh_cl = min([x for x in (bw["dHH_lo"], bw["dHH_up"]) if x is not None], default=None)
                    dfeh_cl = min([x for x in (bw["dFeH_lo"], bw["dFeH_up"]) if x is not None], default=None)
                    part_src = "balanced"
                else:
                    w_eq = w_kin
                    pe_split = row_old["pe_split_minus_clean_eV"]
                    n_lo, n_up = row_old["n_h_lower"], row_old["n_h_upper"]
                    dhh_cl = None
                    dfeh_cl = None
                    part_src = "kinematic"
                dW = w_eq - w0_map[pot]
                gam = nh / area_s
                row_old.update({
                    "W_sep_kinematic_Jm2": round(w_kin, 4),
                    "W_sep_balanced_Jm2": round(w_bal, 4),
                    "W_sep_relax_Jm2": round(w_eq, 4),
                    "partition_used": part_src,
                    "n_h_lower": n_lo,
                    "n_h_upper": n_up,
                    "pe_eq_minus_clean_eV": round(pe_h - pe_s, 5),
                    "pe_split_minus_clean_eV": round(pe_split, 5),
                    "E_cleaved_avg_eV": round(pe_split / nh, 4),
                    "dW_sep_Jm2": round(dW, 4),
                    "potency_eV_per_H": round((dW / EV_A2_TO_JM2) / gam, 4),
                    "cleaved_min_d_HH_A": round(dhh_cl, 3) if dhh_cl is not None else None,
                    "cleaved_min_d_FeH_A": round(dfeh_cl, 3) if dfeh_cl is not None else None,
                })
                new_h_rows.append(row_old)
                print(
                    f"  H [{pot:5s}] nH={nh:2d} | kin={w_kin:.3f} bal={w_bal:.3f} -> {w_eq:.3f} ({part_src},{n_lo}/{n_up}) "
                    f"| dHH_cl={row_old['cleaved_min_d_HH_A']}"
                )

        # 2. Re-run LARGE cells with exact absolute lateral shifts!
        new_large, new_timing = [], []
        pe_l_pace = nb_l_pace = pr_l_pace = ws_l_pace = None
        for pot in ("pace", "nqc", "wen", "kumar"):
            ref_gs = gs_map[pot]
            p1_l, b1_l, p2_l, b2_l, is_slab_l = build_raw_pair(spec, bulks[pot]["a0_A"], "large")
            area_l = float(b1_l[0] * b1_l[1])
            dx_l = ref_gs["dx"] * (spec["small"][0] / spec["large"][0])
            dy_l = ref_gs["dy"] * (spec["small"][1] / spec["large"][1])
            if is_slab_l:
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
                assert ws_l["min_d_FeFe"] >= 1.95, f"Fe-Fe collapse on large {gname} [{pot}]: {ws_l['min_d_FeFe']}"
                if pot == "pace":
                    pe_l_pace, nb_l_pace, pr_l_pace, ws_l_pace = pe_l0, nb_l, pr_l, ws_l

            lmp_t = make_lmp(pot, nb_l, pr_l, ty_l, pbc=pbc_l)
            try:
                lmp_t.command("run 0 post no")
                ts0 = time.perf_counter()
                lmp_t.command("run 0 post no")
                lmp_t.command("run 0 post no")
                dt_sp = (time.perf_counter() - ts0) / 2.0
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
                    bwl = balanced_Wsep(pot, nb_l, pr_hl, ttl, pe_hl, zc_l, area_l, ws_l["pe_lo_eV"], ws_l["pe_up_eV"], ftol=1e-4, maxiter=80)
                    w_h_large = round(bwl["W_sep_relax_Jm2"], 4)

            new_large.append({
                "gb": gname, "pot": pot, "n_fe": len(pos_l), "area_A2": round(area_l, 2),
                "W_sep_relax_0_Jm2": round(ws_l["W_sep_relax_Jm2"], 4),
                "W_sep_rigid_0_Jm2": round(ws_l["W_sep_rigid_Jm2"], 4),
                "nh_large": nh_large, "W_sep_H_large_Jm2": w_h_large,
                "min_d_FeFe_A": round(ws_l["min_d_FeFe"], 3),
                "ms_per_atom_eval": round(1e3 * dt_sp / len(pos_l), 4),
            })
            new_timing.append({"gb": gname, "pot": pot, "n_fe": len(pos_l), "ms_per_eval": round(1e3 * dt_sp, 2), "ms_per_atom": round(1e3 * dt_sp / len(pos_l), 4)})
            print(
                f"  LARGE [{pot:5s}] nFe={len(pos_l):4d} Wrel0={ws_l['W_sep_relax_Jm2']:.3f} (small={w0_map[pot]:.3f}, diff={ws_l['W_sep_relax_Jm2']-w0_map[pot]:+.3f}) "
                f"({1e3*dt_sp/len(pos_l):.4f} ms/at)"
                + (f" | Wrel(nH={nh_large})={w_h_large}" if w_h_large is not None else "")
            )

        # Save refined checkpoint & accumulate
        ck["h"] = new_h_rows
        ck["large"] = new_large
        ck["timing"] = new_timing
        ck["dx_dy_zgap"] = {p: [gs_map[p]["dx"], gs_map[p]["dy"], gs_map[p]["z_gap"]] for p in ("pace", "wen", "kumar")}
        with open(ck_path, "w") as f:
            json.dump(ck, f, indent=2)

        all_clean.extend(ck["clean"])
        all_sites.extend(ck["sites"])
        all_h.extend(new_h_rows)
        all_curves.update(ck["curves"])
        all_large.extend(new_large)
        all_timing.extend(new_timing)

    # Write final consolidated CSVs & JSON
    for fn, rows in [
        ("gb_clean_summary.csv", all_clean),
        ("gb_site_dEQ.csv", all_sites),
        ("gb_h_decohesion.csv", all_h),
        ("gb_large_cells.csv", all_large),
        ("timing_scaling.csv", all_timing),
    ]:
        with open(out_dir / fn, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    with open(out_dir / "general_gb_results.json", "w") as f:
        json.dump({
            "elapsed_refine_s": round(time.time() - t0, 1),
            "bulk": bulks,
            "surfaces": surfs,
            "gb_clean": all_clean,
            "gb_h_decohesion": all_h,
            "gb_large_cells": all_large,
            "timing": all_timing,
            "curves": all_curves,
        }, f, indent=2)
    print(f"\nREFINE DONE in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
