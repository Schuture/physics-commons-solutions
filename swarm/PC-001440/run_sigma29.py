"""Standalone clean Stage 2 run for Sigma29_Asym_100_21_20_0 (43.60 deg, 626 / 1,878 Fe).

Uses fixed 15 A + 15 A trimmed slabs (p1=319 Fe (100), p2=307 Fe (21,20,0)),
equilibrium balanced H cleavage (balanced_Wsep), exact absolute large-cell shift,
and strict min_d_FeFe >= 1.95 A / min_d_HH >= 1.10 A guards.
Appends Sigma29 checkpoint and rebuilds consolidated CSVs & general_gb_results.json.
"""

from __future__ import annotations

import csv
import json
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

from general_gb_study import (
    STUDY_GBS,
    build_raw_pair,
    compute_fast_Wsep,
    find_ground_state_gb,
    min_pair_distances,
    to_single_gb_slab,
)
from refine_splits_and_large import balanced_Wsep
from validate_stgb import (
    EV_A2_TO_JM2,
    find_h_voids_in_gb,
    make_lmp,
    relax_atoms,
)


def main() -> None:
    t0 = time.time()
    out_dir = Path(__file__).resolve().parent / "data"
    ckpt_dir = out_dir / "checkpoints"
    bulks = json.load(open(out_dir / "bulk_cache.json"))
    surfs = json.load(open(out_dir / "surfaces_cache.json"))
    surf_map = {(r["pot"], r["surface"]): r for r in surfs}

    spec = STUDY_GBS[6]
    gname = spec["name"]
    assert spec["small"] == (29, 1, 6, 1, 1, 1)
    print(f"=== CLEAN RUN: {gname} (43.60 deg, 626 / 1,878 Fe) ===")

    # 1. Ground-state shift (small 626 Fe slab, p p f)
    gs_map: Dict[str, Dict] = {}
    slabs = {}
    clean_half_pe = {}
    loc_clean = []
    loc_curves = {}
    for pot in ("pace", "wen", "kumar"):
        gs = find_ground_state_gb(pot, bulks[pot], spec, rep_key="small")
        gs_map[pot] = gs
        slabs[pot] = to_single_gb_slab(gs, pot)
        pe_s, box_s, pos_s, z_c = slabs[pot]
        area = float(box_s[0] * box_s[1])
        ws = compute_fast_Wsep(pot, box_s, pos_s, np.ones(len(pos_s), dtype=int), pe_s, z_c, area, do_curve=False, ftol=1e-4, maxiter=200)
        assert ws["min_d_FeFe"] >= 1.95, f"Fe-Fe collapse on {gname} [{pot}]: {ws['min_d_FeFe']}"
        clean_half_pe[pot] = (ws["pe_lo_eV"], ws["pe_up_eV"])
        g_top = surf_map[(pot, spec["surf_top"])]["gamma_FS_Jm2"]
        g_bot = surf_map[(pot, spec["surf_bot"])]["gamma_FS_Jm2"]
        gamma_gb = (pe_s - len(pos_s) * bulks[pot]["E_coh_eV"]) / area * EV_A2_TO_JM2 - (g_top + g_bot)
        w_th = g_top + g_bot - gamma_gb
        rec = {
            "gb": gname, "kind": spec["kind"], "angle_deg": spec["angle_deg"], "pot": pot,
            "n_fe": len(pos_s), "area_A2": round(area, 3),
            "gamma_GB_Jm2": round(gamma_gb, 4), "dL_GB_A": float("nan"),
            "W_sep_relax_Jm2": round(ws["W_sep_relax_Jm2"], 4),
            "W_sep_rigid_Jm2": round(ws["W_sep_rigid_Jm2"], 4),
            "W_sep_thermo_Jm2": round(w_th, 4),
            "sigma_coh_rigid_GPa": float("nan"),
            "sigma_coh_relax_GPa": float("nan"),
            "sigma_coh_relax_FD_GPa": float("nan"),
        }
        loc_clean.append(rec)
        print(f"  CLEAN [{pot:5s}] nFe={len(pos_s)} gGB_proxy={gamma_gb:.3f} Wrel={ws['W_sep_relax_Jm2']:.3f} Wrig={ws['W_sep_rigid_Jm2']:.3f} dFeFe={ws['min_d_FeFe']:.3f}")
        if pot == "pace":
            rec_n = dict(rec); rec_n["pot"] = "nqc"
            loc_clean.append(rec_n)
    gs_map["nqc"] = dict(gs_map["pace"])
    slabs["nqc"] = slabs["pace"]
    clean_half_pe["nqc"] = clean_half_pe["pace"]
    # Sort clean rows p, n, w, k
    pord = {"pace": 0, "nqc": 1, "wen": 2, "kumar": 3}
    loc_clean.sort(key=lambda r: pord[r["pot"]])
    w0_map = {r["pot"]: r["W_sep_relax_Jm2"] for r in loc_clean}

    # 2. Single-H site-resolved dEQ_GB (8 sites, pace & nqc)
    pe_sp, box_sp, pos_sp, z_cp = slabs["pace"]
    voids_p = find_h_voids_in_gb(pos_sp, box_sp, z_cp, n_sites=8, half_w=2.0, merge_d=1.40)
    loc_sites = []
    et_map: Dict[str, List[float]] = {"pace": [], "nqc": []}
    for si, vpt in enumerate(voids_p):
        for pot in ("pace", "nqc"):
            pt = np.vstack([pos_sp, [vpt]])
            tt = np.append(np.ones(len(pos_sp), dtype=int), 2)
            er, _, pr, _ = relax_atoms(pot, box_sp, pt, tt, pbc="p p f", ftol=1e-4, maxiter=200)
            et = bulks[pot]["E_ins_T_eV"] - (er - pe_sp)
            et_map[pot].append(float(et))
        loc_sites.append({
            "gb": gname, "site_idx": si,
            "x": round(float(vpt[0]), 3), "y": round(float(vpt[1]), 3), "z_rel_gb": round(float(vpt[2] - z_cp), 3),
            "E_trap_pace_eV": round(et_map["pace"][-1], 4),
            "E_trap_nqc_eV": round(et_map["nqc"][-1], 4),
            "dEQ_GB_eV": round(et_map["nqc"][-1] - et_map["pace"][-1], 4),
        })
    deqs = [n - p for n, p in zip(et_map["nqc"], et_map["pace"])]
    print(f"  SITES ({len(deqs)}): Etrap_P=[{min(et_map['pace']):.3f},{max(et_map['pace']):.3f}] dEQ_GB mean={np.mean(deqs):+.4f} max={np.max(deqs):+.4f}")

    # 3. Multi-H sweep (0.05, 0.10, 0.15 H/A^2 -> 12, 23, 35 H!) with strict merge_d >= 1.40 & balanced cleavage
    loc_h = []
    area_p = float(box_sp[0] * box_sp[1])
    nh_list = [max(1, int(round(g * area_p))) for g in (0.05, 0.10, 0.15)]
    max_nh = max(nh_list)
    for pot in ("pace", "nqc", "wen", "kumar"):
        pe_s, box_s, pos_s, z_c = slabs[pot]
        area_s = float(box_s[0] * box_s[1])
        voids = find_h_voids_in_gb(pos_s, box_s, z_c, n_sites=max_nh, half_w=2.2, merge_d=1.40)
        if len(voids) < max_nh:
            voids = find_h_voids_in_gb(pos_s, box_s, z_c, n_sites=max_nh, half_w=2.5, merge_d=1.25)
        for nh in nh_list:
            if nh > len(voids):
                continue
            pt = np.vstack([pos_s, voids[:nh]])
            tt = np.concatenate([np.ones(len(pos_s), dtype=int), np.full(nh, 2, dtype=int)])
            pe_h, _, pos_h, _ = relax_atoms(pot, box_s, pt, tt, pbc="p p f", ftol=1e-4, maxiter=250)
            dists_h = min_pair_distances(pos_h, tt, box_s)
            if dists_h["min_d_HH"] is not None and dists_h["min_d_HH"] < 1.10:
                print(f"  WARN [{pot}] nH={nh} dHH={dists_h['min_d_HH']:.3f} < 1.10 A — skipping!")
                continue
            bw = balanced_Wsep(pot, box_s, pos_h, tt, pe_h, z_c, area_s, *clean_half_pe[pot], ftol=1e-4, maxiter=200)
            gam = nh / area_s
            dW = bw["W_sep_relax_Jm2"] - w0_map[pot]
            pe_split = bw["pe_lo_eV"] + bw["pe_up_eV"] - pe_s
            dhh_cl = min([x for x in (bw["dHH_lo"], bw["dHH_up"]) if x is not None], default=None)
            dfeh_cl = min([x for x in (bw["dFeH_lo"], bw["dFeH_up"]) if x is not None], default=None)
            row_h = {
                "gb": gname, "kind": spec["kind"], "pot": pot,
                "n_fe": len(pos_s), "n_h": nh, "area_A2": round(area_s, 3),
                "gamma_H_A2": round(gam, 4),
                "E_trap_GB_avg_eV": round(bulks[pot]["E_ins_T_eV"] - (pe_h - pe_s) / nh, 4),
                "E_cleaved_avg_eV": round(pe_split / nh, 4),
                "pe_eq_minus_clean_eV": round(pe_h - pe_s, 5),
                "pe_split_minus_clean_eV": round(pe_split, 5),
                "W_sep_relax_Jm2": round(bw["W_sep_relax_Jm2"], 4),
                "W_sep_rigid_Jm2": float("nan"),
                "dW_sep_Jm2": round(dW, 4),
                "potency_eV_per_H": round((dW / EV_A2_TO_JM2) / gam, 4),
                "n_h_lower": bw["n_lo"], "n_h_upper": bw["n_up"],
                "sigma_coh_relax_GPa": None, "sigma_coh_rigid_GPa": None,
                "min_d_FeFe_A": round(dists_h["min_d_FeFe"], 3),
                "min_d_FeH_A": round(dists_h["min_d_FeH"], 3) if dists_h["min_d_FeH"] else None,
                "min_d_HH_A": round(dists_h["min_d_HH"], 3) if dists_h["min_d_HH"] else None,
                "W_sep_kinematic_Jm2": float("nan"),
                "W_sep_balanced_Jm2": round(bw["W_sep_relax_Jm2"], 4),
                "partition_used": "balanced",
                "cleaved_min_d_HH_A": round(dhh_cl, 3) if dhh_cl is not None else None,
                "cleaved_min_d_FeH_A": round(dfeh_cl, 3) if dfeh_cl is not None else None,
            }
            loc_h.append(row_h)
            print(f"  H [{pot:5s}] nH={nh:2d} Gam={gam:.3f} | Wrel={bw['W_sep_relax_Jm2']:.3f} (dW={dW:+.3f}) | Etrap={row_h['E_trap_GB_avg_eV']:.3f} | dHH={row_h['min_d_HH_A']} dHH_cl={row_h['cleaved_min_d_HH_A']}")

    # 4. Large cell (1,878 Fe)
    loc_large, loc_timing = [], []
    pe_l_pace = nb_l_pace = pr_l_pace = ws_l_pace = None
    for pot in ("pace", "nqc", "wen", "kumar"):
        ref_gs = gs_map[pot]
        p1_l, b1_l, p2_l, b2_l, _ = build_raw_pair(spec, bulks[pot]["a0_A"], "large")
        area_l = float(b1_l[0] * b1_l[1])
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
        zc_l = float(b2_l[2] + 0.5 * ref_gs["z_gap"] + 0.5 * vac)
        ty_l = np.ones(len(pos_l), dtype=int)
        if pot == "nqc":
            pe_l0, nb_l, pr_l, ws_l = pe_l_pace, nb_l_pace, pr_l_pace, ws_l_pace
        else:
            pe_l0, nb_l, pr_l, _ = relax_atoms(pot, box_l, pos_l, ty_l, pbc="p p f", ftol=1e-4, maxiter=120)
            ws_l = compute_fast_Wsep(pot, nb_l, pr_l, ty_l, pe_l0, zc_l, area_l, do_curve=False, ftol=1e-4, maxiter=100)
            if pot == "pace":
                pe_l_pace, nb_l_pace, pr_l_pace, ws_l_pace = pe_l0, nb_l, pr_l, ws_l
        lmp_t = make_lmp(pot, nb_l, pr_l, ty_l, pbc="p p f")
        try:
            lmp_t.command("run 0 post no")
            ts0 = time.perf_counter()
            lmp_t.command("run 0 post no")
            lmp_t.command("run 0 post no")
            dt_sp = (time.perf_counter() - ts0) / 2.0
        finally:
            lmp_t.close()
        loc_large.append({
            "gb": gname, "pot": pot, "n_fe": len(pos_l), "area_A2": round(area_l, 2),
            "W_sep_relax_0_Jm2": round(ws_l["W_sep_relax_Jm2"], 4),
            "W_sep_rigid_0_Jm2": round(ws_l["W_sep_rigid_Jm2"], 4),
            "nh_large": 0, "W_sep_H_large_Jm2": None,
            "min_d_FeFe_A": round(ws_l["min_d_FeFe"], 3),
            "ms_per_atom_eval": round(1e3 * dt_sp / len(pos_l), 4),
        })
        loc_timing.append({"gb": gname, "pot": pot, "n_fe": len(pos_l), "ms_per_eval": round(1e3 * dt_sp, 2), "ms_per_atom": round(1e3 * dt_sp / len(pos_l), 4)})
        print(f"  LARGE [{pot:5s}] nFe={len(pos_l)} Wrel0={ws_l['W_sep_relax_Jm2']:.3f} (small={w0_map[pot]:.3f}, diff={ws_l['W_sep_relax_Jm2']-w0_map[pot]:+.3f}) ({1e3*dt_sp/len(pos_l):.4f} ms/at)")

    with open(ckpt_dir / f"{gname}.json", "w") as f:
        json.dump({
            "clean": loc_clean, "sites": loc_sites, "h": loc_h,
            "curves": loc_curves, "large": loc_large, "timing": loc_timing,
            "dx_dy_zgap": {p: [gs_map[p]["dx"], gs_map[p]["dy"], gs_map[p]["z_gap"]] for p in ("pace", "wen", "kumar")},
        }, f, indent=2)

    # Rebuild consolidated CSVs + JSON across all 7 checkpoints
    all_clean, all_sites, all_h, all_large, all_timing = [], [], [], [], []
    all_curves = {}
    for s in STUDY_GBS:
        cp = ckpt_dir / f"{s['name']}.json"
        if not cp.exists():
            continue
        ck = json.load(open(cp))
        all_clean.extend(ck["clean"])
        all_sites.extend(ck["sites"])
        all_h.extend(ck["h"])
        all_curves.update(ck["curves"])
        all_large.extend(ck["large"])
        all_timing.extend(ck["timing"])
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
            "bulk": bulks, "surfaces": surfs,
            "gb_clean": all_clean, "gb_h_decohesion": all_h,
            "gb_large_cells": all_large, "timing": all_timing,
            "curves": all_curves,
        }, f, indent=2)
    print(f"SIGMA29 + CONSOLIDATION DONE in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
