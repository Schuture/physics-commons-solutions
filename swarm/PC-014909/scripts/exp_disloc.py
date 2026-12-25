"""Experiment C: Emerging dislocations meeting Fe(100), Fe(110), and Fe(111) (PC-014909).

Dislocations:
  1. a0[100](010) edge (line [001]) -> emerging at Fe(100) (follows up Sun, Ren & Cheng 2023 ref. 79!)
  2. (1/2)a0[111](11-2) edge (line [-110]) -> emerging at Fe(110)
  3. (1/2)a0[111] screw (line [111]) -> emerging at Fe(111) (spiral step + Eshelby twist relaxation!)

Uses isotropic linear-elastic Volterra displacement field inside a finite cylinder (f f f),
outer 5.5 A shell + bottom 3.0 A fixed, inner core relaxed freely before H adsorption/NEB mapping.
"""
from __future__ import annotations
import argparse
import json
import sys
import time
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms
from ase.io import write

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lmp_utils import (
    PACECalculator,
    relax_atoms,
    relax_local,
    run_local_cineb,
    local_environment_metrics,
    min_distances,
)


def unit(v):
    v = np.asarray(v, dtype=float)
    return v / np.linalg.norm(v)


def gen_bcc_cylinder(R_mat: np.ndarray, a0: float, radius: float, height: float, center_shift=(0.13, 0.17, 0.0)) -> np.ndarray:
    """Generate bcc Fe atoms r = R_mat @ r_crys inside x^2+y^2 <= radius^2, 0 <= z <= height."""
    corners = np.array([
        [x, y, z]
        for x in (-radius - 2.0, radius + 2.0)
        for y in (-radius - 2.0, radius + 2.0)
        for z in (-1.0, height + 1.0)
    ]) / a0
    cc = corners @ R_mat
    ii, jj, kk = np.meshgrid(
        np.arange(int(np.floor(cc[:, 0].min())) - 1, int(np.ceil(cc[:, 0].max())) + 2),
        np.arange(int(np.floor(cc[:, 1].min())) - 1, int(np.ceil(cc[:, 1].max())) + 2),
        np.arange(int(np.floor(cc[:, 2].min())) - 1, int(np.ceil(cc[:, 2].max())) + 2),
        indexing="ij",
    )
    grid = np.stack([ii.ravel(), jj.ravel(), kk.ravel()], axis=1).astype(float)
    pts = []
    for b in ([0.0, 0.0, 0.0], [0.5, 0.5, 0.5]):
        rr = ((grid + b) * a0) @ R_mat.T
        rr[:, 0] -= center_shift[0]
        rr[:, 1] -= center_shift[1]
        rr[:, 2] -= center_shift[2]
        m = (rr[:, 0] ** 2 + rr[:, 1] ** 2 <= radius ** 2) & (rr[:, 2] >= -0.05) & (rr[:, 2] <= height + 0.05)
        if np.any(m):
            pts.append(rr[m])
    return np.vstack(pts)


def apply_volterra(pos: np.ndarray, disloc_type: str, b_mag: float, nu: float = 0.29) -> np.ndarray:
    p = pos.copy()
    x, y = p[:, 0], p[:, 1]
    r2 = np.maximum(x * x + y * y, 1e-6)
    theta = np.arctan2(y, x)
    if disloc_type == "edge":
        # Extra half-plane at y > 0 (compression), missing half-plane at y < 0 (tension)
        ux = (b_mag / (2.0 * np.pi)) * (theta + (x * y) / (2.0 * (1.0 - nu) * r2))
        uy = -(b_mag / (2.0 * np.pi)) * (((1.0 - 2.0 * nu) / (4.0 * (1.0 - nu))) * np.log(r2) + (x * x - y * y) / (4.0 * (1.0 - nu) * r2))
        p[:, 0] += ux
        p[:, 1] += uy
    elif disloc_type == "screw":
        # Burgers vector along +z (creates surface spiral step of height b_mag!)
        uz = (b_mag / (2.0 * np.pi)) * theta
        p[:, 2] += uz
    else:
        raise ValueError(disloc_type)
    return p


def build_disloc_cluster(name: str, a0: float, nu: float, calc: PACECalculator, radius: float = 18.0, height: float = 13.5) -> tuple[Atoms, dict]:
    if name == "Edge_100_Fe100":
        R = np.eye(3)
        b_mag = a0
        dtype = "edge"
        surf = "100"
        shift = (0.5 * a0, 0.25 * a0, 0.0)
        h = 8.0 * 0.5 * a0 + 0.1  # 9 layers (0..4a0 = 11.3 A) -> use 10 layers = 12.7 A
        h = 9.0 * 0.5 * a0 + 0.1
    elif name == "Edge_111_Fe110":
        R = np.vstack([unit([1, 1, 1]), unit([1, 1, -2]), unit([-1, 1, 0])])
        b_mag = np.sqrt(3.0) / 2.0 * a0
        dtype = "edge"
        surf = "110"
        shift = (0.17, 0.23, 0.0)
        h = 6.0 * (a0 / np.sqrt(2.0)) + 0.1  # 7 layers (~12.1 A)
    elif name == "Screw_111_Fe111":
        R = np.vstack([unit([1, -1, 0]), unit([1, 1, -2]), unit([1, 1, 1])])
        b_mag = np.sqrt(3.0) / 2.0 * a0
        dtype = "screw"
        surf = "111"
        shift = (0.15, 0.21, 0.0)
        # Screw step shifts z by +-b/2, so add padding height
        h = 15.0 * (a0 / np.sqrt(3.0)) + 0.1  # ~24.6 A / wait 16 layers = 13.1 A
        h = 16.0 * (a0 / np.sqrt(3.0)) + 0.1
    else:
        raise ValueError(name)

    pos0 = gen_bcc_cylinder(R, a0, radius=radius, height=h, center_shift=shift)
    pos = apply_volterra(pos0, dtype, b_mag, nu=nu)
    # Remove any accidental core overlaps < 1.7 A (only if edge cut grazed two sites)
    box = 2.0 * radius + 24.0
    pos[:, 0] += box / 2.0
    pos[:, 1] += box / 2.0
    pos[:, 2] += 10.0
    atoms = Atoms(f"Fe{len(pos)}", positions=pos, cell=[box, box, h + 20.0], pbc=False)
    # Deduplicate any extreme overlap < 1.7 A
    dm = atoms.get_all_distances(mic=False)
    keep = np.ones(len(atoms), dtype=bool)
    for i in range(len(atoms)):
        if keep[i]:
            bad = np.where(dm[i, i + 1:] < 1.85)[0]
            if len(bad):
                keep[i + 1 + bad] = False
    atoms = atoms[keep]

    # Fix outer cylinder r > radius - 5.5 and bottom 3.2 A
    cx, cy = box / 2.0, box / 2.0
    rr = np.sqrt((atoms.positions[:, 0] - cx) ** 2 + (atoms.positions[:, 1] - cy) ** 2)
    z_min = float(atoms.positions[:, 2].min())
    fix_idx = [i for i in range(len(atoms)) if rr[i] > radius - 5.5 or atoms.positions[i, 2] < z_min + 3.2]
    atoms.set_constraint(FixAtoms(indices=fix_idx))
    atoms = relax_atoms(atoms, calc, fmax=0.02, steps=260)

    # Measure local hydrostatic strain proxy (mean 8-NN Fe-Fe distance) in core/tension/compression regions!
    def mean_nn8(x_rel, y_rel, z_top_ref):
        pt = np.array([cx + x_rel, cy + y_rel, z_top_ref - 1.5])
        d = np.sort(np.linalg.norm(atoms.positions - pt, axis=1))
        return float(np.mean(d[1:9]))

    # Local top height map function
    def z_surf_at(x_rel, y_rel, r_win=2.5):
        dxy = np.sqrt((atoms.positions[:, 0] - (cx + x_rel)) ** 2 + (atoms.positions[:, 1] - (cy + y_rel)) ** 2)
        m = dxy < r_win
        return float(atoms.positions[m, 2].max()) if np.any(m) else float(atoms.positions[:, 2].max())

    zt0 = z_surf_at(0.0, 0.0, r_win=radius - 5.0)
    # Verify tension vs compression side!
    nn8_yp = mean_nn8(0.0, +4.0, z_surf_at(0.0, +4.0))
    nn8_ym = mean_nn8(0.0, -4.0, z_surf_at(0.0, -4.0))
    nn8_core = mean_nn8(0.0, 0.0, z_surf_at(0.0, 0.0))
    info = {
        "name": name, "surface": surf, "disloc_type": dtype, "b_mag_A": float(b_mag),
        "radius_A": radius, "height_A": float(h), "n_Fe": len(atoms),
        "n_free_Fe": len(atoms) - len(fix_idx), "center_xy": [cx, cy],
        "nn8_core_A": nn8_core, "nn8_y_plus4_A": nn8_yp, "nn8_y_minus4_A": nn8_ym,
        "min_FeFe_A": float(min_distances(atoms)[0]),
    }
    return atoms, info


def map_region_and_neb(
    atoms: Atoms, e0: float, half_e_h2: float, e_sol_t: float, calc: PACECalculator,
    cx: float, cy: float, region_name: str, xr: float, yr: float, box_half: float = 2.0,
) -> dict:
    """Map surface & subsurface H sites around (cx+xr, cy+yr) and run CI-NEB on lowest + weakest site."""
    fe_pos = atoms.positions
    dxy0 = np.sqrt((fe_pos[:, 0] - (cx + xr)) ** 2 + (fe_pos[:, 1] - (cy + yr)) ** 2)
    local_ztop = float(fe_pos[dxy0 < 3.0, 2].max())

    # Fast surface SP screen
    a_sp = atoms.copy(); a_sp.append("H"); a_sp.calc = calc
    xs = np.linspace(cx + xr - box_half, cx + xr + box_half, 9)
    ys = np.linspace(cy + yr - box_half, cy + yr + box_half, 9)
    sp = []
    for x in xs:
        for y in ys:
            # Local surface height right under (x,y)
            dl = np.sqrt((fe_pos[:, 0] - x) ** 2 + (fe_pos[:, 1] - y) ** 2)
            zs_loc = float(fe_pos[dl < 2.2, 2].max()) if np.any(dl < 2.2) else local_ztop
            best_e, best_z = np.inf, None
            for dz in [-0.4, 0.2, 0.8]:
                z = zs_loc + dz
                if np.min(np.sum((fe_pos - np.array([x, y, z])) ** 2, axis=1)) < 1.3 ** 2:
                    continue
                a_sp.positions[-1] = [x, y, z]
                e = float(a_sp.get_potential_energy())
                if e < best_e:
                    best_e, best_z = e, z
            if best_z is not None:
                sp.append((best_e, x, y, best_z, zs_loc))
    sp.sort(key=lambda t: t[0])

    # Relax top 8 diverse surface candidates (including 2 weakest near center!)
    chosen = []
    for e, x, y, z, zl in sp:
        if all((x - px) ** 2 + (y - py) ** 2 > 0.7 ** 2 for px, py, _, _ in chosen):
            chosen.append((x, y, z, zl))
        if len(chosen) >= 6:
            break
    for e, x, y, z, zl in sp[-4:]:
        if all((x - px) ** 2 + (y - py) ** 2 > 0.7 ** 2 for px, py, _, _ in chosen):
            chosen.append((x, y, z, zl))

    sites = []
    for x, y, z, zl in chosen:
        cand = atoms.copy(); cand.append("H"); cand.positions[-1] = [x, y, z]
        cand = relax_local(cand, calc, center_xyz=[x, y, z], r_act=5.5, fmax=0.02, steps=80)
        p = cand.positions[-1]
        if p[2] - zl < -1.0:
            continue
        e = float(cand.get_potential_energy() - e0 - half_e_h2)
        if all(np.linalg.norm(p - s["pos"]) > 0.38 for s in sites):
            sites.append({"E_ads_eV": e, "pos": p.copy(), "atoms": cand, "h_loc_A": float(p[2] - zl)})
    sites.sort(key=lambda s: s["E_ads_eV"])

    # Fast subsurface SP screen (1.2 .. 4.5 A below local surface)
    sub_sp = []
    for x in np.linspace(cx + xr - box_half - 0.4, cx + xr + box_half + 0.4, 9):
        for y in np.linspace(cy + yr - box_half - 0.4, cy + yr + box_half + 0.4, 9):
            dl = np.sqrt((fe_pos[:, 0] - x) ** 2 + (fe_pos[:, 1] - y) ** 2)
            zs_loc = float(fe_pos[dl < 2.2, 2].max()) if np.any(dl < 2.2) else local_ztop
            for dz in [-1.5, -2.5, -3.5, -4.5]:
                z = zs_loc + dz
                if np.min(np.sum((fe_pos - np.array([x, y, z])) ** 2, axis=1)) < 1.25 ** 2:
                    continue
                a_sp.positions[-1] = [x, y, z]
                sub_sp.append((float(a_sp.get_potential_energy()), x, y, z, zs_loc))
    sub_sp.sort(key=lambda t: t[0])
    sub_chosen = []
    for _, x, y, z, zl in sub_sp:
        if all((x - px) ** 2 + (y - py) ** 2 + (z - pz) ** 2 > 0.8 ** 2 for px, py, pz, _ in sub_chosen):
            sub_chosen.append((x, y, z, zl))
        if len(sub_chosen) >= 10:
            break
    sub_sites = []
    for x, y, z, zl in sub_chosen:
        cand = atoms.copy(); cand.append("H"); cand.positions[-1] = [x, y, z]
        cand = relax_local(cand, calc, center_xyz=[x, y, z], r_act=5.5, fmax=0.02, steps=80)
        p = cand.positions[-1]
        if -5.0 < p[2] - zl < -0.95:
            e = float(cand.get_potential_energy() - e0 - half_e_h2)
            if all(np.linalg.norm(p - s["pos"]) > 0.38 for s in sub_sites):
                sub_sites.append({"E_ads_eV": e, "pos": p.copy(), "atoms": cand, "h_loc_A": float(p[2] - zl)})
    sub_sites.sort(key=lambda s: s["E_ads_eV"])

    # Also run CI-NEB from deepest and weakest site in this region!
    sel = []
    if sites:
        idxs = sorted(set([0, len(sites) - 1]))
        sel = [sites[i] for i in idxs]
    paths = []
    for s_ini in sel:
        p0 = s_ini["pos"]
        cands = [(float(np.linalg.norm(s["pos"] - p0)), s) for s in sub_sites if 0.9 < np.linalg.norm(s["pos"] - p0) < 4.2]
        cands.sort(key=lambda t: t[0])
        if not cands:
            continue
        dist, s_fin = cands[0]
        nr = run_local_cineb(s_ini["atoms"], s_fin["atoms"], calc, n_images=9, r_act=5.5, fmax=0.03, steps=120, k=0.4, mic=False)
        paths.append({
            "region": region_name,
            "E_ads_eV": s_ini["E_ads_eV"], "h_ini_A": s_ini["h_loc_A"],
            "E_sub_eV": s_fin["E_ads_eV"], "E_seg_sub_vs_bulkT_eV": s_fin["E_ads_eV"] - e_sol_t,
            "h_fin_A": s_fin["h_loc_A"], "dist_A": dist,
            "Ea_fwd_eV": nr["barrier_fwd_eV"], "Ea_rev_eV": nr["barrier_rev_eV"],
            "dE_eV": nr["delta_E_eV"], "E_TS_rel_H2_eV": s_ini["E_ads_eV"] + nr["barrier_fwd_eV"],
            "converged": nr["converged"], "fmax_final": nr["fmax_final"],
            "saddle_env": local_environment_metrics(nr["images"][nr["saddle_idx"]]),
            "rel_energies_eV": nr["rel_energies_eV"],
        })
    return {
        "region": region_name, "xr_A": xr, "yr_A": yr,
        "deepest_Eads_eV": sites[0]["E_ads_eV"] if sites else None,
        "weakest_Eads_eV": sites[-1]["E_ads_eV"] if sites else None,
        "deepest_Esub_eV": sub_sites[0]["E_ads_eV"] if sub_sites else None,
        "n_surf": len(sites), "n_sub": len(sub_sites),
        "paths": paths,
    }


def run_disloc(name: str, a0: float, nu: float, half_e_h2: float, e_sol_t: float, calc: PACECalculator, pot: str, radius: float = 18.0) -> dict:
    t0 = time.time()
    atoms, info = build_disloc_cluster(name, a0, nu, calc, radius=radius)
    write(str(Path(__file__).resolve().parent / f"disloc_{name}_{pot}_R{int(radius)}.xyz"), atoms)
    e0 = float(atoms.get_potential_energy())
    cx, cy = info["center_xy"]
    # Regions: core (0,0), tensile (0, -4.2) & (0, -2.5), compressive (0, +4.2), far-field (+7.5, 0) (or angle-varied for screw!)
    if info["disloc_type"] == "edge":
        if radius <= 15.0:
            regions = [
                ("core", 0.0, 0.0, 2.0),
                ("tension_near", 0.0, -3.2, 2.0),
                ("compression_near", 0.0, +3.2, 2.0),
                ("side_far", +5.8, 0.0, 1.8),
            ]
        else:
            regions = [
                ("core", 0.0, 0.0, 2.0),
                ("tension_near", 0.0, -3.2, 2.0),
                ("tension_mid", 0.0, -6.0, 2.0),
                ("compression_near", 0.0, +3.2, 2.0),
                ("compression_mid", 0.0, +6.0, 2.0),
                ("side_far", +7.0, 0.0, 2.0),
            ]
    else:
        if radius <= 15.0:
            regions = [
                ("core", 0.0, 0.0, 2.0),
                ("step_cut", -3.8, 0.0, 2.0),
                ("terrace_yp", 0.0, +3.8, 2.0),
                ("far_xp", +5.5, 0.0, 1.8),
            ]
        else:
            regions = [
                ("core", 0.0, 0.0, 2.0),
                ("step_cut", -4.0, 0.0, 2.0),
                ("terrace_yp", 0.0, +4.0, 2.0),
                ("terrace_ym", 0.0, -4.0, 2.0),
                ("far_xp", +6.5, 0.0, 2.0),
            ]
    reg_results = []
    for rname, xr, yr, bh in regions:
        rr = map_region_and_neb(atoms, e0, half_e_h2, e_sol_t, calc, cx, cy, rname, xr, yr, bh)
        reg_results.append(rr)
        min_ea = min((p["Ea_fwd_eV"] for p in rr["paths"]), default=np.nan)
        print(f"  [{pot}] {name}/{rname}: Eads=[{rr['deepest_Eads_eV']:.3f},{rr['weakest_Eads_eV']:.3f}], Esub={rr['deepest_Esub_eV']:.3f}, min_Ea={min_ea:.3f}", flush=True)
    info["elapsed_s"] = round(time.time() - t0, 1)
    info["regions"] = reg_results
    print(f"[{pot}] DONE {name} R={radius} in {info['elapsed_s']}s (nFe={info['n_Fe']}, nn8_core={info['nn8_core_A']:.3f}, nn8_y+={info['nn8_y_plus4_A']:.3f}, nn8_y-={info['nn8_y_minus4_A']:.3f})", flush=True)
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pot", choices=["pace", "nqc"], required=True)
    ap.add_argument("--names", nargs="*", default=["Edge_100_Fe100", "Edge_111_Fe110", "Screw_111_Fe111"])
    ap.add_argument("--radius", type=float, default=18.0)
    args = ap.parse_args()
    vg = json.loads((Path(__file__).resolve().parent / f"validation_gates_{args.pot}.json").read_text())
    a0 = vg["bulk_fe"]["a0_A"]
    C11, C12 = vg["bulk_fe"]["C11_GPa"], vg["bulk_fe"]["C12_GPa"]
    nu = C12 / (C11 + C12)  # plane-strain isotropic Poisson ratio ~0.343
    eh = vg["h2"]["half_E_H2_eV"]
    e_sol_t = vg["bulk_h"]["4x4x4"]["E_sol_T_eV"]
    calc = PACECalculator(args.pot)
    out = Path(__file__).resolve().parent / f"exp_disloc_{args.pot}.json"
    results = json.loads(out.read_text()) if out.exists() else {}
    for nm in args.names:
        key = nm if abs(args.radius - 18.0) < 0.1 else f"{nm}_R{int(args.radius)}"
        results[key] = run_disloc(nm, a0, nu, eh, e_sol_t, calc, args.pot, radius=args.radius)
        out.write_text(json.dumps(results, indent=2))
    calc.close()
    print(f"[{args.pot}] ALL DISLOCATIONS DONE -> {out}", flush=True)


if __name__ == "__main__":
    main()
