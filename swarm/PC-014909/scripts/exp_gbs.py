"""Experiment B: Surface-intersecting GB library, inclination sweep, gateway-site test (PC-014909).

Covers:
  - Sigma5(310)/[001] meeting Fe(100) at psi = 0, 20, 40 deg
  - Sigma5(210)/[001] meeting Fe(100) at psi = 0 deg
  - Sigma17(410)/[001] meeting Fe(100) at psi = 0 deg
  - Sigma5_Asym(100)/(430)/[001] meeting Fe(100) at psi = 0 deg
  - Sigma3(112)/[1-10] meeting Fe(110) at psi = 0, 30 deg
  - Sigma3(112)/[1-10] meeting Fe(111) at psi = 0 deg
  - Sigma9(114)/[1-10] meeting Fe(110) at psi = 0 deg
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


def gen_bcc_in_box(R: np.ndarray, a0: float, x_lo: float, x_hi: float, y_lo: float, y_hi: float, z_lo: float, z_hi: float) -> np.ndarray:
    """Generate bcc atoms r = R @ r_crys strictly inside [x_lo,x_hi) x [y_lo,y_hi) x [z_lo,z_hi)."""
    corners = np.array([
        [x, y, z]
        for x in (x_lo, x_hi)
        for y in (y_lo, y_hi)
        for z in (z_lo, z_hi)
    ]) / a0
    cc = corners @ R
    ii, jj, kk = np.meshgrid(
        np.arange(int(np.floor(cc[:, 0].min())) - 2, int(np.ceil(cc[:, 0].max())) + 3),
        np.arange(int(np.floor(cc[:, 1].min())) - 2, int(np.ceil(cc[:, 1].max())) + 3),
        np.arange(int(np.floor(cc[:, 2].min())) - 2, int(np.ceil(cc[:, 2].max())) + 3),
        indexing="ij",
    )
    grid = np.stack([ii.ravel(), jj.ravel(), kk.ravel()], axis=1).astype(float)
    pts = []
    for b in ([0.0, 0.0, 0.0], [0.5, 0.5, 0.5]):
        rr = ((grid + b) * a0) @ R.T
        m = (
            (rr[:, 0] >= x_lo - 1e-6) & (rr[:, 0] < x_hi - 1e-6)
            & (rr[:, 1] >= y_lo - 1e-6) & (rr[:, 1] < y_hi - 1e-6)
            & (rr[:, 2] >= z_lo - 1e-6) & (rr[:, 2] < z_hi - 1e-6)
        )
        if np.any(m):
            pts.append(rr[m])
    return np.vstack(pts) if pts else np.zeros((0, 3))


def dedup_atoms(atoms: Atoms, r_del: float) -> Atoms:
    keep = np.ones(len(atoms), dtype=bool)
    dm = atoms.get_all_distances(mic=True)
    for i in range(len(atoms)):
        if keep[i]:
            bad = np.where(dm[i, i + 1:] < r_del)[0]
            if len(bad):
                keep[i + 1 + bad] = False
    return atoms[keep]


def make_gb_spec(name: str, a0: float) -> dict:
    s2, s3, s5, s6, s10, s17, s18 = np.sqrt([2, 3, 5, 6, 10, 17, 18])
    if name == "Sigma5_310_psi0":
        RA = np.vstack([unit([3, 1, 0]), unit([-1, 3, 0]), unit([0, 0, 1])])
        RB = np.vstack([unit([-3, 1, 0]), unit([-1, -3, 0]), unit([0, 0, 1])])
        return dict(RA=RA, RB=RB, pxA=s10 * a0, pxB=s10 * a0, Ly=s10 * a0, pz=a0, nx=2, nz=5, psi=0.0, surf="100")
    if name == "Sigma5_310_psi20":
        RA = np.vstack([unit([3, 1, 0]), unit([-1, 3, 0]), unit([0, 0, 1])])
        RB = np.vstack([unit([-3, 1, 0]), unit([-1, -3, 0]), unit([0, 0, 1])])
        return dict(RA=RA, RB=RB, pxA=s10 * a0, pxB=s10 * a0, Ly=s10 * a0, pz=a0, nx=2, nz=5, psi=20.0, surf="100")
    if name == "Sigma5_310_psi40":
        RA = np.vstack([unit([3, 1, 0]), unit([-1, 3, 0]), unit([0, 0, 1])])
        RB = np.vstack([unit([-3, 1, 0]), unit([-1, -3, 0]), unit([0, 0, 1])])
        return dict(RA=RA, RB=RB, pxA=s10 * a0, pxB=s10 * a0, Ly=s10 * a0, pz=a0, nx=3, nz=5, psi=40.0, surf="100")
    if name == "Sigma5_210_psi0":
        RA = np.vstack([unit([2, 1, 0]), unit([-1, 2, 0]), unit([0, 0, 1])])
        RB = np.vstack([unit([-2, 1, 0]), unit([-1, -2, 0]), unit([0, 0, 1])])
        return dict(RA=RA, RB=RB, pxA=s5 * a0, pxB=s5 * a0, Ly=s5 * a0, pz=a0, nx=3, nz=5, psi=0.0, surf="100")
    if name == "Sigma17_410_psi0":
        RA = np.vstack([unit([4, 1, 0]), unit([-1, 4, 0]), unit([0, 0, 1])])
        RB = np.vstack([unit([-4, 1, 0]), unit([-1, -4, 0]), unit([0, 0, 1])])
        return dict(RA=RA, RB=RB, pxA=s17 * a0, pxB=s17 * a0, Ly=s17 * a0, pz=a0, nx=2, nz=5, psi=0.0, surf="100")
    if name == "Sigma5_Asym_100_430":
        # Grain A: x=[1,0,0], y=[0,1,0], z=[0,0,1] (period x=a0, y=a0, z=a0)
        # Grain B: x=[4,3,0]/5, y=[-3,4,0]/5, z=[0,0,1] (period x=5a0, y=5a0, z=a0!) -> exact 5x match!
        RA = np.eye(3)
        RB = np.vstack([unit([4, 3, 0]), unit([-3, 4, 0]), unit([0, 0, 1])])
        return dict(RA=RA, RB=RB, pxA=a0, pxB=5.0 * a0, Ly=5.0 * a0, pz=a0, nxA=6, nxB=1, nx=1, nz=5, psi=0.0, surf="100", asym=True)
    if name == "Sigma3_112_Fe110_psi0":
        # x=[1,1,2], y=[1,1,-1], z=[-1,1,0] (det: (1,1,2)x(1,1,-1)=(-3,3,0) -> +z=[-1,1,0]!)
        RA = np.vstack([unit([1, 1, 2]), unit([1, 1, -1]), unit([-1, 1, 0])])
        RB = np.vstack([unit([-1, -1, -2]), unit([1, 1, -1]), unit([1, -1, 0])])
        # Wait: make proper rotation mirror across (112) plane: x_B = -x_A, y_B = y_A, z_B = -z_A
        return dict(RA=RA, RB=RB, pxA=s6 * a0, pxB=s6 * a0, Ly=s3 * a0 * 2, pz=s2 * a0, nx=2, nz=4, psi=0.0, surf="110")
    if name == "Sigma3_112_Fe110_psi30":
        RA = np.vstack([unit([1, 1, 2]), unit([1, 1, -1]), unit([-1, 1, 0])])
        RB = np.vstack([unit([-1, -1, -2]), unit([1, 1, -1]), unit([1, -1, 0])])
        return dict(RA=RA, RB=RB, pxA=s6 * a0, pxB=s6 * a0, Ly=s3 * a0 * 2, pz=s2 * a0, nx=3, nz=4, psi=30.0, surf="110")
    if name == "Sigma3_112_Fe111_psi0":
        # z=[1,1,-1] -> Fe(111) surface! x=[1,1,2], y=[1,-1,0] (check right-handed: (1,1,2)x(1,-1,0)=(2,2,-2)=+z!)
        RA = np.vstack([unit([1, 1, 2]), unit([1, -1, 0]), unit([1, 1, -1])])
        RB = np.vstack([unit([-1, -1, -2]), unit([-1, 1, 0]), unit([1, 1, -1])])
        return dict(RA=RA, RB=RB, pxA=s6 * a0, pxB=s6 * a0, Ly=s2 * a0 * 3, pz=s3 * a0, nx=2, nz=3, psi=0.0, surf="111")
    if name == "Sigma9_114_Fe110_psi0":
        # x=[1,1,4], y=[2,2,-1], z=[-1,1,0] (check: (1,1,4)x(2,2,-1)=(-9,9,0) -> +z=[-1,1,0])
        RA = np.vstack([unit([1, 1, 4]), unit([2, 2, -1]), unit([-1, 1, 0])])
        RB = np.vstack([unit([-1, -1, -4]), unit([2, 2, -1]), unit([1, -1, 0])])
        return dict(RA=RA, RB=RB, pxA=s18 * a0, pxB=s18 * a0, Ly=3.0 * a0, pz=s2 * a0, nx=2, nz=4, psi=0.0, surf="110")
    raise ValueError(name)


def build_gb_slab(name: str, a0: float, e_bulk_atom: float, calc: PACECalculator) -> tuple[Atoms, dict]:
    sp = make_gb_spec(name, a0)
    RA, RB = sp["RA"], sp["RB"]
    Ly, pz = sp["Ly"], sp["pz"]
    psi_deg = sp["psi"]
    tan_psi = np.tan(np.radians(psi_deg))
    if sp.get("asym"):
        LA = sp["nxA"] * sp["pxA"]
        LB = sp["nxB"] * sp["pxB"]
        Lx_base = LA + LB
        # Bulk GB opt on LA_opt = 6*a0, LB_opt = 5*a0 (already minimal!)
        LAb, LBb = 6.0 * a0, 5.0 * a0
        p_gb = (LAb, LBb)
    else:
        LA = LB = sp["nx"] * sp["pxA"]
        Lx_base = LA + LB
        p_gb = (sp["pxA"], sp["pxB"])
    Lz_slab = sp["nz"] * pz

    # Optimize rigid shifts (dy, rdel, dx) on minimal bulk bicrystal (for psi=0; reuse psi=0 shifts for inclined psi>0!)
    LAb, LBb = p_gb
    # If inclined, use exact zero-psi shifts for the same misorientation
    best_gb = None
    dy_list = [0.0, 0.25, 0.5] if "Sigma3" in name or "Asym" in name else [0.0, 0.15, 0.3, 0.5]
    dx_list = [0.0, 0.25] if "Sigma3" in name else [0.0, 0.2, 0.4]
    rdel_list = [1.4, 1.8]
    for dy in dy_list:
        for rdel in rdel_list:
            for dx in dx_list:
                pA = gen_bcc_in_box(RA, a0, 0.0, LAb, 0.0, Ly, 0.0, pz)
                pB = gen_bcc_in_box(RB, a0, -LBb, 0.0, 0.0, Ly, 0.0, pz)
                pB[:, 0] += LAb + LBb + dx
                pB[:, 1] = (pB[:, 1] + dy * Ly) % Ly
                pos = np.vstack([pA, pB]); pos[:, 0] += 0.5 * dx
                at = Atoms(f"Fe{len(pos)}", positions=pos, cell=[LAb + LBb + 2 * dx, Ly, pz], pbc=True)
                at = dedup_atoms(at, rdel)
                if len(at) < 10:
                    continue
                if min_distances(at)[0] < 1.5:
                    continue
                at = relax_atoms(at, calc, fmax=0.015, steps=120)
                if min_distances(at)[0] < 1.9:
                    continue
                gamma = (at.get_potential_energy() - len(at) * e_bulk_atom) / (2.0 * Ly * pz) * 16.02176634
                if gamma < 0.0:
                    continue
                if best_gb is None or gamma < best_gb[0]:
                    best_gb = (gamma, dy, rdel, dx, at)
    gamma_gb, best_dy, best_rdel, best_dx, _ = best_gb

    # Build slab (if psi > 0, GB plane at x_gb(z) = LA + (z - Lz_slab)*tan(psi), periodic wrap image at x = 0 + (z - Lz_slab)*tan(psi))
    if abs(psi_deg) < 1e-6:
        pA = gen_bcc_in_box(RA, a0, 0.0, LA, 0.0, Ly, 0.0, Lz_slab)
        pB = gen_bcc_in_box(RB, a0, -LB, 0.0, 0.0, Ly, 0.0, Lz_slab)
        pB[:, 0] += LA + LB + best_dx
        pB[:, 1] = (pB[:, 1] + best_dy * Ly) % Ly
        pos = np.vstack([pA, pB])
        pos[:, 0] += 0.5 * best_dx
        cell_x = Lx_base + 2 * best_dx
        x_gb_top = LA + 0.5 * best_dx
    else:
        # Generate full periodic A and B lattices across [0, Lx_base) x [0, Ly) x [0, Lz_slab), then slice by inclined planes!
        pA_all = gen_bcc_in_box(RA, a0, -Lx_base, 2 * Lx_base, 0.0, Ly, 0.0, Lz_slab)
        pB_all = gen_bcc_in_box(RB, a0, -Lx_base, 2 * Lx_base, 0.0, Ly, 0.0, Lz_slab)
        pB_all[:, 1] = (pB_all[:, 1] + best_dy * Ly) % Ly
        # Plane 1 (bottom-to-top central GB): x1(z) = LA + (z - Lz_slab)*tan_psi (hits x=LA at top z=Lz_slab!)
        # Plane 2 (outer GB): x2(z) = 0 + (z - Lz_slab)*tan_psi (periodic image at x1 - LA!)
        # Actually keep Grain A in [x2(z), x1(z)), Grain B in [x1(z), x2(z) + Lx_base)!
        x1_A = LA + (pA_all[:, 2] - Lz_slab) * tan_psi
        x2_A = (pA_all[:, 2] - Lz_slab) * tan_psi
        mA = (pA_all[:, 0] >= x2_A - 1e-6) & (pA_all[:, 0] < x1_A - 1e-6)
        pA = pA_all[mA].copy()

        x1_B = LA + (pB_all[:, 2] - Lz_slab) * tan_psi
        x2_B = (pB_all[:, 2] - Lz_slab) * tan_psi + Lx_base
        mB = (pB_all[:, 0] >= x1_B - 1e-6) & (pB_all[:, 0] < x2_B - 1e-6)
        pB = pB_all[mB].copy()
        # Wrap everything into [0, Lx_base)
        pos = np.vstack([pA, pB])
        pos[:, 0] = np.mod(pos[:, 0], Lx_base)
        cell_x = Lx_base
        x_gb_top = LA

    pos[:, 2] += 8.0
    slab = Atoms(f"Fe{len(pos)}", positions=pos, cell=[cell_x, Ly, Lz_slab + 16.0], pbc=(True, True, False))
    slab = dedup_atoms(slab, best_rdel if abs(psi_deg) < 1e-6 else 1.75)
    # Remove any single-atom extreme overlap (< 1.85 A) if inclined cut grazed two atoms
    if abs(psi_deg) > 1e-6:
        slab = dedup_atoms(slab, 1.95)
    z_min = float(slab.positions[:, 2].min())
    slab.set_constraint(FixAtoms(indices=[i for i, z in enumerate(slab.positions[:, 2]) if z < z_min + 2.8]))
    slab = relax_atoms(slab, calc, fmax=0.015, steps=220)
    min_ff = min_distances(slab)[0]
    info = {
        "name": name, "surface": sp["surf"], "psi_deg": psi_deg,
        "gamma_GB_bulk_J_m2": float(gamma_gb),
        "best_dy": best_dy, "best_dx_A": best_dx, "best_rdel_A": best_rdel,
        "n_Fe_slab": len(slab), "cell_A": [float(x) for x in np.diag(slab.cell)],
        "x_gb_top_A": float(x_gb_top), "min_FeFe_A": float(min_ff),
        "tan_psi": float(tan_psi),
    }
    return slab, info


def local_fe_volume_proxy(slab: Atoms, xyz: np.ndarray, k: int = 8) -> float:
    """Mean distance to k nearest Fe atoms as fast local free-volume / tensile-strain proxy."""
    Lx, Ly = float(slab.cell[0, 0]), float(slab.cell[1, 1])
    d = slab.positions - np.asarray(xyz)
    d[:, 0] -= Lx * np.round(d[:, 0] / Lx)
    d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
    ds = np.sort(np.sqrt(np.sum(d * d, axis=1)))
    return float(np.mean(ds[:k]))


def map_and_neb_gb(name: str, a0: float, e_bulk_atom: float, half_e_h2: float, e_sol_t: float, calc: PACECalculator, pot: str) -> dict:
    t0 = time.time()
    slab, info = build_gb_slab(name, a0, e_bulk_atom, calc)
    write(str(Path(__file__).resolve().parent / f"gb_{name}_{pot}.xyz"), slab)
    e0 = float(slab.get_potential_energy())
    Lx, Ly = float(slab.cell[0, 0]), float(slab.cell[1, 1])
    x_gb = info["x_gb_top_A"]
    tan_psi = info["tan_psi"]
    z_top = float(slab.positions[:, 2].max())
    fe_pos = slab.positions

    # 1. Fast SP surface screen across GB outcrop (x_gb - 4.2 .. x_gb + 4.2, full y period)
    xs = np.linspace(x_gb - 4.2, x_gb + 4.2, 15)
    ys = np.linspace(0.0, Ly, 15, endpoint=False)
    zs_try = [z_top - 0.5, z_top + 0.0, z_top + 0.5, z_top + 1.0]
    a_sp = slab.copy(); a_sp.append("H"); a_sp.calc = calc
    sp_pts = []
    for x in xs:
        for y in ys:
            best_e, best_z = np.inf, None
            for z in zs_try:
                d = fe_pos - np.array([x, y, z])
                d[:, 0] -= Lx * np.round(d[:, 0] / Lx); d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
                if np.min(np.sum(d * d, axis=1)) < 1.3 ** 2:
                    continue
                a_sp.positions[-1] = [x, y, z]
                e = float(a_sp.get_potential_energy())
                if e < best_e:
                    best_e, best_z = e, z
            if best_z is not None:
                sp_pts.append((best_e, x, y, best_z))
    sp_pts.sort(key=lambda t: t[0])

    # Choose diverse points: lowest-E (traps), intermediate, AND weak high-E (gateways!)
    # First pick well-separated local candidates spanning whole energy range
    chosen = []
    for e, x, y, z in sp_pts:
        if all(((x - px) ** 2 + min(abs(y - py), Ly - abs(y - py)) ** 2) > 0.75 ** 2 for px, py, _ in chosen):
            chosen.append((x, y, z))
        if len(chosen) >= 14:
            break
    near_sp = [t for t in sp_pts if abs(t[1] - x_gb) < 2.8]
    for e, x, y, z in near_sp[-4:]:
        if all(((x - cx) ** 2 + min(abs(y - cy), Ly - abs(y - cy)) ** 2) > 0.75 ** 2 for cx, cy, _ in chosen):
            chosen.append((x, y, z))

    sites = []
    for x, y, z in chosen:
        cand = slab.copy(); cand.append("H"); cand.positions[-1] = [x, y, z]
        cand = relax_local(cand, calc, center_xyz=[x, y, z], r_act=6.0, fmax=0.02, steps=90)
        p = cand.positions[-1]; hz = float(p[2] - z_top)
        if hz < -1.0:  # actually subsurface — skip from surface list
            continue
        e = float(cand.get_potential_energy() - e0 - half_e_h2)
        dup = False
        for s in sites:
            dxy = p[:2] - s["pos"][:2]
            dxy[0] -= Lx * round(dxy[0] / Lx); dxy[1] -= Ly * round(dxy[1] / Ly)
            if np.sqrt(np.dot(dxy, dxy) + (p[2] - s["pos"][2]) ** 2) < 0.38:
                if e < s["E_ads_eV"]:
                    s.update(E_ads_eV=e, pos=p.copy(), atoms=cand, h_A=hz)
                dup = True; break
        if not dup:
            sites.append({"E_ads_eV": e, "pos": p.copy(), "atoms": cand, "h_A": hz})
    sites.sort(key=lambda s: s["E_ads_eV"])

    # 2. Subsurface traps (1.2 .. 5.2 A below surface, following GB inclination x_gb(z)!)
    sub_sp = []
    for dz in np.linspace(-5.0, -1.2, 8):
        z = z_top + dz
        xc = x_gb + dz * tan_psi
        for dx in np.linspace(-3.8, 3.8, 11):
            for y in np.linspace(0.0, Ly, 13, endpoint=False):
                x = xc + dx
                d = fe_pos - np.array([x, y, z])
                d[:, 0] -= Lx * np.round(d[:, 0] / Lx); d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
                if np.min(np.sum(d * d, axis=1)) < 1.25 ** 2:
                    continue
                a_sp.positions[-1] = [x, y, z]
                sub_sp.append((float(a_sp.get_potential_energy()), x, y, z))
    sub_sp.sort(key=lambda t: t[0])
    sub_chosen = []
    for _, x, y, z in sub_sp:
        if all(((x - cx) ** 2 + min(abs(y - cy), Ly - abs(y - cy)) ** 2 + (z - cz) ** 2) > 0.8 ** 2 for cx, cy, cz in sub_chosen):
            sub_chosen.append((x, y, z))
        if len(sub_chosen) >= 12:
            break
    sub_sites = []
    for x, y, z in sub_chosen:
        cand = slab.copy(); cand.append("H"); cand.positions[-1] = [x, y, z]
        cand = relax_local(cand, calc, center_xyz=[x, y, z], r_act=6.0, fmax=0.02, steps=90)
        p = cand.positions[-1]; hz = float(p[2] - z_top)
        if -5.5 < hz < -0.95:
            e = float(cand.get_potential_energy() - e0 - half_e_h2)
            dup = False
            for s in sub_sites:
                dxy = p[:2] - s["pos"][:2]
                dxy[0] -= Lx * round(dxy[0] / Lx); dxy[1] -= Ly * round(dxy[1] / Ly)
                if np.sqrt(np.dot(dxy, dxy) + (p[2] - s["pos"][2]) ** 2) < 0.38:
                    if e < s["E_ads_eV"]:
                        s.update(E_ads_eV=e, pos=p.copy(), atoms=cand, h_A=hz)
                    dup = True; break
            if not dup:
                sub_sites.append({"E_ads_eV": e, "pos": p.copy(), "atoms": cand, "h_A": hz})
    sub_sites.sort(key=lambda s: s["E_ads_eV"])

    # 3. Select diverse GB surface starting sites (|x - x_gb| < 3.6 A) spanning deepest -> weakest!
    def x_rel(pos):
        dx = pos[0] - x_gb
        return float(dx - Lx * round(dx / Lx))

    gb_surf = [s for s in sites if abs(x_rel(s["pos"])) < 3.6]
    if len(gb_surf) < 5:
        gb_surf = sites
    # Pick up to 5 evenly spaced in E_ads (deepest, 25%, 50%, 75%, weakest!)
    if len(gb_surf) > 5:
        idxs = sorted(set([0, len(gb_surf) // 4, len(gb_surf) // 2, (3 * len(gb_surf)) // 4, len(gb_surf) - 1]))
        selected = [gb_surf[i] for i in idxs]
    else:
        selected = gb_surf

    # For each selected surface site, run fast CI-NEB to the nearest subsurface site within 4.2 A (preferring z < z_top - 0.95 A)!
    paths = []
    for si, s_ini in enumerate(selected):
        p0 = s_ini["pos"]
        cands = []
        for s_fin in sub_sites:
            dxy = s_fin["pos"][:2] - p0[:2]
            dxy[0] -= Lx * round(dxy[0] / Lx); dxy[1] -= Ly * round(dxy[1] / Ly)
            dist = float(np.sqrt(np.dot(dxy, dxy) + (s_fin["pos"][2] - p0[2]) ** 2))
            if 0.9 < dist < 4.2 and s_fin["h_A"] < -0.95:
                cands.append((dist, s_fin))
        cands.sort(key=lambda t: t[0])
        if not cands:
            continue
        targets = [cands[0]]
        for dist, s_fin in targets:
            nr = run_local_cineb(s_ini["atoms"], s_fin["atoms"], calc, n_images=9, r_act=6.0, fmax=0.03, steps=120, k=0.4)
            # Check if path visits a lower-energy intermediate minimum (two-step!)
            rel = np.array(nr["rel_energies_eV"])
            env_s = local_environment_metrics(nr["images"][nr["saddle_idx"]])
            paths.append({
                "site_rank": si,
                "E_ads_eV": s_ini["E_ads_eV"],
                "h_ini_A": s_ini["h_A"],
                "x_rel_GB_A": x_rel(p0),
                "E_sub_eV": s_fin["E_ads_eV"],
                "E_seg_sub_vs_bulkT_eV": s_fin["E_ads_eV"] - e_sol_t,
                "h_fin_A": s_fin["h_A"],
                "x_fin_rel_GB_A": x_rel(s_fin["pos"]),
                "dist_A": dist,
                "Ea_fwd_eV": nr["barrier_fwd_eV"],
                "Ea_rev_eV": nr["barrier_rev_eV"],
                "dE_eV": nr["delta_E_eV"],
                "E_TS_rel_H2_eV": s_ini["E_ads_eV"] + nr["barrier_fwd_eV"],
                "converged": nr["converged"],
                "fmax_final": nr["fmax_final"],
                "fe_vol_proxy_ini_A": local_fe_volume_proxy(slab, p0),
                "ini_env": local_environment_metrics(s_ini["atoms"]),
                "saddle_env": env_s,
                "rel_energies_eV": nr["rel_energies_eV"],
                "is_two_step": bool(np.min(rel[1:-1]) < -0.02 and np.min(rel[1:-1]) < rel[-1] - 0.05),
            })

    paths.sort(key=lambda r: r["Ea_fwd_eV"])
    info["elapsed_s"] = round(time.time() - t0, 1)
    info["n_surface_sites"] = len(sites)
    info["n_subsurface_sites"] = len(sub_sites)
    info["deepest_surface_Eads_eV"] = sites[0]["E_ads_eV"] if sites else None
    info["weakest_gb_surface_Eads_eV"] = gb_surf[-1]["E_ads_eV"] if gb_surf else None
    info["deepest_subsurface_Esol_eV"] = sub_sites[0]["E_ads_eV"] if sub_sites else None
    info["deepest_subsurface_Eseg_eV"] = (sub_sites[0]["E_ads_eV"] - e_sol_t) if sub_sites else None
    info["min_Ea_fwd_eV"] = paths[0]["Ea_fwd_eV"] if paths else None
    info["paths"] = paths
    if paths:
        print(f"[{pot}] {name} ({info['elapsed_s']}s): nFe={info['n_Fe_slab']}, gamma={info['gamma_GB_bulk_J_m2']:.3f}, Eads=[{info['deepest_surface_Eads_eV']:.3f},{info['weakest_gb_surface_Eads_eV']:.3f}], Esub_min={info['deepest_subsurface_Esol_eV']:.3f}, min_Ea={info['min_Ea_fwd_eV']:.3f} (from Eads={paths[0]['E_ads_eV']:.3f}, h_fin={paths[0]['h_fin_A']:.2f}, conv={paths[0]['converged']})", flush=True)
    else:
        print(f"[{pot}] {name} ({info['elapsed_s']}s): nFe={info['n_Fe_slab']}, gamma={info['gamma_GB_bulk_J_m2']:.3f}, n_surf={len(sites)}, n_sub={len(sub_sites)}, NO PATHS", flush=True)
    return info


GB_LIST = [
    "Sigma5_310_psi0",
    "Sigma5_310_psi20",
    "Sigma5_310_psi40",
    "Sigma5_210_psi0",
    "Sigma17_410_psi0",
    "Sigma5_Asym_100_430",
    "Sigma3_112_Fe110_psi0",
    "Sigma3_112_Fe110_psi30",
    "Sigma3_112_Fe111_psi0",
    "Sigma9_114_Fe110_psi0",
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pot", choices=["pace", "nqc"], required=True)
    ap.add_argument("--gbs", nargs="*", default=GB_LIST)
    args = ap.parse_args()
    vg = json.loads((Path(__file__).resolve().parent / f"validation_gates_{args.pot}.json").read_text())
    a0 = vg["bulk_fe"]["a0_A"]
    e_blk = vg["bulk_fe"]["E_bulk_eV_atom"]
    eh = vg["h2"]["half_E_H2_eV"]
    e_sol_t = vg["bulk_h"]["4x4x4"]["E_sol_T_eV"]
    calc = PACECalculator(args.pot)
    out = Path(__file__).resolve().parent / f"exp_gbs_{args.pot}.json"
    results = json.loads(out.read_text()) if out.exists() else {}
    for name in args.gbs:
        results[name] = map_and_neb_gb(name, a0, e_blk, eh, e_sol_t, calc, args.pot)
        out.write_text(json.dumps(results, indent=2))
    calc.close()
    print(f"[{args.pot}] ALL GBS DONE -> {out}", flush=True)


if __name__ == "__main__":
    main()
