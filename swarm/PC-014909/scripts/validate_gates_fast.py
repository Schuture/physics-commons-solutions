"""Fast, symmetry-aware mandatory validation gates for Fe-H_PACE and Fe-H_NQC-PACE (PC-014909)."""
from __future__ import annotations
import argparse
import json
import sys
import time
from pathlib import Path
import numpy as np
from ase import Atoms
from ase.build import bulk, bcc100, bcc110, bcc111
from ase.constraints import FixAtoms
from ase.io import write

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lmp_utils import (
    PACECalculator,
    relax_atoms,
    run_cineb,
    local_environment_metrics,
    h_frequencies_meV,
    htst_rate_s,
    min_distances,
)


def fit_h2(calc: PACECalculator) -> dict:
    box = 20.0
    a = Atoms("H2", positions=[[10.0, 10.0, 10.0], [10.0, 10.0, 10.75]], cell=[box, box, box], pbc=True)
    a = relax_atoms(a, calc, fmax=1e-4, steps=200)
    e_h2 = float(a.get_potential_energy())
    r_eq = float(a.get_distance(0, 1, mic=True))
    h1 = Atoms("H", positions=[[10.0, 10.0, 10.0]], cell=[box, box, box], pbc=True)
    h1.calc = calc
    e_h = float(h1.get_potential_energy())
    return {"E_H2_eV": e_h2, "half_E_H2_eV": 0.5 * e_h2, "E_H_atom_eV": e_h, "E_bind_eV": e_h2 - 2 * e_h, "r_eq_A": r_eq}


def fit_bulk_fe(calc: PACECalculator) -> dict:
    a_fine = np.linspace(2.80, 2.86, 13)
    e_fine, v_fine = [], []
    for av in a_fine:
        fe = bulk("Fe", "bcc", a=av, cubic=True)
        fe.calc = calc
        e_fine.append(fe.get_potential_energy() / len(fe))
        v_fine.append(fe.get_volume() / len(fe))
    e_fine, v_fine = np.array(e_fine), np.array(v_fine)
    p = np.polyfit(v_fine, e_fine, 4)
    dp = np.polyder(p)
    roots = [r.real for r in np.roots(dp) if abs(r.imag) < 1e-9 and v_fine.min() <= r.real <= v_fine.max()]
    v0 = float(roots[0])
    a0 = float((2.0 * v0) ** (1.0 / 3.0))
    d2p = np.polyder(dp)
    eV_A3_to_GPa = 160.2176634
    B_eos = float(v0 * np.polyval(d2p, v0) * eV_A3_to_GPa)
    fe0 = bulk("Fe", "bcc", a=a0, cubic=True)
    fe0.calc = calc
    e_coh = float(fe0.get_potential_energy() / len(fe0))
    s0 = fe0.get_stress()

    # Check stress-strain linearity at eps=0.005 and 0.01
    el = {}
    for eps in [0.005, 0.01]:
        c = np.array(fe0.get_cell())
        fp = fe0.copy(); cp = c.copy(); cp[0, 0] *= (1 + eps); fp.set_cell(cp, scale_atoms=True); fp.calc = calc
        fm = fe0.copy(); cm = c.copy(); cm[0, 0] *= (1 - eps); fm.set_cell(cm, scale_atoms=True); fm.calc = calc
        sp, sm = fp.get_stress(), fm.get_stress()
        C11 = float((sp[0] - sm[0]) / (2 * eps) * eV_A3_to_GPa)
        C12 = float((sp[1] - sm[1]) / (2 * eps) * eV_A3_to_GPa)
        fsp = fe0.copy(); csp = c.copy(); csp[1, 2] += 0.5 * eps * c[2, 2]; csp[2, 1] += 0.5 * eps * c[1, 1]; fsp.set_cell(csp, scale_atoms=True); fsp.calc = calc
        fsm = fe0.copy(); csm = c.copy(); csm[1, 2] -= 0.5 * eps * c[2, 2]; csm[2, 1] -= 0.5 * eps * c[1, 1]; fsm.set_cell(csm, scale_atoms=True); fsm.calc = calc
        C44 = float((fsp.get_stress()[3] - fsm.get_stress()[3]) / (2 * eps) * eV_A3_to_GPa)
        el[str(eps)] = {"C11_GPa": C11, "C12_GPa": C12, "C44_GPa": C44, "B_Cij_GPa": (C11 + 2 * C12) / 3.0}

    return {
        "a0_A": a0,
        "E_bulk_eV_atom": e_coh,
        "stress_at_a0_GPa": [float(x * eV_A3_to_GPa) for x in s0[:3]],
        "B_eos_GPa": B_eos,
        **el["0.005"],
        "elastic_eps_0.01": el["0.01"],
    }


def build_clean_slab(surface: str, a0: float, size: tuple[int, int, int], vacuum: float = 10.0, n_fix_layers: int = 3):
    fn = {"100": bcc100, "110": bcc110, "111": bcc111}[surface]
    slab = fn("Fe", size=size, a=a0, vacuum=vacuum, orthogonal=True)
    slab.pbc = (True, True, False)
    zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
    if n_fix_layers > 0:
        fix_idx = [i for i, z in enumerate(slab.positions[:, 2]) if z <= zs[n_fix_layers - 1] + 0.05]
        slab.set_constraint(FixAtoms(indices=fix_idx))
    return slab, zs


def surface_energy(surface: str, a0: float, e_bulk_atom: float, calc: PACECalculator, nlayers: int) -> float:
    slab, _ = build_clean_slab(surface, a0, (2, 2, nlayers), vacuum=10.0, n_fix_layers=0)
    slab = relax_atoms(slab, calc, fmax=0.005, steps=250)
    cell = slab.get_cell()
    area = float(np.linalg.norm(np.cross(cell[0], cell[1])))
    return float((slab.get_potential_energy() - len(slab) * e_bulk_atom) / (2.0 * area) * 16.02176634)


def bulk_h_tests(calc: PACECalculator, a0: float, half_e_h2: float) -> dict:
    out = {}
    for n in [4, 5]:
        sc = bulk("Fe", "bcc", a=a0, cubic=True) * (n, n, n)
        sc.calc = calc
        e0 = float(sc.get_potential_energy())
        shift = np.array([a0, a0, a0])
        t1 = sc.copy(); t1.append("H"); t1.positions[-1] = np.array([0.25, 0.5, 0.0]) * a0 + shift
        t1 = relax_atoms(t1, calc, fmax=0.005, steps=250)
        o1 = sc.copy(); o1.append("H"); o1.positions[-1] = np.array([0.5, 0.5, 0.0]) * a0 + shift
        o1 = relax_atoms(o1, calc, fmax=0.005, steps=250)
        t2 = sc.copy(); t2.append("H"); t2.positions[-1] = np.array([0.5, 0.25, 0.0]) * a0 + shift
        t2 = relax_atoms(t2, calc, fmax=0.005, steps=250)
        res = {
            "n_Fe": len(sc),
            "E_sol_T_eV": float(t1.get_potential_energy() - e0 - half_e_h2),
            "E_sol_O_eV": float(o1.get_potential_energy() - e0 - half_e_h2),
            "dE_O_minus_T_eV": float(o1.get_potential_energy() - t1.get_potential_energy()),
            "env_T": local_environment_metrics(t1),
            "env_O": local_environment_metrics(o1),
        }
        if n == 4:
            res["neb_TT"] = {}
            for nim in [11, 15]:
                nr = run_cineb(t1, t2, calc, n_images=nim, fmax=0.01, steps=350, k=0.5)
                if nim == 15:
                    fmin = h_frequencies_meV(t1, calc)
                    fts = h_frequencies_meV(nr["images"][nr["saddle_idx"]], calc)
                    nr["htst_300K"] = htst_rate_s(nr["barrier_fwd_eV"], fmin, fts, 300.0)
                    nr["freqs_min_meV"] = fmin.tolist()
                    nr["freqs_ts_meV"] = fts.tolist()
                    nr["saddle_env"] = local_environment_metrics(nr["images"][nr["saddle_idx"]])
                nr.pop("images")
                res["neb_TT"][str(nim)] = nr
        out[f"{n}x{n}x{n}"] = res
    return out


def test_fe100(calc: PACECalculator, a0: float, half_e_h2: float) -> dict:
    out = {}
    for (nx, ny, nz, nfix, label) in [(3, 3, 9, 3, "3x3_9L"), (4, 4, 9, 3, "4x4_9L"), (4, 4, 13, 4, "4x4_13L")]:
        slab, _ = build_clean_slab("100", a0, (nx, ny, nz), vacuum=10.0, n_fix_layers=nfix)
        slab = relax_atoms(slab, calc, fmax=0.005, steps=300)
        e0 = float(slab.get_potential_energy())
        zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
        zt, z2, z3, z4 = zs[-1], zs[-2], zs[-3], zs[-4]
        top = np.where(slab.positions[:, 2] > zt - 0.3)[0]
        p0 = slab.positions[top[int(np.argmin(np.linalg.norm(slab.positions[top, :2] - [slab.cell[0, 0] / 2, slab.cell[1, 1] / 2], axis=1)))]]

        def mk(xyz):
            a = slab.copy(); a.append("H"); a.positions[-1] = xyz
            a = relax_atoms(a, calc, fmax=0.005, steps=300)
            return a, float(a.get_potential_energy() - e0 - half_e_h2)

        s4f, e4f = mk([p0[0] + 0.5 * a0, p0[1] + 0.5 * a0, zt + 0.4])
        st1, et1 = mk([p0[0] + 0.5 * a0, p0[1], 0.5 * (zt + z2)])
        st2, et2 = mk([p0[0] + 0.5 * a0, p0[1], 0.5 * (z2 + z3)])
        st3, et3 = mk([p0[0] + 0.5 * a0, p0[1], 0.5 * (z3 + z4)])

        res = {
            "n_Fe": len(slab),
            "dz12_A": float(zt - z2), "dz23_A": float(z2 - z3), "dz34_A": float(z3 - z4),
            "E_ads_4F_eV": e4f, "h_4F_A": float(s4f.positions[-1, 2] - zt),
            "E_ads_T1_eV": et1, "h_T1_A": float(st1.positions[-1, 2] - zt),
            "E_ads_T2_eV": et2, "h_T2_A": float(st2.positions[-1, 2] - zt),
            "E_ads_T3_eV": et3, "h_T3_A": float(st3.positions[-1, 2] - zt),
            "env_4F": local_environment_metrics(s4f),
            "env_T1": local_environment_metrics(st1),
        }
        res["neb_4F_T1"] = {}
        for nim in ([11, 15, 21] if label == "4x4_9L" else [11]):
            nr = run_cineb(s4f, st1, calc, n_images=nim, fmax=0.015, steps=400, k=0.5)
            if label == "4x4_9L" and nim == 15:
                fmin = h_frequencies_meV(s4f, calc)
                fts = h_frequencies_meV(nr["images"][nr["saddle_idx"]], calc)
                nr["htst_300K"] = htst_rate_s(nr["barrier_fwd_eV"], fmin, fts, 300.0)
                nr["saddle_env"] = local_environment_metrics(nr["images"][nr["saddle_idx"]])
            nr.pop("images")
            res["neb_4F_T1"][str(nim)] = nr
        nr12 = run_cineb(st1, st2, calc, n_images=15 if label == "4x4_9L" else 11, fmax=0.015, steps=400, k=0.5)
        nr12["saddle_env"] = local_environment_metrics(nr12["images"][nr12["saddle_idx"]])
        nr12.pop("images")
        res["neb_T1_T2"] = nr12
        nr23 = run_cineb(st2, st3, calc, n_images=11, fmax=0.015, steps=400, k=0.5)
        nr23.pop("images")
        res["neb_T2_T3"] = nr23
        out[label] = res
    return out


def test_fe110(calc: PACECalculator, a0: float, half_e_h2: float) -> dict:
    out = {}
    for (nx, ny, nz, nfix, label) in [(4, 4, 7, 2, "4x4_7L"), (4, 4, 10, 3, "4x4_10L")]:
        slab, _ = build_clean_slab("110", a0, (nx, ny, nz), vacuum=10.0, n_fix_layers=nfix)
        slab = relax_atoms(slab, calc, fmax=0.005, steps=300)
        e0 = float(slab.get_potential_energy())
        zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
        zt, z2, z3 = zs[-1], zs[-2], zs[-3]
        top_idx = np.where(slab.positions[:, 2] > zt - 0.3)[0]
        c_xy = np.array([slab.cell[0, 0] / 2.0, slab.cell[1, 1] / 2.0])
        i0 = top_idx[int(np.argmin(np.linalg.norm(slab.positions[top_idx, :2] - c_xy, axis=1)))]
        p0 = slab.positions[i0]
        # Build exact 3F triangle from nearest top neighbors
        d_top = np.linalg.norm(slab.positions[top_idx, :2] - p0[:2], axis=1)
        ord_i = top_idx[np.argsort(d_top)]
        p1 = slab.positions[ord_i[1]]
        p2 = None
        for cand in ord_i[2:10]:
            pc = slab.positions[cand]
            if np.linalg.norm(pc[:2] - p0[:2]) < 1.05 * a0 and np.linalg.norm(pc[:2] - p1[:2]) < 1.05 * a0:
                p2 = pc; break
        c3f = np.mean([p0[:2], p1[:2], p2[:2]], axis=0)
        # Relax 3F
        s3f = slab.copy(); s3f.append("H"); s3f.positions[-1] = [c3f[0], c3f[1], zt + 0.9]
        s3f = relax_atoms(s3f, calc, fmax=0.005, steps=300)
        e3f = float(s3f.get_potential_energy() - e0 - half_e_h2)

        # Single-point check T1 between L1 and L2, and relax it
        t1 = slab.copy(); t1.append("H"); t1.positions[-1] = [c3f[0], c3f[1], 0.5 * (zt + z2)]
        t1 = relax_atoms(t1, calc, fmax=0.01, steps=250)
        t1_h = float(t1.positions[-1, 2] - zt)

        # Find exact bcc(110) T2 site between L2 and L3 directly from crystal geometry!
        # Screen single-point energy on 5x5x1 grid in (L2..L3), then relax only best 3!
        sp_cands = []
        a_sp = slab.copy(); a_sp.append("H"); a_sp.calc = calc
        for dx in np.linspace(-0.7 * a0, 0.7 * a0, 7):
            for dy in np.linspace(-0.7 * a0, 0.7 * a0, 7):
                a_sp.positions[-1] = [s3f.positions[-1, 0] + dx, s3f.positions[-1, 1] + dy, 0.5 * (z2 + z3)]
                # Only keep points > 1.2 A from any Fe
                dists = a_sp.get_distances(len(a_sp) - 1, range(len(slab)), mic=True)
                if dists.min() > 1.2:
                    sp_cands.append((float(a_sp.get_potential_energy()), dx, dy))
        sp_cands.sort(key=lambda x: x[0])
        best_t2 = None
        for _, dx, dy in sp_cands[:4]:
            cand = slab.copy(); cand.append("H")
            cand.positions[-1] = [s3f.positions[-1, 0] + dx, s3f.positions[-1, 1] + dy, 0.5 * (z2 + z3)]
            cand = relax_atoms(cand, calc, fmax=0.005, steps=250)
            hz = cand.positions[-1, 2]
            if z3 - 0.1 < hz < z2 + 0.1:
                e = float(cand.get_potential_energy() - e0 - half_e_h2)
                if best_t2 is None or e < best_t2[0]:
                    best_t2 = (e, cand)
        res = {
            "n_Fe": len(slab),
            "E_ads_3F_eV": e3f, "h_3F_A": float(s3f.positions[-1, 2] - zt),
            "T1_relaxed_h_A": t1_h,
            "env_3F": local_environment_metrics(s3f),
        }
        if best_t2 is not None:
            e_t2, s_t2 = best_t2
            res["E_ads_T2_eV"] = e_t2; res["h_T2_A"] = float(s_t2.positions[-1, 2] - zt)
            res["env_T2"] = local_environment_metrics(s_t2)
            nr = run_cineb(s3f, s_t2, calc, n_images=15, fmax=0.015, steps=450, k=0.5)
            fmin = h_frequencies_meV(s3f, calc)
            fts = h_frequencies_meV(nr["images"][nr["saddle_idx"]], calc)
            nr["htst_300K"] = htst_rate_s(nr["barrier_fwd_eV"], fmin, fts, 300.0)
            nr["saddle_env"] = local_environment_metrics(nr["images"][nr["saddle_idx"]])
            nr.pop("images")
            res["neb_3F_T2"] = nr
        out[label] = res
    return out


def test_fe111(calc: PACECalculator, a0: float, half_e_h2: float) -> dict:
    slab, _ = build_clean_slab("111", a0, (2, 2, 14), vacuum=10.0, n_fix_layers=4)
    slab = relax_atoms(slab, calc, fmax=0.005, steps=300)
    e0 = float(slab.get_potential_energy())
    zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
    zt, z2, z3, z4 = zs[-1], zs[-2], zs[-3], zs[-4]
    cx, cy = slab.cell[0, 0] / 2.0, slab.cell[1, 1] / 2.0

    # Fast single-point surface screen over one primitive cell near center
    a_sp = slab.copy(); a_sp.append("H"); a_sp.calc = calc
    sp_s = []
    for x in np.linspace(cx - 2.0, cx + 2.0, 9):
        for y in np.linspace(cy - 2.0, cy + 2.0, 9):
            a_sp.positions[-1] = [x, y, zt + 0.5]
            if a_sp.get_distances(len(a_sp) - 1, range(len(slab)), mic=True).min() > 1.2:
                sp_s.append((float(a_sp.get_potential_energy()), x, y))
    sp_s.sort(key=lambda t: t[0])
    best_s = None
    for _, x, y in sp_s[:5]:
        cand = slab.copy(); cand.append("H"); cand.positions[-1] = [x, y, zt + 0.5]
        cand = relax_atoms(cand, calc, fmax=0.005, steps=250)
        if cand.positions[-1, 2] > zt - 0.6:
            e = float(cand.get_potential_energy() - e0 - half_e_h2)
            if best_s is None or e < best_s[0]:
                best_s = (e, cand)
    es, s_surf = best_s
    sx, sy = s_surf.positions[-1, 0], s_surf.positions[-1, 1]

    # Fast single-point subsurface screen
    sp_b = []
    for dx in np.linspace(-2.0, 2.0, 9):
        for dy in np.linspace(-2.0, 2.0, 9):
            for z0 in [0.5 * (z2 + z3), 0.5 * (z3 + z4)]:
                a_sp.positions[-1] = [sx + dx, sy + dy, z0]
                if a_sp.get_distances(len(a_sp) - 1, range(len(slab)), mic=True).min() > 1.2:
                    sp_b.append((float(a_sp.get_potential_energy()), dx, dy, z0))
    sp_b.sort(key=lambda t: t[0])
    best_b = None
    for _, dx, dy, z0 in sp_b[:6]:
        cand = slab.copy(); cand.append("H"); cand.positions[-1] = [sx + dx, sy + dy, z0]
        cand = relax_atoms(cand, calc, fmax=0.005, steps=250)
        hz = cand.positions[-1, 2]
        if z4 - 0.6 < hz < z2 - 0.1:
            e = float(cand.get_potential_energy() - e0 - half_e_h2)
            if best_b is None or e < best_b[0]:
                best_b = (e, cand)
    res = {"n_Fe": len(slab), "E_ads_min_eV": es, "h_min_A": float(s_surf.positions[-1, 2] - zt), "env_min": local_environment_metrics(s_surf)}
    if best_b is not None:
        eb, s_sub = best_b
        res["E_sub_eV"] = eb; res["h_sub_A"] = float(s_sub.positions[-1, 2] - zt)
        nr = run_cineb(s_surf, s_sub, calc, n_images=15, fmax=0.02, steps=450, k=0.5)
        nr["saddle_env"] = local_environment_metrics(nr["images"][nr["saddle_idx"]])
        nr.pop("images")
        res["neb_111"] = nr
    return res


def build_sigma5_310_slab(a0: float, e_bulk_atom: float, calc: PACECalculator, n_gb_periods_x: int = 2, n_z: int = 9, n_y_repeat: int = 1):
    L_gb = np.sqrt(10.0) * a0
    Lx_half = n_gb_periods_x * L_gb
    Lx = 2.0 * Lx_half
    Ly = n_y_repeat * L_gb
    Lz_slab = n_z * 0.5 * a0
    Lz = Lz_slab + 16.0

    def gen_half(sign_x: int, x_min: float, x_max: float, ly: float, lz: float):
        ex = np.array([3.0 * sign_x, 1.0, 0.0]) / np.sqrt(10.0)
        ey = np.array([-1.0, 3.0 * sign_x, 0.0]) / np.sqrt(10.0)
        ez = np.cross(ex, ey)
        R = np.vstack([ex, ey, ez])
        corners = np.array([[x, y, z] for x in (x_min, x_max) for y in (0.0, ly) for z in (0.0, lz)]) / a0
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
            m = (rr[:, 0] >= x_min - 1e-6) & (rr[:, 0] < x_max - 1e-6) & (rr[:, 1] >= -1e-6) & (rr[:, 1] < ly - 1e-6) & (rr[:, 2] >= -1e-6) & (rr[:, 2] < lz - 1e-6)
            if np.any(m):
                pts.append(rr[m])
        return np.vstack(pts)

    # Optimize bulk GB rigid shift (dy, dx, r_del) on n_px=1 (40 atoms, super fast!)
    best_gb = None
    for dy in [0.0, 0.1, 0.25, 0.4, 0.5]:
        for rdel in [1.4, 1.75]:
            for dx_gb in [0.0, 0.25, 0.40]:
                Lx_h = L_gb
                pA = gen_half(+1, 0.0, Lx_h, L_gb, a0)
                pB = gen_half(-1, -Lx_h, 0.0, L_gb, a0)
                pB[:, 0] += 2 * Lx_h + dx_gb
                pB[:, 1] = (pB[:, 1] + dy * L_gb) % L_gb
                pos = np.vstack([pA, pB])
                pos[:, 0] += 0.5 * dx_gb
                at = Atoms(f"Fe{len(pos)}", positions=pos, cell=[2 * Lx_h + 2 * dx_gb, L_gb, a0], pbc=True)
                keep = np.ones(len(at), dtype=bool)
                dm = at.get_all_distances(mic=True)
                for i in range(len(at)):
                    if keep[i]:
                        for j in range(i + 1, len(at)):
                            if keep[j] and dm[i, j] < rdel:
                                keep[j] = False
                at = at[keep]
                at = relax_atoms(at, calc, fmax=0.01, steps=150)
                gamma = (at.get_potential_energy() - len(at) * e_bulk_atom) / (2.0 * L_gb * a0) * 16.02176634
                if best_gb is None or gamma < best_gb[0]:
                    best_gb = (gamma, dy, rdel, dx_gb, at)

    gamma_gb, best_dy, best_rdel, best_dx, gb_bulk = best_gb
    # Check 2-period bulk GB energy convergence too
    pA = gen_half(+1, 0.0, Lx_half, Ly, Lz_slab)
    pB = gen_half(-1, -Lx_half, 0.0, Ly, Lz_slab)
    pB[:, 0] += Lx + best_dx
    pB[:, 1] = (pB[:, 1] + best_dy * L_gb) % Ly
    pos = np.vstack([pA, pB])
    pos[:, 0] += 0.5 * best_dx
    pos[:, 2] += 8.0
    slab = Atoms(f"Fe{len(pos)}", positions=pos, cell=[Lx + 2 * best_dx, Ly, Lz], pbc=(True, True, False))
    keep = np.ones(len(slab), dtype=bool)
    dm = slab.get_all_distances(mic=True)
    for i in range(len(slab)):
        if keep[i]:
            for j in range(i + 1, len(slab)):
                if keep[j] and dm[i, j] < best_rdel:
                    keep[j] = False
    slab = slab[keep]
    z_min = slab.positions[:, 2].min()
    slab.set_constraint(FixAtoms(indices=[i for i, z in enumerate(slab.positions[:, 2]) if z < z_min + 1.1 * a0]))
    slab = relax_atoms(slab, calc, fmax=0.01, steps=250)
    return slab, {"gamma_GB_J_m2": float(gamma_gb), "best_dy_frac": best_dy, "best_dx_gb_A": best_dx, "best_rdel_A": best_rdel, "n_Fe_bulk_gb": len(gb_bulk), "n_Fe_slab": len(slab), "min_FeFe_slab_A": min_distances(slab)[0]}


def test_sigma5(calc: PACECalculator, a0: float, e_bulk_atom: float, half_e_h2: float, e_sol_t: float, pot: str) -> dict:
    slab, info = build_sigma5_310_slab(a0, e_bulk_atom, calc, n_gb_periods_x=2, n_z=9, n_y_repeat=1)
    write(str(Path(__file__).resolve().parent / f"sigma5_310_{pot}.xyz"), slab)
    e0 = float(slab.get_potential_energy())
    L_gb = np.sqrt(10.0) * a0
    Lx, Ly = float(slab.cell[0, 0]), float(slab.cell[1, 1])
    x_gb = Lx / 2.0
    z_top = float(slab.positions[:, 2].max())

    # Fast single-point surface screen on fine grid (13 x 15 x 3 heights = ~585 SP evals -> ~5 sec!)
    xs = np.linspace(x_gb - 3.6, x_gb + 3.6, 13)
    ys = np.linspace(0.0, Ly, 15, endpoint=False)
    zs_try = [z_top - 0.3, z_top + 0.3, z_top + 0.9]
    a_sp = slab.copy(); a_sp.append("H"); a_sp.calc = calc
    fe_pos = slab.positions
    E_grid = np.full((len(xs), len(ys)), np.inf)
    Z_best = np.zeros((len(xs), len(ys)))
    for ix, x in enumerate(xs):
        for iy, y in enumerate(ys):
            for z in zs_try:
                # Quick MIC distance filter
                d = fe_pos - np.array([x, y, z])
                d[:, 0] -= Lx * np.round(d[:, 0] / Lx)
                d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
                if np.min(np.sum(d * d, axis=1)) < 1.35 ** 2:
                    continue
                a_sp.positions[-1] = [x, y, z]
                e = float(a_sp.get_potential_energy())
                if e < E_grid[ix, iy]:
                    E_grid[ix, iy] = e; Z_best[ix, iy] = z

    # Pick local minima + deepest overall + top-18 lowest points spread out
    cands = []
    for ix in range(len(xs)):
        for iy in range(len(ys)):
            if np.isfinite(E_grid[ix, iy]):
                cands.append((E_grid[ix, iy], ix, iy))
    cands.sort(key=lambda t: t[0])
    chosen = []
    for e, ix, iy in cands:
        x, y, z = xs[ix], ys[iy], Z_best[ix, iy]
        if all(((x - cx) ** 2 + (min(abs(y - cy), Ly - abs(y - cy))) ** 2) > 0.7 ** 2 for cx, cy, _ in chosen):
            chosen.append((x, y, z))
        if len(chosen) >= 22:
            break

    sites = []
    for x, y, z in chosen:
        cand = slab.copy(); cand.append("H"); cand.positions[-1] = [x, y, z]
        cand = relax_atoms(cand, calc, fmax=0.015, steps=180)
        p = cand.positions[-1]
        e = float(cand.get_potential_energy() - e0 - half_e_h2)
        dup = False
        for s in sites:
            dxy = p[:2] - s["pos"][:2]
            dxy[0] -= Lx * round(dxy[0] / Lx)
            dxy[1] -= Ly * round(dxy[1] / Ly)
            if np.sqrt(np.dot(dxy, dxy) + (p[2] - s["pos"][2]) ** 2) < 0.35:
                if e < s["E_ads_eV"]:
                    s["E_ads_eV"] = e; s["pos"] = p.copy(); s["atoms"] = cand; s["h_A"] = float(p[2] - z_top)
                dup = True; break
        if not dup:
            sites.append({"E_ads_eV": e, "pos": p.copy(), "atoms": cand, "h_A": float(p[2] - z_top)})
    sites.sort(key=lambda s: s["E_ads_eV"])

    # Fast single-point subsurface screen below GB
    sub_xs = np.linspace(x_gb - 2.6, x_gb + 2.6, 11)
    sub_ys = np.linspace(0.0, Ly, 13, endpoint=False)
    sub_zs = np.linspace(z_top - 4.5, z_top - 1.0, 8)
    sub_sp = []
    for x in sub_xs:
        for y in sub_ys:
            for z in sub_zs:
                d = fe_pos - np.array([x, y, z])
                d[:, 0] -= Lx * np.round(d[:, 0] / Lx)
                d[:, 1] -= Ly * np.round(d[:, 1] / Ly)
                if np.min(np.sum(d * d, axis=1)) < 1.3 ** 2:
                    continue
                a_sp.positions[-1] = [x, y, z]
                sub_sp.append((float(a_sp.get_potential_energy()), x, y, z))
    sub_sp.sort(key=lambda t: t[0])
    chosen_sub = []
    for _, x, y, z in sub_sp:
        if all(((x - cx) ** 2 + min(abs(y - cy), Ly - abs(y - cy)) ** 2 + (z - cz) ** 2) > 0.8 ** 2 for cx, cy, cz in chosen_sub):
            chosen_sub.append((x, y, z))
        if len(chosen_sub) >= 16:
            break
    sub_sites = []
    for x, y, z in chosen_sub:
        cand = slab.copy(); cand.append("H"); cand.positions[-1] = [x, y, z]
        cand = relax_atoms(cand, calc, fmax=0.015, steps=180)
        p = cand.positions[-1]; hz = p[2] - z_top
        if -5.0 < hz < -0.9:
            e = float(cand.get_potential_energy() - e0 - half_e_h2)
            dup = False
            for s in sub_sites:
                dxy = p[:2] - s["pos"][:2]
                dxy[0] -= Lx * round(dxy[0] / Lx); dxy[1] -= Ly * round(dxy[1] / Ly)
                if np.sqrt(np.dot(dxy, dxy) + (p[2] - s["pos"][2]) ** 2) < 0.35:
                    if e < s["E_ads_eV"]:
                        s["E_ads_eV"] = e; s["pos"] = p.copy(); s["atoms"] = cand; s["h_A"] = float(hz)
                    dup = True; break
            if not dup:
                sub_sites.append({"E_ads_eV": e, "pos": p.copy(), "atoms": cand, "h_A": float(hz)})
    sub_sites.sort(key=lambda s: s["E_ads_eV"])

    # NEB from deepest surface site (site 4 analog!) to 2 closest subsurface sites
    deepest = sites[0]
    p4 = deepest["pos"]
    cands_sub = []
    for s in sub_sites:
        dxy = s["pos"][:2] - p4[:2]
        dxy[0] -= Lx * round(dxy[0] / Lx); dxy[1] -= Ly * round(dxy[1] / Ly)
        dist = float(np.sqrt(np.dot(dxy, dxy) + (s["pos"][2] - p4[2]) ** 2))
        if dist < 4.0:
            cands_sub.append((dist, s))
    cands_sub.sort(key=lambda x: x[0])
    site4_nebs = []
    for dist, ssub in cands_sub[:2]:
        nr = run_cineb(deepest["atoms"], ssub["atoms"], calc, n_images=13, fmax=0.025, steps=350, k=0.5)
        nr["dist_A"] = dist; nr["E_sub_eV"] = ssub["E_ads_eV"]; nr["h_sub_A"] = ssub["h_A"]
        nr["saddle_env"] = local_environment_metrics(nr["images"][nr["saddle_idx"]])
        nr.pop("images")
        site4_nebs.append(nr)

    info["n_unique_surface_sites"] = len(sites)
    info["surface_sites"] = [
        {"E_ads_eV": s["E_ads_eV"], "h_A": s["h_A"], "x_rel_GB_A": float(s["pos"][0] - x_gb), "y_A": float(s["pos"][1]), "env": local_environment_metrics(s["atoms"])}
        for s in sites
    ]
    info["n_unique_subsurface_sites"] = len(sub_sites)
    info["subsurface_sites"] = [
        {"E_sol_eV": s["E_ads_eV"], "E_seg_vs_bulkT_eV": s["E_ads_eV"] - e_sol_t, "h_A": s["h_A"], "x_rel_GB_A": float(s["pos"][0] - x_gb)}
        for s in sub_sites[:8]
    ]
    info["site4_nebs"] = site4_nebs
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pot", choices=["pace", "nqc"], required=True)
    args = ap.parse_args()
    pot = args.pot
    t0 = time.time()
    calc = PACECalculator(pot)
    h2 = fit_h2(calc); print(f"[{pot}] H2 ({time.time()-t0:.1f}s):", h2, flush=True)
    blk = fit_bulk_fe(calc); print(f"[{pot}] Bulk Fe ({time.time()-t0:.1f}s): a0={blk['a0_A']:.4f}, C11={blk['C11_GPa']:.1f}, C12={blk['C12_GPa']:.1f}, C44={blk['C44_GPa']:.1f}, B_eos={blk['B_eos_GPa']:.1f}, B_Cij={blk['B_Cij_GPa']:.1f}", flush=True)
    gammas = {s: surface_energy(s, blk["a0_A"], blk["E_bulk_eV_atom"], calc, 11 if s != "111" else 15) for s in ["100", "110", "111"]}
    print(f"[{pot}] Surface energies ({time.time()-t0:.1f}s):", {k: round(v, 3) for k, v in gammas.items()}, flush=True)
    bh = bulk_h_tests(calc, blk["a0_A"], h2["half_E_H2_eV"])
    print(f"[{pot}] Bulk H ({time.time()-t0:.1f}s): E_T={bh['4x4x4']['E_sol_T_eV']:.4f}, dE_OT={bh['4x4x4']['dE_O_minus_T_eV']:.4f}, TT(15)={bh['4x4x4']['neb_TT']['15']['barrier_fwd_eV']:.4f}", flush=True)
    s100 = test_fe100(calc, blk["a0_A"], h2["half_E_H2_eV"])
    print(f"[{pot}] Fe(100) ({time.time()-t0:.1f}s): 4F={s100['4x4_9L']['E_ads_4F_eV']:.4f}, T1={s100['4x4_9L']['E_ads_T1_eV']:.4f}, 4F->T1={s100['4x4_9L']['neb_4F_T1']['15']['barrier_fwd_eV']:.4f}, T1->T2={s100['4x4_9L']['neb_T1_T2']['barrier_fwd_eV']:.4f}", flush=True)
    s110 = test_fe110(calc, blk["a0_A"], h2["half_E_H2_eV"])
    print(f"[{pot}] Fe(110) ({time.time()-t0:.1f}s): 3F={s110['4x4_7L']['E_ads_3F_eV']:.4f}, T1_h={s110['4x4_7L']['T1_relaxed_h_A']:.3f}, 3F->T2={s110['4x4_7L'].get('neb_3F_T2',{}).get('barrier_fwd_eV')}", flush=True)
    s111 = test_fe111(calc, blk["a0_A"], h2["half_E_H2_eV"])
    print(f"[{pot}] Fe(111) ({time.time()-t0:.1f}s): min={s111['E_ads_min_eV']:.4f}, sub={s111.get('E_sub_eV')}, neb={s111.get('neb_111',{}).get('barrier_fwd_eV')}", flush=True)
    sig5 = test_sigma5(calc, blk["a0_A"], blk["E_bulk_eV_atom"], h2["half_E_H2_eV"], bh["4x4x4"]["E_sol_T_eV"], pot)
    print(f"[{pot}] Sigma5(310)/Fe(100) ({time.time()-t0:.1f}s): gamma={sig5['gamma_GB_J_m2']:.3f}, nFe={sig5['n_Fe_slab']}, top_Eads={sig5['surface_sites'][0]['E_ads_eV']:.4f}, sub_Esol={sig5['subsurface_sites'][0]['E_sol_eV']:.4f}, site4_nebs={[(round(x['barrier_fwd_eV'],3), round(x['dist_A'],2), x['converged']) for x in sig5['site4_nebs']]}", flush=True)
    calc.close()
    out = Path(__file__).resolve().parent / f"validation_gates_{pot}.json"
    out.write_text(json.dumps({"pot": pot, "h2": h2, "bulk_fe": blk, "surface_energies_J_m2": gammas, "bulk_h": bh, "fe100": s100, "fe110": s110, "fe111": s111, "sigma5_310_fe100": sig5}, indent=2))
    print(f"[{pot}] DONE in {time.time()-t0:.1f}s -> {out}", flush=True)


if __name__ == "__main__":
    main()
