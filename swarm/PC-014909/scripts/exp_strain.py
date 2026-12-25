"""Experiment A: Pure biaxial and uniaxial strain baselines on flat Fe(100) and Fe(110) (PC-014909)."""
from __future__ import annotations
import argparse
import json
import sys
import time
from pathlib import Path
import numpy as np
from ase.build import bcc100, bcc110
from ase.constraints import FixAtoms

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lmp_utils import (
    PACECalculator,
    relax_atoms,
    run_cineb,
    local_environment_metrics,
    h_frequencies_meV,
    htst_rate_s,
)


def strained_fe100(calc: PACECalculator, a0: float, half_e_h2: float, exx: float, eyy: float, label: str) -> dict:
    # Apply lateral strain (exx, eyy) and relax z (free surface handles Poisson relaxation!)
    slab = bcc100("Fe", size=(4, 4, 9), a=a0, vacuum=10.0, orthogonal=True)
    slab.pbc = (True, True, False)
    c = np.array(slab.get_cell())
    c[0, 0] *= (1.0 + exx)
    c[1, 1] *= (1.0 + eyy)
    slab.set_cell(c, scale_atoms=True)
    zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
    slab.set_constraint(FixAtoms(indices=[i for i, z in enumerate(slab.positions[:, 2]) if z <= zs[2] + 0.05]))
    slab = relax_atoms(slab, calc, fmax=0.005, steps=300)
    e0 = float(slab.get_potential_energy())
    zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
    zt, z2, z3 = zs[-1], zs[-2], zs[-3]
    top = np.where(slab.positions[:, 2] > zt - 0.3)[0]
    p0 = slab.positions[top[int(np.argmin(np.linalg.norm(slab.positions[top, :2] - [slab.cell[0, 0] / 2, slab.cell[1, 1] / 2], axis=1)))]]
    ax = a0 * (1.0 + exx)
    ay = a0 * (1.0 + eyy)

    def mk(xyz):
        a = slab.copy(); a.append("H"); a.positions[-1] = xyz
        a = relax_atoms(a, calc, fmax=0.005, steps=300)
        return a, float(a.get_potential_energy() - e0 - half_e_h2)

    s4f, e4f = mk([p0[0] + 0.5 * ax, p0[1] + 0.5 * ay, zt + 0.4])
    # Along x-bridge and y-bridge (differ under uniaxial strain!)
    st1x, et1x = mk([p0[0] + 0.5 * ax, p0[1], 0.5 * (zt + z2)])
    st2x, et2x = mk([p0[0] + 0.5 * ax, p0[1], 0.5 * (z2 + z3)])
    n1 = run_cineb(s4f, st1x, calc, n_images=13, fmax=0.015, steps=350, k=0.5)
    n2 = run_cineb(st1x, st2x, calc, n_images=13, fmax=0.015, steps=350, k=0.5)
    # Effective overall peak relative to 4F
    peak_1 = n1["barrier_fwd_eV"]
    peak_2 = et1x - e4f + n2["barrier_fwd_eV"]
    res = {
        "label": label, "surface": "100", "exx": exx, "eyy": eyy,
        "dz12_A": float(zt - z2), "dz23_A": float(z2 - z3),
        "E_ads_4F_eV": e4f, "h_4F_A": float(s4f.positions[-1, 2] - zt),
        "E_T1_eV": et1x, "h_T1_A": float(st1x.positions[-1, 2] - zt),
        "E_T2_eV": et2x, "h_T2_A": float(st2x.positions[-1, 2] - zt),
        "Ea_4F_T1_eV": n1["barrier_fwd_eV"], "Ea_rev_T1_4F_eV": n1["barrier_rev_eV"],
        "Ea_T1_T2_eV": n2["barrier_fwd_eV"], "Ea_rev_T2_T1_eV": n2["barrier_rev_eV"],
        "Ea_eff_tot_eV": float(max(peak_1, peak_2)),
        "conv_1": n1["converged"], "conv_2": n2["converged"],
        "saddle1_env": local_environment_metrics(n1["images"][n1["saddle_idx"]]),
        "saddle2_env": local_environment_metrics(n2["images"][n2["saddle_idx"]]),
        "t1_still_below": bool(st1x.positions[-1, 2] - zt < 0.2),
    }
    # If uniaxial (exx != eyy), also check y-bridge!
    if abs(exx - eyy) > 1e-6:
        st1y, et1y = mk([p0[0], p0[1] + 0.5 * ay, 0.5 * (zt + z2)])
        st2y, et2y = mk([p0[0], p0[1] + 0.5 * ay, 0.5 * (z2 + z3)])
        n1y = run_cineb(s4f, st1y, calc, n_images=13, fmax=0.015, steps=350, k=0.5)
        n2y = run_cineb(st1y, st2y, calc, n_images=13, fmax=0.015, steps=350, k=0.5)
        res["y_bridge"] = {
            "E_T1_eV": et1y, "E_T2_eV": et2y,
            "Ea_4F_T1_eV": n1y["barrier_fwd_eV"],
            "Ea_T1_T2_eV": n2y["barrier_fwd_eV"],
            "Ea_eff_tot_eV": float(max(n1y["barrier_fwd_eV"], et1y - e4f + n2y["barrier_fwd_eV"])),
            "conv_1": n1y["converged"], "conv_2": n2y["converged"],
        }
    return res


def strained_fe110(calc: PACECalculator, a0: float, half_e_h2: float, eps: float, label: str) -> dict:
    slab = bcc110("Fe", size=(4, 4, 7), a=a0, vacuum=10.0, orthogonal=True)
    slab.pbc = (True, True, False)
    c = np.array(slab.get_cell())
    c[0, 0] *= (1.0 + eps)
    c[1, 1] *= (1.0 + eps)
    slab.set_cell(c, scale_atoms=True)
    zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
    slab.set_constraint(FixAtoms(indices=[i for i, z in enumerate(slab.positions[:, 2]) if z <= zs[1] + 0.05]))
    slab = relax_atoms(slab, calc, fmax=0.005, steps=300)
    e0 = float(slab.get_potential_energy())
    zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
    zt, z2, z3 = zs[-1], zs[-2], zs[-3]
    top_idx = np.where(slab.positions[:, 2] > zt - 0.3)[0]
    c_xy = np.array([slab.cell[0, 0] / 2.0, slab.cell[1, 1] / 2.0])
    i0 = top_idx[int(np.argmin(np.linalg.norm(slab.positions[top_idx, :2] - c_xy, axis=1)))]
    p0 = slab.positions[i0]
    d_top = np.linalg.norm(slab.positions[top_idx, :2] - p0[:2], axis=1)
    ord_i = top_idx[np.argsort(d_top)]
    p1 = slab.positions[ord_i[1]]
    p2 = None
    for cand in ord_i[2:10]:
        pc = slab.positions[cand]
        if np.linalg.norm(pc[:2] - p0[:2]) < 1.15 * a0 * (1 + eps) and np.linalg.norm(pc[:2] - p1[:2]) < 1.15 * a0 * (1 + eps):
            p2 = pc; break
    c3f = np.mean([p0[:2], p1[:2], p2[:2]], axis=0)
    s3f = slab.copy(); s3f.append("H"); s3f.positions[-1] = [c3f[0], c3f[1], zt + 0.9]
    s3f = relax_atoms(s3f, calc, fmax=0.005, steps=300)
    e3f = float(s3f.get_potential_energy() - e0 - half_e_h2)

    # Locate T2 between L2 and L3 via fast SP grid
    a_sp = slab.copy(); a_sp.append("H"); a_sp.calc = calc
    sp = []
    sc = a0 * (1.0 + eps)
    for dx in np.linspace(-0.7 * sc, 0.7 * sc, 7):
        for dy in np.linspace(-0.7 * sc, 0.7 * sc, 7):
            a_sp.positions[-1] = [s3f.positions[-1, 0] + dx, s3f.positions[-1, 1] + dy, 0.5 * (z2 + z3)]
            if a_sp.get_distances(len(a_sp) - 1, range(len(slab)), mic=True).min() > 1.15:
                sp.append((float(a_sp.get_potential_energy()), dx, dy))
    sp.sort(key=lambda t: t[0])
    best_t2 = None
    for _, dx, dy in sp[:3]:
        cand = slab.copy(); cand.append("H"); cand.positions[-1] = [s3f.positions[-1, 0] + dx, s3f.positions[-1, 1] + dy, 0.5 * (z2 + z3)]
        cand = relax_atoms(cand, calc, fmax=0.005, steps=250)
        hz = cand.positions[-1, 2]
        if z3 - 0.1 < hz < z2 + 0.1:
            e = float(cand.get_potential_energy() - e0 - half_e_h2)
            if best_t2 is None or e < best_t2[0]:
                best_t2 = (e, cand)
    e_t2, s_t2 = best_t2
    nr = run_cineb(s3f, s_t2, calc, n_images=13, fmax=0.015, steps=400, k=0.5)
    return {
        "label": label, "surface": "110", "exx": eps, "eyy": eps,
        "dz12_A": float(zt - z2), "dz23_A": float(z2 - z3),
        "E_ads_3F_eV": e3f, "h_3F_A": float(s3f.positions[-1, 2] - zt),
        "E_T2_eV": e_t2, "h_T2_A": float(s_t2.positions[-1, 2] - zt),
        "Ea_3F_T2_eV": nr["barrier_fwd_eV"], "Ea_rev_T2_3F_eV": nr["barrier_rev_eV"],
        "Ea_eff_tot_eV": nr["barrier_fwd_eV"],
        "conv": nr["converged"],
        "saddle_env": local_environment_metrics(nr["images"][nr["saddle_idx"]]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pot", choices=["pace", "nqc"], required=True)
    args = ap.parse_args()
    t0 = time.time()
    vg = json.loads((Path(__file__).resolve().parent / f"validation_gates_{args.pot}.json").read_text())
    a0 = vg["bulk_fe"]["a0_A"]
    eh = vg["h2"]["half_E_H2_eV"]
    calc = PACECalculator(args.pot)
    rows = []
    # Biaxial Fe(100)
    for eps in [-0.04, -0.02, 0.0, 0.02, 0.04]:
        r = strained_fe100(calc, a0, eh, eps, eps, f"Fe100_bi_{eps:+.2f}")
        rows.append(r)
        print(f"[{args.pot}] {r['label']}: E4F={r['E_ads_4F_eV']:.4f}, T1={r['E_T1_eV']:.4f}, 4F->T1={r['Ea_4F_T1_eV']:.4f}, T1->T2={r['Ea_T1_T2_eV']:.4f}, eff={r['Ea_eff_tot_eV']:.4f}", flush=True)
    # Uniaxial Fe(100)
    for eps in [-0.04, -0.02, 0.02, 0.04]:
        r = strained_fe100(calc, a0, eh, eps, 0.0, f"Fe100_uni_{eps:+.2f}")
        rows.append(r)
        print(f"[{args.pot}] {r['label']}: E4F={r['E_ads_4F_eV']:.4f}, x(4F->T1={r['Ea_4F_T1_eV']:.4f}, eff={r['Ea_eff_tot_eV']:.4f}), y(4F->T1={r['y_bridge']['Ea_4F_T1_eV']:.4f}, eff={r['y_bridge']['Ea_eff_tot_eV']:.4f})", flush=True)
    # Biaxial Fe(110)
    for eps in [-0.04, -0.02, 0.0, 0.02, 0.04]:
        r = strained_fe110(calc, a0, eh, eps, f"Fe110_bi_{eps:+.2f}")
        rows.append(r)
        print(f"[{args.pot}] {r['label']}: E3F={r['E_ads_3F_eV']:.4f}, T2={r['E_T2_eV']:.4f}, 3F->T2={r['Ea_3F_T2_eV']:.4f}", flush=True)
    calc.close()
    out = Path(__file__).resolve().parent / f"exp_strain_{args.pot}.json"
    out.write_text(json.dumps(rows, indent=2))
    print(f"[{args.pot}] DONE strain in {time.time()-t0:.1f}s -> {out}", flush=True)


if __name__ == "__main__":
    main()
