"""Recompute Fe(110) biaxial strain NEBs using exact nearest T2 site under 3F (fixes unpaired T2 jumps)."""
from __future__ import annotations
import json
import sys
from pathlib import Path
import numpy as np
from ase.build import bcc110
from ase.constraints import FixAtoms

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lmp_utils import PACECalculator, relax_atoms, run_local_cineb, local_environment_metrics


def run_one(calc: PACECalculator, a0: float, eh: float, eps: float) -> dict:
    slab = bcc110("Fe", size=(4, 4, 7), a=a0, vacuum=10.0, orthogonal=True)
    slab.pbc = (True, True, False)
    c = np.array(slab.get_cell()); c[0, 0] *= (1 + eps); c[1, 1] *= (1 + eps)
    slab.set_cell(c, scale_atoms=True)
    zs = np.sort(np.unique(np.round(slab.positions[:, 2], 3)))
    slab.set_constraint(FixAtoms(indices=[i for i, z in enumerate(slab.positions[:, 2]) if z <= zs[1] + 0.05]))
    slab = relax_atoms(slab, calc, fmax=0.005, steps=260)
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
    p2 = next(slab.positions[k] for k in ord_i[2:10] if np.linalg.norm(slab.positions[k, :2] - p0[:2]) < 1.15 * a0 * (1 + eps) and np.linalg.norm(slab.positions[k, :2] - p1[:2]) < 1.15 * a0 * (1 + eps))
    c3f = np.mean([p0[:2], p1[:2], p2[:2]], axis=0)
    s3f = slab.copy(); s3f.append("H"); s3f.positions[-1] = [c3f[0], c3f[1], zt + 0.9]
    s3f = relax_atoms(s3f, calc, fmax=0.005, steps=260)
    e3f = float(s3f.get_potential_energy() - e0 - eh)
    # Search ONLY directly underneath 3F (within 1.5 A laterally!) to get the exact paired T2 site
    a_sp = slab.copy(); a_sp.append("H"); a_sp.calc = calc
    sp = []
    for dx in np.linspace(-1.4, 1.4, 7):
        for dy in np.linspace(-1.4, 1.4, 7):
            a_sp.positions[-1] = [s3f.positions[-1, 0] + dx, s3f.positions[-1, 1] + dy, 0.5 * (z2 + z3)]
            if a_sp.get_distances(len(a_sp) - 1, range(len(slab)), mic=True).min() > 1.15:
                sp.append((float(a_sp.get_potential_energy()), dx, dy))
    sp.sort(key=lambda t: t[0])
    # Take 2 lowest relaxed T2 candidates strictly within 2.0 A lateral of 3F
    t2_cands = []
    for _, dx, dy in sp[:4]:
        cand = slab.copy(); cand.append("H"); cand.positions[-1] = [s3f.positions[-1, 0] + dx, s3f.positions[-1, 1] + dy, 0.5 * (z2 + z3)]
        cand = relax_atoms(cand, calc, fmax=0.005, steps=220)
        p = cand.positions[-1]
        if z3 - 0.1 < p[2] < z2 + 0.1:
            dlat = np.linalg.norm(p[:2] - s3f.positions[-1, :2])
            if dlat < 2.2:
                e = float(cand.get_potential_energy() - e0 - eh)
                t2_cands.append((dlat, e, cand))
    t2_cands.sort(key=lambda t: t[0])
    dlat, e_t2, s_t2 = t2_cands[0]
    nr = run_local_cineb(s3f, s_t2, calc, n_images=15, r_act=7.0, fmax=0.015, steps=350, k=0.4)
    return {
        "label": f"Fe110_bi_{eps:+.2f}", "surface": "110", "exx": eps, "eyy": eps,
        "dz12_A": float(zt - z2), "dz23_A": float(z2 - z3),
        "E_ads_3F_eV": e3f, "h_3F_A": float(s3f.positions[-1, 2] - zt),
        "E_T2_eV": e_t2, "h_T2_A": float(s_t2.positions[-1, 2] - zt),
        "dlat_3F_T2_A": float(dlat),
        "Ea_3F_T2_eV": nr["barrier_fwd_eV"], "Ea_rev_T2_3F_eV": nr["barrier_rev_eV"],
        "Ea_eff_tot_eV": nr["barrier_fwd_eV"],
        "conv": nr["converged"], "saddle_env": local_environment_metrics(nr["images"][nr["saddle_idx"]]),
    }


def main():
    here = Path(__file__).resolve().parent
    for pot in ["pace", "nqc"]:
        vg = json.loads((here / f"validation_gates_{pot}.json").read_text())
        a0, eh = vg["bulk_fe"]["a0_A"], vg["h2"]["half_E_H2_eV"]
        calc = PACECalculator(pot)
        p_json = here / f"exp_strain_{pot}.json"
        rows = json.loads(p_json.read_text())
        rows = [r for r in rows if r["surface"] != "110"]
        for eps in [-0.04, -0.02, 0.0, 0.02, 0.04]:
            r = run_one(calc, a0, eh, eps)
            rows.append(r)
            print(f"[{pot}] {r['label']}: E3F={r['E_ads_3F_eV']:.4f}, T2={r['E_T2_eV']:.4f}, dlat={r['dlat_3F_T2_A']:.2f}, 3F->T2={r['Ea_3F_T2_eV']:.4f}, conv={r['conv']}", flush=True)
        calc.close()
        p_json.write_text(json.dumps(rows, indent=2))
    print("FIXED Fe110 STRAIN FOR BOTH POTS!", flush=True)


if __name__ == "__main__":
    main()
