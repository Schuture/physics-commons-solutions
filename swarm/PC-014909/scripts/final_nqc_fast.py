"""Fast NQC-PACE + HTST completion for converged cached pairs + clean Fe(100) T1->T2 / Fe(110) HTST."""
from __future__ import annotations
import json
import sys
import time
from pathlib import Path
import numpy as np
from ase.build import bcc100
from ase.constraints import FixAtoms
from ase.io import read

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lmp_utils import PACECalculator, relax_atoms, relax_local, run_local_cineb, local_environment_metrics, h_frequencies_meV, htst_rate_s

HERE = Path(__file__).resolve().parent


def make_ep(slab, xyz, calc, r_act=7.0, fmax=0.012, steps=120):
    a = slab.copy(); a.append("H"); a.positions[-1] = np.asarray(xyz, dtype=float)
    return relax_local(a, calc, center_xyz=xyz, r_act=r_act, fmax=fmax, steps=steps)


def run_one(slab, e0, eh, p1, p2, calc, label, n_images=15, r_act=7.0, fmax=0.015, steps=200, mic=True, do_htst=True):
    t0 = time.time()
    s1 = make_ep(slab, p1, calc, r_act=r_act)
    s2 = make_ep(slab, p2, calc, r_act=r_act)
    e1 = float(s1.get_potential_energy() - e0 - eh)
    e2 = float(s2.get_potential_energy() - e0 - eh)
    nr = run_local_cineb(s1, s2, calc, n_images=n_images, r_act=r_act, fmax=fmax, steps=steps, k=0.4, mic=mic)
    saddle = nr["images"][nr["saddle_idx"]]
    z_top = float(slab.positions[:, 2].max())
    row = {
        "label": label, "n_Fe": len(slab), "n_images": n_images, "r_act_A": r_act,
        "E_ini_eV": e1, "E_fin_eV": e2,
        "h_ini_A": float(s1.positions[-1, 2] - z_top), "h_fin_A": float(s2.positions[-1, 2] - z_top),
        "Ea_fwd_eV": nr["barrier_fwd_eV"], "Ea_rev_eV": nr["barrier_rev_eV"],
        "dE_eV": nr["delta_E_eV"], "E_TS_rel_H2_eV": e1 + nr["barrier_fwd_eV"],
        "converged": nr["converged"], "fmax_final": nr["fmax_final"],
        "rel_energies_eV": nr["rel_energies_eV"], "s_H_A": nr["s_H_A"],
        "saddle_env": local_environment_metrics(saddle),
        "elapsed_s": round(time.time() - t0, 1),
    }
    if do_htst:
        f1 = h_frequencies_meV(s1, calc); ft = h_frequencies_meV(saddle, calc); f2 = h_frequencies_meV(s2, calc)
        row["freqs_ini_meV"] = [float(x) for x in f1]
        row["freqs_ts_meV"] = [float(x) for x in ft]
        row["freqs_fin_meV"] = [float(x) for x in f2]
        row["htst_fwd_300K"] = htst_rate_s(nr["barrier_fwd_eV"], f1, ft, 300.0)
        row["htst_rev_300K"] = htst_rate_s(nr["barrier_rev_eV"], f2, ft, 300.0)
    print(f"  [{calc.potential_name}] {label}: E1={e1:+.4f}, E2={e2:+.4f}, Ea={row['Ea_fwd_eV']:.4f}, rev={row['Ea_rev_eV']:.4f}, E_TS={row['E_TS_rel_H2_eV']:+.4f}, conv={row['converged']}({row['fmax_final']:.3f}) [{row['elapsed_s']}s]", flush=True)
    return row


def main():
    nc = PACECalculator("nqc")
    pc = PACECalculator("pace")
    eh_n = json.loads((HERE / "validation_gates_nqc.json").read_text())["h2"]["half_E_H2_eV"]
    eh_p = json.loads((HERE / "validation_gates_pace.json").read_text())["h2"]["half_E_H2_eV"]
    a0 = json.loads((HERE / "validation_gates_pace.json").read_text())["bulk_fe"]["a0_A"]
    rows = []

    # 1. Clean Fe(100) T1->T2 HTST (for both PACE & NQC)
    slab100 = bcc100("Fe", size=(4, 4, 9), a=a0, vacuum=10.0, orthogonal=True)
    slab100.pbc = (True, True, False)
    zs = np.sort(np.unique(np.round(slab100.positions[:, 2], 3)))
    slab100.set_constraint(FixAtoms(indices=[i for i, z in enumerate(slab100.positions[:, 2]) if z <= zs[2] + 0.05]))
    slab100 = relax_atoms(slab100, pc, fmax=0.005, steps=260)
    zt, z2, z3 = zs[-1], zs[-2], zs[-3]
    top = np.where(slab100.positions[:, 2] > zt - 0.3)[0]
    p0 = slab100.positions[top[int(np.argmin(np.linalg.norm(slab100.positions[top, :2] - [slab100.cell[0, 0] / 2, slab100.cell[1, 1] / 2], axis=1)))]]
    for c, eh, tag in [(pc, eh_p, "pace"), (nc, eh_n, "nqc")]:
        slab100.calc = c; e0 = float(slab100.get_potential_energy())
        rows.append(run_one(slab100, e0, eh, [p0[0] + 0.5 * a0, p0[1] + 0.5 * a0, zt + 0.4], [p0[0] + 0.5 * a0, p0[1], 0.5 * (zt + z2)], c, f"Fe100_4F_T1:{tag}", n_images=15, r_act=7.0, fmax=0.015, steps=220))
        rows.append(run_one(slab100, e0, eh, [p0[0] + 0.5 * a0, p0[1], 0.5 * (zt + z2)], [p0[0] + 0.5 * a0, p0[1], 0.5 * (z2 + z3)], c, f"Fe100_T1_T2:{tag}", n_images=15, r_act=7.0, fmax=0.015, steps=220))

    # 2. NQC-PACE on Sigma5_310_psi0:open_kite, B_to_B0, site4_r0 (+ any other cached GB pair!)
    s5 = read(str(HERE / "gb_Sigma5_310_psi0_pace.xyz"))
    s5.calc = nc; e0_s5 = float(s5.get_potential_energy())
    for cname, lbl, nim in [
        ("Sigma5_310_psi0_open_kite", "Sigma5_310_psi0:open_kite:nqc", 15),
        ("Sigma5_B_to_B0", "Sigma5_310_psi0:B_to_B0:nqc", 15),
        ("Sigma5_310_psi0_site4_r0", "Sigma5_310_psi0:site4_r0:nqc", 13),
    ]:
        cp = HERE / f"cache_pair_{cname}.json"
        if cp.exists():
            d = json.loads(cp.read_text())
            rows.append(run_one(s5, e0_s5, eh_n, d["p1"], d["p2"], nc, lbl, n_images=nim, r_act=7.0, fmax=0.015, steps=200))

    # Check if Sigma5_210 / Sigma17 / Sigma5_Asym / Edge100 caches appeared!
    for gname, tag in [("Sigma5_210_psi0", "min"), ("Sigma17_410_psi0", "min"), ("Sigma5_Asym_100_430", "min")]:
        cp = HERE / f"cache_pair_{gname}_{tag}.json"
        if cp.exists():
            d = json.loads(cp.read_text())
            sl = read(str(HERE / f"gb_{gname}_pace.xyz"))
            sl.calc = nc; e0 = float(sl.get_potential_energy())
            rows.append(run_one(sl, e0, eh_n, d["p1"], d["p2"], nc, f"{gname}:{tag}:nqc", n_images=13, r_act=7.0, fmax=0.02, steps=180))

    # Save immediately
    out = HERE / "final_refine_nqc.json"
    out.write_text(json.dumps(rows, indent=2))
    pc.close(); nc.close()
    print(f"DONE final_nqc_fast.py -> {out}", flush=True)


if __name__ == "__main__":
    main()
