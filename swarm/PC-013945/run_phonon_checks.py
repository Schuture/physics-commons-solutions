"""Rerun the 11 static selections and check the two no-Z search failures.

The fixed-temperature and search grids intentionally match their respective
settings in experiment 2. Also repeat the static calculation on the dynamic
Hartree solution and mesh to distinguish a grid change from a kernel change.
"""
from __future__ import annotations

import json
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"

from audit import BASE, coord, maxima, read, static_max
from direct_2d_lge import hartree_qm_sc
from gap_solver import extract_pair_fs_c6, solve_dynamic_c3_phonon_lge, solve_static_c3_lge
from swmc_model import G_PHONON_MONO

OUT = BASE / "phonon_checks.json"
HARTREE = dict(eps_r=4.0, tau=-1, k_max=0.88, nk=49, tol_ev=1e-6, val_deg=4.0)
CONTOUR = dict(k_max=0.72, nk_cart=161, tau=-1)
T_GRID = (0.0005, 0.00075, 0.001, 0.0015, 0.002, 0.003, 0.005, 0.0075, 0.01,
          0.015, 0.02, 0.03, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25)


def dynamic(pfs, nom, temp, with_z=False, search=False):
    """The Tc solver defaults to a cutoff of 5.5 Omega_0 and automatic compression."""
    result = solve_dynamic_c3_phonon_lge(
        pfs, g_ev_nm2=G_PHONON_MONO, temp_over_O0=temp,
        cutoff_ratio=5.5 if search else 6.0, mode="bloch", use_pair_breaking=True,
        include_Z=with_z, n_omega_max=min(nom, 40) if search else nom,
        use_freq_compression=not search)
    return {"temp_over_O0": temp, "temp_K": result["temp_k"],
            "grid": result["grid_kind"], "include_Z": with_z,
            "winner_m": result["winner_m"],
            **{m: result[m]["mu"] for m in ("m0", "m1", "m-1")}}


def evaluate(row):
    n, d, ne = coord(row)
    h = hartree_qm_sc(n, ne, d, **HARTREE)
    if not h["converged"] or h["semimetal"] or h["c2_occupied"]:
        raise ValueError(f"Hartree check failed at {coord(row)}, residual {h['err']}")
    nw = 24
    pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=nw, **CONTOUR)
    if pfs["M_sec"] > 48:
        nw = 16
        pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=nw, **CONTOUR)
    nom = 44 if pfs["M_sec"] <= 36 else 32
    st = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch",
                             temp_k=0.05, use_pair_breaking=True)
    rec = {"n": n, "D_ext": d, "ne_1e12": ne, "selection_lambda": static_max(row),
           "hartree_residual_eV": h["err"], "u_outer_meV": h["u_outer_mev"],
           "n_wedge": nw, "N_k": pfs["N_k"], "topo": pfs["topo"],
           "gauge_mode": pfs["gauge_mode"], "contour_residual_eV": pfs["esym_res_ev"],
           "static_on_dynamic_grid": {m: st[m]["lambda"] for m in ("m0", "m1", "m-1")},
           "dyn_noZ": dynamic(pfs, nom, 5e-3), "dyn_Z": dynamic(pfs, nom, 5e-3, with_z=True)}
    print(f"n={n:2} D={d} ne={ne}   static={rec['selection_lambda']:.6f}"
          f"  matched static={rec['static_on_dynamic_grid']['m1']:.6f}"
          f"  no Z={rec['dyn_noZ']['m1']:.6f}  Z={rec['dyn_Z']['m1']:.6f}", flush=True)
    if n in (11, 20):
        rec["noZ_search_samples"] = []
        for temp in T_GRID:
            sample = dynamic(pfs, nom, temp, search=True)
            rec["noZ_search_samples"].append(sample)
            print(f"    T/Omega0={temp:7.5f}   mu=({sample['m0']:.6f},"
                  f"{sample['m1']:.6f},{sample['m-1']:.6f})", flush=True)
    return rec


def main():
    selected = maxima(read("exp1_hartree_map.json"))
    output = {"hartree": HARTREE, "contour": CONTOUR, "g_eV_nm2": G_PHONON_MONO,
              "fixed_cutoff_over_O0": 6.0, "search_cutoff_over_O0": 5.5,
              "static_maxima": [evaluate(r) for r in selected]}
    OUT.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
