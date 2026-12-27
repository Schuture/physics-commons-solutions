"""Reproduce the n=12 dynamical RPA tests, including the contour resolution scan.

Uses the original interaction, polarization interpolation and eigensolver. The
damped Hartree solution is computed once and reused for every contour. The last
row uses the different Hartree setup of experiment 3, for comparison only.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[var] = "1"

from direct_2d_lge import hartree_qm_sc
from gap_solver import extract_pair_fs_c6, solve_rpa_coulomb_c3_lge
from run_inf_clean import hartree_damped

OUT = Path(__file__).with_name("coulomb_grid.json")
N, D, NE = 12, 0.8, 1.7
WEDGES = (16, 24, 32, 48, 80)
CONTOUR = dict(k_max=0.72, nk_cart=161, tau=-1)
RPA = dict(eps_r=5.0, dynamical=True, temp_k=0.10, n_omega=20, nk_pol=41, tau=-1)
DAMPED = dict(eps_r=4.0, k_max=0.85, n_r=18, mix=0.10, max_iter=180, tol_ev=2e-6)
ANDERSON = dict(eps_r=4.0, tau=-1, k_max=0.88, nk=49, tol_ev=1e-6, val_deg=4.0)


def hartree_record(h, settings):
    if h["err"] >= settings["tol_ev"] or h.get("semi", h.get("semimetal")):
        raise ValueError("Hartree screen failed")
    return {"settings": settings, "u_eV": h["u"].tolist(), "mu_eV": h["mu"],
            "u_outer_meV": float(1000 * (h["u"][0] - h["u"][-1])),
            "residual_eV": h["err"], "iterations": h["iters"]}


def contour(h, nw):
    pfs = extract_pair_fs_c6(N, h["u"], h["mu"], n_wedge=nw, **CONTOUR)
    if pfs["topo"] != "single" or pfs["N_k"] != 3 * nw or pfs["esym_res_ev"] > 1e-10:
        raise ValueError("unexpected pair contour")
    return pfs


def measure(method, h, pfs, cutoff_meV, gate_nm):
    r = solve_rpa_coulomb_c3_lge(N, h["u"], h["mu"], pfs,
                                 d_gate_nm=gate_nm, lambda_c_ev=cutoff_meV / 1000, **RPA)
    row = {"hartree": method, "n_wedge": pfs["M_sec"], "N_k": pfs["N_k"],
           "topology": pfs["topo"], "contour_residual_eV": pfs["esym_res_ev"],
           "bk2_dos": pfs["bk2_dos"], "k_max_on_contour_nm_inv": float(max(pfs["k_mag"])),
           "gate_nm": gate_nm, "cutoff_meV": cutoff_meV, "Pi0_q0": r["Pi0_q0"],
           "winner_m": r["winner_m"], "ratio_m0_over_p": r["ratio_m0_over_p"]}
    for m in ("m0", "m1", "m-1"):
        row[m] = {k: r[m][k] for k in ("lambda", "dominant_L", "winding", "freq_sign_change")}
    print(f"{method:10} nw={row['n_wedge']:3d}  gate={gate_nm} nm  cutoff={cutoff_meV} meV"
          f"   (0,+1,-1) = ({row['m0']['lambda']:.6f}, {row['m1']['lambda']:.6f},"
          f" {row['m-1']['lambda']:.6f})   ratio={row['ratio_m0_over_p']:.5f}", flush=True)
    return row


def main():
    h = hartree_damped(N, NE, D, **DAMPED)
    data = {"n": N, "D_V_nm": D, "ne_1e12_cm2": NE,
            "contour": CONTOUR, "rpa": RPA, "temperature_Pi_K": max(RPA["temp_k"], 1.0),
            "hartree": {"damped": hartree_record(h, DAMPED)},
            "contour_scan": [], "other_cutoffs_or_gate": []}
    for nw in WEDGES:
        pfs = contour(h, nw)
        data["contour_scan"].append(measure("damped", h, pfs, 25, 30))
        if nw == 24:
            fixed_pfs = pfs
    for cutoff, gate in ((15, 30), (35, 30), (25, 15)):
        data["other_cutoffs_or_gate"].append(measure("damped", h, fixed_pfs, cutoff, gate))
    h3 = hartree_qm_sc(N, NE, D, **ANDERSON)
    data["hartree"]["exp3"] = hartree_record(h3, ANDERSON)
    data["exp3_check"] = measure("exp3", h3, contour(h3, 24), 25, 30)
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
