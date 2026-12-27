"""Finite damped-Hartree surface-state sequence (n = 12, 16, 20, 26, 32)
plus a printed n=12 dynamical RPA sensitivity check at n_wedge=24.
See run_coulomb_grid.py for the saved cutoff, gate and contour checks.
Produces exp2_inf_clean.json (eliminating the Anderson overshoot at n=26 in exp2_inf_limit.json).
"""
from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import numpy as np

from swmc_model import (
    D_INTERLAYER,
    EPS0_E_OVER_V_PER_NM,
    G_PHONON_MONO,
    KB_MEV,
    NE_UNIT,
    build_hamiltonian_batch,
    linear_layer_potentials,
)
from gap_solver import extract_pair_fs_c6, solve_rpa_coulomb_c3_lge, solve_static_c3_lge


def hartree_damped(n, ne_1e12, d_ext, eps_r=4.0, k_max=0.85, n_r=18, mix=0.10, max_iter=180, tol_ev=2e-6):
    n_e = ne_1e12 * NE_UNIT
    pref_ext = D_INTERLAYER / eps_r
    e_over_eps0 = 1.0 / EPS0_E_OVER_V_PER_NM
    kbt = 1.5 * KB_MEV * 1e-3
    dr = k_max / n_r
    rs = (np.arange(n_r) + 0.5) * dr
    dth = (2.0 * np.pi / 3.0) / 12
    ths = (np.arange(12) + 0.5) * dth
    RR, TH = np.meshgrid(rs, ths, indexing="ij")
    kx_v, ky_v = (RR * np.cos(TH)).reshape(-1), (RR * np.sin(TH)).reshape(-1)
    wt = (3.0 * RR * dr * dth / (4.0 * np.pi * np.pi)).reshape(-1)
    n_neut_k = n * float(np.sum(wt))
    _, ev0 = np.linalg.eigh(build_hamiltonian_batch(n, kx_v, ky_v, np.zeros(n), tau=-1))
    ref1 = np.einsum("k,klm->l", wt, np.abs(ev0[:, 0::2, :n]) ** 2 + np.abs(ev0[:, 1::2, :n]) ** 2)
    u = linear_layer_potentials(n, pref_ext * d_ext / (1.0 + 0.25 * n))

    def fermi(x):
        return 1.0 / (1.0 + np.exp(np.clip(x / kbt, -200.0, 200.0)))

    def smu(evals, tgt):
        lo = float(evals[:, n - 1].min()) - 0.08
        hi = float(evals[:, min(n + 2, 2 * n - 1)].max()) + 0.08
        for _ in range(44):
            mid = 0.5 * (lo + hi)
            if float(np.sum(wt[:, None] * fermi(evals - mid))) - n_neut_k < tgt:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    for it in range(max_iter):
        evals, evecs = np.linalg.eigh(build_hamiltonian_batch(n, kx_v, ky_v, u, tau=-1))
        p2 = np.abs(evecs[:, 0::2, :]) ** 2 + np.abs(evecs[:, 1::2, :]) ** 2
        mu = smu(evals, n_e)
        mu0 = smu(evals, 0.0)
        dn = (np.einsum("km,klm->l", fermi(evals - mu) * wt[:, None], p2) - ref1) + \
             3.0 * (np.einsum("km,klm->l", fermi(evals - mu0) * wt[:, None], p2) - ref1)
        dn -= (np.sum(dn) - n_e) / n
        F_gap = d_ext + e_over_eps0 * (np.cumsum(dn[:-1]) - 0.5 * n_e)
        un = np.zeros(n)
        un[1:] = -pref_ext * np.cumsum(F_gap)
        un -= np.mean(un)
        err = float(np.max(np.abs(un - u)))
        if err < tol_ev:
            u = un
            break
        u = (1.0 - mix) * u + mix * un
    val_top, cond_bot = float(evals[:, n - 1].max()), float(evals[:, n].min())
    return {
        "u": u, "mu": float(mu), "err": err, "iters": it + 1,
        "u_out_mev": float((u[0] - u[-1]) * 1e3),
        "u_surf_mev": float((u[0] - u[1]) * 1e3),
        "u_bulk_mev": float((u[n // 2 - 1] - u[n // 2]) * 1e3),
        "gap_mev": float((cond_bot - val_top) * 1e3),
        "semi": bool(mu < val_top + 2e-4 or val_top > cond_bot - 1e-4),
    }


def main():
    inf_clean = []
    for n in (12, 16, 20, 26, 32):
        for ne in (0.9, 1.3, 1.7):
            h = hartree_damped(n, ne, 0.8)
            pfs = extract_pair_fs_c6(n, h["u"], h["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
            st = solve_static_c3_lge(pfs, g_ev_nm2=G_PHONON_MONO, mode="bloch", temp_k=0.05, use_pair_breaking=True)
            rec = {
                "n": n, "ne": ne, "err": h["err"], "iters": h["iters"],
                "u_out_mev": h["u_out_mev"], "u_surf_mev": h["u_surf_mev"], "u_bulk_mev": h["u_bulk_mev"],
                "gap_mev": h["gap_mev"], "semi": h["semi"], "topo": pfs["topo"],
                "bk2_dos": pfs["bk2_dos"], "w_bot_dos": pfs["w_bot_dos"], "w_top_dos": pfs["w_top_dos"],
                "m0": st["m0"]["lambda"], "m1": st["m1"]["lambda"], "m-1": st["m-1"]["lambda"],
                "ratio": st["ratio_m0_over_p"], "win": st["winner_m"],
                "m0_domL": st["m0"]["dominant_L"], "m1_domL": st["m1"]["dominant_L"],
            }
            inf_clean.append(rec)
            print(f"n={n:2d} ne={ne:.1f} err={h['err']:.1e} u_out={h['u_out_mev']:5.1f} bk2={pfs['bk2_dos']:5.2f} "
                  f"m0={st['m0']['lambda']:.3f} m1={st['m1']['lambda']:.3f} win=m{st['winner_m']}")

    with open("exp2_inf_clean.json", "w") as f:
        json.dump(inf_clean, f, indent=2)

    h12 = hartree_damped(12, 1.7, 0.8)
    pfs12 = extract_pair_fs_c6(12, h12["u"], h12["mu"], n_wedge=24, k_max=0.72, nk_cart=161, tau=-1)
    for dg, lc in [(30.0, 0.015), (30.0, 0.025), (30.0, 0.035), (15.0, 0.025)]:
        rk = solve_rpa_coulomb_c3_lge(12, h12["u"], h12["mu"], pfs12, eps_r=5.0, d_gate_nm=dg,
                                      dynamical=True, temp_k=0.10, lambda_c_ev=lc, n_omega=20, nk_pol=41, tau=-1)
        print(f"KL-dyn dM={dg:.0f}nm Lc={lc*1e3:.0f}meV: m0={rk['m0']['lambda']:.3f}(L={rk['m0']['dominant_L']},w={rk['m0']['winding']}) "
              f"m1={rk['m1']['lambda']:.3f} m-1={rk['m-1']['lambda']:.3f} win=m{rk['winner_m']}")


if __name__ == "__main__":
    main()
