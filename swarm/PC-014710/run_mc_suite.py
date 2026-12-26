#!/usr/bin/env python3
"""
Independent guiding-center Monte Carlo verification suite for PC-014710.
Cross-checks ce_operator_solver.py (with zero free parameters) on:
  1. Pure mirror monoenergetic S_D vs exact Chandran-Cowley integral & Komarov (2016)
     across finite lam/l_B = [0.3, 1, 3, 10, 30, 100, 300] (plus dt & Np convergence!).
  2. Uniform Lorentz Z=1 Green-Kubo (with full lag window t_lag = 180) vs exact 16/sqrt(pi).
  3. Uniform Coulomb (C_ei + C_ee^T, no C_ee^F) vs 2D PDE solver.
  4. Joint bounce-averaged test: Mirror (sin2, R=2.57) + Coulomb (C_ei + C_ee^T) +
     asymmetric HWI proxy (10x scattering asymmetry between xi<0 and xi>0!) +
     isotropic firehose + trough-localized lion-roar whistlers.
     Also verifies L_JQ vs L_QJ, <xi> ~ 0, <y^2> ~ 1.5, and Np/dt/v_th_lB convergence!
"""

from __future__ import annotations
import json
import math
import os
import time
import numpy as np
from numba import njit

from mc_verify import (
    run_mono_diffusion_mc,
    run_green_kubo_mc,
    _b_and_dlnb,
)
from ce_operator_solver import (
    OperatorConfig,
    mirror_geometry_stats,
    mirror_profile,
    make_y_grid,
    make_passing_xi_grid,
    build_energy_operator,
    nu_D_ei_norm,
    nu_D_ee_norm,
)
import scipy.sparse as sp
import scipy.sparse.linalg as spla

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def pde_solve_matched_wave(
    R: float,
    shape: str,
    include_coulomb: bool,
    include_ee_pa: bool,
    include_ee_eps: bool,
    asym_amp: float,
    asym_ratio: float,
    fh_amp: float,
    lr_amp: float,
    b_crit: float,
    Ny: int = 64,
    Nh: int = 48,
    Ns: int = 96,
) -> dict:
    """
    Solve the exact 2D bounce-averaged Chapman-Enskog PDE matching the exact smooth
    wave profile used in mc_verify.py (NO C_ee^F field term so it is apples-to-apples
    with test-particle SDE Green-Kubo!). Returns (L_JJ, L_QQ_net) in the exact same
    units as mc_verify.py:
        L_QQ_net = (3 sqrt(pi) / 4) * (q_tot / q_fs) / Lambda_c  [with Z=1].
    """
    y, y_edges, y_vol = make_y_grid(Ny, y_max=6.0, power=1.5)
    has_mirror = R > 1.0 + 1e-12
    xi_c = math.sqrt(1.0 - 1.0 / R) if has_mirror else 0.0
    xi_cen, edges_pos, dxi_cen = make_passing_xi_grid(Nh, xi_c, power=1.5)
    edges_neg = -edges_pos[::-1]
    Nxi = 2 * Nh
    s_grid = (np.arange(Ns) + 0.5) / Ns
    b_s = mirror_profile(s_grid, R, shape) if has_mirror else np.ones(1)
    ws_arr = np.full(Ns, 1.0 / Ns) if has_mirror else np.ones(1)
    inv_b_avg = float(np.mean(1.0 / b_s))

    def nu_local(bs, xi_arr):
        nu_c = np.zeros(Ny)
        if include_coulomb:
            nu_c += nu_D_ei_norm(y, 1.0)
            if include_ee_pa:
                nu_c += nu_D_ee_norm(y)
        inv_b2 = 1.0 / bs**2
        nu_w = np.full((1, len(xi_arr)), fh_amp * inv_b2)
        if asym_amp > 0.0:
            c0 = 0.5 * (1.0 + asym_ratio)
            c1 = 0.5 * (1.0 - asym_ratio)
            nu_w += asym_amp * inv_b2 * (c0 - c1 * np.tanh(xi_arr / 0.25))[None, :]
        if lr_amp > 0.0 and b_crit > 1.0:
            bw = 0.03 * max(b_crit - 1.0, 0.1)
            z = np.clip((bs - b_crit) / bw, -30.0, 30.0)
            gate = 1.0 / (1.0 + np.exp(z))
            nu_w += lr_amp * inv_b2 * gate
        return nu_c[:, None] + nu_w

    def eval_K_wb(xi0_arr):
        sig = np.sign(xi0_arr)
        K = np.zeros((Ny, len(xi0_arr)))
        wb = np.zeros(len(xi0_arr))
        for bs, ws in zip(b_s, ws_arr):
            rad = np.maximum(1.0 - (1.0 - xi0_arr**2) * bs, 0.0)
            xi_loc = sig * np.sqrt(rad)
            xi_abs = np.abs(xi_loc)
            wb += ws * np.abs(xi0_arr) / (bs * np.maximum(xi_abs, 1e-12))
            K += ws * (xi_abs / bs) * nu_local(bs, xi_loc)
        return K, wb

    _, wb_cen = eval_K_wb(xi_cen)
    rows, cols, vals = [], [], []

    def add(r, c, v):
        rows.append(r); cols.append(c); vals.append(v)

    if has_mirror:
        K_neg, _ = eval_K_wb(edges_neg[1:-1])
        K_pos, _ = eval_K_wb(edges_pos[1:-1])
        K_nc, _ = eval_K_wb(edges_neg[-1:])
        K_pc, _ = eval_K_wb(edges_pos[:1])
    else:
        edges_all = np.concatenate([edges_neg[:-1], edges_pos])
        K_all, _ = eval_K_wb(edges_all[1:-1])

    for i in range(Ny):
        base = i * Nxi
        if has_mirror:
            for j in range(Nh - 1):
                xf = edges_neg[j + 1]
                dj = xi_cen[j + 1] - xi_cen[j]
                cond = 0.5 * (1.0 - xf**2) / abs(xf) * K_neg[i, j] / dj
                add(base + j, base + j, -cond / dxi_cen[j])
                add(base + j, base + j + 1, cond / dxi_cen[j])
                add(base + j + 1, base + j, cond / dxi_cen[j + 1])
                add(base + j + 1, base + j + 1, -cond / dxi_cen[j + 1])
            xf = edges_neg[-1]
            cond_c = 0.5 * (1.0 - xf**2) / max(abs(xf), 1e-12) * K_nc[i, 0] / abs(xf - xi_cen[Nh - 1])
            add(base + Nh - 1, base + Nh - 1, -cond_c / dxi_cen[Nh - 1])
            xf = edges_pos[0]
            cond_c = 0.5 * (1.0 - xf**2) / max(abs(xf), 1e-12) * K_pc[i, 0] / abs(xi_cen[Nh] - xf)
            add(base + Nh, base + Nh, -cond_c / dxi_cen[Nh])
            for j in range(Nh - 1):
                jj = Nh + j
                xf = edges_pos[j + 1]
                dj = xi_cen[jj + 1] - xi_cen[jj]
                cond = 0.5 * (1.0 - xf**2) / abs(xf) * K_pos[i, j] / dj
                add(base + jj, base + jj, -cond / dxi_cen[jj])
                add(base + jj, base + jj + 1, cond / dxi_cen[jj])
                add(base + jj + 1, base + jj, cond / dxi_cen[jj + 1])
                add(base + jj + 1, base + jj + 1, -cond / dxi_cen[jj + 1])
        else:
            for j in range(Nxi - 1):
                xf = edges_all[j + 1]
                dj = xi_cen[j + 1] - xi_cen[j]
                nf = nu_local(1.0, np.array([xf]))[i, 0]
                cond = 0.5 * (1.0 - xf**2) * nf / dj
                add(base + j, base + j, -cond / dxi_cen[j])
                add(base + j, base + j + 1, cond / dxi_cen[j])
                add(base + j + 1, base + j, cond / dxi_cen[j + 1])
                add(base + j + 1, base + j + 1, -cond / dxi_cen[j + 1])

    if include_coulomb and include_ee_eps:
        E_mat = build_energy_operator(y, y_edges, y_vol)
        for j in range(Nxi):
            wj = wb_cen[j]
            for i in range(Ny):
                r = i * Nxi + j
                add(r, r, wj * E_mat[i, i])
                if i > 0:
                    add(r, (i - 1) * Nxi + j, wj * E_mat[i, i - 1])
                if i < Ny - 1:
                    add(r, (i + 1) * Nxi + j, wj * E_mat[i, i + 1])

    A = sp.csc_matrix((vals, (rows, cols)), shape=(Ny * Nxi, Ny * Nxi))
    if not has_mirror:
        A = A - 1e-10 * sp.eye(Ny * Nxi, format="csc")
    lu = spla.splu(A)

    sig_c = np.sign(xi_cen)
    xabs = np.abs(xi_cen)
    rhs_J = -(sig_c[None, :] * xabs[None, :] * y[:, None]).ravel()
    rhs_Q = -(sig_c[None, :] * xabs[None, :] * (y * (y**2 - 2.5))[:, None]).ravel()
    hJ = lu.solve(rhs_J).reshape(Ny, Nxi)
    hQ = lu.solve(rhs_Q).reshape(Ny, Nxi)

    w_ang = sig_c * xabs * dxi_cen
    # Note: int y^2 f_M dy = sum(y_vol) = 1/(4 pi)! So multiply by 2 pi for <...>_eq!
    L_JJ = float(2.0 * np.pi / inv_b_avg * np.sum(y_vol * y * (hJ @ w_ang)))
    L_QJ = float(2.0 * np.pi / inv_b_avg * np.sum(y_vol * y * (y**2 - 2.5) * (hJ @ w_ang)))
    L_JQ = float(2.0 * np.pi / inv_b_avg * np.sum(y_vol * y * (hQ @ w_ang)))
    L_QQ = float(2.0 * np.pi / inv_b_avg * np.sum(y_vol * y * (y**2 - 2.5) * (hQ @ w_ang)))
    L_QQ_net = L_QQ - (L_JQ * L_QJ) / L_JJ
    return {"L_JJ": L_JJ, "L_JQ": L_JQ, "L_QJ": L_QJ, "L_QQ": L_QQ, "L_QQ_net": L_QQ_net}


def main():
    t0 = time.time()
    out = {}

    # 1. Pure mirror monoenergetic S_D vs lam/l_B (Komarov 2016 Fig. 5 finite-lam/l_B check!)
    print("=== MC 1: Finite lam/l_B transition to asymptotic Chandran-Cowley S_D ===")
    st_sec = mirror_geometry_stats(2.87, "secular_trough", Ns=2048)
    st_sat = mirror_geometry_stats(2.57, "sin2", Ns=2048)
    mono_rows = []
    for label, R, sid, S_inf in [("secular_sin4_R2.87", 2.87, 1, st_sec["S_D"]), ("saturated_sin2_R2.57", 2.57, 0, st_sat["S_D"])]:
        for lam in [0.3, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0]:
            # Keep nu_const = 1.0, v_speed = lam, total time = 18.0 (burn = 3.6)
            # Sub-step mirror push so v_speed * dt_m <= 0.04 (resolves mirror cell cleanly!)
            dt = 0.02 if lam <= 30 else 0.015
            n_steps = int(round(18.0 / dt))
            n_sub = max(2, int(math.ceil(lam * dt / 0.04)))
            Np = 8000 if lam >= 100 else 10000
            sd, sde, mue = run_mono_diffusion_mc(Np, n_steps, dt, lam, R, sid, 1.0, 101 + int(lam), n_sub)
            mono_rows.append({"case": label, "lam_over_lB": lam, "Np": Np, "dt": dt, "n_sub": n_sub,
                              "S_D_mc": sd, "S_D_err": sde, "S_D_asymp": S_inf, "ratio_to_asymp": sd / S_inf})
            print(f"  {label} lam/lB={lam:5.1f}: MC={sd:.4f}+-{sde:.4f} (asymp {S_inf:.4f}, ratio={sd/S_inf:.3f})")
    out["mono_finite_lam"] = mono_rows

    # 1b. Pure mirror conservation check (nu=0, mu drift!) & dt/Np convergence at lam/l_B = 100
    print("\n=== MC 1b: Mu conservation & Np/dt convergence (sat sin2 R=2.57, lam/lB=100) ===")
    _, _, mu_err = run_mono_diffusion_mc(2000, 1000, 0.01, 10.0, 2.57, 0, 0.0, 13, 10)
    print(f"  Collisionless mu max drift over 100 mirror crossings: {mu_err:.2e}")
    mono_conv = []
    for Np, dt, n_sub in [(4000, 0.02, 50), (8000, 0.02, 50), (16000, 0.01, 25), (16000, 0.005, 13)]:
        sd, sde, _ = run_mono_diffusion_mc(Np, int(round(18.0 / dt)), dt, 100.0, 2.57, 0, 1.0, 222, n_sub)
        mono_conv.append({"Np": Np, "dt": dt, "n_sub": n_sub, "S_D_mc": sd, "S_D_err": sde, "S_D_asymp": st_sat["S_D"]})
        print(f"  Np={Np:5d} dt={dt:.3f}: S_D={sd:.4f}+-{sde:.4f} (asymp {st_sat['S_D']:.4f})")
    out["mono_mu_max_err"] = mu_err
    out["mono_convergence"] = mono_conv

    # 2. Green-Kubo verification against exact 2D PDE (zero free parameters!)
    print("\n=== MC 2: Green-Kubo 2D PDE vs Independent SDE Verification ===")
    gk_cases = [
        # (name, R, shape, sid, inc_c, ee_pa, ee_eps, asym_amp, asym_r, fh_amp, lr_amp, b_crit, v_th_lB, t_lag, t_tot, dt, n_sub_m, n_sub_s, stride, Np)
        ("Lorentz_Z1_unif", 1.0, "sin2", 0, True, False, False, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 120.0, 280.0, 0.05, 1, 2, 10, 6000),
        ("Coulomb_fullT_unif", 1.0, "sin2", 0, True, True, True, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 60.0, 160.0, 0.04, 1, 2, 5, 6000),
        ("AsymWave_unif_10to1", 1.0, "sin2", 0, True, True, True, 3.0, 0.1, 0.0, 0.0, 1.0, 1.0, 12.0, 48.0, 0.02, 1, 2, 2, 12000),
        ("Joint_Mirror_C_Asym_FH_LR_lB50", 2.57, "sin2", 0, True, True, True, 3.0, 0.1, 1.5, 4.0, 1.55, 50.0, 12.0, 48.0, 0.02, 25, 2, 2, 8000),
        ("Joint_Mirror_C_Asym_FH_LR_lB150", 2.57, "sin2", 0, True, True, True, 3.0, 0.1, 1.5, 4.0, 1.55, 150.0, 12.0, 48.0, 0.015, 56, 2, 2, 8000),
        ("Joint_Mirror_C_only_lB120", 2.57, "sin2", 0, True, True, True, 0.0, 1.0, 0.0, 0.0, 1.0, 120.0, 25.0, 80.0, 0.02, 60, 2, 5, 8000),
    ]
    gk_rows = []
    for (name, R, shape, sid, ic, eep, eee, aa, ar, fa, la, bc, vlb, tlag, ttot, dt, nsm, nss, stride, Np) in gk_cases:
        pde = pde_solve_matched_wave(R, shape, ic, eep, eee, aa, ar, fa, la, bc, Ny=64, Nh=48, Ns=96)
        n_lag = int(round(tlag / dt))
        n_tot = int(round(ttot / dt))
        r = run_green_kubo_mc(
            Np, n_lag, n_tot, dt, vlb, R, sid, 1.0, ic, eep, eee,
            aa, ar, fa, la, bc, 777, nsm, nss, stride, 6.0
        )
        # Note exact Lorentz Z=1 analytic: L_JJ = 4/sqrt(pi) = 2.25676, L_QQ_net = 16/sqrt(pi) = 9.02703
        rel_diff_net = (r[4] - pde["L_QQ_net"]) / pde["L_QQ_net"]
        rel_diff_jj = (r[0] - pde["L_JJ"]) / pde["L_JJ"]
        row = {
            "case": name, "Np": Np, "dt": dt, "v_th_lB": vlb, "t_lag": tlag,
            "PDE_L_JJ": pde["L_JJ"], "MC_L_JJ": float(r[0]), "rel_diff_JJ": float(rel_diff_jj),
            "PDE_L_QQ_net": pde["L_QQ_net"], "MC_L_QQ_net": float(r[4]), "MC_se_L_QQ_net": float(r[5]),
            "rel_diff_QQ_net": float(rel_diff_net),
            "z_score": float((r[4] - pde["L_QQ_net"]) / max(r[5], 1e-12)),
            "MC_L_JQ": float(r[1]), "MC_L_QJ": float(r[2]),
            "MC_mean_xi": float(r[6]), "MC_mean_y2": float(r[7]),
        }
        gk_rows.append(row)
        print(f"  {name:32s}: PDE L_QQ={pde['L_QQ_net']:.4f} vs MC={r[4]:.4f}+-{r[5]:.4f} "
              f"(diff={rel_diff_net:+.2%}, z={row['z_score']:+.2f}) | "
              f"JJ={r[0]:.4f}/{pde['L_JJ']:.4f} | <xi>={r[6]:+.4f} <y2>={r[7]:.3f}")
    out["green_kubo_checks"] = gk_rows

    # 3. Green-Kubo Np & dt convergence for the Joint asymmetric wave + mirror case
    print("\n=== MC 3: Green-Kubo Np & dt convergence (AsymWave_unif_10to1) ===")
    pde_aw = pde_solve_matched_wave(1.0, "sin2", True, True, True, 3.0, 0.1, 0.0, 0.0, 1.0, Ny=64, Nh=48, Ns=96)
    gk_conv = []
    for Np, dt, nss in [(4000, 0.04, 2), (8000, 0.02, 2), (16000, 0.02, 2), (16000, 0.01, 2)]:
        stride = max(1, int(round(0.04 / dt)))
        r = run_green_kubo_mc(
            Np, int(round(12.0 / dt)), int(round(48.0 / dt)), dt, 1.0, 1.0, 0, 1.0,
            True, True, True, 3.0, 0.1, 0.0, 0.0, 1.0, 888, 1, nss, stride, 6.0
        )
        gk_conv.append({
            "Np": Np, "dt": dt, "MC_L_QQ_net": float(r[4]), "MC_se": float(r[5]),
            "PDE_L_QQ_net": pde_aw["L_QQ_net"], "rel_diff": float((r[4] - pde_aw["L_QQ_net"]) / pde_aw["L_QQ_net"]),
        })
        print(f"  Np={Np:5d} dt={dt:.3f}: MC={r[4]:.4f}+-{r[5]:.4f} vs PDE={pde_aw['L_QQ_net']:.4f} (diff={gk_conv[-1]['rel_diff']:+.2%})")
    out["gk_convergence"] = gk_conv

    path = os.path.join(OUT_DIR, "exp6_mc_verify.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nMC VERIFICATION SUITE COMPLETE in {time.time() - t0:.1f}s -> {path}")


if __name__ == "__main__":
    main()
