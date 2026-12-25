#!/usr/bin/env python3
"""Self-contained verification & reproduction script for PC-010191.

Runs (in ~12 seconds on 1 CPU core):
  1. Exact TBA dressing, energy-flux identity, particle conservation, thermal stationarity,
     exact PSD Yang-Yang entropy production, and large-c dilute LL -> Hard-Rod (d=2/c) check.
  2. Parity symmetry self-test of the spectral + conservative-DDM GHD solver.
  3. Analytic diffusion-operator k_lam crossover D_eff(k_lam)/D_diag and exact phase-mixed
     steady-state rho_hat_inf(lam) spectrum (from data/rho_inf_tg.npz).
  4. Full quantitative summary tables from saved data in data/ (via compute_summary.py).
  5. Optional (--rerun-sample): re-evolves conv_64x128_dt0.01 (~6 s) and checks agreement
     against data/final_suite/conv_64x128_dt0.01.npz to machine/floating tolerance.
"""
import os, sys, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import ll_ghd_fast as base
import ll_ghd_spectral as sp


def unit_tests():
    print("=== [1] Exact TBA & DDM Diffusion Identities ===")
    Ny, Nl, lmax = 32, 128, 6.0
    y, dy, lam, dl = base.make_grid(Ny, Nl, lmax)
    U = 0.5 * (1.0 - np.cos(2.0 * np.pi * y))
    Up = np.pi * np.sin(2.0 * np.pi * y)
    c = 0.8
    K = base.build_kernel(lam, dl, "LL", c)

    # Exact Yang-Yang thermal state
    w = 0.7 * (lam[None, :] ** 2 + U[:, None] - 1.2)
    eps = w.copy()
    for _ in range(500):
        e_new = w - dl * (np.logaddexp(0.0, -eps) @ K.T)
        if np.max(np.abs(e_new - eps)) < 1e-13:
            eps = e_new
            break
        eps = 0.5 * (eps + e_new)
    n_th = 1.0 / (1.0 + np.exp(np.clip(eps, -500, 500)))
    A = np.eye(Nl)[None, :, :] - (K * dl)[None, :, :] * n_th[:, None, :]
    kp_th = np.linalg.solve(A, np.ones((Ny, Nl, 1)))[:, :, 0]
    rho_th = n_th * kp_th / (2.0 * np.pi)

    kp, n, v, Kdr = base.tba_state(rho_th, lam, dl, K, "LL", need_Tdr=True, use_fp=False)
    print(f"  max|kp - kp_th| = {np.max(np.abs(kp - kp_th)):.2e}")
    print(f"  max|n - n_th|   = {np.max(np.abs(n - n_th)):.2e}")
    lhs = np.sum(v * rho_th, axis=1) * dl
    rhs = 2.0 * np.sum(lam[None, :] * rho_th, axis=1) * dl
    print(f"  max|int veff rho - 2 int lam rho| = {np.max(np.abs(lhs - rhs)):.2e}")

    dn_exact = -2.0 * np.pi * 0.7 * Up[:, None] * rho_th * (1.0 - n_th)
    J_th = base.diffusive_flux_from_Kdr(rho_th, kp, n, v, Kdr, dl, dn_exact, "LL")
    print(f"  max|J_diff[rho_th, exact dn/dy]|  = {np.max(np.abs(J_th)):.2e}")

    # Non-thermal Bragg state: particle conservation & exact PSD entropy production
    rho0 = 0.35 / (2.0 * np.pi) * (1.0 + 0.4 * np.cos(2.0 * np.pi * y[:, None])) * (
        np.exp(-0.5 * ((lam[None, :] - 1.0) / 0.3) ** 2) + np.exp(-0.5 * ((lam[None, :] + 1.0) / 0.3) ** 2)
    )
    kp, n, v, Kdr = base.tba_state(rho0, lam, dl, K, "LL", need_Tdr=True)
    dn_dy = (-np.roll(n, -2, axis=0) + 8 * np.roll(n, -1, axis=0) - 8 * np.roll(n, 1, axis=0) + np.roll(n, 2, axis=0)) / (12.0 * dy)
    J = base.diffusive_flux_from_Kdr(rho0, kp, n, v, Kdr, dl, dn_dy, "LL")
    print(f"  max|int J_diff dlam|              = {np.max(np.abs(np.sum(J, axis=1) * dl)):.2e}")

    p = np.maximum(rho0 * (1.0 - n), 1e-300)
    g = -dn_dy / np.maximum(n * (1.0 - n), 1e-300)
    dw_dy = g - dl * ((g * n) @ K.T)
    dS1 = float(np.sum(dw_dy * J)) * dy * dl
    u = dn_dy / p
    dv = np.abs(v[:, :, None] - v[:, None, :])
    dS2 = 0.25 * float(np.sum((Kdr ** 2) * dv * p[:, :, None] * p[:, None, :] * (u[:, :, None] - u[:, None, :]) ** 2)) * dy * dl * dl
    print(f"  dS/dt (J_diff) = {dS1:.8e}, (PSD form) = {dS2:.8e}, rel_err = {abs(dS1 - dS2) / abs(dS2):.2e}")

    # Large-c dilute LL -> Hard Rods (d = 2/c)
    sig_y = 0.35 + 0.1 * np.cos(2.0 * np.pi * y[:, None])
    lam2 = np.linspace(-6.0, 6.0, 256, endpoint=False)
    dl2 = lam2[1] - lam2[0]
    rho_ns = 0.005 * (np.exp(-0.5 * ((lam2[None, :] - 1.0) / sig_y) ** 2) + np.exp(-0.5 * ((lam2[None, :] + 1.0) / sig_y) ** 2))
    K_ll = base.build_kernel(lam2, dl2, "LL", 100.0)
    K_hr = base.build_kernel(lam2, dl2, "HR", 2.0 / 100.0)
    kpl, nl, vl, Kdrl = base.tba_state(rho_ns, lam2, dl2, K_ll, "LL", True)
    kph, nh, vh, Kdrh = base.tba_state(rho_ns, lam2, dl2, K_hr, "HR", True)
    dnl = (np.roll(nl, -1, axis=0) - np.roll(nl, 1, axis=0)) / (2.0 * dy)
    dnh = (np.roll(nh, -1, axis=0) - np.roll(nh, 1, axis=0)) / (2.0 * dy)
    Jl = base.diffusive_flux_from_Kdr(rho_ns, kpl, nl, vl, Kdrl, dl2, dnl, "LL")
    Jh = base.diffusive_flux_from_Kdr(rho_ns, kph, nh, vh, Kdrh, dl2, dnh, "HR")
    print(f"  dilute c=100 LL vs HR(d=0.02) rel L2(J) = {np.linalg.norm(Jl - Jh) / np.linalg.norm(Jh):.4e}")

    # Parity check on evolve_spectral
    y3, dy3, l3, dl3 = base.make_grid(32, 64, 2.8)
    U3 = np.cos(2.0 * np.pi * y3); Up3 = -2.0 * np.pi * np.sin(2.0 * np.pi * y3)
    K3 = base.build_kernel(l3, dl3, "LL", 1.0)
    r3 = base.make_bragg_rho(32, l3, dl3, K3, 1.0, 0.2, 0.7, "LL")
    r_np = sp.evolve_spectral(r3, y3, dy3, l3, dl3, U3, Up3, 10.0, 1.0, "LL", 1.0, 0.3, 0.01, True, (0.3,), use_parity=False, save_full_taus=(0.3,))
    r_p = sp.evolve_spectral(r3, y3, dy3, l3, dl3, U3, Up3, 10.0, 1.0, "LL", 1.0, 0.3, 0.01, True, (0.3,), use_parity=True, save_full_taus=(0.3,))
    print(f"  parity vs full (32x64, tau=0.3) max|drho| = {np.max(np.abs(r_np['snaps'][0.3]['rho'] - r_p['snaps'][0.3]['rho'])):.2e}")


def check_analytic_files():
    print("\n=== [2] Nonlocal Diffusion Crossover & Phase-Mixed TG Steady State ===")
    Nl, lmax = 512, 3.5
    lam = np.linspace(-lmax, lmax, Nl, endpoint=False)
    dl = 2.0 * lmax / Nl
    idx = np.argmin(np.abs(lam - 1.0))
    for c in [0.05, 0.2, 1.0, 5.0]:
        K = base.build_kernel(lam, dl, "LL", c)
        n0 = 0.7 * (np.exp(-0.5 * ((lam - 1.0) / 0.1) ** 2) + np.exp(-0.5 * ((lam + 1.0) / 0.1) ** 2))
        kp = np.linalg.solve(np.eye(Nl) - (K * dl) * n0[None, :], np.ones(Nl))
        rho = n0 * kp / (2.0 * np.pi)
        kp, n_, v, Kdr = base.tba_state(rho[None, :], lam, dl, K, "LL", True)
        kp0, n0_, v0, Kdr0 = kp[0], n_[0], v[0], Kdr[0]
        p = rho * (1.0 - n0_)
        dv = np.abs(v0[:, None] - v0[None, :])
        W = (np.pi * dl) * (Kdr0 ** 2) * dv
        M_r = (np.diag(W @ p) - p[:, None] * W) / kp0[:, None]
        D_n = (np.eye(Nl) + (n0_ * dl)[:, None] * Kdr0) @ M_r
        R = (2.0 * np.pi / kp0)[:, None] * (np.eye(Nl) - n0_[:, None] * (K * dl))
        D_rho = D_n @ R
        D_diag = 0.5 * float(np.sum((2.0 * np.pi * Kdr0[idx, :] / kp0[idx]) ** 2 * p * dv[idx, :])) * dl
        env = np.exp(-0.5 * ((lam - 1.0) / 0.15) ** 2)
        ratios = " ".join(f"k={kl:3d}:{np.real((D_rho @ (env * np.exp(1j * kl * lam)))[idx] / (env * np.exp(1j * kl * lam))[idx]) / D_diag:.3f}" for kl in [5, 10, 20, 40, 80, 160])
        intra = 0.5 * float(np.sum((2.0 * np.pi * Kdr0[idx, lam > 0] / kp0[idx]) ** 2 * p[lam > 0] * dv[idx, lam > 0])) * dl
        inter = 0.5 * float(np.sum((2.0 * np.pi * Kdr0[idx, lam < 0] / kp0[idx]) ** 2 * p[lam < 0] * dv[idx, lam < 0])) * dl
        print(f"  c={c:4.2f} rho={np.sum(rho)*dl:.4f} gamma={c/(np.sum(rho)*dl):5.2f} D_diag(1)={D_diag:.4e} (intra={intra:.2e}, inter={inter:.2e}) | {ratios}")

    rho_inf = np.load(os.path.join(HERE, "data", "rho_inf_tg.npz"))
    kf, F = rho_inf["kf"], rho_inf["F"]
    vs = [f"{np.max(F[(kf >= kv * 0.9) & (kf <= kv * 1.1)]):.3e}" for kv in [10, 20, 40, 80, 160, 320]]
    print("  TG rho_hat_inf max|F|(10,20,40,80,160,320) = " + ",".join(vs))

    nls_p = np.load(os.path.join(HERE, "data", "nls_paired_liouv.npz"))
    print("\n=== [3] Saved Paired NLS (M=256) & Exact Liouville Echo Checks ===")
    for sig in [0.1, 0.3]:
        for c in [0.05, 0.10]:
            for tv in [1.0, 2.0]:
                arr = nls_p[f"s{sig}_c{c}_t{tv}"]
                print(f"  NLS sig={sig} c={c} t={tv}: d_nk={arr[0]:.4f} (sm={arr[1]:.4f}) d_nx={arr[2]:.4f} rms|F(c)|/rms|F(0)|[15-35]={arr[3]:.3f}")
    for V0 in [0.1, 0.3, 1.0]:
        for tv in [1.0, 2.0, 5.0, 10.0]:
            kf = nls_p[f"liouv_V{V0}_t{tv}_k"]
            F = nls_p[f"liouv_V{V0}_t{tv}_F"]
            hi = (kf >= 20) & (kf <= 200)
            kpk = float(kf[hi][np.argmax(F[hi])])
            vs = [f"{np.max(F[(kf>=kv*0.9)&(kf<=kv*1.1)]):.2e}" for kv in [10, 20, 40, 80, 160]]
            print(f"  Liouv V0={V0} t={tv:4.1f}: k_pk[20-200]={kpk:5.1f} (2pi*t={2*np.pi*tv:5.1f}) |F|(10..160)={','.join(vs)}")


def rerun_sample():
    print("\n=== [4] Fresh Re-evolution Check: conv_64x128_dt0.01 ===")
    y, dy, lam, dl = base.make_grid(64, 128, 2.8)
    U = np.cos(2.0 * np.pi * y); Up = -2.0 * np.pi * np.sin(2.0 * np.pi * y)
    K = base.build_kernel(lam, dl, "LL", 0.5)
    r0 = base.make_bragg_rho(64, lam, dl, K, 1.0, 0.1, 0.7, "LL")
    res = sp.evolve_spectral(r0, y, dy, lam, dl, U, Up, 10.0, 1.0, "LL", 0.5,
                             tau_max=3.0, dt=0.01, diffusive=True, snap_taus=(0.0, 0.5, 1.0, 2.0, 3.0),
                             use_parity=True, kdr_refresh=4, diff_mode="cons")
    ref = np.load(os.path.join(HERE, "data", "final_suite", "conv_64x128_dt0.01.npz"))
    for tv in [0.5, 1.0, 2.0, 3.0]:
        diff_r = np.max(np.abs(res["snaps"][tv]["rhat"] - ref[f"t{tv}_rhat"]))
        diff_F = np.max(np.abs(res["snaps"][tv]["F"] - ref[f"t{tv}_F"]))
        print(f"  t={tv:.1f}: max|drhat|={diff_r:.2e}, max|dF|={diff_F:.2e}")


if __name__ == "__main__":
    unit_tests()
    check_analytic_files()
    print("")
    subprocess.run([sys.executable, os.path.join(HERE, "compute_summary.py")], check=True)
    if "--rerun-sample" in sys.argv:
        rerun_sample()
