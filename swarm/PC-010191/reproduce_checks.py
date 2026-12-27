#!/usr/bin/env python3
"""Check the saved spectra and regenerate the PC-010191 summary in memory.

Optional --rerun-sample runs the small 64x128 LL case, the independent
backward Liouville mesh and a quantum split-step check. --rerun-orbits
recomputes both resolutions of the full collisionless sweep.
"""
import os
import argparse
from pathlib import Path

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import ll_ghd_fast as base
import ll_ghd_spectral as sp
import compute_summary
import tg_control
import nls_control
import verify_orbits

HERE = Path(__file__).resolve().parent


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
    np.testing.assert_allclose(kp, kp_th, atol=1.e-12, rtol=0)
    np.testing.assert_allclose(n, n_th, atol=1.e-12, rtol=0)
    lhs = np.sum(v * rho_th, axis=1) * dl
    rhs = 2.0 * np.sum(lam[None, :] * rho_th, axis=1) * dl
    print(f"  max|int veff rho - 2 int lam rho| = {np.max(np.abs(lhs - rhs)):.2e}")

    dn_exact = -2.0 * np.pi * 0.7 * Up[:, None] * rho_th * (1.0 - n_th)
    J_th = base.diffusive_flux_from_Kdr(rho_th, kp, n, v, Kdr, dl, dn_exact, "LL")
    print(f"  max|J_diff[rho_th, exact dn/dy]|  = {np.max(np.abs(J_th)):.2e}")

    np.testing.assert_allclose(lhs, rhs, atol=1.e-12, rtol=0)
    np.testing.assert_allclose(J_th, 0., atol=1.e-12, rtol=0)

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

    np.testing.assert_allclose(np.sum(J, axis=1)*dl, 0., atol=1.e-12, rtol=0)
    np.testing.assert_allclose(dS1, dS2, atol=1.e-15, rtol=1.e-11)
    if dS2 <= 0:
        raise ArithmeticError("unexpected entropy production")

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


    np.testing.assert_allclose(r_np["snaps"][0.3]["rho"], r_p["snaps"][0.3]["rho"],
                               atol=1.e-6, rtol=0)


def check_diagonal_limit():
    print("\n=== [2] Local diffusion response on the initial distribution ===")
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

def rerun_sample():
    print("\n=== [4] Fresh Re-evolution Check: conv_64x128_dt0.01 ===")
    y, dy, lam, dl = base.make_grid(64, 128, 2.8)
    U = np.cos(2.0 * np.pi * y); Up = -2.0 * np.pi * np.sin(2.0 * np.pi * y)
    K = base.build_kernel(lam, dl, "LL", 0.5)
    r0 = base.make_bragg_rho(64, lam, dl, K, 1.0, 0.1, 0.7, "LL")
    res = sp.evolve_spectral(r0, y, dy, lam, dl, U, Up, 10.0, 1.0, "LL", 0.5,
                             tau_max=3.0, dt=0.01, diffusive=True, snap_taus=(0.0, 0.5, 1.0, 2.0, 3.0),
                             use_parity=True, kdr_refresh=4, diff_mode="cons")
    ref = np.load(HERE / "data" / "final_suite" / "conv_64x128_dt0.01.npz")
    for tv in [0.5, 1.0, 2.0, 3.0]:
        diff_r = np.max(np.abs(res["snaps"][tv]["rhat"] - ref[f"t{tv}_rhat"]))
        diff_F = np.max(np.abs(res["snaps"][tv]["F"] - ref[f"t{tv}_F"]))
        print(f"  t={tv:.1f}: max|drhat|={diff_r:.2e}, max|dF|={diff_F:.2e}")
        if max(diff_r, diff_F) > 1.e-9:
            raise ArithmeticError("64x128 replay differs from saved data")
    ref.close()


def quantum_split_test():
    """Compare free-fermion diagonalization to the archived FFT solver."""
    from tg_quantum_exact import evolve_tg_quantum
    ell = 80.
    with np.load(tg_control.PATH) as d:
        p, q = d["ell80_V1.0_p"], d["ell80_V1.0_q"]
    previous = None
    for dt in (.005, .0025):
        k, obs, _, _, _ = evolve_tg_quantum(ell, V0=1., sig=.1, dx_target=.2,
                                             tau_list=tg_control.TIMES, dt_tau=dt)
        ii = np.rint(p*ell/(2*np.pi)).astype(int) + len(k)//2
        np.testing.assert_allclose(k[ii], p, atol=1.e-12, rtol=0.)
        full = np.zeros((len(obs), len(k)))
        full[:, ii] = q
        discrepancy = np.sum(abs(np.stack(list(obs.values()))*(2*np.pi/ell)-full), axis=1)
        print(f"  quantum split vs eigenbasis, ell=80 dt={dt}: L1 = {discrepancy}")
        if previous is not None and (np.any(discrepancy > 0.4*previous)
                                     or np.max(discrepancy) > 2.e-3):
            raise ArithmeticError("quantum split-step comparison failed")
        previous = discrepancy


def check_phase_space():
    """Rebuild derivatives from the two-dimensional density in the length fit."""
    name = compute_summary.ELL_NAMES[-1]
    p = compute_summary.LEGACY[name]
    init = compute_summary.initialize(p)[0]
    ky = 2*np.pi*np.fft.rfftfreq(p.ny, 1/p.ny)
    kl = 2*np.pi*np.fft.rfftfreq(p.nl, 2*p.lmax/p.nl)
    print("  ell=80, c=0.5, gradient RMS over (y, lambda) and integrated band RMS")
    with np.load(compute_summary.FS/f"{name}.npz") as d:
        for t, s in compute_summary.load_case(name).items():
            r = init if t == 0 else d[f"t{t}_rho"].astype(float)
            np.testing.assert_allclose(r.mean(axis=0), s["rhat"], atol=1.e-8, rtol=0)
            dy = np.fft.irfft(1j*ky[:, None]*np.fft.rfft(r, axis=0), axis=0)
            dl = np.fft.irfft(1j*kl*np.fft.rfft(r, axis=1), axis=1)
            norms = [np.sqrt(np.mean(g*g)) for g in (dy, dl)]
            # The saved two-dimensional snapshots have single precision.
            np.testing.assert_allclose(norms, s["meta"][8:10], atol=2.e-8, rtol=0)
            rms = compute_summary.band(s["k"], s["F"]/s["F"][0], 40, 80)[0]
            print(f"    tau={t:g}  {norms[0]:.6g}  {norms[1]:.6g}  {rms:.6g}")


def compare_rerun_to_archive():
    """V=1 at ell=80 is present in both the archive and the new calculation."""
    old = compute_summary.load_case("LL_c0.2_ell80_128x256")
    new = compute_summary.load_case("V1.0_ell80_n128")
    err = max(np.max(abs(new[t][key]-old[t][key])) for t in new for key in ("F", "rhat"))
    print("  Max discrepancy in duplicate ell=80 profiles and spectra", err)
    if err > 1.e-9:
        raise ArithmeticError("ell=80 duplicate mismatch")


def check_restart():
    """Resume a small trajectory at the last saved kernel refresh."""
    from tempfile import TemporaryDirectory
    import run_ghd
    settings = run_ghd.Case(ny=32, nl=64, end=.8)
    with TemporaryDirectory(dir=HERE) as temp:
        path = Path(temp)/"resume.npz"
        full = run_ghd.simulate(settings, checkpoint_file=path)
        with np.load(path) as checkpoint:
            step = int(checkpoint["step"])
        if step != 60:
            raise ArithmeticError("restart test did not reach the expected step")
        resumed = run_ghd.simulate(settings, checkpoint_file=path)
        if resumed.keys() != full.keys():
            raise ArithmeticError("restart changed output fields")
        for key in full:
            np.testing.assert_array_equal(resumed[key], full[key])
    print(f"  Restart at step {step} reproduces all {len(full)} fields.")


def check_orbit_replay():
    import collisionless as cl
    replay = cl.run()
    with np.load(cl.PATH) as data:
        for key, x in replay.items():
            np.testing.assert_allclose(data[key], x, atol=2.e-9, rtol=1.e-8)
    print("  Recomputed orbit files agree.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun-sample", action="store_true")
    parser.add_argument("--rerun-orbits", action="store_true")
    opts = parser.parse_args()
    unit_tests()
    check_diagonal_limit()
    verify_orbits.verify(mesh=opts.rerun_sample)
    compute_summary.main(check=True)
    check_phase_space()
    compare_rerun_to_archive()
    _, change, cutoff = tg_control.summarize()
    if max(change, cutoff) > 1.e-7:
        raise ArithmeticError("free-fermion refinement check failed")
    nls_control.summarize()
    if opts.rerun_sample:
        rerun_sample()
        check_restart()
        quantum_split_test()
    if opts.rerun_orbits:
        check_orbit_replay()
    print("All requested numerical checks passed.")


if __name__ == "__main__":
    main()
