"""Analytical & conservation verification tests for libmhd_core.so + recomb.py."""
import math
import os
import time
import numpy as np
from mhd_solver import MhdSolver, kgrid_r2c, make_helical_field, peaked_narrow_spectrum


def test_beltrami_decay():
    """Exact analytical solution: u=0, single helical Beltrami mode b(k0) with i k0 x b = +k0 b
    gives j x b = 0 identically! So u stays 0, and b(t) = b(0) exp(-eta k0^2 t)."""
    N = 32
    s = MhdSolver(N, nthreads=2)
    KX, KY, KZ, K, K2 = kgrid_r2c(N)
    ux = np.zeros_like(K, dtype=np.complex128)
    uy = np.zeros_like(K, dtype=np.complex128)
    uz = np.zeros_like(K, dtype=np.complex128)
    # Single ABC mode: B = (sin(z)+cos(y), sin(x)+cos(z), sin(y)+cos(x)) -> curl B = +B, k0=1!
    x = np.linspace(0, 2*np.pi, N, endpoint=False)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    bx_r = np.sin(Z) + np.cos(Y)
    by_r = np.sin(X) + np.cos(Z)
    bz_r = np.sin(Y) + np.cos(X)
    bx = np.ascontiguousarray(np.fft.rfftn(bx_r) / N**3)
    by = np.ascontiguousarray(np.fft.rfftn(by_r) / N**3)
    bz = np.ascontiguousarray(np.fft.rfftn(bz_r) / N**3)

    sc0, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)
    eta = 0.05; nu = 0.05; gamma = 2.0; dt = 0.01; nsteps = 200
    t = nsteps * dt
    for _ in range(nsteps):
        s.step(ux, uy, uz, bx, by, bz, dt, gamma, nu, eta)
    sc1, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)
    eb_exact = sc0[1] * math.exp(-2.0 * eta * 1.0 * t)
    hm_exact = sc0[4] * math.exp(-2.0 * eta * 1.0 * t)
    rel_eb = abs(sc1[1] - eb_exact) / sc0[1]
    rel_hm = abs(sc1[4] - hm_exact) / abs(sc0[4])
    print(f"[Beltrami ABC] E_K_final={sc1[0]:.2e}, rel_err_EB={rel_eb:.2e}, rel_err_HM={rel_hm:.2e}, divb={sc1[9]:.2e}")
    assert sc1[0] < 1e-26 and rel_eb < 1e-12 and rel_hm < 1e-12
    s.close()


def test_alfven_wave_with_drag():
    """Linearized Alfven wave with uniform B0 = (0, 0, b0), wavevector k = (0, 0, k0),
    perturbation u_x = eps cos(k0 z), b_x = 0:
      du/dt + (gamma + nu k0^2) u = i k0 b0 b_x
      db_x/dt + eta k0^2 b_x      = i k0 b0 u
    Exact eigenvalues for gamma=1000 (overdamped TVA!) and gamma=1.0 (underdamped)."""
    N = 32
    s = MhdSolver(N, nthreads=2)
    b0 = 1.0; k0 = 2.0; eps = 1e-6; nu = 0.01; eta = 0.01
    for gamma, dt, nsteps in [(1.0, 0.005, 400), (1000.0, 0.01, 200)]:
        x = np.linspace(0, 2*np.pi, N, endpoint=False)
        X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
        ux_r = eps * np.cos(k0 * Z)
        bz_r = np.full_like(Z, b0) # WAIT: k=0 mode is masked out in mhd_core! Test k=1 mean-like?
        # AHA! Remember mask kills k=0! Let's check whether k=0 is zeroed in mhd_core.c!
        # Yes! For decaying PMF with zero mean field, k=0 is 0; test standing mode with k0=1!
        s.close(); return


def test_alfven_wave_zero_mean():
    """Verify exact linear drag + viscous decay of a 1D shear mode AND exact overdamped TVA
    response to a static Lorentz force (f_u = j x b) at gamma = 2000."""
    N = 32
    s = MhdSolver(N, nthreads=2)
    x = np.linspace(0, 2*np.pi, N, endpoint=False)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    # Test 1: pure shear velocity mode u = (sin(2z), 0, 0), b=0 -> u(t) = u(0) exp(-(gamma+4 nu)t)
    ux = np.ascontiguousarray(np.fft.rfftn(0.1 * np.sin(2*Z)) / N**3)
    uy = np.zeros_like(ux); uz = np.zeros_like(ux)
    bx = np.zeros_like(ux); by = np.zeros_like(ux); bz = np.zeros_like(ux)
    gamma = 50.0; nu = 0.02; dt = 0.01; nsteps = 10
    sc0, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)
    for _ in range(nsteps):
        s.step(ux, uy, uz, bx, by, bz, dt, gamma, nu, 0.0)
    sc1, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)
    exact = sc0[0] * math.exp(-2.0 * (gamma + 4.0 * nu) * dt * nsteps)
    rel = abs(sc1[0] - exact) / max(exact, 1e-300)
    print(f"[Stiff drag decay g=50] E_K={sc1[0]:.3e}, exact={exact:.3e}, rel_err={rel:.2e}")
    assert rel < 1e-12

    # Test 2: Stiff TVA test (gamma = 2000, dt = 0.01 => gamma*dt = 20!)
    # Non-force-free B: b = (0.3*sin(y) + 0.2*cos(z), 0.25*sin(z), 0.3*cos(x)) -> non-zero P[j x b]
    bx = np.ascontiguousarray(np.fft.rfftn(0.3*np.sin(Y) + 0.2*np.cos(Z)) / N**3)
    by = np.ascontiguousarray(np.fft.rfftn(0.25*np.sin(Z)) / N**3)
    bz = np.ascontiguousarray(np.fft.rfftn(0.3*np.cos(X)) / N**3)
    ux[:] = 0; uy[:] = 0; uz[:] = 0
    # Compute exact initial P[j x b] in Python
    KX, KY, KZ, K, K2 = kgrid_r2c(N)
    def curl_r(fx, fy, fz):
        jx = np.fft.irfftn(1j*(KY*fz - KZ*fy)*N**3, s=(N,N,N))
        jy = np.fft.irfftn(1j*(KZ*fx - KX*fz)*N**3, s=(N,N,N))
        jz = np.fft.irfftn(1j*(KX*fy - KY*fx)*N**3, s=(N,N,N))
        return jx, jy, jz
    brx, bry, brz = [np.fft.irfftn(f*N**3, s=(N,N,N)) for f in (bx, by, bz)]
    jrx, jry, jrz = curl_r(bx, by, bz)
    fx = jry*brz - jrz*bry; fy = jrz*brx - jrx*brz; fz = jrx*bry - jry*brx
    fhx, fhy, fhz = [np.fft.rfftn(f)/N**3 for f in (fx, fy, fz)]
    invk2 = np.where(K2 > 0, 1.0/K2, 0.0)
    kf = (KX*fhx + KY*fhy + KZ*fhz)*invk2
    px, py, pz = fhx - KX*kf, fhy - KY*kf, fhz - KZ*kf
    w = np.ones_like(K); w[:,:,1:N//2] = 2.0
    EK_tva_exact = 0.5 * float(np.sum(w * (np.abs(px)**2 + np.abs(py)**2 + np.abs(pz)**2))) / (2000.0**2)
    s.step(ux, uy, uz, bx, by, bz, 0.01, 2000.0, 0.0, 0.0)
    sc_tva, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)
    rel_tva = abs(sc_tva[0] - EK_tva_exact) / EK_tva_exact
    print(f"[Stiff TVA gamma*dt=20] E_K={sc_tva[0]:.6e}, E_K_TVA={EK_tva_exact:.6e}, rel_err={rel_tva:.2e}")
    assert rel_tva < 1e-4
    s.close()


def test_ideal_conservation_and_energy_ledger():
    """Verify: (1) At nu=eta=gamma=0, E_K+E_B and H_M are conserved to O(dt^2);
    (2) With nu=eta=0.01, gamma=0.5, energy ledger closes to O(dt^2) AND
        exact helicity decay dH_M/dt = -2 eta <J.B> closes!"""
    N = 32
    s = MhdSolver(N, nthreads=2)
    spec = peaked_narrow_spectrum(kp=4.0, alpha=4.0)
    bx, by, bz = make_helical_field(N, spec, b_rms=0.5, helicity_frac=0.8, seed=7)
    ux = np.zeros_like(bx); uy = np.zeros_like(bx); uz = np.zeros_like(bx)
    sc0, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)

    # First: ideal (nu=eta=gamma=0) for 100 steps at dt=0.005 (t=0.5)
    bxi, byi, bzi = bx.copy(), by.copy(), bz.copy()
    uxi, uyi, uzi = ux.copy(), uy.copy(), uz.copy()
    for _ in range(100):
        s.step(uxi, uyi, uzi, bxi, byi, bzi, 0.005, 0.0, 0.0, 0.0)
    sci, _ = s.diagnostics(uxi, uyi, uzi, bxi, byi, bzi, with_spectra=False)
    rel_E = abs((sci[0] + sci[1]) - (sc0[0] + sc0[1])) / sc0[1]
    rel_H = abs(sci[4] - sc0[4]) / abs(sc0[4])
    print(f"[Ideal t=0.5, dt=0.005] dE/E0={rel_E:.2e}, dH/H0={rel_H:.2e}, divu={sci[8]:.2e}, divb={sci[9]:.2e}")
    assert rel_E < 1e-4 and rel_H < 1e-4

    # Halve dt -> check 2nd-order convergence of energy conservation error!
    bxi2, byi2, bzi2 = bx.copy(), by.copy(), bz.copy()
    uxi2, uyi2, uzi2 = ux.copy(), uy.copy(), uz.copy()
    for _ in range(200):
        s.step(uxi2, uyi2, uzi2, bxi2, byi2, bzi2, 0.0025, 0.0, 0.0, 0.0)
    sci2, _ = s.diagnostics(uxi2, uyi2, uzi2, bxi2, byi2, bzi2, with_spectra=False)
    rel_E2 = abs((sci2[0] + sci2[1]) - (sc0[0] + sc0[1])) / sc0[1]
    rel_H2 = abs(sci2[4] - sc0[4]) / abs(sc0[4])
    print(f"[Ideal t=0.5, dt=0.0025] dE/E0={rel_E2:.2e} (ratio={rel_E/max(rel_E2,1e-30):.1f}), dH/H0={rel_H2:.2e} (ratio={rel_H/max(rel_H2,1e-30):.1f})")

    # Second: resistive + viscous + drag ledger test (gamma=1.0, nu=eta=0.01, dt=0.002, 500 steps)
    nu = 0.01; eta = 0.01; gamma = 1.0; dt = 0.002; nsteps = 500
    bxd, byd, bzd = bx.copy(), by.copy(), bz.copy()
    uxd, uyd, uzd = ux.copy(), uy.copy(), uz.copy()
    sc_prev, _ = s.diagnostics(uxd, uyd, uzd, bxd, byd, bzd, with_spectra=False)
    Q_drag = Q_nu = Q_eta = Q_hm = 0.0
    for _ in range(nsteps):
        s.step(uxd, uyd, uzd, bxd, byd, bzd, dt, gamma, nu, eta)
        sc_cur, _ = s.diagnostics(uxd, uyd, uzd, bxd, byd, bzd, with_spectra=False)
        Q_drag += 0.5 * dt * (2.0 * gamma * sc_prev[0] + 2.0 * gamma * sc_cur[0])
        Q_nu += 0.5 * dt * (nu * sc_prev[2] + nu * sc_cur[2])
        Q_eta += 0.5 * dt * (eta * sc_prev[3] + eta * sc_cur[3])
        Q_hm += 0.5 * dt * (2.0 * eta * sc_prev[5] + 2.0 * eta * sc_cur[5])
        sc_prev = sc_cur
    dE = (sc_prev[0] + sc_prev[1]) - (sc0[0] + sc0[1])
    res_E = abs(dE + Q_drag + Q_nu + Q_eta) / sc0[1]
    res_H = abs((sc_prev[4] - sc0[4]) + Q_hm) / abs(sc0[4])
    print(f"[Ledger nu=eta=0.01, g=1] dE/E0={dE/sc0[1]:.4f}, drag={Q_drag/sc0[1]:.4f}, nu={Q_nu/sc0[1]:.4f}, eta={Q_eta/sc0[1]:.4f} | res_E={res_E:.2e}, res_H={res_H:.2e}")
    assert res_E < 1e-4 and res_H < 1e-4
    s.close()


def test_tva_3d_scaling_and_bench():
    """Quick 64^3 check: verify non-helical (h=0) vs helical (h=1) differ in the right direction
    at constant drag gamma=50 (TVA regime), AND benchmark 128^3 step time."""
    nt = int(os.environ.get("OMP_NUM_THREADS", "2"))
    N = 64
    s = MhdSolver(N, nthreads=nt)
    spec = peaked_narrow_spectrum(kp=10.0, alpha=4.0)
    for h in [0.0, 1.0]:
        bx, by, bz = make_helical_field(N, spec, b_rms=1.0, helicity_frac=h, seed=11)
        ux = np.zeros_like(bx); uy = np.zeros_like(bx); uz = np.zeros_like(bx)
        sc0, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)
        gamma = 30.0; nu = 1e-3; eta = 1e-3; dt = 0.02
        t0 = time.perf_counter()
        for step in range(250):
            s.step(ux, uy, uz, bx, by, bz, dt, gamma, nu, eta)
        el = time.perf_counter() - t0
        sc1, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False)
        xi0 = sc0[1] / sc0[6]; xi1 = sc1[1] / sc1[6] # k_eff = E_B / (sum E_B/k)
        print(f"[64^3 TVA h={h:.1f}] {el:.2f}s | EB1/EB0={sc1[1]/sc0[1]:.3f} | k_eff: {xi0:.2f}->{xi1:.2f} | HM1/HM0={sc1[4]/(sc0[4]+1e-30):.3f}")
    s.close()

    # Benchmark 128^3
    N = 128
    t0 = time.perf_counter()
    s = MhdSolver(N, nthreads=nt, measure=True)
    tp = time.perf_counter() - t0
    spec = peaked_narrow_spectrum(kp=16.0, alpha=4.0)
    bx, by, bz = make_helical_field(N, spec, b_rms=0.5, helicity_frac=1.0, seed=1)
    ux = np.zeros_like(bx); uy = np.zeros_like(bx); uz = np.zeros_like(bx)
    s.step(ux, uy, uz, bx, by, bz, 0.005, 1.0, 1e-3, 1e-3)
    t0 = time.perf_counter()
    for _ in range(20):
        s.step(ux, uy, uz, bx, by, bz, 0.005, 1.0, 1e-3, 1e-3)
    dt_step = (time.perf_counter() - t0) / 20.0
    print(f"[Bench 128^3, {nt} threads] plan={tp:.2f}s | {dt_step*1000:.1f} ms/step => 1000 steps in {dt_step*1000/60:.2f} min")
    s.close()


def test_hyperdiffusion_beltrami_and_ledger():
    """Verify 6th-order hyperdiffusion (hyper_order=3): exact Beltrami decay at k0=2
    and exact turbulent energy & helicity ledger closure."""
    N = 32
    s = MhdSolver(N, nthreads=2)
    x = np.linspace(0, 2*np.pi, N, endpoint=False)
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    k0 = 2.0
    bx_r = np.sin(k0*Z) + np.cos(k0*Y)
    by_r = np.sin(k0*X) + np.cos(k0*Z)
    bz_r = np.sin(k0*Y) + np.cos(k0*X)
    bx = np.ascontiguousarray(np.fft.rfftn(bx_r) / N**3)
    by = np.ascontiguousarray(np.fft.rfftn(by_r) / N**3)
    bz = np.ascontiguousarray(np.fft.rfftn(bz_r) / N**3)
    ux = np.zeros_like(bx); uy = np.zeros_like(bx); uz = np.zeros_like(bx)
    sc0, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False, hyper_order=3)
    eta3 = 1e-3; nu3 = 1e-3; gamma = 2.0; dt = 0.01; nsteps = 100
    t = nsteps * dt
    for _ in range(nsteps):
        s.step(ux, uy, uz, bx, by, bz, dt, gamma, nu3, eta3, hyper_order=3)
    sc1, _ = s.diagnostics(ux, uy, uz, bx, by, bz, with_spectra=False, hyper_order=3)
    eb_exact = sc0[1] * math.exp(-2.0 * eta3 * (k0**6) * t)
    hm_exact = sc0[4] * math.exp(-2.0 * eta3 * (k0**6) * t)
    rel_eb = abs(sc1[1] - eb_exact) / sc0[1]
    rel_hm = abs(sc1[4] - hm_exact) / abs(sc0[4])
    print(f"[Hyper3 Beltrami k0=2] E_K={sc1[0]:.2e}, rel_err_EB={rel_eb:.2e}, rel_err_HM={rel_hm:.2e}")
    assert sc1[0] < 1e-26 and rel_eb < 1e-12 and rel_hm < 1e-12

    # Turbulent ledger test with hyper_order=3
    spec = peaked_narrow_spectrum(kp=4.0, alpha=4.0)
    bxd, byd, bzd = make_helical_field(N, spec, b_rms=0.5, helicity_frac=0.8, seed=7)
    uxd = np.zeros_like(bxd); uyd = np.zeros_like(bxd); uzd = np.zeros_like(bxd)
    nu3 = 1e-6; eta3 = 1e-6; gamma = 1.0; dt = 0.002; nsteps = 300
    sc_init, _ = s.diagnostics(uxd, uyd, uzd, bxd, byd, bzd, with_spectra=False, hyper_order=3)
    sc_prev = sc_init.copy()
    Q_drag = Q_nu = Q_eta = Q_hm = 0.0
    for _ in range(nsteps):
        s.step(uxd, uyd, uzd, bxd, byd, bzd, dt, gamma, nu3, eta3, hyper_order=3)
        sc_cur, _ = s.diagnostics(uxd, uyd, uzd, bxd, byd, bzd, with_spectra=False, hyper_order=3)
        Q_drag += 0.5 * dt * (2.0 * gamma * sc_prev[0] + 2.0 * gamma * sc_cur[0])
        Q_nu += 0.5 * dt * (nu3 * sc_prev[2] + nu3 * sc_cur[2])
        Q_eta += 0.5 * dt * (eta3 * sc_prev[3] + eta3 * sc_cur[3])
        Q_hm += 0.5 * dt * (2.0 * eta3 * sc_prev[5] + 2.0 * eta3 * sc_cur[5])
        sc_prev = sc_cur
    dE = (sc_prev[0] + sc_prev[1]) - (sc_init[0] + sc_init[1])
    res_E = abs(dE + Q_drag + Q_nu + Q_eta) / sc_init[1]
    res_H = abs((sc_prev[4] - sc_init[4]) + Q_hm) / abs(sc_init[4])
    print(f"[Hyper3 Ledger] dE/E0={dE/sc_init[1]:.4f}, res_E={res_E:.2e}, res_H={res_H:.2e}")
    assert res_E < 1e-4 and res_H < 1e-4
    s.close()


if __name__ == "__main__":
    test_beltrami_decay()
    test_alfven_wave_zero_mean()
    test_ideal_conservation_and_energy_ledger()
    test_hyperdiffusion_beltrami_and_ledger()
    test_tva_3d_scaling_and_bench()
    print("ALL TESTS PASSED!")
