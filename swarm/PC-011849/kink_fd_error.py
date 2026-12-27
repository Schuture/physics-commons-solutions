"""
Test 1D flat-interface discretization error (central-diff FD vs pseudo-spectral)
and 2D single-droplet / elliptical-droplet Helmholtz decomposition!
"""
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from amb2d_solver import AMB2D
from sharp_interface import compute_tensions
from radial_ostwald_v3 import flat_kink_exact as radial_flat_kink

print("=== Part 1: Exact Helmholtz decomposition on 2D droplets (spectral vs YMP central-diff FD) ===")
# Place an elliptical droplet (a=28, b=20) at lam=0, xi=-2, nu=0 in a 128x128 box (dx=0.5, N=256)
for label, lam, nu, zeta, ecc in [
    ("MB circle",             0.0, 0.0,  0.0, 1.0),
    ("AMB l=2 circle",        2.0, 0.0,  0.0, 1.0),
    ("AMB+ l=0,xi=-2 circle", 0.0, 0.0, -2.0, 1.0),
    ("AMB+ l=0,xi=-2 ellip",  0.0, 0.0, -2.0, 1.4),
    ("AMB+ l=2,xi=-2 ellip",  2.0, 0.0, -2.0, 1.4),
]:
    info = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1, p2 = info['p1'], info['p2']
    N, dx = 256, 0.5
    L = N * dx
    x = (np.arange(N) - N/2) * dx
    X, Y = np.meshgrid(x, x, indexing='ij')
    R0 = 24.0
    # Ellipse with semi-axes a=R0*sqrt(ecc), b=R0/sqrt(ecc)
    r_eff = np.sqrt((X / np.sqrt(ecc))**2 + (Y * np.sqrt(ecc))**2)
    phi0 = radial_flat_kink(r_eff, R0, p1, p2, lam, nu, zeta, is_bubble=False)

    sim = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, method='spec', dealias=True)
    # Relax interface briefly (t=5) with small dt
    sim.setup_etd(0.02)
    phi = phi0.copy()
    ph = np.fft.rfft2(phi)
    for _ in range(250):
        phi, ph = sim.step_spec(phi, ph)

    Jx, Jy, Jpx, Jpy, Jsx, Jsy, curlJ, divJsol = sim.current_helmholtz_spec(phi)
    Jmag = np.hypot(Jx, Jy)
    Jpmag = np.hypot(Jpx, Jpy)
    Jsmag = np.hypot(Jsx, Jsy)
    # Compare bulk (|r_eff - R0| > 10) vs interface (|r_eff - R0| < 4)
    m_int = np.abs(r_eff - R0) < 4.0
    m_blk = (np.abs(r_eff - R0) > 10.0) & (r_eff > 4.0)
    # Also compute YMP central-difference FD current on the exact SAME relaxed field
    Jfx, Jfy, _ = sim.fd_current_and_rhs(phi)
    Jfmag = np.hypot(Jfx, Jfy)
    print(f"\n[{label}] (N={N}, dx={dx}, R0={R0}, ecc={ecc})")
    print(f"  SPEC |J|max={Jmag.max():.4e} |Jpot|max={Jpmag.max():.4e} |Jsol|max={Jsmag.max():.4e} | |J|int={Jmag[m_int].mean():.3e} |J|blk={Jmag[m_blk].mean():.3e} ratio={Jmag[m_int].mean()/max(Jmag[m_blk].mean(),1e-30):.1f}")
    print(f"  SPEC |Jsol|int={Jsmag[m_int].mean():.3e} |Jsol|blk={Jsmag[m_blk].mean():.3e} | |curlJ|max={np.abs(curlJ).max():.3e} | max|div Jsol|={np.abs(divJsol).max():.2e}")
    print(f"  FD   |J|max={Jfmag.max():.4e} | |J|int={Jfmag[m_int].mean():.3e} |J|blk={Jfmag[m_blk].mean():.3e} ratio={Jfmag[m_int].mean()/max(Jfmag[m_blk].mean(),1e-30):.1f}")
    # Also check max|J_fd - J_spec|!
    Jdiff = np.hypot(Jfx - Jx, Jfy - Jy)
    print(f"  |J_FD - J_SPEC|max = {Jdiff.max():.4e} (FD truncation error at dx=0.5!)")

print("\n=== Part 2: 1D flat interface discretization error (FD vs Spectral at dx=1.0, 0.5, 0.25) ===")
for lam, nu, zeta in [(0.0, 0.0, -2.0), (0.0, 0.0, -3.0), (2.0, 0.0, -2.0), (2.0, 0.0, 0.0)]:
    info = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1, p2, mu0 = info['p1'], info['p2'], info['mu0']
    print(f"\n--- (lam={lam}, nu={nu}, zeta={zeta}): exact p1={p1:.5f}, p2={p2:.5f}, mu0={mu0:.5f}, sigD={info['sigma_D']:.5f} ---")
    for dx in [1.0, 0.5, 0.25]:
        L = 64.0
        N = int(L / dx)
        x = (np.arange(N) - N/2) * dx
        # Two kinks (periodic) at -L/4 and +L/4
        dist = np.abs(x) - L/4.0
        phi0 = radial_flat_kink(np.abs(x), L/4.0, p1, p2, lam, nu, zeta, is_bubble=False)
        # Relax using FD Euler (dt=0.005 for dx<=0.5, 0.01 for dx=1.0)
        sim_fd = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, method='fd')
        # 1D slice embedded as (N, 4)
        phi_fd = np.repeat(phi0[:, None], 4, axis=1)
        sim_fd1 = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, method='fd')
        # Quick 1D FD relax
        inv2dx = 0.5 / dx
        invdx2 = 1.0 / (dx*dx)
        dt_fd = 0.005 if dx >= 0.5 else 0.0005
        p1d = phi0.copy()
        nsteps = min(60000, int(100.0 / dt_fd))
        ok = True
        for _ in range(nsteps):
            px = (np.roll(p1d, -1) - np.roll(p1d, 1)) * inv2dx
            lap = (np.roll(p1d, -1) + np.roll(p1d, 1) - 2.0*p1d) * invdx2
            mu = -p1d + p1d**3 - lap + lam * px*px
            mux = (np.roll(mu, -1) - np.roll(mu, 1)) * inv2dx
            J = -mux + zeta * lap * px
            divJ = (np.roll(J, -1) - np.roll(J, 1)) * inv2dx
            p1d = p1d - dt_fd * divJ
            if not np.all(np.isfinite(p1d)) or np.max(np.abs(p1d)) > 5:
                ok = False; break
        if ok:
            px = (np.roll(p1d, -1) - np.roll(p1d, 1)) * inv2dx
            lap = (np.roll(p1d, -1) + np.roll(p1d, 1) - 2.0*p1d) * invdx2
            mu = -p1d + p1d**3 - lap + lam * px*px
            mux = (np.roll(mu, -1) - np.roll(mu, 1)) * inv2dx
            J = -mux + zeta * lap * px
            print(f"  FD   dx={dx:.2f}: p1={p1d.min():.5f} (err={p1d.min()-p1:+.5f}) p2={p1d.max():.5f} (err={p1d.max()-p2:+.5f}) |J|max={np.abs(J).max():.3e}")
        else:
            print(f"  FD   dx={dx:.2f}: UNSTABLE (dt={dt_fd})")

        # Spectral relax (1D)
        k = 2.0 * np.pi * np.fft.rfftfreq(N, d=dx)
        k2, k4 = k**2, k**4
        kcut = (2.0/3.0)*(np.pi/dx)
        mf = (k < kcut).astype(float)
        dt_sp = 0.05
        c = -(2.5*k2 + k4)
        p1s = phi0.copy()
        ph = np.fft.rfft(p1s) * mf
        for _ in range(int(100.0 / dt_sp)):
            gx = np.fft.irfft(1j*k*ph, n=N)
            lap = np.fft.irfft(-k2*ph, n=N)
            muh = np.fft.rfft(-p1s + p1s**3 + lam*gx*gx) * mf + k2*ph
            rhsh = -k2*muh - 1j*k*(np.fft.rfft(zeta*lap*gx)*mf)
            rhsh[0] = 0.0
            ph = ((ph + dt_sp*(rhsh - c*ph)) / (1.0 - dt_sp*c)) * mf
            p1s = np.fft.irfft(ph, n=N)
        gx = np.fft.irfft(1j*k*ph, n=N)
        lap = np.fft.irfft(-k2*ph, n=N)
        muh = np.fft.rfft(-p1s + p1s**3 + lam*gx*gx) * mf + k2*ph
        Jsp = np.fft.irfft(-1j*k*muh + np.fft.rfft(zeta*lap*gx)*mf, n=N)
        print(f"  SPEC dx={dx:.2f}: p1={p1s.min():.5f} (err={p1s.min()-p1:+.5f}) p2={p1s.max():.5f} (err={p1s.max()-p2:+.5f}) |J|max={np.abs(Jsp).max():.3e}")
