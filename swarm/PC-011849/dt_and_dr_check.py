"""
1. Test ETD2RK time-step accuracy/stability (dt = 0.02, 0.1, 0.5, 1.0, 2.0) and
   spatial resolution (dx = 1.0 vs 0.5, dealiasing True/False) on 2D spinodal coarsening
   for MB, AMB (YMP & BM), and AMB+ (YMP & BM).
2. Also check 2-droplet self-similar ripening in FULL 2D (with nonzero J_sol loops!):
   R1 = R, R2 = 1.5*R in box L = 6*R, measuring d(R1)/dt * R1^2 (constant => t^(1/3))
   vs d(R1)/dt * R1^3 (constant => t^(1/4))!
3. Also verify exact dr -> 0 convergence of sigma_flux for AMB+ YMP (lam=0, xi=-3) at R=24!
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from scipy.fft import rfft2, irfft2
from amb2d_solver import AMB2D
from sharp_interface import compute_tensions
from radial_ostwald_v3 import run_radial_clean

print("=== 1. dr -> 0 check for AMB+ YMP (lam=0, xi=-3) at R=24, t_fac=4.0 ===")
cache = {}
for dr, dt in [(0.5, 0.1), (0.25, 0.1), (0.125, 0.05)]:
    res = run_radial_clean(24, 0.0, 0.0, -3.0, is_bub=False, dr=dr, t_fac=4.0, dt=dt, cache=cache)
    print(f"  dr={dr:.3f}: sig_flux={res['sig_flux']:+.5f} sig_Rdot={res['sig_Rdot']:+.5f} th={res['sig_th']:+.5f} flat={res['flat']:.2e}")

print("\n=== 1b. Fine-grid dr=0.125 isolated-droplet O(1/R) finite-interface excess (t_fac=2.0) ===")
for name, lam, nu, zeta in [("MB_passive", 0.0, 0.0, 0.0), ("AMB+_l0_z-1", 0.0, 0.0, -1.0), ("AMB+_l0_z-2", 0.0, 0.0, -2.0)]:
    print(f"--- {name} ---")
    for R in [16, 24, 32, 48]:
        r = run_radial_clean(R, lam, nu, zeta, dr=0.125, t_fac=2.0, dt=0.05, cache=cache)
        ex = r['sig_flux'] / r['sig_th'] - 1.0
        print(f"  R={R:2d} (Rc={r['Rc']:5.2f}): sig_flux/th={r['sig_flux']/r['sig_th']:.5f} (ex*R={ex*R:+.3f}) sig_Rdot/th={r['sig_Rdot']/r['sig_th']:.5f}")

print("\n=== 2. ETD2RK dt accuracy on 2D spinodal evolution (L=128, dx=1.0, t=0->400) ===")
def test_dt(name, lam, nu, zeta, dts, dx=1.0, L=128.0, t_end=400.0):
    N = int(round(L / dx))
    rng = np.random.default_rng(12345)
    # Build smooth IC shared across dx if needed; here same dx
    phi0 = rng.uniform(-0.05, 0.05, (N, N))
    # Pre-relax t=50 at dt=0.02 so we test late-time coarsening dt accuracy!
    sim0 = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, dealias=True, a_stab=2.5)
    sim0.setup_etd(0.02)
    ph0 = rfft2(phi0, workers=1)
    for _ in range(int(50.0 / 0.02)):
        phi0, ph0 = sim0.step_spec(phi0, ph0)
    # Now evolve t=50 -> t=450 at each dt
    print(f"\n--- {name} (N={N}, dx={dx}, L={L}) ---")
    ref = None
    for dt in dts:
        t0 = time.perf_counter()
        sim = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, dealias=True, a_stab=3.0)
        sim.setup_etd(dt)
        phi = phi0.copy(); ph = ph0.copy()
        ok = True
        nsteps = int(round(t_end / dt))
        for _ in range(nsteps):
            phi, ph = sim.step_spec(phi, ph)
            if not np.all(np.isfinite(phi)) or np.max(np.abs(phi)) > 5.0:
                ok = False; break
        elapsed = time.perf_counter() - t0
        if not ok:
            print(f"  dt={dt:5.2f}: UNSTABLE")
            continue
        d = sim.diagnostics(phi, ph)
        if ref is None:
            ref = (phi.copy(), d)
            print(f"  dt={dt:5.2f}: L_S={d['L_S']:.4f} L_C={d['L_C']:.4f} L_I={d['L_I']:.4f} p1={d['phi_m']:+.4f} p2={d['phi_p']:+.4f} (ref, {elapsed:.1f}s)")
        else:
            l2 = np.sqrt(np.mean((phi - ref[0])**2))
            rel_LS = (d['L_S'] - ref[1]['L_S']) / ref[1]['L_S']
            print(f"  dt={dt:5.2f}: L_S={d['L_S']:.4f} (d={rel_LS:+.2e}) L_C={d['L_C']:.4f} L_I={d['L_I']:.4f} p1={d['phi_m']:+.4f} p2={d['phi_p']:+.4f} phi_l2={l2:.2e} ({elapsed:.1f}s)")

for name, lam, nu, zeta in [
    ("MB",                 0.0, 0.0,  0.0),
    ("AMB  YMP l=2",       2.0, 0.0,  0.0),
    ("AMB+ YMP l=0,x=-2",  0.0, 0.0, -2.0),
    ("AMB+ YMP l=0,x=-3",  0.0, 0.0, -3.0),
    ("AMB+ YMP l=2,x=-2",  2.0, 0.0, -2.0),
    ("AMB  BM  l=2,nu=.5", 2.0, 0.5,  0.0),
    ("AMB+ BM  l=-1,z=1", -1.0, 0.5,  1.0),
]:
    test_dt(name, lam, nu, zeta, [0.05, 0.2, 0.5, 1.0, 2.0], dx=1.0, L=128.0, t_end=200.0)
