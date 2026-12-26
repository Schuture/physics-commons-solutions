"""
Full 2D periodic self-similar TWO-DROPLET Ostwald ripening test (with J_sol != 0!):
  Droplet 1: radius R1 = R at (-L/4, 0)
  Droplet 2: radius R2 = 1.5*R at (+L/4, 0)
  Box: L = 6*R (periodic, strictly self-similar geometry as R varies!)
Also tests pseudo-spectral spatial convergence (dx = 1.0 vs 0.5 vs 0.25) AND
measures:
  - d(R1)/dt * R1^2  (constant as R -> inf => bulk Ostwald t^(1/3)!)
  - d(R1)/dt * R1^3  (constant as R -> inf => surface diffusion t^(1/4)!)
  - |J_sol|_max and |J_pot|_max (testing circulating loop scaling with R!)
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from scipy.fft import rfft2, irfft2
from amb2d_solver import AMB2D
from sharp_interface import compute_tensions
from radial_ostwald_v3 import flat_kink_exact

def run_two_drop(R, lam, nu, zeta, is_bub=False, dx=1.0, dt=0.25, t_fac=1.0, ratio_R=1.5, box_fac=6.0):
    inf = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1, p2 = inf['p1'], inf['p2']
    dphi = p2 - p1
    p_out = p2 if is_bub else p1
    p_in = p1 if is_bub else p2
    sig_th = inf['sigma_B'] if is_bub else inf['sigma_D']

    L_target = box_fac * R
    N = int(round(L_target / dx / 8)) * 8
    L = N * dx
    x = (np.arange(N) - N / 2) * dx
    X, Y = np.meshgrid(x, x, indexing='ij')
    # Periodic distance to (-L/4, 0) and (+L/4, 0)
    dx1 = (X + 0.25 * L + 0.5 * L) % L - 0.5 * L
    dx2 = (X - 0.25 * L + 0.5 * L) % L - 0.5 * L
    r1 = np.hypot(dx1, Y)
    r2 = np.hypot(dx2, Y)
    R1_0 = R
    R2_0 = ratio_R * R
    # Build smooth superposition of two droplets
    phi1 = flat_kink_exact(r1, R1_0, p1, p2, lam, nu, zeta, is_bubble=is_bub)
    phi2 = flat_kink_exact(r2, R2_0, p1, p2, lam, nu, zeta, is_bubble=is_bub)
    phi = phi1 + phi2 - p_out

    sim = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, dealias=True, a_stab=3.0)
    sim.setup_etd(dt)
    ph = rfft2(phi, workers=1)

    pmid = 0.5 * (p1 + p2)
    left_mask = X < 0
    def drop1_radius(phi):
        # Integrate excess mass in left half x < 0: M1 = sum (phi - p_out) dx^2
        # Better: actual droplet area (phi > pmid if droplet, phi < pmid if bubble)
        if is_bub:
            m = (phi < pmid) & left_mask
            M1 = float(np.sum((p_out - phi)[left_mask])) * dx * dx / dphi
        else:
            m = (phi > pmid) & left_mask
            M1 = float(np.sum((phi - p_out)[left_mask])) * dx * dx / dphi
        A1 = float(np.sum(m)) * dx * dx
        return np.sqrt(A1 / np.pi), np.sqrt(max(M1, 0.0) / np.pi)

    # Relax bulk diffusion for t_rel = max(60, 0.8 * R^2), then measure dA1/dt over t_meas = max(60, t_fac * R^2)
    t_rel = max(80.0, 0.8 * R * R)
    # Wait: ensure droplet 1 doesn't vanish! Expected dR1 ~ -sig_th * t / (dphi^2 * R^2)
    tau_life = (dphi**2 * R**3) / max(abs(sig_th), 0.01)
    t_rel = min(t_rel, 0.08 * tau_life)
    t_meas = min(max(80.0, t_fac * R * R), 0.10 * tau_life)
    t_tot = t_rel + t_meas
    nsteps = int(round(t_tot / dt))
    s_rel = int(round(t_rel / dt))
    sample_every = max(1, (nsteps - s_rel) // 10)
    ts, RAs, RMs = [], [], []
    t0_wall = time.perf_counter()
    for step in range(1, nsteps + 1):
        phi, ph = sim.step_spec(phi, ph)
        if step >= s_rel and (step - s_rel) % sample_every == 0:
            RA, RM = drop1_radius(phi)
            ts.append(step * dt); RAs.append(RA); RMs.append(RM)
        if not np.all(np.isfinite(phi)) or np.max(np.abs(phi)) > 5.0:
            raise RuntimeError(f"Unstable at step {step}")
    elapsed = time.perf_counter() - t0_wall
    ts = np.array(ts); RAs = np.array(RAs); RMs = np.array(RMs)
    # Linear fit of R1(t) (using mass-based RM for sub-grid smoothness!)
    slope_M, _ = np.polyfit(ts, RMs, 1)
    slope_A, _ = np.polyfit(ts, RAs, 1)
    Rm = float(np.mean(RMs))
    # Also compute dA/dt / (2*pi*R)
    # Normalized rates:
    #   norm_13 = -dR1/dt * Rm^2 * dphi^2 / sig_th   (constant independent of R AND model if L~t^(1/3)!)
    #   rate_R2 = -dR1/dt * Rm^2
    #   rate_R3 = -dR1/dt * Rm^3
    Jx, Jy, Jpx, Jpy, Jsx, Jsy, _, _ = sim.current_helmholtz_spec(phi)
    Jsm = float(np.hypot(Jsx, Jsy).max())
    Jpm = float(np.hypot(Jpx, Jpy).max())
    return dict(R=R, N=N, dx=dx, Rm=Rm, dRdt_M=slope_M, dRdt_A=slope_A,
                rate_R2=-slope_M * Rm**2, rate_R3=-slope_M * Rm**3,
                norm_13=-slope_M * Rm**2 * (dphi**2) / sig_th,
                Jsol=Jsm, Jpot=Jpm, sec=elapsed, t_tot=t_tot)

if __name__ == "__main__":
    print("=== Part A: Spectral dx convergence (dx=1.0, 0.5, 0.25) at R=16 ===")
    for label, lam, nu, zeta, is_bub in [
        ("AMB+ YMP l=0,x=-2",  0.0, 0.0, -2.0, False),
        ("AMB+ YMP l=0,x=-3",  0.0, 0.0, -3.0, False),
        ("AMB  YMP l=2,x=0",   2.0, 0.0,  0.0, False),
    ]:
        print(f"\n--- {label} (R=16, box=6R=96) ---")
        for dx, dt in [(1.0, 0.25), (0.5, 0.25)]:
            res = run_two_drop(16, lam, nu, zeta, is_bub=is_bub, dx=dx, dt=dt, t_fac=1.0)
            print(f"  dx={dx:.2f} (N={res['N']:3d}): -dR/dt*R^2={res['rate_R2']:.5f} norm13={res['norm_13']:.4f} Jsol={res['Jsol']:.2e} Jpot={res['Jpot']:.2e} ({res['sec']:.1f}s)")

    print("\n=== Part B: Full 2D two-droplet scaling R = 12, 16, 24, 32, 48 (dx=1.0, spec) ===")
    for label, lam, nu, zeta, is_bub in [
        ("MB passive",          0.0, 0.0,  0.0, False),
        ("AMB  YMP l=2,x=0",    2.0, 0.0,  0.0, False),
        ("AMB+ YMP l=0,x=-2",   0.0, 0.0, -2.0, False),
        ("AMB+ YMP l=2,x=-2",   2.0, 0.0, -2.0, False),
        ("AMB+ BM  l=-1,z=1(B)",-1.0,0.5,  1.0, True),
    ]:
        print(f"\n--- {label} ---")
        for R in [12, 16, 24, 32, 48]:
            dt = 0.25 if R <= 32 else 0.4
            res = run_two_drop(R, lam, nu, zeta, is_bub=is_bub, dx=1.0, dt=dt, t_fac=1.2)
            print(f"  R={R:2d} (N={res['N']:3d}, Rm={res['Rm']:5.2f}): -dR/dt*R^2={res['rate_R2']:.5f}  -dR/dt*R^3={res['rate_R3']:.4f}  norm13={res['norm_13']:.4f}  Jsol={res['Jsol']:.2e}  Jpot={res['Jpot']:.2e} ({res['sec']:.1f}s)")
