"""
Full 2D pseudo-spectral tests on non-axisymmetric droplets (where J_sol != 0!):
1. Benchmark scipy.fft rfft2 speed at N=256, 512, 1024 (1 thread).
2. Test ETD2RK max stable/accurate dt on AMB+ (lam=2, xi=-2) and BM (lam=2, nu=0.5).
3. Measure m=2 elliptical droplet relaxation rate gamma_2(R) for R=12, 16, 24, 32, 48:
   - Bulk Ostwald ripening (t^(1/3)) predicts gamma_2 * R^3 = const * sigma_cw / dphi^2!
   - Surface diffusion / circulating loops (t^(1/4)) predicts gamma_2 * R^4 = const!
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from scipy.fft import rfft2, irfft2
from amb2d_solver import AMB2D
from sharp_interface import compute_tensions
from radial_ostwald_v3 import flat_kink_exact as flat_kink_init

print("=== Benchmark scipy.fft.rfft2 (workers=1) ===")
for N in [256, 512, 1024]:
    a = np.random.default_rng(0).standard_normal((N, N))
    t0 = time.perf_counter()
    for _ in range(10):
        b = rfft2(a, workers=1)
        c = irfft2(b, s=(N, N), workers=1)
    dt_pair = (time.perf_counter() - t0) / 10.0
    print(f"  N={N:4d}: rfft2+irfft2 = {dt_pair*1e3:.2f} ms (1000 ETD2 steps ~ {1000*3*dt_pair:.1f} s)")

print("\n=== Elliptical droplet m=2 relaxation rate gamma_2(R) ===")
# Note: in a periodic box L = 5*R, initialize r_ell = sqrt((x/(1+eps))^2 + (y*(1+eps))^2) with eps=0.15
# Track quadrupole moment Q(t) = int (x^2 - y^2) * (phi - p1) dx dy / int (phi - p1) dx dy
# For a small-amplitude ellipse r(theta) = R*(1 + a2*cos(2*theta)), Q ~ R^2 * a2.
# Wait: for m=2 mode on a circle in 2D bulk diffusion (Cates & Nardini / Bray / Mullins-Sekerka):
#   gamma_2 = 2*m*(m^2 - 1) * M * sigma_cw / (dphi^2 * R^3) = 12 * M * sigma_cw / (dphi^2 * R^3)  (for infinite domain!)
# Check factor! For flat capillary wave q, 1/tau(q) = 2 * M * sigma_cw * q^3 / dphi^2 (RoPP Eq. 27)!
# For a circle of radius R, m=2 corresponds to q ~ m/R, and factor 2*m*(m^2-1) / R^3 vs 2*m^3/R^3 = 16/R^3!
# Specifically, for a circle r=R(1+eps cos(m theta)), curvature perturbation is delta_kappa = (m^2-1)*eps/R * cos(m theta).
# Both interior (r^m) and exterior (r^{-m}) harmonic fields have |d_r mu| = (m/R) * |delta mu| each, so total flux jump is
#   2 * (m/R) * (sigma_ne_eff / dphi) * (m^2 - 1) * eps / R = 2*m*(m^2-1) * (sigma_cw / dphi) * eps / R^2!
# Dividing by dphi * R gives d(eps)/dt = - [2*m*(m^2-1) * sigma_cw / (dphi^2 * R^3)] * eps!
# For m=2: 2 * 2 * 3 = 12!!  Wait: check finite periodic box correction! On a finite box L = 5R it's close to 12 (slightly higher ~12-13).
# Let's check ratio gamma_2 * R^3 * dphi^2 / (12 * sigma_cw) across R = 12, 16, 24, 32, 48!

def run_quadrupole(R, lam, nu, zeta, dx=0.5, dt=0.1, box_ratio=5.0, eps0=0.12):
    info = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1, p2 = info['p1'], info['p2']
    dphi = p2 - p1
    sig_cw = info['sigma_cw']
    # Make N even multiple of 16 close to box_ratio*R/dx
    L_target = box_ratio * R
    N = int(round(L_target / dx / 8)) * 8
    L = N * dx
    x = (np.arange(N) - N / 2) * dx
    X, Y = np.meshgrid(x, x, indexing='ij')
    r_ell = np.sqrt((X / (1.0 + eps0))**2 + (Y * (1.0 + eps0))**2)
    phi = flat_kink_init(r_ell, R, p1, p2, lam, nu, zeta, is_bubble=False)

    sim = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, method='spec', dealias=True, a_stab=2.5)
    sim.setup_etd(dt)
    ph = rfft2(phi, workers=1)

    # First relax interface & quasi-static field for t_rel = 10 + 0.02 * R^2, then measure decay over delta_t
    # Predicted decay time tau = dphi^2 * R^3 / (12 * sig_cw)
    tau_pred = (dphi**2 * R**3) / (12.0 * max(abs(sig_cw), 0.1))
    t_rel = max(20.0, min(0.05 * tau_pred, 80.0))
    t_meas = min(0.35 * tau_pred, 1200.0)
    t_tot = t_rel + t_meas
    nsteps = int(round(t_tot / dt))
    sample_every = max(1, nsteps // 20)
    r2_diff = X*X - Y*Y

    ts, qs = [], []
    jsol_ratios = []
    for step in range(1, nsteps + 1):
        phi, ph = sim.step_spec(phi, ph)
        t = step * dt
        if step % sample_every == 0 and t >= t_rel:
            w = phi - p1
            Q = float(np.sum(r2_diff * w) / np.sum(w))
            # Convert Q = (a^2 - b^2)/4 ~ eps * R^2 to eps_Q = Q / R^2
            ts.append(t)
            qs.append(Q / (R * R))
        if not np.all(np.isfinite(phi)) or np.max(np.abs(phi)) > 5.0:
            raise RuntimeError(f"Unstable at t={t}, dt={dt}")

    ts = np.array(ts); qs = np.array(qs)
    # Fit log(Q) = a - gamma2 * t
    slope, _ = np.polyfit(ts, np.log(np.maximum(qs, 1e-15)), 1)
    gamma2 = -slope
    # Also measure final Jsol vs Jpot!
    Jx, Jy, Jpx, Jpy, Jsx, Jsy, curlJ, _ = sim.current_helmholtz_spec(phi)
    Jsm = float(np.hypot(Jsx, Jsy).max())
    Jpm = float(np.hypot(Jpx, Jpy).max())
    # Exact R_eff from area
    A = float(np.sum(phi > 0.5*(p1+p2))) * dx * dx
    Reff = np.sqrt(A / np.pi)
    sig_cw_eff = gamma2 * (dphi**2) * (Reff**3) / 12.0
    return dict(R=R, N=N, Reff=Reff, gamma2=gamma2, sig_cw_eff=sig_cw_eff,
                sig_cw_th=sig_cw, ratio=sig_cw_eff / sig_cw, g2_R4=gamma2 * Reff**4,
                Jsol_max=Jsm, Jpot_max=Jpm, eps_end=qs[-1])

for label, lam, nu, zeta, dt_base in [
    ("MB passive",          0.0, 0.0,  0.0, 0.25),
    ("AMB  YMP l=2,x=0",    2.0, 0.0,  0.0, 0.15),
    ("AMB+ YMP l=0,x=-2",   0.0, 0.0, -2.0, 0.10),
    ("AMB+ YMP l=2,x=-2",   2.0, 0.0, -2.0, 0.10),
    ("AMB+ YMP l=0,x=-3",   0.0, 0.0, -3.0, 0.08),
]:
    print(f"\n--- {label} ---")
    for R in [12, 16, 24, 32]:
        dx = 0.5 if (zeta != 0 or lam != 0) else 0.5
        try:
            res = run_quadrupole(R, lam, nu, zeta, dx=dx, dt=dt_base, box_ratio=5.0)
            print(f"  R={R:2d} (N={res['N']:3d}, Reff={res['Reff']:5.2f}): g2={res['gamma2']:.3e} | sig_cw_eff={res['sig_cw_eff']:.4f} (th={res['sig_cw_th']:.4f}, r={res['ratio']:.3f}) | g2*R^4={res['g2_R4']:.2f} | Jsol={res['Jsol_max']:.2e} Jpot={res['Jpot_max']:.2e}")
        except Exception as e:
            print(f"  R={R:2d}: ERROR {e}")
