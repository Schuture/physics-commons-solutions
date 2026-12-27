"""
Follow-up surgical 2D tests (all <= 6 min total on 1 core):
1. Why was two-droplet norm13 ~ 0.245 (AMB l=2, AMB+ l=2,x=-2, BM l=-1,z=1) and 0.189 (AMB+ l=0,x=-2)
   vs 0.333 (MB passive) in two_drop_scaling.py?
   Test with:
     (a) longer t_rel (4.0 * R^2 / f''(p_out)) + pre-shifted interior density delta_in!
     (b) dx = 1.0 vs dx = 0.5 at R=24 (no overlap!)
     (c) Check AMB+ l=0, x=-1 (R=16, 24, 32) too!
2. Clean quadrupole m=2 relaxation for AMB l=2, AMB+ l=2,x=-2, and MB with proper t_rel = 2*R^2 / f''(p_out)
   (fixing the t_rel=80 cap in bench_and_quad.py that lowered R=32 AMB l=2 from 0.344 to 0.254!).
3. Exact asymptotic analysis of lambda=0, nu=0, xi -> -inf (phi_1, phi_2, sigma_D, sigma_B, sigma_cw).
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from scipy.fft import rfft2
from amb2d_solver import AMB2D
from sharp_interface import compute_tensions
from radial_ostwald_v3 import flat_kink_exact

print("=== 1. Exact asymptotic scan for lambda=0, nu=0, xi = 0 .. -6 ===")
for xi in [0.0, -1.0, -2.0, -3.0, -4.0, -5.0, -6.0]:
    inf = compute_tensions(lam=0.0, nu=0.0, zeta=xi)
    ratio_BD = inf['sigma_B'] / inf['sigma_D']
    exp_check = np.exp(abs(xi) * inf['dphi'])
    print(f"  xi={xi:4.1f}: p1={inf['p1']:+.4f} p2={inf['p2']:+.4f} f''(p1)={inf['fpp1']:.4f} A_min={inf['A_minor']:.3f} | "
          f"sigD={inf['sigma_D']:.3e} sigB={inf['sigma_B']:.4f} sigCW={inf['sigma_cw']:.4f} | "
          f"sigB/sigD={ratio_BD:.2e} exp(|xi|*dphi)={exp_check:.2e} rel_err={abs(ratio_BD/exp_check - 1):.2e}")

def run_two_drop_clean(R, lam, nu, zeta, is_bub=False, dx=1.0, dt=0.4, ratio_R=1.5, box_fac=6.0, rel_fac=2.5, meas_fac=2.0):
    inf = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1, p2 = inf['p1'], inf['p2']
    dphi = p2 - p1
    p_out = p2 if is_bub else p1
    p_in = p1 if is_bub else p2
    sig_th = inf['sigma_B'] if is_bub else inf['sigma_D']
    sig_in = inf['sigma_D'] if is_bub else inf['sigma_B']
    D_out = inf['fpp2'] if is_bub else inf['fpp1']
    D_in = inf['fpp1'] if is_bub else inf['fpp2']

    L = int(round(box_fac * R / dx / 8)) * 8 * dx
    N = int(round(L / dx))
    x = (np.arange(N) - N / 2) * dx
    X, Y = np.meshgrid(x, x, indexing='ij')
    dx1 = (X + 0.25 * L + 0.5 * L) % L - 0.5 * L
    dx2 = (X - 0.25 * L + 0.5 * L) % L - 0.5 * L
    r1 = np.hypot(dx1, Y); r2 = np.hypot(dx2, Y)
    R1_0, R2_0 = R, ratio_R * R
    w1 = (flat_kink_exact(r1, R1_0, p1, p2, lam, nu, zeta, is_bubble=is_bub) - p_out) / (p_in - p_out)
    w2 = (flat_kink_exact(r2, R2_0, p1, p2, lam, nu, zeta, is_bubble=is_bub) - p_out) / (p_in - p_out)
    sgn = -1.0 if is_bub else 1.0
    di1 = sgn * sig_in / (R1_0 * dphi * D_in)
    di2 = sgn * sig_in / (R2_0 * dphi * D_in)
    phi = p_out + w1 * (p_in - p_out + di1) + w2 * (p_in - p_out + di2)
    # Add mean supersaturation estimate delta_bar ~ 0.5*(delta_out(R1)+delta_out(R2))
    d_bar = 0.5 * sgn * sig_th / (dphi * D_out) * (1.0 / R1_0 + 1.0 / R2_0)
    phi += (1.0 - np.clip(w1 + w2, 0.0, 1.0)) * d_bar

    sim = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, dealias=True, a_stab=3.0)
    sim.setup_etd(dt)
    ph = rfft2(phi, workers=1)

    tau_diff = R * R / D_out
    tau_life = (dphi**2 * R**3) / max(abs(sig_th), 1e-3)
    t_rel = min(rel_fac * tau_diff, 0.08 * tau_life)
    t_meas = min(meas_fac * tau_diff, 0.08 * tau_life)
    nsteps = int(round((t_rel + t_meas) / dt))
    s_rel = int(round(t_rel / dt))
    sample_every = max(1, (nsteps - s_rel) // 10)
    left = X < 0
    ts, RMs = [], []
    t0 = time.perf_counter()
    for step in range(1, nsteps + 1):
        phi, ph = sim.step_spec(phi, ph)
        if step >= s_rel and (step - s_rel) % sample_every == 0:
            if is_bub:
                M1 = float(np.sum((p_out - phi)[left])) * dx * dx / dphi
            else:
                M1 = float(np.sum((phi - p_out)[left])) * dx * dx / dphi
            ts.append(step * dt); RMs.append(np.sqrt(max(M1, 0.0) / np.pi))
    sl, _ = np.polyfit(np.array(ts), np.array(RMs), 1)
    Rm = float(np.mean(RMs))
    norm13 = -sl * Rm**2 * (dphi**2) / sig_th
    _, _, Jpx, Jpy, Jsx, Jsy, _, _ = sim.current_helmholtz_spec(phi)
    return dict(R=R, dx=dx, Rm=Rm, rate_R2=-sl*Rm**2, norm13=norm13,
                Jsol=float(np.hypot(Jsx, Jsy).max()), Jpot=float(np.hypot(Jpx, Jpy).max()),
                t_rel=t_rel, t_meas=t_meas, sec=time.perf_counter()-t0)

print("\n=== 2. Two-droplet clean steady test (pre-shifted delta_in, t_rel=2.5 R^2/D_out) at R=24 ===")
for label, lam, nu, zeta, is_bub, dx, dt in [
    ("MB passive",          0.0, 0.0,  0.0, False, 1.0, 0.5),
    ("AMB  YMP l=2,x=0",    2.0, 0.0,  0.0, False, 1.0, 0.4),
    ("AMB  YMP l=2,x=0",    2.0, 0.0,  0.0, False, 0.5, 0.3),
    ("AMB+ YMP l=0,x=-1",   0.0, 0.0, -1.0, False, 1.0, 0.4),
    ("AMB+ YMP l=0,x=-2",   0.0, 0.0, -2.0, False, 1.0, 0.4),
    ("AMB+ YMP l=0,x=-2",   0.0, 0.0, -2.0, False, 0.5, 0.3),
    ("AMB+ YMP l=2,x=-2",   2.0, 0.0, -2.0, False, 1.0, 0.4),
    ("AMB+ BM  l=-1,z=1(B)",-1.0,0.5,  1.0, True,  1.0, 0.4),
]:
    r = run_two_drop_clean(24, lam, nu, zeta, is_bub=is_bub, dx=dx, dt=dt, rel_fac=2.5, meas_fac=2.0)
    print(f"  {label:21s} dx={dx:.1f} Rm={r['Rm']:5.2f} tr={r['t_rel']:5.0f}: -dR/dt*R^2={r['rate_R2']:.5f} norm13={r['norm13']:.4f} Jsol={r['Jsol']:.2e} Jpot={r['Jpot']:.2e} ({r['sec']:.1f}s)")

print("\n=== 3. Clean quadrupole relaxation (proper t_rel = 1.5*R^2/D_out) at R=24, 32 ===")
def run_quad_clean(R, lam, nu, zeta, dx=0.5, dt=0.25, box_ratio=5.0, eps0=0.12):
    inf = compute_tensions(lam=lam, nu=nu, zeta=zeta)
    p1, p2 = inf['p1'], inf['p2']
    dphi = p2 - p1; sig_cw = inf['sigma_cw']; D_out = inf['fpp1']
    N = int(round(box_ratio * R / dx / 8)) * 8
    L = N * dx
    x = (np.arange(N) - N / 2) * dx
    X, Y = np.meshgrid(x, x, indexing='ij')
    r_ell = np.sqrt((X / (1.0 + eps0))**2 + (Y * (1.0 + eps0))**2)
    phi = flat_kink_exact(r_ell, R, p1, p2, lam, nu, zeta, is_bubble=False)
    sim = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, dealias=True, a_stab=3.0)
    sim.setup_etd(dt)
    ph = rfft2(phi, workers=1)
    tau_pred = (dphi**2 * R**3) / (12.0 * abs(sig_cw))
    t_rel = min(1.5 * R**2 / D_out, 0.25 * tau_pred)
    t_meas = min(0.35 * tau_pred, 800.0)
    nsteps = int(round((t_rel + t_meas) / dt))
    s_rel = int(round(t_rel / dt))
    samp = max(1, (nsteps - s_rel) // 16)
    r2d = X*X - Y*Y
    ts, qs = [], []
    for step in range(1, nsteps + 1):
        phi, ph = sim.step_spec(phi, ph)
        if step >= s_rel and (step - s_rel) % samp == 0:
            w = phi - p1
            ts.append(step * dt); qs.append(float(np.sum(r2d * w) / np.sum(w)))
    sl, _ = np.polyfit(np.array(ts), np.log(np.maximum(qs, 1e-15)), 1)
    g2 = -sl
    A = float(np.sum(phi > 0.5*(p1+p2))) * dx * dx
    Reff = np.sqrt(A / np.pi)
    sig_eff = g2 * dphi**2 * Reff**3 / 12.0
    _, _, Jpx, Jpy, Jsx, Jsy, _, _ = sim.current_helmholtz_spec(phi)
    return dict(R=R, Reff=Reff, sig_eff=sig_eff, sig_th=sig_cw, r=sig_eff/sig_cw,
                Jsol=float(np.hypot(Jsx, Jsy).max()), Jpot=float(np.hypot(Jpx, Jpy).max()), t_rel=t_rel)

for label, lam, nu, zeta, dx, dt in [
    ("MB passive",       0.0, 0.0,  0.0, 0.5, 0.3),
    ("AMB YMP l=2,x=0",  2.0, 0.0,  0.0, 0.5, 0.25),
    ("AMB+ YMP l=2,x=-2",2.0, 0.0, -2.0, 0.5, 0.2),
]:
    for R in [16, 24]:
        q = run_quad_clean(R, lam, nu, zeta, dx=dx, dt=dt)
        print(f"  {label:18s} R={R:2d} (Reff={q['Reff']:5.2f}, tr={q['t_rel']:4.0f}): sig_cw_eff={q['sig_eff']:.4f} (th={q['sig_th']:.4f}, r={q['r']:.3f}) Jsol={q['Jsol']:.2e} Jpot={q['Jpot']:.2e}")
