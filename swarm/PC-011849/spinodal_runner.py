"""
Clean, CLI-driven 2D spinodal coarsening runner for AMB / AMB+ / passive Model B
(including off-critical passive MB controls, FD comparison, and optional conserved noise D>0).

Uses 2/3-dealiased pseudo-spectral ETD2RK with piecewise adaptive dt:
  t in [0, 100]:      dt = 0.05
  t in [100, 1000]:   dt = 0.20
  t in [1000, 5000]:  dt = 0.50
  t > 5000:           dt = dt_late (default 0.50; validated vs 0.05!)
Saves log-spaced diagnostics CSV (L_S, L_k, L_C, L_Ch, L_I, phi_m, phi_p, A_pos, phi_mean)
and optional snapshots (.npz) at selected decades.
"""
import sys, os, time, json, argparse
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from scipy.fft import rfft2, irfft2
from amb2d_solver import AMB2D

def build_log_times(t_min, t_max, per_dec=15):
    pts = np.geomspace(t_min, t_max, int(np.ceil(np.log10(t_max / t_min) * per_dec)) + 1)
    return pts

def run_sim(args):
    os.makedirs(args.outdir, exist_ok=True)
    csv_path = os.path.join(args.outdir, f"{args.tag}.csv")
    meta_path = os.path.join(args.outdir, f"{args.tag}.json")
    snap_path = os.path.join(args.outdir, f"{args.tag}_snaps.npz")

    N = args.N
    dx = args.dx
    L = N * dx
    rng = np.random.default_rng(args.seed)
    phi = args.phi0 + rng.uniform(-args.amp, args.amp, (N, N))
    # Enforce exact mean phi0
    phi += args.phi0 - np.mean(phi)

    sim = AMB2D(N, dx, r=args.r, u=1.0, kappa=1.0, lam=args.lam, nu=args.nu, zeta=args.zeta,
                method=args.method, dealias=(not args.no_dealias), a_stab=args.a_stab)

    # Compute exact theoretical harden_mid if supplied, else 0.0
    harden_mid = args.harden_mid

    # Build piecewise schedule of (t_target, dt)
    if args.method == 'fd':
        sched = [(args.t_max, args.dt_fd)]
    else:
        dt_late = args.dt_late
        sched = [
            (min(100.0, args.t_max), min(0.05, dt_late)),
            (min(1000.0, args.t_max), min(0.20, dt_late)),
            (min(5000.0, args.t_max), min(0.50, dt_late)),
            (args.t_max, dt_late),
        ]
        # Remove duplicates / non-increasing
        clean = []
        tprev = 0.0
        for tt, dd in sched:
            if tt > tprev + 1e-12:
                clean.append((tt, dd))
                tprev = tt
        sched = clean

    sample_times = build_log_times(1.0, args.t_max, per_dec=args.per_dec)
    snap_targets = [1e2, 1e3, 1e4, 3e4, 1e5, 3e5, 1e6]
    snap_targets = [st for st in snap_targets if st <= args.t_max * 1.001]
    snaps = {}

    header = "t,L_S,L_k,L_C,L_Ch,L_I,phi_mean,phi_p,phi_m,A_pos,wall_s\n"
    fcsv = open(csv_path, 'w')
    fcsv.write(header)

    t0_wall = time.perf_counter()
    t = 0.0
    s_idx = 0
    snap_idx = 0
    ph = rfft2(phi, workers=1) if args.method == 'spec' else None

    # Noise RNG for conserved stochastic AMB (D > 0)
    # d_t phi = -div(J + sqrt(2*D) * Lambda)
    # In spectral space: hat(noise_rhs) = -i*(kx*hat(gx) + ky*hat(gy)) * sqrt(2*D / (dx^2 * dt))
    noise_D = args.noise_D

    def record(t_now, phi_now, ph_now):
        d = sim.diagnostics(phi_now, ph_now, harden_mid=harden_mid)
        ws = time.perf_counter() - t0_wall
        fcsv.write(f"{t_now:.6g},{d['L_S']:.8g},{d['L_k']:.8g},{d['L_C']:.8g},{d['L_Ch']:.8g},"
                   f"{d['L_I']:.8g},{d['phi_mean']:.10g},{d['phi_p']:.8g},{d['phi_m']:.8g},"
                   f"{d['A_pos']:.8g},{ws:.2f}\n")
        fcsv.flush()

    for t_end_seg, dt_seg in sched:
        if args.method == 'spec':
            sim.setup_etd(dt_seg)
        n_seg = int(round((t_end_seg - t) / dt_seg))
        for _ in range(n_seg):
            if args.method == 'spec':
                if noise_D > 0.0:
                    # Operator-split: deterministic ETD2RK step + conserved Gaussian noise kick
                    phi, ph = sim.step_spec(phi, ph)
                    sig = np.sqrt(2.0 * noise_D * dt_seg) / dx
                    nx_arr = rng.standard_normal((N, N))
                    ny_arr = rng.standard_normal((N, N))
                    nxh = rfft2(nx_arr, workers=1)
                    nyh = rfft2(ny_arr, workers=1)
                    kick_hat = -1j * (sim.kx * nxh + sim.ky * nyh) * sig
                    if sim.dealias:
                        kick_hat *= sim.mask_f
                    kick_hat[0, 0] = 0.0
                    # Apply mild exponential filter matching ETD step for stiff modes
                    ph = ph + kick_hat * np.sqrt(np.maximum(sim.E, 0.0))
                    phi = irfft2(ph, s=(N, N), workers=1)
                else:
                    phi, ph = sim.step_spec(phi, ph)
            else:
                phi = sim.step_fd_euler(phi, dt_seg)
                if noise_D > 0.0:
                    sig = np.sqrt(2.0 * noise_D * dt_seg) / dx
                    # Staggered face fluxes for exact conservation
                    nx_f = rng.standard_normal((N, N))
                    ny_f = rng.standard_normal((N, N))
                    divn = ((nx_f - np.roll(nx_f, 1, axis=0)) + (ny_f - np.roll(ny_f, 1, axis=1))) / dx
                    phi = phi - sig * divn
            t += dt_seg
            if not np.all(np.isfinite(phi)) or np.max(np.abs(phi)) > 8.0:
                fcsv.close()
                raise RuntimeError(f"Unstable in {args.tag} at t={t:.3f}, max|phi|={np.nanmax(np.abs(phi)):.2f}")
            while s_idx < len(sample_times) and t >= sample_times[s_idx] - 0.5 * dt_seg:
                ph_now = ph if ph is not None else rfft2(phi, workers=1)
                record(t, phi, ph_now)
                s_idx += 1
            while snap_idx < len(snap_targets) and t >= snap_targets[snap_idx] - 0.5 * dt_seg:
                key = f"t{int(round(snap_targets[snap_idx]))}"
                snaps[key] = phi.astype(np.float32)
                snap_idx += 1

    fcsv.close()
    if args.save_snaps and snaps:
        np.savez_compressed(snap_path, **snaps)
    meta = vars(args).copy()
    meta['L'] = L
    meta['wall_s'] = time.perf_counter() - t0_wall
    meta['final_t'] = t
    meta['final_mean'] = float(np.mean(phi))
    meta['mass_drift'] = float(np.mean(phi) - args.phi0)
    with open(meta_path, 'w') as fm:
        json.dump(meta, fm, indent=2)
    print(f"[DONE] {args.tag}: N={N} dx={dx} L={L} t={t:.1f} wall={meta['wall_s']:.1f}s mass_drift={meta['mass_drift']:.2e}", flush=True)

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument('--tag', required=True)
    p.add_argument('--outdir', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data'))
    p.add_argument('--N', type=int, default=256)
    p.add_argument('--dx', type=float, default=1.0)
    p.add_argument('--r', type=float, default=-1.0)
    p.add_argument('--lam', type=float, default=0.0)
    p.add_argument('--nu', type=float, default=0.0)
    p.add_argument('--zeta', type=float, default=0.0)
    p.add_argument('--phi0', type=float, default=0.0)
    p.add_argument('--amp', type=float, default=0.05)
    p.add_argument('--seed', type=int, default=1)
    p.add_argument('--t_max', type=float, default=1e5)
    p.add_argument('--dt_late', type=float, default=0.5)
    p.add_argument('--dt_fd', type=float, default=0.01)
    p.add_argument('--a_stab', type=float, default=3.0)
    p.add_argument('--method', choices=['spec', 'fd'], default='spec')
    p.add_argument('--no_dealias', action='store_true')
    p.add_argument('--noise_D', type=float, default=0.0)
    p.add_argument('--harden_mid', type=float, default=0.0)
    p.add_argument('--per_dec', type=int, default=15)
    p.add_argument('--save_snaps', action='store_true')
    args = p.parse_args()
    run_sim(args)
