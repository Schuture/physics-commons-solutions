"""
Controlled 2D periodic two-droplet size (R) and grid-spacing (dx) convergence study
for PC-011849, plus exact sharp-interface 2D Laplace reference via Method of Fundamental
Solutions (MFS) and 1D spectral grid-phase binodal sensitivity test.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 two_drop_convergence.py --part all
  (or --part ref / --part A / --part B, then --merge to combine JSON results)
"""
import os, sys, time, json, argparse
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.fft import rfft2
from amb2d_solver import AMB2D
from sharp_interface import compute_tensions
from radial_ostwald_v3 import flat_kink_exact


def G_per_2d(dx, dy, L=6.0):
    """Exact doubly-periodic 2D Green's function on [0, L)^2 with lap(G) = -delta + 1/L^2."""
    dx = (dx + 0.5 * L) % L - 0.5 * L
    dy = (dy + 0.5 * L) % L - 0.5 * L
    z = np.pi * (dx + 1j * dy) / L
    q = np.exp(-np.pi)
    th = np.zeros_like(z, dtype=np.complex128)
    for n in range(10):
        th += ((-1) ** n) * (q ** ((n + 0.5) ** 2)) * np.sin((2 * n + 1) * z)
    th *= 2.0
    return -np.log(np.abs(th)) / (2.0 * np.pi) + (dy ** 2) / (2.0 * L * L)


def exact_two_drop_laplace_mfs(R1=1.0, R2=1.5, L=6.0, M=48):
    """
    Solve lap(u) = 0 outside two disks (centers (-L/4,0), (+L/4,0), radii R1, R2)
    on periodic [0, L)^2 with Dirichlet BC u=1/R1 on disk 1, u=1/R2 on disk 2.
    Returns exact dimensionless Ostwald constant C_geom = -R1_dot * R1^2 * dphi^2 / (M*sigma_ne)
    and background chemical potential c0 (in units of sigma_ne/(dphi*R1)).
    """
    ang = np.linspace(0.0, 2.0 * np.pi, M, endpoint=False)
    bx = np.concatenate([-0.25 * L + R1 * np.cos(ang), 0.25 * L + R2 * np.cos(ang)])
    by = np.concatenate([R1 * np.sin(ang), R2 * np.sin(ang)])
    sx = np.concatenate([-0.25 * L + 0.5 * R1 * np.cos(ang), 0.25 * L + 0.5 * R2 * np.cos(ang)])
    sy = np.concatenate([0.5 * R1 * np.sin(ang), 0.5 * R2 * np.sin(ang)])
    Gmat = G_per_2d(bx[:, None] - sx[None, :], by[:, None] - sy[None, :], L)
    n_s = 2 * M
    A = np.zeros((n_s + 1, n_s + 1))
    A[:n_s, :n_s] = Gmat
    A[:n_s, n_s] = 1.0
    A[n_s, :n_s] = 1.0
    rhs = np.zeros(n_s + 1)
    rhs[:M] = 1.0 / R1
    rhs[M:2 * M] = 1.0 / R2
    sol = np.linalg.lstsq(A, rhs, rcond=None)[0]
    q = sol[:n_s]
    c0 = float(sol[n_s])
    # Verify on midpoint angles
    ang_chk = ang + np.pi / M
    cx1 = -0.25 * L + R1 * np.cos(ang_chk); cy1 = R1 * np.sin(ang_chk)
    cx2 = 0.25 * L + R2 * np.cos(ang_chk); cy2 = R2 * np.sin(ang_chk)
    u1 = c0 + G_per_2d(cx1[:, None] - sx[None, :], cy1[:, None] - sy[None, :], L) @ q
    u2 = c0 + G_per_2d(cx2[:, None] - sx[None, :], cy2[:, None] - sy[None, :], L) @ q
    bc_res = float(max(np.max(np.abs(u1 - 1.0 / R1)), np.max(np.abs(u2 - 1.0 / R2))))
    Q1 = float(np.sum(q[:M]))
    C_geom = Q1 * R1 / (2.0 * np.pi)
    return dict(M=M, R1=R1, R2=R2, L=L, C_geom=C_geom, c0=c0, bc_res=bc_res)


def test_1d_spectral_phase_sensitivity():
    """Quantify 1D 2/3-dealiased spectral flat-interface binodal error & sub-grid phase shift."""
    results = {}
    regimes = [
        ("MB_passive", 0.0, 0.0, 0.0),
        ("AMB_l2", 2.0, 0.0, 0.0),
        ("AMB+_l0_z-2", 0.0, 0.0, -2.0),
        ("AMB+_l2_z-2", 2.0, 0.0, -2.0),
        ("AMB+_BM_l-1_z1", -1.0, 0.5, 1.0),
    ]
    for name, lam, nu, zeta in regimes:
        inf = compute_tensions(lam=lam, nu=nu, zeta=zeta)
        p1, p2 = inf['p1'], inf['p2']
        results[name] = {}
        for dx in [1.0, 0.5, 0.25]:
            L = 64.0
            N = int(round(L / dx))
            x = (np.arange(N) - N / 2) * dx
            k = 2.0 * np.pi * np.fft.rfftfreq(N, d=dx)
            k2, k4 = k ** 2, k ** 4
            mf = (k < (2.0 / 3.0) * (np.pi / dx)).astype(float)
            dt = 0.05
            c = -(3.0 * k2 + (1.0 + 0.8 * abs(nu)) * k4)
            dp1_list, dp2_list = [], []
            for sh in [0.0, 0.25 * dx, 0.5 * dx]:
                phi = flat_kink_exact(np.abs(x - sh), L / 4.0, p1, p2, lam, nu, zeta, is_bubble=False)
                ph = np.fft.rfft(phi) * mf
                phi = np.fft.irfft(ph, n=N)
                for _ in range(3000):
                    gx = np.fft.irfft(1j * k * ph, n=N)
                    lap = np.fft.irfft(-k2 * ph, n=N)
                    muh = np.fft.rfft(-phi + phi * phi * phi + lam * gx * gx) * mf + k2 * ph
                    if nu != 0.0:
                        muh -= 0.5 * nu * k2 * (np.fft.rfft(phi * phi) * mf)
                    rhsh = -k2 * muh
                    if zeta != 0.0:
                        rhsh -= 1j * k * (np.fft.rfft(zeta * lap * gx) * mf)
                    rhsh[0] = 0.0
                    ph = ((ph + dt * (rhsh - c * ph)) / (1.0 - dt * c)) * mf
                    phi = np.fft.irfft(ph, n=N)
                dp1_list.append(float(phi[0] - p1))
                dp2_list.append(float(phi[N // 2] - p2))
            results[name][f"dx_{dx}"] = {
                "dp1_shifts": dp1_list,
                "dp2_shifts": dp2_list,
                "dp1_max_abs": float(max(abs(v) for v in dp1_list)),
                "dp1_phase_span": float(max(dp1_list) - min(dp1_list)),
            }
    return results


def run_two_drop_point(R, lam, nu, zeta, is_bub=False, dx=0.5, dt=0.5,
                       rel_fac=2.0, meas_fac=1.0, ratio_R=1.5, box_fac=6.0, c0_mfs=0.76853312):
    """
    Run self-similar 2D periodic two-droplet ripening (R1=R, R2=1.5R, L=6R) with pre-shifted
    interior Laplace density and exact MFS mean background supersaturation.
    Measures:
      - exact mass-transfer rate dM1/dt in left half-box x < 0 (split into first/second half
        of measurement window to verify quasi-static steady state),
      - geometric droplet radius R_geom = sqrt(A1/pi),
      - instantaneous spectral midplane flux across x=0 and x=-L/2,
      - Helmholtz decomposition J_sol vs J_pot.
    """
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
    r1 = np.hypot(dx1, Y)
    r2 = np.hypot(dx2, Y)
    R1_0, R2_0 = float(R), ratio_R * float(R)

    w1 = (flat_kink_exact(r1, R1_0, p1, p2, lam, nu, zeta, is_bubble=is_bub) - p_out) / (p_in - p_out)
    w2 = (flat_kink_exact(r2, R2_0, p1, p2, lam, nu, zeta, is_bubble=is_bub) - p_out) / (p_in - p_out)
    sgn = -1.0 if is_bub else 1.0
    di1 = sgn * sig_in / (R1_0 * dphi * D_in)
    di2 = sgn * sig_in / (R2_0 * dphi * D_in)
    phi = p_out + w1 * (p_in - p_out + di1) + w2 * (p_in - p_out + di2)
    d_bar = c0_mfs * sgn * sig_th / (dphi * D_out * R1_0)
    phi += (1.0 - np.clip(w1 + w2, 0.0, 1.0)) * d_bar

    sim = AMB2D(N, dx, lam=lam, nu=nu, zeta=zeta, dealias=True, a_stab=3.0)
    sim.setup_etd(dt)
    ph = rfft2(phi, workers=1)

    tau_diff = (R ** 2) / D_out
    tau_life = (dphi ** 2 * R ** 3) / max(abs(sig_th), 1e-4)
    t_rel = min(rel_fac * tau_diff, 0.08 * tau_life)
    t_meas = min(meas_fac * tau_diff, 0.06 * tau_life)
    nsteps = int(round((t_rel + t_meas) / dt))
    s_rel = int(round(t_rel / dt))
    samp = max(1, (nsteps - s_rel) // 12)
    left = X < 0
    pmid = 0.5 * (p1 + p2)

    ts, M1s, A1s = [], [], []
    t0 = time.perf_counter()
    for step in range(1, nsteps + 1):
        phi, ph = sim.step_spec(phi, ph)
        if not np.all(np.isfinite(phi)) or np.max(np.abs(phi)) > 6.0:
            raise RuntimeError(f"Unstable at R={R}, dx={dx}, dt={dt}, step={step}")
        if step >= s_rel and ((step - s_rel) % samp == 0 or step == nsteps):
            M1 = float(np.sum((p_out - phi if is_bub else phi - p_out)[left])) * dx * dx / dphi
            A1 = float(np.sum(((phi < pmid) if is_bub else (phi > pmid)) & left)) * dx * dx
            ts.append(step * dt)
            M1s.append(M1)
            A1s.append(A1)
    wall = time.perf_counter() - t0

    ts = np.array(ts); M1s = np.array(M1s); A1s = np.array(A1s)
    dMdt, _ = np.polyfit(ts, M1s, 1)
    mid = len(ts) // 2
    dMdt_1, _ = np.polyfit(ts[:mid + 1], M1s[:mid + 1], 1)
    dMdt_2, _ = np.polyfit(ts[mid:], M1s[mid:], 1)
    R_geom = float(np.sqrt(np.mean(A1s) / np.pi))
    R_mass = float(np.sqrt(np.mean(M1s) / np.pi))
    # Geometric droplet 2 radius as well
    right = ~left
    A2_end = float(np.sum(((phi < pmid) if is_bub else (phi > pmid)) & right)) * dx * dx
    R2_geom = float(np.sqrt(A2_end / np.pi))

    # Instantaneous midplane flux at end
    Jx, Jy, Jpx, Jpy, Jsx, Jsy, _, _ = sim.current_helmholtz_spec(phi)
    Jx_0 = 0.5 * (Jx[N // 2, :] + Jx[N // 2 - 1, :])
    Jx_L = 0.5 * (Jx[0, :] + Jx[-1, :])
    flux_out = sgn * float(np.sum(Jx_0 - Jx_L)) * dx / dphi

    rate_R2 = float((-dMdt / (2.0 * np.pi)) * R_geom)
    rate_R3 = float(rate_R2 * R_geom)
    norm_Rg = float(rate_R2 * (dphi ** 2) / sig_th)
    norm_w1 = float((-dMdt_1 / (2.0 * np.pi)) * R_geom * (dphi ** 2) / sig_th)
    norm_w2 = float((-dMdt_2 / (2.0 * np.pi)) * R_geom * (dphi ** 2) / sig_th)
    norm_fl = float((flux_out / (2.0 * np.pi)) * R_geom * (dphi ** 2) / sig_th)
    Jsm = float(np.hypot(Jsx, Jsy).max())
    Jpm = float(np.hypot(Jpx, Jpy).max())

    return dict(
        R=int(R), N=int(N), dx=float(dx), dt=float(dt),
        Rg=R_geom, R2g=R2_geom, Rm=R_mass,
        rate_R2=rate_R2, rate_R3=rate_R3,
        norm_Rg=norm_Rg, norm_w1=norm_w1, norm_w2=norm_w2, norm_fl=norm_fl,
        Jsol=Jsm, Jpot=Jpm, Jsol_over_Jpot=Jsm / max(Jpm, 1e-30),
        t_rel=float(t_rel), t_meas=float(t_meas), tau_diff=float(tau_diff),
        wall_s=float(wall),
    )


def run_part(part):
    out = {}
    if part in ("ref", "all"):
        print("=== Exact MFS 2D periodic Laplace reference ===", flush=True)
        mfs = [exact_two_drop_laplace_mfs(M=m) for m in [16, 24, 32, 48]]
        for r in mfs:
            print(f"  M={r['M']:2d}: C_geom={r['C_geom']:.8f} c0={r['c0']:.8f} bc_res={r['bc_res']:.2e}", flush=True)
        out["mfs_exact"] = mfs
        print("\n=== 1D spectral grid-phase binodal sensitivity ===", flush=True)
        ph = test_1d_spectral_phase_sensitivity()
        for k, v in ph.items():
            print(f"  {k:16s}: dx=1.0 max|dp1|={v['dx_1.0']['dp1_max_abs']:.2e} (span {v['dx_1.0']['dp1_phase_span']:.2e}) | "
                  f"dx=0.5 max|dp1|={v['dx_0.5']['dp1_max_abs']:.2e} (span {v['dx_0.5']['dp1_phase_span']:.2e})", flush=True)
        out["phase_1d"] = ph

    if part in ("A", "all"):
        print("\n=== Part A: AMB+ (lam=0, zeta=-2) size & grid convergence ===", flush=True)
        runs_A = []
        specs = [
            # Coarse dx=1.0 showing non-convergent aliasing/pinning drift
            (16, 1.0, 0.4, 2.5, 1.5),
            (24, 1.0, 0.4, 2.5, 1.5),
            (32, 1.0, 0.4, 2.5, 1.5),
            (48, 1.0, 0.4, 2.5, 1.5),
            # Resolved dx=0.5 size scan R=16, 24, 32, 48
            (16, 0.5, 0.5, 2.5, 1.5),
            (24, 0.5, 0.5, 2.5, 1.5),
            (32, 0.5, 0.5, 2.0, 1.0),
            (48, 0.5, 0.6, 2.0, 1.0),
            # Fine dx=0.25 check at R=16
            (16, 0.25, 0.25, 2.5, 1.5),
        ]
        for R, dx, dt, rf, mf in specs:
            r = run_two_drop_point(R, 0.0, 0.0, -2.0, is_bub=False, dx=dx, dt=dt, rel_fac=rf, meas_fac=mf)
            r["regime"] = "AMB+_l0_z-2"
            runs_A.append(r)
            print(f"  [l=0,z=-2] R={R:2d} dx={dx:.2f} (N={r['N']:3d}): Rg={r['Rg']:5.2f} -dR*R^2={r['rate_R2']:.5f} "
                  f"-dR*R^3={r['rate_R3']:.4f} norm={r['norm_Rg']:.4f} (w1={r['norm_w1']:.4f},w2={r['norm_w2']:.4f},fl={r['norm_fl']:.4f}) "
                  f"Jsol/Jpot={r['Jsol_over_Jpot']:.2f} ({r['wall_s']:.1f}s)", flush=True)
        out["part_A"] = runs_A

    if part in ("B", "all"):
        print("\n=== Part B: Other 4 regimes at resolved dx=0.5 ===", flush=True)
        runs_B = []
        specs_B = [
            ("MB_passive",     0.0, 0.0,  0.0, False, [(16, 0.5, 0.5, 2.5, 1.5), (24, 0.5, 0.5, 2.5, 1.5), (32, 0.5, 0.5, 2.5, 1.5), (48, 0.5, 0.5, 2.0, 1.0), (16, 0.25, 0.25, 2.5, 1.5)]),
            ("AMB_l2",         2.0, 0.0,  0.0, False, [(24, 0.5, 0.5, 2.0, 1.0), (32, 0.5, 0.5, 2.0, 1.0), (40, 0.5, 0.6, 2.0, 1.0)]),
            ("AMB+_l2_z-2",    2.0, 0.0, -2.0, False, [(20, 0.5, 0.5, 2.0, 1.0), (24, 0.5, 0.5, 2.0, 1.0), (32, 0.5, 0.6, 2.0, 1.0)]),
            ("AMB+_BM_l-1_z1",-1.0, 0.5,  1.0, True,  [(16, 0.5, 0.5, 2.0, 1.0), (24, 0.5, 0.5, 2.0, 1.0), (32, 0.5, 0.5, 2.0, 1.0)]),
        ]
        for reg, lam, nu, zeta, is_bub, pts in specs_B:
            print(f"\n--- {reg} ---", flush=True)
            for R, dx, dt, rf, mf in pts:
                r = run_two_drop_point(R, lam, nu, zeta, is_bub=is_bub, dx=dx, dt=dt, rel_fac=rf, meas_fac=mf)
                r["regime"] = reg
                runs_B.append(r)
                print(f"  [{reg:14s}] R={R:2d} dx={dx:.2f} (N={r['N']:3d}): Rg={r['Rg']:5.2f} -dR*R^2={r['rate_R2']:.5f} "
                      f"-dR*R^3={r['rate_R3']:.4f} norm={r['norm_Rg']:.4f} (w1={r['norm_w1']:.4f},w2={r['norm_w2']:.4f},fl={r['norm_fl']:.4f}) "
                      f"Jsol/Jpot={r['Jsol_over_Jpot']:.2f} ({r['wall_s']:.1f}s)", flush=True)
        out["part_B"] = runs_B

    if part in ("L8", "all"):
        print("\n=== Part L8: Wider non-touching box L=8R (dx=0.5, gap=1.5R) ===", flush=True)
        mfs8 = exact_two_drop_laplace_mfs(R1=1.0, R2=1.5, L=8.0, M=48)
        print(f"  Exact MFS (L=8): C_geom={mfs8['C_geom']:.8f} c0={mfs8['c0']:.8f} bc_res={mfs8['bc_res']:.2e}", flush=True)
        out["mfs_exact_L8"] = mfs8
        runs_L8 = []
        specs_L8 = [
            ("MB_passive",  0.0, 0.0,  0.0, False, [(16, 0.5, 0.5, 2.0, 1.0), (24, 0.5, 0.5, 2.0, 1.0)]),
            ("AMB+_l0_z-2", 0.0, 0.0, -2.0, False, [(16, 0.5, 0.5, 2.0, 1.0), (24, 0.5, 0.6, 2.0, 1.0)]),
            ("AMB+_l2_z-2", 2.0, 0.0, -2.0, False, [(16, 0.5, 0.5, 2.0, 1.0), (24, 0.5, 0.6, 1.8, 0.8)]),
        ]
        for reg, lam, nu, zeta, is_bub, pts in specs_L8:
            for R, dx, dt, rf, mf in pts:
                r = run_two_drop_point(R, lam, nu, zeta, is_bub=is_bub, dx=dx, dt=dt,
                                       rel_fac=rf, meas_fac=mf, ratio_R=1.5, box_fac=8.0,
                                       c0_mfs=mfs8['c0'])
                r["regime"] = reg
                r["box_fac"] = 8.0
                runs_L8.append(r)
                print(f"  [L=8R {reg:11s}] R={R:2d} dx={dx:.2f} (N={r['N']:3d}): Rg={r['Rg']:5.2f} -dR*R^2={r['rate_R2']:.5f} "
                      f"-dR*R^3={r['rate_R3']:.4f} norm={r['norm_Rg']:.4f} (w1={r['norm_w1']:.4f},w2={r['norm_w2']:.4f},fl={r['norm_fl']:.4f}) ({r['wall_s']:.1f}s)", flush=True)
        out["part_L8"] = runs_L8
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["ref", "A", "B", "L8", "all"], default="all")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    res = run_part(args.part)
    default_name = "two_drop_convergence.json" if args.part == "all" else f"two_drop_conv_{args.part}.json"
    out_path = args.out or os.path.join(HERE, default_name)
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved {out_path}", flush=True)
