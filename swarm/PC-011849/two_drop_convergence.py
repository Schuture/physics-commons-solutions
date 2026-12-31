"""
Controlled 2D periodic two-droplet size (R) and grid-spacing (dx) convergence study
for PC-011849, using clean droplet-2-excluding measurements in both:
  - Non-touching periodic box L = 8R (gap = 1.5R, exact MFS C_geom = 0.23108415), and
  - Narrow-gap periodic box L = 6R (gap = 0.5R, exact MFS C_geom = 0.43099697)
    measured in the mid-gap strip x in [-2.75R, -0.25R] excluding droplet 2
    (alongside x < 0 to quantify the boundary-contact artifact when R2 = 1.5R touches x = 0).

Also computes exact sharp-interface 2D Laplace references via Method of Fundamental
Solutions (MFS) and 1D spectral grid-phase binodal sensitivity tests.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 two_drop_convergence.py --part all
  (or --part ref / L8_core / L8_other / L6_core / L6_other, then --part merge)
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
    return dict(M=M, R1=float(R1), R2=float(R2), L=float(L), C_geom=C_geom, c0=c0, bc_res=bc_res)


def solve_mfs_vapor_field(X, Y, R1, R2, L, M=48):
    """Evaluate exact MFS harmonic field u(X,Y) outside the two disks (clipped safely inside)."""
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
    C_geom = float(np.sum(q[:M])) * R1 / (2.0 * np.pi)
    u = np.full(X.shape, c0, dtype=np.float64)
    for k in range(n_s):
        dx_k = (X - sx[k] + 0.5 * L) % L - 0.5 * L
        dy_k = (Y - sy[k] + 0.5 * L) % L - 0.5 * L
        ok = (dx_k * dx_k + dy_k * dy_k) > 1e-12
        u[ok] += q[k] * G_per_2d(dx_k[ok], dy_k[ok], L)
    return np.clip(u, 1.0 / R2, 1.0 / R1), C_geom, c0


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


def _find_axis_radius(arr, coords, center, L, pmid, is_bub, side=1):
    rel = (coords - center + 0.5 * L) % L - 0.5 * L
    idx = np.where((rel > 0) & (rel < 0.45 * L))[0] if side > 0 else np.where((rel < 0) & (rel > -0.45 * L))[0]
    idx = idx[np.argsort(np.abs(rel[idx]))]
    vals = (pmid - arr[idx]) if is_bub else (arr[idx] - pmid)
    cross = np.where(vals <= 0)[0]
    if len(cross) == 0 or cross[0] == 0:
        return float("nan")
    k = int(cross[0])
    r0, r1 = abs(rel[idx[k - 1]]), abs(rel[idx[k]])
    v0, v1 = vals[k - 1], vals[k]
    return float(r0 + (r1 - r0) * v0 / (v0 - v1))


def run_two_drop_point(R, lam, nu, zeta, is_bub=False, dx=0.5, dt=0.5,
                       rel_fac=1.5, meas_fac=0.8, ratio_R=1.5, box_fac=8.0,
                       use_mfs_init=True):
    """
    Run self-similar 2D periodic two-droplet ripening (R1=R at (-L/4,0), R2=1.5R at (+L/4,0),
    L=box_fac*R) with pre-shifted interior Laplace density and exact MFS harmonic vapor field.
    Primary clean measurement excludes droplet 2 via the exact mid-gap strip:
      x in [-L/2 + 0.25*R, -0.25*R]
    (which equals [-2.75R, -0.25R] for L=6R and [-3.75R, -0.25R] for L=8R),
    cross-checked by the spectral boundary flux across the same mid-gap planes,
    measurement-window halves (w1, w2), and half-box x < 0 (to expose boundary contact in L=6R).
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

    u_mfs, C_nom, c0_mfs = solve_mfs_vapor_field(X, Y, R1_0, R2_0, L, M=48)
    w1 = (flat_kink_exact(r1, R1_0, p1, p2, lam, nu, zeta, is_bubble=is_bub) - p_out) / (p_in - p_out)
    w2 = (flat_kink_exact(r2, R2_0, p1, p2, lam, nu, zeta, is_bubble=is_bub) - p_out) / (p_in - p_out)
    sgn = -1.0 if is_bub else 1.0
    di1 = sgn * sig_in / (R1_0 * dphi * D_in)
    di2 = sgn * sig_in / (R2_0 * dphi * D_in)
    phi = p_out + w1 * (p_in - p_out + di1) + w2 * (p_in - p_out + di2)
    if use_mfs_init:
        d_vap = sgn * u_mfs * sig_th / (dphi * D_out)
    else:
        d_vap = sgn * c0_mfs * sig_th / (dphi * D_out)
    phi += (1.0 - np.clip(w1 + w2, 0.0, 1.0)) * d_vap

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

    # Exact mid-gap strip excluding droplet 2: x in [-L/2 + (R2-R1)/2, -(R2-R1)/2]
    x_win_hi = -0.5 * (ratio_R - 1.0) * R1_0
    x_win_lo = -0.5 * L + 0.5 * (ratio_R - 1.0) * R1_0
    m_win = (X >= x_win_lo) & (X <= x_win_hi)
    m_left = X < 0
    pmid = 0.5 * (p1 + p2)

    ts, M_win, M_left, A1s, A2s = [], [], [], [], []
    t0 = time.perf_counter()
    for step in range(1, nsteps + 1):
        phi, ph = sim.step_spec(phi, ph)
        if not np.all(np.isfinite(phi)) or np.max(np.abs(phi)) > 6.0:
            raise RuntimeError(f"Unstable at R={R}, dx={dx}, dt={dt}, step={step}")
        if step >= s_rel and ((step - s_rel) % samp == 0 or step == nsteps):
            excess = (p_out - phi) if is_bub else (phi - p_out)
            in_drop = (phi < pmid) if is_bub else (phi > pmid)
            ts.append(step * dt)
            M_win.append(float(np.sum(excess[m_win])) * dx * dx / dphi)
            M_left.append(float(np.sum(excess[m_left])) * dx * dx / dphi)
            A1s.append(float(np.sum(in_drop & m_win)) * dx * dx)
            A2s.append(float(np.sum(in_drop & (~m_win))) * dx * dx)
    wall = time.perf_counter() - t0

    ts = np.array(ts)
    M_win = np.array(M_win); M_left = np.array(M_left)
    A1s = np.array(A1s); A2s = np.array(A2s)
    dMwin_dt, _ = np.polyfit(ts, M_win, 1)
    mid = len(ts) // 2
    dMwin_1, _ = np.polyfit(ts[:mid + 1], M_win[:mid + 1], 1)
    dMwin_2, _ = np.polyfit(ts[mid:], M_win[mid:], 1)
    dMleft_dt, _ = np.polyfit(ts, M_left, 1)

    R_geom = float(np.sqrt(np.mean(A1s) / np.pi))
    R2_geom = float(np.sqrt(np.mean(A2s) / np.pi))
    R_mass = float(np.sqrt(max(np.mean(M_win), 0.0) / np.pi))
    mfs_act = exact_two_drop_laplace_mfs(R1=R_geom, R2=R2_geom, L=L, M=48)

    # Instantaneous spectral flux across mid-gap planes (and across x=0, -L/2)
    Jx, Jy, Jpx, Jpy, Jsx, Jsy, _, _ = sim.current_helmholtz_spec(phi)
    i_hi = int(np.argmin(np.abs(x - x_win_hi)))
    i_lo = int(np.argmin(np.abs(x - x_win_lo)))
    fl_win = sgn * float(np.sum(Jx[i_hi, :] - Jx[i_lo, :])) * dx / dphi
    Jx_0 = 0.5 * (Jx[N // 2, :] + Jx[N // 2 - 1, :])
    Jx_L = 0.5 * (Jx[0, :] + Jx[-1, :])
    fl_left = sgn * float(np.sum(Jx_0 - Jx_L)) * dx / dphi

    # Shape & x=0 contact diagnostics
    iy0 = N // 2
    ix1 = int(np.argmin(np.abs(x - (-0.25 * L))))
    ix2 = int(np.argmin(np.abs(x - (+0.25 * L))))
    R1_x = _find_axis_radius(phi[:, iy0], x, -0.25 * L, L, pmid, is_bub, +1)
    R1_y = _find_axis_radius(phi[ix1, :], x, 0.0, L, pmid, is_bub, +1)
    R2_x = _find_axis_radius(phi[:, iy0], x, +0.25 * L, L, pmid, is_bub, +1)
    R2_y = _find_axis_radius(phi[ix2, :], x, 0.0, L, pmid, is_bub, +1)
    phi_x0 = float(phi[N // 2, iy0])

    rate_R2 = float((-dMwin_dt / (2.0 * np.pi)) * R_geom)
    rate_R3 = float(rate_R2 * R_geom)
    norm_win = float(rate_R2 * (dphi ** 2) / sig_th)
    norm_w1 = float((-dMwin_1 / (2.0 * np.pi)) * R_geom * (dphi ** 2) / sig_th)
    norm_w2 = float((-dMwin_2 / (2.0 * np.pi)) * R_geom * (dphi ** 2) / sig_th)
    norm_fl_win = float((fl_win / (2.0 * np.pi)) * R_geom * (dphi ** 2) / sig_th)
    norm_left = float((-dMleft_dt / (2.0 * np.pi)) * R_geom * (dphi ** 2) / sig_th)
    norm_fl_left = float((fl_left / (2.0 * np.pi)) * R_geom * (dphi ** 2) / sig_th)
    Jsm = float(np.hypot(Jsx, Jsy).max())
    Jpm = float(np.hypot(Jpx, Jpy).max())

    return dict(
        R=int(R), N=int(N), box_fac=float(box_fac), dx=float(dx), dt=float(dt),
        Rg=R_geom, R2g=R2_geom, Rm=R_mass,
        C_nom=float(C_nom), C_act=float(mfs_act['C_geom']),
        rate_R2=rate_R2, rate_R3=rate_R3,
        norm_win=norm_win, norm_w1=norm_w1, norm_w2=norm_w2, norm_fl_win=norm_fl_win,
        norm_left=norm_left, norm_fl_left=norm_fl_left,
        rel_err_nom=float(norm_win / C_nom - 1.0),
        rel_err_act=float(norm_win / mfs_act['C_geom'] - 1.0),
        R1_x=R1_x, R1_y=R1_y, R2_x=R2_x, R2_y=R2_y, phi_x0=phi_x0,
        Jsol=Jsm, Jpot=Jpm, Jsol_over_Jpot=Jsm / max(Jpm, 1e-30),
        t_rel=float(t_rel), t_meas=float(t_meas), tau_diff=float(tau_diff),
        wall_s=float(wall),
    )


def _run_spec_list(specs, box_fac, label_prefix, out_path=None, part_key=None):
    rows = []
    for reg, lam, nu, zeta, is_bub, pts in specs:
        print(f"\n--- [{label_prefix}] {reg} ---", flush=True)
        for R, dx, dt, rf, mf in pts:
            r = run_two_drop_point(R, lam, nu, zeta, is_bub=is_bub, dx=dx, dt=dt,
                                   rel_fac=rf, meas_fac=mf, box_fac=box_fac, use_mfs_init=True)
            r["regime"] = reg
            rows.append(r)
            print(
                f"  [{label_prefix} {reg:14s}] R={R:2d} dx={dx:.2f} dt={dt:.2f} (N={r['N']:4d}): "
                f"Rg={r['Rg']:5.2f} -dR*R^2={r['rate_R2']:.5f} -dR*R^3={r['rate_R3']:.4f} "
                f"norm_win={r['norm_win']:.5f} ({r['rel_err_nom']*100:+5.2f}% vs {r['C_nom']:.5f}, "
                f"w1={r['norm_w1']:.5f},w2={r['norm_w2']:.5f},fl={r['norm_fl_win']:.5f}) "
                f"left={r['norm_left']:.5f} phi0={r['phi_x0']:+.3f} ({r['wall_s']:.1f}s)",
                flush=True,
            )
            if out_path and part_key:
                with open(out_path, "w") as f:
                    json.dump({part_key: rows}, f, indent=2)
    return rows


def fit_inv_R_extrapolations(all_data):
    """Compute linear 1/R extrapolations norm_win(R) = C_inf + c1/R for each (box_fac, regime)."""
    summary = {}
    for key in ("L8_core", "L8_other", "L6_core", "L6_other"):
        for r in all_data.get(key, []):
            if abs(r["dx"] - 0.5) > 1e-9:
                continue
            tag = f"L{int(round(r['box_fac']))}R_{r['regime']}"
            summary.setdefault(tag, []).append(r)
    out = {}
    for tag, rows in sorted(summary.items()):
        # Deduplicate by R keeping largest rel_fac (or first standard run)
        by_R = {}
        for r in rows:
            R = r["R"]
            if R not in by_R or r["t_rel"] > by_R[R]["t_rel"]:
                by_R[R] = r
        Rs = sorted(by_R.keys())
        vals = np.array([by_R[R]["norm_win"] for R in Rs])
        C_nom = by_R[Rs[0]]["C_nom"]
        entry = {
            "C_nom": C_nom,
            "Rs": Rs,
            "norm_win": [float(v) for v in vals],
            "rel_err_pct": [float((v / C_nom - 1.0) * 100.0) for v in vals],
        }
        # Fit on R >= 24 if >= 3 points, else all points
        sel = [i for i, R in enumerate(Rs) if R >= 24]
        if len(sel) < 2:
            sel = list(range(len(Rs)))
        x_inv = 1.0 / np.array([Rs[i] for i in sel], dtype=float)
        y_sel = vals[sel]
        c1, c_inf = np.polyfit(x_inv, y_sel, 1)
        entry["fit_Rs"] = [Rs[i] for i in sel]
        entry["C_inf_linear_invR"] = float(c_inf)
        entry["c1_invR"] = float(c1)
        entry["C_inf_rel_err_pct"] = float((c_inf / C_nom - 1.0) * 100.0)
        if len(sel) >= 3:
            c2_q, c1_q, c0_q = np.polyfit(x_inv, y_sel, 2)
            entry["C_inf_quad_invR"] = float(c0_q)
            entry["c1_quad_invR"] = float(c1_q)
            entry["c2_quad_invR"] = float(c2_q)
            entry["C_inf_quad_rel_err_pct"] = float((c0_q / C_nom - 1.0) * 100.0)
        # Also last-two-point Richardson extrapolation (exact elimination of O(1/R))
        if len(Rs) >= 2:
            R_a, R_b = float(Rs[-2]), float(Rs[-1])
            v_a, v_b = float(vals[-2]), float(vals[-1])
            c_rich = (R_b * v_b - R_a * v_a) / (R_b - R_a)
            entry["C_inf_last2_richardson"] = float(c_rich)
            entry["C_inf_last2_rel_err_pct"] = float((c_rich / C_nom - 1.0) * 100.0)
        out[tag] = entry
    return out


def run_part(part, out_path=None):
    out = {}
    if part in ("ref", "all"):
        print("=== Exact MFS 2D periodic Laplace references (L=6R and L=8R) ===", flush=True)
        mfs6 = [exact_two_drop_laplace_mfs(R1=1.0, R2=1.5, L=6.0, M=m) for m in [16, 24, 32, 48]]
        mfs8 = [exact_two_drop_laplace_mfs(R1=1.0, R2=1.5, L=8.0, M=m) for m in [16, 24, 32, 48]]
        for r in mfs6:
            print(f"  L=6 M={r['M']:2d}: C_geom={r['C_geom']:.8f} c0={r['c0']:.8f} bc_res={r['bc_res']:.2e}", flush=True)
        for r in mfs8:
            print(f"  L=8 M={r['M']:2d}: C_geom={r['C_geom']:.8f} c0={r['c0']:.8f} bc_res={r['bc_res']:.2e}", flush=True)
        out["mfs_exact_L6"] = mfs6
        out["mfs_exact_L8"] = mfs8
        print("\n=== 1D spectral grid-phase binodal sensitivity ===", flush=True)
        ph = test_1d_spectral_phase_sensitivity()
        for k, v in ph.items():
            print(f"  {k:16s}: dx=1.0 max|dp1|={v['dx_1.0']['dp1_max_abs']:.2e} (span {v['dx_1.0']['dp1_phase_span']:.2e}) | "
                  f"dx=0.5 max|dp1|={v['dx_0.5']['dp1_max_abs']:.2e} (span {v['dx_0.5']['dp1_phase_span']:.2e})", flush=True)
        out["phase_1d"] = ph

    if part in ("L8_core", "all"):
        print("\n=== Part L8_core: Non-touching L=8R (gap=1.5R) core regimes up to R=48 ===", flush=True)
        specs = [
            ("AMB+_l0_z-2", 0.0, 0.0, -2.0, False, [
                # Coarse dx=1.0 aliasing check in clean L=8R box
                (16, 1.0, 0.5, 1.5, 0.8),
                (24, 1.0, 0.5, 1.5, 0.8),
                (32, 1.0, 0.5, 1.5, 0.8),
                (48, 1.0, 0.5, 1.5, 0.8),
                # Resolved dx=0.5 extended size study R=16..48
                (16, 0.5, 0.5, 1.5, 0.8),
                (24, 0.5, 0.5, 1.5, 0.8),
                (32, 0.5, 0.8, 1.4, 0.6),
                (48, 0.5, 1.0, 1.2, 0.5),
                # Fine dx=0.25 check at R=16
                (16, 0.25, 0.25, 1.0, 0.5),
            ]),
            ("MB_passive",  0.0, 0.0,  0.0, False, [
                (16, 0.5, 0.5, 1.5, 0.8),
                (24, 0.5, 0.5, 1.5, 0.8),
                (32, 0.5, 0.5, 1.4, 0.6),
                (48, 0.5, 0.5, 1.2, 0.6),
                (16, 0.25, 0.25, 1.2, 0.6),
            ]),
            ("AMB+_l0_z-1", 0.0, 0.0, -1.0, False, [
                (16, 0.5, 0.5, 1.5, 0.8),
                (24, 0.5, 0.5, 1.5, 0.8),
                (32, 0.5, 0.8, 1.4, 0.6),
            ]),
        ]
        cp = out_path if part == "L8_core" else None
        out["L8_core"] = _run_spec_list(specs, box_fac=8.0, label_prefix="L8", out_path=cp, part_key="L8_core")

    if part in ("L8_other", "all"):
        print("\n=== Part L8_other: Non-touching L=8R (gap=1.5R) other regimes up to R=48 ===", flush=True)
        specs = [
            ("AMB_l2",          2.0, 0.0,  0.0, False, [
                (16, 0.5, 0.5, 1.2, 0.6),
                (24, 0.5, 0.8, 1.2, 0.6),
                (32, 0.5, 1.0, 1.1, 0.5),
                (48, 0.5, 1.25, 1.0, 0.5),
            ]),
            ("AMB+_BM_l-1_z1", -1.0, 0.5,  1.0, True, [
                (16, 0.5, 0.5, 1.2, 0.6),
                (24, 0.5, 0.8, 1.2, 0.6),
                (32, 0.5, 1.0, 1.1, 0.5),
                (48, 0.5, 1.25, 1.0, 0.5),
            ]),
            ("AMB+_l2_z-2",     2.0, 0.0, -2.0, False, [
                (16, 0.5, 0.5, 1.2, 0.6),
                (24, 0.5, 0.8, 1.1, 0.5),
                (32, 0.5, 1.25, 1.0, 0.5),
            ]),
        ]
        cp = out_path if part == "L8_other" else None
        out["L8_other"] = _run_spec_list(specs, box_fac=8.0, label_prefix="L8", out_path=cp, part_key="L8_other")

    if part in ("L6_core", "all"):
        print("\n=== Part L6_core: Narrow-gap L=6R clean window x in [-2.75R,-0.25R] (MB & AMB+ l=0,z=-2 up to R=64) ===", flush=True)
        specs = [
            ("MB_passive",  0.0, 0.0,  0.0, False, [
                (16, 0.5, 0.5, 1.2, 0.6),
                (24, 0.5, 0.5, 1.2, 0.6),
                (32, 0.5, 0.5, 1.2, 0.6),
                (48, 0.5, 0.5, 1.0, 0.6),
                (64, 0.5, 0.5, 1.0, 0.5),
            ]),
            ("AMB+_l0_z-2", 0.0, 0.0, -2.0, False, [
                (16, 0.5, 0.5, 1.2, 0.6),
                (24, 0.5, 0.5, 1.2, 0.6),
                (32, 0.5, 0.8, 1.2, 0.6),
                (48, 0.5, 0.8, 1.0, 0.6),
                (64, 0.5, 1.0, 1.0, 0.5),
                (16, 0.25, 0.25, 1.0, 0.5),
            ]),
        ]
        cp = out_path if part == "L6_core" else None
        out["L6_core"] = _run_spec_list(specs, box_fac=6.0, label_prefix="L6", out_path=cp, part_key="L6_core")

    if part in ("L6_other", "all"):
        print("\n=== Part L6_other: Narrow-gap L=6R clean window other regimes up to R=48 ===", flush=True)
        specs = [
            ("AMB_l2",          2.0, 0.0,  0.0, False, [
                (24, 0.5, 0.8, 1.1, 0.5),
                (32, 0.5, 1.0, 1.0, 0.5),
                (48, 0.5, 1.25, 0.9, 0.5),
            ]),
            ("AMB+_BM_l-1_z1", -1.0, 0.5,  1.0, True, [
                (16, 0.5, 0.5, 1.1, 0.5),
                (24, 0.5, 0.8, 1.1, 0.5),
                (32, 0.5, 1.0, 1.0, 0.5),
                (48, 0.5, 1.25, 0.9, 0.5),
            ]),
            ("AMB+_l2_z-2",     2.0, 0.0, -2.0, False, [
                (24, 0.5, 0.8, 1.0, 0.5),
                (32, 0.5, 1.25, 1.0, 0.5),
                (48, 0.5, 1.50, 0.9, 0.4),
            ]),
        ]
        cp = out_path if part == "L6_other" else None
        out["L6_other"] = _run_spec_list(specs, box_fac=6.0, label_prefix="L6", out_path=cp, part_key="L6_other")

    return out


def merge_parts():
    merged = {}
    for p in ("ref", "L8_core", "L8_other", "L6_core", "L6_other"):
        fp = os.path.join(HERE, f"two_drop_conv_{p}.json")
        if os.path.isfile(fp):
            with open(fp) as f:
                merged.update(json.load(f))
    merged["extrapolations_invR"] = fit_inv_R_extrapolations(merged)
    out_path = os.path.join(HERE, "two_drop_convergence.json")
    with open(out_path, "w") as f:
        json.dump(merged, f, indent=2)
    print(f"Merged -> {out_path}", flush=True)
    for tag, e in merged["extrapolations_invR"].items():
        pts = ", ".join(f"R={R}:{v:.5f}({p:+.2f}%)" for R, v, p in zip(e["Rs"], e["norm_win"], e["rel_err_pct"]))
        print(f"  {tag:20s} (C_nom={e['C_nom']:.5f}): {pts}")
        print(f"     -> 1/R fit ({e['fit_Rs']}): C_inf={e['C_inf_linear_invR']:.5f} ({e['C_inf_rel_err_pct']:+.2f}%), c1={e['c1_invR']:+.3f} | "
              f"last-2 Rich: {e.get('C_inf_last2_richardson', float('nan')):.5f} ({e.get('C_inf_last2_rel_err_pct', float('nan')):+.2f}%)")
    return merged


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["ref", "L8_core", "L8_other", "L6_core", "L6_other", "all", "merge"], default="all")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    if args.part == "merge":
        merge_parts()
    else:
        default_name = "two_drop_convergence.json" if args.part == "all" else f"two_drop_conv_{args.part}.json"
        out_path = args.out or os.path.join(HERE, default_name)
        res = run_part(args.part, out_path=out_path)
        if args.part == "all":
            res["extrapolations_invR"] = fit_inv_R_extrapolations(res)
        with open(out_path, "w") as f:
            json.dump(res, f, indent=2)
        print(f"\nSaved {out_path}", flush=True)
