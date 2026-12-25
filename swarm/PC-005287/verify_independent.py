#!/usr/bin/env python3
"""
Independent pure-NumPy implementation of the 2D tensorial EPM (zero code shared with C)
to cross-verify epm_tissue.c on L=16 across passive, bal_dipole, bal_reset_sra, bal_ext.
"""
import subprocess
import numpy as np


def build_P_numpy(L, mu=1.0):
    n = np.fft.fftfreq(L, d=1.0 / L)
    # match integer wrap [-L/2+1, ..., L/2]
    nx, ny = np.meshgrid(n, n, indexing="xy")
    nx = np.where(nx <= -L / 2, nx + L, nx)
    ny = np.where(ny <= -L / 2, ny + L, ny)
    qx = 2.0 * np.sin(np.pi * nx / L)
    qy = 2.0 * np.sin(np.pi * ny / L)
    q2 = qx ** 2 + qy ** 2
    P = np.zeros((3, 3, L, L))
    inorm = 1.0 / np.sqrt(1.0 + mu)
    nyq = (np.abs(nx - L / 2) < 1e-9) | (np.abs(ny - L / 2) < 1e-9)
    nz = q2 > 0
    vx = np.zeros((L, L))
    vy = np.zeros((L, L))
    vi = np.zeros((L, L))
    vx[nz] = np.where(nyq[nz], np.where(qy[nz] ** 2 >= qx[nz] ** 2, 1.0, -1.0),
                      (qy[nz] ** 2 - qx[nz] ** 2) / q2[nz]) * inorm
    vy[nz] = np.where(nyq[nz], 0.0, -2.0 * qx[nz] * qy[nz] / q2[nz]) * inorm
    vi[nz] = np.sqrt(mu) * inorm
    vs = [vx, vy, vi]
    for a in range(3):
        for b in range(3):
            P[a, b] = vs[a] * vs[b]
            if a == b:
                P[a, b][~nz] = 1.0
    P0 = np.array([P[a, a].mean() for a in range(3)])
    return P, P0


def apply_P_numpy(P, exx, exy, eii, mu=1.0):
    fx = np.fft.fft2(exx)
    fy = np.fft.fft2(exy)
    fi = np.fft.fft2(eii)
    ox = -(P[0, 0] * fx + P[0, 1] * fy + P[0, 2] * fi)
    oy = -(P[1, 0] * fx + P[1, 1] * fy + P[1, 2] * fi)
    oi = -(P[2, 0] * fx + P[2, 1] * fy + P[2, 2] * fi)
    dxx = np.fft.ifft2(ox).real
    dxy = np.fft.ifft2(oy).real
    dpi = -np.fft.ifft2(oi).real / np.sqrt(mu)
    return dxx, dxy, dpi


def run_numpy_epm(model, L=16, mu=1.0, gdot=1e-2, k=1e-2, dt=0.1,
                  d_div=1.0, d_iso=1.0, t_eq=500.0, t_meas=2000.0, seed=123):
    rng = np.random.default_rng(seed)
    P, P0 = build_P_numpy(L, mu)
    sxx = np.zeros((L, L))
    sxy = np.zeros((L, L))
    Pi = np.zeros((L, L))
    n_eq = int(round(t_eq / dt))
    n_meas = int(round(t_meas / dt))
    sm = np.sqrt(mu)
    Pi_c = 2.0

    sig_sum = gam_sum = dto_sum = dpl_sum = cov_sum = 0.0
    for step in range(n_eq + n_meas):
        sxy += gdot * dt
        if model == "bal_ext":
            Pi += (k * Pi_c / P0[2]) * dt
        exx = np.zeros((L, L))
        exy = np.zeros((L, L))
        eii = np.zeros((L, L))
        tx = ty = tp = np.zeros((L, L))
        if model != "passive":
            dm = rng.random((L, L)) < k * dt
            if dm.any():
                zeta = d_div * rng.random((L, L))
                phi = 2.0 * np.pi * rng.random((L, L))
                exx[dm] += zeta[dm] * np.cos(phi[dm]) / P0[0]
                exy[dm] += zeta[dm] * np.sin(phi[dm]) / P0[1]
                if model in ("bal_dipole", "bal_reset_sra"):
                    eii[dm] += sm * d_iso / P0[2]
            if model in ("bal_dipole", "bal_reset_sra"):
                am = rng.random((L, L)) < k * dt
                if am.any():
                    eii[am] -= sm * d_iso / P0[2]
                    if model == "bal_reset_sra":
                        exx[am] += sxx[am] / P0[0]
                        exy[am] += sxy[am] / P0[1]
            elif model == "bal_ext":
                am = (Pi >= Pi_c) & (rng.random((L, L)) < dt)
                if am.any():
                    eii[am] -= sm * Pi_c / P0[2]
            if exx.any() or exy.any() or eii.any():
                tx, ty, tp = apply_P_numpy(P, exx, exy, eii, mu)
                sxx += tx; sxy += ty; Pi += tp
        pm = (sxx ** 2 + sxy ** 2 >= 1.0) & (rng.random((L, L)) < dt)
        if pm.any():
            ex = np.zeros((L, L)); ey = np.zeros((L, L)); ei = np.zeros((L, L))
            ex[pm] = sxx[pm] / P0[0]
            ey[pm] = sxy[pm] / P0[1]
            px, py, pp = apply_P_numpy(P, ex, ey, ei, mu)
            sxx += px; sxy += py; Pi += pp
        else:
            py = np.zeros((L, L))
        if step >= n_eq:
            sig_sum += sxy.mean()
            gam_sum += pm.mean() / dt
            dto_sum += 0.5 * (ty ** 2).mean() / dt
            dpl_sum += 0.5 * (py ** 2).mean() / dt
            cov_sum += 0.5 * (ty * py).mean() / dt

    return dict(sigma=sig_sum / n_meas, Gamma=gam_sum / n_meas,
                D_to=dto_sum / n_meas, D_pl=dpl_sum / n_meas, C=cov_sum / n_meas)


if __name__ == "__main__":
    # 1. Cross-check P0 and single-event G against C --test
    L = 16
    P, P0 = build_P_numpy(L, 1.0)
    ex = np.zeros((L, L)); ey = np.zeros((L, L)); ei = np.zeros((L, L))
    ei[0, 0] = -1.0 / P0[2]
    dxx, dxy, dpi = apply_P_numpy(P, ex, ey, ei, 1.0)
    print(f"NumPy L={L} P0={np.round(P0, 5)} iso Pi(0)={dpi[0,0]:.5f} sum G_xy,iso^2={(dxy.ravel()[1:]**2).sum():.5f}")

    # 2. Cross-check full dynamics on L=16
    cases = [
        ("passive", 1e-2, 0.0),
        ("bal_dipole", 1e-3, 1e-2),
        ("bal_reset_sra", 1e-3, 1e-2),
        ("bal_ext", 1e-3, 1e-2),
    ]
    import sys, os
    bin_path = sys.argv[1] if len(sys.argv) > 1 else (
        "./epm_tissue" if os.path.exists("./epm_tissue") else "./work/PC-005287/epm_tissue"
    )
    print(f"{'model':14s} | {'sig_py':8s} {'sig_c':8s} | {'Gam_py':9s} {'Gam_c':9s} | {'Dto_py':9s} {'Dto_c':9s} | {'C_py':10s} {'C_c':10s}")
    for mod, gd, k in cases:
        py = run_numpy_epm(mod, L=16, gdot=gd, k=k, dt=0.1, t_eq=400, t_meas=2000, seed=7)
        cmd = [bin_path, "--model", mod, "--L", "16",
               "--gammadot", str(gd), "--k", str(k), "--dt", "0.1",
               "--t_eq", "400", "--t_meas", "2000", "--seed", "7"]
        out = subprocess.check_output(cmd, text=True)
        d = {tok.split("=")[0]: float(tok.split("=")[1])
             for tok in out.strip().splitlines()[-1].split()[1:] if "=" in tok}
        print(f"{mod:14s} | {py['sigma']:8.4f} {d['sigma']:8.4f} | {py['Gamma']:9.3e} {d['Gamma']:9.3e} | "
              f"{py['D_to']:9.3e} {d['D_to_xy']:9.3e} | {py['C']:+10.3e} {d['C_xy']:+10.3e}")
