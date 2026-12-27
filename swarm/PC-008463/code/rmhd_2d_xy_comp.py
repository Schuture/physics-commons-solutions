"""
Pillar 2A: 2.5D (x, y) Reconnection-Plane Nonlinear Compressible Isothermal
Visco-Resistive MHD Suite (exact div(B) = 0 pseudospectral IF-RK4).
Self-contained: writes outputs relative to the package data/ directory.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import time
import numpy as np
from scipy.fft import rfft2, irfft2

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")


def run_2d_xy_reconnection(Nx=192, Ny=96, Lx=2.0, Ly=1.0, a=0.032,
                           S_L=1.0e4, Pm=1.0, b_g=0.0, zeta=0.0,
                           beta_inf=2.0, eps_xpt=6e-3, eps_noise=1e-3,
                           t_end=5.0, cfl_rk4=1.6, seed=7, diag_every=25):
    t0 = time.time()
    L_half = 0.5 * Lx
    eta = L_half / S_L
    nu = Pm * eta
    nu_q = 0.5 * nu
    cs2 = 0.5 * beta_inf

    x = np.linspace(0.0, Lx, Nx, endpoint=False)
    y = np.linspace(-0.5 * Ly, 0.5 * Ly, Ny, endpoint=False)
    X, Y = np.meshgrid(x, y, indexing="ij")

    y1, y2 = -0.25 * Ly, 0.25 * Ly
    Bx0 = np.tanh((Y - y1) / a) - np.tanh((Y - y2) / a) - 1.0
    sech2_eff = np.maximum(1.0 - Bx0 * Bx0, 0.0)
    Bz0 = np.sqrt(b_g * b_g + (zeta * zeta) * sech2_eff)
    rho0 = 1.0 + ((1.0 - zeta * zeta) / beta_inf) * sech2_eff
    q0 = np.log(rho0)

    kx = 2.0 * np.pi * np.fft.fftfreq(Nx, d=Lx / Nx)
    ky = 2.0 * np.pi * np.fft.rfftfreq(Ny, d=Ly / Ny)
    KX, KY = np.meshgrid(kx, ky, indexing="ij")
    K2 = KX**2 + KY**2
    ik_x = 1j * KX
    ik_y = 1j * KY

    kx_cut = (2.0 / 3.0) * (np.pi * Nx / Lx)
    ky_cut = (2.0 / 3.0) * (np.pi * Ny / Ly)
    dealias = ((np.abs(KX) < kx_cut) & (np.abs(KY) < ky_cut)).astype(np.float64)

    Bx0_h = rfft2(Bx0, workers=1)
    Az0_h = np.zeros_like(Bx0_h)
    ky_nz = np.abs(KY) > 0
    Az0_h[ky_nz] = (-1j / KY[ky_nz]) * Bx0_h[ky_nz]
    Az0 = irfft2(Az0_h, s=(Nx, Ny), workers=1)

    rng = np.random.default_rng(seed)
    env1 = np.exp(-((Y - y1) / (2.0 * a))**2)
    env2 = np.exp(-((Y - y2) / (2.0 * a))**2)
    dAz = eps_xpt * (np.cos(2.0 * np.pi * X / Lx) * env1 - np.cos(2.0 * np.pi * X / Lx) * env2)
    for mx in range(2, 8):
        ph1 = rng.uniform(0, 2 * np.pi)
        ph2 = rng.uniform(0, 2 * np.pi)
        dAz += (eps_noise / mx) * (np.cos(2.0 * np.pi * mx * X / Lx + ph1) * env1
                                   + np.cos(2.0 * np.pi * mx * X / Lx + ph2) * env2)
    Az0 = Az0 + dAz

    q_h = rfft2(q0, workers=1) * dealias
    vx_h = np.zeros_like(q_h)
    vy_h = np.zeros_like(q_h)
    vz_h = np.zeros_like(q_h)
    Az_h = rfft2(Az0, workers=1) * dealias
    Bz_h = rfft2(Bz0, workers=1) * dealias

    dx = Lx / Nx
    dy = Ly / Ny
    kx_max_d = (2.0 / 3.0) * np.pi / dx
    ky_max_d = (2.0 / 3.0) * np.pi / dy
    k_max_d = np.hypot(kx_max_d, ky_max_d)
    iy1 = int(np.argmin(np.abs(y - y1)))
    iy2 = int(np.argmin(np.abs(y - y2)))

    def rhs_func(qh, vxh, vyh, vzh, Azh, Bzh):
        q = irfft2(qh, s=(Nx, Ny), workers=1)
        rho = np.exp(np.clip(q, -8.0, 8.0))
        inv_rho = 1.0 / rho

        vx = irfft2(vxh, s=(Nx, Ny), workers=1)
        vy = irfft2(vyh, s=(Nx, Ny), workers=1)
        vz = irfft2(vzh, s=(Nx, Ny), workers=1)
        Bz = irfft2(Bzh, s=(Nx, Ny), workers=1)

        dqx = irfft2(ik_x * qh, s=(Nx, Ny), workers=1)
        dqy = irfft2(ik_y * qh, s=(Nx, Ny), workers=1)
        dvxx = irfft2(ik_x * vxh, s=(Nx, Ny), workers=1)
        dvxy = irfft2(ik_y * vxh, s=(Nx, Ny), workers=1)
        dvyx = irfft2(ik_x * vyh, s=(Nx, Ny), workers=1)
        dvyy = irfft2(ik_y * vyh, s=(Nx, Ny), workers=1)
        dvzx = irfft2(ik_x * vzh, s=(Nx, Ny), workers=1)
        dvzy = irfft2(ik_y * vzh, s=(Nx, Ny), workers=1)

        Bx = irfft2(ik_y * Azh, s=(Nx, Ny), workers=1)
        By = irfft2(-ik_x * Azh, s=(Nx, Ny), workers=1)
        Jx = irfft2(ik_y * Bzh, s=(Nx, Ny), workers=1)
        Jy = irfft2(-ik_x * Bzh, s=(Nx, Ny), workers=1)
        Jz = irfft2(K2 * Azh, s=(Nx, Ny), workers=1)

        div_v = dvxx + dvyy
        rq = -(vx * dqx + vy * dqy + div_v)
        rvx = -(vx * dvxx + vy * dvxy) - cs2 * dqx + inv_rho * (Jy * Bz - Jz * By)
        rvy = -(vx * dvyx + vy * dvyy) - cs2 * dqy + inv_rho * (Jz * Bx - Jx * Bz)
        rvz = -(vx * dvzx + vy * dvzy) + inv_rho * (Jx * By - Jy * Bx)
        rAz = vx * By - vy * Bx

        rBz_h = (-ik_x * rfft2(vx * Bz - Bx * vz, workers=1)
                 - ik_y * rfft2(vy * Bz - By * vz, workers=1)) * dealias

        B2 = Bx * Bx + By * By + Bz * Bz
        c_fast = np.sqrt(cs2 + B2 * inv_rho)
        omega_max = float(np.max(np.abs(vx) * kx_max_d + np.abs(vy) * ky_max_d + c_fast * k_max_d))

        return (
            rfft2(rq, workers=1) * dealias,
            rfft2(rvx, workers=1) * dealias,
            rfft2(rvy, workers=1) * dealias,
            rfft2(rvz, workers=1) * dealias,
            rfft2(rAz, workers=1) * dealias,
            rBz_h,
            omega_max,
        )

    history = []

    def record(t_now):
        vx = irfft2(vx_h, s=(Nx, Ny), workers=1)
        vy = irfft2(vy_h, s=(Nx, Ny), workers=1)
        vz = irfft2(vz_h, s=(Nx, Ny), workers=1)
        Bx = irfft2(ik_y * Az_h, s=(Nx, Ny), workers=1)
        By = irfft2(-ik_x * Az_h, s=(Nx, Ny), workers=1)
        Jz = irfft2(K2 * Az_h, s=(Nx, Ny), workers=1)
        dvz_dy = irfft2(ik_y * vz_h, s=(Nx, Ny), workers=1)
        Bz = irfft2(Bz_h, s=(Nx, Ny), workers=1)

        c1 = np.cumsum(By[:, iy1]) * dx
        c2 = np.cumsum(By[:, iy2]) * dx
        phi1 = 0.5 * ((np.max(c1) - np.min(c1)) + (np.max(c2) - np.min(c2)))
        phi2 = 0.25 * (np.sum(np.abs(By[:, iy1])) + np.sum(np.abs(By[:, iy2]))) * dx

        ez_ind_1 = -(vx[:, iy1] * By[:, iy1] - vy[:, iy1] * Bx[:, iy1])
        ez_res_1 = eta * Jz[:, iy1]
        ez_ind_2 = -(vx[:, iy2] * By[:, iy2] - vy[:, iy2] * Bx[:, iy2])
        ez_res_2 = eta * Jz[:, iy2]
        Eres_mid = 0.5 * (float(-np.mean(ez_res_1)) + float(np.mean(ez_res_2)))
        Eind_mid = 0.5 * (float(-np.mean(ez_ind_1)) + float(np.mean(ez_ind_2)))
        Etot_mid = Eres_mid + Eind_mid

        ix_pk = int(np.argmax(-Jz[:, iy1]))
        Ez_xpt = float(-eta * Jz[ix_pk, iy1])

        mask_s = (np.abs(Y - y1) <= 3.5 * a) | (np.abs(Y - y2) <= 3.5 * a)
        vz_max = float(np.max(np.abs(vz[mask_s])))
        vz_rms = float(np.sqrt(np.mean(vz[mask_s]**2)))
        dvz_dy_max = float(np.max(np.abs(dvz_dy[mask_s])))
        vx_max = float(np.max(np.abs(vx[mask_s])))
        dBz_max = float(np.max(np.abs(Bz[mask_s] - b_g)))

        sub_y = np.abs(y - y1) <= 3.5 * a
        vz_sub = vz[:, sub_y]
        jump_per_x = np.max(vz_sub, axis=1) - np.min(vz_sub, axis=1)
        vz_shear_p95 = 0.5 * float(np.percentile(jump_per_x, 95))
        vz_shear_max = 0.5 * float(np.max(jump_per_x))

        history.append(dict(
            t=float(t_now), phi1=float(phi1), phi2=float(phi2),
            Eres_mid=Eres_mid, Eind_mid=Eind_mid, Etot_mid=Etot_mid, Ez_xpt=Ez_xpt,
            vz_max=vz_max, vz_rms=vz_rms,
            vz_shear_p95=vz_shear_p95, vz_shear_max=vz_shear_max,
            dvz_dy_max=dvz_dy_max, vx_max=vx_max, dBz_max=dBz_max,
        ))

    record(0.0)
    t = 0.0
    step = 0
    while t < t_end - 1e-12:
        k1 = rhs_func(q_h, vx_h, vy_h, vz_h, Az_h, Bz_h)
        dt = min(cfl_rk4 / max(k1[6], 1.0), 0.04, t_end - t)

        Eq_h = np.exp(-0.5 * nu_q * K2 * dt); Eq_f = Eq_h * Eq_h
        Ev_h = np.exp(-0.5 * nu * K2 * dt);   Ev_f = Ev_h * Ev_h
        Eb_h = np.exp(-0.5 * eta * K2 * dt);  Eb_f = Eb_h * Eb_h

        k2 = rhs_func(
            (q_h + 0.5 * dt * k1[0]) * Eq_h,
            (vx_h + 0.5 * dt * k1[1]) * Ev_h,
            (vy_h + 0.5 * dt * k1[2]) * Ev_h,
            (vz_h + 0.5 * dt * k1[3]) * Ev_h,
            (Az_h + 0.5 * dt * k1[4]) * Eb_h,
            (Bz_h + 0.5 * dt * k1[5]) * Eb_h,
        )
        k3 = rhs_func(
            q_h * Eq_h + 0.5 * dt * k2[0],
            vx_h * Ev_h + 0.5 * dt * k2[1],
            vy_h * Ev_h + 0.5 * dt * k2[2],
            vz_h * Ev_h + 0.5 * dt * k2[3],
            Az_h * Eb_h + 0.5 * dt * k2[4],
            Bz_h * Eb_h + 0.5 * dt * k2[5],
        )
        k4 = rhs_func(
            q_h * Eq_f + dt * k3[0] * Eq_h,
            vx_h * Ev_f + dt * k3[1] * Ev_h,
            vy_h * Ev_f + dt * k3[2] * Ev_h,
            vz_h * Ev_f + dt * k3[3] * Ev_h,
            Az_h * Eb_f + dt * k3[4] * Eb_h,
            Bz_h * Eb_f + dt * k3[5] * Eb_h,
        )

        q_h = (q_h * Eq_f + (dt / 6.0) * (k1[0] * Eq_f + 2.0 * (k2[0] + k3[0]) * Eq_h + k4[0])) * dealias
        vx_h = (vx_h * Ev_f + (dt / 6.0) * (k1[1] * Ev_f + 2.0 * (k2[1] + k3[1]) * Ev_h + k4[1])) * dealias
        vy_h = (vy_h * Ev_f + (dt / 6.0) * (k1[2] * Ev_f + 2.0 * (k2[2] + k3[2]) * Ev_h + k4[2])) * dealias
        vz_h = (vz_h * Ev_f + (dt / 6.0) * (k1[3] * Ev_f + 2.0 * (k2[3] + k3[3]) * Ev_h + k4[3])) * dealias
        Az_h = (Az_h * Eb_f + (dt / 6.0) * (k1[4] * Eb_f + 2.0 * (k2[4] + k3[4]) * Eb_h + k4[4])) * dealias
        Bz_h = (Bz_h * Eb_f + (dt / 6.0) * (k1[5] * Eb_f + 2.0 * (k2[5] + k3[5]) * Eb_h + k4[5])) * dealias

        t += dt
        step += 1
        if step % diag_every == 0 or t >= t_end - 1e-12:
            record(t)

    ts = np.array([h["t"] for h in history])
    p1 = np.array([h["phi1"] for h in history])
    vrec = np.gradient(p1, ts)
    for i, h in enumerate(history):
        h["V_rec"] = float(vrec[i])

    act = [h for h in history if h["t"] >= 1.5]
    Eres_act = float(np.mean([h["Eres_mid"] for h in act]))
    Eind_act = float(np.mean([h["Eind_mid"] for h in act]))
    Etot_act = Eres_act + Eind_act
    f_res_2d = Eres_act / Etot_act if abs(Etot_act) > 1e-12 else 0.0

    return dict(
        b_g=b_g, zeta=zeta, beta_inf=beta_inf, S_L=S_L, Nx=Nx, Ny=Ny,
        steps=step, elapsed_s=round(time.time() - t0, 2),
        V_rec_peak=float(np.max(vrec)),
        V_rec_active_mean=float(np.mean([h["V_rec"] for h in act])),
        Ez_xpt_peak=float(max(h["Ez_xpt"] for h in history)),
        Eres_mid_mean=Eres_act, Eind_mid_mean=Eind_act, f_res_2d=float(f_res_2d),
        vz_max_peak=float(max(h["vz_max"] for h in history)),
        vz_shear_p95_peak=float(max(h["vz_shear_p95"] for h in history)),
        vz_shear_max_peak=float(max(h["vz_shear_max"] for h in history)),
        vx_max_peak=float(max(h["vx_max"] for h in history)),
        dBz_max_peak=float(max(h["dBz_max"] for h in history)),
        history=history,
        final_vz=irfft2(vz_h, s=(Nx, Ny), workers=1),
        final_Jz=irfft2(K2 * Az_h, s=(Nx, Ny), workers=1),
        final_Bz=irfft2(Bz_h, s=(Nx, Ny), workers=1),
        x=x, y=y,
    )


def main():
    t0 = time.time()
    out = {}
    snaps = {}

    print("[1/3] 2.5D (x,y) compressible guide-field scan (192x96, S_L=1e4, beta=2.0, v_z(0)=0)...", flush=True)
    bg_scan = []
    for bg in [0.0, 0.02, 0.05, 0.10, 0.20, 0.40, 0.75]:
        res = run_2d_xy_reconnection(Nx=192, Ny=96, S_L=1e4, b_g=bg, beta_inf=2.0, t_end=5.0)
        sn = {k: v for k, v in res.items() if k not in ("final_vz", "final_Jz", "final_Bz", "x", "y")}
        bg_scan.append(sn)
        print(f"  bg={bg:.2f} ({res['elapsed_s']:.1f}s, {res['steps']} steps): "
              f"V_rec_pk={res['V_rec_peak']:.4f}, V_rec_act={res['V_rec_active_mean']:.4f}, "
              f"f_res_2d={res['f_res_2d']:.3f}, V_out={res['vx_max_peak']:.3f}, "
              f"vz_max={res['vz_max_peak']:.4f}, vz_sh_p95={res['vz_shear_p95_peak']:.4f}", flush=True)
        if bg in (0.0, 0.05, 0.20, 0.75):
            key = f"xy_bg{int(round(bg*100)):02d}"
            snaps[key + "_vz"] = res["final_vz"].astype(np.float32)
            snaps[key + "_Jz"] = res["final_Jz"].astype(np.float32)
            snaps[key + "_Bz"] = res["final_Bz"].astype(np.float32)
            snaps[key + "_x"] = res["x"].astype(np.float32)
            snaps[key + "_y"] = res["y"].astype(np.float32)
    out["bg_scan"] = bg_scan

    print("\n[2/3] Force-free (zeta=1, b_g=0) vs Harris & beta_inf=0.5 check...", flush=True)
    extra = []
    for label, kw in [
        ("force_free_bg0", dict(b_g=0.0, zeta=1.0, beta_inf=2.0)),
        ("harris_bg005_beta05", dict(b_g=0.05, zeta=0.0, beta_inf=0.5)),
        ("harris_bg020_beta05", dict(b_g=0.20, zeta=0.0, beta_inf=0.5)),
    ]:
        res = run_2d_xy_reconnection(Nx=192, Ny=96, S_L=1e4, t_end=5.0, **kw)
        sn = {k: v for k, v in res.items() if k not in ("final_vz", "final_Jz", "final_Bz", "x", "y")}
        sn["label"] = label
        extra.append(sn)
        print(f"  {label:20s} ({res['elapsed_s']:.1f}s): V_rec_act={res['V_rec_active_mean']:.4f}, "
              f"vz_max={res['vz_max_peak']:.4f}, vz_sh_p95={res['vz_shear_p95_peak']:.4f}", flush=True)
    out["extra_cases"] = extra

    print("\n[3/3] 3-level grid convergence (128x64 -> 192x96 -> 256x128) on b_g=0.20...", flush=True)
    conv = []
    for Nx, Ny in [(128, 64), (192, 96), (256, 128)]:
        res = run_2d_xy_reconnection(Nx=Nx, Ny=Ny, S_L=1e4, b_g=0.20, beta_inf=2.0, t_end=5.0)
        sn = {k: v for k, v in res.items() if k not in ("final_vz", "final_Jz", "final_Bz", "x", "y")}
        conv.append(sn)
        print(f"  Conv {Nx}x{Ny} ({res['elapsed_s']:.1f}s): V_rec_pk={res['V_rec_peak']:.5f}, "
              f"V_rec_act={res['V_rec_active_mean']:.5f}, vz_max={res['vz_max_peak']:.5f}, "
              f"vz_sh_p95={res['vz_shear_p95_peak']:.5f}", flush=True)
    out["grid_convergence"] = conv
    out["elapsed_s"] = round(time.time() - t0, 2)

    os.makedirs(DATA_DIR, exist_ok=True)
    with open(os.path.join(DATA_DIR, "nonlinear_2d_xy.json"), "w") as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(os.path.join(DATA_DIR, "xy_snapshots.npz"), **snaps)
    print(f"\nSaved nonlinear_2d_xy.json & xy_snapshots.npz in {out['elapsed_s']}s", flush=True)


if __name__ == "__main__":
    main()
