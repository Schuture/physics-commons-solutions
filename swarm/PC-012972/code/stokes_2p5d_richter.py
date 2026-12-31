#!/usr/bin/env python3
"""2.5D cross-track (y, z) Richter-roll thermochemical Stokes convection with
out-of-plane Couette plate shear u(y, z) coupled via composite diffusion-dislocation creep.

Solves:
  - In-plane (y, z) Boussinesq Stokes equations for (v, w, p) with periodic y,
    no-slip top/bottom (v_top = 0), matched-SSC reference background, and open-asthenosphere
    Robin-equivalent deep-mantle damping sponge (Bi = 2 for z >= h_L + d_0).
  - Out-of-plane x-momentum elliptic PDE: d/dy(eta du/dy) + d/dz(eta du/dz) = 0,
    with u(y, 0) = U (plate speed), u(y, H) = 0 (stiffer lower mantle).
  - Composite diffusion-dislocation creep viscosity coupled through full 3D strain-rate
    second invariant e_II = sqrt(0.5*(e_yy^2 + e_zz^2) + e_yz^2 + e_xy^2 + e_xz^2).

Unlike 2D along-track (x, z) slices—where fast plate shear tilts and suppresses transverse
rolls—cross-track (y, z) Richter rolls are un-sheared by plate motion while still experiencing
Couette shear-thinning viscosity reduction beneath fast oceanic plates (e.g., Hawaii, Samoa).
"""
import argparse
import concurrent.futures
import csv
import os
import sys
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import erf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stokes_patch2d as sp2
import stokes_sponge_test as sst
from stokes2d import MYR, YR, interp_eta_corners

_TRAPZ = getattr(np, "trapezoid", getattr(np, "trapz", None))


def solve_u_out_of_plane(nx, nz, dx, dz, eta_n, U_top):
    """Cell-centered finite-volume solver for d/dy(eta du/dy) + d/dz(eta du/dz) = 0,
    periodic in y, Dirichlet u(z=0) = U_top, u(z=H) = 0."""
    if abs(U_top) < 1e-30:
        return np.zeros((nx, nz))
    N = nx * nz
    ii, jj = np.meshgrid(np.arange(nx), np.arange(nz), indexing="ij")
    im1 = (ii - 1) % nx
    ip1 = (ii + 1) % nx
    idx = ii * nz + jj
    e_xp = 2.0 * eta_n * eta_n[ip1, jj] / (eta_n + eta_n[ip1, jj])
    e_xm = 2.0 * eta_n * eta_n[im1, jj] / (eta_n + eta_n[im1, jj])
    e_zp = np.zeros_like(eta_n)
    e_zm = np.zeros_like(eta_n)
    e_zp[:, :-1] = 2.0 * eta_n[:, :-1] * eta_n[:, 1:] / (eta_n[:, :-1] + eta_n[:, 1:])
    e_zm[:, 1:] = e_zp[:, :-1]
    e_zm[:, 0] = 2.0 * eta_n[:, 0]
    e_zp[:, -1] = 2.0 * eta_n[:, -1]
    inv_dx2 = 1.0 / (dx * dx)
    inv_dz2 = 1.0 / (dz * dz)
    diag = (e_xp + e_xm) * inv_dx2 + (e_zp + e_zm) * inv_dz2
    R, C, V = [idx.ravel()], [idx.ravel()], [diag.ravel()]
    R.append(idx.ravel()); C.append((ip1 * nz + jj).ravel()); V.append((-e_xp * inv_dx2).ravel())
    R.append(idx.ravel()); C.append((im1 * nz + jj).ravel()); V.append((-e_xm * inv_dx2).ravel())
    m = jj < nz - 1
    R.append(idx[m]); C.append(ii[m] * nz + (jj[m] + 1)); V.append(-e_zp[m] * inv_dz2)
    m = jj > 0
    R.append(idx[m]); C.append(ii[m] * nz + (jj[m] - 1)); V.append(-e_zm[m] * inv_dz2)
    rhs = np.zeros((nx, nz))
    rhs[:, 0] += e_zm[:, 0] * inv_dz2 * U_top
    A = sp.csc_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))), shape=(N, N))
    return spla.spsolve(A, rhs.ravel()).reshape((nx, nz))


def benchmark_couette_elliptic():
    """Verify 2nd-order convergence against exact analytical layered exponential-viscosity Couette flow."""
    print("=== BENCHMARK: 2.5D Out-of-Plane Layered Couette Solver ===")
    errs = []
    for nz in (18, 36, 72):
        nx, H, Lx, b, U = 16, 400e3, 2800e3, 4.0, 1.0
        dx, dz = Lx / nx, H / nz
        zc = (np.arange(nz) + 0.5) * dz
        eta = np.broadcast_to(np.exp(b * zc / H)[None, :], (nx, nz)).copy()
        u = solve_u_out_of_plane(nx, nz, dx, dz, eta, U)
        u_ex = U * (np.exp(-b * zc / H) - np.exp(-b)) / (1.0 - np.exp(-b))
        err = float(np.max(np.abs(u[0, :] - u_ex)))
        errs.append(err)
        ratio = f" (order={np.log2(errs[-2]/err):.2f})" if len(errs) >= 2 else ""
        print(f"  nz={nz:2d}: max_err = {err:.3e}{ratio}")
    return errs


def visc_2p5d(T, Zc, v, w, u_oop, dx, dz, eta_a, U_top,
              composite=True, edot_ref=3e-15, n_disl=3.5):
    """Composite diffusion-dislocation viscosity using full 2.5D strain-rate invariant."""
    arg = np.clip(-20.0 * (T - sp2.TM) / sp2.TM + 1.5 * (Zc / 400e3), -30.0, 30.0)
    ed = eta_a * np.exp(arg)
    if composite and v is not None:
        eyy = (v[1:, :] - v[:-1, :]) / dx
        ezz = (w[:, 1:] - w[:, :-1]) / dz
        dvdz = np.zeros((v.shape[0], v.shape[1] + 1))
        dvdz[:, 1:-1] = (v[:, 1:] - v[:, :-1]) / dz
        dwdy = np.zeros((w.shape[0] + 1, w.shape[1]))
        dwdy[1:-1, :] = (w[1:, :] - w[:-1, :]) / dx
        eyzc = 0.5 * (dvdz + dwdy)
        eyz = 0.25 * (eyzc[:-1, :-1] + eyzc[1:, :-1] + eyzc[:-1, 1:] + eyzc[1:, 1:])
        dudy = (np.roll(u_oop, -1, axis=0) - np.roll(u_oop, 1, axis=0)) / (2.0 * dx)
        dudz = np.zeros_like(u_oop)
        dudz[:, 1:-1] = (u_oop[:, 2:] - u_oop[:, :-2]) / (2.0 * dz)
        dudz[:, 0] = (u_oop[:, 1] - U_top) / (1.5 * dz)
        dudz[:, -1] = (0.0 - u_oop[:, -2]) / (1.5 * dz)
        exy = 0.5 * dudy
        exz = 0.5 * dudz
        eii = np.sqrt(0.5 * (eyy**2 + ezz**2) + eyz**2 + exy**2 + exz**2) + 1e-22
        edisl = ed * (eii / edot_ref)**((1.0 - n_disl) / n_disl)
        eff = 1.0 / (1.0 / ed + 1.0 / edisl)
    else:
        eff = ed
    return np.clip(eff, 0.05 * eta_a, 1e4 * eta_a)


def run_2p5d_case(cfg):
    t_wall = time.time()
    name = cfg["name"]
    eta_a = cfg["eta_a"]
    U_cm = cfg["U_cm"]
    composite = cfg["composite"]
    edot_ref = cfg.get("edot_ref", 3e-15)
    t_end = cfg.get("t_end_myr", 160.0) * MYR
    Lx, H, nx, nz = 2800e3, 400e3, 84, 36
    dx, dz = Lx / nx, H / nz
    xc = (np.arange(nx) + 0.5) * dx
    zc = (np.arange(nz) + 0.5) * dz
    Xc, Zc = np.meshgrid(xc, zc, indexing="ij")
    hL, d0, wp_hw, dT0 = 95e3, 70e3, 400e3, 160.0
    zm = hL + d0
    Bi_sponge = 2.0
    gamma_mix = sp2.KAPPA * Bi_sponge**2 / d0**2
    gamma_z = np.where(zc >= zm, gamma_mix, 0.0)

    age_eq = (hL / 2.32)**2 / sp2.KAPPA
    T_bg = np.minimum(sp2.TM, sp2.TM * erf(Zc / (2.0 * np.sqrt(sp2.KAPPA * age_eq))))
    seed_bg = 3.0 * np.exp(-((Zc - hL) / 20e3)**2) * (
        np.cos(2.0 * np.pi * Xc / 280e3) + 0.5 * np.sin(2.0 * np.pi * Xc / 400e3)
    )
    T_bg = np.clip(T_bg + seed_bg, 0.0, sp2.TM + 50.0)
    U_top = U_cm * 1e-2 / YR
    v_top = np.zeros(nx + 1)

    xp = Lx / 2.0
    hx = 0.5 * (np.tanh((Xc - (xp - wp_hw)) / 80e3) - np.tanh((Xc - (xp + wp_hw)) / 80e3))
    hz = 0.5 * (np.tanh((Zc - hL) / 8e3) - np.tanh((Zc - zm) / 8e3))
    patch = np.where(hx * hz > 1e-3, hx * hz, 0.0)
    Tp = T_bg + dT0 * patch
    Tr = T_bg.copy()
    B0 = float(np.sum(sp2.RHO_A * sp2.ALPHA * (Tp - Tr)) * dx * dz)
    T_top = np.zeros(nx)
    T_bot = np.full(nx, sp2.TM)
    above = zc <= zm

    t = 0.0
    dt = 0.25 * MYR
    dt_max = 0.8 * MYR
    lu_d = sst.build_diff_sponge_lu(nx, nz, dx, dz, sp2.KAPPA, dt, gamma_z)
    vp = wp = vr = wr_ = None
    up_oop = np.zeros((nx, nz))
    ur_oop = np.zeros((nx, nz))
    Tp_st = Tp.copy()
    Tr_st = Tr.copy()
    sub_cnt = 999
    f_prev = 1.0
    fab_prev = 1.0
    tau_tot_int = 0.0
    tau_ab_int = 0.0
    cum_surf = 0.0
    cum_spg = 0.0
    hist = []
    last_diag = -10.0

    while t < t_end - 1e-6 * MYR:
        need = (vp is None or sub_cnt >= 4 or
                float(np.max(np.abs(Tp - Tp_st))) > 6.0 or
                float(np.max(np.abs(Tr - Tr_st))) > 6.0)
        if need:
            Tbar = np.mean(Tr, axis=0)[None, :]
            bwp = np.zeros((nx, nz + 1))
            bwp[:, 1:-1] = sp2.RHO_A * sp2.G * sp2.ALPHA * 0.5 * ((Tp[:, :-1] - Tbar[:, :-1]) + (Tp[:, 1:] - Tbar[:, 1:]))
            bwr = np.zeros((nx, nz + 1))
            bwr[:, 1:-1] = sp2.RHO_A * sp2.G * sp2.ALPHA * 0.5 * ((Tr[:, :-1] - Tbar[:, :-1]) + (Tr[:, 1:] - Tbar[:, 1:]))
            n_pic = 3 if (vp is None and composite) else (2 if composite else 1)
            for _ in range(n_pic):
                enp = visc_2p5d(Tp, Zc, vp, wp, up_oop, dx, dz, eta_a, U_top, composite=composite, edot_ref=edot_ref)
                up_oop = solve_u_out_of_plane(nx, nz, dx, dz, enp, U_top)
                vp, wp, _ = sp2.build_stokes_periodic_x(nx, nz, dx, dz, enp, interp_eta_corners(enp), v_top, bwp)
                enr = visc_2p5d(Tr, Zc, vr, wr_, ur_oop, dx, dz, eta_a, U_top, composite=composite, edot_ref=edot_ref)
                ur_oop = solve_u_out_of_plane(nx, nz, dx, dz, enr, U_top)
                vr, wr_, _ = sp2.build_stokes_periodic_x(nx, nz, dx, dz, enr, interp_eta_corners(enr), v_top, bwr)
            Tp_st = Tp.copy()
            Tr_st = Tr.copy()
            sub_cnt = 0
        sub_cnt += 1

        vmax = max(float(np.max(np.abs(vp))) / dx + float(np.max(np.abs(wp))) / dz,
                   float(np.max(np.abs(vr))) / dx + float(np.max(np.abs(wr_))) / dz, 1e-20)
        dt_new = min(dt_max, 0.40 / vmax, t_end - t)
        if abs(dt_new - dt) / max(dt, 1e-30) > 0.03 or dt_new < dt:
            dt = dt_new
            lu_d = sst.build_diff_sponge_lu(nx, nz, dx, dz, sp2.KAPPA, dt, gamma_z)

        Tp = sp2.advect_tvd_periodic_x(Tp, vp, wp, dx, dz, dt, T_top, T_bot)
        Tr = sp2.advect_tvd_periodic_x(Tr, vr, wr_, dx, dz, dt, T_top, T_bot)
        az = dt * sp2.KAPPA / (dz * dz)
        rhsp = Tp.copy(); rhsp[:, 0] += 2.0 * az * T_top
        rhsr = Tr.copy(); rhsr[:, 0] += 2.0 * az * T_top
        rhsp += dt * gamma_z[None, :] * sp2.TM
        rhsr += dt * gamma_z[None, :] * sp2.TM
        Tp = lu_d.solve(rhsp.ravel()).reshape((nx, nz))
        Tr = lu_d.solve(rhsr.ravel()).reshape((nx, nz))

        theta = Tp - Tr
        lsurf = -sp2.RHO_A * sp2.ALPHA * float(np.sum(sp2.KAPPA * ((T_top - Tp[:, 0]) - (T_top - Tr[:, 0])) / (0.5 * dz)) * dx)
        lspg = sp2.RHO_A * sp2.ALPHA * float(np.sum(gamma_z[None, :] * theta) * dx * dz)
        cum_surf += lsurf * dt
        cum_spg += lspg * dt
        B_tot = float(np.sum(sp2.RHO_A * sp2.ALPHA * theta) * dx * dz)
        B_ab = float(np.sum(sp2.RHO_A * sp2.ALPHA * theta[:, above]) * dx * dz)
        f = B_tot / B0
        fab = B_ab / B0
        tau_tot_int += 0.5 * (f + f_prev) * dt
        tau_ab_int += 0.5 * (fab + fab_prev) * dt
        f_prev, fab_prev = f, fab

        if t / MYR - last_diag >= 2.0 or t + dt >= t_end - 1e-6 * MYR:
            last_diag = t / MYR
            cons = abs(B_tot - (B0 - cum_surf - cum_spg)) / B0
            w_p = float(np.sqrt(np.mean((0.5 * (wp[:, :-1] + wp[:, 1:]))**2)) * YR * 100.0)
            w_r = float(np.sqrt(np.mean((0.5 * (wr_[:, :-1] + wr_[:, 1:]))**2)) * YR * 100.0)
            m_as = (Zc >= hL) & (Zc <= 250e3)
            eta_eff_med = float(np.median(enp[m_as])) / eta_a
            hist.append((t / MYR, f, fab, w_p, w_r, cons, eta_eff_med))
        t += dt

    h = np.array(hist)
    t_arr, f_arr, fab_arr = h[:, 0], h[:, 1], h[:, 2]
    tail_m = t_arr >= 0.7 * t_arr[-1]

    def tail_fit(arr, tint_myr):
        if arr[-1] > 0.01 and np.all(arr[tail_m] > 0.005):
            sl, _ = np.polyfit(t_arr[tail_m], np.log(arr[tail_m]), 1)
            tt = -1.0 / sl if sl < -1e-4 else float("nan")
            te = tint_myr + (arr[-1] * tt if np.isfinite(tt) else float("nan"))
            return tt, te
        return float("nan"), tint_myr

    tt_tot, te_tot = tail_fit(f_arr, tau_tot_int / MYR)
    tt_ab, te_ab = tail_fit(fab_arr, tau_ab_int / MYR)
    t_full = np.concatenate([[0.0], t_arr])
    f_full = np.concatenate([[1.0], f_arr])
    fab_full = np.concatenate([[1.0], fab_arr])
    age_cols = {}
    for ta in (30, 50, 70, 100, 150):
        if t_full[-1] >= ta - 0.5:
            m = t_full <= ta + 1e-6
            ts = np.append(t_full[m], ta) if t_full[m][-1] < ta - 1e-6 else t_full[m]
            fs = np.append(f_full[m], float(np.interp(ta, t_full, f_full))) if t_full[m][-1] < ta - 1e-6 else f_full[m]
            fabs = np.append(fab_full[m], float(np.interp(ta, t_full, fab_full))) if t_full[m][-1] < ta - 1e-6 else fab_full[m]
            age_cols[f"tau_tot_t{ta}"] = round(float(_TRAPZ(fs, ts)), 2)
            age_cols[f"tau_ab_t{ta}"] = round(float(_TRAPZ(fabs, ts)), 2)
        else:
            age_cols[f"tau_tot_t{ta}"] = ""
            age_cols[f"tau_ab_t{ta}"] = ""

    print(f"[{name:24s}] fend={f_arr[-1]:+.3f} fab={fab_arr[-1]:+.3f} "
          f"ttot={tau_tot_int/MYR:5.1f}(ext={te_tot:5.1f}) tab={tau_ab_int/MYR:5.1f}(ext={te_ab:5.1f}) "
          f"wp/wr={h[-1,3]:.2f}/{h[-1,4]:.2f} eta/ea={h[-1,6]:.2f} cons={h[-1,5]:.1e} ({time.time()-t_wall:.0f}s)", flush=True)
    out = dict(
        name=name, eta_a=eta_a, U_cmyr=U_cm, composite=int(composite), edot_ref=edot_ref,
        t_end_myr=cfg.get("t_end_myr", 160.0), f_end=round(float(f_arr[-1]), 4),
        f_ab_end=round(float(fab_arr[-1]), 4), tau_tot_int=round(float(tau_tot_int / MYR), 2),
        tau_tot_ext=round(float(te_tot), 2) if np.isfinite(te_tot) else "",
        tau_ab_int=round(float(tau_ab_int / MYR), 2),
        tau_ab_ext=round(float(te_ab), 2) if np.isfinite(te_ab) else "",
        wp_cmyr=round(float(h[-1, 3]), 3), wr_cmyr=round(float(h[-1, 4]), 3),
        eta_eff_over_eta_a=round(float(h[-1, 6]), 3), cons=float(h[-1, 5]),
    )
    out.update(age_cols)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", action="store_true")
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--outdir", default=os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")))
    args = ap.parse_args()
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"

    if args.benchmark or not args.run:
        benchmark_couette_elliptic()
    if args.run:
        cfgs = [
            dict(name="R2p5D_3e19_Newt_U8p6", eta_a=3e19, U_cm=8.6,  composite=False, t_end_myr=160.0),
            dict(name="R2p5D_3e19_comp_U0",   eta_a=3e19, U_cm=0.0,  composite=True,  edot_ref=3e-15, t_end_myr=160.0),
            dict(name="R2p5D_3e19_comp_U8p6", eta_a=3e19, U_cm=8.6,  composite=True,  edot_ref=3e-15, t_end_myr=160.0),
            dict(name="R2p5D_3e19_comp_U11",  eta_a=3e19, U_cm=11.0, composite=True,  edot_ref=3e-15, t_end_myr=160.0),
        ]
        with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
            rows = list(ex.map(run_2p5d_case, cfgs))
        out_csv = os.path.join(args.outdir, "stokes_2p5d_richter.csv")
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {out_csv} ({len(rows)} rows).")


if __name__ == "__main__":
    main()
