"""Test 2D Stokes open-asthenosphere (H=400 km) with:
(A) Matched-SSC reference run (same 2 K lithospheric seed in both Tp and Tr, insulating base)
(B) Exact Robin-equivalent deep-mantle mixing sponge (gamma_mix = kappa * Bi^2 / d0^2 for z >= 165 km, Bi=2)
    with matched-SSC reference run, measuring both B_above (z <= 165 km) and B_tot!
"""
import concurrent.futures, os, sys, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.special import erf

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import stokes_patch2d as sp2
from stokes2d import MYR, YR, interp_eta_corners
from analytical_theory import tau_full_robin, q_top_fraction

RHO_A, ALPHA, G, KAPPA, TM = sp2.RHO_A, sp2.ALPHA, sp2.G, sp2.KAPPA, sp2.TM


def build_diff_sponge_lu(nx, nz, dx, dz, kappa, dt, gamma_z):
    """Periodic-x implicit diffusion with top Dirichlet T=0, bottom Neumann, and z-dependent sponge gamma_z(nz)."""
    N = nx * nz
    ax = dt * kappa / (dx * dx)
    az = dt * kappa / (dz * dz)
    ii, jj = np.meshgrid(np.arange(nx), np.arange(nz), indexing="ij")
    idx = ii * nz + jj
    diag = np.full((nx, nz), 1.0 + 2.0 * ax) + dt * gamma_z[None, :]
    R, C, V = [], [], []
    R.append(idx); C.append(((ii - 1) % nx) * nz + jj); V.append(np.full((nx, nz), -ax))
    R.append(idx); C.append(((ii + 1) % nx) * nz + jj); V.append(np.full((nx, nz), -ax))
    m = jj > 0
    diag[m] += az
    R.append(idx[m]); C.append(ii[m] * nz + (jj[m] - 1)); V.append(np.full(m.sum(), -az))
    diag[:, 0] += 2.0 * az
    m = jj < nz - 1
    diag[m] += az
    R.append(idx[m]); C.append(ii[m] * nz + (jj[m] + 1)); V.append(np.full(m.sum(), -az))
    R.append(idx); C.append(idx); V.append(diag)
    M = sp.csc_matrix((np.concatenate([x.ravel() for x in V]),
                       (np.concatenate([x.ravel() for x in R]),
                        np.concatenate([x.ravel() for x in C]))), shape=(N, N))
    return spla.splu(M)


def run_case(cfg):
    t_wall = time.time()
    name = cfg["name"]
    Lx, H = 2800e3, 400e3
    nx, nz = 84, 36
    dx, dz = Lx / nx, H / nz
    xc = (np.arange(nx) + 0.5) * dx
    zc = (np.arange(nz) + 0.5) * dz
    Xc, Zc = np.meshgrid(xc, zc, indexing="ij")

    eta_a = cfg["eta_a"]
    U = 4.0 * 1e-2 / YR
    hL, d0, wp_hw, dT0 = 95e3, 70e3, 400e3, 160.0
    zm = hL + d0  # 165 km
    t_end = cfg.get("t_end_myr", 160.0) * MYR
    dt_max = 0.8 * MYR
    Bi_sponge = cfg.get("Bi_sponge", 0.0)
    match_ref_ssc = cfg.get("match_ref_ssc", True)

    gamma_mix = (KAPPA * Bi_sponge**2 / d0**2) if Bi_sponge > 0 else 0.0
    gamma_z = np.where(zc >= zm, gamma_mix, 0.0)

    age_eq = (hL / 2.32)**2 / KAPPA
    T_bg = np.minimum(TM, TM * erf(Zc / (2.0 * np.sqrt(KAPPA * age_eq))))
    if match_ref_ssc:
        # Identical small lithospheric seed in BOTH Tp and Tr so background SSC develops equally in both!
        seed_bg = 3.0 * np.exp(-((Zc - hL) / 20e3)**2) * (
            np.cos(2.0 * np.pi * Xc / 280e3) + 0.5 * np.sin(2.0 * np.pi * Xc / 400e3)
        )
        T_bg = np.clip(T_bg + seed_bg, 0.0, TM + 50.0)
    u_top = np.full(nx + 1, U)

    xp = Lx / 2.0
    hx = 0.5 * (np.tanh((Xc - (xp - wp_hw)) / 80e3) - np.tanh((Xc - (xp + wp_hw)) / 80e3))
    hz = 0.5 * (np.tanh((Zc - hL) / 8e3) - np.tanh((Zc - zm) / 8e3))
    patch = np.where(hx * hz > 1e-3, hx * hz, 0.0)

    Tp = T_bg + dT0 * patch
    Tr = T_bg.copy()
    B0 = float(np.sum(RHO_A * ALPHA * (Tp - Tr)) * dx * dz)
    T_top = np.zeros(nx)
    T_bot = np.full(nx, TM)
    above = zc <= zm

    t = 0.0
    dt = 0.25 * MYR
    lu_d = build_diff_sponge_lu(nx, nz, dx, dz, KAPPA, dt, gamma_z)
    up = wp = ur = wr_ = None
    Tp_st = Tp.copy(); Tr_st = Tr.copy()
    sub_cnt = 999
    f_prev = 1.0; fab_prev = 1.0
    tau_tot_int = 0.0; tau_ab_int = 0.0
    cum_surf = 0.0; cum_spg = 0.0
    hist = []
    last_diag = -10.0

    while t < t_end - 1e-6 * MYR:
        need = (up is None or sub_cnt >= 4 or
                float(np.max(np.abs(Tp - Tp_st))) > 6.0 or
                float(np.max(np.abs(Tr - Tr_st))) > 6.0)
        if need:
            enp = sp2.visc_field(Tp, Zc, up, wp, dx, dz, eta_a, 20.0, 1.5, 1e4)
            esp = interp_eta_corners(enp)
            # Full buoyancy relative to horizontal mean T_bg(z) so BOTH Tp and Tr convect consistently!
            Tbar = np.mean(Tr, axis=0)[None, :]
            bwp = np.zeros((nx, nz + 1))
            bwp[:, 1:-1] = RHO_A * G * ALPHA * 0.5 * ((Tp[:, :-1] - Tbar[:, :-1]) + (Tp[:, 1:] - Tbar[:, 1:]))
            up, wp, _ = sp2.build_stokes_periodic_x(nx, nz, dx, dz, enp, esp, u_top, bwp)

            enr = sp2.visc_field(Tr, Zc, ur, wr_, dx, dz, eta_a, 20.0, 1.5, 1e4)
            esr = interp_eta_corners(enr)
            bwr = np.zeros((nx, nz + 1))
            bwr[:, 1:-1] = RHO_A * G * ALPHA * 0.5 * ((Tr[:, :-1] - Tbar[:, :-1]) + (Tr[:, 1:] - Tbar[:, 1:]))
            ur, wr_, _ = sp2.build_stokes_periodic_x(nx, nz, dx, dz, enr, esr, u_top, bwr)
            Tp_st = Tp.copy(); Tr_st = Tr.copy()
            sub_cnt = 0
        sub_cnt += 1

        vmax = max(float(np.max(np.abs(up))) / dx + float(np.max(np.abs(wp))) / dz,
                   float(np.max(np.abs(ur))) / dx + float(np.max(np.abs(wr_))) / dz, 1e-20)
        dt_new = min(dt_max, 0.40 / vmax, t_end - t)
        if abs(dt_new - dt) / max(dt, 1e-30) > 0.03 or dt_new < dt:
            dt = dt_new
            lu_d = build_diff_sponge_lu(nx, nz, dx, dz, KAPPA, dt, gamma_z)

        Tp = sp2.advect_tvd_periodic_x(Tp, up, wp, dx, dz, dt, T_top, T_bot)
        Tr = sp2.advect_tvd_periodic_x(Tr, ur, wr_, dx, dz, dt, T_top, T_bot)
        az = dt * KAPPA / (dz * dz)
        rhsp = Tp.copy(); rhsp[:, 0] += 2.0 * az * T_top
        rhsr = Tr.copy(); rhsr[:, 0] += 2.0 * az * T_top
        if gamma_mix > 0:
            rhsp += dt * gamma_z[None, :] * TM
            rhsr += dt * gamma_z[None, :] * TM
        Tp = lu_d.solve(rhsp.ravel()).reshape((nx, nz))
        Tr = lu_d.solve(rhsr.ravel()).reshape((nx, nz))

        theta = Tp - Tr
        lsurf = -RHO_A * ALPHA * float(np.sum(KAPPA * ((T_top - Tp[:, 0]) - (T_top - Tr[:, 0])) / (0.5 * dz)) * dx)
        lspg = RHO_A * ALPHA * float(np.sum(gamma_z[None, :] * theta) * dx * dz)
        cum_surf += lsurf * dt
        cum_spg += lspg * dt

        B_tot = float(np.sum(RHO_A * ALPHA * theta) * dx * dz)
        B_ab = float(np.sum(RHO_A * ALPHA * theta[:, above]) * dx * dz)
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
            bpos = float(np.sum(RHO_A * ALPHA * np.maximum(theta, 0.0)) * dx * dz) / B0
            hist.append((t / MYR, f, fab, bpos, w_p, w_r, cons))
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
    ls, lb = cum_surf / B0, cum_spg / B0
    Ra_d = (RHO_A * G * ALPHA * dT0 * d0**3) / (KAPPA * eta_a)
    print(f"[{name:22s}] Ra={Ra_d:6.0f} fend={f_arr[-1]:.3f} fab={fab_arr[-1]:.3f} bpos={h[-1,3]:.2f} "
          f"ttot={tau_tot_int/MYR:5.1f}(ext={te_tot:5.1f},tail={tt_tot:5.1f}) "
          f"tab={tau_ab_int/MYR:5.1f}(ext={te_ab:5.1f}) ls/lb={ls:+.2f}/{lb:+.2f} "
          f"wp/wr={h[-1,4]:.2f}/{h[-1,5]:.2f} cons={h[-1,6]:.1e} ({time.time()-t_wall:.0f}s)", flush=True)
    # Direct finite-age integrals int_0^{t_age} f(s) ds at t_age = 30, 50, 70, 100, 150 Myr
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
            _trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))
            age_cols[f"tau_tot_t{ta}"] = round(float(_trapz(fs, ts)), 2)
            age_cols[f"tau_ab_t{ta}"] = round(float(_trapz(fabs, ts)), 2)
        else:
            age_cols[f"tau_tot_t{ta}"] = ""
            age_cols[f"tau_ab_t{ta}"] = ""
    out = dict(name=name, Bi_sponge=Bi_sponge, eta_a=eta_a, Ra_d=Ra_d, f_end=f_arr[-1], f_ab_end=fab_arr[-1],
               bpos_end=h[-1,3], tau_tot_int=tau_tot_int/MYR, tau_tot_ext=te_tot, tau_tot_tail=tt_tot,
               tau_ab_int=tau_ab_int/MYR, tau_ab_ext=te_ab, loss_surf_B0=ls, loss_spg_B0=lb,
               wp=h[-1,4], wr=h[-1,5], cons=h[-1,6])
    out.update(age_cols)
    return out


if __name__ == "__main__":
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    print(f"Analytical Robin(95,70,Bi=2): tau_above={tau_full_robin(95e3,70e3,2.0):.2f} Myr, "
          f"ftop={q_top_fraction(95e3,70e3,2.0):.3f}, tau_tot_sponge={tau_full_robin(95e3,70e3,2.0)+(1-q_top_fraction(95e3,70e3,2.0))*(70e3**2/(4*KAPPA)/MYR):.2f} Myr")
    cfgs = [
        # Group A: Open H=400 km, Robin-equivalent deep-mantle sponge (Bi=2) + matched-SSC reference!
        dict(name="Spg_Bi2_1e21", eta_a=1e21, Bi_sponge=2.0, t_end_myr=180.0),
        dict(name="Spg_Bi2_3e19", eta_a=3e19, Bi_sponge=2.0, t_end_myr=180.0),
        dict(name="Spg_Bi2_1e19", eta_a=1e19, Bi_sponge=2.0, t_end_myr=160.0),
        dict(name="Spg_Bi2_3e18", eta_a=3e18, Bi_sponge=2.0, t_end_myr=120.0),
        # Group B: Insulating H=400 km with MATCHED-SSC reference (isolating background lid SSC!)
        dict(name="RefSSC_Bi0_1e21", eta_a=1e21, Bi_sponge=0.0, t_end_myr=160.0),
        dict(name="RefSSC_Bi0_1e19", eta_a=1e19, Bi_sponge=0.0, t_end_myr=160.0),
    ]
    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as ex:
        rows = list(ex.map(run_case, cfgs))
    import csv
    out_csv = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "stokes_patch2d_sponge_test.csv"))
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)
