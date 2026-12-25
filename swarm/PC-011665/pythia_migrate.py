#!/usr/bin/env python3
"""
Genuine Pythia 8.319 hadron-mass-scheme migration matrices (p, E, D schemes),
systematics (tunes, Lund string, VINCIA, limitTau0, neutrinos, b-quarks),
MST (1209.3781) soft-particle r = p_T/m_T distributions, parton-level baseline,
and MC convergence checks for PC-011665.

Notes on conventions:
  - For thrust tau = 1 - T, the experimental standard scheme (std) equals the
    p-scheme identically (uses 3-momenta p_i only; cf. arXiv:2301.03607 Sec. 2,
    arXiv:2501.18173 Table 7).
  - E-scheme: p_i -> p_i * (E_i / |p_i|), preserving energies E_i.
  - D-scheme (Salam & Wicke, hep-ph/0102343): each massive final-state hadron
    (m > 1e-6 GeV) is decayed isotropically in its rest frame into two massless
    pseudo-particles, conserving exact 4-momentum (E_i, p_i).
  - Default particle selection: all final-state particles (p.isFinal()),
    including neutrinos from meson decays, matching unfolded LEP conventions
    (arXiv:2301.03607 Sec. 2). A neutrino-excluded (p.isVisible()) check and a
    limitTau0=on (c*tau > 10 mm stable) check are included as systematics.
  - Single CPU core; set OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    MKL_NUM_THREADS=1 PYTHONUSERBASE="$PWD/.local".
"""

import argparse
import json
import math
import os
import time
import numpy as np
from numba import njit
from scipy.special import ellipe, ellipk
import pythia8mc


# ---------------------------------------------------------------------------
# Numba-accelerated exact multi-start Brandt-Dahmen thrust & D-scheme decay
# ---------------------------------------------------------------------------

def make_fibonacci_axes(n_axes: int) -> np.ndarray:
    ga = math.pi * (3.0 - math.sqrt(5.0))
    axes = np.empty((n_axes, 3), dtype=np.float64)
    for k in range(n_axes):
        z = (k + 0.5) / n_axes
        r = math.sqrt(max(0.0, 1.0 - z * z))
        phi = k * ga
        axes[k, 0] = r * math.cos(phi)
        axes[k, 1] = r * math.sin(phi)
        axes[k, 2] = z
    return axes


SEED_AXES_7 = make_fibonacci_axes(7)
SEED_AXES_5 = make_fibonacci_axes(5)


@njit(cache=False)
def _bd_iterate(px, py, pz, n, nx, ny, nz, psum):
    prev = -1.0
    for _ in range(30):
        sx = 0.0
        sy = 0.0
        sz = 0.0
        for i in range(n):
            d = px[i] * nx + py[i] * ny + pz[i] * nz
            if d >= 0.0:
                sx += px[i]
                sy += py[i]
                sz += pz[i]
            else:
                sx -= px[i]
                sy -= py[i]
                sz -= pz[i]
        norm = math.sqrt(sx * sx + sy * sy + sz * sz)
        if norm < 1e-15:
            break
        T = norm / psum
        nx = sx / norm
        ny = sy / norm
        nz = sz / norm
        if T - prev < 1e-12:
            return T, nx, ny, nz
        prev = T
    return prev, nx, ny, nz


@njit(cache=False)
def compute_thrust_numba(px, py, pz, n, seed_axes, has_hint, hx, hy, hz):
    psum = 0.0
    i0 = 0
    i1 = -1
    i2 = -1
    p0 = -1.0
    p1 = -1.0
    p2 = -1.0
    for i in range(n):
        pm2 = px[i] * px[i] + py[i] * py[i] + pz[i] * pz[i]
        psum += math.sqrt(pm2)
        if pm2 > p0:
            p2 = p1; i2 = i1
            p1 = p0; i1 = i0
            p0 = pm2; i0 = i
        elif pm2 > p1:
            p2 = p1; i2 = i1
            p1 = pm2; i1 = i
        elif pm2 > p2:
            p2 = pm2; i2 = i
    if psum < 1e-15 or n == 0:
        return 0.0, 0.0, 0.0, 1.0

    best_T = -1.0
    bx = 0.0
    by = 0.0
    bz = 1.0

    if has_hint:
        T, nx, ny, nz = _bd_iterate(px, py, pz, n, hx, hy, hz, psum)
        if T > best_T:
            best_T = T; bx = nx; by = ny; bz = nz

    for idx in (i0, i1, i2):
        if idx >= 0:
            pm = math.sqrt(px[idx] * px[idx] + py[idx] * py[idx] + pz[idx] * pz[idx])
            if pm > 1e-15:
                T, nx, ny, nz = _bd_iterate(
                    px, py, pz, n, px[idx] / pm, py[idx] / pm, pz[idx] / pm, psum
                )
                if T > best_T:
                    best_T = T; bx = nx; by = ny; bz = nz

    if i1 >= 0:
        for sgn in (1.0, -1.0):
            dx = px[i0] + sgn * px[i1]
            dy = py[i0] + sgn * py[i1]
            dz = pz[i0] + sgn * pz[i1]
            dm = math.sqrt(dx * dx + dy * dy + dz * dz)
            if dm > 1e-15:
                T, nx, ny, nz = _bd_iterate(px, py, pz, n, dx / dm, dy / dm, dz / dm, psum)
                if T > best_T:
                    best_T = T; bx = nx; by = ny; bz = nz

    if i2 >= 0 and not has_hint:
        for s1 in (1.0, -1.0):
            for s2 in (1.0, -1.0):
                dx = px[i0] + s1 * px[i1] + s2 * px[i2]
                dy = py[i0] + s1 * py[i1] + s2 * py[i2]
                dz = pz[i0] + s1 * pz[i1] + s2 * pz[i2]
                dm = math.sqrt(dx * dx + dy * dy + dz * dz)
                if dm > 1e-15:
                    T, nx, ny, nz = _bd_iterate(px, py, pz, n, dx / dm, dy / dm, dz / dm, psum)
                    if T > best_T:
                        best_T = T; bx = nx; by = ny; bz = nz

    for k in range(seed_axes.shape[0]):
        T, nx, ny, nz = _bd_iterate(
            px, py, pz, n, seed_axes[k, 0], seed_axes[k, 1], seed_axes[k, 2], psum
        )
        if T > best_T:
            best_T = T; bx = nx; by = ny; bz = nz

    tau = 1.0 - best_T
    if tau < 0.0:
        tau = 0.0
    return tau, bx, by, bz


@njit(cache=False)
def _g_tau_approx_table():
    # Exact lookup not needed in numba; we compute g_tau in python from r bins
    pass


@njit(cache=False)
def process_event_ped(
    px, py, pz, E, m, n,
    u1, u2,
    pxE, pyE, pzE,
    pxD, pyD, pzD,
    seed7, seed5,
    do_soft,
    soft_acc,  # shape (3, 2, 10): [pt_cut: 1.0,1.5,2.0][y_cut: 1.0,1.5][sums]
    r_hist,    # shape (200,) histogram of r in [0,1] for |y|<1, pT<1.5
    r_hist_mT, # shape (200,) mT-weighted histogram of r
):
    # p-scheme thrust
    tau_p, bx_p, by_p, bz_p = compute_thrust_numba(
        px, py, pz, n, seed7, False, 0.0, 0.0, 1.0
    )

    # E-scheme momenta
    for i in range(n):
        pm = math.sqrt(px[i] * px[i] + py[i] * py[i] + pz[i] * pz[i])
        if pm > 1e-12:
            sc = E[i] / pm
            pxE[i] = px[i] * sc
            pyE[i] = py[i] * sc
            pzE[i] = pz[i] * sc
        else:
            pxE[i] = 0.0
            pyE[i] = 0.0
            pzE[i] = 0.0
    tau_E, _, _, _ = compute_thrust_numba(
        pxE, pyE, pzE, n, seed5, True, bx_p, by_p, bz_p
    )

    # D-scheme: decay every massive particle (m > 1e-6) isotropically into 2 massless daughters
    nD = 0
    for i in range(n):
        mi = m[i]
        if mi > 1e-6:
            ct = 2.0 * u1[i] - 1.0
            st = math.sqrt(max(0.0, 1.0 - ct * ct))
            phi = 2.0 * math.pi * u2[i]
            half_m = 0.5 * mi
            qx = half_m * st * math.cos(phi)
            qy = half_m * st * math.sin(phi)
            qz = half_m * ct
            # Exact Lorentz boost using gamma^2/(gamma+1) = E^2 / (m*(E+m)) -> zero cancellation
            Ei = E[i]
            gam = Ei / mi
            bdotq = (px[i] * qx + py[i] * qy + pz[i] * qz) / Ei
            fac = gam * bdotq / (Ei + mi) + half_m / mi
            q1x = qx + fac * px[i]
            q1y = qy + fac * py[i]
            q1z = qz + fac * pz[i]
            q2x = px[i] - q1x
            q2y = py[i] - q1y
            q2z = pz[i] - q1z
            pxD[nD] = q1x; pyD[nD] = q1y; pzD[nD] = q1z; nD += 1
            pxD[nD] = q2x; pyD[nD] = q2y; pzD[nD] = q2z; nD += 1
            if do_soft:
                # Track daughter contribution to soft observable relative to p-thrust axis
                pass
        else:
            pxD[nD] = px[i]; pyD[nD] = py[i]; pzD[nD] = pz[i]; nD += 1

    tau_D, _, _, _ = compute_thrust_numba(
        pxD, pyD, pzD, nD, seed5, True, bx_p, by_p, bz_p
    )

    if do_soft:
        nD_cur = 0
        for i in range(n):
            mi = m[i]
            pL = px[i] * bx_p + py[i] * by_p + pz[i] * bz_p
            p2 = px[i] * px[i] + py[i] * py[i] + pz[i] * pz[i]
            pm = math.sqrt(p2)
            pT2 = p2 - pL * pL
            if pT2 < 0.0:
                pT2 = 0.0
            pT = math.sqrt(pT2)
            mT = math.sqrt(pT2 + mi * mi)
            Ei = E[i]
            if mT > 1e-12:
                y_abs = math.log((Ei + abs(pL)) / mT)
            else:
                y_abs = 99.0
            r = pT / mT if mT > 1e-12 else 1.0
            if r > 1.0:
                r = 1.0
            # Direct thrust-axis contributions Q * d(tau)
            dt_p = pm - abs(pL)
            dt_E = Ei * (1.0 - abs(pL) / pm) if pm > 1e-12 else Ei
            if mi > 1e-6:
                q1m = math.sqrt(pxD[nD_cur]**2 + pyD[nD_cur]**2 + pzD[nD_cur]**2)
                q1L = abs(pxD[nD_cur]*bx_p + pyD[nD_cur]*by_p + pzD[nD_cur]*bz_p)
                q2m = math.sqrt(pxD[nD_cur+1]**2 + pyD[nD_cur+1]**2 + pzD[nD_cur+1]**2)
                q2L = abs(pxD[nD_cur+1]*bx_p + pyD[nD_cur+1]*by_p + pzD[nD_cur+1]*bz_p)
                dt_D = (q1m - q1L) + (q2m - q2L)
                nD_cur += 2
            else:
                dt_D = dt_p
                nD_cur += 1

            for ic in range(3):
                pt_cut = 1.0 if ic == 0 else (1.5 if ic == 1 else 2.0)
                if pT < pt_cut:
                    for iy in range(2):
                        y_cut = 1.0 if iy == 0 else 1.5
                        if y_abs < y_cut:
                            soft_acc[ic, iy, 0] += 1.0
                            soft_acc[ic, iy, 1] += mT
                            soft_acc[ic, iy, 2] += pT          # mT * g_E(r)
                            soft_acc[ic, iy, 3] += r           # g_E(r)
                            soft_acc[ic, iy, 4] += dt_p
                            soft_acc[ic, iy, 5] += dt_E
                            soft_acc[ic, iy, 6] += dt_D
                            soft_acc[ic, iy, 7] += pT * pT
                            soft_acc[ic, iy, 8] += mi
                            soft_acc[ic, iy, 9] += mi * mi
            if pT < 1.5 and y_abs < 1.0:
                rb = int(r * 200.0)
                if rb >= 200:
                    rb = 199
                r_hist[rb] += 1.0
                r_hist_mT[rb] += mT

    return tau_p, tau_E, tau_D


def compute_mst_ratios_from_rhist(r_hist, r_hist_mT):
    centers = (np.arange(200) + 0.5) / 200.0
    m = 1.0 - centers * centers
    # MST 1209.3781 Eq. (eq:classicg): g_tau(r) = 1 - E(1-r^2) + r^2 K(1-r^2)
    g_tau = 1.0 - ellipe(m) + (centers * centers) * ellipk(m)
    g_E = centers
    s_uw = r_hist.sum()
    s_mT = r_hist_mT.sum()
    if s_uw <= 0 or s_mT <= 0:
        return {}
    ge_uw = float(np.sum(r_hist * g_E) / s_uw)
    gt_uw = float(np.sum(r_hist * g_tau) / s_uw)
    ge_mT = float(np.sum(r_hist_mT * g_E) / s_mT)
    gt_mT = float(np.sum(r_hist_mT * g_tau) / s_mT)
    # Also compute exact 1-sigma r-mean
    return {
        "n_soft": float(s_uw),
        "r_mean_uw": float(np.sum(r_hist * centers) / s_uw),
        "r_mean_mT": float(np.sum(r_hist_mT * centers) / s_mT),
        "gE_uw": ge_uw,
        "gtau_uw": gt_uw,
        "ratio_gE_gtau_uw": ge_uw / gt_uw,
        "gE_mT": ge_mT,
        "gtau_mT": gt_mT,
        "ratio_gE_gtau_mT": ge_mT / gt_mT,
        "r_hist_20": r_hist.reshape(20, 10).sum(axis=1).tolist(),
        "r_hist_mT_20": r_hist_mT.reshape(20, 10).sum(axis=1).tolist(),
    }


def make_pythia(Q: float, settings: list, seed: int, hadron_level: bool = True, quarks: str = "1 2 3 4 5"):
    py = pythia8mc.Pythia("", False)
    py.readString("Print:quiet = on")
    py.readString("Beams:idA = 11")
    py.readString("Beams:idB = -11")
    py.readString(f"Beams:eCM = {Q:.6f}")
    py.readString("PDF:lepton = off")
    py.readString("WeakSingleBoson:ffbar2gmZ = on")
    py.readString("23:onMode = off")
    py.readString(f"23:onIfAny = {quarks}")
    py.readString(f"HadronLevel:all = {'on' if hadron_level else 'off'}")
    py.readString("Random:setSeed = on")
    py.readString(f"Random:seed = {seed}")
    for s in settings:
        py.readString(s)
    ok = py.init()
    if not ok:
        raise RuntimeError(f"Pythia init failed for Q={Q}, settings={settings}")
    return py


def bin_idx(val: float, edges: np.ndarray) -> int:
    # edges length M+1; returns -1 if out of range
    m = edges.shape[0] - 1
    if val < edges[0] or val >= edges[m]:
        return -1
    return int(np.searchsorted(edges, val, side="right") - 1)


def summarize_matrices(T_E, T_D, h_p, h_E, h_D, edges, n_ev):
    widths = np.diff(edges)
    # normalized densities (1/N) dN/dtau
    hp_d = h_p / (n_ev * widths)
    hE_d = h_E / (n_ev * widths)
    hD_d = h_D / (n_ev * widths)
    with np.errstate(divide="ignore", invalid="ignore"):
        c_E = np.where(h_p > 0, h_E / h_p, 1.0)
        c_D = np.where(h_p > 0, h_D / h_p, 1.0)
    return {
        "edges": edges.tolist(),
        "counts_p": h_p.astype(int).tolist(),
        "counts_E": h_E.astype(int).tolist(),
        "counts_D": h_D.astype(int).tolist(),
        "dens_p": hp_d.tolist(),
        "dens_E": hE_d.tolist(),
        "dens_D": hD_d.tolist(),
        "c_E": c_E.tolist(),
        "c_D": c_D.tolist(),
        "T_E": T_E.astype(int).tolist(),
        "T_D": T_D.astype(int).tolist(),
    }


def run_sample(
    Q: float,
    n_events: int,
    settings: list,
    seed: int,
    ds_grids: dict,
    checkpoints=None,
    visible_only: bool = False,
    also_visible_check: bool = False,
    do_soft: bool = False,
    hadron_level: bool = True,
    quarks: str = "1 2 3 4 5",
    d_repeats: int = 1,
):
    py = make_pythia(Q, settings, seed, hadron_level=hadron_level, quarks=quarks)
    rng = np.random.default_rng(seed + 1000003)

    edges_u = np.linspace(0.0, 0.50, 51)
    nu = 50
    T_E_u = np.zeros((nu, nu), dtype=np.int64)
    T_D_u = np.zeros((nu, nu), dtype=np.int64)
    h_p_u = np.zeros(nu, dtype=np.int64)
    h_E_u = np.zeros(nu, dtype=np.int64)
    h_D_u = np.zeros(nu, dtype=np.int64)
    h_vis_p = np.zeros(nu, dtype=np.int64) if also_visible_check else None
    h_vis_E = np.zeros(nu, dtype=np.int64) if also_visible_check else None
    h_vis_D = np.zeros(nu, dtype=np.int64) if also_visible_check else None

    # Exact dataset grids mapped to this energy
    ds_state = {}
    for key, edges in ds_grids.items():
        nb = len(edges) - 1
        ds_state[key] = {
            "edges": edges,
            "T_E": np.zeros((nb, nb), dtype=np.int64),
            "T_D": np.zeros((nb, nb), dtype=np.int64),
            "h_p": np.zeros(nb, dtype=np.int64),
            "h_E": np.zeros(nb, dtype=np.int64),
            "h_D": np.zeros(nb, dtype=np.int64),
        }

    # Shift accumulators in universal bins of tau_p
    sum_dE = np.zeros(nu, dtype=np.float64)
    sum_dD = np.zeros(nu, dtype=np.float64)
    sum_dE2 = np.zeros(nu, dtype=np.float64)
    sum_dD2 = np.zeros(nu, dtype=np.float64)
    cnt_p = np.zeros(nu, dtype=np.int64)

    tot_p = 0.0; tot_E = 0.0; tot_D = 0.0
    tot_dE_win = 0.0; tot_dD_win = 0.0; cnt_win = 0
    tau_min_w = 6.0 / Q

    soft_acc = np.zeros((3, 2, 10), dtype=np.float64)
    r_hist = np.zeros(200, dtype=np.float64)
    r_hist_mT = np.zeros(200, dtype=np.float64)

    # Preallocated buffers
    CAP = 512
    px = np.empty(CAP, dtype=np.float64)
    py_ = np.empty(CAP, dtype=np.float64)
    pz = np.empty(CAP, dtype=np.float64)
    E = np.empty(CAP, dtype=np.float64)
    m = np.empty(CAP, dtype=np.float64)
    pxE = np.empty(CAP, dtype=np.float64)
    pyE = np.empty(CAP, dtype=np.float64)
    pzE = np.empty(CAP, dtype=np.float64)
    pxD = np.empty(2 * CAP, dtype=np.float64)
    pyD = np.empty(2 * CAP, dtype=np.float64)
    pzD = np.empty(2 * CAP, dtype=np.float64)

    # Pre-generate random numbers in chunks
    CHUNK = 16384
    u1_buf = rng.random(CHUNK)
    u2_buf = rng.random(CHUNK)
    u_pos = 0

    chk_set = set(checkpoints) if checkpoints else set()
    chk_out = {}

    t0 = time.time()
    n_done = 0
    n_fail = 0
    # Parton-level only fast path
    if not hadron_level:
        while n_done < n_events:
            if not py.next():
                n_fail += 1
                continue
            ev = py.event
            n = 0
            for i in range(ev.size()):
                p = ev[i]
                if p.isFinal():
                    if n >= CAP:
                        break
                    px[n] = p.px(); py_[n] = p.py(); pz[n] = p.pz()
                    n += 1
            tau_p, _, _, _ = compute_thrust_numba(
                px, py_, pz, n, SEED_AXES_7, False, 0.0, 0.0, 1.0
            )
            tot_p += tau_p
            iu = int(tau_p * 100.0)
            if 0 <= iu < nu:
                h_p_u[iu] += 1
            n_done += 1
        return {
            "Q": Q,
            "n_events": n_done,
            "n_fail": n_fail,
            "mean_tau_parton": tot_p / n_done,
            "dens_parton": (h_p_u / (n_done * 0.01)).tolist(),
            "elapsed_s": time.time() - t0,
        }

    while n_done < n_events:
        if not py.next():
            n_fail += 1
            continue
        ev = py.event
        n = 0
        nv = 0
        for i in range(ev.size()):
            p = ev[i]
            if p.isFinal() and ((not visible_only) or p.isVisible()):
                if n >= CAP:
                    CAP *= 2
                    px = np.resize(px, CAP); py_ = np.resize(py_, CAP); pz = np.resize(pz, CAP)
                    E = np.resize(E, CAP); m = np.resize(m, CAP)
                    pxE = np.resize(pxE, CAP); pyE = np.resize(pyE, CAP); pzE = np.resize(pzE, CAP)
                    pxD = np.resize(pxD, 2 * CAP); pyD = np.resize(pyD, 2 * CAP); pzD = np.resize(pzD, 2 * CAP)
                px[n] = p.px(); py_[n] = p.py(); pz[n] = p.pz()
                E[n] = p.e(); m[n] = max(0.0, p.m())
                n += 1

        if u_pos + n * d_repeats + 16 > CHUNK:
            u1_buf = rng.random(CHUNK)
            u2_buf = rng.random(CHUNK)
            u_pos = 0
        u1 = u1_buf[u_pos:u_pos + n]
        u2 = u2_buf[u_pos:u_pos + n]
        u_pos += n

        tau_p, tau_E, tau_D = process_event_ped(
            px, py_, pz, E, m, n,
            u1, u2, pxE, pyE, pzE, pxD, pyD, pzD,
            SEED_AXES_7, SEED_AXES_5,
            do_soft, soft_acc, r_hist, r_hist_mT,
        )
        if d_repeats > 1:
            tD_sum = tau_D
            for _ in range(d_repeats - 1):
                u1r = u1_buf[u_pos:u_pos + n]; u2r = u2_buf[u_pos:u_pos + n]; u_pos += n
                _, _, tDr = process_event_ped(
                    px, py_, pz, E, m, n,
                    u1r, u2r, pxE, pyE, pzE, pxD, pyD, pzD,
                    SEED_AXES_7, SEED_AXES_5,
                    False, soft_acc, r_hist, r_hist_mT,
                )
                tD_sum += tDr
            tau_D = tD_sum / d_repeats

        tot_p += tau_p; tot_E += tau_E; tot_D += tau_D
        if tau_min_w <= tau_p < 0.15:
            tot_dE_win += (tau_E - tau_p)
            tot_dD_win += (tau_D - tau_p)
            cnt_win += 1

        ip = int(tau_p * 100.0)
        iE = int(tau_E * 100.0)
        iD = int(tau_D * 100.0)
        if 0 <= ip < nu:
            h_p_u[ip] += 1
            cnt_p[ip] += 1
            dE = tau_E - tau_p
            dD = tau_D - tau_p
            sum_dE[ip] += dE; sum_dE2[ip] += dE * dE
            sum_dD[ip] += dD; sum_dD2[ip] += dD * dD
        if 0 <= iE < nu:
            h_E_u[iE] += 1
        if 0 <= iD < nu:
            h_D_u[iD] += 1
        if 0 <= ip < nu and 0 <= iE < nu:
            T_E_u[ip, iE] += 1
        if 0 <= ip < nu and 0 <= iD < nu:
            T_D_u[ip, iD] += 1

        # Exact experimental dataset bins
        for key, st in ds_state.items():
            ed = st["edges"]
            jp = bin_idx(tau_p, ed)
            jE = bin_idx(tau_E, ed)
            jD = bin_idx(tau_D, ed)
            if jp >= 0:
                st["h_p"][jp] += 1
            if jE >= 0:
                st["h_E"][jE] += 1
            if jD >= 0:
                st["h_D"][jD] += 1
            if jp >= 0 and jE >= 0:
                st["T_E"][jp, jE] += 1
            if jp >= 0 and jD >= 0:
                st["T_D"][jp, jD] += 1

        if also_visible_check and n_done < 100000:
            nv = 0
            for i in range(ev.size()):
                p = ev[i]
                if p.isFinal() and p.isVisible():
                    px[nv] = p.px(); py_[nv] = p.py(); pz[nv] = p.pz()
                    E[nv] = p.e(); m[nv] = max(0.0, p.m())
                    nv += 1
            u1v = u1_buf[u_pos:u_pos + nv] if u_pos + nv < CHUNK else rng.random(nv)
            u2v = u2_buf[u_pos:u_pos + nv] if u_pos + nv < CHUNK else rng.random(nv)
            tpv, tEv, tDv = process_event_ped(
                px, py_, pz, E, m, nv, u1v, u2v, pxE, pyE, pzE, pxD, pyD, pzD,
                SEED_AXES_7, SEED_AXES_5, False, soft_acc, r_hist, r_hist_mT,
            )
            ipv = int(tpv * 100.0); iEv = int(tEv * 100.0); iDv = int(tDv * 100.0)
            if 0 <= ipv < nu: h_vis_p[ipv] += 1
            if 0 <= iEv < nu: h_vis_E[iEv] += 1
            if 0 <= iDv < nu: h_vis_D[iDv] += 1

        n_done += 1
        if n_done in chk_set:
            with np.errstate(divide="ignore", invalid="ignore"):
                cE_u = np.where(h_p_u > 0, h_E_u / h_p_u, 1.0)
                cD_u = np.where(h_p_u > 0, h_D_u / h_p_u, 1.0)
            chk_out[str(n_done)] = {
                "mean_tau_p": tot_p / n_done,
                "mean_tau_E": tot_E / n_done,
                "mean_tau_D": tot_D / n_done,
                "mean_dE_win": tot_dE_win / cnt_win if cnt_win > 0 else 0.0,
                "mean_dD_win": tot_dD_win / cnt_win if cnt_win > 0 else 0.0,
                "c_E_u_05_15": cE_u[5:15].tolist(),
                "c_D_u_05_15": cD_u[5:15].tolist(),
                "c_E_u_10_30": cE_u[10:30].tolist(),
                "c_D_u_10_30": cD_u[10:30].tolist(),
                "c_E_u_all": cE_u[:35].tolist(),
                "c_D_u_all": cD_u[:35].tolist(),
            }

    elapsed = time.time() - t0
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_dE_bin = np.where(cnt_p > 0, sum_dE / cnt_p, 0.0)
        mean_dD_bin = np.where(cnt_p > 0, sum_dD / cnt_p, 0.0)
        std_dE_bin = np.where(cnt_p > 0, np.sqrt(np.maximum(0.0, sum_dE2 / cnt_p - mean_dE_bin**2)), 0.0)
        std_dD_bin = np.where(cnt_p > 0, np.sqrt(np.maximum(0.0, sum_dD2 / cnt_p - mean_dD_bin**2)), 0.0)

    out = {
        "Q": Q,
        "n_events": n_done,
        "n_fail": n_fail,
        "elapsed_s": round(elapsed, 2),
        "ev_per_s": round(n_done / elapsed, 1),
        "mean_tau_p": tot_p / n_done,
        "mean_tau_E": tot_E / n_done,
        "mean_tau_D": tot_D / n_done,
        "mean_dE_win": tot_dE_win / cnt_win if cnt_win > 0 else 0.0,
        "mean_dD_win": tot_dD_win / cnt_win if cnt_win > 0 else 0.0,
        "mean_dE_bin": mean_dE_bin[:36].tolist(),
        "mean_dD_bin": mean_dD_bin[:36].tolist(),
        "std_dE_bin": std_dE_bin[:36].tolist(),
        "std_dD_bin": std_dD_bin[:36].tolist(),
        "univ_50": summarize_matrices(T_E_u, T_D_u, h_p_u, h_E_u, h_D_u, edges_u, n_done),
        "datasets": {},
    }
    for key, st in ds_state.items():
        out["datasets"][key] = summarize_matrices(
            st["T_E"], st["T_D"], st["h_p"], st["h_E"], st["h_D"], st["edges"], n_done
        )
    if chk_out:
        out["checkpoints"] = chk_out
    if also_visible_check:
        with np.errstate(divide="ignore", invalid="ignore"):
            cEv = np.where(h_vis_p > 0, h_vis_E / h_vis_p, 1.0)
            cDv = np.where(h_vis_p > 0, h_vis_D / h_vis_p, 1.0)
        out["visible_only_check"] = {
            "counts_p": h_vis_p.astype(int).tolist(),
            "counts_E": h_vis_E.astype(int).tolist(),
            "counts_D": h_vis_D.astype(int).tolist(),
            "c_E": cEv.tolist(),
            "c_D": cDv.tolist(),
        }
    if do_soft:
        soft_summary = {}
        for ic, pt_c in enumerate((1.0, 1.5, 2.0)):
            for iy, y_c in enumerate((1.0, 1.5)):
                a = soft_acc[ic, iy]
                if a[0] > 0:
                    soft_summary[f"pT<{pt_c}_y<{y_c}"] = {
                        "n_soft": float(a[0]),
                        "sum_mT": float(a[1]),
                        "sum_pT": float(a[2]),
                        "mean_r_uw": float(a[3] / a[0]),
                        "mean_r_mT": float(a[2] / a[1]),
                        "mean_dt_p": float(a[4] / a[0]),
                        "mean_dt_E": float(a[5] / a[0]),
                        "mean_dt_D": float(a[6] / a[0]),
                        "ratio_dtE_dtp": float(a[5] / a[4]) if a[4] > 0 else 0.0,
                        "ratio_dtD_dtp": float(a[6] / a[4]) if a[4] > 0 else 0.0,
                        "mean_pT": float(a[2] / a[0]),
                        "mean_m": float(a[8] / a[0]),
                    }
        out["soft_mst"] = {
            "direct_cuts": soft_summary,
            "r_elliptic_pT1.5_y1.0": compute_mst_ratios_from_rhist(r_hist, r_hist_mT),
        }
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--out", default="submission/PC-011665/data/pythia_migrations.json")
    ap.add_argument("--hepdata", default="submission/PC-011665/data/thrust_hepdata.json")
    args = ap.parse_args()

    # Warm up numba
    _px = np.array([1.0, -1.0]); _py = np.array([0.0, 0.0]); _pz = np.array([0.0, 0.0])
    _E = np.array([1.01, 1.01]); _m = np.array([0.14, 0.14])
    _u1 = np.array([0.3, 0.7]); _u2 = np.array([0.2, 0.8])
    _sa = np.zeros((3, 2, 10)); _rh = np.zeros(200); _rhm = np.zeros(200)
    process_event_ped(_px, _py, _pz, _E, _m, 2, _u1, _u2,
                      np.empty(2), np.empty(2), np.empty(2),
                      np.empty(4), np.empty(4), np.empty(4),
                      SEED_AXES_7, SEED_AXES_5, True, _sa, _rh, _rhm)

    with open(args.hepdata) as f:
        hd = json.load(f)["datasets"]

    Q_grid = [14.0, 22.0, 35.0, 44.0, 52.0, 66.0, 76.0, 84.0,
              91.2, 133.0, 161.0, 172.0, 183.0, 189.0, 200.0, 206.0]
    ds_map = {}
    ds_by_Q = {Q: {} for Q in Q_grid}
    for d in hd:
        key = f"{d['exp']}_{d['Q']}"
        Qn = min(Q_grid, key=lambda q: abs(q - d["Q"]))
        edges = np.array([b["tau_lo"] for b in d["bins"]] + [d["bins"][-1]["tau_hi"]], dtype=np.float64)
        ds_map[key] = Qn
        ds_by_Q[Qn][key] = edges

    t_all = time.time()
    if args.quick:
        res = run_sample(91.2, 5000, ["Tune:ee = 7"], 101, ds_by_Q[91.2],
                         checkpoints=[1000, 5000], do_soft=True, also_visible_check=True)
        print(f"QUICK 91.2: {res['n_events']} ev in {res['elapsed_s']}s ({res['ev_per_s']} ev/s)")
        print(f"  <tau_p>={res['mean_tau_p']:.6f}, <tau_E>={res['mean_tau_E']:.6f}, <tau_D>={res['mean_tau_D']:.6f}")
        print(f"  win dE={res['mean_dE_win']:.6f}, dD={res['mean_dD_win']:.6f}")
        print(f"  MST r_elliptic:", {k: round(v, 5) for k, v in res["soft_mst"]["r_elliptic_pT1.5_y1.0"].items() if isinstance(v, float)})
        print(f"  direct pT<1.5 y<1.0:", {k: round(v, 5) for k, v in res["soft_mst"]["direct_cuts"]["pT<1.5_y<1.0"].items()})
        return

    result = {
        "meta": {
            "generator": "pythia8mc 8.319.0",
            "default_tune": "Tune:ee = 7 (Monash 2013)",
            "process": "e+e- -> gamma*/Z0 -> qqbar (u,d,s,c,b), PDF:lepton=off",
            "particle_selection": "all final-state particles incl. neutrinos (p.isFinal())",
            "d_scheme": "isotropic 2-body massless decay per massive hadron (m > 1e-6 GeV), exact 4-momentum conservation",
            "dataset_Q_map": ds_map,
            "Q_grid": Q_grid,
        },
        "baseline": {},
        "parton_level": {},
        "systematics": {},
        "d_repeat_check": {},
    }

    # 1. Baseline Monash Tune:ee = 7 across all 16 energies
    print("=== BASELINE (Tune:ee = 7) ===", flush=True)
    for idx, Q in enumerate(Q_grid):
        if abs(Q - 91.2) < 0.01:
            nev = 500000
            chks = [50000, 100000, 200000, 500000]
            do_s = True
            vis_chk = True
        elif Q in (44.0, 189.0):
            nev = 200000
            chks = [50000, 200000]
            do_s = True
            vis_chk = False
        elif Q in (35.0, 66.0, 133.0, 161.0, 172.0, 200.0, 206.0):
            nev = 100000
            chks = None
            do_s = (Q in (35.0, 133.0, 206.0))
            vis_chk = False
        else:
            nev = 50000
            chks = None
            do_s = False
            vis_chk = False
        seed = 200000 + idx * 1009
        r = run_sample(
            Q, nev, ["Tune:ee = 7"], seed, ds_by_Q[Q],
            checkpoints=chks, do_soft=do_s, also_visible_check=vis_chk,
        )
        result["baseline"][f"{Q:.1f}"] = r
        print(f"  Q={Q:5.1f}  N={nev:6d}  {r['elapsed_s']:6.1f}s ({r['ev_per_s']:6.1f} ev/s)  "
              f"<p>={r['mean_tau_p']:.5f} <E>={r['mean_tau_E']:.5f} <D>={r['mean_tau_D']:.5f}  "
              f"dE_win={r['mean_dE_win']:+.5f} dD_win={r['mean_dD_win']:+.5f}", flush=True)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(result, f)

    # 2. Parton-level baseline (HadronLevel:all = off) at key energies
    print("=== PARTON LEVEL (HadronLevel:all = off) ===", flush=True)
    for idx, Q in enumerate([14.0, 22.0, 35.0, 44.0, 66.0, 91.2, 133.0, 161.0, 172.0, 189.0, 200.0, 206.0]):
        r = run_sample(Q, 50000, ["Tune:ee = 7"], 300000 + idx * 997, {}, hadron_level=False)
        result["parton_level"][f"{Q:.1f}"] = r
        b = result["baseline"][f"{Q:.1f}"]
        dt_h_p = b["mean_tau_p"] - r["mean_tau_parton"]
        print(f"  Q={Q:5.1f}  {r['elapsed_s']:5.1f}s  <part>={r['mean_tau_parton']:.5f}  "
              f"Q*(<p>-<part>)/2={0.5*Q*dt_h_p:.4f} GeV  Q*(<E>-<part>)/2={0.5*Q*(b['mean_tau_E']-r['mean_tau_parton']):.4f} GeV", flush=True)
    with open(args.out, "w") as f:
        json.dump(result, f)

    # 3. Pythia8 systematics at Q = 44.0, 91.2, 189.0 GeV
    print("=== SYSTEMATICS ===", flush=True)
    sys_defs = {
        "tune_aleph": (["Tune:ee = 2"], "1 2 3 4 5"),
        "tune_delphi": (["Tune:ee = 3"], "1 2 3 4 5"),
        "lund_mod": (["Tune:ee = 7", "StringZ:aLund = 0.80", "StringPT:sigma = 0.36"], "1 2 3 4 5"),
        "vincia": (["Tune:ee = 7", "PartonShowers:model = 2"], "1 2 3 4 5"),
        "limitTau0_10mm": (["Tune:ee = 7", "ParticleDecays:limitTau0 = on", "ParticleDecays:tau0Max = 10.0"], "1 2 3 4 5"),
        "udsc_only": (["Tune:ee = 7"], "1 2 3 4"),
    }
    for s_idx, (sname, (slist, qstr)) in enumerate(sys_defs.items()):
        result["systematics"][sname] = {}
        qs = [91.2] if sname == "udsc_only" else [44.0, 91.2, 189.0]
        for q_idx, Q in enumerate(qs):
            nev = 100000 if abs(Q - 91.2) < 0.01 else 50000
            seed = 400000 + s_idx * 10007 + q_idx * 991
            r = run_sample(
                Q, nev, slist, seed, ds_by_Q[Q],
                do_soft=(abs(Q - 91.2) < 0.01), quarks=qstr,
            )
            result["systematics"][sname][f"{Q:.1f}"] = r
            print(f"  {sname:15s} Q={Q:5.1f} N={nev:6d} {r['elapsed_s']:5.1f}s  "
                  f"dE_win={r['mean_dE_win']:+.5f} dD_win={r['mean_dD_win']:+.5f}", flush=True)

    # 4. D-scheme multi-decay check (1 vs 5 isotropic decays per hadron at Q=91.2)
    print("=== D-SCHEME 5-REPEAT CHECK ===", flush=True)
    rd5 = run_sample(91.2, 20000, ["Tune:ee = 7"], 500001, {}, d_repeats=5)
    result["d_repeat_check"] = {
        "n_events": rd5["n_events"],
        "d_repeats": 5,
        "mean_tau_p": rd5["mean_tau_p"],
        "mean_tau_D": rd5["mean_tau_D"],
        "mean_dD_win": rd5["mean_dD_win"],
        "c_D_u_05_15": rd5["univ_50"]["c_D"][5:15],
        "c_D_u_10_30": rd5["univ_50"]["c_D"][10:30],
    }
    print(f"  D(5 rep): <D>={rd5['mean_tau_D']:.5f} dD_win={rd5['mean_dD_win']:+.5f}", flush=True)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as f:
        json.dump(result, f)
    sz = os.path.getsize(args.out) / (1024 * 1024)
    print(f"WROTE {args.out} ({sz:.2f} MB) in {time.time() - t_all:.1f}s", flush=True)


if __name__ == "__main__":
    main()
