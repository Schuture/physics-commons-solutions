#!/usr/bin/env python3
"""
Download & extract standardized spherical + midplane-gravitational + cold-HI-kinematic
radial profiles from FIRE-2 public z=0 snapshots (Core, MHD+, Cosmic Ray suites)
into submission/PC-003198/data/fire2_meta.csv and fire2_profiles.csv.

Streams HDF5 files part-by-part (<2 GB RAM, 1 CPU thread) and deletes raw snapshots
immediately after extraction.
"""
import os
import sys
import re
import time
import shutil
import urllib.request
import h5py
import numpy as np
import pandas as pd
from numba import njit

G_KPC = 4.30091e-6  # kpc (km/s)^2 / Msun
KPC_M = 3.08567758e19
KMS_MS = 1e3
BASE_URL = 'https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core'


@njit
def compute_midplane_gr(pos_xyz, mass, r_eval, n_phi, eps2):
    """Azimuthal-mean midplane (z=0) inward radial gravitational acceleration g_R = -dPhi/dR in (km/s)^2/kpc."""
    n_r = len(r_eval)
    n_p = len(mass)
    g_out = np.zeros(n_r, dtype=np.float64)
    cos_p = np.empty(n_phi, dtype=np.float64)
    sin_p = np.empty(n_phi, dtype=np.float64)
    for m in range(n_phi):
        ang = 2.0 * np.pi * m / n_phi
        cos_p[m] = np.cos(ang)
        sin_p[m] = np.sin(ang)

    for j in range(n_r):
        R = r_eval[j]
        acc = 0.0
        for m in range(n_phi):
            ex = R * cos_p[m]
            ey = R * sin_p[m]
            ux = cos_p[m]
            uy = sin_p[m]
            s = 0.0
            for i in range(n_p):
                dx = ex - pos_xyz[i, 0]
                dy = ey - pos_xyz[i, 1]
                dz = -pos_xyz[i, 2]
                d2 = dx*dx + dy*dy + dz*dz + eps2
                inv_d3 = 1.0 / (d2 * np.sqrt(d2))
                s += mass[i] * (dx * ux + dy * uy) * inv_d3
            acc += s
        g_out[j] = G_KPC * acc / n_phi
    return g_out


def list_remote_files(url):
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    html = urllib.request.urlopen(req, timeout=20).read().decode('utf-8', errors='ignore')
    return re.findall(r'href=\"([^\"]+)\"', html)


def download_file(url, dst):
    if os.path.exists(dst) and os.path.getsize(dst) > 10000:
        return
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    tmp = dst + '.part'
    ret = os.system(f'curl -sL --retry 3 --max-time 600 -o "{tmp}" "{url}"')
    if ret != 0 or not os.path.exists(tmp) or os.path.getsize(tmp) < 10000:
        raise RuntimeError(f'Download failed: {url}')
    os.rename(tmp, dst)


def download_snapshot(rel_path, workdir):
    out_url = f'{BASE_URL}/{rel_path}/output/'
    entries = list_remote_files(out_url)
    snap_files = []
    if 'snapshot_600.hdf5' in entries:
        dst = os.path.join(workdir, 'snapshot_600.hdf5')
        download_file(out_url + 'snapshot_600.hdf5', dst)
        snap_files.append(dst)
    elif 'snapdir_600/' in entries:
        sub_entries = sorted(
            e for e in list_remote_files(out_url + 'snapdir_600/')
            if e.startswith('snapshot_600.') and e.endswith('.hdf5')
        )
        for e in sub_entries:
            dst = os.path.join(workdir, e)
            download_file(out_url + 'snapdir_600/' + e, dst)
            snap_files.append(dst)
    else:
        raise RuntimeError(f'No snapshot_600 in {out_url}')

    halo_file = None
    try:
        h_url = f'{BASE_URL}/{rel_path}/halo/rockstar_dm/catalog_hdf5/halo_600.hdf5'
        dst_h = os.path.join(workdir, 'halo_600.hdf5')
        download_file(h_url, dst_h)
        halo_file = dst_h
    except Exception:
        halo_file = None
    return snap_files, halo_file


def load_particles(snap_files, center_hint=None, r_cut=70.0):
    with h5py.File(snap_files[0], 'r') as f0:
        h = float(f0['Header'].attrs['HubbleParam'])
        a = float(f0['Header'].attrs['Time'])

    st_pos_list, st_m_list, st_vel_list = [], [], []
    for sf in snap_files:
        with h5py.File(sf, 'r') as f:
            if 'PartType4' in f and f['PartType4/Masses'].shape[0] > 0:
                p = f['PartType4/Coordinates'][:] * a / h
                m = f['PartType4/Masses'][:] * 1e10 / h
                v = f['PartType4/Velocities'][:] * np.sqrt(a)
                if center_hint is not None:
                    d = np.linalg.norm(p - center_hint, axis=1)
                    # Wide 400 kpc window in case MHD/CR halo drifted slightly from Core IC center
                    msk = d < 400.0
                    if msk.sum() >= 200:
                        p, m, v = p[msk], m[msk], v[msk]
                st_pos_list.append(p); st_m_list.append(m); st_vel_list.append(v)

    st_pos = np.concatenate(st_pos_list, axis=0)
    st_m = np.concatenate(st_m_list, axis=0)
    st_vel = np.concatenate(st_vel_list, axis=0)

    if center_hint is not None and np.sum(np.linalg.norm(st_pos - center_hint, axis=1) < 100.0) >= 100:
        c = np.array(center_hint, dtype=np.float64)
        radii_shrink = [100.0, 40.0, 15.0, 8.0, 4.0, 2.0, 1.0]
    else:
        c = np.median(st_pos, axis=0)
        radii_shrink = [500.0, 200.0, 80.0, 30.0, 12.0, 5.0, 2.0, 1.0]

    for rmax in radii_shrink:
        d = np.linalg.norm(st_pos - c, axis=1)
        msk = d < rmax
        if msk.sum() >= 50:
            c = np.average(st_pos[msk], axis=0, weights=st_m[msk])

    d_st = np.linalg.norm(st_pos - c, axis=1)
    m_st_cut = d_st < r_cut
    st_pos = (st_pos[m_st_cut] - c).astype(np.float64)
    st_m = st_m[m_st_cut].astype(np.float64)
    st_vel = st_vel[m_st_cut].astype(np.float64)

    r_st = np.linalg.norm(st_pos, axis=1)
    m_in = r_st < 5.0
    if m_in.sum() < 50:
        m_in = r_st < 15.0
    if m_in.sum() < 10:
        m_in = np.ones(len(st_m), dtype=bool)
    v_bulk = np.average(st_vel[m_in], axis=0, weights=st_m[m_in])
    st_vel -= v_bulk

    gas_pos_l, gas_m_l, gas_vel_l, gas_hi_l, gas_T_l = [], [], [], [], []
    dm_pos_l, dm_m_l = [], []
    for sf in snap_files:
        with h5py.File(sf, 'r') as f:
            if 'PartType0' in f and f['PartType0/Masses'].shape[0] > 0:
                p = f['PartType0/Coordinates'][:] * a / h - c
                r2 = np.sum(p*p, axis=1)
                msk = r2 < r_cut*r_cut
                if msk.any():
                    p = p[msk]
                    m = f['PartType0/Masses'][:][msk] * 1e10 / h
                    v = f['PartType0/Velocities'][:][msk] * np.sqrt(a) - v_bulk
                    nhi = f['PartType0/NeutralHydrogenAbundance'][:][msk]
                    u_int = f['PartType0/InternalEnergy'][:][msk]
                    ne = f['PartType0/ElectronAbundance'][:][msk]
                    Z = f['PartType0/Metallicity'][:][msk]
                    y_he = Z[:, 1] if Z.ndim == 2 and Z.shape[1] > 1 else np.full(len(m), 0.24)
                    z_met = Z[:, 0] if Z.ndim == 2 else Z
                    x_H = np.clip(1.0 - y_he - z_met, 0.5, 0.78)
                    mu = 4.0 / (1.0 + 3.0 * x_H + 4.0 * x_H * ne)
                    T_K = (2.0/3.0) * u_int * 1e10 * mu * (1.6726219e-24 / 1.380649e-16)
                    m_hi = m * x_H * nhi
                    gas_pos_l.append(p.astype(np.float64))
                    gas_m_l.append(m.astype(np.float64))
                    gas_vel_l.append(v.astype(np.float64))
                    gas_hi_l.append(m_hi.astype(np.float64))
                    gas_T_l.append(T_K.astype(np.float64))

            if 'PartType1' in f and f['PartType1/Masses'].shape[0] > 0:
                p = f['PartType1/Coordinates'][:] * a / h - c
                r2 = np.sum(p*p, axis=1)
                msk = r2 < r_cut*r_cut
                if msk.any():
                    dm_pos_l.append(p[msk].astype(np.float64))
                    dm_m_l.append((f['PartType1/Masses'][:][msk] * 1e10 / h).astype(np.float64))

    gas_pos = np.concatenate(gas_pos_l, axis=0) if gas_pos_l else np.zeros((0, 3))
    gas_m = np.concatenate(gas_m_l, axis=0) if gas_m_l else np.zeros(0)
    gas_vel = np.concatenate(gas_vel_l, axis=0) if gas_vel_l else np.zeros((0, 3))
    gas_hi = np.concatenate(gas_hi_l, axis=0) if gas_hi_l else np.zeros(0)
    gas_T = np.concatenate(gas_T_l, axis=0) if gas_T_l else np.zeros(0)
    dm_pos = np.concatenate(dm_pos_l, axis=0) if dm_pos_l else np.zeros((0, 3))
    dm_m = np.concatenate(dm_m_l, axis=0) if dm_m_l else np.zeros(0)
    return c, v_bulk, (st_pos, st_m, st_vel), (gas_pos, gas_m, gas_vel, gas_hi, gas_T), (dm_pos, dm_m)


def align_disk_frame(st_pos, st_m, st_vel, gas_pos, gas_vel, gas_hi, gas_T):
    r_g = np.linalg.norm(gas_pos, axis=1)
    m_cold = (r_g < 15.0) & (gas_T < 2e4) & (gas_hi > 0)
    if m_cold.sum() >= 200:
        L = np.sum(gas_hi[m_cold, None] * np.cross(gas_pos[m_cold], gas_vel[m_cold]), axis=0)
    else:
        r_s = np.linalg.norm(st_pos, axis=1)
        m_s = r_s < 15.0
        L = np.sum(st_m[m_s, None] * np.cross(st_pos[m_s], st_vel[m_s]), axis=0)
    z_hat = L / max(np.linalg.norm(L), 1e-30)
    ref = np.array([1.0, 0.0, 0.0]) if abs(z_hat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    x_hat = np.cross(ref, z_hat); x_hat /= np.linalg.norm(x_hat)
    y_hat = np.cross(z_hat, x_hat)
    return np.vstack([x_hat, y_hat, z_hat])


def downsample_conserving_mass(pos, mass, max_n=120000, seed=42):
    n = len(mass)
    if n <= max_n:
        return pos, mass
    rng = np.random.default_rng(seed)
    idx = rng.choice(n, size=max_n, replace=False)
    scale = float(n) / float(max_n)
    return np.ascontiguousarray(pos[idx]), np.ascontiguousarray(mass[idx] * scale)


def extract_one(tag, suite, feedback, rel_path, workroot, center_hint=None):
    t0 = time.time()
    workdir = os.path.join(workroot, tag)
    os.makedirs(workdir, exist_ok=True)
    snap_files, halo_file = download_snapshot(rel_path, workdir)
    if halo_file is not None and center_hint is None:
        try:
            with h5py.File(halo_file, 'r') as fh:
                hi = int(fh['host.index'][0])
                center_hint = np.array(fh['position'][hi], dtype=np.float64)
        except Exception:
            pass

    c, v_bulk, (st_pos, st_m, st_vel), (gas_pos, gas_m, gas_vel, gas_hi, gas_T), (dm_pos, dm_m) = load_particles(
        snap_files, center_hint=center_hint, r_cut=65.0
    )
    Rmat = align_disk_frame(st_pos, st_m, st_vel, gas_pos, gas_vel, gas_hi, gas_T)
    st_pos = st_pos @ Rmat.T; st_vel = st_vel @ Rmat.T
    gas_pos = gas_pos @ Rmat.T; gas_vel = gas_vel @ Rmat.T
    dm_pos = dm_pos @ Rmat.T

    r_grid = np.unique(np.concatenate([
        np.arange(0.25, 10.01, 0.25),
        np.arange(10.5, 25.01, 0.5),
        np.arange(26.0, 45.01, 1.0)
    ]))

    def sph_enc(pos, mass, r_eval):
        r = np.linalg.norm(pos, axis=1)
        idx = np.argsort(r)
        rs = r[idx]; mc = np.cumsum(mass[idx])
        return np.interp(r_eval, rs, mc, left=0.0, right=mc[-1] if len(mc) else 0.0)

    M_dm = sph_enc(dm_pos, dm_m, r_grid)
    M_st = sph_enc(st_pos, st_m, r_grid)
    M_gs = sph_enc(gas_pos, gas_m, r_grid)
    M_hi_he = sph_enc(gas_pos, 1.33 * gas_hi, r_grid)

    V_dm_sph = np.sqrt(G_KPC * M_dm / r_grid)
    V_st_sph = np.sqrt(G_KPC * M_st / r_grid)
    V_gs_sph = np.sqrt(G_KPC * M_gs / r_grid)
    V_hi_sph = np.sqrt(G_KPC * M_hi_he / r_grid)
    V_bar_sph = np.sqrt(V_st_sph**2 + V_gs_sph**2)
    V_bar_hi_sph = np.sqrt(V_st_sph**2 + V_hi_sph**2)
    V_tot_sph = np.sqrt(V_dm_sph**2 + V_bar_sph**2)

    # Exact midplane axisymmetric gravitational acceleration (keep ALL inner r<15kpc exact up to 200k!)
    def prep_force(pos, mass, max_in=200000, max_outer=100000, seed=42):
        r = np.linalg.norm(pos, axis=1)
        m_in = r < 15.0
        m_out = ~m_in
        p_in, w_in = pos[m_in], mass[m_in]
        p_out, w_out = pos[m_out], mass[m_out]
        if len(w_in) > max_in:
            p_in, w_in = downsample_conserving_mass(p_in, w_in, max_in, seed=seed)
        if len(w_out) > max_outer:
            p_out, w_out = downsample_conserving_mass(p_out, w_out, max_outer, seed=seed+1)
        return np.ascontiguousarray(np.vstack([p_in, p_out])), np.ascontiguousarray(np.concatenate([w_in, w_out]))

    eps2 = 0.06 ** 2
    p_dm_f, w_dm_f = prep_force(dm_pos, dm_m, max_in=200000, max_outer=100000, seed=11)
    p_st_f, w_st_f = prep_force(st_pos, st_m, max_in=200000, max_outer=80000, seed=22)
    p_gs_f, w_gs_f = prep_force(gas_pos, gas_m, max_in=200000, max_outer=80000, seed=33)
    p_hi_f, w_hi_f = prep_force(gas_pos[gas_hi > 0], (1.33 * gas_hi)[gas_hi > 0], max_in=200000, max_outer=80000, seed=44)

    conv = (KMS_MS ** 2) / KPC_M
    g_dm_mid_si = compute_midplane_gr(p_dm_f, w_dm_f, r_grid, 8, eps2) * conv
    g_st_mid_si = compute_midplane_gr(p_st_f, w_st_f, r_grid, 8, eps2) * conv
    g_gs_mid_si = compute_midplane_gr(p_gs_f, w_gs_f, r_grid, 8, eps2) * conv
    g_hi_mid_si = compute_midplane_gr(p_hi_f, w_hi_f, r_grid, 8, eps2) * conv
    g_bar_mid_si = g_st_mid_si + g_gs_mid_si
    g_bar_hi_mid_si = g_st_mid_si + g_hi_mid_si
    g_tot_mid_si = g_dm_mid_si + g_bar_mid_si

    # Cold HI gas kinematics + 2D surface densities in cylindrical annuli
    R_gas = np.hypot(gas_pos[:, 0], gas_pos[:, 1])
    z_gas = np.abs(gas_pos[:, 2])
    phi_gas = np.arctan2(gas_pos[:, 1], gas_pos[:, 0])
    v_R_gas = gas_vel[:, 0] * np.cos(phi_gas) + gas_vel[:, 1] * np.sin(phi_gas)
    v_phi_gas = -gas_vel[:, 0] * np.sin(phi_gas) + gas_vel[:, 1] * np.cos(phi_gas)
    v_z_gas = gas_vel[:, 2]
    cold_mask = (gas_T < 2e4) & (gas_hi > 0)

    R_st = np.hypot(st_pos[:, 0], st_pos[:, 1])
    z_st = np.abs(st_pos[:, 2])

    edges = np.empty(len(r_grid) + 1)
    edges[1:-1] = 0.5 * (r_grid[:-1] + r_grid[1:])
    edges[0] = max(0.05, r_grid[0] - 0.5 * (r_grid[1] - r_grid[0]))
    edges[-1] = r_grid[-1] + 0.5 * (r_grid[-1] - r_grid[-2])

    v_phi_hi = np.full(len(r_grid), np.nan)
    v_R_hi = np.full(len(r_grid), np.nan)
    sig_phi_hi = np.full(len(r_grid), np.nan)
    sig_R_hi = np.full(len(r_grid), np.nan)
    sig_z_hi = np.full(len(r_grid), np.nan)
    n_hi_bin = np.zeros(len(r_grid), dtype=int)
    Sigma_st = np.zeros(len(r_grid))
    Sigma_hi = np.zeros(len(r_grid))

    def w_median(vals, wts):
        order = np.argsort(vals)
        v = vals[order]; w = wts[order]
        cw = np.cumsum(w) / np.sum(w)
        return float(np.interp(0.5, cw, v))

    for j, r in enumerate(r_grid):
        area_pc2 = np.pi * ((edges[j+1]*1e3)**2 - (edges[j]*1e3)**2)
        ms = (R_st >= edges[j]) & (R_st < edges[j+1]) & (z_st < 10.0)
        Sigma_st[j] = np.sum(st_m[ms]) / area_pc2
        mh_proj = (R_gas >= edges[j]) & (R_gas < edges[j+1]) & (z_gas < 10.0)
        Sigma_hi[j] = np.sum(1.33 * gas_hi[mh_proj]) / area_pc2

        zmax = max(2.0, 0.25 * r)
        mg = cold_mask & (R_gas >= edges[j]) & (R_gas < edges[j+1]) & (z_gas < zmax)
        n_hi_bin[j] = int(mg.sum())
        if n_hi_bin[j] >= 15:
            w = gas_hi[mg]
            wsum = np.sum(w)
            vp = v_phi_gas[mg]; vr = v_R_gas[mg]; vz = v_z_gas[mg]
            v_phi_hi[j] = w_median(vp, w)
            v_R_hi[j] = np.sum(w * vr) / wsum
            mean_vp = np.sum(w * vp) / wsum
            sig_phi_hi[j] = np.sqrt(np.sum(w * (vp - mean_vp)**2) / wsum)
            sig_R_hi[j] = np.sqrt(np.sum(w * (vr - v_R_hi[j])**2) / wsum)
            mean_vz = np.sum(w * vz) / wsum
            sig_z_hi[j] = np.sqrt(np.sum(w * (vz - mean_vz)**2) / wsum)

    m_st_30 = float(np.interp(30.0, r_grid, M_st))
    m_gs_30 = float(np.interp(30.0, r_grid, M_gs))
    m_hi_30 = float(np.interp(30.0, r_grid, M_hi_he))
    r_half_st = float(np.interp(0.5 * m_st_30, M_st, r_grid))
    r_90_st = float(np.interp(0.9 * m_st_30, M_st, r_grid))
    Sigma_eff_st = (0.5 * m_st_30) / (np.pi * (r_half_st * 1e3) ** 2)

    m_k = cold_mask & (R_gas < 15.0) & (z_gas < 3.0)
    if m_k.sum() > 50:
        ke_tot = np.sum(gas_hi[m_k] * np.sum(gas_vel[m_k]**2, axis=1))
        ke_co = np.sum(gas_hi[m_k] * (np.maximum(v_phi_gas[m_k], 0.0)**2))
        kappa_gas = float(ke_co / max(ke_tot, 1e-30))
    else:
        kappa_gas = np.nan

    phi_s = np.arctan2(st_pos[:, 1], st_pos[:, 0])
    v_phi_s = -st_vel[:, 0] * np.sin(phi_s) + st_vel[:, 1] * np.cos(phi_s)
    ms_k = (np.linalg.norm(st_pos, axis=1) < 15.0)
    ke_st = np.sum(st_m[ms_k] * np.sum(st_vel[ms_k]**2, axis=1))
    ke_st_co = np.sum(st_m[ms_k] * (np.maximum(v_phi_s[ms_k], 0.0)**2))
    kappa_star = float(ke_st_co / max(ke_st, 1e-30))

    r_mid = 0.5 * (r_grid[:-1] + r_grid[1:])
    dM = np.diff(M_dm) / np.diff(r_grid)
    rho = np.maximum(dM / (4.0 * np.pi * r_mid**2), 1e-30)
    def slope_in(rlo, rhi):
        mm = (r_mid >= rlo) & (r_mid <= rhi) & (dM > 0)
        return float(np.polyfit(np.log10(r_mid[mm]), np.log10(rho[mm]), 1)[0]) if mm.sum() >= 3 else np.nan
    gamma_05_2 = slope_in(0.5, 2.0)
    gamma_1_3 = slope_in(1.0, 3.0)

    r_flat_lo = max(2.0 * r_half_st, 4.0)
    r_flat_hi = min(35.0, max(5.0 * r_half_st, 15.0))
    m_flat = (r_grid >= r_flat_lo) & (r_grid <= r_flat_hi)
    v_flat = float(np.median(V_tot_sph[m_flat]))

    meta = {
        'sim_suite': suite, 'feedback': feedback, 'galaxy_id': tag, 'halo_base': tag.split('_')[0],
        'center_x': float(c[0]), 'center_y': float(c[1]), 'center_z': float(c[2]),
        'M_star_30': m_st_30, 'M_gas_30': m_gs_30, 'M_HIHe_30': m_hi_30,
        'M_bar_30': m_st_30 + m_gs_30, 'M_bar_HI_30': m_st_30 + m_hi_30,
        'f_gas_30': m_hi_30 / max(m_st_30 + m_hi_30, 1.0),
        'R_eff_star': r_half_st, 'R_90_star': r_90_st, 'Sigma_eff_star': Sigma_eff_st,
        'V_max': float(V_tot_sph.max()), 'V_flat': v_flat,
        'kappa_gas': kappa_gas, 'kappa_star': kappa_star,
        'gamma_dm_05_2kpc': gamma_05_2, 'gamma_dm_1_3kpc': gamma_1_3,
        'n_star_65': int(len(st_m)), 'n_gas_65': int(len(gas_m)), 'n_dm_65': int(len(dm_m)),
    }

    rows = []
    for j, r in enumerate(r_grid):
        rows.append({
            'sim_suite': suite, 'feedback': feedback, 'galaxy_id': tag, 'halo_base': tag.split('_')[0],
            'r_kpc': round(float(r), 4),
            'V_tot_sph': float(V_tot_sph[j]), 'V_bar_sph': float(V_bar_sph[j]),
            'V_bar_hi_sph': float(V_bar_hi_sph[j]), 'V_dm_sph': float(V_dm_sph[j]),
            'V_star_sph': float(V_st_sph[j]), 'V_gas_sph': float(V_gs_sph[j]), 'V_hi_sph': float(V_hi_sph[j]),
            'g_tot_sph': float((V_tot_sph[j] * KMS_MS)**2 / (r * KPC_M)),
            'g_bar_sph': float((V_bar_sph[j] * KMS_MS)**2 / (r * KPC_M)),
            'g_bar_hi_sph': float((V_bar_hi_sph[j] * KMS_MS)**2 / (r * KPC_M)),
            'g_tot_mid': float(g_tot_mid_si[j]), 'g_bar_mid': float(g_bar_mid_si[j]),
            'g_bar_hi_mid': float(g_bar_hi_mid_si[j]), 'g_dm_mid': float(g_dm_mid_si[j]),
            'g_star_mid': float(g_st_mid_si[j]), 'g_gas_mid': float(g_gs_mid_si[j]), 'g_hi_mid': float(g_hi_mid_si[j]),
            'V_phi_HI': float(v_phi_hi[j]) if np.isfinite(v_phi_hi[j]) else np.nan,
            'V_R_HI': float(v_R_hi[j]) if np.isfinite(v_R_hi[j]) else np.nan,
            'sigma_phi_HI': float(sig_phi_hi[j]) if np.isfinite(sig_phi_hi[j]) else np.nan,
            'sigma_R_HI': float(sig_R_hi[j]) if np.isfinite(sig_R_hi[j]) else np.nan,
            'sigma_z_HI': float(sig_z_hi[j]) if np.isfinite(sig_z_hi[j]) else np.nan,
            'N_HI_bin': int(n_hi_bin[j]),
            'Sigma_star': float(Sigma_st[j]), 'Sigma_HIHe': float(Sigma_hi[j]),
            'M_star_enc': float(M_st[j]), 'M_gas_enc': float(M_gs[j]),
            'M_HIHe_enc': float(M_hi_he[j]), 'M_dm_enc': float(M_dm[j]),
        })

    shutil.rmtree(workdir, ignore_errors=True)
    dt = time.time() - t0
    print(f'[OK] {tag:12s} ({feedback:10s}) M*={m_st_30:.2e} MHI={m_hi_30:.2e} Reff={r_half_st:.2f} Vflat={v_flat:.1f} k_g={kappa_gas:.2f} gam={gamma_05_2:.2f} ({dt:.1f}s)', flush=True)
    return meta, rows, c


def main():
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    workroot = './.tmp/fire2_snap'
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(workroot, exist_ok=True)

    # 5 exact matched-IC 3-way feedback triplets (m11i, m11h, m11d, m11b, m12i) + 3 additional Core disks (m11e, m12f, m12r)
    jobs = [
        ('m11i_core', 'FIRE2_Core', 'bursty_SN', 'm11i_res7100'),
        ('m11i_mhd',  'FIRE2_MHD',  'MHD',       'mhd/m11i_res7100'),
        ('m11i_cr',   'FIRE2_CR',   'CR_diff',   'cosmic_ray/m11i_res7100'),
        ('m11h_core', 'FIRE2_Core', 'bursty_SN', 'm11h_res7100'),
        ('m11h_mhd',  'FIRE2_MHD',  'MHD',       'mhd/m11h_res7100'),
        ('m11h_cr',   'FIRE2_CR',   'CR_diff',   'cosmic_ray/m11h_res7100'),
        ('m11d_core', 'FIRE2_Core', 'bursty_SN', 'm11d_res7100'),
        ('m11d_mhd',  'FIRE2_MHD',  'MHD',       'mhd/m11d_res7100'),
        ('m11d_cr',   'FIRE2_CR',   'CR_diff',   'cosmic_ray/m11d_res7100'),
        ('m11b_core', 'FIRE2_Core', 'bursty_SN', 'm11b_res2100'),
        ('m11b_mhd',  'FIRE2_MHD',  'MHD',       'mhd/m11b_res2100'),
        ('m11b_cr',   'FIRE2_CR',   'CR_diff',   'cosmic_ray/m11b_res2100'),
        ('m11e_core', 'FIRE2_Core', 'bursty_SN', 'm11e_res7100'),
        ('m12i_core', 'FIRE2_Core', 'bursty_SN', 'm12i_res7100'),
        ('m12i_mhd',  'FIRE2_MHD',  'MHD',       'mhd/m12i_res7100'),
        ('m12i_cr',   'FIRE2_CR',   'CR_diff',   'cosmic_ray/m12i_res7100'),
        ('m12f_core', 'FIRE2_Core', 'bursty_SN', 'm12f_res7100'),
        ('m12r_core', 'FIRE2_Core', 'bursty_SN', 'm12r_res7100'),
    ]

    meta_path = os.path.join(outdir, 'fire2_meta.csv')
    prof_path = os.path.join(outdir, 'fire2_profiles.csv')
    all_meta, all_rows, done_tags, core_centers = [], [], set(), {}

    # Resume support if already partially extracted
    if os.path.exists(meta_path) and os.path.exists(prof_path):
        dm = pd.read_csv(meta_path); dp = pd.read_csv(prof_path)
        all_meta = dm.to_dict('records'); all_rows = dp.to_dict('records')
        done_tags = set(dm['galaxy_id'])
        for r in all_meta:
            if r['galaxy_id'].endswith('_core'):
                core_centers[r['halo_base']] = np.array([r['center_x'], r['center_y'], r['center_z']])

    for tag, suite, fb, rel in jobs:
        if tag in done_tags:
            print(f'[SKIP] {tag} already extracted', flush=True)
            continue
        base = tag.split('_')[0]
        hint = core_centers.get(base, None)
        try:
            meta, rows, c = extract_one(tag, suite, fb, rel, workroot, center_hint=hint)
            if tag.endswith('_core'):
                core_centers[base] = c
            all_meta.append(meta)
            all_rows.extend(rows)
            pd.DataFrame(all_meta).to_csv(meta_path, index=False)
            pd.DataFrame(all_rows).to_csv(prof_path, index=False)
        except Exception as e:
            print(f'[ERR] {tag}: {e}', flush=True)
    print(f'DONE: total {len(all_meta)} FIRE-2 galaxies saved to {meta_path}', flush=True)


if __name__ == '__main__':
    main()
