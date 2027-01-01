#!/usr/bin/env python3
"""
Extract FIRE-2 Public Data Release 2 (DR2) z = 0 cosmological zoom-in disk galaxy
profiles (spherical potential, exact midplane disk+halo gravity, cold HI kinematics)
and metadata into data/fire2_profiles.csv and data/fire2_meta.csv.

Data provenance & galaxy selection
----------------------------------
- Simulation suite: FIRE-2 cosmological zoom-in simulations (Hopkins et al. 2018,
  MNRAS 480, 800, arXiv:1702.06148; Wetzel et al. 2023, ApJS 265, 44, arXiv:2202.06969;
  FIRE-2 Public Data Release 2, Wetzel et al. 2025, arXiv:2508.06608).
- Public repository: Flatiron Institute FlatHUB (http://flathub.flatironinstitute.org/fire),
  direct HTTPS mirror: https://users.flatironinstitute.org/~mgrudic/fire2_public_release/
- Exact input snapshots: z = 0 (snapshot 600: single-file snapshot_600.hdf5 or
  4-part snapdir_600/snapshot_600.{0..3}.hdf5) for 18 galaxies across 3 physics suites:
    * FIRE2_Core (8 disks; bursty SN feedback):
        m11b_res2100, m11d_res7100, m11e_res7100, m11h_res7100, m11i_res7100,
        m12i_res7100, m12f_res7100, m12r_res7100
    * FIRE2_MHD (5 disks; MHD + anisotropic conduction & viscosity):
        m11b_res2100, m11d_res7100, m11h_res7100, m11i_res7100, m12i_res7100
    * FIRE2_CR (5 disks; constant-diffusion cosmic rays):
        m11b_res2100, m11d_res7100, m11h_res7100, m11i_res7100, m12i_res7100
- Galaxy selection:
    Isolated SMC/LMC-mass (m11) and Milky-Way-mass (m12) z = 0 disks from FIRE-2 DR2
    spanning M_bar,HI(r<=30 kpc) in [4.2e8, 1.26e11] Msun and V_flat in [60, 248] km/s
    (matching the SPARC disk velocity range; excluding ultra-faint m09/m10 dwarfs,
    Local-Group paired ELVIS runs, and additional high-particle-count halos not
    downloaded), together with matched MHD+ and Cosmic-Ray physics resimulations of
    the same 5 halos (m11b, m11d, m11h, m11i, m12i) for controlled feedback comparisons.

Usage
-----
  # Download and extract a single verification galaxy (e.g., m11i_core or m11i_mhd):
  python3 extract_fire2_profiles.py --raw-dir ./raw_fire2 --out-dir ./tmp_out \
      --galaxies m11i_core --download --verify-against ./data

  # Extract all 18 galaxies from locally downloaded DR2 snapshot_600 files:
  python3 extract_fire2_profiles.py --raw-dir ./raw_fire2 --out-dir ./data
"""
import os
import glob
import math
import argparse
import urllib.request
import numpy as np
import pandas as pd
import h5py

G_KPC = 4.30091e-6         # kpc (km/s)^2 / Msun
KPC_M = 3.08567758e19      # m / kpc
ACC_CONV = 1e6 / KPC_M     # (km/s)^2 / kpc -> m / s^2
M_PROTON_G = 1.6726219e-24
K_BOLTZ_CGS = 1.380649e-16

BASE_URL = 'https://users.flatironinstitute.org/~mgrudic/fire2_public_release/'

# Exact manifest of all 18 FIRE-2 DR2 z = 0 (snapshot 600) inputs
FIRE2_MANIFEST = [
    # (galaxy_id, sim_suite, feedback, halo_base, rel_output_dir, n_files)
    ('m11i_core', 'FIRE2_Core', 'bursty_SN', 'm11i', 'core/m11i_res7100/output', 1),
    ('m11i_mhd',  'FIRE2_MHD',  'MHD',       'm11i', 'core/mhd/m11i_res7100/output', 4),
    ('m11i_cr',   'FIRE2_CR',   'CR_diff',   'm11i', 'core/cosmic_ray/m11i_res7100/output', 4),
    ('m11h_core', 'FIRE2_Core', 'bursty_SN', 'm11h', 'core/m11h_res7100/output', 1),
    ('m11h_mhd',  'FIRE2_MHD',  'MHD',       'm11h', 'core/mhd/m11h_res7100/output', 1),
    ('m11h_cr',   'FIRE2_CR',   'CR_diff',   'm11h', 'core/cosmic_ray/m11h_res7100/output', 1),
    ('m11d_core', 'FIRE2_Core', 'bursty_SN', 'm11d', 'core/m11d_res7100/output', 1),
    ('m11d_mhd',  'FIRE2_MHD',  'MHD',       'm11d', 'core/mhd/m11d_res7100/output', 1),
    ('m11d_cr',   'FIRE2_CR',   'CR_diff',   'm11d', 'core/cosmic_ray/m11d_res7100/output', 1),
    ('m11b_core', 'FIRE2_Core', 'bursty_SN', 'm11b', 'core/m11b_res2100/output', 1),
    ('m11b_mhd',  'FIRE2_MHD',  'MHD',       'm11b', 'core/mhd/m11b_res2100/output', 1),
    ('m11b_cr',   'FIRE2_CR',   'CR_diff',   'm11b', 'core/cosmic_ray/m11b_res2100/output', 1),
    ('m11e_core', 'FIRE2_Core', 'bursty_SN', 'm11e', 'core/m11e_res7100/output', 1),
    ('m12i_core', 'FIRE2_Core', 'bursty_SN', 'm12i', 'core/m12i_res7100/output', 4),
    ('m12i_mhd',  'FIRE2_MHD',  'MHD',       'm12i', 'core/mhd/m12i_res7100/output', 4),
    ('m12i_cr',   'FIRE2_CR',   'CR_diff',   'm12i', 'core/cosmic_ray/m12i_res7100/output', 4),
    ('m12f_core', 'FIRE2_Core', 'bursty_SN', 'm12f', 'core/m12f_res7100/output', 4),
    ('m12r_core', 'FIRE2_Core', 'bursty_SN', 'm12r', 'core/m12r_res7100/output', 4),
]

# 90-point piecewise radial grid (0.25 to 45.0 kpc)
R_GRID = np.concatenate([
    np.arange(0.25, 10.01, 0.25),
    np.arange(10.5, 25.01, 0.5),
    np.arange(26.0, 45.01, 1.0),
])


def make_bin_edges(r_grid):
    edges = np.empty(len(r_grid) + 1, dtype=np.float64)
    edges[1:-1] = 0.5 * (r_grid[:-1] + r_grid[1:])
    edges[0] = max(0.0, r_grid[0] - 0.5 * (r_grid[1] - r_grid[0]))
    edges[-1] = r_grid[-1] + 0.5 * (r_grid[-1] - r_grid[-2])
    return edges


def snapshot_local_paths(raw_dir, gid, n_files):
    gdir = os.path.join(raw_dir, gid)
    if n_files == 1:
        return [os.path.join(gdir, 'snapshot_600.hdf5')]
    return [os.path.join(gdir, f'snapshot_600.{i}.hdf5') for i in range(n_files)]


def download_snapshot(raw_dir, gid, rel_out_dir, n_files):
    gdir = os.path.join(raw_dir, gid)
    os.makedirs(gdir, exist_ok=True)
    if n_files == 1:
        dst = os.path.join(gdir, 'snapshot_600.hdf5')
        if not (os.path.exists(dst) and os.path.getsize(dst) > 0):
            url = f'{BASE_URL}{rel_out_dir}/snapshot_600.hdf5'
            print(f'Downloading {url} -> {dst}', flush=True)
            urllib.request.urlretrieve(url, dst)
    else:
        for i in range(n_files):
            dst = os.path.join(gdir, f'snapshot_600.{i}.hdf5')
            if not (os.path.exists(dst) and os.path.getsize(dst) > 0):
                url = f'{BASE_URL}{rel_out_dir}/snapdir_600/snapshot_600.{i}.hdf5'
                print(f'Downloading {url} -> {dst}', flush=True)
                urllib.request.urlretrieve(url, dst)


def find_shrinking_sphere_center(xs, ms, r_start=500.0, r_min=0.5, factor=0.5):
    """Iterative shrinking-sphere stellar center-of-mass."""
    c = np.median(xs, axis=0)
    r = r_start
    while r >= r_min:
        d = np.linalg.norm(xs - c, axis=1)
        sel = d < r
        if int(sel.sum()) < 50:
            break
        c = np.average(xs[sel], axis=0, weights=ms[sel])
        r *= factor
    return c


def load_fire2_cutout(snap_paths, r_cut=65.0, forced_center=None):
    """
    Stream single-file or multi-file GIZMO HDF5 snapshot_600 and retain particles
    within r < r_cut physical kpc of the shrinking-sphere stellar center.
    """
    # Pass 1: read star coordinates & masses to locate galaxy center
    xs_all, ms_all = [], []
    h = None
    for p in snap_paths:
        with h5py.File(p, 'r') as f:
            if h is None:
                h = float(f['Header'].attrs['HubbleParam'])
            if 'PartType4' in f and f['PartType4/Coordinates'].shape[0] > 0:
                xs_all.append(f['PartType4/Coordinates'][:].astype(np.float64) / h)
                ms_all.append(f['PartType4/Masses'][:].astype(np.float64) * 1e10 / h)
    xs_cat = np.vstack(xs_all)
    ms_cat = np.concatenate(ms_all)
    center = np.asarray(forced_center, dtype=np.float64) if forced_center is not None else find_shrinking_sphere_center(xs_cat, ms_cat)
    del xs_all, ms_all, xs_cat, ms_cat

    # Pass 2: stream PartType0 (gas), PartType1 (high-res DM), PartType4 (stars) inside r_cut
    out = {k: [] for k in [
        'xs', 'ms', 'vs', 'xg', 'mg', 'vg', 'nhi', 'z_tot', 'y_he', 'ie', 'xe', 'xd', 'md'
    ]}
    for p in snap_paths:
        with h5py.File(p, 'r') as f:
            # Stars (PartType4)
            if 'PartType4' in f and f['PartType4/Coordinates'].shape[0] > 0:
                x = f['PartType4/Coordinates'][:].astype(np.float64) / h - center
                sel = np.sum(x * x, axis=1) < (r_cut ** 2)
                if np.any(sel):
                    out['xs'].append(x[sel])
                    out['ms'].append(f['PartType4/Masses'][:][sel].astype(np.float64) * 1e10 / h)
                    out['vs'].append(f['PartType4/Velocities'][:][sel].astype(np.float64))
            # Gas (PartType0)
            if 'PartType0' in f and f['PartType0/Coordinates'].shape[0] > 0:
                x = f['PartType0/Coordinates'][:].astype(np.float64) / h - center
                sel = np.sum(x * x, axis=1) < (r_cut ** 2)
                if np.any(sel):
                    out['xg'].append(x[sel])
                    out['mg'].append(f['PartType0/Masses'][:][sel].astype(np.float64) * 1e10 / h)
                    out['vg'].append(f['PartType0/Velocities'][:][sel].astype(np.float64))
                    out['nhi'].append(f['PartType0/NeutralHydrogenAbundance'][:][sel].astype(np.float64))
                    met = f['PartType0/Metallicity'][:][sel].astype(np.float64)
                    out['z_tot'].append(met[:, 0])
                    out['y_he'].append(met[:, 1])
                    out['ie'].append(f['PartType0/InternalEnergy'][:][sel].astype(np.float64))
                    out['xe'].append(f['PartType0/ElectronAbundance'][:][sel].astype(np.float64))
            # High-res DM (PartType1)
            if 'PartType1' in f and f['PartType1/Coordinates'].shape[0] > 0:
                x = f['PartType1/Coordinates'][:].astype(np.float64) / h - center
                sel = np.sum(x * x, axis=1) < (r_cut ** 2)
                if np.any(sel):
                    out['xd'].append(x[sel])
                    out['md'].append(f['PartType1/Masses'][:][sel].astype(np.float64) * 1e10 / h)

    res = {'center': center, 'h': h}
    for k in ['xs', 'vs', 'xg', 'vg', 'xd']:
        res[k] = np.vstack(out[k]) if out[k] else np.zeros((0, 3), dtype=np.float64)
    for k in ['ms', 'mg', 'nhi', 'z_tot', 'y_he', 'ie', 'xe', 'md']:
        res[k] = np.concatenate(out[k]) if out[k] else np.zeros(0, dtype=np.float64)
    return res


def weighted_median(values, weights):
    if len(values) == 0 or np.sum(weights) <= 0.0:
        return np.nan
    idx = np.argsort(values)
    v = values[idx]
    w = weights[idx]
    cdf = (np.cumsum(w) - 0.5 * w) / np.sum(w)
    return float(np.interp(0.5, cdf, v))


def compute_midplane_gravity(pos, mass, r_eval, n_phi=8, eps=0.05, max_particles=None, seed=42, chunk_size=200000):
    """
    Direct 3D Plummer-softened (eps = 0.05 kpc) inward radial acceleration in the
    z = 0 disk midplane averaged over n_phi equally spaced azimuths.
    """
    n_p = len(mass)
    if n_p == 0:
        return np.zeros(len(r_eval), dtype=np.float64)
    if max_particles is not None and n_p > max_particles:
        rng = np.random.default_rng(seed)
        idx = rng.choice(n_p, size=max_particles, replace=False)
        pos_u = pos[idx].astype(np.float32)
        mass_u = (mass[idx] * (n_p / float(max_particles))).astype(np.float32)
    else:
        pos_u = pos.astype(np.float32)
        mass_u = mass.astype(np.float32)

    phis = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    cos_p = np.cos(phis).astype(np.float32)
    sin_p = np.sin(phis).astype(np.float32)
    eps2 = np.float32(eps * eps)

    # Accumulate in chunks over particles to keep memory bounded (<200 MB)
    acc = np.zeros(len(r_eval), dtype=np.float64)
    n_u = len(mass_u)
    for start in range(0, n_u, chunk_size):
        end = min(start + chunk_size, n_u)
        x = pos_u[start:end, 0]
        y = pos_u[start:end, 1]
        z2 = pos_u[start:end, 2] ** 2 + eps2
        m = mass_u[start:end]
        for i, R in enumerate(r_eval):
            Rf = np.float32(R)
            s_val = 0.0
            for j in range(n_phi):
                c = cos_p[j]; s = sin_p[j]
                dx = Rf * c - x
                dy = Rf * s - y
                inv_r3 = (dx * dx + dy * dy + z2) ** np.float32(-1.5)
                s_val += float(np.sum(m * (dx * c + dy * s) * inv_r3, dtype=np.float64))
            acc[i] += s_val
    return G_KPC * (acc / float(n_phi)) * ACC_CONV


def extract_single_galaxy(entry, snap_paths, max_midplane_particles=None, forced_center=None):
    gid, suite, fb, halo_base, _, _ = entry
    dat = load_fire2_cutout(snap_paths, r_cut=65.0, forced_center=forced_center)
    center = dat['center']
    xs, ms, vs = dat['xs'], dat['ms'], dat['vs']
    xg, mg, vg = dat['xg'], dat['mg'], dat['vg']
    xd, md = dat['xd'], dat['md']

    # Neutral HI + primordial He mass (factor 1.33, matching SPARC convention)
    x_h = np.maximum(1.0 - dat['z_tot'] - dat['y_he'], 0.0)
    mhi = mg * dat['nhi'] * x_h * 1.33

    # Gas temperature (K)
    mu = 4.0 / (1.0 + 3.0 * x_h + 4.0 * x_h * dat['xe'])
    T_gas = (2.0 / 3.0) * dat['ie'] * 1e10 * mu * M_PROTON_G / K_BOLTZ_CGS

    ds = np.linalg.norm(xs, axis=1)
    dg = np.linalg.norm(xg, axis=1)
    dd = np.linalg.norm(xd, axis=1)

    # Spherical enclosed-mass profiles via linear interpolation on cumulative sorted mass
    def enc_mass(d, m):
        if len(m) == 0:
            return np.zeros_like(R_GRID)
        ix = np.argsort(d)
        return np.interp(R_GRID, d[ix], np.cumsum(m[ix]), left=0.0)

    ms_enc = enc_mass(ds, ms)
    mg_enc = enc_mass(dg, mg)
    mhi_enc = enc_mass(dg, mhi)
    md_enc = enc_mass(dd, md)

    vs_sph = np.sqrt(G_KPC * ms_enc / R_GRID)
    vg_sph = np.sqrt(G_KPC * mg_enc / R_GRID)
    vhi_sph = np.sqrt(G_KPC * mhi_enc / R_GRID)
    vd_sph = np.sqrt(G_KPC * md_enc / R_GRID)
    vb_sph = np.sqrt(vs_sph ** 2 + vg_sph ** 2)
    vb_hi_sph = np.sqrt(vs_sph ** 2 + vhi_sph ** 2)
    vt_sph = np.sqrt(vd_sph ** 2 + vb_sph ** 2)

    gt_sph = (vt_sph ** 2) / R_GRID * ACC_CONV
    gb_sph = (vb_sph ** 2) / R_GRID * ACC_CONV
    gb_hi_sph = (vb_hi_sph ** 2) / R_GRID * ACC_CONV

    # Velocity center (stellar COM velocity within r < 5 kpc) and disk orientation (cold HI L within r < 15 kpc)
    sel_v = ds < 5.0
    v_cm = np.average(vs[sel_v], axis=0, weights=ms[sel_v]) if np.any(sel_v) else np.zeros(3)
    vs_r = vs - v_cm
    vg_r = vg - v_cm

    sel_L = (dg < 15.0) & (T_gas < 2.0e4)
    if np.sum(mhi[sel_L]) > 0.0:
        L_vec = np.sum(mhi[sel_L, None] * np.cross(xg[sel_L], vg_r[sel_L]), axis=0)
    else:
        sel_Ls = ds < 15.0
        L_vec = np.sum(ms[sel_Ls, None] * np.cross(xs[sel_Ls], vs_r[sel_Ls]), axis=0)
    zhat = L_vec / max(float(np.linalg.norm(L_vec)), 1e-12)
    tmp = np.array([1.0, 0.0, 0.0]) if abs(zhat[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    xhat = np.cross(zhat, tmp)
    xhat /= np.linalg.norm(xhat)
    yhat = np.cross(zhat, xhat)

    def to_disk_frame(arr):
        return np.column_stack([arr @ xhat, arr @ yhat, arr @ zhat])

    ps = to_disk_frame(xs)
    pg = to_disk_frame(xg)
    pd_ = to_disk_frame(xd)
    vg_d = to_disk_frame(vg_r)

    # Direct midplane radial gravity (n_phi = 8, Plummer softening eps = 0.05 kpc)
    gs_mid = compute_midplane_gravity(ps, ms, R_GRID, n_phi=8, eps=0.05, max_particles=max_midplane_particles, seed=42)
    gg_mid = compute_midplane_gravity(pg, mg, R_GRID, n_phi=8, eps=0.05, max_particles=max_midplane_particles, seed=43)
    ghi_mid = compute_midplane_gravity(pg, mhi, R_GRID, n_phi=8, eps=0.05, max_particles=max_midplane_particles, seed=43)
    gd_mid = compute_midplane_gravity(pd_, md, R_GRID, n_phi=8, eps=0.05, max_particles=max_midplane_particles, seed=44)
    gb_mid = gs_mid + gg_mid
    gb_hi_mid = gs_mid + ghi_mid
    gt_mid = gb_mid + gd_mid

    # Cold neutral HI cylindrical kinematics (T < 2e4 K, |z| < max(2.0, 0.25 R))
    edges = make_bin_edges(R_GRID)
    Rg = np.sqrt(pg[:, 0] ** 2 + pg[:, 1] ** 2)
    zg = pg[:, 2]
    phi_g = np.arctan2(pg[:, 1], pg[:, 0])
    v_R = vg_d[:, 0] * np.cos(phi_g) + vg_d[:, 1] * np.sin(phi_g)
    v_phi = -vg_d[:, 0] * np.sin(phi_g) + vg_d[:, 1] * np.cos(phi_g)
    v_z = vg_d[:, 2]
    ok_hi = (T_gas < 2.0e4) & (np.abs(zg) < np.maximum(2.0, 0.25 * Rg))

    V_phi_HI = np.full(len(R_GRID), np.nan)
    V_R_HI = np.full(len(R_GRID), np.nan)
    sig_phi_HI = np.full(len(R_GRID), np.nan)
    sig_R_HI = np.full(len(R_GRID), np.nan)
    sig_z_HI = np.full(len(R_GRID), np.nan)
    N_HI_bin = np.zeros(len(R_GRID), dtype=int)

    for i in range(len(R_GRID)):
        m = ok_hi & (Rg >= edges[i]) & (Rg < edges[i + 1])
        cnt = int(m.sum())
        N_HI_bin[i] = cnt
        if cnt > 0 and np.sum(mhi[m]) > 0.0:
            w = mhi[m]
            vp_m = weighted_median(v_phi[m], w)
            vp_mean = float(np.average(v_phi[m], weights=w))
            vr_mean = float(np.average(v_R[m], weights=w))
            vz_mean = float(np.average(v_z[m], weights=w))
            V_phi_HI[i] = vp_m
            V_R_HI[i] = vr_mean
            sig_phi_HI[i] = float(np.sqrt(np.average((v_phi[m] - vp_mean) ** 2, weights=w)))
            sig_R_HI[i] = float(np.sqrt(np.average((v_R[m] - vr_mean) ** 2, weights=w)))
            sig_z_HI[i] = float(np.sqrt(np.average((v_z[m] - vz_mean) ** 2, weights=w)))

    # Projected surface densities within |z| < 10 kpc (Msun / pc^2)
    Rs = np.sqrt(ps[:, 0] ** 2 + ps[:, 1] ** 2)
    zs = ps[:, 2]
    ann_area_pc2 = np.pi * (edges[1:] ** 2 - edges[:-1] ** 2) * 1e6
    hs, _ = np.histogram(Rs[np.abs(zs) < 10.0], bins=edges, weights=ms[np.abs(zs) < 10.0])
    hh, _ = np.histogram(Rg[np.abs(zg) < 10.0], bins=edges, weights=mhi[np.abs(zg) < 10.0])
    Sigma_star = hs / ann_area_pc2
    Sigma_HIHe = hh / ann_area_pc2

    prof_rows = []
    for i, r_val in enumerate(R_GRID):
        prof_rows.append({
            'sim_suite': suite, 'feedback': fb, 'galaxy_id': gid, 'halo_base': halo_base,
            'r_kpc': float(r_val),
            'V_tot_sph': float(vt_sph[i]), 'V_bar_sph': float(vb_sph[i]), 'V_bar_hi_sph': float(vb_hi_sph[i]),
            'V_dm_sph': float(vd_sph[i]), 'V_star_sph': float(vs_sph[i]), 'V_gas_sph': float(vg_sph[i]),
            'V_hi_sph': float(vhi_sph[i]),
            'g_tot_sph': float(gt_sph[i]), 'g_bar_sph': float(gb_sph[i]), 'g_bar_hi_sph': float(gb_hi_sph[i]),
            'g_tot_mid': float(gt_mid[i]), 'g_bar_mid': float(gb_mid[i]), 'g_bar_hi_mid': float(gb_hi_mid[i]),
            'g_dm_mid': float(gd_mid[i]), 'g_star_mid': float(gs_mid[i]), 'g_gas_mid': float(gg_mid[i]),
            'g_hi_mid': float(ghi_mid[i]),
            'V_phi_HI': float(V_phi_HI[i]), 'V_R_HI': float(V_R_HI[i]),
            'sigma_phi_HI': float(sig_phi_HI[i]), 'sigma_R_HI': float(sig_R_HI[i]), 'sigma_z_HI': float(sig_z_HI[i]),
            'N_HI_bin': int(N_HI_bin[i]),
            'Sigma_star': float(Sigma_star[i]), 'Sigma_HIHe': float(Sigma_HIHe[i]),
            'M_star_enc': float(ms_enc[i]), 'M_gas_enc': float(mg_enc[i]),
            'M_HIHe_enc': float(mhi_enc[i]), 'M_dm_enc': float(md_enc[i]),
        })

    # Galaxy metadata
    ms30 = float(np.interp(30.0, R_GRID, ms_enc))
    mg30 = float(np.interp(30.0, R_GRID, mg_enc))
    mhi30 = float(np.interp(30.0, R_GRID, mhi_enc))
    mb30 = ms30 + mg30
    mb_hi30 = ms30 + mhi30
    m30 = R_GRID <= 30.0
    r50 = float(np.interp(0.5 * ms30, ms_enc[m30], R_GRID[m30]))
    r90 = float(np.interp(0.9 * ms30, ms_enc[m30], R_GRID[m30]))
    sig_eff = 0.5 * ms30 / (np.pi * (r50 ** 2) * 1e6)
    vmax = float(np.max(vt_sph[m30]))
    m_flat = (R_GRID >= max(2.0 * r50, 4.0)) & (R_GRID <= min(max(5.0 * r50, 15.0), 35.0))
    vflat = float(np.median(vt_sph[m_flat]))

    def calc_kappa(pr, vr, wr, r_ap=15.0):
        s = np.linalg.norm(pr, axis=1) < r_ap
        if not np.any(s):
            return np.nan
        p = pr[s]; v = vr[s]; w = wr[s]
        p_xy = p - np.outer(p @ zhat, zhat)
        R_ = np.linalg.norm(p_xy, axis=1)
        vp = np.sum(v * np.cross(zhat[None, :], p_xy) / np.maximum(R_[:, None], 1e-12), axis=1)
        denom = float(np.sum(w * np.sum(v * v, axis=1)))
        return float(np.sum(w[vp > 0.0] * vp[vp > 0.0] ** 2) / max(denom, 1e-12))

    kappa_star = calc_kappa(xs, vs_r, ms, r_ap=15.0)
    kappa_gas = calc_kappa(xg, vg_r, mhi, r_ap=15.0)

    r_mid = 0.5 * (R_GRID[:-1] + R_GRID[1:])
    rho_dm = np.diff(md_enc) / (4.0 * np.pi * (r_mid ** 2) * np.diff(R_GRID))
    s05 = (r_mid >= 0.5) & (r_mid <= 2.0) & (rho_dm > 0.0)
    s13 = (r_mid >= 1.0) & (r_mid <= 3.0) & (rho_dm > 0.0)
    gamma_05_2 = float(np.polyfit(np.log(r_mid[s05]), np.log(rho_dm[s05]), 1)[0])
    gamma_1_3 = float(np.polyfit(np.log(r_mid[s13]), np.log(rho_dm[s13]), 1)[0])

    meta_row = {
        'sim_suite': suite, 'feedback': fb, 'galaxy_id': gid, 'halo_base': halo_base,
        'center_x': float(center[0]), 'center_y': float(center[1]), 'center_z': float(center[2]),
        'M_star_30': ms30, 'M_gas_30': mg30, 'M_HIHe_30': mhi30,
        'M_bar_30': mb30, 'M_bar_HI_30': mb_hi30, 'f_gas_30': mhi30 / max(mb_hi30, 1.0),
        'R_eff_star': r50, 'R_90_star': r90, 'Sigma_eff_star': sig_eff,
        'V_max': vmax, 'V_flat': vflat, 'kappa_gas': kappa_gas, 'kappa_star': kappa_star,
        'gamma_dm_05_2kpc': gamma_05_2, 'gamma_dm_1_3kpc': gamma_1_3,
        'n_star_65': int(len(ms)), 'n_gas_65': int(len(mg)), 'n_dm_65': int(len(md)),
    }
    return meta_row, prof_rows


def verify_against_ref(df_meta, df_prof, ref_dir):
    ref_m = pd.read_csv(os.path.join(ref_dir, 'fire2_meta.csv'))
    ref_p = pd.read_csv(os.path.join(ref_dir, 'fire2_profiles.csv'))
    for gid in df_meta['galaxy_id']:
        m_new = df_meta[df_meta['galaxy_id'] == gid].iloc[0]
        m_ref = ref_m[ref_m['galaxy_id'] == gid].iloc[0]
        p_new = df_prof[df_prof['galaxy_id'] == gid].sort_values('r_kpc')
        p_ref = ref_p[ref_p['galaxy_id'] == gid].sort_values('r_kpc')
        dc = math.sqrt((m_new['center_x']-m_ref['center_x'])**2 + (m_new['center_y']-m_ref['center_y'])**2 + (m_new['center_z']-m_ref['center_z'])**2)
        rel_sph = float(np.max(np.abs(p_new['V_tot_sph'].values / p_ref['V_tot_sph'].values - 1.0)))
        sel = (p_new['r_kpc'].values >= 0.5) & (p_new['r_kpc'].values <= 30.0)
        med_gstar = float(np.median(np.abs(p_new['g_star_mid'].values[sel] / p_ref['g_star_mid'].values[sel] - 1.0)))
        med_ggas = float(np.median(np.abs(p_new['g_gas_mid'].values[sel] / p_ref['g_gas_mid'].values[sel] - 1.0)))
        med_gdm = float(np.median(np.abs(p_new['g_dm_mid'].values[sel] / p_ref['g_dm_mid'].values[sel] - 1.0)))
        hi_ok = sel & (p_ref['N_HI_bin'].values >= 15) & np.isfinite(p_ref['V_phi_HI'].values) & np.isfinite(p_new['V_phi_HI'].values)
        med_vhi = float(np.median(np.abs(p_new['V_phi_HI'].values[hi_ok] - p_ref['V_phi_HI'].values[hi_ok]))) if np.any(hi_ok) else np.nan
        rel_vflat = abs(m_new['V_flat'] / m_ref['V_flat'] - 1.0)
        rel_mbar = abs(m_new['M_bar_HI_30'] / m_ref['M_bar_HI_30'] - 1.0)
        print(f'VERIFIED {gid}: d_center={dc:.4f} kpc | max_rel(V_tot_sph)={rel_sph:.3e} | '
              f'med_rel(g_star/g_gas/g_dm_mid)={med_gstar:.4f}/{med_ggas:.4f}/{med_gdm:.4f} | '
              f'med|dV_phi_HI|={med_vhi:.3f} km/s | rel(V_flat)={rel_vflat:.3e}, rel(M_bar_HI)={rel_mbar:.3e}')


def main():
    ap = argparse.ArgumentParser(description='Extract FIRE-2 DR2 z=0 profiles and metadata.')
    ap.add_argument('--raw-dir', required=True, help='Root directory containing <galaxy_id>/snapshot_600*.hdf5')
    ap.add_argument('--out-dir', default='data', help='Output directory for fire2_meta.csv and fire2_profiles.csv')
    ap.add_argument('--galaxies', nargs='*', default=None, help='Subset of galaxy_ids to extract (default: all 18)')
    ap.add_argument('--download', action='store_true', help='Download missing snapshot_600 HDF5 files from FIRE-2 DR2 mirror')
    ap.add_argument('--max-midplane-particles', type=int, default=None,
                    help='Optional particle cap per component for midplane gravity (None = exact all-particle sum)')
    ap.add_argument('--verify-against', default=None, help='Optional reference directory containing fire2_meta/profiles.csv')
    args = ap.parse_args()

    os.makedirs(args.raw_dir, exist_ok=True)
    os.makedirs(args.out_dir, exist_ok=True)
    selected = [e for e in FIRE2_MANIFEST if args.galaxies is None or e[0] in set(args.galaxies)]
    if not selected:
        raise ValueError(f'No matching galaxies in FIRE2_MANIFEST for {args.galaxies}')

    meta_rows, prof_rows = [], []
    for entry in selected:
        gid, _, _, _, rel_out, n_files = entry
        if args.download:
            download_snapshot(args.raw_dir, gid, rel_out, n_files)
        paths = snapshot_local_paths(args.raw_dir, gid, n_files)
        missing = [p for p in paths if not os.path.exists(p)]
        if missing:
            raise FileNotFoundError(f'Missing snapshot files for {gid}: {missing}. Pass --download to fetch.')
        print(f'Extracting {gid} from {len(paths)} file(s)...', flush=True)
        m_row, p_rows = extract_single_galaxy(entry, paths, max_midplane_particles=args.max_midplane_particles)
        meta_rows.append(m_row)
        prof_rows.extend(p_rows)

    df_meta = pd.DataFrame(meta_rows)
    df_prof = pd.DataFrame(prof_rows)
    df_meta.to_csv(os.path.join(args.out_dir, 'fire2_meta.csv'), index=False)
    df_prof.to_csv(os.path.join(args.out_dir, 'fire2_profiles.csv'), index=False)
    print(f'Wrote {len(df_meta)} FIRE-2 galaxies ({len(df_prof)} profile rows) to {args.out_dir}')

    if args.verify_against:
        verify_against_ref(df_meta, df_prof, args.verify_against)


if __name__ == '__main__':
    main()
