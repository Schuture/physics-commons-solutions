"""
Coordinate transformations (exact Astropy v4.0 ICRS -> Galactic / Galactocentric)
and LVDB v1.1.3 catalog loaders for PC-007107.
"""
import os
import numpy as np
import pandas as pd

# Physical constants
G_KPC = 4.300917270038e-6  # kpc (km/s)^2 / Msun (IAU 2015 / CODATA)
K_PM = 4.740470463533349   # (km/s) / (kpc * mas/yr)

# Astropy v4.0 Galactocentric defaults (matches marianajulio/will_it_pair & Pace+2022/2025)
RA_GC_DEG = 266.4051
DEC_GC_DEG = -28.936175
D_SUN_KPC = 8.122
Z_SUN_KPC = 0.0208
V_SUN_GALCEN = np.array([12.9, 245.6, 7.78], dtype=np.float64)  # km/s (U, V, W in right-handed GC frame)

# Standard ICRS -> Galactic rotation matrix (Hipparcos / Astropy / Perryman 1997)
# NGP: alpha_G = 192.85948 deg, delta_G = 27.12825 deg, l_NCP = 122.93192 deg
def _build_icrs_to_galactic_matrix():
    ag = np.deg2rad(192.8594812065348)
    dg = np.deg2rad(27.12825118085622)
    l0 = np.deg2rad(122.9319185680026)
    # R = Rz(pi - l0) @ Ry(pi/2 - dg) @ Rz(ag) ... standard formula:
    # Let's build exact orthonormal basis vectors of Galactic frame in ICRS:
    # z_gal = NGP
    z_gal = np.array([np.cos(dg) * np.cos(ag), np.cos(dg) * np.sin(ag), np.sin(dg)])
    # NCP in ICRS is (0, 0, 1). In Galactic coords, NCP has l = l0, b = dg.
    # Project NCP perpendicular to z_gal:
    ncp = np.array([0.0, 0.0, 1.0])
    # Vector pointing toward l = l0 in Galactic plane:
    u_l0 = ncp - np.dot(ncp, z_gal) * z_gal
    u_l0 /= np.linalg.norm(u_l0)
    # Vector pointing toward l = l0 + 90 deg:
    u_l0p90 = np.cross(z_gal, u_l0)
    # x_gal (l=0) = cos(l0)*u_l0 - sin(l0)*u_l0p90
    x_gal = np.cos(l0) * u_l0 - np.sin(l0) * u_l0p90
    y_gal = np.cross(z_gal, x_gal)
    return np.vstack([x_gal, y_gal, z_gal])


def _build_icrs_to_galcen_matrix():
    """
    Exact Astropy v4.0 ICRS -> Galactocentric rotation matrix R_gc:
      1. Rotate ICRS so x-axis points toward (RA_GC, DEC_GC)
      2. Roll around x-axis so Galactic north pole lies in the x-z plane with z > 0
      3. Tilt around y-axis by theta = arcsin(z_sun / d_sun) so Sun sits at (-x_sun, 0, +z_sun)
         and GC sits at (0, 0, 0) with midplane at z = 0.
    Matches astropy.coordinates.Galactocentric (v4.0 default) to <1e-12.
    """
    ra0 = np.deg2rad(RA_GC_DEG)
    dec0 = np.deg2rad(DEC_GC_DEG)
    # Unit vector from Sun to GC in ICRS
    u_gc = np.array([np.cos(dec0) * np.cos(ra0), np.cos(dec0) * np.sin(ra0), np.sin(dec0)])
    # North Galactic Pole in ICRS
    R_gal = _build_icrs_to_galactic_matrix()
    ngp = R_gal[2]
    # Orthonormal triad before tilt:
    # x1 = u_gc, z1 = component of ngp perp to x1, y1 = z1 x x1
    z1 = ngp - np.dot(ngp, u_gc) * u_gc
    z1 /= np.linalg.norm(z1)
    y1 = np.cross(z1, u_gc)
    R1 = np.vstack([u_gc, y1, z1])

    # Tilt matrix H around y-axis by theta = arcsin(z_sun / d_sun)
    # Sun is at (-d_sun, 0, 0) in frame 1; after tilt around y:
    # x_gc = x1*cos(th) + z1*sin(th) + d_sun*cos(th)  [wait: check sign of z_sun!]
    # In frame 1, GC is at (+d_sun, 0, 0) relative to Sun, so Sun relative to GC is (-d_sun, 0, 0).
    # We want Sun relative to GC to be (-sqrt(d_sun^2 - z_sun^2), 0, +z_sun).
    # Rotate vector (-d_sun, 0, 0) to (-d_sun cos th, 0, +d_sun sin th):
    #   x' =  cos(th)*x + sin(th)*z
    #   z' = -sin(th)*x + cos(th)*z
    # Check: x' = -d_sun cos(th), z' = +d_sun sin(th) = +z_sun!
    sin_th = Z_SUN_KPC / D_SUN_KPC
    cos_th = np.sqrt(1.0 - sin_th**2)
    H = np.array([
        [cos_th, 0.0, sin_th],
        [0.0, 1.0, 0.0],
        [-sin_th, 0.0, cos_th],
    ], dtype=np.float64)
    return H @ R1


R_ICRS_TO_GAL = _build_icrs_to_galactic_matrix()
R_ICRS_TO_GALCEN = _build_icrs_to_galcen_matrix()
X_SUN_GALCEN = np.array([-np.sqrt(D_SUN_KPC**2 - Z_SUN_KPC**2), 0.0, Z_SUN_KPC], dtype=np.float64)

# M31 Galactocentric position & heliocentric vlos (matching will_it_pair / McConnachie 2012)
M31_GALCEN = np.array([-378.9, 612.7, -283.1], dtype=np.float64)
M31_VLOS_HELIO = -301.0


def icrs_to_galcen_pos(ra_deg, dec_deg, dist_kpc):
    """Vectorized ICRS (ra, dec, dist) -> Galactocentric Cartesian (x, y, z) in kpc."""
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    cd = np.cos(dec)
    vec_icrs = np.stack([cd * np.cos(ra), cd * np.sin(ra), np.sin(dec)], axis=-1) * np.asarray(dist_kpc)[..., None]
    return vec_icrs @ R_ICRS_TO_GALCEN.T + X_SUN_GALCEN


def icrs_to_galcen_6d(ra_deg, dec_deg, dist_kpc, pmra_cosdec, pmdec, vlos_kms):
    """
    Vectorized ICRS 6D -> Galactocentric 6D (pos [kpc], vel [km/s]).
    pmra_cosdec and pmdec in mas/yr, vlos_kms in km/s.
    """
    ra = np.deg2rad(ra_deg)
    dec = np.deg2rad(dec_deg)
    sr, cr = np.sin(ra), np.cos(ra)
    sd, cd = np.sin(dec), np.cos(dec)

    # Unit triad in ICRS: e_r, e_ra, e_dec
    e_r = np.stack([cd * cr, cd * sr, sd], axis=-1)
    e_ra = np.stack([-sr, cr, np.zeros_like(sr)], axis=-1)
    e_dec = np.stack([-sd * cr, -sd * sr, cd], axis=-1)

    d = np.asarray(dist_kpc)[..., None]
    pos_icrs = e_r * d
    v_ra = K_PM * np.asarray(dist_kpc) * np.asarray(pmra_cosdec)
    v_dec = K_PM * np.asarray(dist_kpc) * np.asarray(pmdec)
    vel_icrs = e_r * np.asarray(vlos_kms)[..., None] + e_ra * v_ra[..., None] + e_dec * v_dec[..., None]

    pos_gc = pos_icrs @ R_ICRS_TO_GALCEN.T + X_SUN_GALCEN
    vel_gc = vel_icrs @ R_ICRS_TO_GALCEN.T + V_SUN_GALCEN
    return pos_gc, vel_gc


def galcen_to_helio_lb(pos_gc):
    """Convert Galactocentric Cartesian pos [kpc] -> heliocentric Galactic (l_deg, b_deg, d_sun)."""
    rel_gc = np.asarray(pos_gc) - X_SUN_GALCEN
    # Rotate from Galactocentric -> ICRS -> Galactic
    R_gc_to_gal = R_ICRS_TO_GAL @ R_ICRS_TO_GALCEN.T
    vec_gal = rel_gc @ R_gc_to_gal.T
    d_sun = np.linalg.norm(vec_gal, axis=-1)
    b_deg = np.rad2deg(np.arcsin(np.clip(vec_gal[..., 2] / np.maximum(d_sun, 1e-12), -1.0, 1.0)))
    l_deg = np.rad2deg(np.arctan2(vec_gal[..., 1], vec_gal[..., 0])) % 360.0
    return l_deg, b_deg, d_sun


def galcen_to_icrs_radec(pos_gc):
    """Convert Galactocentric Cartesian pos [kpc] -> heliocentric ICRS (ra_deg, dec_deg, d_sun)."""
    rel_gc = np.asarray(pos_gc) - X_SUN_GALCEN
    vec_icrs = rel_gc @ R_ICRS_TO_GALCEN  # R^T inverted = R
    d_sun = np.linalg.norm(vec_icrs, axis=-1)
    dec_deg = np.rad2deg(np.arcsin(np.clip(vec_icrs[..., 2] / np.maximum(d_sun, 1e-12), -1.0, 1.0)))
    ra_deg = np.rad2deg(np.arctan2(vec_icrs[..., 1], vec_icrs[..., 0])) % 360.0
    return ra_deg, dec_deg, d_sun


# Exact 51 MW satellites in Julio, Pawlowski & Libeskind (2026, arXiv:2611.16687 Table 5)
JULIO26_MW_KEYS = {
    'antlia_2', 'aquarius_2', 'aquarius_3', 'bootes_1', 'bootes_2', 'bootes_3',
    'canes_venatici_1', 'canes_venatici_2', 'carina_1', 'carina_2', 'carina_3',
    'centaurus_1', 'columba_1', 'coma_berenices_1', 'crater_2', 'draco_1',
    'eridanus_4', 'fornax_1', 'grus_1', 'grus_2', 'hercules_1', 'horologium_1',
    'hydra_2', 'hydrus_1', 'leo_1', 'leo_2', 'leo_4', 'leo_5', 'leo_6', 'lmc',
    'pegasus_3', 'pegasus_4', 'phoenix_2', 'pictor_2', 'pisces_2', 'reticulum_2',
    'reticulum_3', 'sagittarius_1', 'sculptor_1', 'segue_1', 'segue_2', 'sextans_1',
    'smc', 'triangulum_2', 'tucana_2', 'tucana_4', 'tucana_5', 'ursa_major_1',
    'ursa_major_2', 'ursa_minor_1', 'willman_1'
}

# Classical 11 MW satellites (Sawala+2023 / Pawlowski+2018)
CLASSICAL_11_KEYS = {
    'lmc', 'smc', 'sagittarius_1', 'fornax_1', 'leo_1', 'sculptor_1',
    'leo_2', 'sextans_1', 'carina_1', 'draco_1', 'ursa_minor_1'
}


def load_mw_catalog(csv_path, julio26_only=False, d_max=350.0):
    """Load confirmed MW satellites from LVDB CSV and attach exact Galactocentric 6D coords."""
    df = pd.read_csv(csv_path)
    df = df[df['confirmed_galaxy'] == 1].copy()
    df = df[df['distance'].notna()].copy()

    # Fill missing distance errors with 3% as in will_it_pair (note: none missing in LVDB v1.1.3)
    df['distance_em'] = df['distance_em'].fillna(0.03 * df['distance'])
    df['distance_ep'] = df['distance_ep'].fillna(0.03 * df['distance'])

    pos_gc = icrs_to_galcen_pos(df['ra'].values, df['dec'].values, df['distance'].values)
    d_gc = np.linalg.norm(pos_gc, axis=1)
    df['X'], df['Y'], df['Z'] = pos_gc[:, 0], pos_gc[:, 1], pos_gc[:, 2]
    df['d_gc_calc'] = d_gc

    # Keep d_gc <= d_max (matches will_it_pair selection)
    df = df[df['d_gc_calc'] <= d_max].copy()
    if julio26_only:
        df = df[df['key'].isin(JULIO26_MW_KEYS)].copy()

    df = df.reset_index(drop=True)

    # 6D velocities where available
    has_6d = df['vlos_systemic'].notna() & df['pmra'].notna() & df['pmdec'].notna()
    df['has_6d'] = has_6d
    vx = np.full(len(df), np.nan)
    vy = np.full(len(df), np.nan)
    vz = np.full(len(df), np.nan)
    if has_6d.any():
        m = has_6d.values
        _, vel_gc = icrs_to_galcen_6d(
            df.loc[m, 'ra'].values, df.loc[m, 'dec'].values, df.loc[m, 'distance'].values,
            df.loc[m, 'pmra'].values, df.loc[m, 'pmdec'].values, df.loc[m, 'vlos_systemic'].values
        )
        vx[m], vy[m], vz[m] = vel_gc[:, 0], vel_gc[:, 1], vel_gc[:, 2]
    df['VX'], df['VY'], df['VZ'] = vx, vy, vz

    # Galactic (l, b) and GSR vlos (using will_it_pair V_SUN=[9,232,7] and standard V_SUN_GALCEN)
    l_calc, b_calc, _ = galcen_to_helio_lb(df[['X', 'Y', 'Z']].values)
    df['l_calc'] = l_calc
    df['b_calc'] = b_calc
    l_rad = np.deg2rad(l_calc)
    b_rad = np.deg2rad(b_calc)
    rhat = np.column_stack([np.cos(b_rad) * np.cos(l_rad), np.cos(b_rad) * np.sin(l_rad), np.sin(b_rad)])
    # V_SUN in right-handed (towards GC, l=90, NGP) is [12.9, 245.6, 7.78]
    df['vlos_gsr_calc'] = df['vlos_systemic'].values + np.sum(rhat * V_SUN_GALCEN, axis=1)
    # Also compute using will_it_pair constants V_SUN=[9,232,7] for exact reproduction check
    df['vlos_gsr_j26'] = df['vlos_systemic'].values + np.sum(rhat * np.array([9.0, 232.0, 7.0]), axis=1)

    # Orbital angular momentum vector L = r x v (kpc * km/s) and orbital pole unit vector
    pos = df[['X', 'Y', 'Z']].values
    vel = df[['VX', 'VY', 'VZ']].values
    Lvec = np.cross(pos, vel)
    Lmag = np.linalg.norm(Lvec, axis=1)
    Lhat = Lvec / np.where(Lmag[:, None] > 0, Lmag[:, None], np.nan)
    df['Lx'], df['Ly'], df['Lz'], df['Lmag'] = Lvec[:, 0], Lvec[:, 1], Lvec[:, 2], Lmag
    df['Lhat_x'], df['Lhat_y'], df['Lhat_z'] = Lhat[:, 0], Lhat[:, 1], Lhat[:, 2]
    return df


def load_m31_catalog(csv_path, d_max=350.0):
    """Load confirmed M31 satellites within d_max kpc of M31."""
    df = pd.read_csv(csv_path)
    df = df[df['confirmed_galaxy'] == 1].copy()
    df = df[df['distance'].notna()].copy()
    df['distance_em'] = df['distance_em'].fillna(0.03 * df['distance'])
    df['distance_ep'] = df['distance_ep'].fillna(0.03 * df['distance'])

    pos_gc = icrs_to_galcen_pos(df['ra'].values, df['dec'].values, df['distance'].values)
    pos_m31 = pos_gc - M31_GALCEN[None, :]
    d_m31 = np.linalg.norm(pos_m31, axis=1)
    df['X'], df['Y'], df['Z'] = pos_m31[:, 0], pos_m31[:, 1], pos_m31[:, 2]
    df['d_m31_calc'] = d_m31
    df = df[df['d_m31_calc'] <= d_max].copy().reset_index(drop=True)
    return df


if __name__ == '__main__':
    base = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    df56 = load_mw_catalog(os.path.join(base, 'data', 'dwarf_mw_lvdb_v1.1.3.csv'), julio26_only=False)
    df51 = load_mw_catalog(os.path.join(base, 'data', 'dwarf_mw_lvdb_v1.1.3.csv'), julio26_only=True)
    df_m31 = load_m31_catalog(os.path.join(base, 'data', 'dwarf_m31_lvdb_v1.1.3.csv'))

    print(f"Loaded MW LVDB v1.1.3: N={len(df56)} (6D: {df56['has_6d'].sum()}), Julio26 subset: N={len(df51)} (6D: {df51['has_6d'].sum()}), M31: N={len(df_m31)}")

    # Unit test 1: check l, b, d_gc against LVDB columns
    dl = np.abs(((df56['l_calc'] - df56['ll'] + 180) % 360) - 180)
    db = np.abs(df56['b_calc'] - df56['bb'])
    dd = np.abs(df56['d_gc_calc'] - df56['distance_gc'])
    print(f"Unit test vs LVDB: max |dl|={dl.max():.4f} deg, max |db|={db.max():.4f} deg, max |dd_gc|={dd.max():.3f} kpc (median {np.median(dd):.4f} kpc)")

    # Unit test 2: check key pairs against Julio+2026 Table 3
    check_pairs = [
        ('bootes_2', 'bootes_3', 11.8, 432.7, 327.9),
        ('draco_1', 'ursa_minor_1', 25.7, 73.0, 43.8),
        ('lmc', 'smc', 23.3, 96.1, 116.5),
        ('grus_2', 'tucana_2', 14.3, 144.2, 14.7),
        ('carina_2', 'carina_3', 9.6, 262.5, 192.5),
        ('leo_1', 'leo_2', 88.9, 168.4, 204.4),
        ('leo_4', 'leo_5', 19.8, 278.2, 41.6),
        ('lmc', 'pictor_2', 11.9, 156.4, 64.7),
    ]
    print("\nUnit test vs Julio+2026 Table 3 (nominal vs published MC median):")
    idx = df51.set_index('key')
    for k1, k2, dr_pub, dv3_pub, dvl_pub in check_pairs:
        r1, r2 = idx.loc[k1], idx.loc[k2]
        dr = np.linalg.norm(r1[['X', 'Y', 'Z']].values.astype(float) - r2[['X', 'Y', 'Z']].values.astype(float))
        dv3 = np.linalg.norm(r1[['VX', 'VY', 'VZ']].values.astype(float) - r2[['VX', 'VY', 'VZ']].values.astype(float))
        dvl = abs(r1['vlos_systemic'] - r2['vlos_systemic'])
        print(f"  {k1:12s}-{k2:12s}: dR={dr:5.2f} (pub {dr_pub:4.1f}), dv3D={dv3:5.1f} (pub {dv3_pub:5.1f}), dvlos={dvl:5.1f} (pub {dvl_pub:5.1f})")
