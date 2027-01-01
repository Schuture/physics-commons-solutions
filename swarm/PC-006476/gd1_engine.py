"""
Self-contained 6D nonlinear GD-1 stellar stream & dark-matter subhalo encounter engine
for PC-006476 (Disentangling a single massive compact perturber from low-mass subhalo heating).

Units: kpc, Myr, M_sun (velocities in kpc/Myr internally; 1 kpc/Myr = 977.7922 km/s).
"""
import math
import re
import numpy as np
from numba import njit, prange

# Physical & unit constants
G_KPC_MYR = 4.498502151575286e-12      # kpc^3 / (M_sun * Myr^2)
KPC_MYR_TO_KMS = 977.7922216807891
KMS_TO_KPC_MYR = 1.0 / KPC_MYR_TO_KMS
RAD_MYR_TO_MASYR = 206.26480624709637

# Astropy v4.0 / StreamSculptor Galactocentric frame constants
ALPHA_GC = math.radians(266.4051)
DELTA_GC = math.radians(-28.936175)
ETA_GC = math.radians(58.5986320306)
D_GC = 8.122
Z_SUN = 0.0208

# Fitted GD-1 present-day progenitor state at phi1 = -25 deg (fitted to DESI DR2 Table 1 & Table 3)
# r_peri = 13.99 kpc, r_apo = 23.07 kpc in GalaMilkyWayPotential
W0_GD1_M25 = np.array([
    -12.128990344432482, 1.120789223121433, 6.934793741242318,
    -0.092322286613414, -0.229713917958585, -0.112026381262273
], dtype=np.float64)

# Einasto subhalo spatial profile parameters (Springel+08 / Erkal+16 / Nibauer+26)
ALPHA_R = 0.678
R_M2 = 162.4      # kpc
M0_REF = 2.52e7   # M_sun
SLOPE_SHMF = -1.9


def _build_rot_mats():
    R1 = np.array([
        [math.cos(DELTA_GC), 0.0, math.sin(DELTA_GC)],
        [0.0, 1.0, 0.0],
        [-math.sin(DELTA_GC), 0.0, math.cos(DELTA_GC)],
    ])
    R2 = np.array([
        [math.cos(ALPHA_GC), math.sin(ALPHA_GC), 0.0],
        [-math.sin(ALPHA_GC), math.cos(ALPHA_GC), 0.0],
        [0.0, 0.0, 1.0],
    ])
    R3 = np.array([
        [1.0, 0.0, 0.0],
        [0.0, math.cos(ETA_GC), math.sin(ETA_GC)],
        [0.0, -math.sin(ETA_GC), math.cos(ETA_GC)],
    ])
    R_icrs_to_gal = R3 @ (R1 @ R2)
    theta = math.asin(Z_SUN / D_GC)
    H = np.array([
        [math.cos(theta), 0.0, math.sin(theta)],
        [0.0, 1.0, 0.0],
        [-math.sin(theta), 0.0, math.cos(theta)],
    ])
    R_gd1 = np.array([
        [-0.4776303088, -0.1738432154,  0.8611897727],
        [ 0.5108445890, -0.8524449229,  0.1112450420],
        [ 0.7147776536,  0.4930681392,  0.4959603976],
    ], dtype=np.float64)
    return R_icrs_to_gal, np.linalg.inv(R_icrs_to_gal), H, np.linalg.inv(H), R_gd1


R_IG, R_GI, H_MAT, H_INV, R_GD1 = _build_rot_mats()
M_GAL_TO_GD1 = R_GD1 @ R_GI @ H_INV
OFF_GD1 = R_GD1 @ (R_GI @ np.array([D_GC, 0.0, 0.0]))
R_GC_TO_GD1_VEL = R_GD1 @ R_GI @ H_INV


def galcen_to_gd1_obs(x_gc, v_gc):
    """Exact Galactocentric (kpc, kpc/Myr) -> GD-1 (phi1, phi2, dist, mu_phi1_gsr, mu_phi2_gsr, v_gsr)."""
    r_gd1 = x_gc @ M_GAL_TO_GD1.T + OFF_GD1[None, :]
    d = np.sqrt(np.sum(r_gd1**2, axis=1))
    phi1_rad = np.arctan2(r_gd1[:, 1], r_gd1[:, 0])
    phi2_rad = np.arcsin(np.clip(r_gd1[:, 2] / d, -1.0, 1.0))
    phi1 = np.rad2deg(phi1_rad)
    phi2 = np.rad2deg(phi2_rad)

    c1, s1 = np.cos(phi1_rad), np.sin(phi1_rad)
    c2, s2 = np.cos(phi2_rad), np.sin(phi2_rad)
    e_r    = np.stack([ c1 * c2,  s1 * c2,  s2], axis=1)
    e_phi1 = np.stack([-s1,       c1,       np.zeros_like(c1)], axis=1)
    e_phi2 = np.stack([-c1 * s2, -s1 * s2,  c2], axis=1)

    v_gd1 = v_gc @ R_GC_TO_GD1_VEL.T
    v_gsr = np.sum(v_gd1 * e_r, axis=1) * KPC_MYR_TO_KMS
    mu_phi1 = (np.sum(v_gd1 * e_phi1, axis=1) / d) * RAD_MYR_TO_MASYR
    mu_phi2 = (np.sum(v_gd1 * e_phi2, axis=1) / d) * RAD_MYR_TO_MASYR
    return phi1, phi2, d, mu_phi1, mu_phi2, v_gsr


def gd1_obs_to_galcen(phi1_deg, phi2_deg, d_kpc, mu_phi1_gsr, mu_phi2_gsr, v_gsr_kms):
    """Exact inverse of galcen_to_gd1_obs for a single phase-space point."""
    p1 = math.radians(phi1_deg)
    p2 = math.radians(phi2_deg)
    c1, s1, c2, s2 = math.cos(p1), math.sin(p1), math.cos(p2), math.sin(p2)
    e_r    = np.array([ c1 * c2,  s1 * c2,  s2])
    e_phi1 = np.array([-s1,       c1,       0.0])
    e_phi2 = np.array([-c1 * s2, -s1 * s2,  c2])
    r_gd1 = d_kpc * e_r
    v_gd1 = (
        (v_gsr_kms * KMS_TO_KPC_MYR) * e_r
        + (d_kpc * mu_phi1_gsr / RAD_MYR_TO_MASYR) * e_phi1
        + (d_kpc * mu_phi2_gsr / RAD_MYR_TO_MASYR) * e_phi2
    )
    x_gc = np.linalg.inv(M_GAL_TO_GD1) @ (r_gd1 - OFF_GD1)
    v_gc = np.linalg.inv(R_GC_TO_GD1_VEL) @ v_gd1
    return x_gc, v_gc


def read_fits_bintable(path, hdu=1):
    """Minimal dependency-free FITS BINTABLE reader with proper logical ('L') decoding."""
    with open(path, 'rb') as f:
        data = f.read()
    pos = 0
    cur_hdu = 0
    while pos < len(data):
        hdr_cards = []
        while True:
            block = data[pos:pos + 2880].decode('ascii', errors='ignore')
            pos += 2880
            end_found = False
            for i in range(0, 2880, 80):
                card = block[i:i + 80]
                if card.startswith('END     '):
                    end_found = True
                    break
                hdr_cards.append(card)
            if end_found:
                break
        hdr = {c[:8].strip(): c[10:].split('/')[0].strip().strip("'") for c in hdr_cards if '=' in c[:10]}
        naxis = int(hdr.get('NAXIS', 0))
        bitpix = int(hdr.get('BITPIX', 8))
        pcount = int(hdr.get('PCOUNT', 0))
        gcount = int(hdr.get('GCOUNT', 1))
        nbytes = 0 if naxis == 0 else (abs(bitpix) // 8) * gcount * (
            pcount + int(np.prod([int(hdr[f'NAXIS{a}']) for a in range(1, naxis + 1)]))
        )
        rawb = data[pos:pos + nbytes]
        pos += nbytes + ((2880 - (nbytes % 2880)) % 2880)
        if cur_hdu == hdu and hdr.get('XTENSION', '').strip() == 'BINTABLE':
            tfields = int(hdr['TFIELDS'])
            nrows = int(hdr['NAXIS2'])
            rowbytes = int(hdr['NAXIS1'])
            fm = {'L': ('u1', 1), 'B': ('u1', 1), 'I': ('>i2', 2), 'J': ('>i4', 4),
                  'K': ('>i8', 8), 'E': ('>f4', 4), 'D': ('>f8', 8), 'A': ('S1', 1)}
            dt = []
            for c in range(1, tfields + 1):
                nm = hdr[f'TTYPE{c}'].strip()
                tf = hdr[f'TFORM{c}'].strip()
                m = re.match(r'^(\d*)([A-Z])', tf)
                cnt = int(m.group(1)) if m.group(1) else 1
                code = m.group(2)
                dt.append((nm, f'S{cnt}' if code == 'A' else (fm[code][0] if cnt == 1 else (fm[code][0], (cnt,)))))
            return hdr, np.frombuffer(rawb[:nrows * rowbytes], dtype=np.dtype(dt))
        cur_hdu += 1
    return None, None


def make_mw_params(mode='static'):
    """GalaMilkyWayPotential (+ optional triaxial halo, adiabatic growth, live reflex LMC)."""
    p = np.array([
        6.80e10, 3.0, 0.28,    # Miyamoto-Nagai disk: M, a, b
        5.00e9,  1.0,          # Hernquist bulge: M, c
        1.71e9,  0.07,         # Hernquist nucleus: M, c
        5.40e11, 15.62,        # NFW halo: M_s, r_s
        1.0, 1.0,              # Halo potential axis ratios q_y, q_z
        0.0, 0.0,              # Exponential growth rates alpha_halo, alpha_disk [Gyr^-1]
        0.0, 17.0,             # LMC Hernquist mass [M_sun], scale radius [kpc]
    ], dtype=np.float64)
    if mode == 'triaxial':
        p[9], p[10] = 0.95, 0.85
    elif mode == 'evolving_lmc':
        p[11], p[12], p[13], p[14] = 0.04, 0.05, 1.5e11, 17.0
    elif mode == 'evolving_triax_lmc':
        p[9], p[10], p[11], p[12], p[13], p[14] = 0.95, 0.85, 0.04, 0.05, 1.5e11, 17.0
    return p


@njit(fastmath=False)
def mw_acc_scalar(x, y, z, t_myr, p):
    t_gyr = t_myr * 1e-3
    fd = math.exp(p[12] * t_gyr) if p[12] != 0.0 else 1.0
    fh = math.exp(p[11] * t_gyr) if p[11] != 0.0 else 1.0
    rs_scale = fh ** (1.0 / 3.0) if p[11] != 0.0 else 1.0

    m_d = p[0] * fd
    a_d = p[1]
    b_d = p[2]
    zb = math.sqrt(z * z + b_d * b_d)
    az = a_d + zb
    denom_d = x * x + y * y + az * az
    fac_d = -G_KPC_MYR * m_d / (denom_d * math.sqrt(denom_d))
    ax = fac_d * x
    ay = fac_d * y
    az_acc = fac_d * az * (z / zb)

    r2 = x * x + y * y + z * z + 1e-12
    r = math.sqrt(r2)
    inv_r = 1.0 / r
    f_b = -G_KPC_MYR * p[3] / ((r + p[4]) * (r + p[4])) * inv_r
    f_n = -G_KPC_MYR * p[5] / ((r + p[6]) * (r + p[6])) * inv_r
    ax += (f_b + f_n) * x
    ay += (f_b + f_n) * y
    az_acc += (f_b + f_n) * z

    qy = p[9]
    qz = p[10]
    rs = p[8] * rs_scale
    m_h = p[7] * fh
    m2 = x * x + (y / qy) * (y / qy) + (z / qz) * (z / qz) + 1e-12
    m = math.sqrt(m2)
    u = m / rs
    f_nfw = -G_KPC_MYR * m_h * (math.log(1.0 + u) - u / (1.0 + u)) / (m2 * m)
    ax += f_nfw * x
    ay += f_nfw * (y / (qy * qy))
    az_acc += f_nfw * (z / (qz * qz))
    return ax, ay, az_acc


@njit(fastmath=False)
def mw_pot_scalar(x, y, z, t_myr, p):
    t_gyr = t_myr * 1e-3
    fd = math.exp(p[12] * t_gyr) if p[12] != 0.0 else 1.0
    fh = math.exp(p[11] * t_gyr) if p[11] != 0.0 else 1.0
    rs_scale = fh ** (1.0 / 3.0) if p[11] != 0.0 else 1.0
    zb = math.sqrt(z * z + p[2] * p[2])
    phi_d = -G_KPC_MYR * (p[0] * fd) / math.sqrt(x * x + y * y + (p[1] + zb) ** 2)
    r = math.sqrt(x * x + y * y + z * z + 1e-12)
    phi_b = -G_KPC_MYR * p[3] / (r + p[4])
    phi_n = -G_KPC_MYR * p[5] / (r + p[6])
    qy, qz, rs = p[9], p[10], p[8] * rs_scale
    m = math.sqrt(x * x + (y / qy) ** 2 + (z / qz) ** 2 + 1e-12)
    phi_h = -G_KPC_MYR * (p[7] * fh) * math.log(1.0 + m / rs) / m
    return phi_d + phi_b + phi_n + phi_h


@njit(fastmath=False)
def integrate_lmc_orbit(t_grid, p):
    """Backward RK2 integration of LMC with Chandrasekhar dynamical friction."""
    n = len(t_grid)
    lmc_pos = np.zeros((n, 3), dtype=np.float64)
    if p[13] <= 0.0:
        return lmc_pos
    x, y, z = -0.6, -41.3, -27.1
    vx, vy, vz = -69.9 * KMS_TO_KPC_MYR, -221.7 * KMS_TO_KPC_MYR, 214.2 * KMS_TO_KPC_MYR
    lmc_pos[n - 1, 0], lmc_pos[n - 1, 1], lmc_pos[n - 1, 2] = x, y, z
    m_lmc, lnL, sig = p[13], 3.0, 120.0 * KMS_TO_KPC_MYR
    for i in range(n - 1, 0, -1):
        dt = t_grid[i - 1] - t_grid[i]
        t_mid = 0.5 * (t_grid[i] + t_grid[i - 1])
        ax1, ay1, az1 = mw_acc_scalar(x, y, z, t_grid[i], p)
        r = math.sqrt(x * x + y * y + z * z + 1e-6)
        u = r / p[8]
        rho_h = (p[7] / (4.0 * math.pi * p[8] ** 3)) / (u * (1.0 + u) ** 2)
        v2 = vx * vx + vy * vy + vz * vz + 1e-12
        v = math.sqrt(v2)
        X = v / (math.sqrt(2.0) * sig)
        erf_t = math.erf(X) - (2.0 / math.sqrt(math.pi)) * X * math.exp(-X * X)
        a_df = -4.0 * math.pi * (G_KPC_MYR ** 2) * m_lmc * rho_h * lnL * erf_t / (v2 * v)
        ax1 += a_df * vx; ay1 += a_df * vy; az1 += a_df * vz

        xm, ym, zm = x + 0.5 * dt * vx, y + 0.5 * dt * vy, z + 0.5 * dt * vz
        vxm, vym, vzm = vx + 0.5 * dt * ax1, vy + 0.5 * dt * ay1, vz + 0.5 * dt * az1
        ax2, ay2, az2 = mw_acc_scalar(xm, ym, zm, t_mid, p)
        rm = math.sqrt(xm * xm + ym * ym + zm * zm + 1e-6)
        um = rm / p[8]
        rho_hm = (p[7] / (4.0 * math.pi * p[8] ** 3)) / (um * (1.0 + um) ** 2)
        vm2 = vxm * vxm + vym * vym + vzm * vzm + 1e-12
        vm = math.sqrt(vm2)
        Xm = vm / (math.sqrt(2.0) * sig)
        erf_m = math.erf(Xm) - (2.0 / math.sqrt(math.pi)) * Xm * math.exp(-Xm * Xm)
        a_dfm = -4.0 * math.pi * (G_KPC_MYR ** 2) * m_lmc * rho_hm * lnL * erf_m / (vm2 * vm)
        ax2 += a_dfm * vxm; ay2 += a_dfm * vym; az2 += a_dfm * vzm

        x += dt * vxm; y += dt * vym; z += dt * vzm
        vx += dt * ax2; vy += dt * ay2; vz += dt * az2
        lmc_pos[i - 1, 0], lmc_pos[i - 1, 1], lmc_pos[i - 1, 2] = x, y, z
    return lmc_pos


@njit(fastmath=False)
def lmc_acc_with_reflex(x, y, z, lx, ly, lz, m_lmc, rs_lmc):
    if m_lmc <= 0.0:
        return 0.0, 0.0, 0.0
    dx, dy, dz = x - lx, y - ly, z - lz
    r = math.sqrt(dx * dx + dy * dy + dz * dz + 1e-8)
    f = -G_KPC_MYR * m_lmc / ((r + rs_lmc) ** 2 * r)
    rl = math.sqrt(lx * lx + ly * ly + lz * lz + 1e-8)
    fl = -G_KPC_MYR * m_lmc / ((rl + rs_lmc) ** 2 * rl)
    return f * dx + fl * lx, f * dy + fl * ly, f * dz + fl * lz


@njit(fastmath=False)
def subhalo_acc(dx, dy, dz, m_sub, rs_sub, rt_sub, prof_type):
    """Subhalo acceleration: prof_type=0 Hernquist, prof_type=1 exact Baltz+09 TNFW."""
    r2 = dx * dx + dy * dy + dz * dz + 1e-10
    r = math.sqrt(r2)
    if prof_type == 0:
        f = -G_KPC_MYR * m_sub / ((r + rs_sub) ** 2 * r)
        return f * dx, f * dy, f * dz
    x = r / rs_sub
    tau = rt_sub / rs_sub
    t2 = tau * tau
    J_x = (t2 - 1.0) * math.log((1.0 + x) / math.sqrt(1.0 + (x * x) / t2)) + 2.0 * tau * math.atan(x / tau) - (t2 + 1.0) * x / (1.0 + x)
    J_inf = (t2 - 1.0) * math.log(tau) + math.pi * tau - (t2 + 1.0)
    m_enc = m_sub * (J_x / J_inf)
    f = -G_KPC_MYR * m_enc / (r2 * r)
    return f * dx, f * dy, f * dz


@njit(fastmath=False)
def hernquist_proj_mass_frac(u):
    """Exact projected mass fraction G(u) = M_2D(< u*rs)/M for Hernquist (Hernquist 1990 Eq. 37)."""
    if u < 1e-6:
        return 0.0
    if abs(u - 1.0) < 1e-4:
        return (1.0 / 3.0) + (4.0 / 15.0) * (u - 1.0)
    u2 = u * u
    if u < 1.0:
        s = math.sqrt(1.0 - u2)
        return (u2 / (u2 - 1.0)) * (1.0 - math.log((1.0 + s) / u) / s)
    s = math.sqrt(u2 - 1.0)
    return (u2 / (u2 - 1.0)) * (1.0 - math.acos(1.0 / u) / s)


@njit(fastmath=False)
def tnfw_proj_mass_frac(b, rs, rt):
    """16-point quadrature projected mass fraction for exact Baltz+09 TNFW impulse."""
    tau = rt / rs
    t2 = tau * tau
    J_inf = (t2 - 1.0) * math.log(tau) + math.pi * tau - (t2 + 1.0)
    n_q = 16
    dt = (0.5 * math.pi) / n_q
    acc = 0.0
    for k in range(n_q):
        th = (k + 0.5) * dt
        ct = math.cos(th)
        x = (b / ct) / rs
        J_x = (t2 - 1.0) * math.log((1.0 + x) / math.sqrt(1.0 + (x * x) / t2)) + 2.0 * tau * math.atan(x / tau) - (t2 + 1.0) * x / (1.0 + x)
        acc += (J_x / J_inf) * ct
    return acc * dt


@njit(fastmath=False)
def tidal_radius_scalar(x, y, z, vx, vy, vz, m_sat, t_myr, p):
    r2 = x * x + y * y + z * z + 1e-12
    r = math.sqrt(r2)
    rx, ry, rz = x / r, y / r, z / r
    Lx = y * vz - z * vy
    Ly = z * vx - x * vz
    Lz = x * vy - y * vx
    omega2 = (Lx * Lx + Ly * Ly + Lz * Lz) / (r2 * r2)
    eps = 1e-3
    axp, ayp, azp = mw_acc_scalar(x + eps * rx, y + eps * ry, z + eps * rz, t_myr, p)
    axm, aym, azm = mw_acc_scalar(x - eps * rx, y - eps * ry, z - eps * rz, t_myr, p)
    d2phi_dr2 = -((axp * rx + ayp * ry + azp * rz) - (axm * rx + aym * ry + azm * rz)) / (2.0 * eps)
    denom = max(omega2 - d2phi_dr2, 1e-8)
    return (G_KPC_MYR * m_sat / denom) ** (1.0 / 3.0)


@njit(fastmath=False)
def integrate_progenitor_orbit(w0_today, t_age_myr, dt_myr, p, lmc_pos):
    n_steps = int(round(t_age_myr / dt_myr))
    n = n_steps + 1
    t_grid = np.linspace(-t_age_myr, 0.0, n)
    dt = -t_age_myr / n_steps
    orb = np.zeros((n, 6), dtype=np.float64)
    x, y, z, vx, vy, vz = w0_today[0], w0_today[1], w0_today[2], w0_today[3], w0_today[4], w0_today[5]
    orb[n - 1, :] = w0_today
    ax, ay, az = mw_acc_scalar(x, y, z, 0.0, p)
    if p[13] > 0.0:
        alx, aly, alz = lmc_acc_with_reflex(x, y, z, lmc_pos[n - 1, 0], lmc_pos[n - 1, 1], lmc_pos[n - 1, 2], p[13], p[14])
        ax += alx; ay += aly; az += alz
    for i in range(n - 1, 0, -1):
        vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
        x += dt * vx; y += dt * vy; z += dt * vz
        ax, ay, az = mw_acc_scalar(x, y, z, t_grid[i - 1], p)
        if p[13] > 0.0:
            alx, aly, alz = lmc_acc_with_reflex(x, y, z, lmc_pos[i - 1, 0], lmc_pos[i - 1, 1], lmc_pos[i - 1, 2], p[13], p[14])
            ax += alx; ay += aly; az += alz
        vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
        orb[i - 1, 0] = x; orb[i - 1, 1] = y; orb[i - 1, 2] = z
        orb[i - 1, 3] = vx; orb[i - 1, 4] = vy; orb[i - 1, 5] = vz
    return t_grid, orb


def generate_chen25_ics(t_grid, prog_orb, n_pairs, m_sat, p, rng):
    """Exact Chen et al. (2025) Lagrange-point particle-spray release."""
    n_steps = len(t_grid) - 1
    rel_idx = np.linspace(0, n_steps - 1, n_pairs).astype(np.int64)
    mean = np.array([1.6, -30.0, 0.0, 1.0, 20.0, 0.0])
    cov = np.array([
        [0.1225,   0.0,   0.0, 0.0, -4.9,   0.0],
        [   0.0, 529.0,   0.0, 0.0,  0.0,   0.0],
        [   0.0,   0.0, 144.0, 0.0,  0.0,   0.0],
        [   0.0,   0.0,   0.0, 0.0,  0.0,   0.0],
        [  -4.9,   0.0,   0.0, 0.0, 400.0,  0.0],
        [   0.0,   0.0,   0.0, 0.0,  0.0, 484.0],
    ])
    draws = rng.multivariate_normal(mean, cov, size=n_pairs)
    w_init = np.zeros((2 * n_pairs, 6), dtype=np.float64)
    step_init = np.zeros(2 * n_pairs, dtype=np.int64)
    deg2rad = math.pi / 180.0
    for k in range(n_pairs):
        idx = rel_idx[k]
        x, v = prog_orb[idx, :3], prog_orb[idx, 3:]
        rt = tidal_radius_scalar(x[0], x[1], x[2], v[0], v[1], v[2], m_sat, t_grid[idx], p)
        x_hat = x / np.linalg.norm(x)
        L = np.cross(x, v)
        z_hat = L / np.linalg.norm(L)
        phi_v = v - np.dot(v, x_hat) * x_hat
        y_hat = phi_v / np.linalg.norm(phi_v)
        Dr = max(draws[k, 0], 0.2) * rt
        Dv = draws[k, 3] * math.sqrt(2.0 * G_KPC_MYR * m_sat / Dr)
        phi, theta, alpha, beta = draws[k, 1] * deg2rad, draws[k, 2] * deg2rad, draws[k, 4] * deg2rad, draws[k, 5] * deg2rad
        dx_r = (Dr * math.cos(theta) * math.cos(phi)) * x_hat + (Dr * math.cos(theta) * math.sin(phi)) * y_hat
        dx_z = (Dr * math.sin(theta)) * z_hat
        dv_r = (Dv * math.cos(beta) * math.cos(alpha)) * x_hat + (Dv * math.cos(beta) * math.sin(alpha)) * y_hat
        dv_z = (Dv * math.sin(beta)) * z_hat
        w_init[2 * k, :3],     w_init[2 * k, 3:],     step_init[2 * k]     = x - dx_r + dx_z, v - dv_r + dv_z, idx
        w_init[2 * k + 1, :3], w_init[2 * k + 1, 3:], step_init[2 * k + 1] = x + dx_r + dx_z, v + dv_r + dv_z, idx
    return w_init, step_init


@njit(fastmath=False)
def integrate_single_particle_to_time(w_today, t_target, p, lmc_pos, t_grid):
    n_steps = len(t_grid) - 1
    dt_base = (t_grid[n_steps] - t_grid[0]) / n_steps
    i_target = min(max(int(round((t_target - t_grid[0]) / dt_base)), 0), n_steps)
    x, y, z, vx, vy, vz = w_today[0], w_today[1], w_today[2], w_today[3], w_today[4], w_today[5]
    dt = -dt_base
    has_lmc = p[13] > 0.0
    ax, ay, az = mw_acc_scalar(x, y, z, 0.0, p)
    if has_lmc:
        alx, aly, alz = lmc_acc_with_reflex(x, y, z, lmc_pos[n_steps, 0], lmc_pos[n_steps, 1], lmc_pos[n_steps, 2], p[13], p[14])
        ax += alx; ay += aly; az += alz
    for i in range(n_steps, i_target, -1):
        vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
        x += dt * vx; y += dt * vy; z += dt * vz
        inext = i - 1
        ax, ay, az = mw_acc_scalar(x, y, z, t_grid[inext], p)
        if has_lmc:
            alx, aly, alz = lmc_acc_with_reflex(x, y, z, lmc_pos[inext, 0], lmc_pos[inext, 1], lmc_pos[inext, 2], p[13], p[14])
            ax += alx; ay += aly; az += alz
        vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
    out = np.empty(6, dtype=np.float64)
    out[0], out[1], out[2], out[3], out[4], out[5] = x, y, z, vx, vy, vz
    return out


@njit(parallel=True, fastmath=False)
def integrate_particles_to_times(w_batch, t_targets, p, lmc_pos, t_grid):
    n = w_batch.shape[0]
    out = np.empty((n, 6), dtype=np.float64)
    for j in prange(n):
        res = integrate_single_particle_to_time(w_batch[j], t_targets[j], p, lmc_pos, t_grid)
        for k in range(6):
            out[j, k] = res[k]
    return out


@njit(parallel=True, fastmath=False)
def integrate_stream_hybrid_exact(
    w_init, step_init, t_grid, p, lmc_pos,
    dir_m, dir_rs, dir_rt, dir_prof, dir_timp, dir_twin, dir_x0, dir_v0,
    imp_m, imp_rs, imp_rt, imp_prof, imp_step, imp_x0, imp_v0
):
    """
    Hybrid exact 6D symplectic KDK stream integrator:
    - Direct finite-time curved-trajectory 6D integration with automatic local sub-stepping for M >= M_split.
    - Exact analytical 3D Hernquist / 16-pt TNFW impulse kicks for fast compact M < M_split encounters.
    """
    n_p = w_init.shape[0]
    n_steps = len(t_grid) - 1
    dt_base = (t_grid[n_steps] - t_grid[0]) / n_steps
    n_dir = len(dir_m)
    n_imp = len(imp_m)
    has_lmc = p[13] > 0.0

    dir_a0 = np.zeros((n_dir, 3), dtype=np.float64)
    dir_vrel = np.zeros(n_dir, dtype=np.float64)
    for j in range(n_dir):
        ax0, ay0, az0 = mw_acc_scalar(dir_x0[j, 0], dir_x0[j, 1], dir_x0[j, 2], dir_timp[j], p)
        dir_a0[j, 0], dir_a0[j, 1], dir_a0[j, 2] = ax0, ay0, az0
        dir_vrel[j] = math.sqrt(dir_v0[j, 0] ** 2 + dir_v0[j, 1] ** 2 + dir_v0[j, 2] ** 2) + 0.22

    max_act = 1
    for i in range(n_steps + 1):
        t = t_grid[i]
        cnt = 0
        for j in range(n_dir):
            if abs(t - dir_timp[j]) <= dir_twin[j]:
                cnt += 1
        if cnt > max_act:
            max_act = cnt
    act_idx = np.full((n_steps + 1, max_act), -1, dtype=np.int64)
    act_cnt = np.zeros(n_steps + 1, dtype=np.int64)
    step_nsub = np.ones(n_steps, dtype=np.int64)
    for i in range(n_steps + 1):
        t = t_grid[i]
        c = 0
        for j in range(n_dir):
            if abs(t - dir_timp[j]) <= dir_twin[j]:
                act_idx[i, c] = j
                c += 1
        act_cnt[i] = c
    for i in range(n_steps):
        t_mid = 0.5 * (t_grid[i] + t_grid[i + 1])
        ns_req = 1
        for c in range(act_cnt[i]):
            j = act_idx[i, c]
            t_cross = max(dir_rs[j], 0.01) / max(dir_vrel[j], 0.05)
            if abs(t_mid - dir_timp[j]) <= max(6.0 * t_cross, 2.0 * dt_base):
                req = min(32, int(math.ceil(dt_base / max(0.2 * t_cross, 0.01))))
                if req > ns_req:
                    ns_req = req
        step_nsub[i] = ns_req

    max_imp_step = 1
    imp_cnt = np.zeros(n_steps + 1, dtype=np.int64)
    for j in range(n_imp):
        st = imp_step[j]
        if 0 <= st <= n_steps:
            imp_cnt[st] += 1
            if imp_cnt[st] > max_imp_step:
                max_imp_step = imp_cnt[st]
    imp_idx = np.full((n_steps + 1, max_imp_step), -1, dtype=np.int64)
    imp_fill = np.zeros(n_steps + 1, dtype=np.int64)
    for j in range(n_imp):
        st = imp_step[j]
        if 0 <= st <= n_steps:
            imp_idx[st, imp_fill[st]] = j
            imp_fill[st] += 1

    w_out = np.zeros((n_p, 6), dtype=np.float64)
    for ip in prange(n_p):
        i0 = step_init[ip]
        x, y, z = w_init[ip, 0], w_init[ip, 1], w_init[ip, 2]
        vx, vy, vz = w_init[ip, 3], w_init[ip, 4], w_init[ip, 5]

        t_curr = t_grid[i0]
        ax, ay, az = mw_acc_scalar(x, y, z, t_curr, p)
        if has_lmc:
            alx, aly, alz = lmc_acc_with_reflex(x, y, z, lmc_pos[i0, 0], lmc_pos[i0, 1], lmc_pos[i0, 2], p[13], p[14])
            ax += alx; ay += aly; az += alz
        for c in range(act_cnt[i0]):
            j = act_idx[i0, c]
            ds = t_curr - dir_timp[j]
            sx_p = dir_x0[j, 0] + dir_v0[j, 0] * ds + 0.5 * dir_a0[j, 0] * ds * ds
            sy_p = dir_x0[j, 1] + dir_v0[j, 1] * ds + 0.5 * dir_a0[j, 1] * ds * ds
            sz_p = dir_x0[j, 2] + dir_v0[j, 2] * ds + 0.5 * dir_a0[j, 2] * ds * ds
            sx, sy, sz = subhalo_acc(x - sx_p, y - sy_p, z - sz_p, dir_m[j], dir_rs[j], dir_rt[j], dir_prof[j])
            ax += sx; ay += sy; az += sz

        for i in range(i0, n_steps):
            ns = step_nsub[i]
            dt = dt_base / ns
            inext = i + 1
            cnt_act = act_cnt[inext]
            for s in range(ns):
                vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az
                x += dt * vx; y += dt * vy; z += dt * vz
                t_curr = t_grid[i] + (s + 1) * dt
                ax, ay, az = mw_acc_scalar(x, y, z, t_curr, p)
                if has_lmc:
                    frac = (s + 1.0) / ns
                    lx = lmc_pos[i, 0] + frac * (lmc_pos[inext, 0] - lmc_pos[i, 0])
                    ly = lmc_pos[i, 1] + frac * (lmc_pos[inext, 1] - lmc_pos[i, 1])
                    lz = lmc_pos[i, 2] + frac * (lmc_pos[inext, 2] - lmc_pos[i, 2])
                    alx, aly, alz = lmc_acc_with_reflex(x, y, z, lx, ly, lz, p[13], p[14])
                    ax += alx; ay += aly; az += alz
                for c in range(cnt_act):
                    j = act_idx[inext, c]
                    ds = t_curr - dir_timp[j]
                    sx_p = dir_x0[j, 0] + dir_v0[j, 0] * ds + 0.5 * dir_a0[j, 0] * ds * ds
                    sy_p = dir_x0[j, 1] + dir_v0[j, 1] * ds + 0.5 * dir_a0[j, 1] * ds * ds
                    sz_p = dir_x0[j, 2] + dir_v0[j, 2] * ds + 0.5 * dir_a0[j, 2] * ds * ds
                    sx, sy, sz = subhalo_acc(x - sx_p, y - sy_p, z - sz_p, dir_m[j], dir_rs[j], dir_rt[j], dir_prof[j])
                    ax += sx; ay += sy; az += sz
                vx += 0.5 * dt * ax; vy += 0.5 * dt * ay; vz += 0.5 * dt * az

            nc_imp = imp_cnt[inext]
            if nc_imp > 0:
                for c in range(nc_imp):
                    j = imp_idx[inext, c]
                    rx, ry, rz = x - imp_x0[j, 0], y - imp_x0[j, 1], z - imp_x0[j, 2]
                    if rx * rx + ry * ry + rz * rz > 36.0:
                        continue
                    wx, wy, wz = imp_v0[j, 0] - vx, imp_v0[j, 1] - vy, imp_v0[j, 2] - vz
                    w2 = wx * wx + wy * wy + wz * wz + 1e-10
                    w = math.sqrt(w2)
                    rdw = (rx * wx + ry * wy + rz * wz) / w2
                    bx, by, bz = rx - rdw * wx, ry - rdw * wy, rz - rdw * wz
                    b2 = bx * bx + by * by + bz * bz + 1e-10
                    b = math.sqrt(b2)
                    f_proj = hernquist_proj_mass_frac(b / imp_rs[j]) if imp_prof[j] == 0 else tnfw_proj_mass_frac(b, imp_rs[j], imp_rt[j])
                    pref = -2.0 * G_KPC_MYR * imp_m[j] * f_proj / (w * b2)
                    vx += pref * bx; vy += pref * by; vz += pref * bz

        w_out[ip, 0], w_out[ip, 1], w_out[ip, 2] = x, y, z
        w_out[ip, 3], w_out[ip, 4], w_out[ip, 5] = vx, vy, vz
    return w_out


def calibrate_c0_for_fsub(f_sub_target=0.075, m_vir=1.3e12, r_vir=230.0):
    r = np.linspace(0.5, r_vir, 2000)
    ein = np.exp(-(2.0 / ALPHA_R) * ((r / R_M2) ** ALPHA_R - 1.0))
    vol_int = np.trapezoid(4.0 * np.pi * r**2 * ein, r)
    logm = np.linspace(5.0, 9.0, 2000)
    M = 10.0 ** logm
    mass_int = np.trapezoid(M * (M / M0_REF) ** SLOPE_SHMF * (M * np.log(10.0)), logm)
    return f_sub_target * m_vir / (vol_int * mass_int)


C0_CDM = calibrate_c0_for_fsub(0.075)


def rs_cdm_hernquist(M):
    return 1.05 * np.sqrt(M / 1e8)


def rs_chandra26_stripped(M, rng=None, with_scatter=True):
    r50 = 0.4 * (M / 1e7) ** 0.4
    rs_h = r50 / (1.0 + math.sqrt(2.0))
    if with_scatter and rng is not None:
        rs_h = rs_h * np.exp(rng.normal(0.0, 0.4, size=np.shape(M)))
    return rs_h


def compute_encounter_rate_table(t_grid, prog_orb, l_obs_kpc=15.0, b_fac=5.0,
                                 logm_min=5.0, logm_max=9.0, norm=1.0,
                                 sigma_kms=180.0, disk_fac=0.7):
    t_age_myr = t_grid[-1] - t_grid[0]
    t_since_start = t_grid - t_grid[0]
    r_orb = np.sqrt(np.sum(prog_orb[:, :3] ** 2, axis=1))
    ein_t = np.exp(-(2.0 / ALPHA_R) * ((r_orb / R_M2) ** ALPHA_R - 1.0))
    time_weight = (t_since_start / t_age_myr) * ein_t
    I_time = l_obs_kpc * np.trapezoid(time_weight, t_grid)

    logm_grid = np.linspace(logm_min, logm_max, 500)
    M_grid = 10.0 ** logm_grid
    dn0_dlogm = C0_CDM * norm * disk_fac * (M_grid / M0_REF) ** SLOPE_SHMF * (M_grid * np.log(10.0))
    b_max_grid = b_fac * rs_cdm_hernquist(M_grid)
    sig = sigma_kms * KMS_TO_KPC_MYR
    dN_dlogm = math.sqrt(2.0 * math.pi) * sig * b_max_grid * dn0_dlogm * I_time
    return float(np.trapezoid(dN_dlogm, logm_grid)), logm_grid, dN_dlogm, time_weight


def run_hybrid_sim(wic, sic, tg, p, lmc_p, sub_tuple, m_split=1e7):
    ef = np.zeros(0, dtype=np.float64)
    ei = np.zeros(0, dtype=np.int64)
    e3 = np.zeros((0, 3), dtype=np.float64)
    m, rs, rt, prof, timp, twin, x0, v0 = sub_tuple
    if len(m) == 0:
        return integrate_stream_hybrid_exact(wic, sic, tg, p, lmc_p, ef, ef, ef, ei, ef, ef, e3, e3, ef, ef, ef, ei, ei, e3, e3)
    dt_base = (tg[-1] - tg[0]) / (len(tg) - 1)
    is_dir = m >= m_split
    is_imp = ~is_dir
    imp_steps = np.clip(np.round((timp[is_imp] - tg[0]) / dt_base).astype(np.int64), 1, len(tg) - 2)
    return integrate_stream_hybrid_exact(
        wic, sic, tg, p, lmc_p,
        m[is_dir], rs[is_dir], rt[is_dir], prof[is_dir], timp[is_dir], twin[is_dir], x0[is_dir], v0[is_dir],
        m[is_imp], rs[is_imp], rt[is_imp], prof[is_imp], imp_steps, x0[is_imp], v0[is_imp]
    )


# Shifted present-day GD-1 progenitor state at phi1 = -40 deg along the fitted orbit
W0_GD1_M40 = np.array([
    -12.755049504457023, -0.6574789674003431, 6.015485175889992,
    -0.06958470163032651, -0.23013804795823892, -0.12570190985072022
], dtype=np.float64)

# Four parametric 5-8 Gyr stream/host configurations and their prior weights
CONFIG_SPECS = {
    'A_static_5Gyr_2e4':    dict(w0=W0_GD1_M25, t_age=5000.0, m_sat=2.0e4, mw_mode='static',            weight=0.45,  l_obs=15.0, ic_seed=101),
    'B_static_8Gyr_5e4':    dict(w0=W0_GD1_M25, t_age=8000.0, m_sat=5.0e4, mw_mode='static',            weight=0.20,  l_obs=15.0, ic_seed=202),
    'C_prog40_6Gyr_3e4':    dict(w0=W0_GD1_M40, t_age=6000.0, m_sat=3.0e4, mw_mode='static',            weight=0.175, l_obs=15.0, ic_seed=303),
    'D_evolLMC_triax_5Gyr': dict(w0=W0_GD1_M25, t_age=5000.0, m_sat=2.0e4, mw_mode='evolving_triax_lmc', weight=0.175, l_obs=15.0, ic_seed=404),
}


def measure_density_morphology(p1_in, dp2_in, weights=None, nbins=32, poly_deg=3):
    """
    Unified 1D longitudinal density power spectrum P_dd(k) and 2D stream morphology
    extractor applied identically to real Gaia DR3 / DESI DR2 catalogs and simulated streams
    over phi1 in [-64, 0] deg, |dp2| < 2.0 deg.
    """
    p1 = np.asarray(p1_in, dtype=np.float64)
    dp2 = np.asarray(dp2_in, dtype=np.float64)
    w = np.ones_like(p1) if weights is None else np.asarray(weights, dtype=np.float64)

    m = (p1 >= -64.0) & (p1 < 0.0) & (np.abs(dp2) < 2.0) & np.isfinite(p1) & np.isfinite(dp2) & np.isfinite(w) & (w > 0)
    p1, dp2, w = p1[m], dp2[m], w[m]
    n_tot = len(p1)
    if n_tot < 40:
        return dict(
            N_range=int(n_tot), P_lowk=np.nan, P_lowk_1621=np.nan, P_midk=np.nan, P_shot=np.nan,
            P_lowk_raw=np.nan, P_midk_raw=np.nan,
            gap_depth=np.nan, gap_narrow=np.nan, gap_phi1=np.nan,
            max_spur=np.nan, spur_phi1=np.nan, mean_off=np.nan,
            gd1_spur_asym=np.nan, gd1_spur_pos_frac=np.nan,
            widths_3bin=[np.nan, np.nan, np.nan], wid_med=np.nan, wid_max=np.nan,
            wiggle_rms=np.nan, freqs=[], P_raw=[], P_sub=[], core_frac=[], core_cen=[]
        )

    L = 64.0
    dx = L / nbins
    edges = np.linspace(-64.0, 0.0, nbins + 1)
    cen = 0.5 * (edges[:-1] + edges[1:])
    cnts, _ = np.histogram(p1, bins=edges, weights=w)
    cnts_w2, _ = np.histogram(p1, bins=edges, weights=w * w)
    sm = np.maximum(np.poly1d(np.polyfit(cen, cnts, poly_deg))(cen), 0.15 * max(np.mean(cnts), 1e-6))
    delta = cnts / sm - 1.0
    win = np.hanning(nbins)
    wn = float(np.mean(win ** 2))
    freqs = np.fft.rfftfreq(nbins, d=dx)
    P_raw = (L / (nbins ** 2 * wn)) * (np.abs(np.fft.rfft(delta * win)) ** 2)
    P_shot = float(dx * np.mean((win ** 2) * (cnts_w2 / (sm ** 2))) / wn)
    P_sub = P_raw - P_shot

    m_low = (freqs >= 1.0 / 32.0 - 1e-9) & (freqs <= 1.0 / 16.0 + 1e-9)
    m_low1621 = (freqs >= 1.0 / 22.0) & (freqs <= 1.0 / 15.5)
    m_mid = (freqs > 1.0 / 16.0 + 1e-9) & (freqs <= 1.0 / 6.4 + 1e-9)
    P_lowk = float(np.mean(P_sub[m_low]))
    P_lowk_1621 = float(np.mean(P_sub[m_low1621])) if np.any(m_low1621) else P_lowk
    P_midk = float(np.mean(P_sub[m_mid]))

    # Core (|dp2| < 0.6 deg) 6-deg smoothed and 2-deg unsmoothed gap depth
    core = np.abs(dp2) < 0.6
    c_core, _ = np.histogram(p1[core], bins=edges, weights=w[core])
    base_cc = np.maximum(np.poly1d(np.polyfit(cen, c_core, poly_deg))(cen), 0.20 * max(np.mean(c_core), 1e-6))
    c_frac = c_core / base_cc
    sm3 = np.convolve(c_frac, np.ones(3) / 3.0, mode='same')
    i_min = 2 + int(np.argmin(sm3[2:-2]))
    gap_depth = float(1.0 - sm3[i_min])
    gap_narrow = float(1.0 - np.min(c_frac[2:-2]))
    gap_phi1 = float(cen[i_min])

    # Sliding 12-deg window one-sided spur asymmetry (0.45 <= |dp2| < 1.8 deg)
    best_sp, best_sp_p1 = 0.0, -36.0
    off_fracs = []
    for p1c in np.arange(-56.0, -7.9, 2.0):
        mw = (p1 >= p1c - 6.0) & (p1 < p1c + 6.0)
        wtot = float(np.sum(w[mw]))
        if np.sum(mw) < 10 or wtot <= 0:
            continue
        wpos = float(np.sum(w[mw & (dp2 >= 0.45) & (dp2 < 1.8)]))
        wneg = float(np.sum(w[mw & (dp2 <= -0.45) & (dp2 > -1.8)]))
        asym = abs(wpos - wneg) / wtot
        off_fracs.append((wpos + wneg) / wtot)
        if asym > best_sp:
            best_sp = asym
            best_sp_p1 = float(p1c)
    mean_off = float(np.mean(off_fracs)) if off_fracs else np.nan

    # GD-1 nominal spur window [-42, -28] deg
    mgd = (p1 >= -42.0) & (p1 < -28.0)
    wgd = float(np.sum(w[mgd]))
    if wgd > 0:
        wgd_p = float(np.sum(w[mgd & (dp2 >= 0.45) & (dp2 < 1.8)]))
        wgd_n = float(np.sum(w[mgd & (dp2 <= -0.45) & (dp2 > -1.8)]))
        gd1_spur_asym = abs(wgd_p - wgd_n) / wgd
        gd1_spur_pos_frac = wgd_p / wgd
    else:
        gd1_spur_asym, gd1_spur_pos_frac = np.nan, np.nan

    # 3-bin thin MAD width (|dp2| < 1.5 deg)
    widths_3bin = []
    for a, b in [(-60.0, -40.0), (-40.0, -20.0), (-20.0, 0.0)]:
        mb = (p1 >= a) & (p1 < b) & (np.abs(dp2) < 1.5)
        if np.sum(mb) >= 8:
            x = dp2[mb]
            widths_3bin.append(float(1.4826 * np.median(np.abs(x - np.median(x)))))
        else:
            widths_3bin.append(np.nan)
    wid_med = float(np.nanmedian(widths_3bin))
    wid_max = float(np.nanmax(widths_3bin))

    # 4-deg binned core centroid wiggle RMS (std of medians in |dp2| < 0.6 deg)
    e4 = np.linspace(-64.0, 0.0, 17)
    meds = []
    for i in range(16):
        mb = (p1 >= e4[i]) & (p1 < e4[i + 1]) & (np.abs(dp2) < 0.6)
        if np.sum(mb) >= 5:
            meds.append(float(np.median(dp2[mb])))
    wiggle_rms = float(np.std(meds)) if len(meds) >= 6 else np.nan

    return dict(
        N_range=int(n_tot),
        P_lowk=P_lowk, P_lowk_1621=P_lowk_1621, P_midk=P_midk, P_shot=P_shot,
        P_lowk_raw=float(np.mean(P_raw[m_low])), P_midk_raw=float(np.mean(P_raw[m_mid])),
        gap_depth=gap_depth, gap_narrow=gap_narrow, gap_phi1=gap_phi1,
        max_spur=float(best_sp), spur_phi1=float(best_sp_p1), mean_off=mean_off,
        gd1_spur_asym=float(gd1_spur_asym), gd1_spur_pos_frac=float(gd1_spur_pos_frac),
        widths_3bin=widths_3bin, wid_med=wid_med, wid_max=wid_max,
        wiggle_rms=wiggle_rms,
        freqs=[float(x) for x in freqs], P_raw=[float(x) for x in P_raw], P_sub=[float(x) for x in P_sub],
        core_frac=[float(x) for x in c_frac], core_cen=[float(x) for x in cen],
    )


def measure_stream_observables_full(w_fin, poly_p2_u, poly_v_u, rng_sub=None, n_gaia=952):
    """
    Full 35-observable kinematic + 1D P_dd(k) + 2D morphology extractor for simulated streams,
    using the exact same measure_density_morphology() applied to real Gaia DR3 data, plus
    exact N=952 Gaia finite-sample subsampling (_g suffix).
    """
    p1, p2, _, _, _, vg = galcen_to_gd1_obs(w_fin[:, :3], w_fin[:, 3:])
    dv_u = vg - poly_v_u(p1)
    dp2_u = p2 - poly_p2_u(p1)

    bins3 = [(-60.0, -40.0), (-40.0, -20.0), (-20.0, 0.0)]
    bins3_cen = [-50.0, -30.0, -10.0]

    # Refit smooth 4th-order track to perturbed stream (as observers do)
    in_r = (p1 >= -68.0) & (p1 <= 8.0) & (np.abs(dp2_u) < 4.0) & (np.abs(dv_u) < 35.0)
    if np.sum(in_r) < 60:
        return None
    pp2 = np.poly1d(np.polyfit(p1[in_r], p2[in_r], 4))
    pv_f = np.poly1d(np.polyfit(p1[in_r], vg[in_r], 4))
    dp2 = p2 - pp2(p1)
    dv_f = vg - pv_f(p1)

    sv_unp, sv_fit, sv_thin, sv_thin15, wid_unp, cnts3 = [], [], [], [], [], []
    for a, b in bins3:
        m_u = (p1 >= a) & (p1 < b) & (np.abs(dv_u) < 30.0) & (np.abs(dp2_u) < 3.0)
        m_f = (p1 >= a) & (p1 < b) & (np.abs(dv_f) < 30.0) & (dp2 > -0.75) & (dp2 < 2.0)
        m_t = (p1 >= a) & (p1 < b) & (np.abs(dv_f) < 30.0) & (np.abs(dp2) < 0.75)
        m_t15 = (p1 >= a) & (p1 < b) & (np.abs(dv_f) < 15.0) & (np.abs(dp2) < 0.75)
        cnts3.append(int(np.sum(m_u)))
        sv_unp.append(float(np.std(dv_u[m_u])) if np.sum(m_u) >= 8 else np.nan)
        sv_fit.append(float(np.std(dv_f[m_f])) if np.sum(m_f) >= 8 else np.nan)
        sv_thin.append(float(np.std(dv_f[m_t])) if np.sum(m_t) >= 8 else np.nan)
        sv_thin15.append(float(np.std(dv_f[m_t15])) if np.sum(m_t15) >= 8 else np.nan)
        if np.sum(m_u) >= 8:
            x = dp2_u[m_u]
            wid_unp.append(float(1.4826 * np.median(np.abs(x - np.median(x)))))
        else:
            wid_unp.append(np.nan)

    bin_ratio = float(min(cnts3) / max(max(cnts3), 1))

    def _rloc(sv_list):
        if any(not np.isfinite(x) for x in sv_list):
            return np.nan
        s = sorted(sv_list)
        return float(s[2] / max(0.5 * (s[0] + s[1]), 1e-6))

    # 6-bin 10-deg dispersion localization
    sv6 = []
    for a in range(-60, 0, 10):
        m6 = (p1 >= a) & (p1 < a + 10) & (np.abs(dv_u) < 30.0) & (np.abs(dp2_u) < 3.0)
        sv6.append(float(np.std(dv_u[m6])) if np.sum(m6) >= 6 else np.nan)
    R_loc_6 = float(np.nanmax(sv6) / max(np.nanmedian(sv6), 1e-6)) if np.any(np.isfinite(sv6)) else np.nan

    # Intrinsic density & morphology
    m_d = (p1 >= -64.0) & (p1 < 0.0) & (np.abs(dp2) < 2.0) & (np.abs(dv_u) < 30.0)
    p1_d, dp2_d = p1[m_d], dp2[m_d]
    dm = measure_density_morphology(p1_d, dp2_d)

    # Gaia N=952 subsampled density & morphology
    if rng_sub is not None and len(p1_d) > n_gaia:
        idx_g = rng_sub.choice(len(p1_d), size=n_gaia, replace=False)
        dmg = measure_density_morphology(p1_d[idx_g], dp2_d[idx_g])
    else:
        dmg = dm

    i_svmax = int(np.nanargmax(sv_unp)) if np.any(np.isfinite(sv_unp)) else 1
    p1_svmax = bins3_cen[i_svmax]

    return {
        'sv_unp': sv_unp,
        'sv_fit': sv_fit,
        'sv_thin': sv_thin,
        'sv_thin15': sv_thin15,
        'wid_mad': dm['widths_3bin'],
        'wid_max': dm['wid_max'],
        'wid_med': dm['wid_med'],
        'wid_unp_max': float(np.nanmax(wid_unp)),
        'bin_ratio': bin_ratio,
        'R_loc_unp': _rloc(sv_unp),
        'R_loc_fit': _rloc(sv_fit),
        'R_loc_thin': _rloc(sv_thin),
        'R_loc_6': R_loc_6,
        'P_lowk': dm['P_lowk'],
        'P_lowk_1621': dm['P_lowk_1621'],
        'P_midk': dm['P_midk'],
        'gap_depth': dm['gap_depth'],
        'gap_narrow': dm['gap_narrow'],
        'max_spur': dm['max_spur'],
        'mean_off': dm['mean_off'],
        'wiggle_rms': dm['wiggle_rms'],
        'coloc_spur_sv': float(abs(dm['spur_phi1'] - p1_svmax)) if np.isfinite(dm['spur_phi1']) else np.nan,
        'coloc_gap_sv': float(abs(dm['gap_phi1'] - p1_svmax)) if np.isfinite(dm['gap_phi1']) else np.nan,
        'P_lowk_g': dmg['P_lowk'],
        'P_lowk_1621_g': dmg['P_lowk_1621'],
        'P_midk_g': dmg['P_midk'],
        'gap_depth_g': dmg['gap_depth'],
        'gap_narrow_g': dmg['gap_narrow'],
        'max_spur_g': dmg['max_spur'],
        'mean_off_g': dmg['mean_off'],
        'wiggle_rms_g': dmg['wiggle_rms'],
        'coloc_spur_sv_g': float(abs(dmg['spur_phi1'] - p1_svmax)) if np.isfinite(dmg['spur_phi1']) else np.nan,
        'coloc_gap_sv_g': float(abs(dmg['gap_phi1'] - p1_svmax)) if np.isfinite(dmg['gap_phi1']) else np.nan,
    }
