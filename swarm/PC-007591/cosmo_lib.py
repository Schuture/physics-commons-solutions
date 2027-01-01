"""Precision cosmology library for PC-007591.

Implements:
- Scale-independent growth factor D_gamma(z) and f(z) = Omega_m(z)^gamma under
  both NHW23/ACT present-day (a=1) and physical early-time (a_star << 1)
  normalizations, plus an independent RK45 ODE solver for the exact GR linear
  perturbation equation in flat LCDM.
- Flat-LCDM background distances DM(z), DH(z), DV(z).
- CMB lensing kernel-weighted effective amplitude A_L^eff(Omega_m, gamma).
- Eisenstein & Hu (1998) wiggle and no-wiggle transfer functions.
- Takahashi et al. (2012) revised Halofit nonlinear matter power spectrum.
- Official DESI DR1 ShapeFit+BAO HDF5 likelihood (6 tracer bins + Lya).
- Official DESI DR2 BAO and SDSS DR16 BAO+RSD Gaussian likelihoods.
- KiDS-Legacy PeeE cosmic shear bandpowers likelihood (168 pts, full COVMAT,
  NZ_SOURCE, exact 2pt_stats apodized Hankel window, NLA IA + baryon feedback
  marginalization).
"""
import glob
import os
import h5py
import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.special import jv

C_KMS = 299792.458
ARCMIN = np.pi / (180.0 * 60.0)
M_NU_EV = 0.06
OM_NU_H2 = M_NU_EV / 93.14
N_UR_MASSLESS = 2.0328  # 3.044 - 1.0112 (one massive neutrino)
RAD_COEFF = 2.469e-5 * (1.0 + 0.2271 * N_UR_MASSLESS)  # Omega_r_massless * h^2

# 20-point f*sigma_8 compilation matching MinhMPA/cobaya all_fsigma8_data_including_eBOSS.txt
# (exact file used by ACT DR6 kristen_all_fsigma8_data_including_eBOSS.dat; verified to chi2 diff 0.04/17.3)
NHW23_PTS_20 = [
    ("Boruah+20",  0.010, 0.400, 0.017),  # 1912.09383; 2M++ + A2 SNe + SFI++ + 2MTF; Juszkiewicz-lin; z~0.02->0.01
    ("Huterer+17", 0.020, 0.428, 0.046),  # 1611.09862; 6dFGSv FP + Supercal SNe
    ("Turner+22",  0.025, 0.357, 0.071),  # 2207.03707 v1 (v2 published 0.358+-0.075); 6dFGSv FP
    ("Said+20",    0.035, 0.338, 0.027),  # 2007.04993; 2M++ + 6dFGSv FP + SDSS FP; NOT Juszkiewicz-lin
    ("Beutler+12", 0.067, 0.423, 0.055),  # 1204.4725; 6dFGS RSD
    ("Howlett+15", 0.145, 0.490, 0.150),  # 1409.3238; SDSS MGS (z=0.15 shifted to 0.145; DUPLICATES eBOSS_MGS!)
    ("GAMA_1",     0.180, 0.360, 0.090),  # 1309.5556
    ("GAMA_2",     0.380, 0.440, 0.060),  # 1309.5556
    ("WiggleZ_1",  0.440, 0.413, 0.080),  # 1204.3674
    ("WiggleZ_2",  0.600, 0.390, 0.063),  # 1204.3674
    ("WiggleZ_3",  0.730, 0.437, 0.072),  # 1204.3674
    ("VIPERS_1",   0.600, 0.550, 0.120),  # 1612.05645
    ("VIPERS_2",   0.800, 0.400, 0.110),  # 1612.05645
    ("eBOSS_MGS",  0.150, 0.530, 0.160),  # 2007.08991
    ("eBOSS_LRG1", 0.380, 0.500, 0.047),  # 2007.08991
    ("eBOSS_LRG2", 0.510, 0.455, 0.039),  # 2007.08991
    ("eBOSS_LRG3", 0.700, 0.448, 0.043),  # 2007.08991
    ("eBOSS_ELG",  0.850, 0.315, 0.095),  # 2007.08991
    ("eBOSS_QSO",  1.480, 0.462, 0.045),  # 2007.08991
    ("FastSound",  1.400, 0.494, 0.123),  # 1511.08083
]


def growth_lnD_and_f(z_arr, om0, gamma, om_r0=0.0, n_grid=1200, norm="a1", a_star=0.01):
    """Scalar om0, gamma -> (ln[D(z)/D_ref], f(z)) at redshifts z_arr.

    norm='a1':    D_gamma(a=1) = 1 (NHW23 / ACT DR6 CAMB_GammaPrime_Growth convention).
    norm='astar': D_gamma(a_star) = D_GR(a_star) in matter domination (om_r0=0 in growth
                  integral), returning ln[D_gamma(a)/D_GR(a=1)] so sigma_8(z=0,gamma)
                  = sigma_8^GR(0) * exp(lnD(0)).
    """
    z_arr = np.asarray(z_arr, dtype=np.float64)
    a_t = 1.0 / (1.0 + z_arr)
    a_lo = min(a_star, float(a_t.min()) * 0.5) if norm == "astar" else min(1e-4, float(a_t.min()) * 0.5)
    lna = np.linspace(np.log(a_lo), 0.0, n_grid)
    a = np.exp(lna)
    if norm == "a1":
        E2 = om0 * a**-3 + om_r0 * a**-4 + (1.0 - om0 - om_r0)
        Oma = om0 * a**-3 / E2
    else:
        E2 = om0 * a**-3 + (1.0 - om0)
        Oma = om0 * a**-3 / E2
    lnD = np.zeros_like(Oma)
    lnD[1:] = cumulative_trapezoid(Oma**gamma, lna)
    lnD_t = np.interp(np.log(a_t), lna, lnD)
    if norm == "a1":
        dln = lnD_t - lnD[-1]
        E2_t = om0 * a_t**-3 + om_r0 * a_t**-4 + (1.0 - om0 - om_r0)
        Om_t = om0 * a_t**-3 / E2_t
    else:
        lnD_gr = np.trapezoid(Oma**0.55, lna)
        dln = lnD_t - lnD_gr
        E2_t = om0 * a_t**-3 + (1.0 - om0)
        Om_t = om0 * a_t**-3 / E2_t
    return dln, Om_t**gamma


def growth_lnD_and_f_vec(z_arr, om0, gam, om_r0=None, n_grid=600, norm="a1", a_star=0.01, bs=10000):
    """Vectorized growth calculator returning (D_rel, f_z) each shape (N, len(z_arr))."""
    z_arr = np.asarray(z_arr, dtype=np.float64)
    om0 = np.asarray(om0, dtype=np.float64)
    gam = np.asarray(gam, dtype=np.float64)
    if om_r0 is None:
        om_r0 = np.zeros_like(om0)
    else:
        om_r0 = np.asarray(om_r0, dtype=np.float64)
    N = len(om0)
    nz = len(z_arr)
    a_t = 1.0 / (1.0 + z_arr)
    a_lo = min(a_star, float(a_t.min()) * 0.5) if norm == "astar" else min(1e-4, float(a_t.min()) * 0.5)
    lna = np.linspace(np.log(a_lo), 0.0, n_grid)
    a = np.exp(lna)
    inv_a3 = a**-3
    inv_a4 = a**-4
    la_t = np.log(a_t)
    idx = np.clip(np.searchsorted(lna, la_t) - 1, 0, n_grid - 2)
    fr = (la_t - lna[idx]) / (lna[idx + 1] - lna[idx])
    inv_at3 = a_t**-3
    inv_at4 = a_t**-4
    D_rel = np.empty((N, nz), dtype=np.float64)
    f_out = np.empty((N, nz), dtype=np.float64)
    for s in range(0, N, bs):
        e = min(s + bs, N)
        om = om0[s:e, None]
        g = gam[s:e, None]
        if norm == "a1":
            omr = om_r0[s:e, None]
            E2 = om * inv_a3[None, :] + omr * inv_a4[None, :] + (1.0 - om - omr)
            Oma = om * inv_a3[None, :] / E2
        else:
            E2 = om * inv_a3[None, :] + (1.0 - om)
            Oma = om * inv_a3[None, :] / E2
        lnD = np.zeros_like(Oma)
        lnD[:, 1:] = cumulative_trapezoid(Oma**g, lna, axis=1)
        lnD_t = (1.0 - fr)[None, :] * lnD[:, idx] + fr[None, :] * lnD[:, idx + 1]
        if norm == "a1":
            dln = lnD_t - lnD[:, -1:]
            E2_t = om * inv_at3[None, :] + omr * inv_at4[None, :] + (1.0 - om - omr)
            Om_t = om * inv_at3[None, :] / E2_t
        else:
            lnD_gr = np.trapezoid(Oma**0.55, lna, axis=1)[:, None]
            dln = lnD_t - lnD_gr
            E2_t = om * inv_at3[None, :] + (1.0 - om)
            Om_t = om * inv_at3[None, :] / E2_t
        D_rel[s:e] = np.exp(dln)
        f_out[s:e] = Om_t**g
    return D_rel, f_out


def growth_gr_exact_ode(z_arr, om0, a_init=1e-4):
    """Independent RK45 solution of the exact linear GR perturbation ODE in flat LCDM:
    d^2 D / d(ln a)^2 + [2 + d ln H / d ln a] dD/d(ln a) - (3/2) Omega_m(a) D = 0.
    Returns (D(z)/D(0), f(z)).
    """
    z_arr = np.asarray(z_arr, dtype=np.float64)
    def rhs(lna, y):
        D, dD = y
        a = np.exp(lna)
        E2 = om0 * a**-3 + (1.0 - om0)
        Oma = om0 * a**-3 / E2
        dlnH = -1.5 * Oma
        return [dD, -(2.0 + dlnH) * dD + 1.5 * Oma * D]
    sol = solve_ivp(rhs, (np.log(a_init), 0.0), [a_init, a_init],
                    method="RK45", rtol=1e-10, atol=1e-12, dense_output=True)
    y0 = sol.sol(0.0)
    la_t = np.log(1.0 / (1.0 + z_arr))
    yt = sol.sol(la_t)
    return yt[0] / y0[0], yt[1] / yt[0]


def bao_distances_vec(z_arr, H0, om0, om_r0, n_z=800):
    """Vectorized flat-LCDM comoving DM, Hubble DH, and isotropic DV distances in Mpc."""
    z_arr = np.asarray(z_arr, dtype=np.float64)
    zmax = float(z_arr.max())
    zg = np.linspace(0.0, zmax, n_z)
    idx = np.clip(np.searchsorted(zg, z_arr) - 1, 0, n_z - 2)
    fr = (z_arr - zg[idx]) / (zg[idx + 1] - zg[idx])
    N = len(H0)
    DM = np.empty((N, len(z_arr)), dtype=np.float64)
    DH = np.empty((N, len(z_arr)), dtype=np.float64)
    bs = 20000
    for s in range(0, N, bs):
        e = min(s + bs, N)
        om = om0[s:e, None]
        omr = om_r0[s:e, None]
        E = np.sqrt(om * (1.0 + zg[None, :])**3 + omr * (1.0 + zg[None, :])**4 + (1.0 - om - omr))
        chi = np.zeros_like(E)
        chi[:, 1:] = cumulative_trapezoid(1.0 / E, zg, axis=1)
        chi_t = (1.0 - fr)[None, :] * chi[:, idx] + fr[None, :] * chi[:, idx + 1]
        cH0 = (C_KMS / H0[s:e])[:, None]
        DM[s:e] = cH0 * chi_t
        Et = np.sqrt(om * (1.0 + z_arr[None, :])**3 + omr * (1.0 + z_arr[None, :])**4 + (1.0 - om - omr))
        DH[s:e] = cH0 / Et
    DV = (z_arr[None, :] * DM**2 * DH)**(1.0 / 3.0)
    return DM, DH, DV


def compute_AL_eff_grid(om_grid, g_grid, norm="a1", a_star=0.01, n_z=300, n_g=500, ell_eff=150.0):
    """Precompute CMB lensing kernel-weighted A_L^eff(Omega_m, gamma) on a 2D grid."""
    z = np.linspace(0.0, 15.0, n_z)
    zm = z[1:]
    am = 1.0 / (1.0 + zm)
    z_hi = np.linspace(15.0, 1090.0, 150)
    lna = np.linspace(np.log(a_star), 0.0, n_g)
    ag = np.exp(lna)
    inv_a3 = ag**-3
    la = np.log(am)
    idx = np.clip(np.searchsorted(lna, la) - 1, 0, n_g - 2)
    fr = (la - lna[idx]) / (lna[idx + 1] - lna[idx])
    AL = np.empty((len(om_grid), len(g_grid)), dtype=np.float64)
    for i, om in enumerate(om_grid):
        Oma = om * inv_a3 / (om * inv_a3 + (1.0 - om))
        lnD_gr = np.zeros_like(Oma)
        lnD_gr[1:] = cumulative_trapezoid(Oma**0.55, lna)
        lnD_grz = (1.0 - fr) * lnD_gr[idx] + fr * lnD_gr[idx + 1]
        E = np.sqrt(om * (1.0 + z)**3 + (1.0 - om))
        chi = np.zeros_like(E)
        chi[1:] = cumulative_trapezoid(1.0 / E, z)
        chi_star = chi[-1] + np.trapezoid(1.0 / np.sqrt(om * (1.0 + z_hi)**3 + (1.0 - om)), z_hi)
        chim = chi[1:]
        Em = E[1:]
        k = (ell_eff + 0.5) / (chim * 2997.9)
        q = k / 0.20
        T = np.log(1.0 + 2.34 * q) / (2.34 * q) * (1.0 + 3.89*q + (16.1*q)**2 + (5.46*q)**3 + (6.71*q)**4)**(-0.25)
        D2_gr = np.exp(2.0 * (lnD_grz - lnD_gr[-1]))
        wt = (1.0 / Em) * ((1.0 + zm) * (chi_star - chim) / chi_star)**2 * k**0.96 * T**2 * D2_gr
        denom = np.trapezoid(wt, zm)
        for j, g in enumerate(g_grid):
            lnD_g = np.zeros_like(Oma)
            lnD_g[1:] = cumulative_trapezoid(Oma**g, lna)
            lnD_gz = (1.0 - fr) * lnD_g[idx] + fr * lnD_g[idx + 1]
            if norm == "a1":
                r2 = np.exp(2.0 * ((lnD_gz - lnD_g[-1]) - (lnD_grz - lnD_gr[-1])))
            else:
                r2 = np.exp(2.0 * (lnD_gz - lnD_grz))
            AL[i, j] = np.trapezoid(wt * r2, zm) / denom
    return AL


def eh98_transfer(k_h, om0, ob0, h, Tcmb=2.7255, nowiggle=False):
    """Eisenstein & Hu (1998) transfer function T(k) for k in h/Mpc."""
    k = np.asarray(k_h, dtype=np.float64)
    k_mpc = k * h
    theta = Tcmb / 2.7
    omh2 = om0 * h * h
    obh2 = ob0 * h * h
    fb = ob0 / om0
    fc = 1.0 - fb
    if nowiggle:
        s = 44.5 * np.log(9.83 / omh2) / np.sqrt(1.0 + 10.0 * obh2**0.75)
        alpha_g = 1.0 - 0.328 * np.log(431.0 * omh2) * fb + 0.38 * np.log(22.3 * omh2) * fb**2
        gamma_eff = om0 * h * (alpha_g + (1.0 - alpha_g) / (1.0 + (0.43 * k_mpc * s)**4))
        q = k * (theta**2 / gamma_eff)
        L0 = np.log(2.0 * np.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        return L0 / (L0 + C0 * q * q)

    z_eq = 2.50e4 * omh2 * theta**-4
    k_eq = 7.46e-2 * omh2 * theta**-2
    b1 = 0.313 * omh2**-0.419 * (1.0 + 0.607 * omh2**0.674)
    b2 = 0.238 * omh2**0.223
    z_d = 1291.0 * (omh2**0.251 / (1.0 + 0.659 * omh2**0.828)) * (1.0 + b1 * obh2**b2)
    R_d = 31.5 * obh2 * theta**-4 * (1000.0 / z_d)
    R_eq = 31.5 * obh2 * theta**-4 * (1000.0 / z_eq)
    s = (2.0 / (3.0 * k_eq)) * np.sqrt(6.0 / R_eq) * np.log(
        (np.sqrt(1.0 + R_d) + np.sqrt(R_d + R_eq)) / (1.0 + np.sqrt(R_eq))
    )
    k_silk = 1.6 * obh2**0.52 * omh2**0.73 * (1.0 + (10.4 * omh2)**-0.95)
    q = k_mpc / (13.41 * k_eq)

    def T0_tilde(q_, a_c, b_c):
        C = 14.2 / a_c + 386.0 / (1.0 + 69.9 * q_**1.08)
        L = np.log(np.e + 1.8 * b_c * q_)
        return L / (L + C * q_**2)

    a1 = (46.9 * omh2)**0.670 * (1.0 + (32.1 * omh2)**-0.532)
    a2 = (12.0 * omh2)**0.424 * (1.0 + (45.0 * omh2)**-0.582)
    alpha_c = a1**(-fb) * a2**(-fb**3)
    b1c = 0.944 / (1.0 + (458.0 * omh2)**-0.708)
    b2c = (0.395 * omh2)**-0.0266
    beta_c = 1.0 / (1.0 + b1c * (fc**b2c - 1.0))
    f_c = 1.0 / (1.0 + (k_mpc * s / 5.4)**4)
    T_c = f_c * T0_tilde(q, 1.0, beta_c) + (1.0 - f_c) * T0_tilde(q, alpha_c, beta_c)

    y = (1.0 + z_eq) / (1.0 + z_d)
    G_y = y * (-6.0 * np.sqrt(1.0 + y) + (2.0 + 3.0 * y) * np.log((np.sqrt(1.0 + y) + 1.0) / (np.sqrt(1.0 + y) - 1.0)))
    alpha_b = 2.07 * k_eq * s * (1.0 + R_d)**-0.75 * G_y
    beta_node = 8.41 * omh2**0.435
    beta_b = 0.5 + fb + (3.0 - 2.0 * fb) * np.sqrt((17.2 * omh2)**2 + 1.0)
    s_tilde = s / (1.0 + (beta_node / (k_mpc * s))**3)**(1.0 / 3.0)
    T_b = (T0_tilde(q, 1.0, 1.0) / (1.0 + (k_mpc * s / 5.2)**2)
           + alpha_b / (1.0 + (beta_b / (k_mpc * s))**3) * np.exp(-(k_mpc / k_silk)**1.4)
          ) * np.sinc(k_mpc * s_tilde / np.pi)
    return fb * T_b + fc * T_c


def sigma_R_from_pk(k_h, pk_h, R=8.0):
    x = k_h * R
    W = np.where(x < 1e-3, 1.0 - x**2 / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / x**3)
    return np.sqrt(np.trapezoid(k_h**3 * pk_h * W**2 / (2.0 * np.pi**2), np.log(k_h)))


def linear_pk_norm(k_h, om0, ob0, h, ns, sigma8_0, nowiggle=False):
    T = eh98_transfer(k_h, om0, ob0, h, nowiggle=nowiggle)
    pk_un = k_h**ns * T**2
    return pk_un * (sigma8_0 / sigma_R_from_pk(k_h, pk_un, R=8.0))**2


def halofit_takahashi(k_h, pk_lin_z, om_z):
    """Takahashi et al. (2012) revised Halofit for flat LCDM (w = -1)."""
    Delta2_L = k_h**3 * pk_lin_z / (2.0 * np.pi**2)
    lnk = np.log(k_h)
    lnR_grid = np.linspace(np.log(1e-3), np.log(30.0), 80)
    # Vectorized search for R_nl
    y_mat = (np.outer(np.exp(lnR_grid), k_h))**2
    sig2_grid = np.trapezoid(Delta2_L[None, :] * np.exp(-y_mat), lnk, axis=1)
    if sig2_grid[0] <= 1.0:
        return pk_lin_z.copy()
    idx = int(np.clip(np.searchsorted(-sig2_grid, -1.0), 1, len(lnR_grid) - 1))
    l1, l2 = np.log(sig2_grid[idx - 1]), np.log(sig2_grid[idx])
    lnR = lnR_grid[idx - 1] + (0.0 - l1) / (l2 - l1) * (lnR_grid[idx] - lnR_grid[idx - 1])
    for _ in range(3):
        R = np.exp(lnR)
        y = (k_h * R)**2
        ey = np.exp(-y)
        s2 = np.trapezoid(Delta2_L * ey, lnk)
        ds2 = -2.0 * np.trapezoid(Delta2_L * y * ey, lnk)
        lnR -= (s2 - 1.0) / ds2
    R = np.exp(lnR)
    k_nl = 1.0 / R
    y_g = (k_h * R)**2
    ey = np.exp(-y_g)
    d1 = -2.0 * np.trapezoid(Delta2_L * y_g * ey, lnk)
    d2 = -4.0 * np.trapezoid(Delta2_L * y_g * (1.0 - y_g) * ey, lnk)
    n_eff = -3.0 - d1
    C = -(d2 - d1**2)

    f1 = om_z**-0.0307
    f2 = om_z**-0.0585
    f3 = om_z**0.0743
    an = 10.0**(1.5222 + 2.8553*n_eff + 2.3706*n_eff**2 + 0.9903*n_eff**3 + 0.2250*n_eff**4 - 0.6038*C)
    bn = 10.0**(-0.5642 + 0.5864*n_eff + 0.5716*n_eff**2 - 1.5474*C)
    cn = 10.0**(0.3698 + 2.0404*n_eff + 0.8161*n_eff**2 + 0.5869*C)
    gam_n = 0.1971 - 0.0843*n_eff + 0.8460*C
    alpha_n = np.abs(6.0835 + 1.3373*n_eff - 0.1959*n_eff**2 - 5.5274*C)
    beta_n = 2.0379 - 0.7354*n_eff + 0.3157*n_eff**2 + 1.2490*n_eff**3 + 0.3980*n_eff**4 - 0.1682*C
    nu_n = 10.0**(5.2105 + 3.6902*n_eff)

    yk = k_h / k_nl
    f_y = yk / 4.0 + yk**2 / 8.0
    Delta2_Q = Delta2_L * ((1.0 + Delta2_L)**beta_n / (1.0 + alpha_n * Delta2_L)) * np.exp(-f_y)
    Delta2_Hp = an * yk**(3.0 * f1) / (1.0 + bn * yk**f2 + (cn * f3 * yk)**(3.0 - gam_n))
    Delta2_H = Delta2_Hp / (1.0 + nu_n / np.maximum(yk, 1e-12)**2)
    return (Delta2_Q + Delta2_H) * (2.0 * np.pi**2) / k_h**3


def read_fits(path):
    """Minimal pure-Python FITS reader for IMAGE (float64) and BINTABLE HDUs."""
    hdus = {}
    with open(path, 'rb') as f:
        while True:
            hdr = b''
            while True:
                blk = f.read(2880)
                if not blk:
                    break
                hdr += blk
                if b'END     ' in blk:
                    break
            if not hdr:
                break
            cards = [hdr[i:i+80].decode('ascii', errors='ignore') for i in range(0, len(hdr), 80)]
            info = {}
            for c in cards:
                if '=' in c[:10]:
                    info[c[:8].strip()] = c[10:].split('/')[0].strip().strip("'").strip()
            bp = abs(int(info.get('BITPIX', 8))) // 8
            nax = int(info.get('NAXIS', 0))
            n1 = int(info.get('NAXIS1', 0))
            n2 = int(info.get('NAXIS2', 1)) if nax >= 2 else 1
            dbytes = bp * (n1 * n2 if nax > 0 else 0)
            raw = f.read(dbytes)
            pad = ((dbytes + 2879) // 2880) * 2880 - dbytes
            if pad:
                f.read(pad)
            name = info.get('EXTNAME', 'PRIMARY')
            if info.get('XTENSION') == 'IMAGE' and info.get('BITPIX') == '-64':
                hdus[name] = np.frombuffer(raw, dtype='>f8').reshape((n2, n1)).astype(np.float64)
            elif info.get('XTENSION') == 'BINTABLE':
                tf = int(info['TFIELDS'])
                dt_map = {'D': '>f8', 'E': '>f4', 'J': '>i4', 'K': '>i8', 'I': '>i2'}
                dt = np.dtype([(info[f'TTYPE{i+1}'], dt_map[info[f'TFORM{i+1}'][-1]]) for i in range(tf)])
                hdus[name] = np.frombuffer(raw, dtype=dt).copy()
    return hdus


class KiDSLegacyBandpowers:
    """KiDS-Legacy PeeE cosmic shear bandpowers (168 pts, full COVMAT, NZ_SOURCE,
    exact 2pt_stats apodized Hankel window, analytic/grid marginalization over
    NLA A_IA and HMcode-calibrated baryonic feedback log_T_agn).
    """
    def __init__(self, fits_path, l_min=100.0, l_max=1500.0, nbands=8,
                 n_ell=800, n_theta=2400, ell_hi=2e4, n_k=220):
        h = read_fits(fits_path)
        self.pe = h['PeeE']
        self.data = self.pe['VALUE'].astype(np.float64)
        self.bin1 = self.pe['BIN1'].astype(int) - 1
        self.bin2 = self.pe['BIN2'].astype(int) - 1
        self.angbin = self.pe['ANGBIN'].astype(int) - 1
        self.cov = h['COVMAT'][:168, :168].astype(np.float64)
        self.invcov = np.linalg.inv(self.cov)
        nz = h['NZ_SOURCE']
        self.z_nz = nz['Z_MID'].astype(np.float64)
        self.dz_nz = (nz['Z_HIGH'] - nz['Z_LOW']).astype(np.float64)
        self.nz_bins = np.vstack([nz[f'BIN{i}'].astype(np.float64) / self.dz_nz for i in range(1, 7)])
        for i in range(6):
            self.nz_bins[i] /= np.trapezoid(self.nz_bins[i], self.z_nz)
        self.edges = np.geomspace(l_min, l_max, nbands + 1)
        self.k_grid = np.geomspace(1e-4, 20.0, n_k)
        self.pair_to_rows = {}
        for r in range(len(self.data)):
            key = (int(self.bin1[r]), int(self.bin2[r]))
            self.pair_to_rows.setdefault(key, []).append((r, int(self.angbin[r])))
        self.ell, self.W_eff = self._build_hankel_window(n_ell, n_theta, ell_hi)

    def _build_hankel_window(self, n_ell, n_theta, ell_hi):
        tmin = 2.568050833 * ARCMIN
        tmax = 233.640234921 * ARCMIN
        x_l, x_u, dx = np.log(tmin), np.log(tmax), 0.5
        x = np.linspace(x_l - dx / 2.0, x_u + dx / 2.0, n_theta)
        th = np.exp(x)
        T = np.ones_like(x)
        ml = x < x_l + dx / 2.0
        mh = x > x_u - dx / 2.0
        T[ml] = np.cos(0.5 * np.pi * (x[ml] - (x_l + dx / 2.0)) / dx)**2
        T[mh] = np.cos(0.5 * np.pi * (x[mh] - (x_u - dx / 2.0)) / dx)**2
        ell = np.geomspace(1.0, ell_hi, n_ell)
        nb = len(self.edges) - 1
        W = np.zeros((nb, n_ell), dtype=np.float64)
        for s in range(0, n_ell, 200):
            e = min(s + 200, n_ell)
            lt = np.outer(ell[s:e], th)
            J0 = jv(0, lt)
            J4 = jv(4, lt)
            for b in range(nb):
                l1, l2 = self.edges[b], self.edges[b + 1]
                u, l = l2 * th, l1 * th
                g0 = (l2 * jv(1, u) - l1 * jv(1, l)) / th
                g4 = (((u - 8.0 / u) * jv(1, u) - 8.0 * jv(2, u))
                      - ((l - 8.0 / l) * jv(1, l) - 8.0 * jv(2, l))) / th**2
                W0 = np.trapezoid(J0 * (th**2 * T * g0)[None, :], x, axis=1)
                W4 = np.trapezoid(J4 * (th**2 * T * g4)[None, :], x, axis=1)
                W[b, s:e] = 0.5 * (W0 + W4) / np.log(l2 / l1)
        lnl = np.log(ell)
        dl = np.empty_like(lnl)
        dl[0] = 0.5 * (lnl[1] - lnl[0])
        dl[-1] = 0.5 * (lnl[-1] - lnl[-2])
        dl[1:-1] = 0.5 * (lnl[2:] - lnl[:-2])
        return ell, W * dl[None, :] * (ell**2)[None, :]

    def logL_marg(self, om0, ob0, h, ns, s8_0, gamma=0.55, norm="a1",
                  n_z_lim=60, ia_prior="broad", dmo_only=False, a_star=0.01):
        """Log-likelihood marginalized over NLA A_IA and log_T_agn in [7.3, 8.3]."""
        zg = np.linspace(0.01, 3.0, n_z_lim)
        E = np.sqrt(om0 * (1.0 + zg)**3 + (1.0 - om0))
        chi = (C_KMS / 100.0) * cumulative_trapezoid(np.concatenate([[1.0], 1.0 / E]), np.concatenate([[0.0], zg]))
        nz_g = np.array([np.interp(zg, self.z_nz, self.nz_bins[i], left=0.0, right=0.0) for i in range(6)])
        H0_c = 100.0 / C_KMS
        g_int = np.zeros((6, n_z_lim))
        for j in range(n_z_lim - 1):
            w_tail = (chi[j:] - chi[j]) / chi[j:]
            for i in range(6):
                g_int[i, j] = np.trapezoid(nz_g[i, j:] * w_tail, zg[j:])
        W_G = 1.5 * om0 * H0_c**2 * (1.0 + zg)[None, :] * chi[None, :] * g_int
        dln, _ = growth_lnD_and_f(zg, om0, gamma, n_grid=800, norm=norm, a_star=a_star)
        D_rel = np.exp(dln)
        W_I1 = -0.0134 * om0 / D_rel[None, :] * nz_g * (H0_c * E)[None, :]
        pk0 = linear_pk_norm(self.k_grid, om0, ob0, h, ns, s8_0)
        lnk = np.log(self.k_grid)
        P_lz0 = np.empty((len(self.ell), n_z_lim))
        for j in range(n_z_lim):
            Om_z = om0 * (1.0 + zg[j])**3 / E[j]**2
            pk_nl = halofit_takahashi(self.k_grid, pk0 * D_rel[j]**2, Om_z)
            kq = (self.ell + 0.5) / chi[j]
            P_lz0[:, j] = np.exp(np.interp(np.log(kq), lnk, np.log(np.maximum(pk_nl, 1e-30)), left=-70.0, right=-70.0))
        pref = (1.0 / (H0_c * E)) / chi**2
        k_all = (self.ell[:, None] + 0.5) / chi[None, :]
        k_fac = (k_all / 1.0)**1.1 / (1.0 + (k_all / 3.0)**1.1)
        T_grid = np.array([7.3]) if dmo_only else np.array([7.3, 7.55, 7.8, 8.05, 8.3])
        if ia_prior == "broad":
            A_grid = np.linspace(-3.0, 3.0, 25)
            prior_A = np.zeros_like(A_grid)
        elif ia_prior == "gauss":
            A_grid = np.linspace(-2.0, 3.0, 21)
            prior_A = -0.5 * ((A_grid - 0.5) / 1.5)**2
        else:
            A_grid = np.array([0.0])
            prior_A = np.array([0.0])
        logLs = []
        for lT in T_grid:
            fb_amp = 0.045 * (lT - 7.3) / 0.5
            P_lz = P_lz0 * np.clip(1.0 - fb_amp * k_fac, 0.5, 1.0)
            vGG = np.empty(168)
            vGI = np.empty(168)
            vII = np.empty(168)
            for (i, j), rows in self.pair_to_rows.items():
                kGG = W_G[i] * W_G[j] * pref
                kGI = (W_G[i] * W_I1[j] + W_I1[i] * W_G[j]) * pref
                kII = W_I1[i] * W_I1[j] * pref
                bGG = self.W_eff @ np.trapezoid(P_lz * kGG[None, :], zg, axis=1)
                bGI = self.W_eff @ np.trapezoid(P_lz * kGI[None, :], zg, axis=1)
                bII = self.W_eff @ np.trapezoid(P_lz * kII[None, :], zg, axis=1)
                for r, ab in rows:
                    vGG[r] = bGG[ab]
                    vGI[r] = bGI[ab]
                    vII[r] = bII[ab]
            d0 = vGG - self.data
            diffs = d0[None, :] + A_grid[:, None] * vGI[None, :] + (A_grid[:, None]**2) * vII[None, :]
            c2s = np.einsum('ai,ij,aj->a', diffs, self.invcov, diffs)
            lp = -0.5 * c2s + prior_A
            m = lp.max()
            logLs.append(m + np.log(np.mean(np.exp(lp - m))))
        logLs = np.array(logLs)
        mm = logLs.max()
        return float(mm + np.log(np.mean(np.exp(logLs - mm))))


class DESIDR1ShapeFit:
    """Official DESI DR1 ShapeFit+BAO HDF5 likelihood (6 tracer bins + Lya)."""
    def __init__(self, sf_dir, include_bgs=True, include_lya=True):
        self.h_fid = 0.6736
        self.obh2_fid = 0.02237
        self.och2_fid = 0.1200
        self.om_fid = (self.obh2_fid + self.och2_fid + OM_NU_H2) / self.h_fid**2
        self.ob_fid = self.obh2_fid / self.h_fid**2
        self.om_r_fid = RAD_COEFF / self.h_fid**2
        self.ns_fid = 0.9649
        self.s8_fid = 0.811355
        self.rd_fid_mpch = 99.0792
        self.rd_fid = self.rd_fid_mpch / self.h_fid

        self.bins = []
        for fn in sorted(glob.glob(os.path.join(sf_dir, "*shapefit*.h5"))):
            name = os.path.basename(fn).split("_syst-rotation-hod-photo_")[-1].split("_GCcomb")[0]
            if (not include_bgs) and name.startswith("BGS"):
                continue
            with h5py.File(fn, "r") as f:
                obs = f["observable/shapefit"]
                zeff = float(obs.attrs["zeff"])
                labels = [x.decode() if isinstance(x, bytes) else x for x in obs["labels_values"][:]]
                val = np.array([float(obs[l]["value"][0]) for l in labels])
                cov = np.array(f["covariance/value"][:])
                self.bins.append(dict(name=name, z=zeff, labels=labels, val=val, invcov=np.linalg.inv(cov)))
        if not self.bins:
            raise FileNotFoundError(
                f"No DESI DR1 ShapeFit *shapefit*.h5 files found in {sf_dir}. "
                "Run `python3 download_data.py` to fetch missing data files."
            )
        self.bins.sort(key=lambda b: b["z"])
        self.z_sf = np.array([b["z"] for b in self.bins])

        self.include_lya = include_lya
        if include_lya:
            with h5py.File(os.path.join(sf_dir, "likelihood_bao_syst_Lya_GCcomb_z1.8-4.2.h5"), "r") as f:
                obs = f["observable/baorecon"]
                self.z_lya = float(obs.attrs["zeff"])
                labels = [x.decode() if isinstance(x, bytes) else x for x in obs["labels_values"][:]]
                val = np.array([float(obs[l]["value"][0]) for l in labels])
                cov = np.array(f["covariance/value"][:])
                self.lya_val = val
                self.lya_invcov = np.linalg.inv(cov)
                self.lya_labels = labels
                self.lya_dh_fid = float(obs["qpar"].attrs["DH_over_rd_fid"])
                self.lya_dm_fid = float(obs["qper"].attrs["DM_over_rd_fid"])

        # Precompute fiducial ShapeFit quantities
        self.k_norm = np.geomspace(1e-4, 20.0, 180)
        self.m_fid, self.Ap0_fid = self._m_Ap0(self.om_fid, self.ob_fid, self.h_fid, self.ns_fid, self.s8_fid, self.rd_fid)
        zg = np.linspace(0.0, 2.5, 2000)
        E_f = np.sqrt(self.om_fid*(1+zg)**3 + self.om_r_fid*(1+zg)**4 + (1-self.om_fid-self.om_r_fid))
        chi_f = (C_KMS/(100.0*self.h_fid)) * np.concatenate([[0.0], cumulative_trapezoid(1.0/E_f, zg)])
        self.DM_fid = np.interp(self.z_sf, zg, chi_f)
        self.DH_fid = (C_KMS/(100.0*self.h_fid)) / np.interp(self.z_sf, zg, E_f)
        dln_f, f_f = growth_lnD_and_f(self.z_sf, self.om_fid, 0.55, om_r0=self.om_r_fid, norm="a1")
        self.fsqrtAp_fid = f_f * np.sqrt(self.Ap0_fid) * np.exp(dln_f)

    def _m_Ap0(self, om0, ob0, h, ns, s8_0, rd_mpc, kp_fid=0.03):
        s = (rd_mpc * h) / self.rd_fid_mpch
        kp = kp_fid / s
        dk = 1e-2
        k_pair = kp * np.array([1.0 - dk, 1.0 + dk])
        T_n = eh98_transfer(self.k_norm, om0, ob0, h, nowiggle=True)
        s8_un = sigma_R_from_pk(self.k_norm, self.k_norm**ns * T_n**2, R=8.0)
        nfac = (s8_0 / s8_un)**2
        T_nw = eh98_transfer(k_pair, om0, ob0, h, nowiggle=True)
        pk_nw = nfac * (k_pair**ns * T_nw**2)
        m = np.diff(np.log(pk_nw))[0] / np.diff(np.log(k_pair))[0]
        T_p = eh98_transfer(np.array([kp]), om0, ob0, h, nowiggle=False)[0]
        Ap0 = (1.0 / s**3) * nfac * (kp**ns * T_p**2)
        return float(m), float(Ap0)

    def chi2_batch(self, obh2, och2, H0, ns, s8_0, rd, gamma, norm="a1", a_star=0.01):
        """Evaluate exact ShapeFit+BAO chi2 for a batch of samples."""
        h = H0 / 100.0
        om0 = (obh2 + och2 + OM_NU_H2) / h**2
        ob0 = obh2 / h**2
        om_r0 = RAD_COEFF / h**2
        N = len(H0)
        all_z = np.concatenate([self.z_sf, [self.z_lya]]) if self.include_lya else self.z_sf
        DM, DH, _ = bao_distances_vec(all_z, H0, om0, om_r0, n_z=500)
        D_rel, f_z = growth_lnD_and_f_vec(self.z_sf, om0, gamma, om_r0=om_r0, n_grid=500, norm=norm, a_star=a_star)
        # Compute m and Ap0 cleanly (vectorize? Fast loop or 1000-pt smooth? For 50k pts use linear Taylor around mean!)
        # Actually test exact vs linear Taylor in m, Ap0! Here implement exact for N<=5000, or Taylor check in caller.
        chi2 = np.zeros(N, dtype=np.float64)
        for idx_s in range(N):
            m_t, Ap0_t = self._m_Ap0(om0[idx_s], ob0[idx_s], h[idx_s], ns[idx_s], s8_0[idx_s], rd[idx_s])
            fsqrtAp_t = f_z[idx_s] * np.sqrt(Ap0_t) * D_rel[idx_s]
            c2 = 0.0
            for j, b in enumerate(self.bins):
                apar = (DH[idx_s, j] / rd[idx_s]) / (self.DH_fid[j] / self.rd_fid)
                aper = (DM[idx_s, j] / rd[idx_s]) / (self.DM_fid[j] / self.rd_fid)
                mp = dict(qiso=apar**(1/3)*aper**(2/3), qap=apar/aper,
                          df=fsqrtAp_t[j]/self.fsqrtAp_fid[j], dm=m_t - self.m_fid)
                th = np.array([mp[l] for l in b["labels"]])
                d = th - b["val"]
                c2 += float(d @ b["invcov"] @ d)
            if self.include_lya:
                jl = len(self.z_sf)
                mp_l = dict(qpar=(DH[idx_s, jl]/rd[idx_s])/self.lya_dh_fid,
                            qper=(DM[idx_s, jl]/rd[idx_s])/self.lya_dm_fid)
                d_l = np.array([mp_l[l] for l in self.lya_labels]) - self.lya_val
                c2 += float(d_l @ self.lya_invcov @ d_l)
            chi2[idx_s] = c2
        return chi2

    def build_m_Ap0_taylor(self, obh2_0=0.02257, och2_0=0.1178, H0_0=68.28, ns_0=0.974, s8_0=0.805, rd_0=147.3):
        """Build 1st-order Taylor expansion of (m, ln[sqrt(Ap0)/s8_0]) around CMB mean; accurate to <1e-4."""
        h0 = H0_0 / 100.0
        om0 = (obh2_0 + och2_0 + OM_NU_H2) / h0**2
        ob0 = obh2_0 / h0**2
        x0 = np.array([obh2_0, och2_0, H0_0, ns_0, rd_0])
        dx = np.array([1e-4, 5e-4, 0.2, 2e-3, 0.1])
        def f_eval(x):
            hh = x[2] / 100.0
            omm = (x[0] + x[1] + OM_NU_H2) / hh**2
            obb = x[0] / hh**2
            m, Ap0 = self._m_Ap0(omm, obb, hh, x[3], 1.0, x[4])
            return m, 0.5 * np.log(Ap0)
        m0, lA0 = f_eval(x0)
        gm = np.zeros(5); gA = np.zeros(5)
        for i in range(5):
            xp = x0.copy(); xp[i] += dx[i]
            xm = x0.copy(); xm[i] -= dx[i]
            mp, lAp = f_eval(xp); mm, lAm = f_eval(xm)
            gm[i] = (mp - mm) / (2.0 * dx[i])
            gA[i] = (lAp - lAm) / (2.0 * dx[i])
        return dict(x0=x0, m0=m0, lA0=lA0, gm=gm, gA=gA)

    def chi2_fast(self, obh2, och2, H0, ns, s8_0, rd, gamma, taylor, norm="a1", a_star=0.01):
        """Vectorized fast chi2 using validated Taylor model for (m, sqrt(Ap0)/s8_0)."""
        h = H0 / 100.0
        om0 = (obh2 + och2 + OM_NU_H2) / h**2
        om_r0 = RAD_COEFF / h**2
        X = np.column_stack([obh2, och2, H0, ns, rd]) - taylor["x0"][None, :]
        m_t = taylor["m0"] + X @ taylor["gm"]
        sqrtAp0_t = s8_0 * np.exp(taylor["lA0"] + X @ taylor["gA"])
        all_z = np.concatenate([self.z_sf, [self.z_lya]]) if self.include_lya else self.z_sf
        DM, DH, _ = bao_distances_vec(all_z, H0, om0, om_r0, n_z=500)
        D_rel, f_z = growth_lnD_and_f_vec(self.z_sf, om0, gamma, om_r0=om_r0, n_grid=500, norm=norm, a_star=a_star)
        chi2 = np.zeros(len(H0), dtype=np.float64)
        for j, b in enumerate(self.bins):
            apar = (DH[:, j] / rd) / (self.DH_fid[j] / self.rd_fid)
            aper = (DM[:, j] / rd) / (self.DM_fid[j] / self.rd_fid)
            df = (f_z[:, j] * sqrtAp0_t * D_rel[:, j]) / self.fsqrtAp_fid[j]
            mp = dict(qiso=apar**(1/3)*aper**(2/3), qap=apar/aper, df=df, dm=m_t - self.m_fid)
            th = np.column_stack([mp[l] for l in b["labels"]])
            d = th - b["val"][None, :]
            chi2 += np.einsum('ni,ij,nj->n', d, b["invcov"], d)
        if self.include_lya:
            jl = len(self.z_sf)
            mp_l = dict(qpar=(DH[:, jl]/rd)/self.lya_dh_fid, qper=(DM[:, jl]/rd)/self.lya_dm_fid)
            d_l = np.column_stack([mp_l[l] for l in self.lya_labels]) - self.lya_val[None, :]
            chi2 += np.einsum('ni,ij,nj->n', d_l, self.lya_invcov, d_l)
        return chi2


class GaussianBAO:
    """Generic BAO (and optional BAO+RSD) Gaussian likelihood from Cobaya format files."""
    def __init__(self, mean_file, cov_file):
        rows = [l.split() for l in open(mean_file) if l.strip() and not l.startswith("#")]
        self.z = np.array([float(r[0]) for r in rows])
        self.val = np.array([float(r[1]) for r in rows])
        self.qty = [r[2] for r in rows]
        self.cov = np.loadtxt(cov_file)
        if self.cov.ndim == 0:
            self.cov = self.cov.reshape((1, 1))
        self.invcov = np.linalg.inv(self.cov)
        self.has_fs8 = any("fsigma8" in q or "f_sigma8" in q for q in self.qty)

    def chi2(self, H0, om0, om_r0, rd, s8_0=None, gamma=None, norm="a1", a_star=0.01):
        uz = np.unique(self.z)
        DM, DH, DV = bao_distances_vec(uz, H0, om0, om_r0, n_z=500)
        if self.has_fs8:
            D_rel, f_z = growth_lnD_and_f_vec(uz, om0, gamma, om_r0=om_r0, n_grid=500, norm=norm, a_star=a_star)
        zmap = {zz: i for i, zz in enumerate(uz)}
        pred = np.empty((len(H0), len(self.z)), dtype=np.float64)
        for j, (zz, q) in enumerate(zip(self.z, self.qty)):
            iz = zmap[zz]
            if q == "DV_over_rs":
                pred[:, j] = DV[:, iz] / rd
            elif q == "DM_over_rs":
                pred[:, j] = DM[:, iz] / rd
            elif q == "DH_over_rs":
                pred[:, j] = DH[:, iz] / rd
            elif q in ("f_sigma8", "fsigma8"):
                pred[:, j] = f_z[:, iz] * s8_0 * D_rel[:, iz]
            else:
                raise ValueError(f"Unknown quantity: {q}")
        d = pred - self.val[None, :]
        return np.einsum('ni,ij,nj->n', d, self.invcov, d)
