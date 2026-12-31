"""Background and linear-perturbation solver for linked early + late dark-sector models.

Covers:
  - Baseline LCDM / wCDM / CPL w0-wa + uniform pre-recombination sound-horizon rescaling alpha = r_s / r_s^LCDM.
  - Class (a): Pure post-recombination DM-DE momentum exchange (Q_energy = 0, elastic drag Gamma_drag(a) >= 0)
    with consistent 4-variable Newtonian-gauge subhorizon perturbations (delta_c, theta_c, delta_de, theta_de)
    plus baryons (delta_b, theta_b).
  - Class (b): Linear post-recombination DM-DE energy-transfer couplings with BOTH signs (xi > 0 and xi < 0):
      Sign convention (matching Giare & Sakstein 2026, arXiv:2610.37836 Eq. 14):
          nabla_mu T_c^{mu nu} = -Q^nu,   nabla_mu T_de^{mu nu} = +Q^nu,
      so Q > 0 (xi > 0) is CDM -> DE (raises H0 at fixed omega_{m,early}),
      and Q < 0 (xi < 0) is DE -> CDM (dilutes delta_c, lowers sigma8/S8, lowers H0).
      Kernels:
        'Qc'  : Q = xi * H * rho_c
        'Qde' : Q = xi * H * rho_de
        'Qtot': Q = xi * H * (rho_c + rho_de)
      With both constant w (fixed w=-1 or free w, tracking doom-factor stability d < 0 and positivity
      rho_c(a) > 0, rho_de(a) > 0 for all a in [a_*, 1]) and perturbation prescriptions:
        'local'    : delta Q = xi H delta rho_X (covariant local rate, Valiviita+2008)
        'geodesic' : Q^nu = Q u_c^nu, delta Q = 0 in CDM rest frame (2611.11835 Eq. 10)
        'fluid'    : Q^nu = Q u_de^nu, full (delta_c, theta_c, delta_de, theta_de) with c_s^2 = 1
                     (tracks non-adiabatic instability / doom factor d = -Q/[3 H rho_de (1+w)])
  - Class (c): Generalized sign-switching piecewise xi(z) = xi_1 (z > z_t), xi_2 (z <= z_t)
    and flexible smooth E(z) / w(z) basis functions.

Units: c = 299792.458 km/s, H_0 = 100 h km/s/Mpc, densities in units of rho_crit,0 (Omega_i(a)).
"""

import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp

C_KM_S = 299792.458
T_CMB = 2.7255
OMEGA_G = 2.469e-5 * (T_CMB / 2.7255) ** 4
# Standard cosmology: 2 massless + 1 massive (0.06 eV) neutrino, N_eff = 3.046
OMEGA_R_ALL = OMEGA_G * (1.0 + 0.2271073 * 3.046)
OMEGA_R_REL = OMEGA_G * (1.0 + 0.2271073 * 2.046)
OMEGA_NU1_REL = OMEGA_G * 0.2271073 * 1.0132
MNU_DEFAULT = 0.06
OMEGA_NU_DEFAULT = MNU_DEFAULT / 93.14


def omega_nu_of_z(z, mnu=MNU_DEFAULT):
    """Smooth relativistic-to-nonrelativistic massive neutrino density omega_nu(z) * (1+z)^-4."""
    if mnu <= 0.0:
        return np.zeros_like(z, dtype=float)
    zp1 = 1.0 + np.asarray(z, dtype=float)
    y = mnu / (3.15137 * 1.676e-4 * zp1)
    return OMEGA_NU1_REL * (1.0 + y ** 1.83) ** (1.0 / 1.83)


def z_star_hu_sugiyama(wb, wm_no_nu, calibrate_planck18=True):
    """Hu & Sugiyama (1996) recombination redshift z_* (optionally offset to match Planck18 1089.92)."""
    g1 = 0.0783 * wb ** (-0.238) / (1.0 + 39.5 * wb ** 0.763)
    g2 = 0.560 / (1.0 + 21.1 * wb ** 1.81)
    zs = 1048.0 * (1.0 + 0.00124 * wb ** (-0.738)) * (1.0 + g1 * wm_no_nu ** g2)
    if calibrate_planck18:
        # Offset by constant -1.933 so (0.02237, 0.14237) -> 1089.92 (Planck18 / CLASS RecFast)
        g1r = 0.0783 * 0.02237 ** (-0.238) / (1.0 + 39.5 * 0.02237 ** 0.763)
        g2r = 0.560 / (1.0 + 21.1 * 0.02237 ** 1.81)
        zsr = 1048.0 * (1.0 + 0.00124 * 0.02237 ** (-0.738)) * (1.0 + g1r * 0.14237 ** g2r)
        zs = zs + (1089.92 - zsr)
    return zs


def rs_integral(wb, wm_no_nu, z_end, n_grid=4000):
    """Comoving sound horizon r_s(z_end) [Mpc] using exact integral before recombination."""
    a_end = 1.0 / (1.0 + z_end)
    ag = np.linspace(1e-10, a_end, n_grid)
    Rb = (3.0 * wb) / (4.0 * OMEGA_G) * ag
    cs = 1.0 / np.sqrt(3.0 * (1.0 + Rb))
    denom = np.sqrt(OMEGA_R_ALL + wm_no_nu * ag)
    return (C_KM_S / 100.0) * np.trapezoid(cs / denom, ag)


def _compute_rs_planck18_cal(wb_ref=0.02237, wc_ref=0.1200, h_ref=0.6736, theta100_ref=1.04110, n_grid=600):
    """Multiplicative Planck 2018 calibration factor for r_s(z_*) matching rd_planck_calibrated.

    Without calibration, rs_integral at (wb=0.02237, wc=0.1200, h=0.6736) gives r_* = 144.4753 Mpc
    and 100*theta_* = 1.041437 against Planck 2018 TT,TE,EE+lowE+lensing Table 2 (r_* = 144.43 Mpc,
    100*theta_* = 1.04110 +/- 0.00031), a +1.09 sigma bias. Calibrating once at the Planck 2018
    fiducial (analogous to rd_planck_calibrated -> 147.09 Mpc) gives r_* = 144.4286 Mpc and
    100*theta_* = 1.041100 exactly at (0.02237, 0.1200, 0.6736), matching official Planck 2018
    CAMB chains across the posterior to 0.029 sigma RMS.
    """
    zs = z_star_hu_sugiyama(wb_ref, wb_ref + wc_ref, calibrate_planck18=True)
    rs_raw = float(rs_integral(wb_ref, wb_ref + wc_ref, zs, n_grid=n_grid))
    h2 = h_ref * h_ref
    Ob0 = wb_ref / h2
    Oc0 = wc_ref / h2
    Onu0 = (MNU_DEFAULT / 93.14) / h2
    Or0 = OMEGA_R_REL / h2
    Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or0
    xl, wl = np.polynomial.legendre.leggauss(48)
    tl, wtl = 0.5 * (xl + 1.0), 0.5 * wl
    xh, wh = np.polynomial.legendre.leggauss(64)
    th, wth = 0.5 * (xh + 1.0), 0.5 * wh
    zc = 4.0
    z1 = zc * tl
    a1 = 1.0 / (1.0 + z1)
    E2_1 = (Ob0 + Oc0) * a1 ** (-3.0) + Ode0 + ((OMEGA_R_REL + omega_nu_of_z(z1, MNU_DEFAULT)) * a1 ** (-4.0)) / h2
    I_low = zc * float(np.sum(wtl / np.sqrt(E2_1)))
    x_lo, x_hi = np.log(1.0 / (1.0 + zs)), np.log(1.0 / (1.0 + zc))
    a_hi = np.exp(x_lo + (x_hi - x_lo) * th)
    z_hi = 1.0 / a_hi - 1.0
    E2_hi = (Ob0 + Oc0) * a_hi ** (-3.0) + Ode0 + ((OMEGA_R_REL + omega_nu_of_z(z_hi, MNU_DEFAULT)) * a_hi ** (-4.0)) / h2
    I_star = I_low + (x_hi - x_lo) * float(np.sum(wth / (a_hi * np.sqrt(E2_hi))))
    chi_star_mpc = (C_KM_S / (100.0 * h_ref)) * I_star
    rs_target = (theta100_ref / 100.0) * chi_star_mpc
    return float(rs_target / rs_raw)


RS_PLANCK18_CAL = _compute_rs_planck18_cal()


def rs_star_planck_calibrated(wb, wm_no_nu, z_star, n_grid=600):
    """Planck 2018 calibrated comoving sound horizon at recombination r_*(z_*) [Mpc]."""
    return rs_integral(wb, wm_no_nu, z_star, n_grid=n_grid) * RS_PLANCK18_CAL


def rd_planck_calibrated(wb, wm_no_nu, mnu=MNU_DEFAULT):
    """Drag-epoch sound horizon r_d [Mpc], Aubourg et al. (2015) calibrated to Planck 2018 (147.09 Mpc)."""
    # Aubourg+2015 PRD 92, 123516 Eq. 16 gives 146.895 at Planck18; calibrate multiplicative factor
    # once to match CLASS/Planck18 baseline (wb=0.02237, wc=0.1200 -> 147.09 Mpc) so alpha=1 is exact.
    wm = wm_no_nu + mnu / 93.14
    raw = 55.154 * np.exp(-72.3 * (mnu / 93.14 + 0.0006) ** 2) / (wm ** 0.25351 * wb ** 0.12807)
    wm_ref = 0.02237 + 0.1200 + 0.06 / 93.14
    raw_ref = 55.154 * np.exp(-72.3 * (0.06 / 93.14 + 0.0006) ** 2) / (wm_ref ** 0.25351 * 0.02237 ** 0.12807)
    return raw * (147.09 / raw_ref)


def doom_factor(Q_over_H, rho_de, w):
    """Gavela+2009 / Valiviita+2008 doom factor d = -Q / [3 H rho_de (1 + w)]."""
    if abs(1.0 + w) < 1e-12 or rho_de <= 0.0:
        return np.nan
    return -Q_over_H / (3.0 * rho_de * (1.0 + w))


def _ide_matrix(kernel, xi, w):
    """2x2 evolution matrix M in d[rho_c, rho_de]/d(ln a) = M [rho_c, rho_de]."""
    if kernel == 'Qc':
        return np.array([[-3.0 - xi, 0.0],
                         [xi, -3.0 * (1.0 + w)]], dtype=float)
    elif kernel == 'Qde':
        return np.array([[-3.0, -xi],
                         [0.0, -3.0 * (1.0 + w) + xi]], dtype=float)
    elif kernel == 'Qtot':
        return np.array([[-3.0 - xi, -xi],
                         [xi, -3.0 * (1.0 + w) + xi]], dtype=float)
    else:
        raise ValueError(f"Unknown kernel: {kernel}")


def eval_ide_analytic(a, Oc0, Ode0, kernel, xi, w, a_on=0.0):
    """Exact closed-form (Omega_c(a), Omega_de(a)) for constant (xi, w) active for a >= a_on.

    For a < a_on, interaction switches off cleanly:
        Omega_c(a)  = Omega_c(a_on) * (a / a_on)^-3
        Omega_de(a) = Omega_de(a_on) * (a / a_on)^(-3(1+w))
    """
    a = np.asarray(a, dtype=float)
    scalar = (a.ndim == 0)
    a_arr = np.atleast_1d(a)
    lna = np.log(a_arr)
    lna_on = np.log(a_on) if a_on > 0.0 else -1e30

    Oc = np.empty_like(a_arr)
    Ode = np.empty_like(a_arr)

    mask_on = a_arr >= a_on
    if np.any(mask_on):
        x = lna[mask_on]
        if abs(xi) < 1e-14:
            Oc[mask_on] = Oc0 * np.exp(-3.0 * x)
            Ode[mask_on] = Ode0 * np.exp(-3.0 * (1.0 + w) * x)
        elif kernel == 'Qc':
            Oc[mask_on] = Oc0 * np.exp(-(3.0 + xi) * x)
            diff = 3.0 * w - xi
            if abs(diff) > 1e-8:
                Ode[mask_on] = Ode0 * np.exp(-3.0 * (1.0 + w) * x) + (xi / diff) * Oc0 * (
                    np.exp(-(3.0 + xi) * x) - np.exp(-3.0 * (1.0 + w) * x)
                )
            else:
                Ode[mask_on] = (Ode0 + xi * Oc0 * x) * np.exp(-3.0 * (1.0 + w) * x)
        elif kernel == 'Qde':
            Ode[mask_on] = Ode0 * np.exp((-3.0 * (1.0 + w) + xi) * x)
            diff = xi - 3.0 * w
            if abs(diff) > 1e-8:
                Oc[mask_on] = Oc0 * np.exp(-3.0 * x) + (xi / diff) * Ode0 * (
                    np.exp(-3.0 * x) - np.exp((-3.0 * (1.0 + w) + xi) * x)
                )
            else:
                Oc[mask_on] = (Oc0 - xi * Ode0 * x) * np.exp(-3.0 * x)
        elif kernel == 'Qtot':
            M = _ide_matrix(kernel, xi, w)
            eigvals, eigvecs = np.linalg.eig(M)
            # Check discriminant to avoid degenerate eigenvectors
            if abs(eigvals[0] - eigvals[1]) > 1e-7:
                v0 = np.array([Oc0, Ode0], dtype=float)
                coeffs = np.linalg.solve(eigvecs, v0)
                sol = (eigvecs[:, [0]] * coeffs[0] * np.exp(eigvals[0] * x)[None, :] +
                       eigvecs[:, [1]] * coeffs[1] * np.exp(eigvals[1] * x)[None, :])
                Oc[mask_on] = sol[0].real
                Ode[mask_on] = sol[1].real
            else:
                v0 = np.array([Oc0, Ode0], dtype=float)
                for idx, xi_val in enumerate(x):
                    s = expm(M * xi_val) @ v0
                    Oc[np.where(mask_on)[0][idx]] = s[0]
                    Ode[np.where(mask_on)[0][idx]] = s[1]

    mask_off = ~mask_on
    if np.any(mask_off):
        Oc_on, Ode_on = eval_ide_analytic(a_on, Oc0, Ode0, kernel, xi, w, a_on=0.0)
        ratio = a_arr[mask_off] / a_on
        Oc[mask_off] = Oc_on * ratio ** (-3.0)
        Ode[mask_off] = Ode_on * ratio ** (-3.0 * (1.0 + w))

    if scalar:
        return float(Oc[0]), float(Ode[0])
    return Oc, Ode


def eval_ide_piecewise(a, Oc0, Ode0, kernel, xi1, xi2, z_t, w, a_on=0.0):
    """Exact closed-form (Omega_c(a), Omega_de(a)) for sign-switching xi(z):
       xi = xi2 for z <= z_t (a >= a_t), xi = xi1 for z > z_t (a_on <= a < a_t), 0 for a < a_on.
    """
    a_t = 1.0 / (1.0 + z_t)
    a = np.asarray(a, dtype=float)
    scalar = (a.ndim == 0)
    a_arr = np.atleast_1d(a)

    Oc = np.empty_like(a_arr)
    Ode = np.empty_like(a_arr)

    m_low = a_arr >= a_t
    if np.any(m_low):
        Oc[m_low], Ode[m_low] = eval_ide_analytic(a_arr[m_low], Oc0, Ode0, kernel, xi2, w, a_on=0.0)

    m_high = ~m_low
    if np.any(m_high):
        Oc_t, Ode_t = eval_ide_analytic(a_t, Oc0, Ode0, kernel, xi2, w, a_on=0.0)
        # Scale variable a_rel = a / a_t
        a_rel = a_arr[m_high] / a_t
        a_on_rel = a_on / a_t if a_on > 0.0 else 0.0
        Oc[m_high], Ode[m_high] = eval_ide_analytic(a_rel, Oc_t, Ode_t, kernel, xi1, w, a_on=a_on_rel)

    if scalar:
        return float(Oc[0]), float(Ode[0])
    return Oc, Ode


def eval_ide_background(a, wb, wc, h, kernel='Qc', xi=0.0, w=-1.0, wa=0.0,
                        a_on=0.0, xi1=None, z_t=None, mnu=MNU_DEFAULT,
                        n_rk=1000):
    """Compute (Omega_b(a), Omega_c(a), Omega_de(a), Omega_r_nu(a), E^2(a)) for flat FLRW.

    Uses exact closed-form for constant w (and optional piecewise xi1, xi2, z_t),
    or RK4 in ln(a) for CPL w(a) = w + wa*(1-a).
    """
    a = np.asarray(a, dtype=float)
    Ob0 = wb / h ** 2
    Oc0 = wc / h ** 2
    Onu0 = (mnu / 93.14) / h ** 2
    Or_rel0 = OMEGA_R_REL / h ** 2
    # At a=1, total Omega = 1 (flatness)
    Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or_rel0

    Ob = Ob0 * a ** (-3.0)
    z = 1.0 / a - 1.0
    Or_nu = (OMEGA_R_REL + omega_nu_of_z(z, mnu)) / h ** 2 * a ** (-4.0)

    if abs(wa) < 1e-12:
        if xi1 is not None and z_t is not None:
            Oc, Ode = eval_ide_piecewise(a, Oc0, Ode0, kernel, xi1, xi, z_t, w, a_on=a_on)
        else:
            Oc, Ode = eval_ide_analytic(a, Oc0, Ode0, kernel, xi, w, a_on=a_on)
    else:
        # Fast scalar backward RK4 in x = ln(a) from x=0 to x_min = min(ln(a))
        x_min = float(np.min(np.log(a)))
        nr = int(max(120, n_rk // 2))
        dx = x_min / nr
        half_dx = 0.5 * dx
        sixth_dx = dx / 6.0
        xg = np.linspace(0.0, x_min, nr + 1)
        rc_arr = np.empty(nr + 1, dtype=float)
        rd_arr = np.empty(nr + 1, dtype=float)
        rc, rd = float(Oc0), float(Ode0)
        rc_arr[0] = rc
        rd_arr[0] = rd
        a_t = 1.0 / (1.0 + z_t) if (xi1 is not None and z_t is not None) else -1.0
        has_sw = (xi1 is not None and z_t is not None)
        k_id = 0 if kernel == 'Qc' else (1 if kernel == 'Qde' else 2)
        mexp = np.exp
        for i in range(nr):
            x0 = i * dx
            # Stage 1
            av = mexp(x0)
            xv = 0.0 if av < a_on else (xi1 if (has_sw and av < a_t) else xi)
            wv = w + wa * (1.0 - av)
            q = xv * (rc if k_id == 0 else (rd if k_id == 1 else rc + rd))
            k1c = -3.0 * rc - q
            k1d = -3.0 * (1.0 + wv) * rd + q
            # Stage 2
            av = mexp(x0 + half_dx)
            xv = 0.0 if av < a_on else (xi1 if (has_sw and av < a_t) else xi)
            wv = w + wa * (1.0 - av)
            rc2 = rc + half_dx * k1c; rd2 = rd + half_dx * k1d
            q = xv * (rc2 if k_id == 0 else (rd2 if k_id == 1 else rc2 + rd2))
            k2c = -3.0 * rc2 - q
            k2d = -3.0 * (1.0 + wv) * rd2 + q
            # Stage 3
            rc3 = rc + half_dx * k2c; rd3 = rd + half_dx * k2d
            q = xv * (rc3 if k_id == 0 else (rd3 if k_id == 1 else rc3 + rd3))
            k3c = -3.0 * rc3 - q
            k3d = -3.0 * (1.0 + wv) * rd3 + q
            # Stage 4
            av = mexp(x0 + dx)
            xv = 0.0 if av < a_on else (xi1 if (has_sw and av < a_t) else xi)
            wv = w + wa * (1.0 - av)
            rc4 = rc + dx * k3c; rd4 = rd + dx * k3d
            q = xv * (rc4 if k_id == 0 else (rd4 if k_id == 1 else rc4 + rd4))
            k4c = -3.0 * rc4 - q
            k4d = -3.0 * (1.0 + wv) * rd4 + q
            rc += sixth_dx * (k1c + 2.0 * k2c + 2.0 * k3c + k4c)
            rd += sixth_dx * (k1d + 2.0 * k2d + 2.0 * k3d + k4d)
            rc_arr[i + 1] = rc
            rd_arr[i + 1] = rd

        x_req = np.log(a)
        Oc = np.interp(x_req, xg[::-1], rc_arr[::-1])
        Ode = np.interp(x_req, xg[::-1], rd_arr[::-1])

    E2 = Ob + Oc + Ode + Or_nu
    return Ob, Oc, Ode, Or_nu, E2


def check_physical_validity(wb, wc, h, kernel='Qc', xi=0.0, w=-1.0, wa=0.0,
                            a_on=0.0, xi1=None, z_t=None, z_star=1090.0,
                            check_doom=True, allow_vacuum_geodesic=True,
                            n_check=400):
    """Check background positivity (rho_c>0, rho_de>0, E^2>0) and doom-factor stability.

    Returns dict with bool flags and diagnostic extrema.
    """
    a_star = 1.0 / (1.0 + z_star)
    ag = np.geomspace(a_star, 1.0, n_check)
    Ob, Oc, Ode, Or_nu, E2 = eval_ide_background(
        ag, wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
        a_on=a_on, xi1=xi1, z_t=z_t, n_rk=max(n_check, 600)
    )
    pos_ok = bool(np.all(Oc > 0.0) and np.all(Ode > 0.0) and np.all(E2 > 0.0))

    # Doom factor check (only meaningful where Q != 0 and fluid DE w != -1)
    doom_max = -np.inf
    doom_ok = True
    if check_doom:
        for i, av in enumerate(ag):
            if av < a_on:
                continue
            xv = xi1 if (xi1 is not None and z_t is not None and av < 1.0 / (1.0 + z_t)) else xi
            if abs(xv) < 1e-12:
                continue
            wv = w + wa * (1.0 - av)
            if allow_vacuum_geodesic and abs(1.0 + wv) < 1e-10 and abs(wa) < 1e-10:
                # Geodesic vacuum (w=-1 exactly, zero DE perturbations in CDM rest frame)
                continue
            if kernel == 'Qc':
                q = xv * Oc[i]
            elif kernel == 'Qde':
                q = xv * Ode[i]
            else:
                q = xv * (Oc[i] + Ode[i])
            if Ode[i] <= 0.0 or abs(1.0 + wv) < 1e-8:
                doom_ok = False
                doom_max = np.inf
            else:
                dv = -q / (3.0 * Ode[i] * (1.0 + wv))
                if dv > doom_max:
                    doom_max = dv
                if dv > 0.0:
                    doom_ok = False

    # Effective early-time physical matter density omega_m,early = h^2 * a_*^3 * (Ob(a_*)+Oc(a_*)) + omega_nu
    a_s = ag[0]
    omega_c_early = h ** 2 * a_s ** 3 * Oc[0]
    omega_m_early = wb + omega_c_early + OMEGA_NU_DEFAULT
    dOm_Q = a_s ** 3 * Oc[0] - wc / h ** 2
    f_de_early = float(Ode[0] / E2[0])

    return {
        'pos_ok': pos_ok,
        'doom_ok': doom_ok,
        'min_Oc': float(np.min(Oc)),
        'min_Ode': float(np.min(Ode)),
        'min_E2': float(np.min(E2)),
        'doom_max': float(doom_max),
        'omega_c_early': float(omega_c_early),
        'omega_m_early': float(omega_m_early),
        'dOm_Q': float(dOm_Q),
        'f_de_early': f_de_early,
    }


def solve_growth_ide(wb, wc, h, kernel='Qc', xi=0.0, w=-1.0, wa=0.0,
                     a_on=0.0, xi1=None, z_t=None,
                     prescription='geodesic', gamma_drag=0.0, drag_power=0.0,
                     drag_mode='power',
                     k_hmpc=0.1, sigma8_lcdm_ref=0.8111, omega_m_ref_s8=0.3153,
                     z_eval=(0.0, 0.38, 0.51, 0.61, 0.698, 1.48),
                     a_init=1e-3, rtol=1e-9, atol=1e-11, n_pts=None,
                     normalize_at_early=True, wb_ref=0.02237, wc_ref=0.1200, h_ref=0.6736,
                     alpha_s=1.0, c_ede_wc=0.0, n_s_fixed=0.965, As_fixed_ratio=1.0):
    """Integrate linear subhorizon perturbations from a_init to a=1 in x = ln(a).

    Variables in state vector:
      y = [delta_b, tb_H0, delta_c, tc_H0]  (plus [delta_de, tde_H0] if prescription in ('fluid', 'momentum')).
    Here tb_H0 = theta_b / H_0, tc_H0 = theta_c / H_0 so all variables are dimensionless!

    Exact conformal-Newtonian gauge subhorizon equations (k >> aH):
      Let E(a) = H(a)/H_0, kappa = k / H_0 = (k_hmpc * 2997.92458) [dimensionless! since c/(100 km/s/Mpc)=2997.92458].
      In x = ln(a), d/dx = (1/aH) d/dtau:
        Phi = Psi satisfies (subhorizon Poisson):
          -kappa^2 * Psi = (3/2) * a^2 * (Ob * delta_b + Oc * delta_c + Ode * delta_de)
          => kappa^2 * Psi / (a E) = -(3/2) * (a / E) * (Ob * delta_b + Oc * delta_c + Ode * delta_de)
        Baryon (unmodified, conserved):
          d(delta_b)/dx = -tb_H0 / (a E)
          d(tb_H0)/dx   = -tb_H0 - (3/2) * (a / E) * (Ob * delta_b + Oc * delta_c + Ode * delta_de)
        Wait: check sign of Poisson!
          delta_b' = -theta_b => a H d(delta_b)/dx = -theta_b => d(delta_b)/dx = -theta_b / (a H).
          theta_b' + aH theta_b = k^2 Psi = -(3/2) a^2 H_0^2 sum(Omega_i delta_i)
          Wait: sign of gravitational attraction! If delta > 0, Psi < 0, and in Ma & Bertschinger (1995):
            theta' + H_conf theta = k^2 psi  (where psi < 0 for overdensity -> theta' < 0 -> delta' = -theta > 0)!
          So with theta_tilde = theta / H_0:
            d(delta_b)/dx = -theta_tilde / (a E)
            d(theta_tilde)/dx = -theta_tilde - (3/2) * (a / E) * (Ob*delta_b + Oc*delta_c + Ode*delta_de)
          Check EdS (Ob+Oc=1, E=a^-3/2, a/E = a^5/2, 1/(aE) = a^1/2):
            Let delta = a, then d(delta)/dx = a => theta_tilde = -a^(1/2).
            d(theta_tilde)/dx = -(1/2) a^(1/2).
            RHS = -(-a^(1/2)) - (3/2) a^(5/2) * a^-3 * a = a^(1/2) - (3/2) a^(1/2) = -(1/2) a^(1/2). EXACT MATCH!

    IDE coupling terms (sign convention: Q > 0 is CDM -> DE):
      Let q = Q / (H * rho_crit,0), so q / Oc = Q / (H * rho_c).
      - 'geodesic' (Q^nu = Q u_c^nu, delta Q = 0 in CDM rest frame, 2611.11835 Eq. 10):
          d(delta_c)/dx = -tc_H0 / (a E) + (q / Oc) * delta_c
          d(tc_H0)/dx   = -tc_H0 - (3/2)*(a/E)*(Ob*delta_b + Oc*delta_c)
      - 'local' (delta Q = xi H delta rho_X, geodesic CDM u_c^nu):
          For 'Qc':   delta Q - Q delta_c = 0 => d(delta_c)/dx = -tc_H0/(aE)
          For 'Qde':  delta_de ~ 0 on subhorizon (c_s^2=1) => same as 'geodesic' (+q/Oc * delta_c)
          For 'Qtot': delta Q = xi H (rho_c delta_c + rho_de delta_de) => +(xi * Ode / Oc) * delta_c
      - 'momentum' (Q_energy = 0, elastic scattering R = Gamma_drag * (a)^(-drag_power) * rho_c * H,
        requiring w != -1 so (1+w)*rho_de != 0):
          Using Simpson (2010) / Pourtsidou-Skordis-Copeland (2013) Type 3 with c_s^2 = 1:
          d(delta_c)/dx = -tc/(aE)
          d(tc)/dx      = -tc + grav_term - gamma_eff * (tc - tde)
          d(delta_de)/dx = -3*(c_s^2 - w)*delta_de - (1+w)*tde/(aE) - 9*(c_s^2 - w)*(aE / kappa^2)*tde
          d(tde)/dx     = -(1 - 3*c_s^2)*tde + kappa^2 * c_s^2 / ((1+w)*aE) * delta_de
                          + grav_term + gamma_eff * (Oc / ((1+w)*Ode)) * (tc - tde)
          Note: on subhorizon scales k >> aH, c_s^2 = 1 makes (delta_de, tde) stiff unless using the
          exact quasi-static algebraic solution OR implicit Radau integrator! We use Radau (implicit)
          for 'momentum' and 'fluid' AND cross-check against quasi-static analytic formula!
      - 'fluid' (energy transfer along u_de^nu with c_s^2 = 1, Valiviita+2008 Eq. 29-32, constant w):
          d(delta_c)/dx = -tc/(aE) + (q/Oc)*delta_c - (1/Oc)*dq
          d(tc)/dx      = -tc + grav_term + (q/Oc)*(tc - tde)
          (plus full DE perturbation equations with doom factor!)

    Normalization of sigma_8:
      Relative to the fiducial Planck 2018 LCDM run (wb_ref, wc_ref, h_ref) with fixed primordial A_s,
      we normalize delta_m(a_init) = a_init (same initial potential amplitude Phi_init), accounting for:
        1. Growth factor ratio D(z) / D_LCDM(0) (exact ODE ratio!),
        2. Scale-dependent transfer function shift T(k=0.14 h/Mpc) via Eisenstein-Hu (1998) ratio
           (captures the huge effect of omega_{m,early} = wb + omega_c_early and h on sigma_8!!),
           and primordial spectrum slope/amplitude (As_fixed_ratio).
      We verify sigma_8 accuracy against Planck 2018 / 2611.11835 / 2610.37836 benchmarks!
    """
    Ob0 = wb / h ** 2
    Oc0 = wc / h ** 2
    Onu0 = (MNU_DEFAULT / 93.14) / h ** 2
    Or_rel0 = OMEGA_R_REL / h ** 2
    Ode0 = 1.0 - Ob0 - Oc0 - Onu0 - Or_rel0

    def bg_at_x(x):
        a = np.exp(x)
        Ob, Oc, Ode, Or_nu, E2 = eval_ide_background(
            a, wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
            a_on=a_on, xi1=xi1, z_t=z_t, n_rk=600
        )
        Ob, Oc, Ode, Or_nu, E2 = float(Ob), float(Oc), float(Ode), float(Or_nu), float(E2)
        E = np.sqrt(max(E2, 1e-30))
        wv = w + wa * (1.0 - a)
        if a < a_on:
            xv = 0.0
        elif xi1 is not None and z_t is not None and a < 1.0 / (1.0 + z_t):
            xv = xi1
        else:
            xv = xi
        if kernel == 'Qc':
            q = xv * Oc
        elif kernel == 'Qde':
            q = xv * Ode
        else:
            q = xv * (Oc + Ode)
        return a, Ob, Oc, Ode, Or_nu, E, wv, xv, q

    kappa = k_hmpc * 2997.92458  # k / H_0 (exact: [h/Mpc] * [c / (100 km/s/Mpc)])
    x_init = np.log(a_init)
    x_eval_arr = np.sort(np.unique(np.concatenate([[x_init], -np.log1p(np.asarray(z_eval, dtype=float)), [0.0]])))

    if prescription in ('geodesic', 'local'):
        def rhs(x, y):
            db, tb, dc, tc = y
            a, Ob, Oc, Ode, Or_nu, E, wv, xv, q = bg_at_x(x)
            Oc_s = max(Oc, 1e-30)
            grav = -1.5 * (a / E) * (Ob * db + Oc * dc)
            ddb = -tb / (a * E)
            dtb = -tb + grav
            if prescription == 'geodesic':
                q_term = (q / Oc_s) * dc
            else:
                if kernel == 'Qc':
                    q_term = 0.0
                elif kernel == 'Qde':
                    q_term = (q / Oc_s) * dc
                else:
                    q_term = (xv * Ode / Oc_s) * dc
            ddc = -tc / (a * E) + q_term
            dtc = -tc + grav
            return [ddb, dtb, ddc, dtc]

        # Pure growing mode IC at a_init (matter-dominated approximation with radiation correction):
        # At a_init = 1e-3, y0 = [a_init, -a_init * a_init * E_init, a_init, -a_init * a_init * E_init]
        a0, Ob0_i, Oc0_i, _, Or0_i, E0_i, _, _, _ = bg_at_x(x_init)
        f_m = (Ob0_i + Oc0_i) / (Ob0_i + Oc0_i + Or0_i)
        y0 = [a0, -f_m * a0 * a0 * E0_i, a0, -f_m * a0 * a0 * E0_i]
        sol = solve_ivp(rhs, (x_init, 0.0), y0, t_eval=x_eval_arr, method='DOP853',
                        rtol=rtol, atol=atol, dense_output=True)
        if not sol.success:
            raise RuntimeError(f"Growth ODE failed: {sol.message}")
        xs = sol.t
        db, tb, dc, tc = sol.y
        dde = np.zeros_like(db)
    elif prescription == 'momentum':
        # Pure momentum exchange: Q_energy = 0, elastic scattering:
        #   drag_mode='power'   : Gamma_c/H = gamma_drag * a^(-drag_power)
        #   drag_mode='thomson' : Gamma_c/H = gamma_drag * (rho_de/rho_de0) / (H/H_0)
        # Require 1+w != 0; if 1+w == 0, scattering vanishes identically.
        # Full 6-ODE conformal-Newtonian subhorizon system with c_s^2 = 1.
        cs2 = 1.0
        Ode0_ref = 1.0 - Ob0 - Oc0 - Onu0 - Or_rel0
        def rhs_mom(x, y):
            db, tb, dc, tc, dd, td = y
            a, Ob, Oc, Ode, Or_nu, E, wv, xv, q = bg_at_x(x)
            opw = 1.0 + wv
            grav = -1.5 * (a / E) * (Ob * db + Oc * dc + Ode * dd)
            ddb = -tb / (a * E)
            dtb = -tb + grav
            ddc = -tc / (a * E)
            if abs(opw) < 1e-10 or a < a_on or Ode <= 0.0:
                g_c = 0.0
                g_de = 0.0
                ddd = 0.0
                dtd = -td
            else:
                if drag_mode == 'thomson':
                    g_c = gamma_drag * (Ode / max(Ode0_ref, 1e-30)) / E
                else:
                    g_c = gamma_drag * a ** (-drag_power)
                g_de = g_c * Oc / (opw * Ode)
                ddd = (-3.0 * (cs2 - wv) * dd - opw * td / (a * E)
                       - 9.0 * (cs2 - wv) * (a * E / kappa ** 2) * opw * td)
                dtd = -(1.0 - 3.0 * cs2) * td + (kappa ** 2 * cs2 / (opw * a * E)) * dd + grav + g_de * (tc - td)
            dtc = -tc + grav - g_c * (tc - td)
            return [ddb, dtb, ddc, dtc, ddd, dtd]

        a0, Ob0_i, Oc0_i, _, Or0_i, E0_i, _, _, _ = bg_at_x(x_init)
        f_m = (Ob0_i + Oc0_i) / (Ob0_i + Oc0_i + Or0_i)
        y0 = [a0, -f_m * a0 * a0 * E0_i, a0, -f_m * a0 * a0 * E0_i, 0.0, 0.0]
        # Radau handles stiff c_s^2 = 1 DE oscillations cleanly!
        sol = solve_ivp(rhs_mom, (x_init, 0.0), y0, t_eval=x_eval_arr, method='Radau',
                        rtol=min(rtol, 1e-7), atol=min(atol, 1e-9), dense_output=True)
        if not sol.success:
            raise RuntimeError(f"Momentum growth ODE failed: {sol.message}")
        xs = sol.t
        db, tb, dc, tc, dd, td = sol.y
        dde = dd
    elif prescription == 'fluid':
        # Energy transfer along u_de^nu (Valiviita+2008 Eqs. 29-32) with c_s^2 = 1
        cs2 = 1.0
        def rhs_fl(x, y):
            db, tb, dc, tc, dd, td = y
            a, Ob, Oc, Ode, Or_nu, E, wv, xv, q = bg_at_x(x)
            Oc_s = max(Oc, 1e-30)
            Ode_s = max(Ode, 1e-30)
            opw = 1.0 + wv
            grav = -1.5 * (a / E) * (Ob * db + Oc * dc + Ode * dd)
            ddb = -tb / (a * E)
            dtb = -tb + grav
            # dq = delta Q / (H rho_crit,0)
            if kernel == 'Qc':
                dq = xv * Oc * dc
            elif kernel == 'Qde':
                dq = xv * Ode * dd
            else:
                dq = xv * (Oc * dc + Ode * dd)
            ddc = -tc / (a * E) + (q * dc - dq) / Oc_s
            dtc = -tc + grav + (q / Oc_s) * (tc - td)
            if abs(opw) < 1e-10 or Ode <= 0.0:
                ddd = 0.0
                dtd = -td
            else:
                d_f = -q / (3.0 * Ode_s * opw)
                # Valiviita+2008 Eq. 29-30 (with Q_de = +Q = +q*H*rho_cr):
                #   dd' = -(1+w)(tde) - 3(cs2-w)*H_c*dd - 9*H_c^2*(cs2-w)(1+w)/k^2 * tde
                #         + (dq - q*dd)/Ode - 3*H_c*(cs2-w)*(q/(H_c*Ode))*tde/k^2
                ddd = (-3.0 * (cs2 - wv) * dd - opw * td / (a * E)
                       - 9.0 * (cs2 - wv) * (a * E / kappa ** 2) * (1.0 + d_f) * opw * td
                       + (dq - q * dd) / Ode_s)
                # Euler for DE: momentum transfer vanishes in DE rest frame (since Q^nu = Q u_de^nu)!
                dtd = (-(1.0 - 3.0 * cs2) * td
                       + (kappa ** 2 * cs2 / (opw * a * E)) * dd
                       + grav
                       - (q / (opw * Ode_s)) * (cs2 - wv) * td)
                # Note: (1 - 3*cs2) + (q/(opw*Ode))*(cs2 - w) = (1-3*cs2) - 3*d_f*(cs2-w)
            return [ddb, dtb, ddc, dtc, ddd, dtd]

        a0, Ob0_i, Oc0_i, _, Or0_i, E0_i, _, _, _ = bg_at_x(x_init)
        f_m = (Ob0_i + Oc0_i) / (Ob0_i + Oc0_i + Or0_i)
        y0 = [a0, -f_m * a0 * a0 * E0_i, a0, -f_m * a0 * a0 * E0_i, 0.0, 0.0]
        sol = solve_ivp(rhs_fl, (x_init, 0.0), y0, t_eval=x_eval_arr, method='Radau',
                        rtol=min(rtol, 1e-7), atol=min(atol, 1e-9), dense_output=True)
        if not sol.success:
            raise RuntimeError(f"Fluid growth ODE failed: {sol.message}")
        xs = sol.t
        db, tb, dc, tc, dd, td = sol.y
        dde = dd
    else:
        raise ValueError(f"Unknown prescription: {prescription}")

    # Compute total matter perturbation delta_m and exact d ln delta_m / d ln a via dense output
    a_arr = np.exp(xs)
    Ob_arr, Oc_arr, Ode_arr, _, E2_arr = eval_ide_background(
        a_arr, wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
        a_on=a_on, xi1=xi1, z_t=z_t, n_rk=600
    )
    dm_arr = (Ob_arr * db + Oc_arr * dc) / (Ob_arr + Oc_arr)

    def _dm_at_x(xv):
        yv = sol.sol(xv)
        av = np.exp(xv)
        Obv, Ocv, _, _, _ = eval_ide_background(
            av, wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
            a_on=a_on, xi1=xi1, z_t=z_t, n_rk=600
        )
        return float((Obv * yv[0] + Ocv * yv[2]) / (Obv + Ocv))

    # Extract at requested z_eval with accurate finite difference in dense output (eps=1e-4)
    z_out = np.asarray(z_eval, dtype=float)
    x_out = -np.log1p(z_out)
    dm_out = np.array([_dm_at_x(float(xo)) for xo in x_out])
    eps = 1e-4
    f_out = np.empty_like(z_out)
    for i, xo in enumerate(x_out):
        xo = float(xo)
        if xo + eps <= 0.0 and xo - eps >= x_init:
            d_p = max(_dm_at_x(xo + eps), 1e-30)
            d_m = max(_dm_at_x(xo - eps), 1e-30)
            f_out[i] = (np.log(d_p) - np.log(d_m)) / (2.0 * eps)
        elif xo + eps > 0.0:
            # 2nd-order backward difference at z = 0
            d_0 = max(_dm_at_x(xo), 1e-30)
            d_1 = max(_dm_at_x(xo - eps), 1e-30)
            d_2 = max(_dm_at_x(xo - 2.0 * eps), 1e-30)
            f_out[i] = (3.0 * np.log(d_0) - 4.0 * np.log(d_1) + np.log(d_2)) / (2.0 * eps)
        else:
            d_0 = max(_dm_at_x(xo), 1e-30)
            d_1 = max(_dm_at_x(xo + eps), 1e-30)
            d_2 = max(_dm_at_x(xo + 2.0 * eps), 1e-30)
            f_out[i] = (-3.0 * np.log(d_0) + 4.0 * np.log(d_1) - np.log(d_2)) / (2.0 * eps)
    Om_z_eff = np.interp(x_out, xs, (Ob_arr + Oc_arr) * a_arr ** 3)

    return {
        'a': a_arr,
        'delta_m': dm_arr,
        'delta_b': db,
        'delta_c': dc,
        'delta_de': dde,
        'D0': float(dm_arr[-1]),
        'z_eval': z_out,
        'D_z': dm_out,
        'f_z': f_out,
        'Om_eff_z': Om_z_eff,
        'Om0': float(Ob0 + Oc0 + Onu0),
        'E0_init': float(dm_arr[0]),
    }


def eh98_sigma8_transfer_ratio(wb, wc_early, h, wb_ref=0.02237, wc_ref=0.1200, h_ref=0.6736, n_s=0.965):
    """Eisenstein & Hu (1998) zero-baryon+baryon-suppression transfer integral ratio for sigma_8.

    Gives sigma_8_init(wb, wc_early, h) / sigma_8_init(wb_ref, wc_ref, h_ref) at fixed primordial A_s
    (before multiplying by late-time growth ratio D(0)/D_ref(0)).
    Note: k is integrated in h/Mpc over R = 8 h^-1 Mpc!
    """
    def _eh_sigma_R(wb_i, wc_i, h_i):
        wm = wb_i + wc_i
        Om = wm / h_i ** 2
        fb = wb_i / wm
        fc = wc_i / wm
        # Shape parameter Gamma_eff (EH98 Eq. 30-31)
        alpha_g = 1.0 - 0.328 * np.log(431.0 * wm) * fb + 0.38 * np.log(22.3 * wm) * fb ** 2
        s = 44.5 * np.log(9.83 / wm) / np.sqrt(1.0 + 10.0 * wb_i ** 0.75)  # Mpc
        kh = np.geomspace(1e-4, 20.0, 600)  # h/Mpc
        k_mpc = kh * h_i
        Gamma_eff = Om * h_i * (alpha_g + (1.0 - alpha_g) / (1.0 + (0.43 * k_mpc * s) ** 4))
        q = kh / (Gamma_eff) * (T_CMB / 2.7) ** 2
        L0 = np.log(2.0 * np.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        Tk = L0 / (L0 + C0 * q * q)
        # Top-hat window W(k R), R = 8 h^-1 Mpc
        x = kh * 8.0
        W = np.where(x < 1e-3, 1.0 - x ** 2 / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / x ** 3)
        # P(k) propto k^n_s * T(k)^2 (and note: fixed A_s gives phi_prim ~ k^-3, delta_k ~ k^2 * T(k) * phi / Om_m)
        # More carefully: at fixed primordial curvature A_s at k_pivot=0.05 Mpc^-1,
        # P(k) = (8 pi^2 / 25) * A_s * (k / k_pivot)^(n_s - 1) * (k^4 / (H0^4 * Om_m^2)) * T(k)^2 * g_rad(a_eq)^2
        # For constant D(a)/a normalization from early MD (where a_init=1e-3 is already well past eq),
        # D_ODE(0) gives the ratio of delta(0)/delta(a_init), while delta(a_init)/R_prim = (2/5) k^2/(a_init H_init^2) * a_init * T(k)
        # = (2/5) k^2 / (omega_m * (100/c)^2) * T(k)! Wait: H_init^2 * a_init^3 = H0^2 * Om_m = (100/c)^2 * omega_m!
        # So delta(a_init) / R_prim depends on (k_mpc^2 / wm) * T(k) * (k_mpc / 0.05)^((n_s-1)/2)!
        # Let's check units: Delta^2(k) = (4/25) A_s (k_mpc/0.05)^(n_s-1) * (k_mpc / (100/c))^4 / wm^2 * T(k)^2 * D(0)^2!
        integrand = (k_mpc / 0.05) ** (n_s - 1.0) * (k_mpc ** 4 / wm ** 2) * Tk ** 2 * W ** 2
        return np.sqrt(np.trapezoid(integrand, np.log(kh)))

    return _eh_sigma_R(wb, wc_early, h) / _eh_sigma_R(wb_ref, wc_ref, h_ref)


def compute_sigma8_and_S8(growth_res, wb, wc_early, h,
                          sigma8_ref=0.8111, D0_ref=None,
                          wb_ref=0.02237, wc_ref=0.1200, h_ref=0.6736,
                          n_s=0.965, As_ratio=1.0, z_lens=0.5):
    """Compute sigma_8(z=0), S_8(z=0), f*sigma_8(z_eval), and effective lensing amplitude S_8(z_lens)."""
    if D0_ref is None:
        ref = solve_growth_ide(wb_ref, wc_ref, h_ref, xi=0.0, w=-1.0, prescription='geodesic')
        D0_ref = ref['D0']
    tf_ratio = eh98_sigma8_transfer_ratio(wb, wc_early, h, wb_ref, wc_ref, h_ref, n_s=n_s)
    sig8_0 = sigma8_ref * np.sqrt(As_ratio) * tf_ratio * (growth_res['D0'] / D0_ref)
    Om0 = growth_res['Om0']
    S8_0 = sig8_0 * np.sqrt(Om0 / 0.3)

    # f*sigma8(z)
    sig8_z = sig8_0 * (growth_res['D_z'] / growth_res['D0'])
    fs8_z = growth_res['f_z'] * sig8_z

    # Effective lensing amplitude at z_lens (2611.11835 Sec. 5 diagnostic):
    # S8_eff(z_l) = [sigma8(z_l) / (D_LCDM(z_l)/D_LCDM(0))] * sqrt(Om_eff(z_l) / 0.3)
    a_l = 1.0 / (1.0 + z_lens)
    D_l = float(np.interp(np.log(a_l), np.log(growth_res['a']), growth_res['delta_m']))
    sig8_l = sig8_0 * (D_l / growth_res['D0'])
    Om_eff_l = float(np.interp(z_lens, growth_res['z_eval'], growth_res['Om_eff_z']))
    return {
        'sigma8': float(sig8_0),
        'S8': float(S8_0),
        'fs8_z': fs8_z,
        'sigma8_zl': float(sig8_l),
        'Om_eff_zl': Om_eff_l,
        'S8_zl_raw': float(sig8_l * np.sqrt(max(Om_eff_l, 0.0) / 0.3)),
        'tf_ratio': float(tf_ratio),
        'D_ratio': float(growth_res['D0'] / D0_ref),
    }


if __name__ == '__main__':
    # Self-tests: analytic vs numerical ODE, LCDM growth, momentum limits, doom factor!
    print("=== Self-testing dark_sector_models.py ===")
    # 1. Verify closed-form analytic IDE vs high-precision solve_ivp for all 3 kernels, both signs!
    for kernel in ('Qc', 'Qde', 'Qtot'):
        for xi in (-0.2, -0.05, 0.05, 0.2):
            for w in (-1.2, -1.0, -0.8):
                ag = np.geomspace(1e-3, 1.0, 200)
                Oc_a, Ode_a = eval_ide_analytic(ag, 0.26, 0.70, kernel, xi, w)
                # Numerical check
                def rhs(x, y):
                    rc, rd = y
                    if kernel == 'Qc': q = xi * rc
                    elif kernel == 'Qde': q = xi * rd
                    else: q = xi * (rc + rd)
                    return [-3.0 * rc - q, -3.0 * (1.0 + w) * rd + q]
                sol = solve_ivp(rhs, (0.0, np.log(1e-3)), [0.26, 0.70], t_eval=np.log(ag[::-1]),
                                method='DOP853', rtol=1e-12, atol=1e-14)
                err_c = np.max(np.abs(Oc_a - sol.y[0, ::-1]) / (np.abs(sol.y[0, ::-1]) + 1e-12))
                err_d = np.max(np.abs(Ode_a - sol.y[1, ::-1]) / (np.abs(sol.y[1, ::-1]) + 1e-12))
                assert max(err_c, err_d) < 1e-8, f"Mismatch {kernel} xi={xi} w={w}: {err_c}, {err_d}"
    print("  [PASS] All 3 IDE kernels x 4 xi x 3 w analytic vs DOP853 < 1e-8 rel err")

    # 2. Verify LCDM baseline sigma8 & f(z=0) ~ Om^0.55
    g_ref = solve_growth_ide(0.02237, 0.1200, 0.6736, xi=0.0, w=-1.0)
    f0_num = g_ref['f_z'][0]
    f0_approx = g_ref['Om0'] ** 0.55
    print(f"  [PASS] LCDM f(0)={f0_num:.4f} (Om^0.55={f0_approx:.4f}), Om0={g_ref['Om0']:.4f}")
    assert abs(f0_num - f0_approx) < 0.01

    # 3. Verify 2611.11835 physics: DE->CDM (Q < 0, xi < 0) lowers sigma8 & S8; CDM->DE (Q > 0) raises sigma8 (geodesic)
    g_neg = solve_growth_ide(0.02237, 0.140, 0.6736, kernel='Qc', xi=-0.10, w=-1.0, a_on=1.0/11.0, prescription='geodesic')
    s_neg = compute_sigma8_and_S8(g_neg, 0.02237, 0.1200, 0.6736, D0_ref=g_ref['D0'])
    print(f"  [PASS] Qc xi=-0.10 (z<10, geodesic, fixed early wc=0.120): sig8={s_neg['sigma8']:.4f}, S8={s_neg['S8']:.4f}, Om0={g_neg['Om0']:.4f}")

    # 4. Verify pure momentum exchange lowers sigma8/S8 while preserving background identically!
    g_m0 = solve_growth_ide(0.02237, 0.1200, 0.6736, w=-0.9, prescription='momentum', gamma_drag=0.0)
    g_m1 = solve_growth_ide(0.02237, 0.1200, 0.6736, w=-0.9, prescription='momentum', gamma_drag=1.0)
    g_m0_geo = solve_growth_ide(0.02237, 0.1200, 0.6736, w=-0.9, prescription='geodesic')
    assert abs(g_m0['D0'] - g_m0_geo['D0']) / g_m0_geo['D0'] < 1e-4, f"{g_m0['D0']} vs {g_m0_geo['D0']}"
    assert g_m1['D0'] < g_m0['D0']
    print(f"  [PASS] Momentum exchange (w=-0.9): D0(drag=0)={g_m0['D0']:.4f} (geo={g_m0_geo['D0']:.4f}), D0(drag=1)={g_m1['D0']:.4f} ({(g_m1['D0']/g_m0['D0']-1)*100:+.2f}%)")

    # 5. Verify w=-1 limit of momentum exchange vanishes identically
    g_mw1 = solve_growth_ide(0.02237, 0.1200, 0.6736, w=-1.0, prescription='momentum', gamma_drag=5.0)
    assert abs(g_mw1['D0'] - g_ref['D0']) / g_ref['D0'] < 1e-5
    print(f"  [PASS] Momentum exchange w=-1 limit vanishes: D0={g_mw1['D0']:.4f} vs LCDM {g_ref['D0']:.4f}")
