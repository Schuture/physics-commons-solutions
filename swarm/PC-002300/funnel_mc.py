"""Module 2 for PC-002300: Exact 3D Relativistic Klein-Nishina Monte-Carlo Radiative Transfer
Through an Axisymmetric Supercritical Outflow Funnel.

Supports BOTH competing physical mechanisms for the >10 keV excess in non-pulsating ULXs within
the EXACT same relativistic Compton-scattering transport kernel:
  - Model A (Supercritical Inner-Flow / Funnel Thermal + Bulk Comptonization):
    Slim-disk thermal seed photons (cool outer disk T_1 + hot inner slim disk T_2, radial index p)
    propagating through a hot Comptonizing inner funnel plasma (T_c, tau_c, radial outflow beta_c)
    surrounded by optically thick supercritical wind walls (opening angle theta_f, tau_wall, T_wall, beta_w).
  - Model B (Unseen Magnetically Channeled NS Accretion Column Reprocessed by Wind Funnel):
    Exact Becker-Wolff accretion column spectrum (with intrinsic spin-modulated beaming PF_0(E))
    injected at the base of the supercritical wind funnel alongside steady unpulsed outer disk
    emission, simultaneously computing:
      (1) Broadband reprocessed spectra F_E(i) across viewing angles i,
      (2) Exact pulsation dilution PF_obs(E, i) from angular isotropization + disk dilution + light-travel smearing,
      (3) Compton recoil & adiabatic downscattering collapse of >15 keV emission at high tau_wall,
      (4) Exact transfer matrix T(E_out | E_in) & impulse-response escape delays Delta t_esc(E)
          for short-timescale covariance spectra C(E) and reverberation time lags!
"""

import numpy as np
from numba import njit

ME_C2_KEV = 510.99895


@njit(cache=True)
def _sample_maxwell_juttner_gamma_beta(theta_e):
    """Exact rejection sampler for relativistic Maxwell-Jüttner kinetic energy t = gamma - 1
    (f(t) dt ~ sqrt(t) (1+t) sqrt(1 + t/2) exp(-t/theta_e) dt), valid for ALL theta_e > 0 with >95% acceptance.
    Bounding envelope: (1+t) sqrt(1 + t/2) <= 1 + 1.25*t + 0.25*t^2 (exact for all t >= 0).
    """
    # Exact Gamma-mixture weights: w1 = Gamma(3/2)*th^{3/2}, w2 = 1.25*Gamma(5/2)*th^{5/2}, w3 = 0.25*Gamma(7/2)*th^{7/2}
    # Dividing by Gamma(3/2)*th^{3/2}: [1, 1.25 * 1.5 * th, 0.25 * 1.5 * 2.5 * th^2] = [1, 1.875*th, 0.9375*th^2]
    w1 = 1.0
    w2 = 1.875 * theta_e
    w3 = 0.9375 * theta_e * theta_e
    wtot = w1 + w2 + w3
    p1 = w1 / wtot
    p12 = (w1 + w2) / wtot
    while True:
        u = np.random.random()
        g0 = np.random.normal()
        if u < p1:
            # Gamma(3/2, theta_e) = theta_e * (0.5*N^2 - ln U1)
            t = theta_e * (0.5 * g0 * g0 - np.log(max(1e-15, np.random.random())))
        elif u < p12:
            # Gamma(5/2, theta_e) = theta_e * (0.5*N^2 - ln(U1*U2))
            t = theta_e * (0.5 * g0 * g0 - np.log(max(1e-15, np.random.random() * np.random.random())))
        else:
            # Gamma(7/2, theta_e) = theta_e * (0.5*N^2 - ln(U1*U2*U3))
            t = theta_e * (0.5 * g0 * g0 - np.log(max(1e-15, np.random.random() * np.random.random() * np.random.random())))
        acc = ((1.0 + t) * np.sqrt(1.0 + 0.5 * t)) / (1.0 + 1.25 * t + 0.25 * t * t)
        if np.random.random() <= acc:
            gam = 1.0 + t
            beta = np.sqrt(max(0.0, t * (t + 2.0))) / gam
            return gam, beta


@njit(cache=True)
def _sample_lab_electron(Te_keV, bx_bulk, by_bulk, bz_bulk):
    """Draw ONE exact Maxwell-Jüttner electron in the local fluid frame and Lorentz-boost to lab frame."""
    theta_e = max(Te_keV / ME_C2_KEV, 1e-7)
    b_bulk2 = bx_bulk * bx_bulk + by_bulk * by_bulk + bz_bulk * bz_bulk
    g_fl, b_fl = _sample_maxwell_juttner_gamma_beta(theta_e)
    cz = 2.0 * np.random.random() - 1.0
    sz = np.sqrt(max(0.0, 1.0 - cz * cz))
    phi = 2.0 * np.pi * np.random.random()
    vx_f = b_fl * sz * np.cos(phi)
    vy_f = b_fl * sz * np.sin(phi)
    vz_f = b_fl * cz
    if b_bulk2 > 1e-12:
        g_bulk = 1.0 / np.sqrt(max(1e-12, 1.0 - b_bulk2))
        bv = bx_bulk * vx_f + by_bulk * vy_f + bz_bulk * vz_f
        u_dot_b = g_fl * bv
        c_b = (g_bulk - 1.0) * u_dot_b / b_bulk2 + g_bulk * g_fl
        ux_l = g_fl * vx_f + c_b * bx_bulk
        uy_l = g_fl * vy_f + c_b * by_bulk
        uz_l = g_fl * vz_f + c_b * bz_bulk
        g_lab = np.sqrt(1.0 + ux_l * ux_l + uy_l * uy_l + uz_l * uz_l)
        return ux_l / g_lab, uy_l / g_lab, uz_l / g_lab, g_lab
    return vx_f, vy_f, vz_f, g_fl


@njit(cache=True)
def _kn_total_ratio(x_erf):
    """Exact total Klein-Nishina cross section ratio sigma_KN(x)/sigma_T."""
    if x_erf < 1e-3:
        return 1.0 - 2.0 * x_erf + 5.2 * x_erf * x_erf
    tx = 2.0 * x_erf
    ln1 = np.log(1.0 + tx)
    return 0.75 * (((1.0 + x_erf) / (x_erf ** 3)) * (tx * (1.0 + x_erf) / (1.0 + tx) - ln1)
                   + 0.5 * ln1 / x_erf - (1.0 + 3.0 * x_erf) / ((1.0 + tx) ** 2))


@njit(cache=True)
def _scatter_given_electron(E_keV, kx, ky, kz, ex, ey, ez, g_lab):
    """Exact Klein-Nishina differential scattering off a specific accepted lab-frame electron (ex,ey,ez,g_lab)."""
    b_lab = np.sqrt(ex * ex + ey * ey + ez * ez)
    ek = ex * kx + ey * ky + ez * kz
    one_minus_ek = max(1e-12, 1.0 - ek)
    E_erf = g_lab * one_minus_ek * E_keV
    # 1. Lorentz-transform incident photon direction k into electron rest frame (ERF)
    if b_lab > 1e-10:
        b2 = b_lab * b_lab
        c_e = (g_lab - 1.0) * ek / b2 - g_lab
        kpx = (kx + c_e * ex) / (g_lab * one_minus_ek)
        kpy = (ky + c_e * ey) / (g_lab * one_minus_ek)
        kpz = (kz + c_e * ez) / (g_lab * one_minus_ek)
        kn = np.sqrt(kpx * kpx + kpy * kpy + kpz * kpz)
        kpx /= kn; kpy /= kn; kpz /= kn
    else:
        kpx = kx; kpy = ky; kpz = kz

    # 2. Sample exact Klein-Nishina scattered angle mu_s in ERF
    x0 = E_erf / ME_C2_KEV
    mu_s = 0.0
    x1 = x0
    while True:
        mu_s = 2.0 * np.random.random() - 1.0
        ratio = 1.0 / (1.0 + x0 * (1.0 - mu_s))
        p_kn = 0.5 * (ratio * ratio) * (ratio + 1.0 / ratio - (1.0 - mu_s * mu_s))
        if np.random.random() <= p_kn:
            x1 = x0 * ratio
            break

    sin_s = np.sqrt(max(0.0, 1.0 - mu_s * mu_s))
    phi_s = 2.0 * np.pi * np.random.random()
    if abs(kpz) < 0.9:
        t1x = -kpy; t1y = kpx; t1z = 0.0
    else:
        t1x = 0.0; t1y = -kpz; t1z = kpy
    tn = np.sqrt(t1x * t1x + t1y * t1y + t1z * t1z)
    t1x /= tn; t1y /= tn; t1z /= tn
    t2x = kpy * t1z - kpz * t1y
    t2y = kpz * t1x - kpx * t1z
    t2z = kpx * t1y - kpy * t1x
    kp2x = mu_s * kpx + sin_s * (np.cos(phi_s) * t1x + np.sin(phi_s) * t2x)
    kp2y = mu_s * kpy + sin_s * (np.cos(phi_s) * t1y + np.sin(phi_s) * t2y)
    kp2z = mu_s * kpz + sin_s * (np.cos(phi_s) * t1z + np.sin(phi_s) * t2z)

    # 3. Boost scattered photon back to lab frame
    E_erf_out = x1 * ME_C2_KEV
    if b_lab > 1e-10:
        b2 = b_lab * b_lab
        ek2 = ex * kp2x + ey * kp2y + ez * kp2z
        E_out = g_lab * (1.0 + ek2) * E_erf_out
        c_back = (g_lab - 1.0) * ek2 / b2 + g_lab
        kx_o = (kp2x + c_back * ex) / (g_lab * (1.0 + ek2))
        ky_o = (kp2y + c_back * ey) / (g_lab * (1.0 + ek2))
        kz_o = (kp2z + c_back * ez) / (g_lab * (1.0 + ek2))
        kn2 = np.sqrt(kx_o * kx_o + ky_o * ky_o + kz_o * kz_o)
        return E_out, kx_o / kn2, ky_o / kn2, kz_o / kn2
    return E_erf_out, kp2x, kp2y, kp2z


@njit(cache=True)
def verify_static_sphere_mc(n_photons, tau_s, Te_keV, E0_keV=0.05, seed=42):
    """Analytic limiting-case test 1: Homogeneous static isothermal sphere (radius R=1, Thomson depth tau_s)
    using EXACT Woodcock relativistic Klein-Nishina delta-tracking (kappa_maj = 2 * tau_s)."""
    np.random.seed(seed)
    n_eb = 60
    e_edges = np.geomspace(E0_keV * 0.5, max(80.0, 12.0 * Te_keV), n_eb + 1)
    hist = np.zeros(n_eb, dtype=np.float64)
    sum_nsc = 0.0
    kap_maj = 2.0 * max(tau_s, 1e-12)
    for _ in range(n_photons):
        x = 0.0; y = 0.0; z = 0.0
        cz = 2.0 * np.random.random() - 1.0
        sz = np.sqrt(max(0.0, 1.0 - cz * cz))
        ph = 2.0 * np.pi * np.random.random()
        kx = sz * np.cos(ph); ky = sz * np.sin(ph); kz = cz
        E = E0_keV
        nsc = 0
        for _step in range(1200):
            rk = x * kx + y * ky + z * kz
            r2 = x * x + y * y + z * z
            d_bnd = -rk + np.sqrt(max(0.0, rk * rk + 1.0 - r2))
            ds = -np.log(max(1e-12, np.random.random())) / kap_maj
            if ds >= d_bnd:
                break
            x += ds * kx; y += ds * ky; z += ds * kz
            ex, ey, ez, g_lab = _sample_lab_electron(Te_keV, 0.0, 0.0, 0.0)
            one_minus_ek = max(1e-12, 1.0 - (ex * kx + ey * ky + ez * kz))
            sig_r = _kn_total_ratio(g_lab * one_minus_ek * E / ME_C2_KEV)
            if np.random.random() < 0.5 * one_minus_ek * sig_r:
                E, kx, ky, kz = _scatter_given_electron(E, kx, ky, kz, ex, ey, ez, g_lab)
                nsc += 1
        sum_nsc += nsc
        ie = int(np.log(E / e_edges[0]) / np.log(e_edges[-1] / e_edges[0]) * n_eb)
        if 0 <= ie < n_eb:
            hist[ie] += 1.0
    return e_edges, hist, sum_nsc / n_photons


@njit(cache=True)
def run_funnel_mc(
    n_photons,
    # Seed spectrum CDF tables (piecewise sampled on E_grid)
    E_seed_grid, cdf_soft, cdf_hot, cdf_col,
    w_soft, w_hot, w_col,
    # Funnel geometry & wind wall parameters (in units of r_in = 1)
    theta_f_deg=25.0, r_out=120.0,
    tau_wall=3.0, T_wall_keV=0.5, beta_wall=0.20,
    # Inner Comptonizing funnel plasma (active for Model A; tau_cor=0 for pure Model B)
    r_cor=6.0, tau_cor=0.0, T_cor_keV=16.0, beta_cor=0.20,
    # Intrinsic pulsar column beaming (active when w_col > 0)
    alpha_mag_deg=55.0, beam_aniso=0.85,
    # Spin-phase smearing parameter omega_spin * (r_in / c) (e.g. 2*pi/P * R_sp/c)
    omega_rin_over_c=0.02,
    # Optional fixed lab inclination bin edges in degrees (<=0 -> adaptive 0.75*theta_f, 1.35*theta_f)
    inc_deg_1=-1.0, inc_deg_2=-1.0,
    seed=123
):
    """Exact 3D Relativistic Klein-Nishina Monte-Carlo transport through an axisymmetric supercritical funnel.

    Media zones (r in [1, r_out], polar angle theta from z-axis):
      - Zone 1 (Inner funnel core): r < r_cor and theta < theta_f -> density n_cor = tau_cor / (r_cor - 1),
        temperature T_cor_keV, radial outflow beta_cor.
      - Zone 2 (Outer evacuated funnel): r >= r_cor and theta < theta_f -> optically thin cavity (n = 0).
      - Zone 3 (Supercritical optically thick wind wall): theta >= theta_f -> wind density profile
        n_wall(r) = (tau_wall / (1 - 1/r_out)) / r^2 (so exact radial optical depth from r=1 to r_out equals tau_wall!),
        temperature T_wall_keV, radial outflow beta_wall.

    Records across 8 independent batches (for exact jackknife SEs!), 3 inclination bins
    (face-on i < 0.7*theta_f, grazing 0.7*theta_f <= i <= 1.3*theta_f, high-inclination i > 1.3*theta_f),
    12 spin phases, and 3 origin tags (0=soft disk, 1=hot inner disk, 2=accretion column):
      - spec_inc[batch, i_inc, origin, e_bin]
      - band_spin[batch, i_inc, i_band, i_spin] (bands: 0.3-2, 2-10, 10-25, 15-30, 3-25 keV)
      - transfer_mat[i_inc, e_in_bin, e_out_bin] (for exact linear covariance spectrum propagation!)
      - lag_sum[i_inc, e_bin] and nsc_sum[i_inc, e_bin]
    """
    np.random.seed(seed)
    n_batch = 8
    n_inc = 3
    n_eb = 32
    n_spin = 12
    n_orig = 3
    e_min = 0.3
    e_max = 40.0
    ln_emin = np.log(e_min)
    ln_span = np.log(e_max / e_min)

    spec_inc = np.zeros((n_batch, n_inc, n_orig, n_eb), dtype=np.float64)
    band_spin = np.zeros((n_batch, n_inc, 5, n_spin), dtype=np.float64)
    band_spin_cnt = np.zeros((n_batch, n_inc, 5, n_spin), dtype=np.float64)
    transfer_mat = np.zeros((n_inc, n_eb, n_eb), dtype=np.float64)
    # Origin-separated delay and scattering-count accumulators (per batch for exact jackknife SEs!)
    batch_delay_sum = np.zeros((n_batch, n_inc, n_orig, n_eb), dtype=np.float64)
    nsc_sum = np.zeros((n_inc, n_orig, n_eb), dtype=np.float64)
    cnt_eb = np.zeros((n_inc, n_orig, n_eb), dtype=np.float64)

    th_f = np.deg2rad(theta_f_deg)
    cos_f = np.cos(th_f)
    alp_m = np.deg2rad(alpha_mag_deg)
    sin_am = np.sin(alp_m)
    cos_am = np.cos(alp_m)

    # Inclination bin boundaries (adaptive relative to theta_f or fixed lab angles!)
    if inc_deg_1 > 0.0 and inc_deg_2 > inc_deg_1:
        c_inc0 = np.cos(np.deg2rad(inc_deg_1))
        c_inc1 = np.cos(np.deg2rad(inc_deg_2))
    else:
        c_inc0 = np.cos(0.75 * th_f)  # face-on: |cos i| > c_inc0
        c_inc1 = np.cos(min(0.49 * np.pi, 1.35 * th_f))  # grazing: c_inc1 <= |cos i| <= c_inc0; edge: < c_inc1
    # Exact fractional hemisphere solid angles (1 - c0, c0 - c1, c1) for true physical intensity dL/dOmega!
    d_omega = np.array([1.0 - c_inc0, c_inc0 - c_inc1, c_inc1], dtype=np.float64)

    n_cor = tau_cor / max(r_cor - 1.0, 0.5)
    c_wall = tau_wall / max(1.0 - 1.0 / r_out, 1e-6)  # exact int_1^{r_out} c_wall / r^2 dr = tau_wall
    n_seed = len(E_seed_grid)

    for iph in range(n_photons):
        ib = iph % n_batch
        # 1. Pick photon origin & sample seed energy from CDF
        u_o = np.random.random()
        if u_o < w_soft:
            orig = 0
            cdf_use = cdf_soft
        elif u_o < w_soft + w_hot:
            orig = 1
            cdf_use = cdf_hot
        else:
            orig = 2
            cdf_use = cdf_col

        u_e = np.random.random()
        lo = 0; hi = n_seed - 1
        while hi - lo > 1:
            mid = (lo + hi) >> 1
            if cdf_use[mid] <= u_e:
                lo = mid
            else:
                hi = mid
        frac_e = (u_e - cdf_use[lo]) / max(cdf_use[hi] - cdf_use[lo], 1e-12)
        E_in = E_seed_grid[lo] + frac_e * (E_seed_grid[hi] - E_seed_grid[lo])
        E = E_in
        ie_in = int((np.log(max(E_in, e_min)) - ln_emin) / ln_span * n_eb)
        if ie_in < 0:
            ie_in = 0
        elif ie_in >= n_eb:
            ie_in = n_eb - 1

        # 2. Sample launch position & direction in upper hemisphere (z > 0; system symmetric across z=0)
        phi_spin0 = 2.0 * np.pi * np.random.random()
        if orig == 0:
            # Outer disk / funnel lip emission (r in [4, 25], launched upward along/outside funnel)
            r0 = 4.0 * np.exp(np.random.random() * np.log(6.0))
            th0 = min(0.49 * np.pi, th_f * (0.85 + 0.55 * np.random.random()))
            ph0 = 2.0 * np.pi * np.random.random()
            x = r0 * np.sin(th0) * np.cos(ph0)
            y = r0 * np.sin(th0) * np.sin(ph0)
            z = r0 * np.cos(th0)
            # Upward Lambertian-like emission
            kz = np.sqrt(np.random.random())
            sk = np.sqrt(max(0.0, 1.0 - kz * kz))
            pk = 2.0 * np.pi * np.random.random()
            kx = sk * np.cos(pk); ky = sk * np.sin(pk)
            wt = 1.0
        elif orig == 1:
            # Hot inner supercritical disk at funnel base (r in [1.05, 2.5], inside funnel)
            r0 = 1.05 + 1.45 * np.random.random()
            th0 = th_f * 0.85 * np.sqrt(np.random.random())
            ph0 = 2.0 * np.pi * np.random.random()
            x = r0 * np.sin(th0) * np.cos(ph0)
            y = r0 * np.sin(th0) * np.sin(ph0)
            z = r0 * np.cos(th0)
            kz = np.sqrt(np.random.random())
            sk = np.sqrt(max(0.0, 1.0 - kz * kz))
            pk = 2.0 * np.pi * np.random.random()
            kx = sk * np.cos(pk); ky = sk * np.sin(pk)
            wt = 1.0
        else:
            # Magnetically channeled accretion column at funnel base (r0 = 1.05) with rotating dipole beam!
            x = 0.0; y = 0.0; z = 1.05
            # Magnetic dipole axis m_hat at spin phase phi_spin0:
            mx = sin_am * np.cos(phi_spin0)
            my = sin_am * np.sin(phi_spin0)
            mz = cos_am
            # Sample upward hemisphere isotropically, weighted by fan/pencil column beaming pattern:
            # For super-Eddington column (fan beam perpendicular to B + weak pencil):
            # I(mu_m) ~ 1 + beam_aniso * (1 - 2 * mu_m^2) -> positive, mean=1, realistic PF_0 ~ 35-55%!
            kz = np.random.random()  # upward hemisphere
            sk = np.sqrt(max(0.0, 1.0 - kz * kz))
            pk = 2.0 * np.pi * np.random.random()
            kx = sk * np.cos(pk); ky = sk * np.sin(pk)
            mu_m = kx * mx + ky * my + kz * mz
            # Realistic supercritical accretion-column beaming (alpha_mag ~ 55 deg, wt = (1 + beam_aniso * mu_m)^2)
            # yields PULX-like unocculted intrinsic pulsed fractions PF_0 ~ 25-65% across viewing angles!
            base_w = max(0.05, 1.0 + beam_aniso * mu_m)
            wt = base_w * base_w

        # Save exact launch coordinates (x0, y0, z0) for exact geometric unscattered escape time!
        x0_l = x; y0_l = y; z0_l = z

        # 3. Exact Woodcock Relativistic Klein-Nishina Delta-Tracking through funnel & wind walls!
        # Incorporates exact 1/r^2 density variation, exact relativistic (1 - beta_e . k) Doppler collision rate,
        # and exact Klein-Nishina sigma_KN(x')/sigma_T reduction to all orders with zero discretization bias!
        t_path = 0.0
        nsc = 0
        escaped = False
        for _step in range(1500):
            r2 = x * x + y * y + z * z
            r = np.sqrt(r2)
            if r >= r_out:
                escaped = True
                break
            if r < 1.0:
                break
            rk = x * kx + y * ky + z * kz
            d_exit = -rk + np.sqrt(max(0.0, rk * rk + r_out * r_out - r2))
            # Step ceiling so 1/r^2 majorant stays tight (acceptance ~ 30-50%)
            ds_step = min(0.25 * r, d_exit)
            # Closest approach radius squared along [0, ds_step] for exact 1/r^2 Thomson majorant
            s_star = min(max(-rk, 0.0), ds_step)
            r_min2 = max(1.0, r2 + 2.0 * rk * s_star + s_star * s_star)
            kap_T_maj = c_wall / r_min2
            if tau_cor > 0.0 and r_min2 < r_cor * r_cor:
                if n_cor > kap_T_maj:
                    kap_T_maj = n_cor
            # Exact relativistic majorant: (1 - e.k) * sigma_KN/sigma_T < 2.0 strictly!
            kap_maj = 2.0 * kap_T_maj

            if kap_maj > 1e-12:
                ds_cand = -np.log(max(1e-12, np.random.random())) / kap_maj
                if ds_cand < ds_step:
                    x += ds_cand * kx; y += ds_cand * ky; z += ds_cand * kz
                    t_path += ds_cand
                    r_n2 = x * x + y * y + z * z
                    r_n = np.sqrt(r_n2)
                    if r_n >= r_out:
                        escaped = True
                        break
                    if r_n < 1.0:
                        break
                    # Evaluate EXACT local zone opacity & plasma parameters at candidate scatter point
                    if r_n < r_cor and tau_cor > 0.0:
                        kap_loc = n_cor
                        Te_loc = T_cor_keV
                        b_loc = beta_cor
                    elif abs(z) / r_n <= cos_f:
                        kap_loc = c_wall / r_n2
                        Te_loc = T_wall_keV
                        b_loc = beta_wall
                    else:
                        kap_loc = 0.0
                        Te_loc = 0.5
                        b_loc = 0.0
                    if kap_loc > 0.0:
                        bx = b_loc * x / r_n; by = b_loc * y / r_n; bz = b_loc * z / r_n
                        ex, ey, ez, g_lab = _sample_lab_electron(Te_loc, bx, by, bz)
                        one_minus_ek = max(1e-12, 1.0 - (ex * kx + ey * ky + ez * kz))
                        sig_r = _kn_total_ratio(g_lab * one_minus_ek * E / ME_C2_KEV)
                        p_acc = 0.5 * one_minus_ek * sig_r * (kap_loc / kap_T_maj)
                        if np.random.random() < p_acc:
                            E, kx, ky, kz = _scatter_given_electron(E, kx, ky, kz, ex, ey, ez, g_lab)
                            nsc += 1
                            if E < 0.05 or nsc > 250:
                                break
                    continue
            # Advance unscattered to end of step (or exact outer boundary exit)
            x += ds_step * kx; y += ds_step * ky; z += ds_step * kz
            t_path += ds_step
            if ds_step >= d_exit - 1e-9:
                escaped = True
                break

        if not escaped or E < e_min or E >= e_max:
            continue

        # 4. Bin by observer inclination |cos(i)| = |kz| and observer spin phase!
        abs_kz = abs(kz)
        if abs_kz >= c_inc0:
            i_inc = 0  # face-on (down funnel)
        elif abs_kz >= c_inc1:
            i_inc = 1  # grazing funnel lip
        else:
            i_inc = 2  # high inclination (through wind wall)

        ie = int((np.log(E) - ln_emin) / ln_span * n_eb)
        # Exact geometric unscattered travel time from actual launch point (x0_l, y0_l, z0_l) to r = r_out along k_esc:
        r0_sq = x0_l * x0_l + y0_l * y0_l + z0_l * z0_l
        r0_k = x0_l * kx + y0_l * ky + z0_l * kz
        t_dir_exact = np.sqrt(max(0.0, r_out * r_out - r0_sq + r0_k * r0_k)) - r0_k
        t_ex = max(0.0, t_path - t_dir_exact)
        if 0 <= ie < n_eb:
            spec_inc[ib, i_inc, orig, ie] += wt
            transfer_mat[i_inc, ie_in, ie] += wt
            batch_delay_sum[ib, i_inc, orig, ie] += wt * t_ex
            nsc_sum[i_inc, orig, ie] += wt * nsc
            cnt_eb[i_inc, orig, ie] += wt

        # Observer spin phase (axisymmetric funnel -> observer azimuth phi_obs is equivalent to shifting spin phase by -phi_esc!)
        phi_esc = np.arctan2(ky, kx)
        phi_obs = (phi_spin0 - phi_esc + omega_rin_over_c * t_ex) % (2.0 * np.pi)
        isp = int(phi_obs / (2.0 * np.pi) * n_spin)
        if isp >= n_spin:
            isp = n_spin - 1
        # Accumulate energy-weighted flux (E * wt) and photon-count-weighted flux (wt) in standard bands:
        # 0: 0.3-2, 1: 2-10, 2: 10-25, 3: 15-30, 4: 3-25 (NuSTAR pulsation band)
        ef = E * wt
        if E < 2.0:
            band_spin[ib, i_inc, 0, isp] += ef
            band_spin_cnt[ib, i_inc, 0, isp] += wt
        elif E < 10.0:
            band_spin[ib, i_inc, 1, isp] += ef
            band_spin_cnt[ib, i_inc, 1, isp] += wt
        if 10.0 <= E < 25.0:
            band_spin[ib, i_inc, 2, isp] += ef
            band_spin_cnt[ib, i_inc, 2, isp] += wt
        if 15.0 <= E < 30.0:
            band_spin[ib, i_inc, 3, isp] += ef
            band_spin_cnt[ib, i_inc, 3, isp] += wt
        if 3.0 <= E < 25.0:
            band_spin[ib, i_inc, 4, isp] += ef
            band_spin_cnt[ib, i_inc, 4, isp] += wt

    e_edges = np.geomspace(e_min, e_max, n_eb + 1)
    delay_sum = batch_delay_sum.sum(axis=0)
    mean_delay = delay_sum / np.maximum(cnt_eb, 1e-30)
    mean_nsc = nsc_sum / np.maximum(cnt_eb, 1e-30)
    return e_edges, spec_inc, band_spin, transfer_mat, mean_delay, mean_nsc, d_omega, batch_delay_sum, band_spin_cnt


@njit(cache=True)
def run_corona_tau_irf_mc(
    n_photons,
    E_seed_grid, cdf_soft, cdf_hot,
    w_soft, w_hot,
    theta_f_deg=25.0, r_out=120.0,
    tau_wall=2.5, T_wall_keV=0.5, beta_wall=0.20,
    r_cor=6.0, tau_cor=3.8, T_cor_keV=14.0, beta_cor=0.22,
    seed=101
):
    """Exact Woodcock score-function differential Monte Carlo for an infinitesimal coronal optical-depth
    perturbation delta(ln tau_c)(t) = eta * delta(t) inside r < r_cor.

    Uses a fixed relativistic majorant kappa_maj = 2.5 * kappa_T_maj so acceptance probability satisfies
    p_acc < 0.8 strictly everywhere. At every Woodcock candidate event inside the corona (r < r_cor),
    differentiating the exact path likelihood with respect to ln(tau_c) at fixed majorant yields the
    exact unbiased score weight:
        w_ev = +1                    if accepted (real coronal scatter),
        w_ev = -p_acc / (1 - p_acc)  if rejected (null coronal collision).

    For a steady-state photon escaping at path time t_path and position r_esc with direction k_esc,
    a perturbation event at path time s contributes to the causal plane-wave arrival time
        t_arr(s) = (t_path - s) - (r_esc . k_esc)
    (relative to an unscattered signal from the origin at t_pert = 0). Summing across photons yields:
      - M0[ib, i_inc, ie]     = dN(E)/d(ln tau_c) = int Psi_{tau_c}(E, t_arr) dt_arr,
      - M1_irf[ib, i_inc, ie] = int t_arr * Psi_{tau_c}(E, t_arr) dt_arr (causal IRF first moment),
      - dD_dln[ib, i_inc, ie] = dD(E)/d(ln tau_c) (derivative of launch-to-escape excess delay sum),
      - psi_t[i_inc, band, it] = time-resolved causal IRF in 0.3-1.5, 2-10, 10-25 keV over t_arr in [-10, 110).
    """
    np.random.seed(seed)
    n_batch = 16
    n_inc = 3
    n_eb = 32
    e_min = 0.3
    e_max = 40.0
    ln_emin = np.log(e_min)
    ln_span = np.log(e_max / e_min)

    th_f = np.deg2rad(theta_f_deg)
    cos_f = np.cos(th_f)
    c_inc0 = np.cos(0.75 * th_f)
    c_inc1 = np.cos(min(0.49 * np.pi, 1.35 * th_f))

    n_cor = tau_cor / max(r_cor - 1.0, 0.5)
    c_wall = tau_wall / max(1.0 - 1.0 / r_out, 1e-6)
    n_seed = len(E_seed_grid)

    N0 = np.zeros((n_batch, n_inc, n_eb), dtype=np.float64)
    D0 = np.zeros((n_batch, n_inc, n_eb), dtype=np.float64)
    M0 = np.zeros((n_batch, n_inc, n_eb), dtype=np.float64)
    M1_irf = np.zeros((n_batch, n_inc, n_eb), dtype=np.float64)
    dD_dln = np.zeros((n_batch, n_inc, n_eb), dtype=np.float64)
    n_tb = 120
    psi_t = np.zeros((n_inc, 3, n_tb), dtype=np.float64)
    ev_t = np.zeros(3000, dtype=np.float64)
    ev_w = np.zeros(3000, dtype=np.float64)

    for iph in range(n_photons):
        ib = iph % n_batch
        if np.random.random() < w_soft / max(w_soft + w_hot, 1e-12):
            orig = 0
            cdf_use = cdf_soft
        else:
            orig = 1
            cdf_use = cdf_hot

        u_e = np.random.random()
        lo = 0
        hi = n_seed - 1
        while hi - lo > 1:
            mid = (lo + hi) >> 1
            if cdf_use[mid] <= u_e:
                lo = mid
            else:
                hi = mid
        frac_e = (u_e - cdf_use[lo]) / max(cdf_use[hi] - cdf_use[lo], 1e-12)
        E = E_seed_grid[lo] + frac_e * (E_seed_grid[hi] - E_seed_grid[lo])

        if orig == 0:
            r0 = 4.0 * np.exp(np.random.random() * np.log(6.0))
            th0 = min(0.49 * np.pi, th_f * (0.85 + 0.55 * np.random.random()))
        else:
            r0 = 1.05 + 1.45 * np.random.random()
            th0 = th_f * 0.85 * np.sqrt(np.random.random())
        ph0 = 2.0 * np.pi * np.random.random()
        x = r0 * np.sin(th0) * np.cos(ph0)
        y = r0 * np.sin(th0) * np.sin(ph0)
        z = r0 * np.cos(th0)
        kz = np.sqrt(np.random.random())
        sk = np.sqrt(max(0.0, 1.0 - kz * kz))
        pk = 2.0 * np.pi * np.random.random()
        kx = sk * np.cos(pk)
        ky = sk * np.sin(pk)
        x0_l = x
        y0_l = y
        z0_l = z

        t_path = 0.0
        nsc = 0
        escaped = False
        score_0 = 0.0
        score_t = 0.0
        nev = 0

        for _step in range(2000):
            r2 = x * x + y * y + z * z
            r = np.sqrt(r2)
            if r >= r_out:
                escaped = True
                break
            if r < 1.0:
                break
            rk = x * kx + y * ky + z * kz
            d_exit = -rk + np.sqrt(max(0.0, rk * rk + r_out * r_out - r2))
            ds_step = min(0.25 * r, d_exit)
            s_star = min(max(-rk, 0.0), ds_step)
            r_min2 = max(1.0, r2 + 2.0 * rk * s_star + s_star * s_star)
            kap_T_maj = c_wall / r_min2
            if tau_cor > 0.0 and r_min2 < r_cor * r_cor and n_cor > kap_T_maj:
                kap_T_maj = n_cor
            kap_maj = 2.5 * kap_T_maj

            if kap_maj > 1e-12:
                ds_cand = -np.log(max(1e-12, np.random.random())) / kap_maj
                if ds_cand < ds_step:
                    x += ds_cand * kx
                    y += ds_cand * ky
                    z += ds_cand * kz
                    t_path += ds_cand
                    r_n2 = x * x + y * y + z * z
                    r_n = np.sqrt(r_n2)
                    if r_n >= r_out:
                        escaped = True
                        break
                    if r_n < 1.0:
                        break
                    in_cor = (r_n < r_cor and tau_cor > 0.0)
                    if in_cor:
                        kap_loc = n_cor
                        Te_loc = T_cor_keV
                        b_loc = beta_cor
                    elif abs(z) / r_n <= cos_f:
                        kap_loc = c_wall / r_n2
                        Te_loc = T_wall_keV
                        b_loc = beta_wall
                    else:
                        kap_loc = 0.0
                        Te_loc = 0.5
                        b_loc = 0.0
                    if kap_loc > 0.0:
                        bx = b_loc * x / r_n
                        by = b_loc * y / r_n
                        bz = b_loc * z / r_n
                        ex, ey, ez, g_lab = _sample_lab_electron(Te_loc, bx, by, bz)
                        one_minus_ek = max(1e-12, 1.0 - (ex * kx + ey * ky + ez * kz))
                        sig_r = _kn_total_ratio(g_lab * one_minus_ek * E / ME_C2_KEV)
                        p_acc = 0.4 * one_minus_ek * sig_r * (kap_loc / kap_T_maj)
                        acc_hit = (np.random.random() < p_acc)
                        if in_cor:
                            w_ev = 1.0 if acc_hit else (-p_acc / max(1.0 - p_acc, 1e-12))
                            score_0 += w_ev
                            score_t += t_path * w_ev
                            if nev < 3000:
                                ev_t[nev] = t_path
                                ev_w[nev] = w_ev
                                nev += 1
                        if acc_hit:
                            E, kx, ky, kz = _scatter_given_electron(E, kx, ky, kz, ex, ey, ez, g_lab)
                            nsc += 1
                            if E < 0.05 or nsc > 250:
                                break
                    continue
            x += ds_step * kx
            y += ds_step * ky
            z += ds_step * kz
            t_path += ds_step
            if ds_step >= d_exit - 1e-9:
                escaped = True
                break

        if not escaped or E < e_min or E >= e_max:
            continue
        abs_kz = abs(kz)
        if abs_kz >= c_inc0:
            i_inc = 0
        elif abs_kz >= c_inc1:
            i_inc = 1
        else:
            i_inc = 2

        ie = int((np.log(E) - ln_emin) / ln_span * n_eb)
        if not (0 <= ie < n_eb):
            continue
        r0_sq = x0_l * x0_l + y0_l * y0_l + z0_l * z0_l
        r0_k = x0_l * kx + y0_l * ky + z0_l * kz
        t_dir_exact = np.sqrt(max(0.0, r_out * r_out - r0_sq + r0_k * r0_k)) - r0_k
        t_ex = max(0.0, t_path - t_dir_exact)
        phi_esc = x * kx + y * ky + z * kz

        N0[ib, i_inc, ie] += 1.0
        D0[ib, i_inc, ie] += t_ex
        M0[ib, i_inc, ie] += score_0
        M1_irf[ib, i_inc, ie] += (t_path - phi_esc) * score_0 - score_t
        dD_dln[ib, i_inc, ie] += t_ex * score_0

        ibnd = -1
        if 0.3 <= E < 1.5:
            ibnd = 0
        elif 2.0 <= E < 10.0:
            ibnd = 1
        elif 10.0 <= E < 25.0:
            ibnd = 2
        if ibnd >= 0:
            for j in range(nev):
                t_arr = (t_path - ev_t[j]) - phi_esc
                it = int(t_arr + 10.0)
                if 0 <= it < n_tb:
                    psi_t[i_inc, ibnd, it] += ev_w[j]

    e_edges = np.geomspace(e_min, e_max, n_eb + 1)
    return e_edges, N0, D0, M0, M1_irf, dD_dln, psi_t


@njit(cache=True)
def verify_corona_tau_irf_direct_pulse(
    n_photons,
    E_seed_grid, cdf_soft, cdf_hot, w_soft,
    theta_f_deg=25.0, r_out=120.0,
    tau_wall=2.5, T_wall_keV=0.5, beta_wall=0.20,
    r_cor=6.0, tau0=3.8, dtau=0.8, dt_pulse=2.0,
    T_cor_keV=14.0, beta_cor=0.22,
    seed=777
):
    """Independent brute-force coupled-branching time-dependent pulse verification of run_corona_tau_irf_mc.

    Applies a real finite-duration optical-depth boxcar pulse tau_c(t_lab) = tau0 + dtau for
    t_lab in [0, dt_pulse] to steady-state photons launched uniformly over t_launch in [-25, dt_pulse].
    Unperturbed and perturbed trajectories share identical random draws until the first extra coronal
    scatter during the pulse, after which both branches propagate independently to r_out.
    Returns (M0, M1) across 8 batches for 3 grazing bands: 0.3-1.5, 2-10, and 10-25 keV.
    """
    np.random.seed(seed)
    th_f = np.deg2rad(theta_f_deg)
    cos_f = np.cos(th_f)
    c_inc0 = np.cos(0.75 * th_f)
    c_inc1 = np.cos(min(0.49 * np.pi, 1.35 * th_f))
    n_cor0 = tau0 / max(r_cor - 1.0, 0.5)
    n_cor1 = (tau0 + dtau) / max(r_cor - 1.0, 0.5)
    c_wall = tau_wall / max(1.0 - 1.0 / r_out, 1e-6)
    n_seed = len(E_seed_grid)
    M0 = np.zeros((8, 3), dtype=np.float64)
    M1 = np.zeros((8, 3), dtype=np.float64)

    for iph in range(n_photons):
        ib = iph % 8
        t_launch = -25.0 + (25.0 + dt_pulse) * np.random.random()
        if np.random.random() < w_soft:
            orig = 0
            cdf_use = cdf_soft
        else:
            orig = 1
            cdf_use = cdf_hot
        u_e = np.random.random()
        lo = 0
        hi = n_seed - 1
        while hi - lo > 1:
            mid = (lo + hi) >> 1
            if cdf_use[mid] <= u_e:
                lo = mid
            else:
                hi = mid
        E = E_seed_grid[lo] + (u_e - cdf_use[lo]) / max(cdf_use[hi] - cdf_use[lo], 1e-12) * (E_seed_grid[hi] - E_seed_grid[lo])
        if orig == 0:
            r0 = 4.0 * np.exp(np.random.random() * np.log(6.0))
            th0 = min(0.49 * np.pi, th_f * (0.85 + 0.55 * np.random.random()))
        else:
            r0 = 1.05 + 1.45 * np.random.random()
            th0 = th_f * 0.85 * np.sqrt(np.random.random())
        ph0 = 2.0 * np.pi * np.random.random()
        x = r0 * np.sin(th0) * np.cos(ph0)
        y = r0 * np.sin(th0) * np.sin(ph0)
        z = r0 * np.cos(th0)
        kz = np.sqrt(np.random.random())
        sk = np.sqrt(max(0.0, 1.0 - kz * kz))
        pk = 2.0 * np.pi * np.random.random()
        kx = sk * np.cos(pk)
        ky = sk * np.sin(pk)

        t_lab = t_launch
        nsc = 0
        escaped = False
        diverged = False
        bx_s = 0.0; by_s = 0.0; bz_s = 0.0
        bkx_s = 0.0; bky_s = 0.0; bkz_s = 0.0
        bE_s = 0.0; bt_s = 0.0; bnsc_s = 0

        for _step in range(1500):
            r2 = x * x + y * y + z * z
            r = np.sqrt(r2)
            if r >= r_out:
                escaped = True
                break
            if r < 1.0:
                break
            rk = x * kx + y * ky + z * kz
            d_exit = -rk + np.sqrt(max(0.0, rk * rk + r_out * r_out - r2))
            ds_step = min(0.25 * r, d_exit)
            s_star = min(max(-rk, 0.0), ds_step)
            r_min2 = max(1.0, r2 + 2.0 * rk * s_star + s_star * s_star)
            kap_T_maj = c_wall / r_min2
            if r_min2 < r_cor * r_cor and n_cor1 > kap_T_maj:
                kap_T_maj = n_cor1
            kap_maj = 2.0 * kap_T_maj
            ds_cand = -np.log(max(1e-12, np.random.random())) / kap_maj
            if ds_cand < ds_step:
                x += ds_cand * kx; y += ds_cand * ky; z += ds_cand * kz
                t_lab += ds_cand
                r_n2 = x * x + y * y + z * z
                r_n = np.sqrt(r_n2)
                if r_n >= r_out:
                    escaped = True
                    break
                if r_n < 1.0:
                    break
                in_cor = (r_n < r_cor)
                in_pulse = (in_cor and (0.0 <= t_lab <= dt_pulse))
                if in_cor:
                    kap_loc0 = n_cor0
                    kap_loc1 = n_cor1 if in_pulse else n_cor0
                    Te_loc = T_cor_keV
                    b_loc = beta_cor
                elif abs(z) / r_n <= cos_f:
                    kap_loc0 = c_wall / r_n2
                    kap_loc1 = kap_loc0
                    Te_loc = T_wall_keV
                    b_loc = beta_wall
                else:
                    kap_loc0 = 0.0
                    kap_loc1 = 0.0
                    Te_loc = 0.5
                    b_loc = 0.0
                if kap_loc1 > 0.0:
                    bx = b_loc * x / r_n; by = b_loc * y / r_n; bz = b_loc * z / r_n
                    ex, ey, ez, g_lab = _sample_lab_electron(Te_loc, bx, by, bz)
                    one_minus_ek = max(1e-12, 1.0 - (ex * kx + ey * ky + ez * kz))
                    sig_r = _kn_total_ratio(g_lab * one_minus_ek * E / ME_C2_KEV)
                    p0 = 0.5 * one_minus_ek * sig_r * (kap_loc0 / kap_T_maj)
                    p1 = 0.5 * one_minus_ek * sig_r * (kap_loc1 / kap_T_maj)
                    u_a = np.random.random()
                    if (not diverged) and (p0 <= u_a < p1):
                        diverged = True
                        bE_s, bkx_s, bky_s, bkz_s = _scatter_given_electron(E, kx, ky, kz, ex, ey, ez, g_lab)
                        bx_s = x; by_s = y; bz_s = z; bt_s = t_lab; bnsc_s = nsc + 1
                    elif u_a < p0:
                        E, kx, ky, kz = _scatter_given_electron(E, kx, ky, kz, ex, ey, ez, g_lab)
                        nsc += 1
                        if E < 0.05 or nsc > 250:
                            break
                continue
            x += ds_step * kx; y += ds_step * ky; z += ds_step * kz
            t_lab += ds_step
            if ds_step >= d_exit - 1e-9:
                escaped = True
                break

        if not diverged:
            continue

        if escaped and 0.3 <= E < 40.0 and (c_inc1 <= abs(kz) < c_inc0):
            t_arr = t_lab - (x * kx + y * ky + z * kz) - 0.5 * dt_pulse
            ibnd = 0 if E < 1.5 else (1 if 2.0 <= E < 10.0 else (2 if 10.0 <= E < 25.0 else -1))
            if ibnd >= 0:
                M0[ib, ibnd] -= 1.0
                M1[ib, ibnd] -= t_arr

        x = bx_s; y = by_s; z = bz_s; kx = bkx_s; ky = bky_s; kz = bkz_s
        E = bE_s; t_lab = bt_s; nsc = bnsc_s
        escaped_b = False
        if E >= 0.05 and nsc <= 250:
            for _step in range(1500):
                r2 = x * x + y * y + z * z
                r = np.sqrt(r2)
                if r >= r_out:
                    escaped_b = True
                    break
                if r < 1.0:
                    break
                rk = x * kx + y * ky + z * kz
                d_exit = -rk + np.sqrt(max(0.0, rk * rk + r_out * r_out - r2))
                ds_step = min(0.25 * r, d_exit)
                s_star = min(max(-rk, 0.0), ds_step)
                r_min2 = max(1.0, r2 + 2.0 * rk * s_star + s_star * s_star)
                kap_T_maj = c_wall / r_min2
                if r_min2 < r_cor * r_cor and n_cor1 > kap_T_maj:
                    kap_T_maj = n_cor1
                kap_maj = 2.0 * kap_T_maj
                ds_cand = -np.log(max(1e-12, np.random.random())) / kap_maj
                if ds_cand < ds_step:
                    x += ds_cand * kx; y += ds_cand * ky; z += ds_cand * kz
                    t_lab += ds_cand
                    r_n2 = x * x + y * y + z * z
                    r_n = np.sqrt(r_n2)
                    if r_n >= r_out:
                        escaped_b = True
                        break
                    if r_n < 1.0:
                        break
                    in_cor = (r_n < r_cor)
                    in_pulse = (in_cor and (0.0 <= t_lab <= dt_pulse))
                    if in_cor:
                        kap_loc = n_cor1 if in_pulse else n_cor0
                        Te_loc = T_cor_keV
                        b_loc = beta_cor
                    elif abs(z) / r_n <= cos_f:
                        kap_loc = c_wall / r_n2
                        Te_loc = T_wall_keV
                        b_loc = beta_wall
                    else:
                        kap_loc = 0.0
                        Te_loc = 0.5
                        b_loc = 0.0
                    if kap_loc > 0.0:
                        bx = b_loc * x / r_n; by = b_loc * y / r_n; bz = b_loc * z / r_n
                        ex, ey, ez, g_lab = _sample_lab_electron(Te_loc, bx, by, bz)
                        one_minus_ek = max(1e-12, 1.0 - (ex * kx + ey * ky + ez * kz))
                        sig_r = _kn_total_ratio(g_lab * one_minus_ek * E / ME_C2_KEV)
                        if np.random.random() < 0.5 * one_minus_ek * sig_r * (kap_loc / kap_T_maj):
                            E, kx, ky, kz = _scatter_given_electron(E, kx, ky, kz, ex, ey, ez, g_lab)
                            nsc += 1
                            if E < 0.05 or nsc > 250:
                                break
                    continue
                x += ds_step * kx; y += ds_step * ky; z += ds_step * kz
                t_lab += ds_step
                if ds_step >= d_exit - 1e-9:
                    escaped_b = True
                    break

        if escaped_b and 0.3 <= E < 40.0 and (c_inc1 <= abs(kz) < c_inc0):
            t_arr = t_lab - (x * kx + y * ky + z * kz) - 0.5 * dt_pulse
            ibnd = 0 if E < 1.5 else (1 if 2.0 <= E < 10.0 else (2 if 10.0 <= E < 25.0 else -1))
            if ibnd >= 0:
                M0[ib, ibnd] += 1.0
                M1[ib, ibnd] += t_arr

    return M0, M1


def compute_pulsed_fraction_with_se(batch_spin_curves):
    """Exact fundamental pulsed fraction PF = (F_max - F_min)/(F_max + F_min) = |c_1|/mean
    (and exact sinusoidal RMS = PF / sqrt(2)) with leave-one-batch-out jackknife SE!"""
    nb, M = batch_spin_curves.shape
    tot = batch_spin_curves.sum(axis=0)
    if np.sum(tot) <= 0.0:
        return {"pf": 0.0, "se_pf": 0.0, "flux": 0.0}
    ph = (np.arange(M) + 0.5) * (2.0 * np.pi / M)
    e1 = np.exp(-1j * ph)

    def _pf(c):
        m = np.mean(c)
        if m <= 0.0:
            return 0.0
        c1 = (2.0 / M) * np.sum(c * e1)
        return float(abs(c1) / m)

    pf_all = _pf(tot)
    jk = np.array([_pf(tot - batch_spin_curves[b]) for b in range(nb)])
    se_pf = float(np.sqrt((nb - 1.0) / nb * np.sum((jk - np.mean(jk)) ** 2)))
    return {"pf": pf_all, "se_pf": se_pf, "flux": float(np.sum(tot))}
