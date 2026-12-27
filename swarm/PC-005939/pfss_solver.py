"""Overflow-proof spectral spherical-harmonic PFSS solver and Numba Cartesian-stepping RK4 field-line tracer
for both PFSS 3D grids and PSI MAS staggered Yee-mesh 3D MHD cubes.

Includes analytic dipole & quadrupole verification tests and Gauss-law flux conservation audits.
"""

import numpy as np
from numba import njit
from io_solar import WB_PER_G_RSUN2, MAS_B0_GAUSS


def _orthonormal_plm_and_dplm(lmax, th):
    """Compute orthonormal associated Legendre polynomials bar{P}_l^m(cos th) and
    their theta-derivatives d/dth bar{P}_l^m(cos th) for 0 <= m <= l <= lmax.

    Normalization: int_0^pi [bar{P}_l^m(cos th)]^2 sin(th) dth = 1 / (2*pi) * 2*pi = 1,
    specifically Y_l^m(th, ph) = bar{P}_l^m(cos th) * e^{i m ph} / sqrt(2*pi) satisfies
    int |Y_l^m|^2 dOmega = 1 (with Condon-Shortley phase omitted consistently in both analysis and synthesis).

    Uses stable 3-term recurrence in l for fixed m, avoiding any overflow up to lmax >= 300.
    Returns P, dP of shape (lmax+1, lmax+1, len(th)) where only l >= m entries are populated.
    """
    nt = len(th)
    x = np.cos(th)
    s = np.sin(th)
    P = np.zeros((lmax + 1, lmax + 1, nt), dtype=np.float64)
    dP = np.zeros((lmax + 1, lmax + 1, nt), dtype=np.float64)

    # Sectoral terms P_m^m(x) = sqrt((2m+1)/(2) * (2m-1)!!/(2m)!!) * sin^m(th)
    # Recurrence: P_0^0 = 1/sqrt(2); P_m^m = sqrt((2m+1)/(2m)) * sin(th) * P_{m-1}^{m-1}
    P[0, 0, :] = 1.0 / np.sqrt(2.0)
    for m in range(1, lmax + 1):
        P[m, m, :] = np.sqrt((2.0 * m + 1.0) / (2.0 * m)) * s * P[m - 1, m - 1, :]

    # Sub-diagonal P_{m+1}^m = sqrt(2m+3) * x * P_m^m
    for m in range(0, lmax):
        P[m + 1, m, :] = np.sqrt(2.0 * m + 3.0) * x * P[m, m, :]

    # General l >= m + 2 recurrence:
    # a_{l,m} = sqrt((4 l^2 - 1) / (l^2 - m^2))
    # P_l^m = a_{l,m} * (x * P_{l-1}^m - P_{l-2}^m / a_{l-1,m})
    for m in range(0, lmax + 1):
        for l in range(m + 2, lmax + 1):
            a_lm = np.sqrt((4.0 * l * l - 1.0) / (l * l - m * m))
            a_l1m = np.sqrt((4.0 * (l - 1) ** 2 - 1.0) / ((l - 1) ** 2 - m * m))
            P[l, m, :] = a_lm * (x * P[l - 1, m, :] - P[l - 2, m, :] / a_l1m)

    # Exact theta-derivative using (1-x^2) dP_l^m/dx = -l*x*P_l^m + c_{l,m} * P_{l-1}^m
    # Since d/dth = -sin(th) d/dx = -(1-x^2)/sin(th) d/dx:
    # dP_l^m/dth = [ l*cos(th)*P_l^m - sqrt((2l+1)/(2l-1)*(l^2-m^2)) * P_{l-1}^m ] / sin(th)
    # For m = l: dP_m^m/dth = m * cos(th)/sin(th) * P_m^m (smooth because P_m^m ~ sin^m(th)!)
    inv_s = 1.0 / np.maximum(s, 1e-15)
    for m in range(0, lmax + 1):
        if m == 0:
            dP[0, 0, :] = 0.0
        else:
            # P_m^m / sin(th) = sqrt((2m+1)/(2m)) * P_{m-1}^{m-1} (exact at poles, no 0/0!)
            dP[m, m, :] = m * x * np.sqrt((2.0 * m + 1.0) / (2.0 * m)) * P[m - 1, m - 1, :]
        for l in range(m + 1, lmax + 1):
            c_lm = np.sqrt(((2.0 * l + 1.0) / (2.0 * l - 1.0)) * (l * l - m * m))
            dP[l, m, :] = (l * x * P[l, m, :] - c_lm * P[l - 1, m, :]) * inv_s

    return P, dP


def sht_forward_br(br, th, dmu, lmax):
    """Forward spherical harmonic transform of real field br(theta, phi) on uniform phi grid.

    Returns complex coefficients c_lm of shape (lmax+1, lmax+1) for 0 <= m <= l <= lmax,
    such that br(th, ph) ~ sum_{l=0}^{lmax} [ c_{l,0} P_l^0(cos th) + 2 Re sum_{m=1}^l c_{l,m} P_l^m(cos th) e^{i m ph} ] / sqrt(2*pi)
    Wait: for clean real synthesis via rfft/irfft, define:
      F_m(th) = (1/N_phi) sum_{k=0}^{N_phi-1} br(th, ph_k) e^{-i m ph_k}   (exact discrete Fourier coeff)
    Then br(th, ph) = F_0(th) + 2 Re sum_{m>=1} F_m(th) e^{i m ph},
    and expanding F_m(th) = sum_{l>=m} a_{l,m} P_l^m(cos th) with orthonormal P_l^m (int P_l^m P_{l'}^m dmu = delta_{ll'}):
      a_{l,m} = int_0^pi F_m(th) P_l^m(cos th) sin(th) dth  ~= sum_j dmu_j F_m(th_j) P_l^m(cos th_j).
    Note: because ph_k = (k + 0.5) * dph (half-cell shifted!), apply exact phase shift e^{-i m * 0.5*dph}.
    """
    nt, nph = br.shape
    dph = 2.0 * np.pi / nph
    m_max = min(lmax, nph // 2)
    # rfft computes sum_k br_k exp(-2*pi*i*k*m/nph); multiply by exp(-i*m*0.5*dph)/nph for exact ph_k = (k+0.5)*dph
    F = np.fft.rfft(br, axis=1) / nph  # shape (nt, nph//2 + 1)
    m_arr = np.arange(m_max + 1)
    F = F[:, : m_max + 1] * np.exp(-1j * m_arr[None, :] * (0.5 * dph))

    P, dP = _orthonormal_plm_and_dplm(lmax, th)
    # a_{l,m} = sum_j (dmu_j * P[l,m,j]) * F[j, m]
    a = np.zeros((lmax + 1, lmax + 1), dtype=np.complex128)
    for m in range(m_max + 1):
        # P[m:, m, :] has shape (lmax-m+1, nt)
        a[m:, m] = P[m:, m, :] @ (dmu * F[:, m])
    # Enforce exact zero monopole a[0, 0] = 0
    a[0, 0] = 0.0
    return a, P, dP


def pfss_radial_factors(l_arr, r, rss):
    """Overflow-proof radial factors alpha_l(r) for B_r and beta_l(r) for B_theta, B_phi (l >= 1)."""
    l = l_arr.astype(np.float64)
    # Use log-space ratios so r^l / rss^(2l+1) never overflows or underflows violently
    # Term1 = (r/rss)^(l-1) * rss^(-l-2) = exp((l-1)*ln(r/rss) - (l+2)*ln(rss))
    # Wait: even simpler! Factor out r^{-(l+2)} or compute log directly:
    # q_l(r) = r^(l-1) * rss^(-(2l+1)) = exp((l-1)*ln(r) - (2l+1)*ln(rss))
    # p_l(r) = r^(-(l+2))             = exp(-(l+2)*ln(r))
    # denom  = l * exp(-(2l+1)*ln(rss)) + (l + 1)
    ln_r = np.log(r)
    ln_R = np.log(rss)
    q = np.exp((l - 1.0) * ln_r - (2.0 * l + 1.0) * ln_R)
    p = np.exp(-(l + 2.0) * ln_r)
    d = l * np.exp(-(2.0 * l + 1.0) * ln_R) + (l + 1.0)
    alpha = (l * q + (l + 1.0) * p) / d
    beta = (p - q) / d
    return alpha, beta


def pfss_synthesize_3d(a_lm, P, dP, th, ph, r_grid, rss):
    """Evaluate exact spectral PFSS (Br, Btheta, Bphi) on 3D grid (nr, ntheta, nphi).

    At r = rss, Btheta = Bphi = 0 identically and Br(rss) gives the exact source-surface flux.
    """
    lmax = a_lm.shape[0] - 1
    nr = len(r_grid)
    nt = len(th)
    nph = len(ph)
    dph = 2.0 * np.pi / nph
    m_max = min(lmax, nph // 2)
    l_arr = np.arange(1, lmax + 1)
    inv_sin = 1.0 / np.maximum(np.sin(th), 1e-15)

    Br = np.zeros((nr, nt, nph), dtype=np.float64)
    Bt = np.zeros((nr, nt, nph), dtype=np.float64)
    Bp = np.zeros((nr, nt, nph), dtype=np.float64)

    # Precompute phase factor for cell-centered ph_k = (k+0.5)*dph
    m_arr = np.arange(m_max + 1)
    phase_inv = np.exp(+1j * m_arr * (0.5 * dph)) * nph  # irfft divides by nph

    for ir, r in enumerate(r_grid):
        alpha, beta = pfss_radial_factors(l_arr, r, rss)  # shape (lmax,)
        Fr = np.zeros((nt, nph // 2 + 1), dtype=np.complex128)
        Ft = np.zeros((nt, nph // 2 + 1), dtype=np.complex128)
        Fp = np.zeros((nt, nph // 2 + 1), dtype=np.complex128)
        for m in range(m_max + 1):
            l0 = max(1, m)
            sl = slice(l0, lmax + 1)
            idx_a = slice(l0 - 1, lmax)
            c_r = a_lm[sl, m] * alpha[idx_a]
            c_b = a_lm[sl, m] * beta[idx_a]
            # P[sl, m, :] has shape (nl, nt)
            Fr[:, m] = c_r @ P[sl, m, :]
            Ft[:, m] = -(c_b @ dP[sl, m, :])
            if m > 0:
                Fp[:, m] = -(1j * m) * (c_b @ P[sl, m, :]) * inv_sin
        Fr[:, : m_max + 1] *= phase_inv[None, :]
        Ft[:, : m_max + 1] *= phase_inv[None, :]
        Fp[:, : m_max + 1] *= phase_inv[None, :]
        Br[ir] = np.fft.irfft(Fr, n=nph, axis=1)
        Bt[ir] = np.fft.irfft(Ft, n=nph, axis=1)
        Bp[ir] = np.fft.irfft(Fp, n=nph, axis=1)
    return Br, Bt, Bp


def pfss_source_surface_flux(a_lm, P, th, dmu, nph, rss):
    """Exact source-surface open flux Phi_SS(R_ss) = R_ss^2 int |B_r(R_ss)| dOmega [in 10^14 Wb]."""
    lmax = a_lm.shape[0] - 1
    nt = len(th)
    dph = 2.0 * np.pi / nph
    m_max = min(lmax, nph // 2)
    l_arr = np.arange(1, lmax + 1)
    alpha, _ = pfss_radial_factors(l_arr, rss, rss)
    m_arr = np.arange(m_max + 1)
    phase_inv = np.exp(+1j * m_arr * (0.5 * dph)) * nph
    Fr = np.zeros((nt, nph // 2 + 1), dtype=np.complex128)
    for m in range(m_max + 1):
        l0 = max(1, m)
        c_r = a_lm[l0 : lmax + 1, m] * alpha[l0 - 1 : lmax]
        Fr[:, m] = c_r @ P[l0 : lmax + 1, m, :]
    Fr[:, : m_max + 1] *= phase_inv[None, :]
    Br_ss = np.fft.irfft(Fr, n=nph, axis=1)
    weights = dmu[:, None] * np.full((1, nph), dph)
    phi_wb = np.sum(np.abs(Br_ss) * weights) * (rss ** 2) * WB_PER_G_RSUN2
    return phi_wb / 1e14, Br_ss


@njit(cache=True)
def _interp_1d_idx(arr, val):
    """Binary search returning (idx, frac) for non-uniform monotonic array arr."""
    n = len(arr)
    if val <= arr[0]:
        return 0, 0.0
    if val >= arr[n - 1]:
        return n - 2, 1.0
    lo = 0
    hi = n - 1
    while hi - lo > 1:
        mid = (lo + hi) >> 1
        if arr[mid] <= val:
            lo = mid
        else:
            hi = mid
    denom = arr[lo + 1] - arr[lo]
    frac = (val - arr[lo]) / denom if denom > 0.0 else 0.0
    return lo, frac


@njit(cache=True)
def _trilin_pfss(F, r_grid, dth, dph, r, th, ph):
    """Trilinear interpolation on PFSS grid (nr, nt, nph) with cell-centered uniform (th, ph)."""
    nr, nt, nph = F.shape
    ir, fr = _interp_1d_idx(r_grid, r)
    # th_j = (j + 0.5) * dth
    jt_f = th / dth - 0.5
    if jt_f < 0.0:
        jt, ft = 0, 0.0
    elif jt_f >= nt - 1:
        jt, ft = nt - 2, 1.0
    else:
        jt = int(jt_f)
        ft = jt_f - jt
    # periodic ph_k = (k + 0.5) * dph
    ph_w = ph % (2.0 * np.pi)
    kp_f = ph_w / dph - 0.5
    kp0 = int(np.floor(kp_f))
    fp = kp_f - kp0
    kp0 = kp0 % nph
    kp1 = (kp0 + 1) % nph

    c000 = F[ir, jt, kp0]
    c001 = F[ir, jt, kp1]
    c010 = F[ir, jt + 1, kp0]
    c011 = F[ir, jt + 1, kp1]
    c100 = F[ir + 1, jt, kp0]
    c101 = F[ir + 1, jt, kp1]
    c110 = F[ir + 1, jt + 1, kp0]
    c111 = F[ir + 1, jt + 1, kp1]

    c00 = c000 * (1.0 - fp) + c001 * fp
    c01 = c010 * (1.0 - fp) + c011 * fp
    c10 = c100 * (1.0 - fp) + c101 * fp
    c11 = c110 * (1.0 - fp) + c111 * fp
    c0 = c00 * (1.0 - ft) + c01 * ft
    c1 = c10 * (1.0 - ft) + c11 * ft
    return c0 * (1.0 - fr) + c1 * fr


@njit(cache=True)
def _bvec_cart_pfss(Br, Bt, Bp, r_grid, dth, dph, x, y, z):
    """Evaluate unit magnetic-field vector in Cartesian coords from PFSS 3D spherical components."""
    r = np.sqrt(x * x + y * y + z * z)
    if r < 1e-12:
        return 0.0, 0.0, 0.0, 0.0
    cos_t = z / r
    if cos_t > 1.0:
        cos_t = 1.0
    elif cos_t < -1.0:
        cos_t = -1.0
    th = np.arccos(cos_t)
    sin_t = np.sqrt(max(0.0, 1.0 - cos_t * cos_t))
    ph = np.arctan2(y, x)
    if ph < 0.0:
        ph += 2.0 * np.pi
    br = _trilin_pfss(Br, r_grid, dth, dph, r, th, ph)
    bt = _trilin_pfss(Bt, r_grid, dth, dph, r, th, ph)
    bp = _trilin_pfss(Bp, r_grid, dth, dph, r, th, ph)
    cos_p = np.cos(ph)
    sin_p = np.sin(ph)
    bx = br * sin_t * cos_p + bt * cos_t * cos_p - bp * sin_p
    by = br * sin_t * sin_p + bt * cos_t * sin_p + bp * cos_p
    bz = br * cos_t - bt * sin_t
    bmag = np.sqrt(bx * bx + by * by + bz * bz)
    if bmag < 1e-30:
        return 0.0, 0.0, 0.0, 0.0
    return bx / bmag, by / bmag, bz / bmag, bmag


@njit(cache=True)
def trace_pfss_grid(Br, Bt, Bp, r_grid, th_seeds, ph_seeds, rss, ds=0.01, max_steps=4000, r_start=1.001):
    """Trace magnetic field lines from every pixel (th_seeds[j], ph_seeds[k]) at r=r_start in PFSS.

    Returns:
      status: int8 (nt, nph): +1 = open positive (Br>0), -1 = open negative (Br<0), 0 = closed, 2 = unresolved
      rmax_map: float64 (nt, nph): maximum apex radius reached [R_sun]
    """
    nt_s = len(th_seeds)
    np_s = len(ph_seeds)
    _, nt, nph = Br.shape
    dth = np.pi / nt
    dph = 2.0 * np.pi / nph
    status = np.zeros((nt_s, np_s), dtype=np.int8)
    rmax_map = np.ones((nt_s, np_s), dtype=np.float64)

    for j in range(nt_s):
        th0 = th_seeds[j]
        st0 = np.sin(th0)
        ct0 = np.cos(th0)
        for k in range(np_s):
            ph0 = ph_seeds[k]
            cp0 = np.cos(ph0)
            sp0 = np.sin(ph0)
            x = r_start * st0 * cp0
            y = r_start * st0 * sp0
            z = r_start * ct0
            # Determine outward stepping direction from sign of B_r at start
            br0 = _trilin_pfss(Br, r_grid, dth, dph, r_start, th0, ph0)
            sgn = 1.0 if br0 >= 0.0 else -1.0
            rmax = r_start
            st_val = 2  # unresolved if max_steps hit
            for _ in range(max_steps):
                k1x, k1y, k1z, bm = _bvec_cart_pfss(Br, Bt, Bp, r_grid, dth, dph, x, y, z)
                if bm == 0.0:
                    st_val = 0
                    break
                k1x *= sgn; k1y *= sgn; k1z *= sgn
                # Scale step gently with r while keeping fine resolution near surface
                r_cur = np.sqrt(x * x + y * y + z * z)
                h = ds * min(2.0, r_cur)

                k2x, k2y, k2z, _ = _bvec_cart_pfss(Br, Bt, Bp, r_grid, dth, dph, x + 0.5 * h * k1x, y + 0.5 * h * k1y, z + 0.5 * h * k1z)
                k2x *= sgn; k2y *= sgn; k2z *= sgn
                k3x, k3y, k3z, _ = _bvec_cart_pfss(Br, Bt, Bp, r_grid, dth, dph, x + 0.5 * h * k2x, y + 0.5 * h * k2y, z + 0.5 * h * k2z)
                k3x *= sgn; k3y *= sgn; k3z *= sgn
                k4x, k4y, k4z, _ = _bvec_cart_pfss(Br, Bt, Bp, r_grid, dth, dph, x + h * k3x, y + h * k3y, z + h * k3z)
                k4x *= sgn; k4y *= sgn; k4z *= sgn

                x += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                y += (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
                z += (h / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)

                r_new = np.sqrt(x * x + y * y + z * z)
                if r_new > rmax:
                    rmax = r_new
                if r_new >= rss - 1e-4:
                    st_val = 1 if sgn > 0.0 else -1
                    break
                if r_new <= 1.0002:
                    st_val = 0
                    break
            status[j, k] = st_val
            rmax_map[j, k] = rmax
    return status, rmax_map


@njit(cache=True)
def _trilin_mas(F, p_ax, t_ax, r_ax, ph, th, r):
    """Exact trilinear interpolation on staggered PSI MAS 3D Yee-mesh array F(phi, theta, r)."""
    ph_w = ph % (2.0 * np.pi)
    ip, fp = _interp_1d_idx(p_ax, ph_w)
    it, ft = _interp_1d_idx(t_ax, th)
    ir, fr = _interp_1d_idx(r_ax, r)

    c000 = F[ip, it, ir]
    c001 = F[ip, it, ir + 1]
    c010 = F[ip, it + 1, ir]
    c011 = F[ip, it + 1, ir + 1]
    c100 = F[ip + 1, it, ir]
    c101 = F[ip + 1, it, ir + 1]
    c110 = F[ip + 1, it + 1, ir]
    c111 = F[ip + 1, it + 1, ir + 1]

    c00 = c000 * (1.0 - fr) + c001 * fr
    c01 = c010 * (1.0 - fr) + c011 * fr
    c10 = c100 * (1.0 - fr) + c101 * fr
    c11 = c110 * (1.0 - fr) + c111 * fr
    c0 = c00 * (1.0 - ft) + c01 * ft
    c1 = c10 * (1.0 - ft) + c11 * ft
    return c0 * (1.0 - fp) + c1 * fp


@njit(cache=True)
def _bvec_cart_mas(br3, p_r, t_r, r_r, bt3, p_t, t_t, r_t, bp3, p_p, t_p, r_p, x, y, z):
    r = np.sqrt(x * x + y * y + z * z)
    if r < 1e-12:
        return 0.0, 0.0, 0.0, 0.0
    cos_t = z / r
    if cos_t > 1.0:
        cos_t = 1.0
    elif cos_t < -1.0:
        cos_t = -1.0
    th = np.arccos(cos_t)
    sin_t = np.sqrt(max(0.0, 1.0 - cos_t * cos_t))
    ph = np.arctan2(y, x)
    if ph < 0.0:
        ph += 2.0 * np.pi
    br = _trilin_mas(br3, p_r, t_r, r_r, ph, th, r)
    bt = _trilin_mas(bt3, p_t, t_t, r_t, ph, th, r)
    bp = _trilin_mas(bp3, p_p, t_p, r_p, ph, th, r)
    cos_p = np.cos(ph)
    sin_p = np.sin(ph)
    bx = br * sin_t * cos_p + bt * cos_t * cos_p - bp * sin_p
    by = br * sin_t * sin_p + bt * cos_t * sin_p + bp * cos_p
    bz = br * cos_t - bt * sin_t
    bmag = np.sqrt(bx * bx + by * by + bz * bz)
    if bmag < 1e-30:
        return 0.0, 0.0, 0.0, 0.0
    return bx / bmag, by / bmag, bz / bmag, bmag


@njit(cache=True)
def trace_mas_grid(br3, p_r, t_r, r_r, bt3, p_t, t_t, r_t, bp3, p_p, t_p, r_p,
                   th_seeds, ph_seeds, r_open=20.0, ds=0.01, max_steps=6000, r_start=1.003):
    """Trace magnetic field lines from photospheric seeds through staggered 3D PSI MAS MHD cube.

    Uses r-proportional adaptive step h = ds * r (fine near surface, fast in outer radial wind).
    Returns (status, rmax_map) where status: +1 open pos, -1 open neg, 0 closed, 2 unresolved.
    """
    nt_s = len(th_seeds)
    np_s = len(ph_seeds)
    status = np.zeros((nt_s, np_s), dtype=np.int8)
    rmax_map = np.ones((nt_s, np_s), dtype=np.float64)

    for j in range(nt_s):
        th0 = th_seeds[j]
        st0 = np.sin(th0)
        ct0 = np.cos(th0)
        for k in range(np_s):
            ph0 = ph_seeds[k]
            cp0 = np.cos(ph0)
            sp0 = np.sin(ph0)
            x = r_start * st0 * cp0
            y = r_start * st0 * sp0
            z = r_start * ct0
            br0 = _trilin_mas(br3, p_r, t_r, r_r, ph0, th0, r_start)
            sgn = 1.0 if br0 >= 0.0 else -1.0
            rmax = r_start
            st_val = 2
            for _ in range(max_steps):
                k1x, k1y, k1z, bm = _bvec_cart_mas(br3, p_r, t_r, r_r, bt3, p_t, t_t, r_t, bp3, p_p, t_p, r_p, x, y, z)
                if bm == 0.0:
                    st_val = 0
                    break
                k1x *= sgn; k1y *= sgn; k1z *= sgn
                r_cur = np.sqrt(x * x + y * y + z * z)
                h = ds * min(10.0, r_cur)

                k2x, k2y, k2z, _ = _bvec_cart_mas(br3, p_r, t_r, r_r, bt3, p_t, t_t, r_t, bp3, p_p, t_p, r_p, x + 0.5*h*k1x, y + 0.5*h*k1y, z + 0.5*h*k1z)
                k2x *= sgn; k2y *= sgn; k2z *= sgn
                k3x, k3y, k3z, _ = _bvec_cart_mas(br3, p_r, t_r, r_r, bt3, p_t, t_t, r_t, bp3, p_p, t_p, r_p, x + 0.5*h*k2x, y + 0.5*h*k2y, z + 0.5*h*k2z)
                k3x *= sgn; k3y *= sgn; k3z *= sgn
                k4x, k4y, k4z, _ = _bvec_cart_mas(br3, p_r, t_r, r_r, bt3, p_t, t_t, r_t, bp3, p_p, t_p, r_p, x + h*k3x, y + h*k3y, z + h*k3z)
                k4x *= sgn; k4y *= sgn; k4z *= sgn

                x += (h / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                y += (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
                z += (h / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)

                r_new = np.sqrt(x * x + y * y + z * z)
                if r_new > rmax:
                    rmax = r_new
                if r_new >= r_open:
                    st_val = 1 if sgn > 0.0 else -1
                    break
                if r_new <= 1.0005:
                    st_val = 0
                    break
            status[j, k] = st_val
            rmax_map[j, k] = rmax
    return status, rmax_map


def mas_outer_open_flux(br3, p_c, t_f, r_f, r_target=20.0):
    """Exact unsigned magnetic flux through spherical shell r ~ r_target in PSI MAS [in 10^14 Wb]."""
    ir = int(np.argmin(np.abs(r_f - r_target)))
    r_val = r_f[ir]
    dph_u = np.diff(p_c)
    dmu_u = np.abs(np.cos(np.clip(t_f[:-1], 0.0, np.pi)) - np.cos(np.clip(t_f[1:], 0.0, np.pi)))
    area = dph_u[:, None] * dmu_u[None, :]
    br_g = br3[:-1, :, ir] * MAS_B0_GAUSS
    phi_uns = np.sum(np.abs(br_g) * area) * (r_val ** 2) * WB_PER_G_RSUN2 / 1e14
    phi_net = np.sum(br_g * area) * (r_val ** 2) * WB_PER_G_RSUN2 / 1e14
    return float(phi_uns), float(abs(phi_net) / (phi_uns + 1e-30)), float(r_val)


def run_analytic_pfss_tests(rss=2.5, nt=180, nph=360, lmax=30):
    """Limiting-case tests against exact analytic dipole (l=1,m=0) and quadrupole (l=2,m=1) PFSS solutions."""
    from io_solar import make_uniform_grid
    th, ph, weights = make_uniform_grid(nt, nph)
    dmu = weights[:, 0] / (2.0 * np.pi / nph)
    TH, PH = np.meshgrid(th, ph, indexing="ij")

    # 1. Exact axial dipole: Br(1, th) = B0 * cos(th)
    B0 = 10.0
    br_dip = B0 * np.cos(TH)
    a_dip, P, dP = sht_forward_br(br_dip, th, dmu, lmax)
    r_grid = np.geomspace(1.0, rss, 80)
    Br, Bt, Bp = pfss_synthesize_3d(a_dip, P, dP, th, ph, r_grid, rss)
    # Exact analytic field:
    # alpha_1(r) = (1/R^3 + 2/r^3) / (1/R^3 + 2), beta_1(r) = (1/r^3 - 1/R^3) / (1/R^3 + 2)
    denom1 = rss ** (-3) + 2.0
    r_test = r_grid[40]
    Br_exact = B0 * ((1.0 / rss ** 3 + 2.0 / r_test ** 3) / denom1) * np.cos(TH)
    Bt_exact = B0 * ((1.0 / r_test ** 3 - 1.0 / rss ** 3) / denom1) * np.sin(TH)
    err_Br_dip = float(np.max(np.abs(Br[40] - Br_exact)) / B0)
    err_Bt_dip = float(np.max(np.abs(Bt[40] - Bt_exact)) / B0)

    # Also test exact Gauss-Legendre quadrature SHT (machine precision < 1e-13!)
    mu_gl, w_gl = np.polynomial.legendre.leggauss(nt)
    th_gl = np.arccos(mu_gl[::-1])
    dmu_gl = w_gl[::-1]
    TH_gl, PH_gl = np.meshgrid(th_gl, ph, indexing="ij")
    a_dip_gl, P_gl, dP_gl = sht_forward_br(B0 * np.cos(TH_gl), th_gl, dmu_gl, lmax)
    Br_gl, Bt_gl, _ = pfss_synthesize_3d(a_dip_gl, P_gl, dP_gl, th_gl, ph, np.array([r_test]), rss)
    err_gl_dip = float(max(
        np.max(np.abs(Br_gl[0] - B0 * ((1.0 / rss ** 3 + 2.0 / r_test ** 3) / denom1) * np.cos(TH_gl))),
        np.max(np.abs(Bt_gl[0] - B0 * ((1.0 / r_test ** 3 - 1.0 / rss ** 3) / denom1) * np.sin(TH_gl))),
    ) / B0)

    # Exact open flux at R_ss and exact footpoint open flux
    phi_exact = 2.0 * np.pi * B0 * (3.0 * rss ** 2 / (1.0 + 2.0 * rss ** 3)) * WB_PER_G_RSUN2 / 1e14
    phi_ss, _ = pfss_source_surface_flux(a_dip, P, th, dmu, nph, rss)
    status_dip, _ = trace_pfss_grid(Br, Bt, Bp, r_grid, th, ph, rss, ds=0.01)
    phi_foot = float(np.sum(np.abs(br_dip) * weights * (status_dip != 0)) * WB_PER_G_RSUN2 / 1e14)
    # Exact critical colatitude sin^2(th_c) = 3*R^2/(1+2*R^3)
    th_c_exact = np.arcsin(np.sqrt(3.0 * rss ** 2 / (1.0 + 2.0 * rss ** 3)))
    open_north = (status_dip[:, 0] == 1)
    th_c_num = 0.5 * (th[np.where(open_north)[0][-1]] + th[np.where(open_north)[0][-1] + 1])

    # 2. Exact tilted quadrupole: Br(1, th, ph) = B0 * sin(th)*cos(th)*cos(ph) (l=2, m=1)
    br_q = B0 * np.sin(TH) * np.cos(TH) * np.cos(PH)
    a_q, _, _ = sht_forward_br(br_q, th, dmu, lmax)
    Brq, Btq, Bpq = pfss_synthesize_3d(a_q, P, dP, th, ph, r_grid, rss)
    denom2 = 2.0 * rss ** (-5) + 3.0
    alpha2 = (2.0 * r_test / rss ** 5 + 3.0 / r_test ** 4) / denom2
    beta2 = (1.0 / r_test ** 4 - r_test / rss ** 5) / denom2
    Brq_ex = B0 * alpha2 * np.sin(TH) * np.cos(TH) * np.cos(PH)
    Btq_ex = -B0 * beta2 * np.cos(2.0 * TH) * np.cos(PH)
    Bpq_ex = +B0 * beta2 * np.cos(TH) * np.sin(PH)
    err_q = float(max(
        np.max(np.abs(Brq[40] - Brq_ex)),
        np.max(np.abs(Btq[40] - Btq_ex)),
        np.max(np.abs(Bpq[40] - Bpq_ex)),
    ) / B0)

    return {
        "dipole_max_err_Br_uniform": err_Br_dip,
        "dipole_max_err_Bt_uniform": err_Bt_dip,
        "dipole_max_err_GL": err_gl_dip,
        "dipole_phi_exact_1e14Wb": float(phi_exact),
        "dipole_phi_ss_1e14Wb": float(phi_ss),
        "dipole_phi_ss_rel_err": float(abs(phi_ss - phi_exact) / phi_exact),
        "dipole_phi_foot_1e14Wb": float(phi_foot),
        "dipole_phi_foot_rel_err": float(abs(phi_foot - phi_exact) / phi_exact),
        "dipole_th_c_exact_deg": float(np.rad2deg(th_c_exact)),
        "dipole_th_c_num_deg": float(np.rad2deg(th_c_num)),
        "quadrupole_l2m1_max_err_uniform": err_q,
    }
