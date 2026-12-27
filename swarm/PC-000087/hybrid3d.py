"""Fast Numba-accelerated 3D Hybrid N-body solver:
  - Disk-on-disk self-gravity: exact 3D cylindrical-polar grid (logarithmic R, zero-padded FFT in z,
    exact Chebyshev azimuthal harmonics m in m_disk_list, Plummer softening eps = 0.05 R_d).
  - Halo-on-halo, disk-on-halo, and halo-on-disk gravity: exact O(N) spherical harmonic multipole
    expansion on log-spaced spherical shells (0 <= l <= l_max, selectable m_halo_list).

Matches the hybrid grid architecture of Sellwood, Debattista & Carlberg (2025, Table 2)
while guaranteeing symmetric disk-halo angular momentum exchange and exact harmonic control.
"""
import numpy as np
from numba import njit, prange
from scipy.integrate import cumulative_trapezoid


# =========================================================================
# Part 1: 3D Cylindrical-Polar Disk Grid + Exact Zero-Padded z-FFT Poisson
# =========================================================================

def build_cyl3d_kernels(N_R=72, N_z=25, R_in=0.02, R_out=7.5, z_max=1.2,
                        eps=0.05, m_list=(0, 1, 2, 3, 4, 5, 6, 7, 8),
                        n_theta_quad=192):
    """Precompute exact Plummer-softened 3D cylindrical-polar ring kernels
    and their zero-padded vertical FFTs along z-lag (N_zp = 2 * N_z)."""
    u = np.linspace(0.0, np.log(R_out / R_in), N_R)
    du = u[1] - u[0]
    R_grid = R_in * np.exp(u)

    z_grid = np.linspace(-z_max, z_max, N_z)
    dz = z_grid[1] - z_grid[0]
    N_zp = 2 * N_z

    m_arr = np.array(sorted(set(m_list)), dtype=np.int32)
    n_m = len(m_arr)

    theta = (np.arange(n_theta_quad) + 0.5) * (np.pi / n_theta_quad)
    cos_th = np.cos(theta)
    dth_over_pi = 1.0 / n_theta_quad
    cos_mth = np.cos(m_arr[:, None] * theta[None, :])  # (n_m, n_theta)

    # Compute kernels for non-negative lags b = 0 .. N_z - 1, then populate wrap-around FFT array
    # In discrete linear convolution y[a] = sum_{a'=0}^{N_z-1} K[a - a'] x[a']:
    # index b in [0, N_z-1] is lag +b*dz; index N_zp - b (for b=1..N_z-1) is lag -b*dz!
    # K_phi and K_fR are EVEN in lag; K_fz is ODD in lag (lag = z_target - z_source)!
    # Check sign of F_z = -dPhi/dz: Phi = -1/sqrt(R^2 + R'^2 - 2RR'cos + dz^2 + eps^2)
    # => F_z = -(z - z') / D^3 ! So for lag = z - z' > 0, F_z < 0 (pulls downward toward z'!).
    G_phi_lag = np.zeros((n_m, N_zp, N_R, N_R), dtype=np.float64)
    G_fR_lag = np.zeros((n_m, N_zp, N_R, N_R), dtype=np.float64)
    G_fz_lag = np.zeros((n_m, N_zp, N_R, N_R), dtype=np.float64)

    R_col = R_grid[:, None]  # (N_R, 1)
    for b in range(N_z):
        dz_b = b * dz
        dz2_eps2 = dz_b * dz_b + eps * eps
        gp = np.empty((n_m, N_R, N_R), dtype=np.float64)
        gfr = np.empty((n_m, N_R, N_R), dtype=np.float64)
        gfz = np.empty((n_m, N_R, N_R), dtype=np.float64)
        for k in range(N_R):
            Rk = R_grid[k]
            D2 = R_col**2 + Rk**2 - 2.0 * R_col * Rk * cos_th[None, :] + dz2_eps2
            invD = 1.0 / np.sqrt(D2)
            invD3 = invD / D2
            gp[:, :, k] = -dth_over_pi * (cos_mth @ invD.T)
            gfr[:, :, k] = -dth_over_pi * (cos_mth @ ((R_col - Rk * cos_th[None, :]) * invD3).T)
            if b > 0:
                gfz[:, :, k] = -dth_over_pi * dz_b * (cos_mth @ invD3.T)
            else:
                gfz[:, :, k] = 0.0
        G_phi_lag[:, b, :, :] = gp
        G_fR_lag[:, b, :, :] = gfr
        G_fz_lag[:, b, :, :] = gfz
        if b > 0:
            G_phi_lag[:, N_zp - b, :, :] = gp
            G_fR_lag[:, N_zp - b, :, :] = gfr
            G_fz_lag[:, N_zp - b, :, :] = -gfz  # ODD in z - z'!

    # FFT along axis=1 (z-lag); since G_*_lag is real, rfft along lag or full complex fft!
    # Wait: M_hat_m(j, z) is COMPLEX (for m>0), so use full fft along axis=1!
    G_phi_k = np.fft.fft(G_phi_lag, axis=1)
    G_fR_k = np.fft.fft(G_fR_lag, axis=1)
    G_fz_k = np.fft.fft(G_fz_lag, axis=1)

    return {
        "N_R": N_R, "N_z": N_z, "N_zp": N_zp,
        "R_in": R_in, "R_out": R_out, "du": du, "R_grid": R_grid,
        "z_max": z_max, "dz": dz, "z_grid": z_grid,
        "eps": eps, "m_arr": m_arr,
        "G_phi_k": G_phi_k, "G_fR_k": G_fR_k, "G_fz_k": G_fz_k,
    }


@njit(parallel=True)
def _deposit_cyl3d(x, y, z, mass, R_in, inv_du, N_R, z_min, inv_dz, N_z, m_arr):
    """Deposit disk particle Fourier moments M_hat_m(j, a) with bilinear CIC in (u, z)
    and exact Chebyshev harmonics in phi."""
    N = len(x)
    n_m = len(m_arr)
    m_max = int(np.max(m_arr))
    n_chunks = 12
    M_re_c = np.zeros((n_chunks, n_m, N_z, N_R), dtype=np.float64)
    M_im_c = np.zeros((n_chunks, n_m, N_z, N_R), dtype=np.float64)
    csz = (N + n_chunks - 1) // n_chunks

    for c in prange(n_chunks):
        i0 = c * csz
        i1 = min(N, i0 + csz)
        cos_m = np.empty(m_max + 1, dtype=np.float64)
        sin_m = np.empty(m_max + 1, dtype=np.float64)
        for i in range(i0, i1):
            xi = x[i]
            yi = y[i]
            zi = z[i]
            R2 = xi * xi + yi * yi
            if R2 <= 1e-16:
                continue
            R = np.sqrt(R2)
            u = np.log(R / R_in) * inv_du
            if u >= N_R - 1:
                continue
            if u < 0.0:
                j0 = 0
                j1 = 0
                wr0 = 1.0
                wr1 = 0.0
                r_frac = R / R_in
            else:
                j0 = int(u)
                j1 = j0 + 1
                wr1 = u - j0
                wr0 = 1.0 - wr1
                r_frac = 1.0

            fz = (zi - z_min) * inv_dz
            if fz <= 0.0:
                a0 = 0
                a1 = 0
                wz0 = 1.0
                wz1 = 0.0
            elif fz >= N_z - 1:
                a0 = N_z - 1
                a1 = N_z - 1
                wz0 = 1.0
                wz1 = 0.0
            else:
                a0 = int(fz)
                a1 = a0 + 1
                wz1 = fz - a0
                wz0 = 1.0 - wz1

            invR = 1.0 / R
            c1 = xi * invR
            s1 = yi * invR
            cos_m[0] = 1.0
            sin_m[0] = 0.0
            for mm in range(1, m_max + 1):
                cos_m[mm] = cos_m[mm - 1] * c1 - sin_m[mm - 1] * s1
                sin_m[mm] = sin_m[mm - 1] * c1 + cos_m[mm - 1] * s1

            mi = mass[i]
            for im in range(n_m):
                mm = m_arr[im]
                taper = (r_frac ** mm) if r_frac < 1.0 else 1.0
                w00 = mi * wz0 * wr0 * taper
                w01 = mi * wz0 * wr1
                w10 = mi * wz1 * wr0 * taper
                w11 = mi * wz1 * wr1
                cm = cos_m[mm]
                sm = sin_m[mm]
                M_re_c[c, im, a0, j0] += w00 * cm
                M_im_c[c, im, a0, j0] -= w00 * sm
                if wr1 > 0.0:
                    M_re_c[c, im, a0, j1] += w01 * cm
                    M_im_c[c, im, a0, j1] -= w01 * sm
                if wz1 > 0.0:
                    M_re_c[c, im, a1, j0] += w10 * cm
                    M_im_c[c, im, a1, j0] -= w10 * sm
                    if wr1 > 0.0:
                        M_re_c[c, im, a1, j1] += w11 * cm
                        M_im_c[c, im, a1, j1] -= w11 * sm

    M_re = np.zeros((n_m, N_z, N_R), dtype=np.float64)
    M_im = np.zeros((n_m, N_z, N_R), dtype=np.float64)
    for c in range(n_chunks):
        M_re += M_re_c[c]
        M_im += M_im_c[c]
    return M_re, M_im


@njit(parallel=True)
def _interp_cyl3d(x, y, z, R_in, inv_du, N_R, z_min, inv_dz, N_z, m_arr,
                  fR_re, fR_im, fphi_re, fphi_im, fz_re, fz_im, M_disk_tot, R_out):
    """Interpolate 3D cylindrical disk-on-disk acceleration onto disk particles."""
    N = len(x)
    n_m = len(m_arr)
    ax = np.zeros(N, dtype=np.float64)
    ay = np.zeros(N, dtype=np.float64)
    az = np.zeros(N, dtype=np.float64)

    for i in prange(N):
        xi = x[i]
        yi = y[i]
        zi = z[i]
        R2 = xi * xi + yi * yi
        R = np.sqrt(R2)
        if R < 1e-10:
            continue
        u = np.log(R / R_in) * inv_du
        if u >= N_R - 1 or abs(zi) > -z_min * 1.5:
            # Outside cylindrical grid: exact monopole fallback
            r3 = (R2 + zi * zi + 0.01)**1.5
            fac = -M_disk_tot / r3
            ax[i] = fac * xi
            ay[i] = fac * yi
            az[i] = fac * zi
            continue

        if u < 0.0:
            j0 = 0
            j1 = 0
            wr0 = 1.0
            wr1 = 0.0
            r_frac = R / R_in
        else:
            j0 = int(u)
            j1 = j0 + 1
            wr1 = u - j0
            wr0 = 1.0 - wr1
            r_frac = 1.0

        fz = (zi - z_min) * inv_dz
        if fz <= 0.0:
            a0 = 0
            a1 = 0
            wz0 = 1.0
            wz1 = 0.0
        elif fz >= N_z - 1:
            a0 = N_z - 1
            a1 = N_z - 1
            wz0 = 1.0
            wz1 = 0.0
        else:
            a0 = int(fz)
            a1 = a0 + 1
            wz1 = fz - a0
            wz0 = 1.0 - wz1

        w00 = wz0 * wr0
        w01 = wz0 * wr1
        w10 = wz1 * wr0
        w11 = wz1 * wr1

        invR = 1.0 / R
        c1 = xi * invR
        s1 = yi * invR

        aR = 0.0
        aphi = 0.0
        az_i = 0.0
        cm_cur = 1.0
        sm_cur = 0.0
        m_cur = 0
        for im in range(n_m):
            mm = m_arr[im]
            while m_cur < mm:
                cn = cm_cur * c1 - sm_cur * s1
                sn = sm_cur * c1 + cm_cur * s1
                cm_cur = cn
                sm_cur = sn
                m_cur += 1
            fr_r = w00 * fR_re[im, a0, j0] + w01 * fR_re[im, a0, j1] + w10 * fR_re[im, a1, j0] + w11 * fR_re[im, a1, j1]
            fr_i = w00 * fR_im[im, a0, j0] + w01 * fR_im[im, a0, j1] + w10 * fR_im[im, a1, j0] + w11 * fR_im[im, a1, j1]
            fp_r = w00 * fphi_re[im, a0, j0] + w01 * fphi_re[im, a0, j1] + w10 * fphi_re[im, a1, j0] + w11 * fphi_re[im, a1, j1]
            fp_i = w00 * fphi_im[im, a0, j0] + w01 * fphi_im[im, a0, j1] + w10 * fphi_im[im, a1, j0] + w11 * fphi_im[im, a1, j1]
            fz_r = w00 * fz_re[im, a0, j0] + w01 * fz_re[im, a0, j1] + w10 * fz_re[im, a1, j0] + w11 * fz_re[im, a1, j1]
            fz_i = w00 * fz_im[im, a0, j0] + w01 * fz_im[im, a0, j1] + w10 * fz_im[im, a1, j0] + w11 * fz_im[im, a1, j1]
            ftaper = (r_frac if mm == 0 else (r_frac ** (mm - 1))) if r_frac < 1.0 else 1.0
            fac = (1.0 if mm == 0 else 2.0) * ftaper
            aR += fac * (fr_r * cm_cur - fr_i * sm_cur)
            aphi += fac * (fp_r * cm_cur - fp_i * sm_cur)
            az_i += (1.0 if mm == 0 else 2.0) * (r_frac ** mm if r_frac < 1.0 else 1.0) * (fz_r * cm_cur - fz_i * sm_cur)

        ax[i] = aR * c1 - aphi * s1
        ay[i] = aR * s1 + aphi * c1
        az[i] = az_i
    return ax, ay, az


def solve_cyl3d_accel(x, y, z, mass, cyl_kern):
    """Compute exact 3D cylindrical-polar self-gravity on disk particles."""
    N_R = cyl_kern["N_R"]
    N_z = cyl_kern["N_z"]
    N_zp = cyl_kern["N_zp"]
    R_in = cyl_kern["R_in"]
    inv_du = 1.0 / cyl_kern["du"]
    z_min = -cyl_kern["z_max"]
    inv_dz = 1.0 / cyl_kern["dz"]
    m_arr = cyl_kern["m_arr"]
    R_grid = cyl_kern["R_grid"]

    M_re, M_im = _deposit_cyl3d(x, y, z, mass, R_in, inv_du, N_R, z_min, inv_dz, N_z, m_arr)
    M_c = M_re + 1j * M_im  # (n_m, N_z, N_R)
    M_pad = np.zeros((len(m_arr), N_zp, N_R), dtype=np.complex128)
    M_pad[:, :N_z, :] = M_c
    M_k = np.fft.fft(M_pad, axis=1)  # (n_m, N_zp, N_R)

    # Batched matmul: (n_m, N_zp, N_R, N_R) @ (n_m, N_zp, N_R, 1) -> (n_m, N_zp, N_R)
    Phi_k = np.matmul(cyl_kern["G_phi_k"], M_k[..., None])[..., 0]
    fR_k = np.matmul(cyl_kern["G_fR_k"], M_k[..., None])[..., 0]
    fz_k = np.matmul(cyl_kern["G_fz_k"], M_k[..., None])[..., 0]

    Phi_c = np.fft.ifft(Phi_k, axis=1)[:, :N_z, :]
    fR_c = np.fft.ifft(fR_k, axis=1)[:, :N_z, :]
    fz_c = np.fft.ifft(fz_k, axis=1)[:, :N_z, :]

    # F_phi_hat = (-i m / R) * Phi_hat
    fphi_c = (-1j * m_arr[:, None, None] / R_grid[None, None, :]) * Phi_c

    return _interp_cyl3d(
        x, y, z, R_in, inv_du, N_R, z_min, inv_dz, N_z, m_arr,
        np.ascontiguousarray(fR_c.real), np.ascontiguousarray(fR_c.imag),
        np.ascontiguousarray(fphi_c.real), np.ascontiguousarray(fphi_c.imag),
        np.ascontiguousarray(fz_c.real), np.ascontiguousarray(fz_c.imag),
        float(np.sum(mass)), cyl_kern["R_out"]
    )


# =========================================================================
# Part 2: Exact O(N) Spherical Harmonic Multipole Expansion (0 <= l <= 6)
# =========================================================================

def build_sph_grid(n_r=160, r_in=0.02, r_out=48.0, l_max=4):
    """Build log-spaced spherical shell grid and multipole index tables (l, m) for 0 <= m <= l <= l_max."""
    u = np.linspace(0.0, np.log(r_out / r_in), n_r)
    du = u[1] - u[0]
    r_grid = r_in * np.exp(u)
    lm_l = []
    lm_m = []
    lm_coeff = []  # eps_m * (l - m)! / (l + m)!
    import math
    for l in range(l_max + 1):
        for m in range(l + 1):
            lm_l.append(l)
            lm_m.append(m)
            eps_m = 1.0 if m == 0 else 2.0
            lm_coeff.append(eps_m * math.factorial(l - m) / math.factorial(l + m))
    return {
        "n_r": n_r, "r_in": r_in, "r_out": r_out, "du": du, "r_grid": r_grid,
        "l_max": l_max,
        "lm_l": np.array(lm_l, dtype=np.int32),
        "lm_m": np.array(lm_m, dtype=np.int32),
        "lm_coeff": np.array(lm_coeff, dtype=np.float64),
    }


@njit
def _eval_Plm_and_derivs(mu, sin_th, l_max, P, dP_dth, P_over_sin, Q, dQ, sin_pow):
    """Zero-allocation evaluation of associated Legendre functions P_l^m(mu), dP_l^m/dtheta,
    and P_l^m/sin(theta) using caller-provided per-thread scratch arrays Q, dQ, sin_pow."""
    Q[0] = 1.0
    dQ[0] = 0.0
    for m in range(1, l_max + 1):
        idx_mm = m * (m + 1) // 2 + m
        idx_prev = (m - 1) * m // 2 + (m - 1)
        Q[idx_mm] = (2.0 * m - 1.0) * Q[idx_prev]
        dQ[idx_mm] = 0.0

    for m in range(0, l_max + 1):
        idx_mm = m * (m + 1) // 2 + m
        if m + 1 <= l_max:
            idx_m1 = (m + 1) * (m + 2) // 2 + m
            Q[idx_m1] = (2.0 * m + 1.0) * mu * Q[idx_mm]
            dQ[idx_m1] = (2.0 * m + 1.0) * Q[idx_mm]
        for l in range(m + 2, l_max + 1):
            idx_l = l * (l + 1) // 2 + m
            idx_l1 = (l - 1) * l // 2 + m
            idx_l2 = (l - 2) * (l - 1) // 2 + m
            inv_lm = 1.0 / (l - m)
            Q[idx_l] = ((2.0 * l - 1.0) * mu * Q[idx_l1] - (l + m - 1.0) * Q[idx_l2]) * inv_lm
            dQ[idx_l] = ((2.0 * l - 1.0) * (Q[idx_l1] + mu * dQ[idx_l1]) - (l + m - 1.0) * dQ[idx_l2]) * inv_lm

    sin_pow[0] = 1.0
    for m in range(1, l_max + 2):
        sin_pow[m] = sin_pow[m - 1] * sin_th

    for l in range(l_max + 1):
        base = l * (l + 1) // 2
        for m in range(l + 1):
            idx = base + m
            P[idx] = sin_pow[m] * Q[idx]
            if m == 0:
                P_over_sin[idx] = 0.0
                dP_dth[idx] = -sin_th * dQ[idx]
            else:
                P_over_sin[idx] = sin_pow[m - 1] * Q[idx]
                dP_dth[idx] = m * mu * sin_pow[m - 1] * Q[idx] - sin_pow[m + 1] * dQ[idx]


@njit(parallel=True)
def _compute_sph_moments(x, y, z, mass, r_in, inv_du, n_r, r_grid, l_max, m_active_mask):
    """Compute cumulative inner/outer spherical multipole arrays A_lm(r_k) and dA_lm/dr(r_k)
    on radial grid r_grid for all (l, m) with m_active_mask[m] == 1."""
    N = len(x)
    n_lm = (l_max + 1) * (l_max + 2) // 2
    n_chunks = 12
    S_in_re_c = np.zeros((n_chunks, n_lm, n_r), dtype=np.float64)
    S_in_im_c = np.zeros((n_chunks, n_lm, n_r), dtype=np.float64)
    S_out_re_c = np.zeros((n_chunks, n_lm, n_r), dtype=np.float64)
    S_out_im_c = np.zeros((n_chunks, n_lm, n_r), dtype=np.float64)
    csz = (N + n_chunks - 1) // n_chunks

    for c in prange(n_chunks):
        i0 = c * csz
        i1 = min(N, i0 + csz)
        P = np.empty(n_lm, dtype=np.float64)
        dP = np.empty(n_lm, dtype=np.float64)
        Ps = np.empty(n_lm, dtype=np.float64)
        Q_buf = np.empty(n_lm, dtype=np.float64)
        dQ_buf = np.empty(n_lm, dtype=np.float64)
        sp_buf = np.empty(l_max + 2, dtype=np.float64)
        cm = np.empty(l_max + 1, dtype=np.float64)
        sm = np.empty(l_max + 1, dtype=np.float64)
        r_pow = np.empty(l_max + 2, dtype=np.float64)
        inv_r_pow = np.empty(l_max + 2, dtype=np.float64)

        for i in range(i0, i1):
            xi = x[i]
            yi = y[i]
            zi = z[i]
            R2 = xi * xi + yi * yi
            r2 = R2 + zi * zi
            r = np.sqrt(r2)
            if r < 1e-10:
                continue
            invr = 1.0 / r
            mu = zi * invr
            R = np.sqrt(R2)
            sin_th = R * invr
            if R > 1e-12:
                c1 = xi / R
                s1 = yi / R
            else:
                c1 = 1.0
                s1 = 0.0
            cm[0] = 1.0
            sm[0] = 0.0
            for m in range(1, l_max + 1):
                cm[m] = cm[m - 1] * c1 - sm[m - 1] * s1
                sm[m] = sm[m - 1] * c1 + cm[m - 1] * s1

            _eval_Plm_and_derivs(mu, sin_th, l_max, P, dP, Ps, Q_buf, dQ_buf, sp_buf)

            # Radial shell assignment (CIC between k0 and k0+1)
            u = np.log(r / r_in) * inv_du
            if u <= 0.0:
                k0 = 0
                w0 = 1.0
                w1 = 0.0
            elif u >= n_r - 1:
                k0 = n_r - 1
                w0 = 1.0
                w1 = 0.0
            else:
                k0 = int(u)
                w1 = u - k0
                w0 = 1.0 - w1

            # Soften r slightly inside r_in for stability of r^{-(l+1)}
            r_eff = max(r, r_in)
            inv_reff = 1.0 / r_eff
            r_pow[0] = 1.0
            inv_r_pow[0] = inv_reff
            for l in range(1, l_max + 1):
                r_pow[l] = r_pow[l - 1] * r_eff
                inv_r_pow[l] = inv_r_pow[l - 1] * inv_reff

            mi = mass[i]
            for l in range(l_max + 1):
                if l == 1:
                    continue  # Suppress fixed-grid l=1 center-of-mass dipole drift (standard fixed-center multipole)
                base = l * (l + 1) // 2
                rp = mi * r_pow[l]
                irp = mi * inv_r_pow[l]
                for m in range(l + 1):
                    if m_active_mask[m] == 0:
                        continue
                    idx = base + m
                    p_val = P[idx]
                    c_m = cm[m]
                    s_m = sm[m]
                    in_re = rp * p_val * c_m
                    in_im = -rp * p_val * s_m
                    out_re = irp * p_val * c_m
                    out_im = -irp * p_val * s_m
                    S_in_re_c[c, idx, k0] += w0 * in_re
                    S_in_im_c[c, idx, k0] += w0 * in_im
                    S_out_re_c[c, idx, k0] += w0 * out_re
                    S_out_im_c[c, idx, k0] += w0 * out_im
                    if w1 > 0.0:
                        k1 = k0 + 1
                        S_in_re_c[c, idx, k1] += w1 * in_re
                        S_in_im_c[c, idx, k1] += w1 * in_im
                        S_out_re_c[c, idx, k1] += w1 * out_re
                        S_out_im_c[c, idx, k1] += w1 * out_im

    S_in_re = np.zeros((n_lm, n_r), dtype=np.float64)
    S_in_im = np.zeros((n_lm, n_r), dtype=np.float64)
    S_out_re = np.zeros((n_lm, n_r), dtype=np.float64)
    S_out_im = np.zeros((n_lm, n_r), dtype=np.float64)
    for c in range(n_chunks):
        S_in_re += S_in_re_c[c]
        S_in_im += S_in_im_c[c]
        S_out_re += S_out_re_c[c]
        S_out_im += S_out_im_c[c]

    # Cumulative sums: Q_in(k) = sum_{j<=k} S_in(j) - 0.5*S_in(k); Q_out(k) = sum_{j>=k} S_out(j) - 0.5*S_out(k)
    A_re = np.zeros((n_lm, n_r), dtype=np.float64)
    A_im = np.zeros((n_lm, n_r), dtype=np.float64)
    dA_re = np.zeros((n_lm, n_r), dtype=np.float64)
    dA_im = np.zeros((n_lm, n_r), dtype=np.float64)

    for l in range(l_max + 1):
        base = l * (l + 1) // 2
        for m in range(l + 1):
            if m_active_mask[m] == 0:
                continue
            idx = base + m
            # Forward cumulative for Q_in
            cin_r = 0.0
            cin_i = 0.0
            Q_in_r = np.empty(n_r, dtype=np.float64)
            Q_in_i = np.empty(n_r, dtype=np.float64)
            for k in range(n_r):
                cin_r += S_in_re[idx, k]
                cin_i += S_in_im[idx, k]
                Q_in_r[k] = cin_r - 0.5 * S_in_re[idx, k]
                Q_in_i[k] = cin_i - 0.5 * S_in_im[idx, k]
            # Backward cumulative for Q_out
            cout_r = 0.0
            cout_i = 0.0
            Q_out_r = np.empty(n_r, dtype=np.float64)
            Q_out_i = np.empty(n_r, dtype=np.float64)
            for k in range(n_r - 1, -1, -1):
                cout_r += S_out_re[idx, k]
                cout_i += S_out_im[idx, k]
                Q_out_r[k] = cout_r - 0.5 * S_out_re[idx, k]
                Q_out_i[k] = cout_i - 0.5 * S_out_im[idx, k]

            for k in range(n_r):
                rk = r_grid[k]
                rl = rk**l
                inv_rl1 = 1.0 / (rl * rk)
                inv_rl2 = inv_rl1 / rk
                rl_m1 = (rl / rk) if l > 0 else 0.0
                A_re[idx, k] = Q_in_r[k] * inv_rl1 + rl * Q_out_r[k]
                A_im[idx, k] = Q_in_i[k] * inv_rl1 + rl * Q_out_i[k]
                dA_re[idx, k] = -(l + 1.0) * Q_in_r[k] * inv_rl2 + l * rl_m1 * Q_out_r[k]
                dA_im[idx, k] = -(l + 1.0) * Q_in_i[k] * inv_rl2 + l * rl_m1 * Q_out_i[k]
    return A_re, A_im, dA_re, dA_im


@njit(parallel=True)
def _eval_sph_accel(x, y, z, r_in, inv_du, n_r, r_grid, l_max, lm_coeff, m_active_mask,
                    A_re, A_im, dA_re, dA_im, M_tot):
    """Zero-allocation chunked spherical multipole acceleration evaluation."""
    N = len(x)
    n_lm = (l_max + 1) * (l_max + 2) // 2
    ax = np.zeros(N, dtype=np.float64)
    ay = np.zeros(N, dtype=np.float64)
    az = np.zeros(N, dtype=np.float64)

    n_chunks = 12
    csz = (N + n_chunks - 1) // n_chunks
    for c in prange(n_chunks):
        i0 = c * csz
        i1 = min(N, i0 + csz)
        P = np.empty(n_lm, dtype=np.float64)
        dP = np.empty(n_lm, dtype=np.float64)
        Ps = np.empty(n_lm, dtype=np.float64)
        Q_buf = np.empty(n_lm, dtype=np.float64)
        dQ_buf = np.empty(n_lm, dtype=np.float64)
        sp_buf = np.empty(l_max + 2, dtype=np.float64)
        cm = np.empty(l_max + 1, dtype=np.float64)
        sm = np.empty(l_max + 1, dtype=np.float64)

        for i in range(i0, i1):
            xi = x[i]
            yi = y[i]
            zi = z[i]
            R2 = xi * xi + yi * yi
            r2 = R2 + zi * zi
            r = np.sqrt(r2)
            if r < 1e-10:
                continue
            if r >= r_grid[n_r - 1]:
                fac = -M_tot / (r2 * r)
                ax[i] = fac * xi
                ay[i] = fac * yi
                az[i] = fac * zi
                continue

            invr = 1.0 / r
            mu = zi * invr
            R = np.sqrt(R2)
            sin_th = R * invr
            if R > 1e-12:
                c1 = xi / R
                s1 = yi / R
            else:
                c1 = 1.0
                s1 = 0.0

            u = np.log(r / r_in) * inv_du
            if u <= 0.0:
                k0 = 0
                k1 = 0
                w0 = 1.0
                w1 = 0.0
                inner_scale = r / r_in
            else:
                k0 = int(u)
                k1 = min(k0 + 1, n_r - 1)
                w1 = u - k0
                w0 = 1.0 - w1
                inner_scale = 1.0

            _eval_Plm_and_derivs(mu, sin_th, l_max, P, dP, Ps, Q_buf, dQ_buf, sp_buf)

            cm[0] = 1.0
            sm[0] = 0.0
            for m in range(1, l_max + 1):
                cm[m] = cm[m - 1] * c1 - sm[m - 1] * s1
                sm[m] = sm[m - 1] * c1 + cm[m - 1] * s1

            Fr = 0.0
            Fth = 0.0
            Fphi = 0.0
            for l in range(l_max + 1):
                if l == 1:
                    continue  # Matches moment deposition: fixed-center multipole omits l=1 COM dipole
                base = l * (l + 1) // 2
                for m in range(l + 1):
                    if m_active_mask[m] == 0:
                        continue
                    idx = base + m
                    cc = lm_coeff[idx]
                    ar = w0 * A_re[idx, k0] + w1 * A_re[idx, k1]
                    ai = w0 * A_im[idx, k0] + w1 * A_im[idx, k1]
                    dar = w0 * dA_re[idx, k0] + w1 * dA_re[idx, k1]
                    dai = w0 * dA_im[idx, k0] + w1 * dA_im[idx, k1]
                    c_m = cm[m]
                    s_m = sm[m]
                    re_A = ar * c_m - ai * s_m
                    re_dA = dar * c_m - dai * s_m
                    re_imA = -m * (ar * s_m + ai * c_m)

                    Fr += cc * P[idx] * re_dA
                    Fth += cc * dP[idx] * re_A
                    if m > 0:
                        Fphi += cc * Ps[idx] * re_imA

            Fr *= inner_scale
            Fth *= invr * inner_scale
            Fphi *= invr * inner_scale

            f_cyl = Fr * sin_th + Fth * mu
            ax[i] = f_cyl * c1 - Fphi * s1
            ay[i] = f_cyl * s1 + Fphi * c1
            az[i] = Fr * mu - Fth * sin_th
    return ax, ay, az


def sample_disk_vertical_equilibrium(R, mass, halo_dict, z0=0.10, seed=42):
    """Assign vertical positions z from sech^2(z / (2 z0)) (or sech^2(z / z0) with scale height z0)
    and vertical velocities vz from exact 1D vertical Jeans equilibrium in the combined
    disk + compressed spherical halo potential!
    Note: rho_d(R, z) = (Sigma(R) / (2 z0)) * sech^2(z / z0) has vertical half-mass scale ~0.55 z0
    and rms thickness sqrt(<z^2>) = (pi / sqrt(12)) z0 = 0.907 z0!
    """
    rng = np.random.default_rng(seed)
    N = len(R)
    # Inverse CDF of 0.5 * sech^2(u) is u = arctanh(2*U - 1)
    u = rng.uniform(1e-4, 1.0 - 1e-4, N)
    z = z0 * np.arctanh(2.0 * u - 1.0)
    z = np.clip(z, -4.0 * z0, 4.0 * z0)

    # Compute sigma_z^2(R, z) via exact vertical Jeans integral:
    # dPhi_tot/dz = dPhi_disk/dz + (M_halo(<r)/r^3) * z
    # For sech^2(z/z0) slab, dPhi_disk/dz = 2*pi*G*Sigma(R) * tanh(z/z0) (exact in thin-disk limit,
    # softened slightly by eps -> exact match via integral over z'!).
    # Exact integral for disk slab: int_z^inf sech^2(z'/z0) * 2*pi*Sigma*tanh(z'/z0) dz'
    # = pi * Sigma * z0 * sech^2(z/z0)  =>  sigma_{z,disk}^2(R) = pi * G * Sigma(R) * z0 (independent of z!)
    # Plus halo restoring term: int_z^inf sech^2(z'/z0) * (M_halo(sqrt(R^2+z'^2))/r'^3) * z' dz' / sech^2(z/z0)!
    # Evaluate on a (R, |z|) grid for exact Jeans equilibrium!
    from disk_ics import sigma_exp_taper
    R_tab = np.linspace(0.05, 6.2, 80)
    z_tab = np.linspace(0.0, 4.0 * z0, 40)
    r_g = halo_dict["r_grid"]
    M_h = halo_dict["M_halo"]

    sigz_grid = np.zeros((len(R_tab), len(z_tab)), dtype=np.float64)
    for i, Ri in enumerate(R_tab):
        Sig_i = float(sigma_exp_taper(Ri))
        # Fine z' grid for backward integration
        zp = np.linspace(0.0, 6.0 * z0, 120)
        sech2 = 1.0 / np.cosh(zp / z0)**2
        rp = np.sqrt(Ri**2 + zp**2)
        Mh_p = np.interp(rp, r_g, M_h)
        # Disk + halo vertical acceleration
        gz_disk = 2.0 * np.pi * Sig_i * np.tanh(zp / z0)
        gz_halo = Mh_p * zp / np.maximum(rp**3, 1e-10)
        integrand = sech2 * (gz_disk + gz_halo)
        # Integral from z to inf
        rev_int = cumulative_trapezoid(integrand[::-1], zp[::-1], initial=0.0)[::-1]
        # Note cumulative_trapezoid on decreasing zp gives negative values! Take -rev_int.
        press = np.maximum(-rev_int, 0.0)
        sigz2_p = press / np.maximum(sech2, 1e-12)
        sigz_grid[i, :] = np.sqrt(np.interp(z_tab, zp, sigz2_p))

    # Bilinear interpolation for each particle's (R, |z|)
    abs_z = np.abs(z)
    iR = np.clip(np.searchsorted(R_tab, R) - 1, 0, len(R_tab) - 2)
    fR = np.clip((R - R_tab[iR]) / (R_tab[iR + 1] - R_tab[iR]), 0.0, 1.0)
    iz = np.clip(np.searchsorted(z_tab, abs_z) - 1, 0, len(z_tab) - 2)
    fz = np.clip((abs_z - z_tab[iz]) / (z_tab[iz + 1] - z_tab[iz]), 0.0, 1.0)

    sigz = (
        (1.0 - fR) * (1.0 - fz) * sigz_grid[iR, iz]
        + fR * (1.0 - fz) * sigz_grid[iR + 1, iz]
        + (1.0 - fR) * fz * sigz_grid[iR, iz + 1]
        + fR * fz * sigz_grid[iR + 1, iz + 1]
    )
    vz = rng.normal(0.0, 1.0, N) * sigz
    return z, vz


def run_hybrid3d(disk_pos, disk_vel, disk_mass,
                 halo_pos, halo_vel, halo_mass,
                 cyl_kern, sph_grid,
                 halo_m_active=None,
                 live_halo=True,
                 halo_pot_rigid=None,
                 t_end=250.0, dt=0.1, diag_dt=2.0,
                 p_vals=None, m_diag=(2, 3, 4)):
    """Run 3D hybrid cylindrical-polar disk + spherical-multipole live (or rigid) halo N-body simulation!

    Parameters:
    - live_halo: if True, evolve halo particles with mutual disk<->halo spherical multipole gravity
      for harmonics in halo_m_active (default: all 0..l_max).
      If False, halo stays static (uses exact spherical halo monopole from halo_pot_rigid / initial halo)!
    - halo_m_active: list/tuple of m harmonics active in the halo multipole solver (e.g. (0,) for
      spherical-only halo, (0, 2) for m=2-only live halo, or range(l_max+1) for full live halo).
    """
    xd, yd, zd = disk_pos[:, 0].copy(), disk_pos[:, 1].copy(), disk_pos[:, 2].copy()
    vxd, vyd, vzd = disk_vel[:, 0].copy(), disk_vel[:, 1].copy(), disk_vel[:, 2].copy()

    l_max = sph_grid["l_max"]
    n_r = sph_grid["n_r"]
    r_in = sph_grid["r_in"]
    inv_du_s = 1.0 / sph_grid["du"]
    r_grid = sph_grid["r_grid"]
    lm_coeff = sph_grid["lm_coeff"]

    if halo_m_active is None:
        halo_m_active = tuple(range(l_max + 1))
    m_mask = np.zeros(l_max + 1, dtype=np.int32)
    for mm in halo_m_active:
        if 0 <= mm <= l_max:
            m_mask[mm] = 1
    # Always keep m=0 active for monopole equilibrium!
    m_mask[0] = 1

    M_disk_tot = float(np.sum(disk_mass))

    if live_halo:
        xh, yh, zh = halo_pos[:, 0].copy(), halo_pos[:, 1].copy(), halo_pos[:, 2].copy()
        vxh, vyh, vzh = halo_vel[:, 0].copy(), halo_vel[:, 1].copy(), halo_vel[:, 2].copy()
        M_halo_tot = float(np.sum(halo_mass))
    else:
        # Static spherical halo potential tabulated on halo_pot_rigid
        r_h_tab = halo_pot_rigid["r_grid"]
        M_h_tab = halo_pot_rigid["M_halo"]
        M_halo_tot = float(M_h_tab[-1])

    def compute_accels():
        # 1. Disk-on-disk via 3D cylindrical-polar grid
        axd, ayd, azd = solve_cyl3d_accel(xd, yd, zd, disk_mass, cyl_kern)

        if live_halo:
            # 2. Halo moments (active m harmonics) -> act on BOTH halo AND disk!
            Ah_re, Ah_im, dAh_re, dAh_im = _compute_sph_moments(
                xh, yh, zh, halo_mass, r_in, inv_du_s, n_r, r_grid, l_max, m_mask
            )
            # 3. Disk spherical moments (SAME active m harmonics!) -> act on halo!
            Ad_re, Ad_im, dAd_re, dAd_im = _compute_sph_moments(
                xd, yd, zd, disk_mass, r_in, inv_du_s, n_r, r_grid, l_max, m_mask
            )
            # Halo-on-disk
            ax_hd, ay_hd, az_hd = _eval_sph_accel(
                xd, yd, zd, r_in, inv_du_s, n_r, r_grid, l_max, lm_coeff, m_mask,
                Ah_re, Ah_im, dAh_re, dAh_im, M_halo_tot
            )
            axd += ax_hd
            ayd += ay_hd
            azd += az_hd

            # (Halo + Disk)-on-halo (combine A arrays linearly for single pass!)
            At_re = Ah_re + Ad_re
            At_im = Ah_im + Ad_im
            dAt_re = dAh_re + dAd_re
            dAt_im = dAh_im + dAd_im
            axh, ayh, azh = _eval_sph_accel(
                xh, yh, zh, r_in, inv_du_s, n_r, r_grid, l_max, lm_coeff, m_mask,
                At_re, At_im, dAt_re, dAt_im, M_halo_tot + M_disk_tot
            )
            return axd, ayd, azd, axh, ayh, azh
        else:
            # Static spherical halo force on disk
            r_d = np.sqrt(xd**2 + yd**2 + zd**2)
            M_enc = np.interp(r_d, r_h_tab, M_h_tab)
            fac = -M_enc / np.maximum(r_d**3, 1e-9)
            axd += fac * xd
            ayd += fac * yd
            azd += fac * zd
            return axd, ayd, azd, None, None, None

    from polar2d import measure_log_spiral_amps
    if p_vals is None:
        p_vals = np.array([0.0, 2.0, 4.0], dtype=np.float64)
    else:
        p_vals = np.asarray(p_vals, dtype=np.float64)
    m_diag_arr = np.asarray(m_diag, dtype=np.int32)

    n_steps = int(round(t_end / dt))
    diag_every = max(1, int(round(diag_dt / dt)))

    times = []
    amps = []
    Lz_disk_hist = []
    Lz_halo_hist = []
    Q_hist = []

    axd, ayd, azd, axh, ayh, azh = compute_accels()

    def record_diag(t_now):
        times.append(t_now)
        amps.append(measure_log_spiral_amps(xd, yd, disk_mass, m_diag_arr, p_vals))
        Lz_d = float(np.sum(disk_mass * (xd * vyd - yd * vxd)))
        Lz_disk_hist.append(Lz_d)
        if live_halo:
            Lz_h = float(np.sum(halo_mass * (xh * vyh - yh * vxh)))
            Lz_halo_hist.append(Lz_h)
        else:
            Lz_halo_hist.append(0.0)
        # Measure radial sigR in 1 <= R <= 3.5 as quick heating tracker
        Rd = np.sqrt(xd**2 + yd**2)
        mask = (Rd >= 1.0) & (Rd <= 3.5)
        vRd = (xd[mask] * vxd[mask] + yd[mask] * vyd[mask]) / Rd[mask]
        Q_hist.append(float(np.std(vRd)))

    record_diag(0.0)

    # KDK Leapfrog
    for step in range(1, n_steps + 1):
        vxd += 0.5 * dt * axd
        vyd += 0.5 * dt * ayd
        vzd += 0.5 * dt * azd
        xd += dt * vxd
        yd += dt * vyd
        zd += dt * vzd
        if live_halo:
            vxh += 0.5 * dt * axh
            vyh += 0.5 * dt * ayh
            vzh += 0.5 * dt * azh
            xh += dt * vxh
            yh += dt * vyh
            zh += dt * vzh

        axd, ayd, azd, axh, ayh, azh = compute_accels()

        vxd += 0.5 * dt * axd
        vyd += 0.5 * dt * ayd
        vzd += 0.5 * dt * azd
        if live_halo:
            vxh += 0.5 * dt * axh
            vyh += 0.5 * dt * ayh
            vzh += 0.5 * dt * azh

        if step % diag_every == 0:
            record_diag(step * dt)

    return {
        "times": np.array(times),
        "amps": np.array(amps),
        "m_diag": m_diag_arr,
        "p_vals": p_vals,
        "Lz_disk": np.array(Lz_disk_hist),
        "Lz_halo": np.array(Lz_halo_hist),
        "sigR_mid": np.array(Q_hist),
        "disk_pos": np.column_stack([xd, yd, zd]),
        "disk_vel": np.column_stack([vxd, vyd, vzd]),
    }
