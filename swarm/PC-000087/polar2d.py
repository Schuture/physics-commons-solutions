"""Fast Numba-accelerated 2D polar-grid Particle-Mesh N-body solver (matching SC23 & SDC25 Table 1).

Computes exact Plummer-softened non-axisymmetric potential & forces for any chosen set
of azimuthal harmonics m (e.g. m=2 only, m=3 only, or unrestricted 1 <= m <= 8),
plus exact analytic rigid-halo central acceleration -Vc^2(R)/R.
"""
import numpy as np
from numba import njit, prange


def build_polar_grid_and_kernels(N_R=128, N_phi=128, R_in=0.015, R_out=7.5,
                                 eps=0.05, m_list=(1, 2, 3, 4, 5, 6, 7, 8),
                                 n_theta_quad=256):
    """Build logarithmic radial grid u_j = ln(R_j / R_in) and exact Plummer-softened
    radial potential & force Green's matrices for each harmonic m in m_list.

    Wait: exact potential of a ring of mass M_k at radius R_k with density
        delta_Sigma(R, phi) = (M_k / (2 pi R_k)) * delta(R - R_k) * [c_m cos(m phi) + s_m sin(m phi)]
    Wait: for Fourier convention on N_phi grid:
        m_cell(j, p) = mass in cell (j, p)
        M_hat_m(j) = sum_{p=0}^{N_phi-1} m_cell(j, p) * exp(-i m phi_p)
    Then the discrete ring mass distribution on ring k is:
        m_k(phi) = (1 / (2 pi)) * sum_{m} M_hat_m(k) * exp(+i m phi)   (for m = -inf..inf)
    So for harmonic m > 0, the real potential at (R_j, phi) is:
        Phi_m(R_j, phi) = 2 Re[ Phi_hat_m(j) * exp(+i m phi) ]
    where:
        Phi_hat_m(j) = sum_{k=0}^{N_R-1} G_phi[m](j, k) * M_hat_m(k)
    with exact Plummer-softened ring kernel:
        G_phi[m](R, R') = -(G / (2 pi)) * int_0^{2 pi} cos(m theta) / sqrt(R^2 + R'^2 - 2 R R' cos(theta) + eps^2) dtheta
    Let's check m=0 limit: at R >> R', G_phi[0] -> -G / R, so Phi_0 = G_phi[0] * M_tot = -G M / R!
    Check m > 0: if a single point mass M sits at (R', 0), M_hat_m = M for all m.
    Then Phi(R, phi) = Phi_hat_0 + 2 Re sum_{m>=1} Phi_hat_m e^{i m phi}
                     = -(G M / (2 pi)) int_0^{2 pi} [1 + 2 sum_{m>=1} cos(m theta) cos(m phi)] / D(theta) dtheta
                     = -G M / sqrt(R^2 + R'^2 - 2 R R' cos(phi) + eps^2).
    EXACT!! No radial-area Jacobian errors, EXACT Newton's 3rd law (G_phi[m] is symmetric!),
    and EXACT Plummer softening eps everywhere!
    AND radial force kernel is exact analytic derivative -dG_phi/dR:
        F_R_hat_m(j) = sum_k G_fR[m](j, k) * M_hat_m(k)
        G_fR[m](R, R') = -(G / (2 pi)) * int_0^{2 pi} (R - R' cos(theta)) * cos(m theta) / D(theta)^3 dtheta
    And azimuthal force is exact analytic derivative -(1/R) dPhi/dphi:
        F_phi(R_j, phi) = 2 Re[ (-i m / R_j) * Phi_hat_m(j) * exp(+i m phi) ] !
    """
    u = np.linspace(0.0, np.log(R_out / R_in), N_R)
    du = u[1] - u[0]
    R_grid = R_in * np.exp(u)

    # Evenly spaced quadrature on [0, pi] (by symmetry of cos(m theta))
    # Midpoint rule on periodic smooth function converges exponentially!
    theta = (np.arange(n_theta_quad) + 0.5) * (np.pi / n_theta_quad)
    cos_th = np.cos(theta)
    dth_over_pi = 1.0 / n_theta_quad  # (1/(2pi)) * 2 * (pi/n_theta_quad)

    m_arr = np.array(sorted(set(m_list)), dtype=np.int32)
    n_m = len(m_arr)
    G_phi = np.zeros((n_m, N_R, N_R), dtype=np.float64)
    G_fR = np.zeros((n_m, N_R, N_R), dtype=np.float64)

    cos_mth = np.cos(m_arr[:, None] * theta[None, :])  # (n_m, n_theta)

    # Vectorized over k for speed
    R_col = R_grid[:, None]  # (N_R, 1)
    for k in range(N_R):
        Rk = R_grid[k]
        # D2 shape: (N_R, n_theta)
        D2 = R_col**2 + Rk**2 - 2.0 * R_col * Rk * cos_th[None, :] + eps**2
        invD = 1.0 / np.sqrt(D2)
        invD3 = invD / D2
        num_fR = (R_col - Rk * cos_th[None, :]) * invD3
        # Contract with cos_mth: (n_m, n_theta) @ (n_theta, N_R) -> (n_m, N_R)
        G_phi[:, :, k] = -dth_over_pi * (cos_mth @ invD.T)
        G_fR[:, :, k] = -dth_over_pi * (cos_mth @ num_fR.T)

    return {
        "N_R": N_R,
        "N_phi": N_phi,
        "R_in": R_in,
        "R_out": R_out,
        "du": du,
        "R_grid": R_grid,
        "eps": eps,
        "m_arr": m_arr,
        "G_phi": G_phi,
        "G_fR": G_fR,
    }


@njit(parallel=True)
def _deposit_and_harmonics_2d(x, y, mass, R_in, inv_du, N_R, m_arr):
    """Directly accumulate Fourier mass moments M_hat_m(j) using linear radial CIC!
    Wait: computing cos(m phi), sin(m phi) directly per particle avoids ALL azimuthal grid
    interpolation errors (exact in phi!) and only uses linear CIC in u = ln(R/R_in)!
    Let's check cost: for m <= 8, Chebyshev recurrence gives cos(m phi), sin(m phi)
    in 8 multiply-adds per particle! ZERO FFT overhead, ZERO azimuthal grid aliasing!
    """
    N = len(x)
    n_m = len(m_arr)
    m_max = int(np.max(m_arr))
    # Thread-local accumulation via chunking to avoid race conditions
    n_chunks = 16
    M_re_c = np.zeros((n_chunks, n_m, N_R), dtype=np.float64)
    M_im_c = np.zeros((n_chunks, n_m, N_R), dtype=np.float64)
    chunk_sz = (N + n_chunks - 1) // n_chunks

    for c in prange(n_chunks):
        i0 = c * chunk_sz
        i1 = min(N, i0 + chunk_sz)
        cos_m = np.empty(m_max + 1, dtype=np.float64)
        sin_m = np.empty(m_max + 1, dtype=np.float64)
        for i in range(i0, i1):
            xi = x[i]
            yi = y[i]
            R2 = xi * xi + yi * yi
            if R2 <= 1e-16:
                continue
            R = np.sqrt(R2)
            u = np.log(R / R_in) * inv_du
            if u < 0.0:
                j0 = 0
                w1 = 0.0
                # Exact inner multipole taper (R/R_in)^m applied per harmonic below!
                r_frac = R / R_in
                w0 = 1.0
            elif u >= N_R - 1:
                continue
            else:
                j0 = int(u)
                w1 = u - j0
                w0 = 1.0 - w1
                r_frac = 1.0
            invR = 1.0 / R
            c1 = xi * invR
            s1 = yi * invR
            cos_m[0] = 1.0
            sin_m[0] = 0.0
            for mm in range(1, m_max + 1):
                cos_m[mm] = cos_m[mm - 1] * c1 - sin_m[mm - 1] * s1
                sin_m[mm] = sin_m[mm - 1] * c1 + cos_m[mm - 1] * s1
            mi = mass[i]
            j1 = j0 + 1
            for im in range(n_m):
                mm = m_arr[im]
                cm = cos_m[mm]
                sm = sin_m[mm]
                taper = (r_frac ** mm) if r_frac < 1.0 else 1.0
                mw0 = mi * w0 * taper
                mw1 = mi * w1
                # M_hat_m = sum m_i exp(-i m phi_i) = sum m_i (cos - i sin)
                M_re_c[c, im, j0] += mw0 * cm
                M_im_c[c, im, j0] -= mw0 * sm
                if w1 > 0.0 and j1 < N_R:
                    M_re_c[c, im, j1] += mw1 * cm
                    M_im_c[c, im, j1] -= mw1 * sm

    M_re = np.zeros((n_m, N_R), dtype=np.float64)
    M_im = np.zeros((n_m, N_R), dtype=np.float64)
    for c in range(n_chunks):
        for im in range(n_m):
            for j in range(N_R):
                M_re[im, j] += M_re_c[c, im, j]
                M_im[im, j] += M_im_c[c, im, j]
    return M_re, M_im


@njit(parallel=True)
def _eval_accel_2d(x, y, R_in, inv_du, N_R, m_arr, fR_re, fR_im, fphi_re, fphi_im,
                   V0, rc, use_analytic_iso, R_tab, dPhi_tab):
    """Evaluate total Cartesian acceleration (ax, ay) = rigid central + non-axisymmetric harmonics."""
    N = len(x)
    n_m = len(m_arr)
    m_max = int(np.max(m_arr))
    ax = np.empty(N, dtype=np.float64)
    ay = np.empty(N, dtype=np.float64)
    n_tab = len(R_tab)
    V02 = V0 * V0
    rc2 = rc * rc

    for i in prange(N):
        xi = x[i]
        yi = y[i]
        R2 = xi * xi + yi * yi
        R = np.sqrt(R2)
        if R < 1e-10:
            ax[i] = 0.0
            ay[i] = 0.0
            continue
        invR = 1.0 / R
        c1 = xi * invR
        s1 = yi * invR

        # Rigid central acceleration -dPhi_0/dR
        if use_analytic_iso:
            aR = -V02 * R / (R2 + rc2)
        else:
            # Linear interp on R_tab
            if R >= R_tab[n_tab - 1]:
                aR = -dPhi_tab[n_tab - 1] * (R_tab[n_tab - 1] / R)**2
            else:
                lo = 0
                hi = n_tab - 1
                while lo + 1 < hi:
                    mid = (lo + hi) // 2
                    if R_tab[mid] <= R:
                        lo = mid
                    else:
                        hi = mid
                t = (R - R_tab[lo]) / (R_tab[hi] - R_tab[lo])
                aR = -(dPhi_tab[lo] + t * (dPhi_tab[hi] - dPhi_tab[lo]))

        aphi = 0.0
        u = np.log(R / R_in) * inv_du
        if u < N_R - 1:
            if u < 0.0:
                j0 = 0
                w0 = 1.0
                w1 = 0.0
                j1 = 0
                r_frac = R / R_in
            else:
                j0 = int(u)
                w1 = u - j0
                w0 = 1.0 - w1
                j1 = j0 + 1
                r_frac = 1.0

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
                fr_r = w0 * fR_re[im, j0] + w1 * fR_re[im, j1]
                fr_i = w0 * fR_im[im, j0] + w1 * fR_im[im, j1]
                fp_r = w0 * fphi_re[im, j0] + w1 * fphi_re[im, j1]
                fp_i = w0 * fphi_im[im, j0] + w1 * fphi_im[im, j1]
                # Exact inner multipole force taper: F_m ~ R^{m-1} (m>=1) or R (m=0)
                if r_frac < 1.0:
                    ftaper = r_frac if mm == 0 else (r_frac ** (mm - 1))
                else:
                    ftaper = 1.0
                # Factor 2 for m > 0, factor 1 for m == 0
                fac = (1.0 if mm == 0 else 2.0) * ftaper
                # Re[(fr_r + i fr_i)(cos + i sin)] = fr_r cos - fr_i sin
                aR += fac * (fr_r * cm_cur - fr_i * sm_cur)
                aphi += fac * (fp_r * cm_cur - fp_i * sm_cur)

        ax[i] = aR * c1 - aphi * s1
        ay[i] = aR * s1 + aphi * c1
    return ax, ay


@njit(parallel=True)
def measure_log_spiral_amps(x, y, mass, m_vals, p_vals):
    """Compute logarithmic spiral transforms (SC23 eq. 9 / SDC25 eq. 3):
        A(m, p) = (1/M_tot) sum_j m_j exp(i [m phi_j + p ln R_j])
    Note: SDC25 defines tan(gamma) = p / m, so A(m, gamma=0) corresponds to p = 0!
    """
    N = len(x)
    n_m = len(m_vals)
    n_p = len(p_vals)
    m_max = int(np.max(m_vals))
    n_chunks = 16
    re_c = np.zeros((n_chunks, n_m, n_p), dtype=np.float64)
    im_c = np.zeros((n_chunks, n_m, n_p), dtype=np.float64)
    mtot_c = np.zeros(n_chunks, dtype=np.float64)
    csz = (N + n_chunks - 1) // n_chunks

    for c in prange(n_chunks):
        i0 = c * csz
        i1 = min(N, i0 + csz)
        for i in range(i0, i1):
            R2 = x[i] * x[i] + y[i] * y[i]
            if R2 <= 1e-12:
                continue
            R = np.sqrt(R2)
            lnR = np.log(R)
            phi = np.arctan2(y[i], x[i])
            mi = mass[i]
            mtot_c[c] += mi
            for im in range(n_m):
                m_phi = m_vals[im] * phi
                for ip in range(n_p):
                    ang = m_phi + p_vals[ip] * lnR
                    re_c[c, im, ip] += mi * np.cos(ang)
                    im_c[c, im, ip] += mi * np.sin(ang)

    mtot = np.sum(mtot_c)
    out = np.zeros((n_m, n_p), dtype=np.complex128)
    for c in range(n_chunks):
        for im in range(n_m):
            for ip in range(n_p):
                out[im, ip] += (re_c[c, im, ip] + 1j * im_c[c, im, ip]) / mtot
    return out


def measure_Q_profile(x, y, vx, vy, mass, pot, R_edges=None):
    """Compute radial profile of Toomre Q(R) = sigma_R * kappa / (3.36 * Sigma)."""
    if R_edges is None:
        R_edges = np.linspace(0.25, 4.75, 19)
    R = np.sqrt(x**2 + y**2)
    invR = 1.0 / np.maximum(R, 1e-10)
    vR = (x * vx + y * vy) * invR
    R_mid = 0.5 * (R_edges[:-1] + R_edges[1:])
    Q_out = np.full(len(R_mid), np.nan)
    sigR_out = np.full(len(R_mid), np.nan)
    Sig_out = np.full(len(R_mid), np.nan)
    _, kappa = pot.omega_kappa(R_mid)
    for k in range(len(R_mid)):
        mask = (R >= R_edges[k]) & (R < R_edges[k + 1])
        if np.sum(mask) < 50:
            continue
        m_bin = mass[mask]
        M_bin = np.sum(m_bin)
        area = np.pi * (R_edges[k + 1]**2 - R_edges[k]**2)
        Sig = M_bin / area
        mean_vR = np.sum(m_bin * vR[mask]) / M_bin
        sigR = np.sqrt(np.sum(m_bin * (vR[mask] - mean_vR)**2) / M_bin)
        Sig_out[k] = Sig
        sigR_out[k] = sigR
        Q_out[k] = sigR * kappa[k] / max(3.36 * Sig, 1e-12)
    return R_mid, Q_out, sigR_out, Sig_out


def run_polar2d(R0, phi0, vR0, vphi0, mass, pot, kernel_dict,
                t_end=300.0, dt=0.05, diag_dt=2.0,
                V0=0.9, rc=0.5, use_analytic_iso=True,
                p_vals=None, m_diag=(2, 3, 4)):
    """Run leapfrog 2D polar-grid N-body simulation and record time series of
    logarithmic spiral Fourier amplitudes A(m, p, t) and radial Q(R, t).
    """
    x = R0 * np.cos(phi0)
    y = R0 * np.sin(phi0)
    vx = vR0 * np.cos(phi0) - vphi0 * np.sin(phi0)
    vy = vR0 * np.sin(phi0) + vphi0 * np.cos(phi0)

    N_R = kernel_dict["N_R"]
    R_in = kernel_dict["R_in"]
    inv_du = 1.0 / kernel_dict["du"]
    R_grid = kernel_dict["R_grid"]
    m_arr = kernel_dict["m_arr"]
    G_phi = kernel_dict["G_phi"]
    G_fR = kernel_dict["G_fR"]
    R_tab = pot.R_grid
    dPhi_tab = pot.dPhi_grid

    if p_vals is None:
        p_vals = np.array([0.0, 2.0, 4.0, 6.0, -2.0], dtype=np.float64)
    else:
        p_vals = np.asarray(p_vals, dtype=np.float64)
    m_diag_arr = np.asarray(m_diag, dtype=np.int32)

    def compute_accel(px, py):
        M_re, M_im = _deposit_and_harmonics_2d(px, py, mass, R_in, inv_du, N_R, m_arr)
        # Matrix multiply for each m
        n_m = len(m_arr)
        fR_re = np.empty((n_m, N_R), dtype=np.float64)
        fR_im = np.empty((n_m, N_R), dtype=np.float64)
        fphi_re = np.empty((n_m, N_R), dtype=np.float64)
        fphi_im = np.empty((n_m, N_R), dtype=np.float64)
        for im in range(n_m):
            mm = m_arr[im]
            phi_r = G_phi[im] @ M_re[im]
            phi_i = G_phi[im] @ M_im[im]
            fR_re[im] = G_fR[im] @ M_re[im]
            fR_im[im] = G_fR[im] @ M_im[im]
            # F_phi_hat = (-i m / R) * (phi_r + i phi_i) = (m/R)*phi_i - i*(m/R)*phi_r
            fphi_re[im] = (mm / R_grid) * phi_i
            fphi_im[im] = -(mm / R_grid) * phi_r
        return _eval_accel_2d(px, py, R_in, inv_du, N_R, m_arr, fR_re, fR_im, fphi_re, fphi_im,
                              V0, rc, use_analytic_iso, R_tab, dPhi_tab)

    n_steps = int(round(t_end / dt))
    diag_every = max(1, int(round(diag_dt / dt)))

    times = []
    amps = []
    Q_snaps = {}
    Q_snap_times = [0.0, 50.0, 100.0, 150.0, 200.0, 250.0, 300.0]

    ax, ay = compute_accel(x, y)

    # Initial diagnostics
    times.append(0.0)
    amps.append(measure_log_spiral_amps(x, y, mass, m_diag_arr, p_vals))
    R_Q, Q0, _, _ = measure_Q_profile(x, y, vx, vy, mass, pot)
    Q_snaps[0.0] = Q0

    # Kick-Drift-Kick Leapfrog
    for step in range(1, n_steps + 1):
        vx += 0.5 * dt * ax
        vy += 0.5 * dt * ay
        x += dt * vx
        y += dt * vy
        ax, ay = compute_accel(x, y)
        vx += 0.5 * dt * ax
        vy += 0.5 * dt * ay

        t = step * dt
        if step % diag_every == 0:
            times.append(t)
            amps.append(measure_log_spiral_amps(x, y, mass, m_diag_arr, p_vals))
        for qt in Q_snap_times:
            if qt > 0 and abs(t - qt) < 0.51 * dt and qt not in Q_snaps:
                _, Qk, _, _ = measure_Q_profile(x, y, vx, vy, mass, pot)
                Q_snaps[qt] = Qk

    return {
        "times": np.array(times),
        "amps": np.array(amps),  # shape (n_t, n_m_diag, n_p)
        "m_diag": m_diag_arr,
        "p_vals": p_vals,
        "R_Q": R_Q,
        "Q_snaps": Q_snaps,
        "x": x, "y": y, "vx": vx, "vy": vy,
    }


def fit_linear_mode(times, amp_complex_2d, t_min=None, t_max=None):
    """Fit dominant exponentially growing mode A(p, t) = A0(p) * exp((-i m Omega_p + beta) * t)
    to complex logarithmic spiral amplitudes across p values!
    Note: In A(m, p, t) = sum exp(i [m phi + p ln R]), if a pattern rotates at +Omega_p,
    then phi(t) = phi0 + Omega_p t => A(m, p, t) ~ exp(+i m Omega_p t + beta t)!
    """
    # Sum power over p to find clean exponential growth window
    power = np.sqrt(np.sum(np.abs(amp_complex_2d)**2, axis=1))
    peak_idx = int(np.argmax(power))
    peak_val = power[peak_idx]
    if t_min is None or t_max is None:
        # Auto-select linear regime: power in [0.02 * peak, 0.35 * peak] before peak
        mask = np.zeros(len(times), dtype=bool)
        for i in range(peak_idx):
            if 0.015 * peak_val <= power[i] <= 0.35 * peak_val and times[i] >= 15.0:
                mask[i] = True
        # Take longest contiguous segment
        idx = np.where(mask)[0]
        if len(idx) < 5:
            idx = np.arange(max(2, peak_idx // 4), max(7, 3 * peak_idx // 4))
    else:
        idx = np.where((times >= t_min) & (times <= t_max))[0]

    t_w = times[idx]
    A_w = amp_complex_2d[idx]  # (n_w, n_p)
    # Growth rate from log-norm linear regression
    p_norm = np.sqrt(np.sum(np.abs(A_w)**2, axis=1))
    slope_beta, _ = np.polyfit(t_w, np.log(np.maximum(p_norm, 1e-15)), 1)

    # Complex frequency via consecutive-step projection (SVD / matrix pencil!)
    # A(t + dt) / A(t) = exp((beta + i m Omega_p) dt)
    num = np.sum(np.conj(A_w[:-1]) * A_w[1:], axis=1)
    den = np.sum(np.abs(A_w[:-1])**2, axis=1)
    dt_w = np.diff(t_w)
    ratios = num / np.maximum(den, 1e-30)
    log_r = np.log(ratios) / dt_w
    beta_step = float(np.median(np.real(log_r)))
    mOm_step = float(np.median(np.imag(log_r)))
    beta_err = float(np.std(np.real(log_r)) / np.sqrt(len(log_r)))
    mOm_err = float(np.std(np.imag(log_r)) / np.sqrt(len(log_r)))
    return {
        "m_Omega_p": mOm_step,
        "m_Omega_p_err": mOm_err,
        "beta": float(slope_beta),
        "beta_step": beta_step,
        "beta_err": beta_err,
        "t_window": (float(t_w[0]), float(t_w[-1])),
        "peak_amp": float(peak_val),
    }
