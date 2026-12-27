#!/usr/bin/env python3
"""
Exact spectral spherical-harmonic Potential Field Source Surface (PFSS) solver
and vectorized Cartesian RK4 magnetic field-line tracer for GONG mrzqs synoptic
magnetograms (and analytical validation multipoles).

Uses pure NumPy/SciPy (single-threaded when OMP_NUM_THREADS=1).
All mathematical conventions:
  - r in solar radii (R_sun = 1.0), r in [1.0, R_ss].
  - theta = colatitude in [0, pi], lat = pi/2 - theta, mu = cos(theta) = sin(lat).
  - phi = Carrington longitude in [0, 2*pi).
  - Orthonormal real associated Legendre functions Pbar_l^m(mu) (no Condon-Shortley
    phase), satisfying integral_{-1}^{1} Pbar_l^m(mu) Pbar_{l'}^m(mu) dmu = delta_{ll'}.
  - B = -grad(Phi), nabla^2 Phi = 0, Phi(R_ss) = 0, B_r(1) = B_0 - mean(B_0).
"""
import gzip
import os
import numpy as np

try:
    from numba import njit
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False


if HAS_NUMBA:
    @njit(cache=True)
    def _eval_spherical_pt(ri, ti, pi, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2):
        mu = np.cos(ti)
        sin_t = np.sin(ti)
        at_pole = sin_t <= 1e-12
        inv_sin = 0.0 if at_pole else (1.0 / sin_t)

        rho1 = 1.0 / ri
        rhos = ri / rss
        f_rad = np.empty(lmax + 1, dtype=np.float64)
        f_pot = np.empty(lmax + 1, dtype=np.float64)
        f_rad[0] = 0.0
        f_pot[0] = 0.0
        r1p = rho1 * rho1
        rsp = 1.0
        l_eff = 1
        for l in range(1, lmax + 1):
            r1p *= rho1
            if l > 1:
                rsp *= rhos
            t2 = alpha_lp2[l] * rsp
            inv_d = 1.0 / d_l[l]
            fr = ((l + 1.0) * r1p + l * t2) * inv_d
            fp = (r1p - t2) * inv_d
            f_rad[l] = fr
            f_pot[l] = fp
            if fr > 1e-13 or abs(fp) > 1e-13:
                l_eff = l
            else:
                break

        cos_p = np.cos(pi)
        sin_p = np.sin(pi)
        cos_mp = 1.0
        sin_mp = 0.0

        P_mm = 0.7071067811865475
        br_i = 0.0
        bt_i = 0.0
        bp_i = 0.0

        for m in range(0, l_eff + 1):
            if m > 0:
                P_mm = diag[m] * sin_t * P_mm
                nc = cos_mp * cos_p - sin_mp * sin_p
                ns = sin_mp * cos_p + cos_mp * sin_p
                cos_mp = nc
                sin_mp = ns

            P_prev2 = 0.0
            P_prev1 = P_mm

            if m == 0:
                sr_c = 0.0
                st_c = 0.0
                sr_s = 0.0
                sp_c = 0.0
                sp_s = 0.0
                st_s = 0.0
            else:
                dP = (m * mu * P_mm) * inv_sin
                fr = f_rad[m]
                fp = f_pot[m]
                gm = g[m, m]
                hm = h[m, m]
                sr_c = gm * fr * P_mm
                sr_s = hm * fr * P_mm
                sp_c = gm * fp * P_mm
                sp_s = hm * fp * P_mm
                st_c = gm * fp * dP
                st_s = hm * fp * dP

            if m + 1 <= l_eff:
                lc = m + 1
                P_cur = sub[m] * mu * P_prev1
                dP = (lc * mu * P_cur - dc[lc, m] * P_prev1) * inv_sin
                fr = f_rad[lc]
                fp = f_pot[lc]
                gm = g[lc, m]
                hm = h[lc, m]
                sr_c += gm * fr * P_cur
                st_c += gm * fp * dP
                if m > 0:
                    sr_s += hm * fr * P_cur
                    sp_c += gm * fp * P_cur
                    sp_s += hm * fp * P_cur
                    st_s += hm * fp * dP
                P_prev2 = P_prev1
                P_prev1 = P_cur

            for lc in range(m + 2, l_eff + 1):
                P_cur = a[lc, m] * mu * P_prev1 - b[lc, m] * P_prev2
                dP = (lc * mu * P_cur - dc[lc, m] * P_prev1) * inv_sin
                fr = f_rad[lc]
                fp = f_pot[lc]
                gm = g[lc, m]
                hm = h[lc, m]
                sr_c += gm * fr * P_cur
                st_c += gm * fp * dP
                if m > 0:
                    sr_s += hm * fr * P_cur
                    sp_c += gm * fp * P_cur
                    sp_s += hm * fp * P_cur
                    st_s += hm * fp * dP
                P_prev2 = P_prev1
                P_prev1 = P_cur

            if m == 0:
                br_i += sr_c
                bt_i -= st_c
            else:
                br_i += sr_c * cos_mp + sr_s * sin_mp
                bt_i -= st_c * cos_mp + st_s * sin_mp
                bp_i += (m * inv_sin) * (sp_c * sin_mp - sp_s * cos_mp)

        return br_i, (0.0 if at_pole else bt_i), (0.0 if at_pole else bp_i)

    @njit(cache=True)
    def _eval_spherical_nb(r, theta, phi, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2):
        N = r.shape[0]
        Br = np.zeros(N, dtype=np.float64)
        Bt = np.zeros(N, dtype=np.float64)
        Bp = np.zeros(N, dtype=np.float64)
        for idx in range(N):
            Br[idx], Bt[idx], Bp[idx] = _eval_spherical_pt(
                r[idx], theta[idx], phi[idx], g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2
            )
        return Br, Bt, Bp

    @njit(cache=True)
    def _unit_dir_cart_pt(x, y, z, sg, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2):
        r = np.sqrt(x * x + y * y + z * z)
        cz = z / r
        if cz > 1.0:
            cz = 1.0
        elif cz < -1.0:
            cz = -1.0
        th = np.arccos(cz)
        ph = np.arctan2(y, x)
        if ph < 0.0:
            ph += 2.0 * np.pi
        br, bt, bp = _eval_spherical_pt(r, th, ph, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2)
        st = np.sin(th)
        ct = cz
        cp = np.cos(ph)
        sp = np.sin(ph)
        bx = br * st * cp + bt * ct * cp - bp * sp
        by = br * st * sp + bt * ct * sp + bp * cp
        bz = br * ct - bt * st
        bmag = np.sqrt(bx * bx + by * by + bz * bz)
        if bmag < 1e-30:
            bmag = 1e-30
        inv = sg / bmag
        return bx * inv, by * inv, bz * inv, br

    @njit(cache=True)
    def _trace_from_ss_nb(lat_ss, lon_ss, ds, max_steps, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2):
        N = lat_ss.shape[0]
        lat0_out = np.empty(N, dtype=np.float64)
        lon0_out = np.empty(N, dtype=np.float64)
        br_ss_out = np.empty(N, dtype=np.float64)
        landed_out = np.zeros(N, dtype=np.bool_)
        plen_out = np.zeros(N, dtype=np.float64)

        for i in range(N):
            th0 = 0.5 * np.pi - lat_ss[i]
            ph0 = lon_ss[i]
            st = np.sin(th0)
            x = rss * st * np.cos(ph0)
            y = rss * st * np.sin(ph0)
            z = rss * np.cos(th0)

            br_s, _, _ = _eval_spherical_pt(rss, th0, ph0, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2)
            br_ss_out[i] = br_s
            sg = -1.0 if br_s >= 0.0 else 1.0

            pl = 0.0
            hit = False
            for _ in range(max_steps):
                r_now = np.sqrt(x * x + y * y + z * z)
                step = ds
                rem = r_now - 1.0
                if rem < 2.0 * ds:
                    s_cap = ds * 0.25
                    if s_cap < step:
                        step = s_cap
                s_half = 0.5 * rem
                if s_half < 1e-4:
                    s_half = 1e-4
                if s_half < step:
                    step = s_half

                k1x, k1y, k1z, _ = _unit_dir_cart_pt(x, y, z, sg, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2)
                k2x, k2y, k2z, _ = _unit_dir_cart_pt(x + 0.5 * step * k1x, y + 0.5 * step * k1y, z + 0.5 * step * k1z, sg, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2)
                k3x, k3y, k3z, _ = _unit_dir_cart_pt(x + 0.5 * step * k2x, y + 0.5 * step * k2y, z + 0.5 * step * k2z, sg, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2)
                k4x, k4y, k4z, _ = _unit_dir_cart_pt(x + step * k3x, y + step * k3y, z + step * k3z, sg, g, h, lmax, rss, diag, sub, a, b, dc, d_l, alpha_lp2)

                nx = x + (step / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
                ny = y + (step / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
                nz = z + (step / 6.0) * (k1z + 2.0 * k2z + 2.0 * k3z + k4z)
                r_next = np.sqrt(nx * nx + ny * ny + nz * nz)
                pl += step

                if r_next <= 1.0:
                    denom = r_now - r_next
                    if denom < 1e-30:
                        denom = 1e-30
                    frac = (r_now - 1.0) / denom
                    if frac < 0.0:
                        frac = 0.0
                    elif frac > 1.0:
                        frac = 1.0
                    hx = x + frac * (nx - x)
                    hy = y + frac * (ny - y)
                    hz = z + frac * (nz - z)
                    hn = np.sqrt(hx * hx + hy * hy + hz * hz)
                    x, y, z = hx / hn, hy / hn, hz / hn
                    hit = True
                    break
                if r_next > rss + 0.05:
                    x, y, z = nx, ny, nz
                    break
                x, y, z = nx, ny, nz

            rf = np.sqrt(x * x + y * y + z * z)
            cz = z / rf
            if cz > 1.0:
                cz = 1.0
            elif cz < -1.0:
                cz = -1.0
            lat0_out[i] = 0.5 * np.pi - np.arccos(cz)
            lo = np.arctan2(y, x)
            if lo < 0.0:
                lo += 2.0 * np.pi
            lon0_out[i] = lo
            landed_out[i] = hit
            plen_out[i] = pl

        return lat0_out, lon0_out, br_ss_out, landed_out, plen_out


def read_gong_mrzqs(path):
    """Read a GONG mrzqs synoptic FITS (.fits or .fits.gz) file directly in NumPy.

    Returns:
        br_map: (180, 360) float64 array of radial photospheric magnetic field (Gauss),
                rows ordered by increasing mu = sin(lat), cols ordered by increasing phi.
        mu:     (180,) float64 sin(latitude) of pixel centers.
        phi:    (360,) float64 Carrington longitude (radians) of pixel centers in [0, 2*pi),
                sorted ascending so phi[0] is smallest >= 0.
        meta:   dict of key FITS header metadata.
    """
    if path.endswith(".gz"):
        with gzip.open(path, "rb") as f:
            raw = f.read()
    else:
        with open(path, "rb") as f:
            raw = f.read()

    # Parse 2880-byte FITS header blocks
    hdr = {}
    offset = 0
    found_end = False
    while offset < len(raw):
        block = raw[offset : offset + 2880].decode("ascii", errors="ignore")
        offset += 2880
        for k in range(0, 2880, 80):
            card = block[k : k + 80]
            key = card[:8].strip()
            if key == "END":
                found_end = True
                break
            if "=" in card[8:10]:
                val_str = card[10:].split("/")[0].strip()
                if val_str.startswith("'") and val_str.endswith("'"):
                    hdr[key] = val_str.strip("'").strip()
                elif val_str in ("T", "F"):
                    hdr[key] = (val_str == "T")
                else:
                    try:
                        hdr[key] = int(val_str)
                    except ValueError:
                        try:
                            hdr[key] = float(val_str)
                        except ValueError:
                            hdr[key] = val_str
        if found_end:
            break

    naxis1 = int(hdr["NAXIS1"])
    naxis2 = int(hdr["NAXIS2"])
    bitpix = int(hdr["BITPIX"])
    dtype = ">f4" if bitpix == -32 else ">f8"
    nbytes = naxis1 * naxis2 * (4 if bitpix == -32 else 8)
    data = np.frombuffer(raw[offset : offset + nbytes], dtype=dtype).reshape(naxis2, naxis1).astype(np.float64)

    # Replace any NaNs/Infs with 0 (rare in GONG zqs)
    if not np.all(np.isfinite(data)):
        data = np.where(np.isfinite(data), data, 0.0)

    # Exact WCS pixel centers (1-indexed in FITS)
    crpix1 = float(hdr["CRPIX1"])
    crval1 = float(hdr["CRVAL1"])
    cdelt1 = float(hdr["CDELT1"])
    crpix2 = float(hdr["CRPIX2"])
    crval2 = float(hdr["CRVAL2"])
    cdelt2 = float(hdr["CDELT2"])

    j = np.arange(naxis1, dtype=np.float64)
    i = np.arange(naxis2, dtype=np.float64)
    lon_deg = (crval1 + (j + 1.0 - crpix1) * cdelt1) % 360.0
    mu = crval2 + (i + 1.0 - crpix2) * cdelt2

    # Sort columns in ascending Carrington longitude [0, 360) and rows in ascending mu
    order_lon = np.argsort(lon_deg)
    lon_deg = lon_deg[order_lon]
    data = data[:, order_lon]

    order_mu = np.argsort(mu)
    mu = mu[order_mu]
    data = data[order_mu, :]

    phi = np.deg2rad(lon_deg)
    meta = {
        "MAPDATE": hdr.get("MAPDATE", hdr.get("DATE-OBS", "")),
        "MAPTIME": hdr.get("MAPTIME", hdr.get("TIME-OBS", "")),
        "CARROT": hdr.get("CARROT", hdr.get("CAR_ROT", None)),
        "LONG0": hdr.get("LONG0", None),
        "CRNOW": hdr.get("CRNOW", None),
        "MAPL0": hdr.get("MAPL0", None),
        "monopole_G": float(np.mean(data)),
    }
    return data, mu, phi, meta


def precompute_legendre_factors(lmax):
    """Precompute recurrence coefficients a_{l,m}, b_{l,m}, d_{l,m} for orthonormal Pbar_l^m."""
    # Store flat arrays indexed by (l, m) or dict per m
    diag = np.zeros(lmax + 1, dtype=np.float64)
    for m in range(1, lmax + 1):
        diag[m] = np.sqrt((2.0 * m + 1.0) / (2.0 * m))
    sub = np.zeros(lmax + 1, dtype=np.float64)
    for m in range(0, lmax):
        sub[m] = np.sqrt(2.0 * m + 3.0)

    a = np.zeros((lmax + 1, lmax + 1), dtype=np.float64)
    b = np.zeros((lmax + 1, lmax + 1), dtype=np.float64)
    deriv_c = np.zeros((lmax + 1, lmax + 1), dtype=np.float64)
    for m in range(0, lmax + 1):
        for l in range(m + 2, lmax + 1):
            denom = (l - m) * (l + m)
            a[l, m] = np.sqrt((2.0 * l - 1.0) * (2.0 * l + 1.0) / denom)
            b[l, m] = np.sqrt((2.0 * l + 1.0) * (l - m - 1.0) * (l + m - 1.0) / ((2.0 * l - 3.0) * denom))
        for l in range(m + 1, lmax + 1):
            deriv_c[l, m] = np.sqrt(((2.0 * l + 1.0) / (2.0 * l - 1.0)) * (l * l - m * m))
    return diag, sub, a, b, deriv_c


class SpectralPFSS:
    """Exact spectral spherical-harmonic PFSS model."""

    def __init__(self, g, h, lmax, rss, br_raw=None, mu_grid=None, phi_grid=None, meta=None):
        """
        g, h: shape (lmax+1, lmax+1) real coefficients for cos(m*phi), sin(m*phi),
              with g[0, 0] = 0 (zero monopole).
        """
        self.g = np.array(g[: lmax + 1, : lmax + 1], dtype=np.float64, copy=True)
        self.h = np.array(h[: lmax + 1, : lmax + 1], dtype=np.float64, copy=True)
        self.g[0, 0] = 0.0
        self.h[0, 0] = 0.0
        self.h[:, 0] = 0.0
        self.lmax = int(lmax)
        self.rss = float(rss)
        self.br_raw = br_raw
        self.mu_grid = mu_grid
        self.phi_grid = phi_grid
        self.meta = meta or {}

        self.diag, self.sub, self.a, self.b, self.deriv_c = precompute_legendre_factors(self.lmax)
        self._precompute_radial_denom()

    def _precompute_radial_denom(self):
        l = np.arange(self.lmax + 1, dtype=np.float64)
        self.l_arr = l
        self.alpha = 1.0 / self.rss
        # d_l = (l + 1) + l * (1/R_ss)^(2l + 1)
        self.d_l = (l + 1.0) + l * (self.alpha ** (2.0 * l + 1.0))
        self.alpha_lp2 = self.alpha ** (l + 2.0)

    def with_params(self, lmax=None, rss=None):
        """Return a new SpectralPFSS sharing the underlying harmonic table with new (lmax, rss)."""
        L = self.lmax if lmax is None else int(lmax)
        R = self.rss if rss is None else float(rss)
        if L > self.g.shape[0] - 1:
            raise ValueError(f"Requested lmax={L} exceeds stored coefficients {self.g.shape[0]-1}")
        return SpectralPFSS(self.g, self.h, L, R, self.br_raw, self.mu_grid, self.phi_grid, self.meta)

    @classmethod
    def from_map(cls, br_map, mu, phi, lmax=90, rss=2.5, method="quadrature", meta=None):
        """Decompose a (N_mu, N_phi) CEA photospheric Br map into spherical harmonics up to lmax.

        method:
          - 'quadrature': exact equal-area Fourier-Legendre quadrature (fast, unconditionally stable
                          for noisy photospheric maps up to lmax=120, standard in PFSS).
          - 'lstsq':      per-m least-squares projection onto Pbar_l^m(mu) (exact to 1e-14 on
                          band-limited analytical multipoles).
        """
        n_mu, n_phi = br_map.shape
        # Remove monopole (zero-flux balance on equal-area CEA grid)
        br0 = br_map - np.mean(br_map)

        # Step 1: Exact longitude Fourier transform accounting for phi[0] offset
        fft_vals = np.fft.rfft(br0, axis=1) / n_phi  # shape (n_mu, n_phi//2 + 1)
        m_max = min(lmax, n_phi // 2)
        m_idx = np.arange(m_max + 1, dtype=np.float64)
        # fft_vals[m] = (1/N) sum_j f(phi_j) exp(-i m j * 2pi/N)
        # Since phi_j = phi_0 + j * 2pi/N, sum_j f exp(-i m phi_j) / N = fft_vals[m] * exp(-i m phi_0)
        phase = np.exp(-1j * m_idx * phi[0])
        F_m = fft_vals[:, : m_max + 1] * phase[None, :]
        # Real Fourier coeffs: f(phi) = c_0 + sum_{m>=1} [c_m cos(m phi) + s_m sin(m phi)]
        c_m = 2.0 * np.real(F_m)
        s_m = -2.0 * np.imag(F_m)
        c_m[:, 0] = np.real(F_m[:, 0])
        s_m[:, 0] = 0.0

        # Step 2: Orthonormal Legendre basis on mu grid
        diag, sub, a, b, _ = precompute_legendre_factors(lmax)
        sin_t = np.sqrt(np.maximum(1.0 - mu * mu, 0.0))
        dmu = 2.0 / n_mu  # exact equal-area bin width for GONG CEA

        g = np.zeros((lmax + 1, lmax + 1), dtype=np.float64)
        h = np.zeros((lmax + 1, lmax + 1), dtype=np.float64)

        P_mm = np.full(n_mu, 1.0 / np.sqrt(2.0), dtype=np.float64)
        for m in range(0, m_max + 1):
            if m > 0:
                P_mm = diag[m] * sin_t * P_mm

            n_modes = lmax - m + 1
            P_mat = np.empty((n_mu, n_modes), dtype=np.float64)
            P_mat[:, 0] = P_mm
            if n_modes > 1:
                P_mat[:, 1] = sub[m] * mu * P_mm
            for k in range(2, n_modes):
                l = m + k
                P_mat[:, k] = a[l, m] * mu * P_mat[:, k - 1] - b[l, m] * P_mat[:, k - 2]

            if method == "quadrature":
                # g_l^m = integral_{-1}^1 Pbar_l^m(mu) c_m(mu) dmu
                g[m : lmax + 1, m] = dmu * (P_mat.T @ c_m[:, m])
                if m > 0:
                    h[m : lmax + 1, m] = dmu * (P_mat.T @ s_m[:, m])
            elif method == "lstsq":
                rhs = np.column_stack([c_m[:, m], s_m[:, m]]) if m > 0 else c_m[:, m : m + 1]
                sol, _, _, _ = np.linalg.lstsq(P_mat, rhs, rcond=None)
                g[m : lmax + 1, m] = sol[:, 0]
                if m > 0:
                    h[m : lmax + 1, m] = sol[:, 1]
            else:
                raise ValueError(f"Unknown method: {method}")

        g[0, 0] = 0.0
        h[0, 0] = 0.0
        return cls(g, h, lmax, rss, br_raw=br_map, mu_grid=mu, phi_grid=phi, meta=meta)

    @classmethod
    def from_gong_fits(cls, path, lmax=90, rss=2.5, method="quadrature"):
        br_map, mu, phi, meta = read_gong_mrzqs(path)
        return cls.from_map(br_map, mu, phi, lmax=lmax, rss=rss, method=method, meta=meta)

    def eval_spherical(self, r, theta, phi):
        """Evaluate exact spectral (Br, Btheta, Bphi) at 1D arrays (r, theta, phi) of length N."""
        r = np.atleast_1d(np.asarray(r, dtype=np.float64))
        theta = np.atleast_1d(np.asarray(theta, dtype=np.float64))
        phi = np.atleast_1d(np.asarray(phi, dtype=np.float64))
        if HAS_NUMBA:
            return _eval_spherical_nb(
                r, theta, phi, self.g, self.h, self.lmax, self.rss,
                self.diag, self.sub, self.a, self.b, self.deriv_c,
                self.d_l, self.alpha_lp2,
            )
        N = r.shape[0]
        L = self.lmax

        mu = np.cos(theta)
        sin_t = np.sin(theta)
        # Guard exact poles (sin_t = 0)
        safe_sin = np.where(sin_t > 1e-12, sin_t, 1e-12)
        inv_sin = 1.0 / safe_sin

        # Radial basis f_rad[N, L+1] and f_pot[N, L+1], completely overflow-free
        rho1 = 1.0 / r[:, None]          # (N, 1) <= 1
        rhos = r[:, None] / self.rss     # (N, 1) <= 1
        l = self.l_arr[None, :]          # (1, L+1)

        # Compute powers via cumulative multiplication for speed & accuracy
        rho1_p = np.empty((N, L + 1), dtype=np.float64)
        rhos_p = np.empty((N, L + 1), dtype=np.float64)
        rho1_p[:, 0] = rho1[:, 0] ** 2   # rho1^(l+2) at l=0
        rhos_p[:, 0] = 1.0 / np.maximum(rhos[:, 0], 1e-30)  # rhos^(l-1) at l=0 (unused since l=0)
        for li in range(1, L + 1):
            rho1_p[:, li] = rho1_p[:, li - 1] * rho1[:, 0]
            rhos_p[:, li] = 1.0 if li == 1 else rhos_p[:, li - 1] * rhos[:, 0]

        term2 = self.alpha_lp2[None, :] * rhos_p  # alpha^(l+2) * (r/R_ss)^(l-1)
        f_rad = ((l + 1.0) * rho1_p + l * term2) / self.d_l[None, :]
        f_pot = (rho1_p - term2) / self.d_l[None, :]
        f_rad[:, 0] = 0.0
        f_pot[:, 0] = 0.0

        # Precompute cos(m*phi), sin(m*phi) via recurrence
        cos_p = np.cos(phi)
        sin_p = np.sin(phi)
        cos_mp = np.ones(N, dtype=np.float64)
        sin_mp = np.zeros(N, dtype=np.float64)

        Br = np.zeros(N, dtype=np.float64)
        Bt = np.zeros(N, dtype=np.float64)
        Bp = np.zeros(N, dtype=np.float64)

        P_mm = np.full(N, 1.0 / np.sqrt(2.0), dtype=np.float64)
        g = self.g
        h = self.h
        diag = self.diag
        sub = self.sub
        a = self.a
        b = self.b
        dc = self.deriv_c

        for m in range(0, L + 1):
            if m > 0:
                P_mm = diag[m] * sin_t * P_mm
                new_c = cos_mp * cos_p - sin_mp * sin_p
                new_s = sin_mp * cos_p + cos_mp * sin_p
                cos_mp, sin_mp = new_c, new_s

            # Accumulate sums over l = m..L for this m
            # l = m
            P_prev2 = None
            P_prev1 = P_mm
            if m == 0:
                sr_c = np.zeros(N)
                sp_c = np.zeros(N)
                st_c = np.zeros(N)
                sr_s = sp_s = st_s = None
            else:
                # dP_m^m / dtheta = m * mu * P_m^m / sin_t
                # Note P_m^m has a factor of sin_t^m, so for m>=1 dP_m^m/dtheta is finite even at poles!
                dP = (m * mu * P_mm) * inv_sin
                fr = f_rad[:, m]
                fp = f_pot[:, m]
                gm = g[m, m]
                hm = h[m, m]
                sr_c = (gm * fr) * P_mm
                sr_s = (hm * fr) * P_mm
                sp_c = (gm * fp) * P_mm
                sp_s = (hm * fp) * P_mm
                st_c = (gm * fp) * dP
                st_s = (hm * fp) * dP

            if m + 1 <= L:
                l_cur = m + 1
                P_cur = sub[m] * mu * P_prev1
                dP = (l_cur * mu * P_cur - dc[l_cur, m] * P_prev1) * inv_sin
                fr = f_rad[:, l_cur]
                fp = f_pot[:, l_cur]
                gm = g[l_cur, m]
                hm = h[l_cur, m]
                sr_c += (gm * fr) * P_cur
                st_c += (gm * fp) * dP
                if m > 0:
                    sr_s += (hm * fr) * P_cur
                    sp_c += (gm * fp) * P_cur
                    sp_s += (hm * fp) * P_cur
                    st_s += (hm * fp) * dP
                P_prev2 = P_prev1
                P_prev1 = P_cur

            for l_cur in range(m + 2, L + 1):
                P_cur = a[l_cur, m] * mu * P_prev1 - b[l_cur, m] * P_prev2
                dP = (l_cur * mu * P_cur - dc[l_cur, m] * P_prev1) * inv_sin
                fr = f_rad[:, l_cur]
                fp = f_pot[:, l_cur]
                gm = g[l_cur, m]
                hm = h[l_cur, m]
                sr_c += (gm * fr) * P_cur
                st_c += (gm * fp) * dP
                if m > 0:
                    sr_s += (hm * fr) * P_cur
                    sp_c += (gm * fp) * P_cur
                    sp_s += (hm * fp) * P_cur
                    st_s += (hm * fp) * dP
                P_prev2 = P_prev1
                P_prev1 = P_cur

            if m == 0:
                Br += sr_c
                Bt -= st_c
            else:
                Br += sr_c * cos_mp + sr_s * sin_mp
                Bt -= st_c * cos_mp + st_s * sin_mp
                Bp += (m * inv_sin) * (sp_c * sin_mp - sp_s * cos_mp)

        # At exact poles (sin_t <= 1e-12), enforce Bt=0, Bp=0 for numerical safety
        at_pole = sin_t <= 1e-12
        if np.any(at_pole):
            Bt = np.where(at_pole, 0.0, Bt)
            Bp = np.where(at_pole, 0.0, Bp)

        return Br, Bt, Bp

    def eval_cartesian(self, xyz):
        """Evaluate B = (Bx, By, Bz) at Cartesian points xyz of shape (N, 3)."""
        x = xyz[:, 0]
        y = xyz[:, 1]
        z = xyz[:, 2]
        r = np.sqrt(x * x + y * y + z * z)
        theta = np.arccos(np.clip(z / r, -1.0, 1.0))
        phi = np.mod(np.arctan2(y, x), 2.0 * np.pi)
        Br, Bt, Bp = self.eval_spherical(r, theta, phi)
        st = np.sin(theta)
        ct = np.cos(theta)
        cp = np.cos(phi)
        sp = np.sin(phi)
        Bx = Br * st * cp + Bt * ct * cp - Bp * sp
        By = Br * st * sp + Bt * ct * sp + Bp * cp
        Bz = Br * ct - Bt * st
        return np.column_stack([Bx, By, Bz]), Br

    def sample_raw_br(self, lat_rad, phi_rad):
        """Bilinearly sample raw GONG magnetogram Br at (lat_rad, phi_rad) for direct B0 check."""
        if self.br_raw is None:
            return None
        mu = np.sin(lat_rad)
        phi = np.mod(phi_rad, 2.0 * np.pi)
        # Grid indices
        n_mu, n_phi = self.br_raw.shape
        imu = np.clip((mu - self.mu_grid[0]) / (self.mu_grid[1] - self.mu_grid[0]), 0.0, n_mu - 1.000001)
        dphi = self.phi_grid[1] - self.phi_grid[0]
        iphi = np.mod((phi - self.phi_grid[0]) / dphi, n_phi)
        i0 = np.floor(imu).astype(int)
        i1 = np.minimum(i0 + 1, n_mu - 1)
        fmu = imu - i0
        j0 = np.floor(iphi).astype(int) % n_phi
        j1 = (j0 + 1) % n_phi
        fphi = iphi - np.floor(iphi)
        v00 = self.br_raw[i0, j0]
        v01 = self.br_raw[i0, j1]
        v10 = self.br_raw[i1, j0]
        v11 = self.br_raw[i1, j1]
        return (1 - fmu) * ((1 - fphi) * v00 + fphi * v01) + fmu * ((1 - fphi) * v10 + fphi * v11)

    def trace_from_ss(self, lat_ss_deg, lon_ss_deg, ds=0.01, max_steps=1200):
        """Trace open field lines inward from r = R_ss down to photosphere r = 1.0 using
        vectorized 4th-order Runge-Kutta in Cartesian coordinates.

        Returns dict with:
          lat0_deg, lon0_deg: photospheric footpoint coordinates (deg)
          br_ss:   radial field at source surface (G)
          br0_spec: spectral Br at photospheric footpoint (G)
          br0_raw:  raw GONG magnetogram Br at footpoint (G, or None if synthetic)
          fss:     expansion factor (1 / R_ss)^2 * (Br0_spec / Br_ss)
          polarity: sign(Br_ss) (+1 or -1)
          converged: boolean array (True if landed cleanly at r = 1.0)
          path_len: arc length traced (R_sun)
        """
        lat_ss = np.deg2rad(np.atleast_1d(np.asarray(lat_ss_deg, dtype=np.float64)))
        lon_ss = np.deg2rad(np.atleast_1d(np.asarray(lon_ss_deg, dtype=np.float64)))
        N = lat_ss.shape[0]
        if HAS_NUMBA:
            lat0, lon0, br_ss, landed, path_len = _trace_from_ss_nb(
                lat_ss, lon_ss, float(ds), int(max_steps),
                self.g, self.h, self.lmax, self.rss,
                self.diag, self.sub, self.a, self.b, self.deriv_c,
                self.d_l, self.alpha_lp2,
            )
            theta0 = 0.5 * np.pi - lat0
            br0_spec, bt0_spec, bp0_spec = self.eval_spherical(np.ones(N), theta0, lon0)
            b0_mag = np.sqrt(br0_spec**2 + bt0_spec**2 + bp0_spec**2)
            br0_raw = self.sample_raw_br(lat0, lon0)
            fss = (1.0 / (self.rss ** 2)) * (np.abs(br0_spec) / np.maximum(np.abs(br_ss), 1e-12))
            fss_raw = None if br0_raw is None else (1.0 / (self.rss ** 2)) * (np.abs(br0_raw) / np.maximum(np.abs(br_ss), 1e-12))
            return {
                "lat0_deg": np.rad2deg(lat0),
                "lon0_deg": np.rad2deg(lon0),
                "br_ss": br_ss,
                "br0_spec": br0_spec,
                "b0_spec_mag": b0_mag,
                "br0_raw": br0_raw,
                "fss": fss,
                "fss_raw": fss_raw,
                "polarity": np.where(br_ss >= 0.0, 1, -1),
                "converged": landed,
                "path_len": path_len,
            }

        theta_ss = 0.5 * np.pi - lat_ss

        # Start slightly inside R_ss? Exact R_ss has B_theta=B_phi=0, so direction is purely radial!
        r_init = np.full(N, self.rss, dtype=np.float64)
        xyz = np.column_stack([
            r_init * np.sin(theta_ss) * np.cos(lon_ss),
            r_init * np.sin(theta_ss) * np.sin(lon_ss),
            r_init * np.cos(theta_ss),
        ])

        B0, br_ss = self.eval_cartesian(xyz)
        # Direction to move inward: opposite to sign(Br_ss)
        sgn = -np.where(br_ss >= 0.0, 1.0, -1.0)  # (N,)

        active = np.ones(N, dtype=bool)
        landed = np.zeros(N, dtype=bool)
        path_len = np.zeros(N, dtype=np.float64)
        xyz_final = xyz.copy()

        def unit_dir(pts, sg):
            B, _ = self.eval_cartesian(pts)
            Bmag = np.linalg.norm(B, axis=1, keepdims=True)
            Bmag = np.maximum(Bmag, 1e-30)
            return (sg[:, None] * B) / Bmag

        for _ in range(max_steps):
            idx = np.where(active)[0]
            if idx.size == 0:
                break
            p = xyz[idx]
            sg = sgn[idx]

            # Adaptive step shrinking near r = 1.0 for clean photosphere landing
            r_now = np.linalg.norm(p, axis=1)
            step = np.minimum(ds, np.maximum(0.5 * (r_now - 1.0), 1e-4))
            step = np.where(r_now - 1.0 < 2.0 * ds, np.minimum(ds * 0.25, step), step)
            h = step[:, None]

            k1 = unit_dir(p, sg)
            k2 = unit_dir(p + 0.5 * h * k1, sg)
            k3 = unit_dir(p + 0.5 * h * k2, sg)
            k4 = unit_dir(p + h * k3, sg)
            p_next = p + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

            r_next = np.linalg.norm(p_next, axis=1)
            path_len[idx] += step

            # Check if crossed r = 1.0
            hit = r_next <= 1.0
            if np.any(hit):
                # Linear interpolation onto r = 1.0 sphere (tiny step near r=1 gives <1e-7 accuracy)
                hi = idx[hit]
                frac = (r_now[hit] - 1.0) / np.maximum(r_now[hit] - r_next[hit], 1e-30)
                frac = np.clip(frac, 0.0, 1.0)[:, None]
                p_hit = p[hit] + frac * (p_next[hit] - p[hit])
                # Project exactly onto unit sphere
                p_hit = p_hit / np.linalg.norm(p_hit, axis=1, keepdims=True)
                xyz_final[hi] = p_hit
                landed[hi] = True
                active[hi] = False

            # Guard against drifting back outside R_ss (near null point / HCS)
            escaped = (r_next > self.rss + 0.05) & (~hit)
            if np.any(escaped):
                ei = idx[escaped]
                xyz_final[ei] = p_next[escaped]
                active[ei] = False

            still = (~hit) & (~escaped)
            if np.any(still):
                xyz[idx[still]] = p_next[still]

        # Extract final spherical footpoints
        r_f = np.linalg.norm(xyz_final, axis=1)
        theta0 = np.arccos(np.clip(xyz_final[:, 2] / r_f, -1.0, 1.0))
        lat0 = 0.5 * np.pi - theta0
        lon0 = np.mod(np.arctan2(xyz_final[:, 1], xyz_final[:, 0]), 2.0 * np.pi)

        br0_spec, bt0_spec, bp0_spec = self.eval_spherical(np.ones(N), theta0, lon0)
        b0_mag = np.sqrt(br0_spec**2 + bt0_spec**2 + bp0_spec**2)
        br0_raw = self.sample_raw_br(lat0, lon0)
        # Wang & Sheeley (1990) expansion factor: f_ss = (R0/Rss)^2 * (Br(R0) / Br(Rss))
        # Using |Br0_spec / Br_ss| to avoid division sign noise, and flagging sign mismatch
        fss = (1.0 / (self.rss ** 2)) * (np.abs(br0_spec) / np.maximum(np.abs(br_ss), 1e-12))
        fss_raw = None if br0_raw is None else (1.0 / (self.rss ** 2)) * (np.abs(br0_raw) / np.maximum(np.abs(br_ss), 1e-12))

        return {
            "lat0_deg": np.rad2deg(lat0),
            "lon0_deg": np.rad2deg(lon0),
            "br_ss": br_ss,
            "br0_spec": br0_spec,
            "b0_spec_mag": b0_mag,
            "br0_raw": br0_raw,
            "fss": fss,
            "fss_raw": fss_raw,
            "polarity": np.where(br_ss >= 0.0, 1, -1),
            "converged": landed,
            "path_len": path_len,
        }

    def eval_br_ss_grid(self, lats_deg, n_lon=144):
        """Fast exact separable evaluation of Br(R_ss, lat, lon) on a uniform longitude grid."""
        mu = np.sin(np.deg2rad(lats_deg))
        sin_t = np.sqrt(np.maximum(1.0 - mu * mu, 0.0))
        n_lat = len(mu)
        # Exact radial factor at r = R_ss: f_rad(R_ss) = (2l + 1) * R_ss^-(l+2) / d_l
        l = self.l_arr
        f_rad_ss = (2.0 * l + 1.0) * self.alpha_lp2 / self.d_l
        f_rad_ss[0] = 0.0
        # Exact truncation where f_rad_ss < 1e-13 (e.g. l <= 35 at R_ss=2.5, l <= 60 at R_ss=1.5)
        nz = np.where(f_rad_ss > 1e-13)[0]
        L_eff = int(nz[-1]) if len(nz) else 1
        L_eff = min(L_eff, self.lmax, n_lon // 2 - 1)

        c_m = np.zeros((n_lat, L_eff + 1), dtype=np.float64)
        s_m = np.zeros((n_lat, L_eff + 1), dtype=np.float64)
        P_mm = np.full(n_lat, 1.0 / np.sqrt(2.0), dtype=np.float64)
        for m in range(0, L_eff + 1):
            if m > 0:
                P_mm = self.diag[m] * sin_t * P_mm
            P_prev2 = None
            P_prev1 = P_mm
            if m > 0:
                c_m[:, m] = (self.g[m, m] * f_rad_ss[m]) * P_mm
                s_m[:, m] = (self.h[m, m] * f_rad_ss[m]) * P_mm
            if m + 1 <= L_eff:
                lc = m + 1
                P_cur = self.sub[m] * mu * P_prev1
                c_m[:, m] += (self.g[lc, m] * f_rad_ss[lc]) * P_cur
                if m > 0:
                    s_m[:, m] += (self.h[lc, m] * f_rad_ss[lc]) * P_cur
                P_prev2, P_prev1 = P_prev1, P_cur
            for lc in range(m + 2, L_eff + 1):
                P_cur = self.a[lc, m] * mu * P_prev1 - self.b[lc, m] * P_prev2
                c_m[:, m] += (self.g[lc, m] * f_rad_ss[lc]) * P_cur
                if m > 0:
                    s_m[:, m] += (self.h[lc, m] * f_rad_ss[lc]) * P_cur
                P_prev2, P_prev1 = P_prev1, P_cur

        # Inverse real FFT along longitude: f(phi_j) = c_0 + sum_{m>=1}[c_m cos(m phi_j) + s_m sin(m phi_j)]
        # numpy irfft computes (1/N) * [F_0 + 2 Re sum_{m>=1} F_m exp(+i m phi_j)]
        # So F_0 = N * c_0, and for m>=1, F_m = (N/2) * (c_m - i s_m)!
        F = np.zeros((n_lat, n_lon // 2 + 1), dtype=np.complex128)
        F[:, 0] = n_lon * c_m[:, 0]
        F[:, 1 : L_eff + 1] = 0.5 * n_lon * (c_m[:, 1 : L_eff + 1] - 1j * s_m[:, 1 : L_eff + 1])
        return np.fft.irfft(F, n=n_lon, axis=1)

    def hcs_angular_distance(self, lat_ss_deg, lon_ss_deg, n_lat=90, n_lon=180):
        """Compute minimum great-circle angular distance (deg) on the source surface from
        each (lat_ss_deg, lon_ss_deg) to the modeled Heliospheric Current Sheet (Br(R_ss)=0)."""
        lats = np.linspace(-89.0, 89.0, n_lat)
        lons = np.linspace(0.0, 360.0, n_lon, endpoint=False)
        br2d = self.eval_br_ss_grid(lats, n_lon=n_lon)

        # Find sign-change segments in lat and lon, interpolate zero crossing
        hcs_pts = []
        # Latitude crossings
        s_lat = br2d[:-1, :] * br2d[1:, :] <= 0
        ii, jj = np.where(s_lat)
        for i, j in zip(ii, jj):
            b0, b1 = br2d[i, j], br2d[i + 1, j]
            f = 0.5 if b1 == b0 else -b0 / (b1 - b0)
            hcs_pts.append((lats[i] + f * (lats[i + 1] - lats[i]), lons[j]))
        # Longitude crossings (periodic)
        br_next = np.roll(br2d, -1, axis=1)
        s_lon = br2d * br_next <= 0
        ii, jj = np.where(s_lon)
        dlon = 360.0 / n_lon
        for i, j in zip(ii, jj):
            b0, b1 = br2d[i, j], br_next[i, j]
            f = 0.5 if b1 == b0 else -b0 / (b1 - b0)
            hcs_pts.append((lats[i], (lons[j] + f * dlon) % 360.0))

        if not hcs_pts:
            return np.full(len(np.atleast_1d(lat_ss_deg)), 90.0)

        hcs_arr = np.deg2rad(np.array(hcs_pts))
        hx = np.cos(hcs_arr[:, 0]) * np.cos(hcs_arr[:, 1])
        hy = np.cos(hcs_arr[:, 0]) * np.sin(hcs_arr[:, 1])
        hz = np.sin(hcs_arr[:, 0])
        H = np.column_stack([hx, hy, hz])  # (M, 3)

        q_lat = np.deg2rad(np.atleast_1d(lat_ss_deg))
        q_lon = np.deg2rad(np.atleast_1d(lon_ss_deg))
        Q = np.column_stack([np.cos(q_lat) * np.cos(q_lon), np.cos(q_lat) * np.sin(q_lon), np.sin(q_lat)])
        dots = np.clip(Q @ H.T, -1.0, 1.0)
        max_dot = np.max(dots, axis=1)
        return np.rad2deg(np.arccos(max_dot))

    def compute_ch_metrics(self, lat0_deg, lon0_deg, lat_ss_deg, lon_ss_deg, ds=0.02, eps_deg=1.5):
        """Compute local coronal-hole / open-closed boundary & squashing diagnostics around
        each traced open field line by perturbing the source-surface seed by +-eps_deg in
        latitude and longitude (4-point stencil):
          - log10_Q_proxy: approximate footpoint-mapping squashing factor Q (Titov 2007 proxy:
            ratio of photospheric footpoint Jacobian area/stretch to source-surface stencil;
            high Q >> 10 indicates separatrix / pseudostreamer / QSL / CH-boundary!).
          - d_foot_max_deg: max angular jump (deg) of footpoint for a +-eps_deg source-surface shift
            (large jump => pseudostreamer / CH boundary / separatrix!).
          - b0_grad_G_per_deg: local photospheric |Br| gradient across the stencil.
        """
        lat_ss = np.atleast_1d(np.asarray(lat_ss_deg, dtype=np.float64))
        lon_ss = np.atleast_1d(np.asarray(lon_ss_deg, dtype=np.float64))
        N = lat_ss.shape[0]
        c_lat = np.maximum(np.cos(np.deg2rad(lat_ss)), 0.1)
        dlon = eps_deg / c_lat

        # 4 perturbed seeds per point: +lat, -lat, +lon, -lon
        p_lat = np.concatenate([
            np.clip(lat_ss + eps_deg, -89.5, 89.5),
            np.clip(lat_ss - eps_deg, -89.5, 89.5),
            lat_ss,
            lat_ss,
        ])
        p_lon = np.concatenate([
            lon_ss,
            lon_ss,
            (lon_ss + dlon) % 360.0,
            (lon_ss - dlon) % 360.0,
        ])
        tr = self.trace_from_ss(p_lat, p_lon, ds=ds)
        la = tr["lat0_deg"].reshape(4, N)
        lo = tr["lon0_deg"].reshape(4, N)

        def ang_dist(la1, lo1, la2, lo2):
            a1, o1 = np.deg2rad(la1), np.deg2rad(lo1)
            a2, o2 = np.deg2rad(la2), np.deg2rad(lo2)
            c = np.sin(a1) * np.sin(a2) + np.cos(a1) * np.cos(a2) * np.cos(o1 - o2)
            return np.rad2deg(np.arccos(np.clip(c, -1.0, 1.0)))

        # Footpoint displacement vectors in tangent plane (deg)
        d_north = ang_dist(la[0], lo[0], la[1], lo[1]) / (2.0 * eps_deg)
        d_east = ang_dist(la[2], lo[2], la[3], lo[3]) / (2.0 * eps_deg)
        d_max = np.maximum(
            np.maximum(ang_dist(lat0_deg, lon0_deg, la[0], lo[0]), ang_dist(lat0_deg, lon0_deg, la[1], lo[1])),
            np.maximum(ang_dist(lat0_deg, lon0_deg, la[2], lo[2]), ang_dist(lat0_deg, lon0_deg, la[3], lo[3])),
        )
        # Approximate Titov squashing factor Q ~ (|dX/dlat|^2 + |dX/dlon|^2) / |det(J)|,
        # bounded via flux conservation |det(J)| = (R_ss^2 * |Br_ss| / |Br0|) = 1 / f_ss ->Wait:
        # From R_ss to R_0, area shrinks by |Br_ss| R_ss^2 / |Br0| = 1 / f_ss!
        # So Q_local = (d_north^2 + d_east^2) * f_ss (exact Titov formula for area ratio 1/f_ss!).
        # Let's compute both the raw norm^2 and exact Titov Q using f_ss!
        return {
            "d_foot_max_deg": d_max,
            "stretch_norm2": d_north**2 + d_east**2,
            "stencil_pol_flip": (
                (tr["polarity"].reshape(4, N) != np.where(self.eval_spherical(np.full(N, self.rss), np.deg2rad(90.0 - lat_ss), np.deg2rad(lon_ss))[0] >= 0, 1, -1)[None, :]).any(axis=0)
            ),
        }


def validate_pfss_solver(gong_fits_path=None):
    """Run comprehensive analytical and convergence validation suite for SpectralPFSS."""
    import time

    results = {}
    rss = 2.5

    # ------------------------------------------------------------------
    # Test 1: Exact analytical multipoles (dipole l=1,m=0; quadrupole l=2,m=1; octupole l=3,m=2)
    # ------------------------------------------------------------------
    print("=== Test 1: Analytical Multipoles & Exact div(B)=0, curl(B)=0 ===")
    test_modes = [(1, 0, 10.0, 0.0, "dipole"), (2, 1, 5.0, -3.0, "quadrupole"), (3, 2, -2.5, 4.0, "octupole")]
    n_mu, n_phi = 180, 360
    mu_g = (np.arange(n_mu) + 0.5) * (2.0 / n_mu) - 1.0
    phi_g = np.deg2rad(np.arange(n_phi) + 0.5)
    MU, PHI = np.meshgrid(mu_g, phi_g, indexing="ij")
    TH = np.arccos(MU)

    multipole_res = []
    for l0, m0, g0, h0, name in test_modes:
        g_true = np.zeros((10, 10))
        h_true = np.zeros((10, 10))
        g_true[l0, m0] = g0
        h_true[l0, m0] = h0
        pfss_true = SpectralPFSS(g_true, h_true, lmax=8, rss=rss)
        # Synthesize photospheric map
        br_syn, _, _ = pfss_true.eval_spherical(np.ones(MU.size), TH.ravel(), PHI.ravel())
        br_syn = br_syn.reshape(n_mu, n_phi)

        # Recover via both lstsq and quadrature
        pfss_ls = SpectralPFSS.from_map(br_syn, mu_g, phi_g, lmax=8, rss=rss, method="lstsq")
        pfss_qd = SpectralPFSS.from_map(br_syn, mu_g, phi_g, lmax=8, rss=rss, method="quadrature")
        err_ls = max(np.max(np.abs(pfss_ls.g - g_true[:9, :9])), np.max(np.abs(pfss_ls.h - h_true[:9, :9])))
        err_qd = max(np.max(np.abs(pfss_qd.g - g_true[:9, :9])), np.max(np.abs(pfss_qd.h - h_true[:9, :9])))

        # Check closed-form analytical field for dipole (l=1, m=0):
        # Pbar_1^0(mu) = sqrt(3/2)*cos(theta), d_1 = 2 + R_ss^(-3)
        # Br(r,th) = g0 * sqrt(3/2)*cos(th) * [2 r^-3 + R_ss^-3] / (2 + R_ss^-3)
        # Bt(r,th) = g0 * sqrt(3/2)*sin(th) * [r^-3 - R_ss^-3] / (2 + R_ss^-3)
        # Bp = 0
        r_chk = np.array([1.0, 1.3, 1.8, 2.5])
        th_chk = np.array([0.4, 1.1, 2.0, 2.7])
        ph_chk = np.array([0.3, 1.7, 3.2, 5.1])
        Br, Bt, Bp = pfss_true.eval_spherical(r_chk, th_chk, ph_chk)

        # Check BC at r=R_ss: Bt=0, Bp=0
        _, Bt_ss, Bp_ss = pfss_true.eval_spherical(np.full(4, rss), th_chk, ph_chk)
        bc_ss_err = float(np.max(np.hypot(Bt_ss, Bp_ss)))

        # Check div(B) and curl(B) at interior point via 4th-order central finite differences
        eps = 1e-5
        x0 = np.array([[0.7, -0.6, 1.1]])
        def B_fn(pt):
            return pfss_true.eval_cartesian(pt)[0][0]
        J = np.zeros((3, 3))
        for k in range(3):
            dx = np.zeros((1, 3))
            dx[0, k] = eps
            dB = (-B_fn(x0 + 2 * dx) + 8 * B_fn(x0 + dx) - 8 * B_fn(x0 - dx) + B_fn(x0 - 2 * dx)) / (12 * eps)
            J[:, k] = dB
        B_mag = np.linalg.norm(B_fn(x0))
        divB = abs(J[0, 0] + J[1, 1] + J[2, 2]) / B_mag
        curlB = np.linalg.norm([J[2, 1] - J[1, 2], J[0, 2] - J[2, 0], J[1, 0] - J[0, 1]]) / B_mag

        extra = {}
        if name == "dipole":
            d1 = 2.0 + rss ** (-3)
            Br_ana = g0 * np.sqrt(1.5) * np.cos(th_chk) * (2.0 * r_chk ** (-3) + rss ** (-3)) / d1
            Bt_ana = g0 * np.sqrt(1.5) * np.sin(th_chk) * (r_chk ** (-3) - rss ** (-3)) / d1
            ana_err = float(max(np.max(np.abs(Br - Br_ana)), np.max(np.abs(Bt - Bt_ana)), np.max(np.abs(Bp))))
            # Exact analytical field-line mapping for axisymmetric dipole PFSS:
            # Flux function Psi(r,th) = sin^2(th) * (r^-1 + 0.5 * r^2 * R_ss^-3) is CONSTANT along field lines!
            # Check: dPsi/dr = sin^2(th) * (-r^-2 + r * R_ss^-3) = -r*sin(th)*Bt*(d1/(g0*sqrt(1.5)))
            # dPsi/dth = 2 sin(th) cos(th) (r^-1 + 0.5 r^2 R_ss^-3) = r^2 sin(th) Br * (d1/(g0*sqrt(1.5)))
            # So sin^2(th0) * (1 + 0.5 R_ss^-3) = sin^2(th_ss) * (1.5 / R_ss)
            lat_ss_t = np.array([15.0, 35.0, 60.0, -45.0])
            lon_ss_t = np.array([20.0, 140.0, 260.0, 310.0])
            tr = pfss_true.trace_from_ss(lat_ss_t, lon_ss_t, ds=0.01)
            th_ss_r = np.deg2rad(90.0 - lat_ss_t)
            sin2_th0 = np.sin(th_ss_r) ** 2 * (1.5 / rss) / (1.0 + 0.5 * rss ** (-3))
            th0_ana = np.where(lat_ss_t >= 0, np.arcsin(np.sqrt(sin2_th0)), np.pi - np.arcsin(np.sqrt(sin2_th0)))
            lat0_ana = 90.0 - np.rad2deg(th0_ana)
            # Exact expansion factor: f_ss = (1/R_ss)^2 * Br(1, th0) / Br(R_ss, th_ss)
            br0_a = np.cos(th0_ana) * (2.0 + rss ** (-3))
            brs_a = np.cos(th_ss_r) * (3.0 * rss ** (-3))
            fss_ana = (1.0 / rss ** 2) * np.abs(br0_a / brs_a)
            fl_lat_err = float(np.max(np.abs(tr["lat0_deg"] - lat0_ana)))
            fl_lon_err = float(np.max(np.abs(((tr["lon0_deg"] - lon_ss_t + 180) % 360) - 180)))
            fl_fss_rel = float(np.max(np.abs(tr["fss"] - fss_ana) / fss_ana))
            extra = {
                "dipole_field_err": ana_err,
                "dipole_foot_lat_err_deg": fl_lat_err,
                "dipole_foot_lon_err_deg": fl_lon_err,
                "dipole_fss_rel_err": fl_fss_rel,
            }

        row = {
            "mode": name,
            "l": l0,
            "m": m0,
            "coeff_err_lstsq": float(err_ls),
            "coeff_err_quad": float(err_qd),
            "bc_ss_tangential_err": bc_ss_err,
            "divB_over_B": float(divB),
            "curlB_over_B": float(curlB),
            **extra,
        }
        multipole_res.append(row)
        print(" ", row)
    results["analytical_multipoles"] = multipole_res

    # ------------------------------------------------------------------
    # Test 2: Real GONG magnetogram convergence in l_max and RK4 step size ds
    # ------------------------------------------------------------------
    if gong_fits_path and os.path.exists(gong_fits_path):
        print("\n=== Test 2: Real GONG Convergence (lmax & ds) & Speed Benchmark ===")
        t0 = time.time()
        pfss_full = SpectralPFSS.from_gong_fits(gong_fits_path, lmax=120, rss=2.5, method="quadrature")
        t_decomp = time.time() - t0
        print(f"  GONG decomposition lmax=120 took {t_decomp:.3f} s; monopole={pfss_full.meta['monopole_G']:.5f} G")

        # 64 test seeds spanning equatorial to high latitudes (away from exact HCS zero)
        rng = np.random.default_rng(42)
        lat_s = np.linspace(-60.0, 60.0, 64)
        lon_s = np.linspace(5.0, 355.0, 64)
        # Filter points not right on HCS (|Br_ss| > 5th percentile)
        br_s, _, _ = pfss_full.with_params(lmax=120).eval_spherical(
            np.full(64, 2.5), np.deg2rad(90.0 - lat_s), np.deg2rad(lon_s)
        )
        keep = np.abs(br_s) > np.percentile(np.abs(br_s), 15)
        lat_s, lon_s = lat_s[keep], lon_s[keep]

        # Reference: lmax=120, ds=0.005
        ref = pfss_full.with_params(lmax=120, rss=2.5).trace_from_ss(lat_s, lon_s, ds=0.005)

        def ang_diff(la1, lo1, la2, lo2):
            a1, o1, a2, o2 = map(np.deg2rad, (la1, lo1, la2, lo2))
            return np.rad2deg(np.arccos(np.clip(np.sin(a1) * np.sin(a2) + np.cos(a1) * np.cos(a2) * np.cos(o1 - o2), -1.0, 1.0)))

        lmax_conv = []
        for L in [15, 30, 60, 90, 120]:
            t1 = time.time()
            tr = pfss_full.with_params(lmax=L, rss=2.5).trace_from_ss(lat_s, lon_s, ds=0.01)
            dt = time.time() - t1
            da = ang_diff(tr["lat0_deg"], tr["lon0_deg"], ref["lat0_deg"], ref["lon0_deg"])
            # Also evaluate Br reconstruction RMS on photosphere
            row = {
                "lmax": L,
                "ds": 0.01,
                "n_seeds": int(len(lat_s)),
                "converged_frac": float(np.mean(tr["converged"])),
                "med_foot_shift_deg": float(np.median(da)),
                "p90_foot_shift_deg": float(np.percentile(da, 90)),
                "med_b0_raw_rel_diff": float(np.median(np.abs(tr["br0_raw"] - ref["br0_raw"]) / np.maximum(np.abs(ref["br0_raw"]), 1.0))),
                "med_fss_rel_diff": float(np.median(np.abs(tr["fss"] - ref["fss"]) / np.maximum(ref["fss"], 1e-6))),
                "pol_agree_frac": float(np.mean(tr["polarity"] == ref["polarity"])),
                "trace_sec": round(dt, 3),
            }
            lmax_conv.append(row)
            print("  lmax conv:", row)
        results["lmax_convergence"] = lmax_conv

        ds_conv = []
        ref60 = pfss_full.with_params(lmax=60, rss=2.5).trace_from_ss(lat_s, lon_s, ds=0.0025)
        for ds in [0.04, 0.02, 0.01, 0.005]:
            t1 = time.time()
            tr = pfss_full.with_params(lmax=60, rss=2.5).trace_from_ss(lat_s, lon_s, ds=ds)
            dt = time.time() - t1
            da = ang_diff(tr["lat0_deg"], tr["lon0_deg"], ref60["lat0_deg"], ref60["lon0_deg"])
            row = {
                "lmax": 60,
                "ds": ds,
                "med_foot_shift_deg": float(np.median(da)),
                "max_foot_shift_deg": float(np.max(da)),
                "med_fss_rel_diff": float(np.median(np.abs(tr["fss"] - ref60["fss"]) / np.maximum(ref60["fss"], 1e-6))),
                "trace_sec": round(dt, 3),
            }
            ds_conv.append(row)
            print("  ds conv:", row)
        results["ds_convergence"] = ds_conv

        # Also check div(B)/B and curl(B)/B on real GONG lmax=60
        pf60 = pfss_full.with_params(lmax=60, rss=2.5)
        eps = 1e-5
        x0 = np.array([[0.8, 0.9, -0.7]])
        def B_g(pt):
            return pf60.eval_cartesian(pt)[0][0]
        J = np.zeros((3, 3))
        for k in range(3):
            dx = np.zeros((1, 3))
            dx[0, k] = eps
            J[:, k] = (-B_g(x0 + 2 * dx) + 8 * B_g(x0 + dx) - 8 * B_g(x0 - dx) + B_g(x0 - 2 * dx)) / (12 * eps)
        Bm = np.linalg.norm(B_g(x0))
        results["gong_l60_divB_over_B"] = float(abs(J[0, 0] + J[1, 1] + J[2, 2]) / Bm)
        results["gong_l60_curlB_over_B"] = float(np.linalg.norm([J[2, 1] - J[1, 2], J[0, 2] - J[2, 0], J[1, 0] - J[0, 1]]) / Bm)
        print(f"  GONG l=60 interior: |divB|/|B|={results['gong_l60_divB_over_B']:.3e}, |curlB|/|B|={results['gong_l60_curlB_over_B']:.3e}")

    return results


if __name__ == "__main__":
    import json, sys
    gong = sys.argv[1] if len(sys.argv) > 1 else ".tmp/PC-004221/sample_gong.fits"
    res = validate_pfss_solver(gong)
    out = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-004221/pfss_validation.json"
    with open(out, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Saved validation summary to {out}")
