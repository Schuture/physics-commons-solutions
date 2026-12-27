"""Exact Chang-Refsdal (embedded point-mass) lens engine and 3-image diagnostic tools.

Solves the dimensionless Chang-Refsdal lens equation:
    y1 = a x1 - x1 / r^2,    y2 = b x2 - x2 / r^2
where a = 1 - kappa_s - gamma, b = 1 - kappa_s + gamma (unit point mass m = 1).
By setting s = 1/r^2 > 0, the equation reduces exactly to the quartic:
    (s - a)^2 (s - b)^2 - s [y1^2 (s - b)^2 + y2^2 (s - a)^2] = 0.

We solve this quartic in closed form (Ferrari's method) + Newton polishing in Numba,
and validate against numpy.roots and exact closed-form y2 = 0 algebraic solutions.

Coherent merging of nearly-simultaneous same-parity images:
  In a Type I Chang-Refsdal lens (0 < a < b), the two saddle images (images 3 and 4,
  both Morse index 0.5) lie on opposite sides of the perturber at (x_{1s}, +-x_{2s})
  along y2 = 0 and arrive simultaneously (dt_43 = 0). Their geometric-optics waves add
  coherently in amplitude, giving mu_{3+4,eff} = (sqrt|mu3| + sqrt|mu4|)^2 = 4|mu3| on
  y2 = 0, and band-weighted effective magnification
      mu_{3,eff} = [s3 <cos(2 pi f (t3 - t_eff))>_w + s4 <cos(2 pi f (t4 - t_eff))>_w]^2
  at finite dt_43 > 0 for the amplitude-weighted arrival time
      t_eff = (s3 t3 + s4 t4) / (s3 + s4)   (s_k = sqrt|mu_k|).
  Because coherent merging boosts mu_{31,eff} by 4x on y2 = 0, a single embedded point
  perturber enters the exact Liu et al. (2026) NRSur 90% 3-image box
  (mu_21 in [0.12, 0.49], mu_31 in [0.01, 0.09], dt_21 in [15, 28] ms, dt_32 in [28, 45] ms
  or r = dt_32/dt_21 in [1, 3], parities SSD) over a/b in [0.003350, 0.013249]
  (mu_SIS in [75.48, 298.5]), reaching r = 1.4892 at the exact (0.49, 0.01) corner
  (e.g. a/b = 0.00505, y = (0.054, 0.01): mu_21 = 0.480, mu_31,eff = 0.01495,
  dt_21 = 22.0 ms, dt_32,eff = 28.46 ms [raw 28.32 ms], r = 1.294, dt_43 = 0.282 ms, SSD).
  By contrast, Type II (a < 0 < b) 4-image parities are (min, saddle, saddle, saddle) = DSS
  even after any saddle merging (never SSD), and Type III (a, b < 0) has at most 2 images.
"""
from __future__ import annotations
import os
import numpy as np
import numba as nb
from scipy import optimize

HERE = os.path.dirname(os.path.abspath(__file__))
T_E_1MSUN_MS = 4.0 * 4.92549094764e-3  # 0.0197019638 ms for 1 M_sun

_BAND_CACHE: dict | None = None


def load_gw231123_band(psd_path: str | None = None):
    """Return (freqs, weights, dt_tab_ms, cos_tab) for GW231123 O4low band-weighted coherence.

    Matches the GW231123 SNR^2(f) weighting used in wave_optics_check.py:
      f in [20, 150] Hz, |h(f)|^2 ~ f^(-7/3) * exp(-((f-85)/25)^2) for f >= 85 Hz,
      weighted by 1/S_n(f) from data/aligo_O4low.txt (<f> = 60.67 Hz, f_rms = 64.94 Hz).
    """
    global _BAND_CACHE
    if psd_path is None and _BAND_CACHE is not None:
        return _BAND_CACHE
    if psd_path is None:
        psd_path = os.path.join(HERE, 'data', 'aligo_O4low.txt')
    asd = np.loadtxt(psd_path)
    freqs = np.linspace(20.0, 150.0, 200)
    Sn = np.interp(freqs, asd[:, 0], asd[:, 1]) ** 2
    h2 = (freqs ** (-7.0 / 3.0)) * np.where(freqs < 85.0, 1.0, np.exp(-((freqs - 85.0) / 25.0) ** 2))
    wt = h2 / Sn
    wt /= np.sum(wt)
    dt_tab = np.linspace(0.0, 20.0, 2001)  # 0.01 ms resolution
    cos_tab = np.array([float(np.sum(wt * np.cos(2.0 * np.pi * freqs * dt * 1e-3))) for dt in dt_tab])
    res = {
        'freqs': freqs,
        'wt': wt,
        'f_mean': float(np.sum(wt * freqs)),
        'f_rms': float(np.sqrt(np.sum(wt * freqs**2))),
        'dt_tab': dt_tab,
        'cos_tab': cos_tab,
    }
    if psd_path == os.path.join(HERE, 'data', 'aligo_O4low.txt'):
        _BAND_CACHE = res
    return res


@nb.njit(inline='always')
def _band_cos_interp(dt_ms, cos_tab):
    if dt_ms < 0.0:
        dt_ms = -dt_ms
    if dt_ms >= 20.0:
        return 0.0
    x = dt_ms * 100.0
    i = int(x)
    if i >= 2000:
        return cos_tab[2000]
    frac = x - i
    return cos_tab[i] * (1.0 - frac) + cos_tab[i + 1] * frac


@nb.njit(inline='always')
def _merge_pair_coh(p1, m1, p2, m2, dt_pair_ms, cos_tab, use_band):
    """Coherently combine two same-parity images at arrival times (p1, p2) with |mu|=(m1, m2).

    Returns (phi_eff, mu_eff, res_frac) using the sqrt(|mu|)-weighted centroid time.
    """
    s1 = np.sqrt(abs(m1))
    s2 = np.sqrt(abs(m2))
    ssum = s1 + s2
    if ssum <= 0.0:
        return p1, 0.0, 1.0
    phi_eff = (s1 * p1 + s2 * p2) / ssum
    if not use_band:
        return phi_eff, ssum * ssum, 0.0
    d1 = -s2 / ssum * dt_pair_ms
    d2 = s1 / ssum * dt_pair_ms
    c1 = _band_cos_interp(d1, cos_tab)
    c2 = _band_cos_interp(d2, cos_tab)
    A_eff = s1 * c1 + s2 * c2
    c12 = _band_cos_interp(dt_pair_ms, cos_tab)
    P_pair = s1 * s1 + s2 * s2 + 2.0 * s1 * s2 * c12
    mu_eff = A_eff * A_eff
    res_frac = 1.0 - mu_eff / max(P_pair, 1e-30)
    if res_frac < 0.0:
        res_frac = 0.0
    return phi_eff, mu_eff, res_frac


@nb.njit(inline='always')
def _cbrt_c(z):
    return 0j if z == 0 else z ** (1.0 / 3.0)


@nb.njit
def quartic_roots(c3, c2, c1, c0):
    """Monic quartic x^4 + c3 x^3 + c2 x^2 + c1 x + c0 = 0 via Ferrari's method."""
    A = c3
    B = c2
    C = c1
    D = c0
    A2 = A * A
    p = B - 0.375 * A2
    q = C - 0.5 * A * B + 0.125 * A2 * A
    r = D - 0.25 * A * C + 0.0625 * A2 * B - 0.01171875 * A2 * A2
    shift = -0.25 * A
    if abs(q) < 1e-14:
        disc = np.sqrt(p * p - 4.0 * r + 0j)
        s1 = np.sqrt((-p + disc) * 0.5)
        s2 = np.sqrt((-p - disc) * 0.5)
        return (shift + s1, shift - s1, shift + s2, shift - s2)
    P = -p * p / 3.0 - 4.0 * r
    Q = -2.0 * p * p * p / 27.0 + 8.0 * p * r / 3.0 - q * q
    sd = np.sqrt((Q * 0.5) ** 2 + (P / 3.0) ** 3 + 0j)
    u = _cbrt_c(-Q * 0.5 + sd)
    t = -_cbrt_c(Q + 0j) if abs(u) < 1e-14 else u - P / (3.0 * u)
    y = t + p / 3.0
    alpha = np.sqrt(y - p + 0j)
    if abs(alpha) < 1e-14:
        return (shift + 0j, shift + 0j, shift + 0j, shift + 0j)
    beta = 0.5 * (y - q / alpha)
    gamma = 0.5 * (y + q / alpha)
    d1 = np.sqrt(alpha * alpha - 4.0 * beta + 0j)
    d2 = np.sqrt(alpha * alpha - 4.0 * gamma + 0j)
    return (
        shift + 0.5 * (-alpha + d1),
        shift + 0.5 * (-alpha - d1),
        shift + 0.5 * (alpha + d2),
        shift + 0.5 * (alpha - d2),
    )


@nb.njit
def solve_cr(y1, y2, a, b):
    """Exact Chang-Refsdal images sorted by arrival time phi.

    Returns (n, phis, mus, morses, x1s, x2s) with arrays of length 4 (first n valid).
    Morse index: 0.0 = min, 0.5 = saddle, 1.0 = max.
    """
    ab = a * b
    apb = a + b
    c3 = -2.0 * apb - (y1 * y1 + y2 * y2)
    c2 = apb * apb + 2.0 * ab + 2.0 * (y1 * y1 * b + y2 * y2 * a)
    c1 = -2.0 * apb * ab - (y1 * y1 * b * b + y2 * y2 * a * a)
    c0 = ab * ab
    rs = quartic_roots(c3, c2, c1, c0)

    ss = np.empty(4)
    phis = np.empty(4)
    mus = np.empty(4)
    mns = np.empty(4)
    x1s = np.empty(4)
    x2s = np.empty(4)
    n = 0
    scale = 1.0 + np.hypot(y1, y2)

    for k in range(4):
        z = rs[k]
        if abs(z.imag) < 1e-5 and z.real > 0.0:
            s = z.real
            for _ in range(5):
                sa = s - a
                sb = s - b
                f = sa * sa * sb * sb - s * (y1 * y1 * sb * sb + y2 * y2 * sa * sa)
                df = (2.0 * sa * sb * (sa + sb)
                      - (y1 * y1 * sb * sb + y2 * y2 * sa * sa)
                      - 2.0 * s * (y1 * y1 * sb + y2 * y2 * sa))
                if abs(df) > 1e-26:
                    sn = s - f / df
                    if sn > 0.0:
                        s = sn
            if s <= 0.0 or abs(a - s) < 1e-14 or abs(b - s) < 1e-14:
                continue
            dup = False
            for j in range(n):
                if abs(s - ss[j]) < 1e-8 * max(1.0, s):
                    dup = True
                    break
            if dup:
                continue
            x1 = y1 / (a - s)
            x2 = y2 / (b - s)
            r2 = x1 * x1 + x2 * x2
            res = np.hypot(a * x1 - x1 / r2 - y1, b * x2 - x2 / r2 - y2)
            if res < 1e-6 * scale:
                ss[n] = s
                x1s[n] = x1
                x2s[n] = x2
                phis[n] = 0.5 * (a * x1 * x1 + b * x2 * x2) - (x1 * y1 + x2 * y2) - 0.5 * np.log(r2)
                J11 = a - (x2 * x2 - x1 * x1) / (r2 * r2)
                J22 = b - (x1 * x1 - x2 * x2) / (r2 * r2)
                J12 = 2.0 * x1 * x2 / (r2 * r2)
                det = J11 * J22 - J12 * J12
                tr = J11 + J22
                mus[n] = 1.0 / det
                mns[n] = 0.5 if det < 0.0 else (0.0 if tr > 0.0 else 1.0)
                n += 1

    # Exact symmetry-axis images (s == b when y2 == 0, s == a when y1 == 0)
    if abs(y2) < 1e-12 and b > 0.0:
        disc = 1.0 / b - (y1 / (a - b)) ** 2 if abs(a - b) > 1e-14 else -1.0
        if disc > 0.0:
            x1_ax = y1 / (a - b)
            x2_mag = np.sqrt(disc)
            for sgn in (-1.0, 1.0):
                x2_ax = sgn * x2_mag
                r2 = x1_ax * x1_ax + x2_ax * x2_ax
                s_ax = 1.0 / r2
                dup = False
                for j in range(n):
                    if np.hypot(x1_ax - x1s[j], x2_ax - x2s[j]) < 1e-7:
                        dup = True
                        break
                if not dup and n < 4:
                    ss[n] = s_ax
                    x1s[n] = x1_ax
                    x2s[n] = x2_ax
                    phis[n] = 0.5 * (a * x1_ax * x1_ax + b * x2_ax * x2_ax) - x1_ax * y1 - 0.5 * np.log(r2)
                    J11 = a - (x2_ax * x2_ax - x1_ax * x1_ax) / (r2 * r2)
                    J22 = b - (x1_ax * x1_ax - x2_ax * x2_ax) / (r2 * r2)
                    J12 = 2.0 * x1_ax * x2_ax / (r2 * r2)
                    det = J11 * J22 - J12 * J12
                    tr = J11 + J22
                    mus[n] = 1.0 / det
                    mns[n] = 0.5 if det < 0.0 else (0.0 if tr > 0.0 else 1.0)
                    n += 1
    if abs(y1) < 1e-12 and a > 0.0:
        disc = 1.0 / a - (y2 / (b - a)) ** 2 if abs(a - b) > 1e-14 else -1.0
        if disc > 0.0:
            x2_ax = y2 / (b - a)
            x1_mag = np.sqrt(disc)
            for sgn in (-1.0, 1.0):
                x1_ax = sgn * x1_mag
                r2 = x1_ax * x1_ax + x2_ax * x2_ax
                s_ax = 1.0 / r2
                dup = False
                for j in range(n):
                    if np.hypot(x1_ax - x1s[j], x2_ax - x2s[j]) < 1e-7:
                        dup = True
                        break
                if not dup and n < 4:
                    ss[n] = s_ax
                    x1s[n] = x1_ax
                    x2s[n] = x2_ax
                    phis[n] = 0.5 * (a * x1_ax * x1_ax + b * x2_ax * x2_ax) - x2_ax * y2 - 0.5 * np.log(r2)
                    J11 = a - (x2_ax * x2_ax - x1_ax * x1_ax) / (r2 * r2)
                    J22 = b - (x1_ax * x1_ax - x2_ax * x2_ax) / (r2 * r2)
                    J12 = 2.0 * x1_ax * x2_ax / (r2 * r2)
                    det = J11 * J22 - J12 * J12
                    tr = J11 + J22
                    mus[n] = 1.0 / det
                    mns[n] = 0.5 if det < 0.0 else (0.0 if tr > 0.0 else 1.0)
                    n += 1

    # Insertion sort by arrival time phi
    for i in range(1, n):
        kp = phis[i]
        km = mus[i]
        kn = mns[i]
        kx1 = x1s[i]
        kx2 = x2s[i]
        j = i - 1
        while j >= 0 and phis[j] > kp:
            phis[j + 1] = phis[j]
            mus[j + 1] = mus[j]
            mns[j + 1] = mns[j]
            x1s[j + 1] = x1s[j]
            x2s[j + 1] = x2s[j]
            j -= 1
        phis[j + 1] = kp
        mus[j + 1] = km
        mns[j + 1] = kn
        x1s[j + 1] = kx1
        x2s[j + 1] = kx2
    return n, phis, mus, mns, x1s, x2s


@nb.njit(inline='always')
def _apply_coherent_merge(n, phis, mus, mns, cos_tab, merge_dt_ms, dt21_ref_ms, res_max, use_band):
    """Merge nearly-simultaneous same-parity image pairs into coherent effective images.

    Returns (ne, ephi, emu_abs, emn) sorted by effective arrival time.
    """
    ephi = np.empty(4)
    emu = np.empty(4)
    emn = np.empty(4)
    if n == 4 and mns[0] == mns[1] and mns[2] == mns[3] and mns[0] != mns[2]:
        # Type I 4-image configuration: (min, min, saddle, saddle)
        dp21 = phis[1] - phis[0]
        dp32 = phis[2] - phis[1]
        dp43 = phis[3] - phis[2]
        # Check if minima (0, 1) merge near y1 = 0
        if dp32 > 0.0 and (dt21_ref_ms * dp21 / dp32) <= merge_dt_ms:
            dt01 = dt21_ref_ms * dp21 / dp32
            p01, m01, res01 = _merge_pair_coh(phis[0], mus[0], phis[1], mus[1], dt01, cos_tab, use_band)
            if res01 <= res_max:
                ephi[0] = p01
                emu[0] = m01
                emn[0] = mns[0]
                dp_s = phis[2] - p01
                if dp_s > 0.0 and (dt21_ref_ms * dp43 / dp_s) <= merge_dt_ms:
                    dt23 = dt21_ref_ms * dp43 / dp_s
                    p23, m23, res23 = _merge_pair_coh(phis[2], mus[2], phis[3], mus[3], dt23, cos_tab, use_band)
                    if res23 <= res_max:
                        ephi[1] = p23
                        emu[1] = m23
                        emn[1] = mns[2]
                        return 2, ephi, emu, emn
                ephi[1] = phis[2]
                emu[1] = abs(mus[2])
                emn[1] = mns[2]
                ephi[2] = phis[3]
                emu[2] = abs(mus[3])
                emn[2] = mns[3]
                return 3, ephi, emu, emn
        # Otherwise minima (0, 1) are resolved; check coherent saddle merging (2, 3)
        ephi[0] = phis[0]
        emu[0] = abs(mus[0])
        emn[0] = mns[0]
        ephi[1] = phis[1]
        emu[1] = abs(mus[1])
        emn[1] = mns[1]
        if dp21 > 0.0 and (dt21_ref_ms * dp43 / dp21) <= merge_dt_ms:
            dt43 = dt21_ref_ms * dp43 / dp21
            p23, m23, res23 = _merge_pair_coh(phis[2], mus[2], phis[3], mus[3], dt43, cos_tab, use_band)
            if res23 <= res_max:
                ephi[2] = p23
                emu[2] = m23
                emn[2] = mns[2]
                return 3, ephi, emu, emn
        ephi[2] = phis[2]
        emu[2] = abs(mus[2])
        emn[2] = mns[2]
        ephi[3] = phis[3]
        emu[3] = abs(mus[3])
        emn[3] = mns[3]
        return 4, ephi, emu, emn

    if n == 4 and mns[0] != mns[1] and mns[1] == mns[2] and mns[2] == mns[3]:
        # Type II 4-image configuration: (min, saddle, saddle, saddle)
        dp21 = phis[1] - phis[0]
        dp32 = phis[2] - phis[1]
        dp43 = phis[3] - phis[2]
        ephi[0] = phis[0]
        emu[0] = abs(mus[0])
        emn[0] = mns[0]
        if dp21 > 0.0 and (dt21_ref_ms * dp32 / dp21) <= merge_dt_ms:
            dt32 = dt21_ref_ms * dp32 / dp21
            p12, m12, res12 = _merge_pair_coh(phis[1], mus[1], phis[2], mus[2], dt32, cos_tab, use_band)
            if res12 <= res_max:
                ephi[1] = p12
                emu[1] = m12
                emn[1] = mns[1]
                ephi[2] = phis[3]
                emu[2] = abs(mus[3])
                emn[2] = mns[3]
                return 3, ephi, emu, emn
        if dp21 > 0.0 and (dt21_ref_ms * dp43 / dp21) <= merge_dt_ms:
            dt43 = dt21_ref_ms * dp43 / dp21
            p23, m23, res23 = _merge_pair_coh(phis[2], mus[2], phis[3], mus[3], dt43, cos_tab, use_band)
            if res23 <= res_max:
                ephi[1] = phis[1]
                emu[1] = abs(mus[1])
                emn[1] = mns[1]
                ephi[2] = p23
                emu[2] = m23
                emn[2] = mns[2]
                return 3, ephi, emu, emn

    for k in range(n):
        ephi[k] = phis[k]
        emu[k] = abs(mus[k])
        emn[k] = mns[k]
    return n, ephi, emu, emn


@nb.njit
def compute_cr_catalog(a, b, y1max, y2max, N1, N2, dphi_bins,
                       m21_lo=0.12, m21_hi=0.49, m31_lo=0.01, m31_hi=0.09,
                       r_lo=1.0, r_hi=3.0, use_bl_y1=False, s1max=2.5,
                       use_2d_strips=False, use_sinh=False,
                       use_coherent_merge=True, merge_dt_ms=2.0, dt21_ref_ms=22.0,
                       res_max=0.10, use_band=True, cos_tab=None):
    """Integrate Chang-Refsdal source plane over first quadrant (x4 symmetry).

    When use_coherent_merge=True (default), adjacent same-parity images arriving within
    merge_dt_ms (scaled at fiducial dt21_ref_ms = 22 ms) with band-weighted 3rd-image
    residual <= res_max are combined coherently using the GW231123 O4low band weights.
    """
    if cos_tab is None:
        cos_tab = np.ones(2001)
    nbins = len(dphi_bins) - 1
    h_2broad = np.zeros(nbins)
    h_2vuj = np.zeros(nbins)
    h_2gw = np.zeros(nbins)
    h_2gw_sp = np.zeros(nbins)
    h_3any = np.zeros(nbins)
    h_3ssd = np.zeros(nbins)
    h_3full = np.zeros(nbins)
    mu1_sum_2gw = np.zeros(nbins)
    mu1_sum_2broad = np.zeros(nbins)
    mu1_sum_2gw_sp = np.zeros(nbins)
    ld_lo = np.log10(dphi_bins[0])
    ld_hi = np.log10(dphi_bins[nbins])
    inv_dl = nbins / (ld_hi - ld_lo)
    mu_macro_abs = abs(1.0 / (a * b))

    A4 = 0.0
    A_3dss = 0.0
    A_3dss_r = 0.0
    max_r_ssd = 0.0
    max_r_dss = 0.0
    n_bad_missing = 0

    if use_sinh:
        eta = max(0.05 * np.sqrt(abs(a)), 1e-4)
        u1max = np.arcsinh(y1max / eta)
        u2max = np.arcsinh(y2max / eta)
        du1 = u1max / N1
        du2 = u2max / N2
        has_t2_patch = (a < 0.0) and (b > 0.0) and (1.0 - a < y1max)
        i_lo_p = -1
        i_hi_p = -1
        j_hi_p = -1
        if has_t2_patch:
            y1a_req = max(0.0, (1.0 - a) - 0.1 * abs(a))
            y1b_req = min(y1max, (1.0 - a) + min(0.5, 1.5 * abs(a)))
            y2b_req = min(y2max, min(0.5, 0.5 * (abs(a) ** 1.5)))
            i_lo_p = max(0, int(np.floor(np.arcsinh(y1a_req / eta) / du1)))
            i_hi_p = min(N1, int(np.ceil(np.arcsinh(y1b_req / eta) / du1)))
            j_hi_p = min(N2, max(1, int(np.ceil(np.arcsinh(y2b_req / eta) / du2))))
            if i_hi_p <= i_lo_p:
                has_t2_patch = False
        for i in range(N1):
            u1 = (i + 0.5) * du1
            y1 = eta * np.sinh(u1)
            dy1 = eta * np.cosh(u1) * du1
            for j in range(N2):
                if has_t2_patch and i_lo_p <= i < i_hi_p and j < j_hi_p:
                    continue
                u2 = (j + 0.5) * du2
                y2 = eta * np.sinh(u2)
                dy2 = eta * np.cosh(u2) * du2
                da = 4.0 * dy1 * dy2
                n, phis, mus, mns, _, _ = solve_cr(y1, y2, a, b)
                if n < 2:
                    n_bad_missing += 1
                    continue
                if n == 4:
                    A4 += da
                if use_coherent_merge:
                    ne, ephi, emu, emn = _apply_coherent_merge(
                        n, phis, mus, mns, cos_tab, merge_dt_ms, dt21_ref_ms, res_max, use_band
                    )
                else:
                    ne = n
                    ephi = phis
                    emu = np.abs(mus)
                    emn = mns
                if ne < 2:
                    continue
                dp21 = ephi[1] - ephi[0]
                if dp21 <= 0.0:
                    continue
                mu21 = emu[1] / emu[0]
                ld = np.log10(dp21)
                idx = int((ld - ld_lo) * inv_dl)
                mu1_ratio = emu[0] / mu_macro_abs
                if 0 <= idx < nbins:
                    if 0.01 <= mu21 <= 100.0:
                        h_2broad[idx] += da
                        mu1_sum_2broad[idx] += da * mu1_ratio
                    if mu21 >= 0.1 and mu21 <= 1.0:
                        h_2vuj[idx] += da
                    if m21_lo <= mu21 <= m21_hi:
                        h_2gw[idx] += da
                        mu1_sum_2gw[idx] += da * mu1_ratio
                        if emn[0] == emn[1]:
                            h_2gw_sp[idx] += da
                            mu1_sum_2gw_sp[idx] += da * mu1_ratio
                        if ne >= 3:
                            mu31 = emu[2] / emu[0]
                            dp32 = ephi[2] - ephi[1]
                            if m31_lo <= mu31 <= m31_hi:
                                h_3any[idx] += da
                                r = dp32 / dp21
                                if emn[0] == emn[1] and emn[2] != emn[0]:
                                    h_3ssd[idx] += da
                                    if r > max_r_ssd:
                                        max_r_ssd = r
                                    if r_lo <= r <= r_hi:
                                        h_3full[idx] += da
                                elif emn[0] != emn[1] and emn[1] == emn[2]:
                                    A_3dss += da
                                    if r > max_r_dss:
                                        max_r_dss = r
                                    if r_lo <= r <= r_hi:
                                        A_3dss_r += da
        if has_t2_patch:
            y1_pa = eta * np.sinh(i_lo_p * du1)
            y1_pb = eta * np.sinh(i_hi_p * du1)
            y2_pb = eta * np.sinh(j_hi_p * du2)
            N1p = max(120, N1 // 4)
            N2p = max(100, N2 // 5)
            dy1p = (y1_pb - y1_pa) / N1p
            dy2p = y2_pb / N2p
            dap = 4.0 * dy1p * dy2p
            for ip in range(N1p):
                y1 = y1_pa + (ip + 0.5) * dy1p
                for jp in range(N2p):
                    y2 = (jp + 0.5) * dy2p
                    n, phis, mus, mns, _, _ = solve_cr(y1, y2, a, b)
                    if n < 2:
                        n_bad_missing += 1
                        continue
                    if n == 4:
                        A4 += dap
                    if use_coherent_merge:
                        ne, ephi, emu, emn = _apply_coherent_merge(
                            n, phis, mus, mns, cos_tab, merge_dt_ms, dt21_ref_ms, res_max, use_band
                        )
                    else:
                        ne = n
                        ephi = phis
                        emu = np.abs(mus)
                        emn = mns
                    if ne < 2:
                        continue
                    dp21 = ephi[1] - ephi[0]
                    if dp21 <= 0.0:
                        continue
                    mu21 = emu[1] / emu[0]
                    ld = np.log10(dp21)
                    idx = int((ld - ld_lo) * inv_dl)
                    mu1_ratio = emu[0] / mu_macro_abs
                    if 0 <= idx < nbins:
                        if 0.01 <= mu21 <= 100.0:
                            h_2broad[idx] += dap
                            mu1_sum_2broad[idx] += dap * mu1_ratio
                        if mu21 >= 0.1 and mu21 <= 1.0:
                            h_2vuj[idx] += dap
                        if m21_lo <= mu21 <= m21_hi:
                            h_2gw[idx] += dap
                            mu1_sum_2gw[idx] += dap * mu1_ratio
                            if emn[0] == emn[1]:
                                h_2gw_sp[idx] += dap
                                mu1_sum_2gw_sp[idx] += dap * mu1_ratio
                            if ne >= 3:
                                mu31 = emu[2] / emu[0]
                                dp32 = ephi[2] - ephi[1]
                                if m31_lo <= mu31 <= m31_hi:
                                    h_3any[idx] += dap
                                    r = dp32 / dp21
                                    if emn[0] == emn[1] and emn[2] != emn[0]:
                                        h_3ssd[idx] += dap
                                        if r > max_r_ssd:
                                            max_r_ssd = r
                                        if r_lo <= r <= r_hi:
                                            h_3full[idx] += dap
                                    elif emn[0] != emn[1] and emn[1] == emn[2]:
                                        A_3dss += dap
                                        if r > max_r_dss:
                                            max_r_dss = r
                                        if r_lo <= r <= r_hi:
                                            A_3dss_r += dap
        mean_mu1_2broad = np.where(h_2broad > 0, mu1_sum_2broad / np.maximum(h_2broad, 1e-30), 1.0)
        mean_mu1_2gw = np.where(h_2gw > 0, mu1_sum_2gw / np.maximum(h_2gw, 1e-30), 1.0)
        mean_mu1_2gw_sp = np.where(h_2gw_sp > 0, mu1_sum_2gw_sp / np.maximum(h_2gw_sp, 1e-30), 1.0)
        return (h_2broad, h_2vuj, h_2gw, h_2gw_sp, h_3any, h_3ssd, h_3full,
                mean_mu1_2broad, mean_mu1_2gw, mean_mu1_2gw_sp,
                A4, A_3dss, A_3dss_r, max_r_ssd, max_r_dss, n_bad_missing)

    # Fallback strip integration (legacy compatibility)
    if use_bl_y1:
        y1_split = min(y1max, s1max * np.sqrt(abs(a)))
        y1_edges = np.array([0.0, y1_split, y1max])
        n1_list = np.array([N1 // 2, N1 - N1 // 2])
        y2_edges = np.array([0.0, y2max])
        n2_list = np.array([N2])
    else:
        y1_edges = np.array([0.0, y1max])
        n1_list = np.array([N1])
        y2_edges = np.array([0.0, y2max])
        n2_list = np.array([N2])

    for s1_i in range(len(n1_list)):
        y1a = y1_edges[s1_i]
        y1b = y1_edges[s1_i + 1]
        n1_s = n1_list[s1_i]
        if y1b <= y1a or n1_s <= 0:
            continue
        for s2_i in range(len(n2_list)):
            y2a = y2_edges[s2_i]
            y2b = y2_edges[s2_i + 1]
            n2_s = n2_list[s2_i]
            if y2b <= y2a or n2_s <= 0:
                continue
            da = 4.0 * (y1b - y1a) * (y2b - y2a) / (n1_s * n2_s)
            for i in range(n1_s):
                y1 = y1a + (i + 0.5) / n1_s * (y1b - y1a)
                for j in range(n2_s):
                    y2 = y2a + (j + 0.5) / n2_s * (y2b - y2a)
                    n, phis, mus, mns, _, _ = solve_cr(y1, y2, a, b)
                    if n < 2:
                        n_bad_missing += 1
                        continue
                    if n == 4:
                        A4 += da
                    if use_coherent_merge:
                        ne, ephi, emu, emn = _apply_coherent_merge(
                            n, phis, mus, mns, cos_tab, merge_dt_ms, dt21_ref_ms, res_max, use_band
                        )
                    else:
                        ne = n
                        ephi = phis
                        emu = np.abs(mus)
                        emn = mns
                    if ne < 2:
                        continue
                    dp21 = ephi[1] - ephi[0]
                    if dp21 <= 0.0:
                        continue
                    mu21 = emu[1] / emu[0]
                    ld = np.log10(dp21)
                    idx = int((ld - ld_lo) * inv_dl)
                    mu1_ratio = emu[0] / mu_macro_abs
                    if 0 <= idx < nbins:
                        if 0.01 <= mu21 <= 100.0:
                            h_2broad[idx] += da
                            mu1_sum_2broad[idx] += da * mu1_ratio
                        if mu21 >= 0.1 and mu21 <= 1.0:
                            h_2vuj[idx] += da
                        if m21_lo <= mu21 <= m21_hi:
                            h_2gw[idx] += da
                            mu1_sum_2gw[idx] += da * mu1_ratio
                            if emn[0] == emn[1]:
                                h_2gw_sp[idx] += da
                                mu1_sum_2gw_sp[idx] += da * mu1_ratio
                            if ne >= 3:
                                mu31 = emu[2] / emu[0]
                                dp32 = ephi[2] - ephi[1]
                                if m31_lo <= mu31 <= m31_hi:
                                    h_3any[idx] += da
                                    r = dp32 / dp21
                                    if emn[0] == emn[1] and emn[2] != emn[0]:
                                        h_3ssd[idx] += da
                                        if r > max_r_ssd:
                                            max_r_ssd = r
                                        if r_lo <= r <= r_hi:
                                            h_3full[idx] += da
                                    elif emn[0] != emn[1] and emn[1] == emn[2]:
                                        A_3dss += da
                                        if r > max_r_dss:
                                            max_r_dss = r
                                        if r_lo <= r <= r_hi:
                                            A_3dss_r += da
    mean_mu1_2broad = np.where(h_2broad > 0, mu1_sum_2broad / np.maximum(h_2broad, 1e-30), 1.0)
    mean_mu1_2gw = np.where(h_2gw > 0, mu1_sum_2gw / np.maximum(h_2gw, 1e-30), 1.0)
    mean_mu1_2gw_sp = np.where(h_2gw_sp > 0, mu1_sum_2gw_sp / np.maximum(h_2gw_sp, 1e-30), 1.0)
    return (h_2broad, h_2vuj, h_2gw, h_2gw_sp, h_3any, h_3ssd, h_3full,
            mean_mu1_2broad, mean_mu1_2gw, mean_mu1_2gw_sp,
            A4, A_3dss, A_3dss_r, max_r_ssd, max_r_dss, n_bad_missing)


@nb.njit
def compute_exact_3img_vs_MLz(
    a, b, M_Lz_grid, N1, N2, cos_tab,
    merge_dt_ms=2.0, res_max=0.10, use_band=True,
    m21_lo=0.12, m21_hi=0.49, m31_lo=0.01, m31_hi=0.09,
    dt21_lo=15.0, dt21_hi=28.0, dt32_lo=28.0, dt32_hi=45.0,
    r_lo=1.0, r_hi=3.0,
):
    """Exact physical-mass-dependent Type I 3-image SSD cross-sections with coherent saddle merging.

    Evaluates exact physical arrival delays dt_ji = T_E_1MSUN_MS * M_Lz * dphi_ji at each
    redshifted lens mass M_Lz (without a fixed dt21_ref approximation), returning:
      - A_3full_r(M_Lz):    dt21 in [dt21_lo, dt21_hi], r = dt32/dt21 in [r_lo, r_hi]
      - A_3full_rect(M_Lz): dt21 in [dt21_lo, dt21_hi], dt32 in [dt32_lo, dt32_hi]
      - max_r:              maximum r_eff attained inside the box across all M_Lz
    Also checks unmerged 4-image solutions when dt43 > merge_dt_ms or res > res_max.
    """
    nM = len(M_Lz_grid)
    A_r = np.zeros(nM)
    A_rect = np.zeros(nM)
    max_r = 0.0
    if a <= 0.0 or b <= 0.0:
        return A_r, A_rect, max_r

    eta = max(0.05 * np.sqrt(abs(a)), 1e-4)
    y1max = min(2.0, max(0.5, 6.0 * np.sqrt(abs(a)) + 0.05))
    y2max = 2.0
    u1max = np.arcsinh(y1max / eta)
    u2max = np.arcsinh(y2max / eta)
    du1 = u1max / N1
    du2 = u2max / N2

    for i in range(N1):
        u1 = (i + 0.5) * du1
        y1 = eta * np.sinh(u1)
        dy1 = eta * np.cosh(u1) * du1
        for j in range(N2):
            u2 = (j + 0.5) * du2
            y2 = eta * np.sinh(u2)
            dy2 = eta * np.cosh(u2) * du2
            da = 4.0 * dy1 * dy2
            n, phis, mus, mns, _, _ = solve_cr(y1, y2, a, b)
            if n < 4:
                continue
            if not (mns[0] == mns[1] and mns[2] == mns[3] and mns[0] != mns[2]):
                continue
            dp21 = phis[1] - phis[0]
            if dp21 <= 0.0:
                continue
            mu21 = abs(mus[1] / mus[0])
            if not (m21_lo <= mu21 <= m21_hi):
                continue
            dp43 = phis[3] - phis[2]
            s3 = np.sqrt(abs(mus[2]))
            s4 = np.sqrt(abs(mus[3]))
            phi3_c = (s3 * phis[2] + s4 * phis[3]) / (s3 + s4)
            dp32_c = phi3_c - phis[1]
            r_c = dp32_c / dp21
            dp32_raw = phis[2] - phis[1]
            r_raw = dp32_raw / dp21
            if r_c < r_lo and r_raw < r_lo:
                continue

            for kM in range(nM):
                T_ms = T_E_1MSUN_MS * M_Lz_grid[kM]
                dt21 = T_ms * dp21
                if not (dt21_lo <= dt21 <= dt21_hi):
                    continue
                dt43 = T_ms * dp43
                merged = False
                if dt43 <= merge_dt_ms:
                    _, mu3_eff, res = _merge_pair_coh(phis[2], mus[2], phis[3], mus[3], dt43, cos_tab, use_band)
                    if res <= res_max:
                        merged = True
                        mu31_use = mu3_eff / abs(mus[0])
                        r_use = r_c
                        dt32_use = T_ms * dp32_c
                if not merged:
                    mu31_use = abs(mus[2] / mus[0])
                    r_use = r_raw
                    dt32_use = T_ms * dp32_raw
                if m31_lo <= mu31_use <= m31_hi:
                    if r_use > max_r:
                        max_r = r_use
                    if r_lo <= r_use <= r_hi:
                        A_r[kM] += da
                    if dt32_lo <= dt32_use <= dt32_hi:
                        A_rect[kM] += da
    return A_r, A_rect, max_r


def exact_type1_y2zero(a: float, y1: float) -> dict:
    """Exact closed-form 4-image Type I Chang-Refsdal solution on y2 = 0 (b = 1, 0 < a < 1, 0 < y1 < 1 - a).

    Two minima lie on x2 = 0: x1 = (y1 +- sqrt(y1^2 + 4a)) / (2a).
    Two simultaneous symmetric saddles lie on r^2 = 1/b = 1: x1 = -y1 / (1 - a), x2 = +-sqrt(1 - x1^2).
    Includes both single-saddle mu31 and exact coherently merged saddle mu31_eff = 4 * mu31.
    """
    sq = np.sqrt(y1 * y1 + 4.0 * a)
    xp = (y1 + sq) / (2.0 * a)
    xm = (y1 - sq) / (2.0 * a)
    mu1 = 1.0 / ((a + 1.0 / (xp * xp)) * (1.0 - 1.0 / (xp * xp)))
    mu2 = 1.0 / ((a + 1.0 / (xm * xm)) * (1.0 - 1.0 / (xm * xm)))
    phi1 = 0.5 * a * xp * xp - xp * y1 - np.log(abs(xp))
    phi2 = 0.5 * a * xm * xm - xm * y1 - np.log(abs(xm))
    x1s = -y1 / (1.0 - a)
    x2s2 = 1.0 - x1s * x1s
    phi3 = 0.5 * (a * x1s * x1s + x2s2) - x1s * y1
    mu3 = -1.0 / (2.0 * (1.0 - a) * x2s2)
    mu21 = abs(mu2 / mu1)
    mu31 = abs(mu3 / mu1)
    dphi21 = phi2 - phi1
    dphi32 = phi3 - phi2
    return {
        'a_over_b': float(a), 'y1': float(y1), 'y2': 0.0,
        'mu1': float(mu1), 'mu2': float(mu2), 'mu3': float(mu3),
        'mu21': float(mu21), 'mu31': float(mu31), 'mu31_eff': float(4.0 * mu31),
        'dphi21': float(dphi21), 'dphi32': float(dphi32),
        'r': float(dphi32 / dphi21),
    }


def find_y1_for_mu21_y2zero(a: float, target_mu21: float):
    """Find inner-branch y1 on y2 = 0 attaining target_mu21 for given a/b in (0, 1)."""
    res_min = optimize.minimize_scalar(
        lambda y: exact_type1_y2zero(a, y)['mu21'],
        bounds=(1e-10, 0.999 * (1.0 - a)), method='bounded'
    )
    if res_min.fun > target_mu21:
        return None, None
    y1 = optimize.brentq(
        lambda y: exact_type1_y2zero(a, y)['mu21'] - target_mu21,
        1e-12, res_min.x, xtol=1e-15, rtol=1e-15
    )
    return float(y1), exact_type1_y2zero(a, y1)


def exact_type1_corner(target_m21: float, target_m31: float, merged_saddles: bool = True) -> dict:
    """Solve exactly on y2 = 0 for (a/b, y1) matching (mu21, mu31_eff or mu31_single).

    When merged_saddles=True (default), target_m31 is the coherently merged saddle
    magnification ratio mu31_eff = 4 * mu31_single (exact on y2 = 0 where dt43 = 0).
    """
    t_single = target_m31 / 4.0 if merged_saddles else target_m31
    a_hi = 0.001
    while a_hi < 0.8:
        _, r = find_y1_for_mu21_y2zero(a_hi, target_m21)
        if r is None:
            a_hi *= 0.8
            break
        if r['mu31'] > t_single:
            break
        a_hi *= 1.5
    a_sol = optimize.brentq(
        lambda a: find_y1_for_mu21_y2zero(a, target_m21)[1]['mu31'] - t_single,
        1e-6, a_hi, xtol=1e-15, rtol=1e-15
    )
    _, res = find_y1_for_mu21_y2zero(a_sol, target_m21)
    return res


def verify_coherent_point(a_over_b: float, y1: float, y2: float, dt21_ms: float = 22.0,
                          rho_net: float = 22.0) -> dict:
    """Exact 4-image vs coherently-merged 3-image waveform check at a specific Chang-Refsdal point."""
    band = load_gw231123_band()
    f, wt = band['freqs'], band['wt']
    n, phis, mus, mns, _, _ = solve_cr(y1, y2, a_over_b, 1.0)
    if n < 4:
        return {'n': int(n)}
    dp21 = float(phis[1] - phis[0])
    dp32 = float(phis[2] - phis[1])
    dp43 = float(phis[3] - phis[2])
    t_scale = dt21_ms / dp21
    M_Lz = t_scale / T_E_1MSUN_MS
    ts = (phis - phis[0]) * t_scale * 1e-3  # seconds
    amps = np.sqrt(np.abs(mus)) * np.exp(-1j * np.pi * mns)
    F4 = np.sum(amps[:, None] * np.exp(2j * np.pi * f[None, :] * ts[:, None]), axis=0)
    s3, s4 = float(np.sqrt(abs(mus[2]))), float(np.sqrt(abs(mus[3])))
    t3_eff = (s3 * ts[2] + s4 * ts[3]) / (s3 + s4)
    S34_rel = s3 * np.exp(2j * np.pi * f * (ts[2] - t3_eff)) + s4 * np.exp(2j * np.pi * f * (ts[3] - t3_eff))
    A3_eff = float(np.real(np.sum(wt * S34_rel)))
    mu3_band = A3_eff * A3_eff
    res3_frac = float(np.sum(wt * np.abs(S34_rel - A3_eff)**2) / max(np.sum(wt * np.abs(S34_rel)**2), 1e-30))
    F3 = amps[0] + amps[1] * np.exp(2j * np.pi * f * ts[1]) + (-1j) * A3_eff * np.exp(2j * np.pi * f * t3_eff)
    ov = abs(np.sum(wt * np.conj(F4) * F3)) / np.sqrt(np.sum(wt * np.abs(F4)**2) * np.sum(wt * np.abs(F3)**2))
    mm = float(max(0.0, 1.0 - ov))
    dsnr2 = float(2.0 * (rho_net ** 2) * mm)
    dt32_eff_ms = float((t3_eff - ts[1]) * 1e3)
    return {
        'a_over_b': float(a_over_b), 'mu_SIS': float(1.0 / a_over_b),
        'y1': float(y1), 'y2': float(y2),
        'mu21': float(abs(mus[1] / mus[0])),
        'mu31_single': float(abs(mus[2] / mus[0])),
        'mu41_single': float(abs(mus[3] / mus[0])),
        'mu31_eff_dc': float(((s3 + s4) ** 2) / abs(mus[0])),
        'mu31_eff_band': float(mu3_band / abs(mus[0])),
        'dphi21': dp21, 'dphi32_raw': dp32, 'dphi32_eff': float(dt32_eff_ms / t_scale),
        'dt21_ms': float(dt21_ms), 'dt32_raw_ms': float(dp32 * t_scale),
        'dt32_eff_ms': dt32_eff_ms, 'dt43_ms': float(dp43 * t_scale),
        'r_raw': float(dp32 / dp21), 'r_eff': float(dt32_eff_ms / dt21_ms),
        'M_Lz_Msun': float(M_Lz),
        'mm_4v3': mm, 'dSNR2_rho22': dsnr2, 'res3_frac': res3_frac,
    }


def find_r1_thresholds() -> dict:
    """Compute exact r = 1.000 thresholds on y2 = 0 with and without coherent saddle merging."""
    # With coherent saddle merging (exact physical result):
    m21_m = float(optimize.brentq(
        lambda m21: exact_type1_corner(m21, 0.01, merged_saddles=True)['r'] - 1.0, 0.30, 0.49, xtol=1e-14
    ))
    c_m21_m = exact_type1_corner(m21_m, 0.01, merged_saddles=True)
    m31_m = float(optimize.brentq(
        lambda m31: exact_type1_corner(0.49, m31, merged_saddles=True)['r'] - 1.0, 0.01, 0.08, xtol=1e-14
    ))
    c_m31_m = exact_type1_corner(0.49, m31_m, merged_saddles=True)
    c_corner_m = exact_type1_corner(0.49, 0.01, merged_saddles=True)
    # Without saddle merging (for historical comparison only):
    m21_u = float(optimize.brentq(
        lambda m21: exact_type1_corner(m21, 0.01, merged_saddles=False)['r'] - 1.0, 0.48, 0.51, xtol=1e-14
    ))
    c_corner_u = exact_type1_corner(0.49, 0.01, merged_saddles=False)
    return {
        'merged_exact_corner_r': c_corner_m['r'],
        'merged_exact_corner_a_over_b': c_corner_m['a_over_b'],
        'merged_exact_corner_mu_SIS': 1.0 / c_corner_m['a_over_b'],
        'merged_r1_mu21_at_mu31_0p01': m21_m,
        'merged_r1_a_over_b_at_mu31_0p01': c_m21_m['a_over_b'],
        'merged_r1_mu31_at_mu21_0p49': m31_m,
        'merged_r1_a_over_b_at_mu21_0p49': c_m31_m['a_over_b'],
        'merged_r1_mu_SIS_onset': 1.0 / c_m31_m['a_over_b'],
        'unmerged_exact_corner_r': c_corner_u['r'],
        'unmerged_r1_mu21_at_mu31_0p01': m21_u,
    }


def asymptotic_type1_y2zero(mu21, mu31_eff, merged_saddles: bool = True):
    """Analytical a/b -> 0+, y2 = 0 asymptotic limit for Type I Chang-Refsdal 3-image ratio."""
    dphi21 = (1.0 - mu21**2) / (2.0 * mu21) - np.log(mu21)
    factor = 4.0 if merged_saddles else 1.0
    ab_ratio = 2.0 * (mu31_eff / factor) / (1.0 + mu21)
    dphi32 = 0.5 * np.log(1.0 / ab_ratio) + 0.5 * np.log(mu21) - 0.5 * (1.0 - mu21)
    return dphi21, dphi32, dphi32 / dphi21, ab_ratio


def generate_cr_grid(mu_grid, N1=600, N2=600, n_bins=72, dphi_min=1e-2, dphi_max=300.0,
                     m21_lo=0.12, m21_hi=0.49, m31_lo=0.01, m31_hi=0.09, r_lo=1.0, r_hi=3.0,
                     kappa_over_gamma=1.0, use_2d_strips=False, use_sinh=True,
                     use_coherent_merge=True, merge_dt_ms=2.0, res_max=0.10, use_band=True):
    """Build full Chang-Refsdal dimensionless cross-section table over mu_grid for Type I & II."""
    cos_tab = load_gw231123_band()['cos_tab']
    dphi_bins = np.geomspace(dphi_min, dphi_max, n_bins + 1)
    out = {
        'mu_grid': np.array(mu_grid, dtype=float), 'dphi_bins': dphi_bins,
        'kappa_over_gamma': float(kappa_over_gamma), 'N1': N1, 'N2': N2,
        'use_coherent_merge': bool(use_coherent_merge), 'merge_dt_ms': float(merge_dt_ms),
    }
    for branch in ('I', 'II'):
        res_b = {key: [] for key in [
            'h_2broad', 'h_2vuj', 'h_2gw', 'h_2gw_sp', 'h_3any', 'h_3ssd', 'h_3full',
            'mean_mu1_2broad', 'mean_mu1_2gw', 'mean_mu1_2gw_sp',
            'A4', 'A_3dss', 'A_3dss_r', 'max_r_ssd', 'max_r_dss', 'a', 'b', 'kappa', 'gamma'
        ]}
        for mu_m in mu_grid:
            c = kappa_over_gamma
            if abs(c - 1.0) < 1e-12:
                g = 0.5 * (1.0 - 1.0 / mu_m) if branch == 'I' else 0.5 * (1.0 + 1.0 / mu_m)
                k = g
            else:
                sgn = 1.0 if branch == 'I' else -1.0
                qa = c * c - 1.0
                qb = -2.0 * c
                qc = 1.0 - sgn / mu_m
                disc = max(0.0, qb * qb - 4.0 * qa * qc)
                g1 = (-qb - np.sqrt(disc)) / (2.0 * qa)
                g2 = (-qb + np.sqrt(disc)) / (2.0 * qa)
                if branch == 'I':
                    cands = [gx for gx in (g1, g2) if gx > 0 and (1.0 - c * gx - gx) > 0 and (1.0 - c * gx + gx) > 0]
                else:
                    cands = [gx for gx in (g1, g2) if gx > 0 and (1.0 - c * gx - gx) < 0 and (1.0 - c * gx + gx) > 0]
                if not cands:
                    cands = [gx for gx in (g1, g2) if gx > 0]
                g = min(cands)
                k = c * g
            a_raw = 1.0 - k - g
            b_raw = 1.0 - k + g
            a_n = a_raw / b_raw
            if branch == 'I':
                y1max = 3.5
                y2max = max(4.0, 2.5 / np.sqrt(abs(a_n)) + 1.5)
            else:
                y1max = max(4.0, 2.5 / np.sqrt(abs(a_n)) + 1.5)
                y2max = 3.5
            r = compute_cr_catalog(
                a_n, 1.0, y1max, y2max, N1, N2, dphi_bins,
                m21_lo, m21_hi, m31_lo, m31_hi, r_lo, r_hi,
                use_bl_y1=(branch == 'I'), use_2d_strips=use_2d_strips,
                use_sinh=use_sinh, use_coherent_merge=use_coherent_merge,
                merge_dt_ms=merge_dt_ms, dt21_ref_ms=22.0, res_max=res_max,
                use_band=use_band, cos_tab=cos_tab,
            )
            scale_A = abs(b_raw)
            res_b['h_2broad'].append(r[0] * scale_A)
            res_b['h_2vuj'].append(r[1] * scale_A)
            res_b['h_2gw'].append(r[2] * scale_A)
            res_b['h_2gw_sp'].append(r[3] * scale_A)
            res_b['h_3any'].append(r[4] * scale_A)
            res_b['h_3ssd'].append(r[5] * scale_A)
            res_b['h_3full'].append(r[6] * scale_A)
            res_b['mean_mu1_2broad'].append(r[7])
            res_b['mean_mu1_2gw'].append(r[8])
            res_b['mean_mu1_2gw_sp'].append(r[9])
            res_b['A4'].append(r[10] * scale_A)
            res_b['A_3dss'].append(r[11] * scale_A)
            res_b['A_3dss_r'].append(r[12] * scale_A)
            res_b['max_r_ssd'].append(r[13])
            res_b['max_r_dss'].append(r[14])
            res_b['a'].append(a_raw)
            res_b['b'].append(b_raw)
            res_b['kappa'].append(k)
            res_b['gamma'].append(g)
        for key in res_b:
            res_b[key] = np.array(res_b[key])
        out[branch] = res_b
    return out


if __name__ == '__main__':
    print("=== Exact coherent-merging benchmark verification ===")
    pt = verify_coherent_point(0.00505, 0.054, 0.01, dt21_ms=22.0)
    for k, v in pt.items():
        print(f"  {k}: {v}")
    print("\n=== Exact y2=0 r=1 thresholds ===")
    for k, v in find_r1_thresholds().items():
        print(f"  {k}: {v:.6f}")
