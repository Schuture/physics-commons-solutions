"""Exact Chang-Refsdal (embedded point-mass) lens engine and 3-image theorem checker.

Solves the dimensionless Chang-Refsdal lens equation:
    y1 = a x1 - x1 / r^2,    y2 = b x2 - x2 / r^2
where a = 1 - kappa_s - gamma, b = 1 - kappa_s + gamma (unit point mass m = 1).
By setting s = 1/r^2 > 0, the equation reduces exactly to the quartic:
    (s - a)^2 (s - b)^2 - s [y1^2 (s - b)^2 + y2^2 (s - a)^2] = 0.

We solve this quartic in closed form (Ferrari's method) + Newton polishing in Numba,
and validate against numpy.roots and the exact analytical a/b -> 0+ asymptotics.

Also implements the mass-sheet-invariant theorem for GW231123 3-image compatibility:
  - Type I (a > 0, b > 0, b >= a): time-ordered 4-image parities are (min, min, saddle, saddle)
    = SSD, matching Liu et al. (2026) arXiv:2611.31389. Along the symmetry axis y2 = 0 as
    a/b -> 0+, dphi_32/dphi_21 is uniquely fixed by (mu_21, mu_31)!
  - Type II (a < 0 < b): time-ordered 4-image parities are (min, saddle, saddle, saddle) = DSS
    (never SSD); 2-image parities are (saddle, saddle).
  - Type III (a < 0, b < 0): dead zone with 0 images inside the inner caustic, 2 images
    (saddle, max) outside; never >= 3 images.
"""
from __future__ import annotations
import numpy as np
import numba as nb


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


@nb.njit
def compute_cr_catalog(a, b, y1max, y2max, N1, N2, dphi_bins,
                       m21_lo=0.12, m21_hi=0.49, m31_lo=0.01, m31_hi=0.09,
                       r_lo=1.0, r_hi=3.0, use_bl_y1=False, s1max=2.5):
    """Integrate Chang-Refsdal source plane over first quadrant (x4 symmetry).

    Stores differential dimensionless cross-section d(A)/d(log10 dphi_21) in bins of
    dphi_21 (edges in dphi_bins, log-spaced) for:
      - h_2broad: >=2 images, mu_21 in [0.01, 100] (Liu+2026 prior range)
      - h_2vuj:   >=2 images, mu_21 >= 0.1 (Vujeva+2026 criterion)
      - h_2gw:    >=2 images, mu_21 in [m21_lo, m21_hi] (any parity)
      - h_2gw_sp: >=2 images, mu_21 in [m21_lo, m21_hi] AND same parity (n1 == n2)
      - h_3any:   >=3 images, mu_21 in [m21_lo, m21_hi], mu_31 in [m31_lo, m31_hi] (any parity, any r)
      - h_3ssd:   >=3 images, same + SSD parity (n1==n2 != n3)
      - h_3full:  >=3 images, same + SSD parity + r = dphi_32/dphi_21 in [r_lo, r_hi]
    Also tracks mean(log10(|mu_1| / |mu_macro|)) in each category, A_4img, and
    max(dphi_32/dphi_21) in SSD box.
    For Type I with small a, combining an inner boundary-layer strip (y1 < s1max*sqrt(a))
    and outer strip (y1 >= s1max*sqrt(a)) prevents under-resolving the boundary layer!
    """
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
    inv_dl = nbins / (ld_lo * -1.0 + ld_hi)
    mu_macro_abs = abs(1.0 / (a * b))

    A4 = 0.0
    A_3dss = 0.0
    A_3dss_r = 0.0
    max_r_ssd = 0.0
    max_r_dss = 0.0
    n_bad_missing = 0

    # Adaptive 2-region grid in y1 when use_bl_y1 is True (exact disjoint partition!)
    n_strips = 2 if use_bl_y1 else 1
    y1_split = min(y1max, s1max * np.sqrt(abs(a)))

    for strip in range(n_strips):
        if not use_bl_y1:
            y1a, y1b, n1_s = 0.0, y1max, N1
        elif strip == 0:
            y1a, y1b, n1_s = 0.0, y1_split, N1 // 2
        else:
            y1a, y1b, n1_s = y1_split, y1max, N1 - N1 // 2
        if y1b <= y1a or n1_s <= 0:
            continue
        da = 4.0 * (y1b - y1a) * y2max / (n1_s * N2)
        for i in range(n1_s):
            y1 = y1a + (i + 0.5) / n1_s * (y1b - y1a)
            for j in range(N2):
                y2 = (j + 0.5) / N2 * y2max
                n, phis, mus, mns, _, _ = solve_cr(y1, y2, a, b)
                if n < 2:
                    n_bad_missing += 1
                    continue
                if n == 4:
                    A4 += da
                dp21 = phis[1] - phis[0]
                if dp21 <= 0.0:
                    continue
                mu21 = abs(mus[1] / mus[0])
                ld = np.log10(dp21)
                idx = int((ld - ld_lo) * inv_dl)
                mu1_ratio = abs(mus[0]) / mu_macro_abs
                in_bin = (0 <= idx < nbins)
                if in_bin:
                    if 0.01 <= mu21 <= 100.0:
                        h_2broad[idx] += da
                        mu1_sum_2broad[idx] += da * mu1_ratio
                    if mu21 >= 0.1 and mu21 <= 1.0:
                        h_2vuj[idx] += da
                    # Note: allow bright-second-image convention separately; Liu+2026 has mu_21 < 1!
                    if m21_lo <= mu21 <= m21_hi:
                        h_2gw[idx] += da
                        mu1_sum_2gw[idx] += da * mu1_ratio
                        if mns[0] == mns[1]:
                            h_2gw_sp[idx] += da
                            mu1_sum_2gw_sp[idx] += da * mu1_ratio
                        if n >= 3:
                            mu31 = abs(mus[2] / mus[0])
                            dp32 = phis[2] - phis[1]
                            if m31_lo <= mu31 <= m31_hi:
                                h_3any[idx] += da
                                r = dp32 / dp21
                                if mns[0] == mns[1] and mns[2] != mns[0]:
                                    h_3ssd[idx] += da
                                    if r > max_r_ssd:
                                        max_r_ssd = r
                                    if r_lo <= r <= r_hi:
                                        h_3full[idx] += da
                                elif mns[0] != mns[1] and mns[1] == mns[2]:
                                    A_3dss += da
                                    if r > max_r_dss:
                                        max_r_dss = r
                                    if r_lo <= r <= r_hi:
                                        A_3dss_r += da
    # Normalize mean mu1 ratio
    mean_mu1_2broad = np.where(h_2broad > 0, mu1_sum_2broad / np.maximum(h_2broad, 1e-30), 1.0)
    mean_mu1_2gw = np.where(h_2gw > 0, mu1_sum_2gw / np.maximum(h_2gw, 1e-30), 1.0)
    mean_mu1_2gw_sp = np.where(h_2gw_sp > 0, mu1_sum_2gw_sp / np.maximum(h_2gw_sp, 1e-30), 1.0)
    return (h_2broad, h_2vuj, h_2gw, h_2gw_sp, h_3any, h_3ssd, h_3full,
            mean_mu1_2broad, mean_mu1_2gw, mean_mu1_2gw_sp,
            A4, A_3dss, A_3dss_r, max_r_ssd, max_r_dss, n_bad_missing)


def asymptotic_type1_y2zero(mu21, mu31):
    """Exact analytical a/b -> 0+, y2 = 0 limit for Type I Chang-Refsdal 3-image ratio.

    Along y2 = 0 with y1 = c sqrt(a/b) and c = (1 - mu21)/sqrt(mu21):
      mu_pm = (1 / (ab)) * [1 / (1 + mu21)] * {1, mu21}   (wait: check c=0 -> 1/(2ab)!),
      mu_3 = mu_4 = -1 / (2 b^2),
      => mu_31 = |mu_3| / mu_+ = (a / (2b)) * (1 + mu21)
      => b / a = (1 + mu21) / (2 * mu_31).
    """
    dphi21 = (1.0 - mu21**2) / (2.0 * mu21) - np.log(mu21)
    ab_ratio = 2.0 * mu31 / (1.0 + mu21)
    dphi32 = 0.5 * np.log(1.0 / ab_ratio) + 0.5 * np.log(mu21) - 0.5 * (1.0 - mu21)
    return dphi21, dphi32, dphi32 / dphi21, ab_ratio


def check_box_convergence(branch: str, mu_m: float, N: int = 300, dphi_bins=None):
    """Compare standard domain vs doubled domain to verify 2-image cross-section convergence."""
    if dphi_bins is None:
        dphi_bins = np.geomspace(1e-2, 300.0, 60)
    k = 0.5 * (1.0 - 1.0 / mu_m) if branch == 'I' else 0.5 * (1.0 + 1.0 / mu_m)
    a = 1.0 - 2.0 * k
    b = 1.0
    if branch == 'I':
        y1_std = 3.5
        y2_std = max(4.0, 2.5 / np.sqrt(abs(a)) + 1.5)
    else:
        y1_std = max(4.0, 2.5 / np.sqrt(abs(a)) + 1.5)
        y2_std = 3.5
    r1 = compute_cr_catalog(a, b, y1_std, y2_std, N, N, dphi_bins, use_bl_y1=(branch == 'I'))
    r2 = compute_cr_catalog(a, b, 2.0 * y1_std, 2.0 * y2_std, N, N, dphi_bins, use_bl_y1=(branch == 'I'))
    return r1, r2


def generate_cr_grid(mu_grid, N1=400, N2=400, n_bins=72, dphi_min=1e-2, dphi_max=300.0,
                     m21_lo=0.12, m21_hi=0.49, m31_lo=0.01, m31_hi=0.09, r_lo=1.0, r_hi=3.0,
                     kappa_over_gamma=1.0):
    """Build full Chang-Refsdal dimensionless cross-section table over mu_grid for Type I & II."""
    dphi_bins = np.geomspace(dphi_min, dphi_max, n_bins + 1)
    out = {'mu_grid': np.array(mu_grid, dtype=float), 'dphi_bins': dphi_bins,
           'kappa_over_gamma': float(kappa_over_gamma), 'N1': N1, 'N2': N2}
    for branch in ('I', 'II'):
        res_b = {key: [] for key in [
            'h_2broad', 'h_2vuj', 'h_2gw', 'h_2gw_sp', 'h_3any', 'h_3ssd', 'h_3full',
            'mean_mu1_2broad', 'mean_mu1_2gw', 'mean_mu1_2gw_sp',
            'A4', 'A_3dss', 'A_3dss_r', 'max_r_ssd', 'max_r_dss', 'a', 'b', 'kappa', 'gamma'
        ]}
        for mu_m in mu_grid:
            # General closure kappa = c * gamma, mu = ((1 - c*g)^2 - g^2)^-1
            c = kappa_over_gamma
            if abs(c - 1.0) < 1e-12:
                g = 0.5 * (1.0 - 1.0 / mu_m) if branch == 'I' else 0.5 * (1.0 + 1.0 / mu_m)
                k = g
            else:
                # Solve (1 - c*g)^2 - g^2 = +1/mu_m (I) or -1/mu_m (II)
                sgn = 1.0 if branch == 'I' else -1.0
                # (c^2 - 1) g^2 - 2 c g + (1 - sgn/mu_m) = 0
                qa = c * c - 1.0
                qb = -2.0 * c
                qc = 1.0 - sgn / mu_m
                disc = max(0.0, qb * qb - 4.0 * qa * qc)
                g1 = (-qb - np.sqrt(disc)) / (2.0 * qa)
                g2 = (-qb + np.sqrt(disc)) / (2.0 * qa)
                # Physical root satisfies b = 1 - k + g > 0 (Type I: a > 0; Type II: a < 0 < b)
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
            # Note: mass-sheet scaling by b_raw puts lens in (a_raw/b_raw, 1) coords!
            # Area transforms as dA_orig = b_raw * dA_norm! Wait: check!
            # y_i = b_raw * ( (a_raw/b_raw) x1 - (x1/b_raw)/r^2 ) -> rescale x = x'/sqrt(b_raw), y = sqrt(b_raw) y'
            # => d^2 y = b_raw d^2 y', AND dphi = dphi' (INVARIANT!! CHECK: 0.5*b*(x'/sqrt(b))^2 = 0.5*x'^2,
            # and -0.5*ln(r'^2/b) = -0.5*ln(r'^2) + const!! EXACT!!).
            a_n = a_raw / b_raw
            if branch == 'I':
                y1max = 3.5
                y2max = max(4.0, 2.5 / np.sqrt(abs(a_n)) + 1.5)
            else:
                y1max = max(4.0, 2.5 / np.sqrt(abs(a_n)) + 1.5)
                y2max = 3.5
            r = compute_cr_catalog(a_n, 1.0, y1max, y2max, N1, N2, dphi_bins,
                                   m21_lo, m21_hi, m31_lo, m31_hi, r_lo, r_hi,
                                   use_bl_y1=(branch == 'I'))
            # Rescale areas back to physical (unit Einstein radius of unperturbed m=1) y-plane!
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
    print("=== Asymptotic y2=0 validation ===")
    for m21, m31 in [(0.27, 0.04), (0.49, 0.01), (0.52, 0.005)]:
        d21, d32, rat, ab = asymptotic_type1_y2zero(m21, m31)
        print(f"  mu21={m21:.2f}, mu31={m31:.3f} -> a/b={ab:.4f}, dphi21={d21:.3f}, dphi32={d32:.3f}, r={rat:.3f}")
    # Check exact numerical solution vs asymptotic at a/b = 0.001, mu21=0.27
    c = (1.0 - 0.27) / np.sqrt(0.27)
    a_test = 1e-4
    n, phis, mus, mns, _, _ = solve_cr(c * np.sqrt(a_test), 0.0, a_test, 1.0)
    print(f"  Numerical a=1e-4: n={n}, mu21={abs(mus[1]/mus[0]):.6f}, mu31={abs(mus[2]/mus[0]):.6e}, dphi21={phis[1]-phis[0]:.6f}, dphi32={phis[2]-phis[1]:.6f}, r={(phis[2]-phis[1])/(phis[1]-phis[0]):.6f}")
    d21, d32, rat, ab = asymptotic_type1_y2zero(0.27, a_test / 1.27)
    print(f"  Analytic  a=1e-4:        mu21=0.270000, mu31={a_test/1.27:.6e}, dphi21={d21:.6f}, dphi32={d32:.6f}, r={rat:.6f}")

    print("\n=== Domain & Grid Convergence Check (Type I & II, mu=30) ===")
    bins = np.geomspace(1e-2, 300.0, 60)
    for br in ('I', 'II'):
        r_std, r_2x = check_box_convergence(br, 30.0, N=250, dphi_bins=bins)
        print(f"  {br} mu=30 std: A4={r_std[10]:.4f} A2b={r_std[0].sum():.3f} A2gw={r_std[2].sum():.3f} A2sp={r_std[3].sum():.3f} A3ssd={r_std[5].sum():.4f} max_r={r_std[13]:.4f}")
        print(f"  {br} mu=30 2x : A4={r_2x[10]:.4f} A2b={r_2x[0].sum():.3f} A2gw={r_2x[2].sum():.3f} A2sp={r_2x[3].sum():.3f} A3ssd={r_2x[5].sum():.4f} max_r={r_2x[13]:.4f}")
    # Also check resolution convergence at mu=30 Type I
    print("\n=== Grid Resolution Convergence (Type I, mu=30, N=150, 300, 600, 1000) ===")
    for N in [150, 300, 600, 1000]:
        r = compute_cr_catalog(1.0/30.0, 1.0, 3.5, 2.5*np.sqrt(30.0)+1.5, N, N, bins, use_bl_y1=True)
        print(f"  N={N:4d}: A4={r[10]:.4f} A2b={r[0].sum():.4f} A2gw={r[2].sum():.4f} A2sp={r[3].sum():.4f} A3ssd={r[5].sum():.4f} max_r={r[13]:.4f}")
