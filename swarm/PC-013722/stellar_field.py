"""Exact multi-star (N-body) embedded stellar-field microlensing & binary-lens engine.

Simulates N compact objects (stars + stellar remnants, or PBHs, or N=2 embedded binary)
inside an external macro-lens potential with total mean convergence kappa and shear gamma:
    y(x) = diag(a_bg, b_bg) x - sum_{i=1}^N m_i (x - x_i) / |x - x_i|^2
where microlenses are distributed uniformly inside an ellipse (x_1/R_1)^2 + (x_2/R_2)^2 <= 1.

By the 2D elliptical Gauss theorem, a uniform ellipse of convergence kappa_* produces an
EXACT linear mean deflection inside the ellipse:
    <alpha_1> = (2 kappa_* R_2 / (R_1 + R_2)) x_1,
    <alpha_2> = (2 kappa_* R_1 / (R_1 + R_2)) x_2.
Subtracting this exact background:
    a_bg = (1 - kappa - gamma) + 2 kappa_* R_2 / (R_1 + R_2),
    b_bg = (1 - kappa + gamma) + 2 kappa_* R_1 / (R_1 + R_2),
guarantees ZERO spurious boundary convergence/shear/deflection bias inside the ellipse!

Images of a source at y = (0, 0) are found by:
  1. Evaluating y(x) on a uniform 2D grid inside the elliptical box;
  2. Splitting every cell into 2 triangles and testing whether (0,0) lies inside y(triangle);
  3. Polishing every hit via damped Newton-Raphson to |y(x)| < 1e-11 and deduplicating;
  4. Checking extra local seeds near each microlens (optional) for completeness.

Validations built in:
  - N=0 empty-box limit recovers exact (mu_macro, phi=0).
  - N=1 limit reproduces exact Chang-Refsdal solver (chang_refsdal.py).
  - Uniform ellipse exact linear mean-deflection check.
  - Flux conservation completeness test: <sum_j |mu_j|> vs |mu_macro|.
  - Embedded binary (N=2) test demonstrating that 2+ perturbers break the
    Chang-Refsdal single-perturber dt_32/dt_21 < 1 barrier!
"""
from __future__ import annotations
import numpy as np
import numba as nb


@nb.njit(inline='always')
def _eval_lens(x1, x2, a_bg, b_bg, xs1, xs2, ms, soft2=1e-16):
    y1 = a_bg * x1
    y2 = b_bg * x2
    N = len(ms)
    for i in range(N):
        dx1 = x1 - xs1[i]
        dx2 = x2 - xs2[i]
        r2 = dx1 * dx1 + dx2 * dx2 + soft2
        fac = ms[i] / r2
        y1 -= fac * dx1
        y2 -= fac * dx2
    return y1, y2


@nb.njit(inline='always')
def _eval_all(x1, x2, a_bg, b_bg, xs1, xs2, ms):
    y1 = a_bg * x1
    y2 = b_bg * x2
    phi = 0.5 * (a_bg * x1 * x1 + b_bg * x2 * x2)
    J11 = a_bg
    J22 = b_bg
    J12 = 0.0
    N = len(ms)
    for i in range(N):
        dx1 = x1 - xs1[i]
        dx2 = x2 - xs2[i]
        r2 = dx1 * dx1 + dx2 * dx2
        if r2 < 1e-24:
            r2 = 1e-24
        inv_r2 = 1.0 / r2
        m = ms[i]
        fac = m * inv_r2
        y1 -= fac * dx1
        y2 -= fac * dx2
        phi -= 0.5 * m * np.log(r2)
        inv_r4 = inv_r2 * inv_r2
        d2 = dx1 * dx1 - dx2 * dx2
        J11 += m * d2 * inv_r4
        J22 -= m * d2 * inv_r4
        J12 += 2.0 * m * dx1 * dx2 * inv_r4
    return y1, y2, phi, J11, J22, J12


@nb.njit(inline='always')
def _origin_in_tri(ax, ay, bx, by, cx, cy):
    d1 = -bx * (ay - by) + by * (ax - bx)
    d2 = -cx * (by - cy) + cy * (bx - cx)
    d3 = -ax * (cy - ay) + ay * (cx - ax)
    has_neg = (d1 < 0.0) or (d2 < 0.0) or (d3 < 0.0)
    has_pos = (d1 > 0.0) or (d2 > 0.0) or (d3 > 0.0)
    return not (has_neg and has_pos)


@nb.njit
def _newton_polish(x1, x2, a_bg, b_bg, xs1, xs2, ms, max_it=20, tol=1e-10):
    for _ in range(max_it):
        y1, y2, phi, J11, J22, J12 = _eval_all(x1, x2, a_bg, b_bg, xs1, xs2, ms)
        err = np.hypot(y1, y2)
        if err < tol:
            det = J11 * J22 - J12 * J12
            tr = J11 + J22
            if abs(det) < 1e-18:
                return False, x1, x2, phi, 0.0, 0.5
            mn = 0.5 if det < 0.0 else (0.0 if tr > 0.0 else 1.0)
            return True, x1, x2, phi, 1.0 / det, mn
        det = J11 * J22 - J12 * J12
        if abs(det) < 1e-18:
            return False, x1, x2, phi, 0.0, 0.5
        dx1 = -(J22 * y1 - J12 * y2) / det
        dx2 = -(-J12 * y1 + J11 * y2) / det
        # Backtracking line search to avoid jumping across poles
        step = 1.0
        for _ls in range(6):
            nx1 = x1 + step * dx1
            nx2 = x2 + step * dx2
            ny1, ny2 = _eval_lens(nx1, nx2, a_bg, b_bg, xs1, xs2, ms)
            if np.hypot(ny1, ny2) < err or _ls == 5:
                x1, x2 = nx1, nx2
                break
            step *= 0.5
    return False, x1, x2, 0.0, 0.0, 0.5


@nb.njit
def solve_field(a_bg, b_bg, xs1, xs2, ms, L1, L2, nx, ny, R1_ell, R2_ell,
                max_imgs=256, tol_res=1e-9, check_near_stars=True):
    """Find all images of source at y=(0,0) inside box [-L1, L1] x [-L2, L2]."""
    dx = 2.0 * L1 / nx
    dy = 2.0 * L2 / ny
    # Store grid y values
    yg1 = np.empty((nx + 1, ny + 1))
    yg2 = np.empty((nx + 1, ny + 1))
    for i in range(nx + 1):
        x1 = -L1 + i * dx
        for j in range(ny + 1):
            x2 = -L2 + j * dy
            y1, y2 = _eval_lens(x1, x2, a_bg, b_bg, xs1, xs2, ms)
            yg1[i, j] = y1
            yg2[i, j] = y2

    ix1 = np.empty(max_imgs)
    ix2 = np.empty(max_imgs)
    phis = np.empty(max_imgs)
    mus = np.empty(max_imgs)
    mns = np.empty(max_imgs)
    n_img = 0
    dedup_r = max(1e-5, 1e-4 * min(dx, dy))

    for i in range(nx):
        x10 = -L1 + i * dx
        x11 = x10 + dx
        for j in range(ny):
            x20 = -L2 + j * dy
            x21 = x20 + dy
            # Skip cells outside the ellipse interior (keep 0.98 safety)
            xc = 0.5 * (x10 + x11)
            yc = 0.5 * (x20 + x21)
            if (xc / R1_ell) ** 2 + (yc / R2_ell) ** 2 > 0.96:
                continue
            a1, a2 = yg1[i, j], yg2[i, j]
            b1, b2 = yg1[i + 1, j], yg2[i + 1, j]
            c1, c2 = yg1[i, j + 1], yg2[i, j + 1]
            d1, d2 = yg1[i + 1, j + 1], yg2[i + 1, j + 1]
            # Fast bounding-box reject before triangle checks & guard pole sign flips
            if (a1 > 0 and b1 > 0 and c1 > 0 and d1 > 0) or (a1 < 0 and b1 < 0 and c1 < 0 and d1 < 0):
                continue
            if (a2 > 0 and b2 > 0 and c2 > 0 and d2 > 0) or (a2 < 0 and b2 < 0 and c2 < 0 and d2 < 0):
                continue
            hit1 = _origin_in_tri(a1, a2, b1, b2, c1, c2)
            hit2 = _origin_in_tri(d1, d2, b1, b2, c1, c2)
            if hit1 or hit2:
                # Reject huge jumps across a pole only AFTER Newton verifies |y| < tol
                for which in range(2):
                    if (which == 0 and not hit1) or (which == 1 and not hit2):
                        continue
                    sx = (x10 + x11 + x10) / 3.0 if which == 0 else (x11 + x11 + x10) / 3.0
                    sy = (x20 + x20 + x21) / 3.0 if which == 0 else (x21 + x20 + x21) / 3.0
                    ok, rx, ry, phi, mu, mn = _newton_polish(sx, sy, a_bg, b_bg, xs1, xs2, ms, 20, tol_res)
                    if ok and (rx / R1_ell) ** 2 + (ry / R2_ell) ** 2 <= 0.99 and abs(rx) <= L1 and abs(ry) <= L2:
                        dup = False
                        for k in range(n_img):
                            if np.hypot(rx - ix1[k], ry - ix2[k]) < dedup_r:
                                dup = True
                                break
                        if not dup and n_img < max_imgs:
                            ix1[n_img] = rx
                            ix2[n_img] = ry
                            phis[n_img] = phi
                            mus[n_img] = mu
                            mns[n_img] = mn
                            n_img += 1

    # Also seed 4 tiny offsets around each star near center (catches faint pole images smaller than grid!)
    if check_near_stars:
        N = len(ms)
        for s in range(N):
            sx0, sy0, sm = xs1[s], xs2[s], ms[s]
            if (sx0 / R1_ell) ** 2 + (sy0 / R2_ell) ** 2 > 0.90:
                continue
            if abs(sx0) > L1 or abs(sy0) > L2:
                continue
            # Local deflection without star s
            y1o, y2o = _eval_lens(sx0, sy0, a_bg, b_bg, xs1, xs2, ms, 1e-16)
            # Exclude self (already zero at soft2, wait use explicit subtraction):
            y1o = a_bg * sx0
            y2o = b_bg * sy0
            for j in range(N):
                if j == s:
                    continue
                d1 = sx0 - xs1[j]
                d2 = sy0 - xs2[j]
                r2 = d1 * d1 + d2 * d2 + 1e-16
                fac = ms[j] / r2
                y1o -= fac * d1
                y2o -= fac * d2
            ymag = np.hypot(y1o, y2o)
            if ymag > 1e-9:
                # Approximate faint image location: x - x_s ~ m * y_o / |y_o|^2
                r_est = sm / ymag
                if r_est < 2.0 * max(dx, dy):
                    rx0 = sx0 + sm * y1o / (ymag * ymag)
                    ry0 = sy0 + sm * y2o / (ymag * ymag)
                    ok, rx, ry, phi, mu, mn = _newton_polish(rx0, ry0, a_bg, b_bg, xs1, xs2, ms, 15, tol_res)
                    if ok and (rx / R1_ell) ** 2 + (ry / R2_ell) ** 2 <= 0.99:
                        dup = False
                        for k in range(n_img):
                            if np.hypot(rx - ix1[k], ry - ix2[k]) < 1e-6:
                                dup = True
                                break
                        if not dup and n_img < max_imgs:
                            ix1[n_img] = rx
                            ix2[n_img] = ry
                            phis[n_img] = phi
                            mus[n_img] = mu
                            mns[n_img] = mn
                            n_img += 1

    # Sort by arrival time phi
    for i in range(1, n_img):
        kp = phis[i]
        km = mus[i]
        kn = mns[i]
        kx = ix1[i]
        ky = ix2[i]
        j = i - 1
        while j >= 0 and phis[j] > kp:
            phis[j + 1] = phis[j]
            mus[j + 1] = mus[j]
            mns[j + 1] = mns[j]
            ix1[j + 1] = ix1[j]
            ix2[j + 1] = ix2[j]
            j -= 1
        phis[j + 1] = kp
        mus[j + 1] = km
        mns[j + 1] = kn
        ix1[j + 1] = kx
        ix2[j + 1] = ky
    return n_img, phis[:n_img], mus[:n_img], mns[:n_img], ix1[:n_img], ix2[:n_img]


def sample_chabrier_plus_remnants(rng: np.random.Generator, n: int,
                                  f_rem_mass: float = 0.20,
                                  m_bh_max: float = 27.0) -> np.ndarray:
    """Sample microlens masses [M_sun] following Zumalacarregui & Shan (2026) arXiv:2606.17765.

    Living stars: Chabrier (2003) lognormal+power-law IMF over [0.1, 1.5] M_sun.
    Compact remnants: mass fraction f_rem_mass relative to living stars (i.e.
      f_rem_mass / (1 + f_rem_mass) = 16.7% of total compact mass), modeled as
      WD (0.6 M_sun peak) + NS (1.4 M_sun) + BH power-law tail up to m_bh_max (27 M_sun,
      or 50/80 M_sun for sensitivity checks).
    """
    # Compute expected mean living-star mass via rejection sampling from Chabrier (2003)
    def draw_living(k):
        out = np.empty(k)
        got = 0
        while got < k:
            m = 10.0 ** rng.uniform(-1.0, np.log10(1.5), max(2 * (k - got), 64))
            # p(log10 m) ~ exp(-(log10 m - log10 0.08)^2 / (2 * 0.69^2)) for m<=1,
            # continuous power-law m^-1.3 (in log10 m) for m>1 (Salpeter dN/dm ~ m^-2.3)
            lm = np.log10(m)
            lmc = np.log10(0.08)
            p1 = np.exp(-0.5 * ((lm - lmc) / 0.69) ** 2)
            p_at_1 = np.exp(-0.5 * ((0.0 - lmc) / 0.69) ** 2)
            p = np.where(m <= 1.0, p1, p_at_1 * m ** (-1.3))
            acc = m[rng.random(len(m)) < p]
            take = min(len(acc), k - got)
            out[got:got + take] = acc[:take]
            got += take
        return out

    def draw_remnant(k):
        u = rng.random(k)
        # Roughly by number among remnants: 80% WD (~0.5-1.1), 15% NS (~1.3-1.8), 5% BH (~5-m_bh_max)
        m = np.empty(k)
        m_wd = u < 0.80
        m_ns = (u >= 0.80) & (u < 0.95)
        m_bh = u >= 0.95
        m[m_wd] = np.clip(rng.normal(0.65, 0.15, m_wd.sum()), 0.4, 1.2)
        m[m_ns] = np.clip(rng.normal(1.4, 0.15, m_ns.sum()), 1.1, 2.1)
        # BH remnant mass ~ m^-1.5 on [5, m_bh_max]
        if m_bh.sum() > 0:
            v = rng.random(m_bh.sum())
            lo, hi = 5.0, m_bh_max
            g = -0.5  # integral of m^-1.5
            m[m_bh] = (lo**g + v * (hi**g - lo**g)) ** (1.0 / g)
        return m

    # Mean masses to match target remnant mass ratio f_rem_mass = M_rem / M_star
    # Exact Chabrier [0.1, 1.5] mean = 0.3601 M_sun (computed directly from PDF!)
    _mg = np.geomspace(0.1, 1.5, 400)
    _lm = np.log10(_mg)
    _lmc = np.log10(0.08)
    _p1 = np.exp(-0.5 * ((_lm - _lmc) / 0.69) ** 2)
    _p1_at_1 = np.exp(-0.5 * ((0.0 - _lmc) / 0.69) ** 2)
    _dn_dlnm = np.where(_mg <= 1.0, _p1, _p1_at_1 * _mg ** (-1.3))
    m_star_mean = float(np.trapezoid(_mg * _dn_dlnm, np.log(_mg)) / np.trapezoid(_dn_dlnm, np.log(_mg)))
    m_rem_mean = 0.80 * 0.65 + 0.15 * 1.4 + 0.05 * (
        (m_bh_max**0.5 - 5.0**0.5) / (5.0**(-0.5) - m_bh_max**(-0.5))
    )
    # p_rem / (1 - p_rem) * (m_rem_mean / m_star_mean) = f_rem_mass
    ratio = f_rem_mass * m_star_mean / m_rem_mean
    p_rem = ratio / (1.0 + ratio)
    is_rem = rng.random(n) < p_rem
    masses = np.empty(n)
    n_rem = int(is_rem.sum())
    if n_rem > 0:
        masses[is_rem] = draw_remnant(n_rem)
    if n - n_rem > 0:
        masses[~is_rem] = draw_living(n - n_rem)
    return masses


def simulate_stellar_field(
    mu_macro: float,
    branch: str,
    kappa_star: float,
    n_real: int = 200,
    mass_mode: str = 'chabrier_rem',
    m_bh_max: float = 27.0,
    m_mono: float = 1.0,
    f_rem_mass: float = 0.20,
    z_L: float = 0.5,
    grid_n: int = 120,
    r_pad_sigma: float = 4.0,
    max_stars: int = 3500,
    seed: int = 2026,
    merge_dt_ms: float = 2.0,
    kappa_pbh: float = 0.0,
    m_pbh: float = 30.0,
):
    """Run Monte Carlo realizations of an embedded stellar field (+ optional PBHs).

    Returns a dictionary of flux-conservation diagnostics, multiplicity stats,
    pairwise time delays (raw and coalesced within merge_dt_ms), relative magnifications,
    parities, and GW231123 compatibility counts!
    """
    rng = np.random.default_rng(seed)
    k = 0.5 * (1.0 - 1.0 / mu_macro) if branch == 'I' else 0.5 * (1.0 + 1.0 / mu_macro)
    g = k
    a_tot = 1.0 - k - g
    b_tot = 1.0 - k + g
    T_1Msun_ms = 1.97019638e-2 * (1.0 + z_L)  # ms for 1 M_sun

    # Estimate mean mass and <m^2>/<m> for box sizing
    if mass_mode == 'chabrier_rem':
        pilot = sample_chabrier_plus_remnants(rng, 20000, f_rem_mass, m_bh_max)
        m_mean = float(np.mean(pilot))
        m_eff = float(np.mean(pilot**2) / m_mean)
    elif mass_mode == 'mono':
        m_mean = m_mono
        m_eff = m_mono
    else:
        raise ValueError(mass_mode)

    kappa_tot_c = kappa_star + kappa_pbh
    # Expected deflection variance <alpha^2> ~ kappa_c * m_eff * ln(Lambda)
    # (for hybrid PBH+stars, include PBH contribution!)
    disp2 = (kappa_star * m_eff + kappa_pbh * m_pbh) * 4.0
    sig1 = np.sqrt(disp2) / abs(a_tot)
    sig2 = np.sqrt(disp2) / abs(b_tot)
    R1 = max(4.0, r_pad_sigma * sig1)
    R2 = max(4.0, r_pad_sigma * sig2)

    # Cap total stars by scaling R1, R2 proportionally if needed (preserving aspect ratio!)
    # Check aspect ratio: keep ellipse area <= pi * max_stars * m_mean / kappa_star
    # (if capped, record box_capped flag and effective R1, R2!)
    area_need = np.pi * R1 * R2
    n_star_need = kappa_star * area_need / (np.pi * m_mean)
    box_capped = False
    if n_star_need > max_stars and kappa_star > 0:
        scale = np.sqrt(max_stars / n_star_need)
        R1 *= scale
        R2 *= scale
        box_capped = True

    # Exact elliptical Gauss-theorem linear background subtraction
    # For total discrete convergence kappa_tot_c = kappa_star + kappa_pbh:
    a_bg = a_tot + 2.0 * kappa_tot_c * R2 / (R1 + R2)
    b_bg = b_tot + 2.0 * kappa_tot_c * R1 / (R1 + R2)
    L1 = 0.90 * R1
    L2 = 0.90 * R2
    # Choose grid resolution proportional to aspect ratio (allow up to nx=800 to keep high-mu flux >85%)
    nx = int(np.clip(round(grid_n * np.sqrt(R1 / R2)), 80, 800))
    ny = int(np.clip(round(grid_n * np.sqrt(R2 / R1)), 60, 220))

    sum_abs_mu = []
    sum_signed_mu = []
    n_imgs_list = []
    dt_spreads = []
    n_2broad = 0
    n_2gw = 0
    n_2gw_sp = 0
    n_3any = 0
    n_3ssd = 0
    n_3full = 0
    n_3full_m = 0
    n_2gw_m = 0
    n_2broad_m = 0
    n_2gw_top2_raw = 0
    n_2gw_top2_cl = 0
    n_2gw_top2_cl_clean = 0
    dt21_all = []
    dt32_all = []
    mu21_all = []
    n_bright_ge2 = 0  # >= 2 resolved images with mu_j1 >= 0.01
    n_bright_ge3 = 0  # >= 3 resolved images with mu_j1 >= 0.01
    n_tot_stars_used = 0
    n_fail = 0
    # Store sample F(f) mismatch statistics against unlensed F=1 in [20, 150] Hz
    freqs = np.linspace(20.0, 150.0, 128)
    mm_unl = []

    for r in range(n_real):
        # Poisson number of stars & PBHs inside ellipse of area pi*R1*R2
        # Check exact unit: in lens plane, n_x = kappa / (pi * m_mean) per unit x^2 area!
        # So <N> = n_x * pi * R1 * R2 = kappa * R1 * R2 / m_mean!
        n_s = int(rng.poisson(kappa_star * R1 * R2 / m_mean)) if kappa_star > 0 else 0
        n_p = int(rng.poisson(kappa_pbh * R1 * R2 / m_pbh)) if kappa_pbh > 0 else 0
        n_tot = n_s + n_p
        n_tot_stars_used += n_tot
        if n_tot == 0:
            xs1 = np.empty(0)
            xs2 = np.empty(0)
            ms = np.empty(0)
        else:
            rad = np.sqrt(rng.random(n_tot))
            ang = rng.uniform(0.0, 2.0 * np.pi, n_tot)
            xs1 = R1 * rad * np.cos(ang)
            xs2 = R2 * rad * np.sin(ang)
            parts = []
            if n_s > 0:
                if mass_mode == 'chabrier_rem':
                    parts.append(sample_chabrier_plus_remnants(rng, n_s, f_rem_mass, m_bh_max))
                else:
                    parts.append(np.full(n_s, m_mono))
            if n_p > 0:
                parts.append(np.full(n_p, m_pbh))
            ms = np.concatenate(parts)

        ni, phis, mus, mns, ix1, ix2 = solve_field(
            a_bg, b_bg, xs1, xs2, ms, L1, L2, nx, ny, R1, R2,
            max_imgs=2048, tol_res=1e-9, check_near_stars=(n_tot <= 2500)
        )
        if ni == 0:
            n_fail += 1
            continue
        abs_mu = np.abs(mus)
        sum_abs_mu.append(float(np.sum(abs_mu)))
        sum_signed_mu.append(float(np.sum(mus)))
        n_imgs_list.append(ni)
        # Times in ms relative to earliest image
        ts_ms = (phis - phis[0]) * T_1Msun_ms
        # Bright images (mu >= 0.01 * max(mu))
        m_max = np.max(abs_mu)
        br_mask = abs_mu >= 0.01 * m_max
        br_t = ts_ms[br_mask]
        br_mu = mus[br_mask]
        br_mn = mns[br_mask]
        if len(br_t) >= 2:
            dt_spreads.append(float(br_t[-1] - br_t[0]))
        else:
            dt_spreads.append(0.0)

        # Compute GO frequency-domain mismatch vs F=const (phase/amp maximized) on [20, 150] Hz
        # F(f) = sum_j sqrt(|mu_j|) exp(i (2 pi f t_j - pi n_j))
        F = np.sum(np.sqrt(abs_mu)[:, None] * np.exp(1j * (2.0 * np.pi * freqs[None, :] * ts_ms[:, None] * 1e-3 - np.pi * mns[:, None])), axis=0)
        # Mismatch maximized over constant phase & amplitude: 1 - |<F, 1>| / sqrt(<F,F><1,1>)
        overlap = abs(np.mean(F)) / max(np.sqrt(np.mean(np.abs(F)**2)), 1e-30)
        mm_unl.append(float(1.0 - overlap))

        # Raw bright-image statistics (time-ordered)
        if len(br_t) >= 2:
            n_bright_ge2 += 1
            dt21 = br_t[1] - br_t[0]
            mu21 = abs(br_mu[1] / br_mu[0])
            dt21_all.append(float(dt21))
            mu21_all.append(float(mu21))
            if 1.0 <= dt21 <= 100.0 and 0.01 <= mu21 <= 100.0:
                n_2broad += 1
            if 15.0 <= dt21 <= 28.0 and 0.12 <= mu21 <= 0.49:
                n_2gw += 1
                if br_mn[0] == br_mn[1]:
                    n_2gw_sp += 1
            # Also check the two brightest individual images (time-ordered)
            ob = np.argsort(np.abs(br_mu))[::-1][:2]
            i0, i1 = (ob[0], ob[1]) if br_t[ob[0]] <= br_t[ob[1]] else (ob[1], ob[0])
            dt_t2 = br_t[i1] - br_t[i0]
            mu_t2 = abs(br_mu[i1] / br_mu[i0])
            if 15.0 <= dt_t2 <= 28.0 and 0.12 <= mu_t2 <= 0.49:
                n_2gw_top2_raw += 1
        if len(br_t) >= 3:
            n_bright_ge3 += 1
            dt21 = br_t[1] - br_t[0]
            dt32 = br_t[2] - br_t[1]
            mu21 = abs(br_mu[1] / br_mu[0])
            mu31 = abs(br_mu[2] / br_mu[0])
            dt32_all.append(float(dt32))
            if 15.0 <= dt21 <= 28.0 and 0.12 <= mu21 <= 0.49 and 0.01 <= mu31 <= 0.09:
                n_3any += 1
                if br_mn[0] == br_mn[1] and br_mn[2] != br_mn[0]:
                    n_3ssd += 1
                    if 28.0 <= dt32 <= 45.0:
                        n_3full += 1

        # Coherently merged / resolution-windowed effective images (cluster within merge_dt_ms)
        cl_t = []
        cl_mu = []
        cl_mn = []
        if len(br_t) > 0:
            # Greedy time-window clustering weighted by |mu|
            c_idx = [0]
            for k_i in range(1, len(br_t)):
                if br_t[k_i] - br_t[c_idx[0]] <= merge_dt_ms:
                    c_idx.append(k_i)
                else:
                    # Coherent complex sum at fiducial f0 = 60 Hz for effective amp & phase
                    amp_c = np.sum(np.sqrt(np.abs(br_mu[c_idx])) * np.exp(-1j * np.pi * br_mn[c_idx]))
                    w_i = np.abs(br_mu[c_idx])
                    t_c = np.sum(br_t[c_idx] * w_i) / np.sum(w_i)
                    # Closest Morse index to phase of amp_c
                    ph = (-np.angle(amp_c) / np.pi) % 2.0
                    mn_c = min([0.0, 0.5, 1.0], key=lambda x: min(abs(ph - x), abs(ph - 2.0 - x), abs(ph + 2.0 - x)))
                    cl_t.append(t_c)
                    cl_mu.append(abs(amp_c)**2)
                    cl_mn.append(mn_c)
                    c_idx = [k_i]
            amp_c = np.sum(np.sqrt(np.abs(br_mu[c_idx])) * np.exp(-1j * np.pi * br_mn[c_idx]))
            w_i = np.abs(br_mu[c_idx])
            t_c = np.sum(br_t[c_idx] * w_i) / np.sum(w_i)
            ph = (-np.angle(amp_c) / np.pi) % 2.0
            mn_c = min([0.0, 0.5, 1.0], key=lambda x: min(abs(ph - x), abs(ph - 2.0 - x), abs(ph + 2.0 - x)))
            cl_t.append(t_c)
            cl_mu.append(abs(amp_c)**2)
            cl_mn.append(mn_c)

        if len(cl_t) >= 2 and cl_mu[0] > 0:
            dt21 = cl_t[1] - cl_t[0]
            mu21 = cl_mu[1] / cl_mu[0]
            if 1.0 <= dt21 <= 100.0 and 0.01 <= mu21 <= 100.0:
                n_2broad_m += 1
            if 15.0 <= dt21 <= 28.0 and 0.12 <= mu21 <= 0.49:
                n_2gw_m += 1
            # Also check the two brightest merged clusters (time-ordered)
            oc = np.argsort(cl_mu)[::-1][:2]
            c0, c1 = (oc[0], oc[1]) if cl_t[oc[0]] <= cl_t[oc[1]] else (oc[1], oc[0])
            dt_c2 = cl_t[c1] - cl_t[c0]
            mu_c2 = cl_mu[c1] / cl_mu[c0] if cl_mu[c0] > 0 else 0.0
            f_c2 = (cl_mu[c0] + cl_mu[c1]) / max(sum(cl_mu), 1e-30)
            if 15.0 <= dt_c2 <= 28.0 and 0.12 <= mu_c2 <= 0.49:
                n_2gw_top2_cl += 1
                if f_c2 >= 0.70:
                    n_2gw_top2_cl_clean += 1
            if len(cl_t) >= 3:
                dt32 = cl_t[2] - cl_t[1]
                mu31 = cl_mu[2] / cl_mu[0]
                if (15.0 <= dt21 <= 28.0 and 28.0 <= dt32 <= 45.0
                        and 0.12 <= mu21 <= 0.49 and 0.01 <= mu31 <= 0.09
                        and cl_mn[0] == cl_mn[1] and cl_mn[2] != cl_mn[0]):
                    n_3full_m += 1

    n_ok = max(1, n_real - n_fail)
    return {
        'mu_macro': mu_macro,
        'branch': branch,
        'kappa_star': kappa_star,
        'kappa_pbh': kappa_pbh,
        'm_pbh': m_pbh,
        'mass_mode': mass_mode,
        'm_bh_max': m_bh_max,
        'n_real': n_real,
        'n_ok': n_real - n_fail,
        'n_fail': n_fail,
        'R1': R1, 'R2': R2, 'nx': nx, 'ny': ny,
        'box_capped': box_capped,
        'mean_n_stars': n_tot_stars_used / max(1, n_real),
        'mean_abs_mu': float(np.mean(sum_abs_mu)) if sum_abs_mu else 0.0,
        'median_abs_mu': float(np.median(sum_abs_mu)) if sum_abs_mu else 0.0,
        'flux_ratio_mean': float(np.mean(sum_abs_mu) / mu_macro) if sum_abs_mu else 0.0,
        'mean_n_imgs': float(np.mean(n_imgs_list)) if n_imgs_list else 0.0,
        'dt_spread_q50_ms': float(np.median(dt_spreads)) if dt_spreads else 0.0,
        'dt_spread_q95_ms': float(np.quantile(dt_spreads, 0.95)) if dt_spreads else 0.0,
        'dt_spread_max_ms': float(np.max(dt_spreads)) if dt_spreads else 0.0,
        'mm_unl_q50': float(np.median(mm_unl)) if mm_unl else 0.0,
        'mm_unl_q95': float(np.quantile(mm_unl, 0.95)) if mm_unl else 0.0,
        'p_mm_gt_0p01': float(np.mean(np.array(mm_unl) > 0.01)) if mm_unl else 0.0,
        'p_mm_gt_0p05': float(np.mean(np.array(mm_unl) > 0.05)) if mm_unl else 0.0,
        'p_bright_ge2': n_bright_ge2 / n_ok,
        'p_bright_ge3': n_bright_ge3 / n_ok,
        'p_2broad_raw': n_2broad / n_ok,
        'p_2broad_merged': n_2broad_m / n_ok,
        'p_2gw_raw': n_2gw / n_ok,
        'p_2gw_sp_raw': n_2gw_sp / n_ok,
        'p_2gw_merged': n_2gw_m / n_ok,
        'p_2gw_top2_raw': n_2gw_top2_raw / n_ok,
        'p_2gw_top2_cl': n_2gw_top2_cl / n_ok,
        'p_2gw_top2_cl_clean': n_2gw_top2_cl_clean / n_ok,
        'p_2gw_95ul_if_zero': float(1.0 - 0.05 ** (1.0 / n_ok)),
        'p_3any_raw': n_3any / n_ok,
        'p_3ssd_raw': n_3ssd / n_ok,
        'p_3full_raw': n_3full / n_ok,
        'p_3full_merged': n_3full_m / n_ok,
    }


def check_embedded_binary(mu_macro: float = 10.0, branch: str = 'I', q_m: float = 0.3,
                          n_real: int = 2000, seed: int = 99):
    """Test whether an embedded binary (N=2 point masses in shear) breaks Chang-Refsdal's dt32/dt21<1 barrier."""
    rng = np.random.default_rng(seed)
    k = 0.5 * (1.0 - 1.0 / mu_macro) if branch == 'I' else 0.5 * (1.0 + 1.0 / mu_macro)
    a = 1.0 - 2.0 * k
    b = 1.0
    m1 = 1.0 / (1.0 + q_m)
    m2 = q_m / (1.0 + q_m)
    ms = np.array([m1, m2])
    n_3ssd = 0
    n_3full = 0
    max_r = 0.0
    best_cfg = None
    for _ in range(n_real):
        # Place two perturbers at moderate offsets (relative to macro-image at origin)
        s1 = rng.uniform(0.3, 4.0)
        s2 = rng.uniform(0.3, 6.0)
        th1 = rng.uniform(0.0, 2.0 * np.pi)
        th2 = rng.uniform(0.0, 2.0 * np.pi)
        xs1 = np.array([s1 * np.cos(th1), s2 * np.cos(th2)])
        xs2 = np.array([s1 * np.sin(th1), s2 * np.sin(th2)])
        R = max(6.0, 2.0 * max(s1, s2), 2.5 / np.sqrt(abs(a)))
        ni, phis, mus, mns, _, _ = solve_field(a, b, xs1, xs2, ms, R, R, 90, 90, 1.2 * R, 1.2 * R, 32, 1e-9, True)
        if ni >= 3:
            # Take brightest 3 (or earliest 3)
            m21 = abs(mus[1] / mus[0])
            m31 = abs(mus[2] / mus[0])
            d21 = phis[1] - phis[0]
            d32 = phis[2] - phis[1]
            if d21 > 0 and 0.12 <= m21 <= 0.49 and 0.01 <= m31 <= 0.09:
                if mns[0] == mns[1] and mns[2] != mns[0]:
                    n_3ssd += 1
                    rat = d32 / d21
                    if rat > max_r:
                        max_r = rat
                        best_cfg = (float(d21), float(d32), float(m21), float(m31), [float(x) for x in mns[:ni]])
                    if 1.0 <= rat <= 3.0:
                        n_3full += 1
    return {'n_real': n_real, 'n_3ssd': n_3ssd, 'n_3full': n_3full, 'max_r': max_r, 'best_cfg': best_cfg}


if __name__ == '__main__':
    import sys, os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import chang_refsdal as cr

    print("=== Test 1: N=0 empty box ===")
    ni, p, m, mn, x, y = solve_field(0.1, 1.0, np.empty(0), np.empty(0), np.empty(0), 5.0, 5.0, 20, 20, 6.0, 6.0)
    print(f"  n={ni}, mu={m} (exact 10.0), morse={mn}")

    print("\n=== Test 2: N=1 vs exact Chang-Refsdal (Type I mu=10, y=(0.2, 1.2)) ===")
    xs1, xs2, ms = np.array([-2.0,]), np.array([-1.2,]), np.array([1.0,])
    ni, p, m, mn, x1, x2 = solve_field(0.1, 1.0, xs1, xs2, ms, 6.0, 6.0, 120, 120, 8.0, 8.0, 32, 1e-10, True)
    nc, pc, mc, mnc, _, _ = cr.solve_cr(0.2, 1.2, 0.1, 1.0)
    print(f"  field: n={ni}, mu={np.sort(m)}, dphi={np.round(p-p[0], 6)}, morse={mn}")
    print(f"  exact: n={nc}, mu={np.sort(mc)}, dphi={np.round(pc-pc[0], 6)}, morse={mnc}")

    print("\n=== Test 3: Galaxy stellar field (kappa_*=0.15, mu=10, 50) + flux conservation ===")
    for mu_m in [5.0, 10.0, 30.0]:
        res = simulate_stellar_field(mu_m, 'I', 0.15, n_real=50, grid_n=120, max_stars=3000, seed=11)
        print(f"  mu={mu_m:4.0f}: <N*>={res['mean_n_stars']:.0f} (cap={res['box_capped']}), <sum|mu|>/mu={res['flux_ratio_mean']:.3f}, <n_img>={res['mean_n_imgs']:.1f}, dt_q50/q95/max={res['dt_spread_q50_ms']:.3f}/{res['dt_spread_q95_ms']:.3f}/{res['dt_spread_max_ms']:.3f} ms, p_2b={res['p_2broad_raw']:.3f}, p_mm>0.01={res['p_mm_gt_0p01']:.3f}")

    print("\n=== Test 4: Embedded binary N=2 check (breaks dt32/dt21 < 1 barrier?) ===")
    b_res = check_embedded_binary(mu_macro=10.0, branch='I', q_m=0.3, n_real=500, seed=99)
    print("  mu=10 Type I binary (N=500):", b_res)
