"""Numba-accelerated exact kernels matching SatGen (commit 7f76cf86) line-for-line.

Implements:
  1. Parkinson+08 (Benson+21 params) merger-tree branch generator matching
     SatGen cosmo.UpdateGlobalVariables / DrawProgenitors / TreeGen_Sub.
  2. Zhao+09 concentration-from-MAH matching galhalo.c2_Zhao09.
  3. Li et al. (2020) infall orbit sampling matching init.ZZLi2020.
  4. Green & van den Bosch (2019) tidal mass evolution + King62 tidal radius +
     Chandrasekhar dynamical friction + 2D-orbital-plane RK4 integration
     matching evolve.msub / evolve.alpha_from_c2 / profiles.Green / profiles.fDF.

Every kernel is verified directly against unmodified Python SatGen at runtime
before ensembles are executed.
"""

from __future__ import annotations

import math
import numpy as np
from numba import njit

G_CONST = 4.4985e-6          # kpc^3 Gyr^-2 Msun^-1 (SatGen config.G)
FOUR_PI = 4.0 * math.pi
FOUR_PI_G2 = FOUR_PI * G_CONST * G_CONST
THREE_PI_OVER_16G = 3.0 * math.pi / (16.0 * G_CONST)
TWO_OVER_ROOT_PI = 2.0 / math.sqrt(math.pi)
ROOT2 = math.sqrt(2.0)
ROOT2_OVER_PI = math.sqrt(2.0 / math.pi)
LNL_PREF = 0.75              # SatGen config.lnL_pref (Green+20 calibration)
RRES_KPC = 0.001             # SatGen config.Rres


@njit(cache=True)
def _seed_numba(seed: int) -> None:
    np.random.seed(seed)


@njit(cache=True)
def _lin_interp(x: float, xg: np.ndarray, yg: np.ndarray) -> float:
    n = xg.shape[0]
    if x <= xg[0]:
        return yg[0]
    if x >= xg[n - 1]:
        return yg[n - 1]
    lo = 0
    hi = n - 1
    while hi - lo > 1:
        mid = (lo + hi) >> 1
        if xg[mid] <= x:
            lo = mid
        else:
            hi = mid
    t = (x - xg[lo]) / (xg[hi] - xg[lo])
    return yg[lo] + t * (yg[hi] - yg[lo])


@njit(cache=True)
def _sigma_nb(M: float, lgM_g: np.ndarray, sig_g: np.ndarray) -> float:
    lgM = math.log10(M)
    x0 = lgM_g[0]
    dx = lgM_g[1] - x0
    f = (lgM - x0) / dx
    if f <= 0.0:
        return sig_g[0]
    n = lgM_g.shape[0]
    if f >= n - 1:
        return sig_g[n - 1]
    i = int(f)
    t = f - i
    return sig_g[i] + t * (sig_g[i + 1] - sig_g[i])


@njit(cache=True)
def _dlnsigmadlnM_nb(M: float, eps: float, lgM_g: np.ndarray, sig_g: np.ndarray) -> float:
    M1 = (1.0 + eps) * M
    M2 = (1.0 - eps) * M
    s1 = _sigma_nb(M1, lgM_g, sig_g)
    s2 = _sigma_nb(M2, lgM_g, sig_g)
    return (math.log(s1) - math.log(s2)) / (math.log(M1) - math.log(M2))


@njit(cache=True)
def pch08_step_quantities(
    M0: float, z0: float, Mres: float, Mmin: float,
    G0: float, g1: float, g2: float, g3: float, eps: float,
    lgM_g: np.ndarray, sig_g: np.ndarray, z_g: np.ndarray, W_g: np.ndarray,
):
    """Exact match to SatGen cosmo.UpdateGlobalVariables."""
    W0 = _lin_interp(z0, z_g, W_g)
    qres = (Mres / M0) if M0 > Mres else (Mmin / M0)
    if qres > 0.499:
        qres = 0.499
    sigres = _sigma_nb(qres * M0, lgM_g, sig_g)
    sig0 = _sigma_nb(M0, lgM_g, sig_g)
    sigh = _sigma_nb(0.5 * M0, lgM_g, sig_g)
    S0 = sig0 * sig0
    Sh = sigh * sigh
    Sres = sigres * sigres
    alphah = -_dlnsigmadlnM_nb(0.5 * M0, eps, lgM_g, sig_g)
    ures = sig0 / math.sqrt(Sres - S0)
    Vres = Sres / ((Sres - S0) ** 1.5)
    Vh = Sh / ((Sh - S0) ** 1.5)
    beta = math.log(Vres / Vh) / math.log(2.0 * qres)
    B = (2.0 ** beta) * Vh
    mu = alphah if g1 >= 0.0 else -math.log(sigres / sigh) / math.log(2.0 * qres)
    eta = beta - 1.0 - g1 * mu
    A = (ROOT2_OVER_PI * B * alphah * G0 / (2.0 ** (mu * g1))
         * ((W0 / sig0) ** g2) * ((sigh / sig0) ** g1))
    if qres >= (0.5 - eps):
        I = eps
    elif abs(eta) > eps:
        I = (0.5 ** eta - qres ** eta) / eta
    else:
        I = -math.log(2.0 * qres)
    Nup_dW = A * I
    dW1 = 0.1 * ROOT2 * math.sqrt(Sh - S0)
    dW2 = 0.1 / Nup_dW
    dW = dW1 if dW1 < dW2 else dW2
    return W0, dW, qres, sig0, sigh, S0, alphah, ures, B, beta, mu, eta, Nup_dW


@njit(cache=True)
def grow_branch_numba(
    M_start: float, z_start: float, Mres: float, Mmin: float, zmax: float,
    G0: float, g1: float, g2: float, g3: float, eps: float,
    lgM_g: np.ndarray, sig_g: np.ndarray, z_g: np.ndarray, W_g: np.ndarray,
    u_g: np.ndarray, J_g: np.ndarray, zsample: np.ndarray, max_children: int,
):
    """Grow one Parkinson+08 (Benson+21) branch exactly as SatGen TreeGen_Sub."""
    Nz = zsample.shape[0]
    m_grid = np.full(Nz, -1.0)
    child_M = np.empty(max_children)
    child_z = np.empty(max_children)
    n_child = 0
    trunc_children = 0

    hist_M = np.empty(Nz + 2)
    hist_z = np.empty(Nz + 2)
    hist_M[0] = M_start
    hist_z[0] = z_start
    n_hist = 1

    iz_cur = 0
    while iz_cur < Nz and zsample[iz_cur] < z_start - 1e-9:
        iz_cur += 1
    if iz_cur < Nz and zsample[iz_cur] <= z_start + 1e-9:
        m_grid[iz_cur] = M_start
        iz_cur += 1

    M0 = M_start
    z0 = z_start
    zleaf = z_start
    M_prev = M0
    z_prev = z0
    steps = 0
    max_steps = 4000000

    while M0 > Mmin and steps < max_steps:
        steps += 1
        if M0 > Mres:
            zleaf = z0
        W0, dW, qres, sig0, sigh, S0, alphah, ures, B, beta, mu, eta, Nup_dW = pch08_step_quantities(
            M0, z0, Mres, Mmin, G0, g1, g2, g3, eps, lgM_g, sig_g, z_g, W_g
        )
        Nupper = Nup_dW * dW
        Fval = ROOT2_OVER_PI * _lin_interp(ures, u_g, J_g) * (G0 / sig0) * ((W0 / sig0) ** g2) * dW
        if Fval > 0.5:
            Fval = 0.5

        r1 = np.random.random()
        M2 = 0.0
        if r1 > Nupper:
            M1 = M0 * (1.0 - Fval)
        else:
            r2 = np.random.random()
            if abs(eta) > 1e-12:
                q = (qres ** eta + r2 * (2.0 ** (-eta) - qres ** eta)) ** (1.0 / eta)
            else:
                q = qres * ((0.5 / qres) ** r2)
            r3 = np.random.random()
            M1_q = q * M0
            s1q = _sigma_nb(M1_q, lgM_g, sig_g)
            S1q = s1q * s1q
            V = (S1q / ((S1q - S0) ** 1.5)) * ((1.0 - S0 / S1q) ** g3)
            fac1 = -_dlnsigmadlnM_nb(M1_q, eps, lgM_g, sig_g) / alphah
            fac2 = V / (B * (q ** beta))
            fac3 = (((2.0 * q) ** mu) * s1q / sigh) ** g1
            if r3 < fac1 * fac2 * fac3:
                mt1 = M0 * (1.0 - Fval - q)
                mt2 = M0 * q
                if mt1 >= mt2:
                    M1, M2 = mt1, mt2
                else:
                    M1, M2 = mt2, mt1
            else:
                M1 = M0 * (1.0 - Fval)

        z_new = _lin_interp(W0 + dW, W_g, z_g)
        if z_new > zmax:
            break

        while iz_cur < Nz and zsample[iz_cur] <= z_new:
            frac = (zsample[iz_cur] - z_prev) / (z_new - z_prev) if z_new > z_prev else 1.0
            mv = M_prev + frac * (M1 - M_prev)
            if mv > Mres:
                m_grid[iz_cur] = mv
            if n_hist < Nz + 1:
                hist_M[n_hist] = mv
                hist_z[n_hist] = zsample[iz_cur]
                n_hist += 1
            iz_cur += 1

        if M1 > Mres and M2 > Mres:
            if n_child < max_children:
                child_M[n_child] = M2
                child_z[n_child] = z_new
                n_child += 1
            else:
                trunc_children += 1

        M_prev = M1
        z_prev = z_new
        M0 = M1
        z0 = z_new

    if n_hist < Nz + 2 and z_prev > hist_z[n_hist - 1]:
        hist_M[n_hist] = M_prev
        hist_z[n_hist] = z_prev
        n_hist += 1

    hit_cap = 1 if steps >= max_steps else 0
    return m_grid, zleaf, hist_M[:n_hist], hist_z[:n_hist], child_M[:n_child], child_z[:n_child], trunc_children, hit_cap


@njit(cache=True)
def c2_zhao_nb(Mv: np.ndarray, tv: np.ndarray) -> float:
    """Exact match to SatGen galhalo.c2_Zhao09 (version='zhao')."""
    n = Mv.shape[0]
    if n < 2 or tv[0] <= 0.0:
        return 8.0
    target = 0.04 * Mv[0]
    best_i = 0
    best_d = abs(Mv[0] - target)
    for i in range(1, n):
        d = abs(Mv[i] - target)
        if d < best_d:
            best_d = d
            best_i = i
    if tv[best_i] <= 0.0:
        return 30.0
    val = 4.0 * ((1.0 + (tv[0] / (3.75 * tv[best_i])) ** 8.4) ** 0.125)
    if not np.isfinite(val):
        return 8.0
    if val < 1.5:
        return 1.5
    if val > 39.5:
        return 39.5
    return val


@njit(cache=True)
def _nfw_f(x: float) -> float:
    return math.log(1.0 + x) - x / (1.0 + x)


@njit(cache=True)
def _nfw_props(r: float, Mh: float, ch: float, rh: float):
    """Return (M_enc, rho, sigma, tdyn) for an NFW halo at radius r."""
    rs = rh / ch
    fc = _nfw_f(ch)
    x = r / rs
    if x < 1e-8:
        x = 1e-8
    M_enc = Mh * _nfw_f(x) / fc
    rho0 = Mh / (FOUR_PI * rs * rs * rs * fc)
    rho = rho0 / (x * (1.0 + x) * (1.0 + x))
    Vmax = math.sqrt(G_CONST * Mh / rs * 0.2162165954 / fc)
    sig = Vmax * 1.4393 * (x ** 0.354) / (1.0 + 1.1756 * (x ** 0.725))
    rhobar = M_enc / ((4.0 / 3.0) * math.pi * r * r * r)
    tdyn = math.sqrt(THREE_PI_OVER_16G / max(rhobar, 1e-30))
    return M_enc, rho, sig, tdyn


@njit(cache=True)
def _green_m_enc(
    r_by_rvir: float, Minit: float, log10fb: float, log10ch: float,
    gvdb_mm: np.ndarray, log_fb_g: np.ndarray, log_cs_g: np.ndarray, r_g: np.ndarray,
) -> float:
    """Trilinear interpolation matching SatGen Green._from_interp(..., 'mass'), O(1) log-r lookup."""
    nfb = log_fb_g.shape[0]
    ncs = log_cs_g.shape[0]
    nr = r_g.shape[0]

    # r_g is exact np.logspace(-5.5, 1.0, 131) -> uniform step 0.05 in log10(r)!
    rf = r_by_rvir
    if rf <= r_g[0]:
        rf = r_g[0]
        lo_r = 0
        tr = 0.0
    elif rf >= r_g[nr - 1]:
        rf = r_g[nr - 1]
        lo_r = nr - 2
        tr = 1.0
    else:
        lr = math.log10(rf)
        fr = (lr + 5.5) / 0.05
        lo_r = int(fr)
        if lo_r < 0:
            lo_r = 0
        elif lo_r > nr - 2:
            lo_r = nr - 2
        tr = (rf - r_g[lo_r]) / (r_g[lo_r + 1] - r_g[lo_r])
    hi_r = lo_r + 1

    # Uniform grid in log10fb
    ff = (log10fb - log_fb_g[0]) / (log_fb_g[1] - log_fb_g[0])
    if ff < 0.0:
        ff = 0.0
    elif ff > nfb - 1.000001:
        ff = nfb - 1.000001
    i0 = int(ff)
    tf = ff - i0

    # Uniform grid in log10ch
    fc = (log10ch - log_cs_g[0]) / (log_cs_g[1] - log_cs_g[0])
    if fc < 0.0:
        fc = 0.0
    elif fc > ncs - 1.000001:
        fc = ncs - 1.000001
    j0 = int(fc)
    tc = fc - j0

    # Bilinear in (fb, c) on lo_r and hi_r, then linear in r_by_rvir (exact Green formula)
    v00 = gvdb_mm[i0, j0, lo_r]
    v10 = gvdb_mm[i0 + 1, j0, lo_r]
    v01 = gvdb_mm[i0, j0 + 1, lo_r]
    v11 = gvdb_mm[i0 + 1, j0 + 1, lo_r]
    val1 = (1.0 - tf) * ((1.0 - tc) * v00 + tc * v01) + tf * ((1.0 - tc) * v10 + tc * v11)

    w00 = gvdb_mm[i0, j0, hi_r]
    w10 = gvdb_mm[i0 + 1, j0, hi_r]
    w01 = gvdb_mm[i0, j0 + 1, hi_r]
    w11 = gvdb_mm[i0 + 1, j0 + 1, hi_r]
    val2 = (1.0 - tf) * ((1.0 - tc) * w00 + tc * w01) + tf * ((1.0 - tc) * w10 + tc * w11)

    return (val1 + tr * (val2 - val1)) * Minit


@njit(cache=True)
def _ltidal_king62(
    rhs: float, Minit: float, rh_sub: float, log10fb: float, log10ch: float,
    gvdb_mm: np.ndarray, log_fb_g: np.ndarray, log_cs_g: np.ndarray, r_g: np.ndarray,
    lt_hint: float = -1.0,
) -> float:
    """Warm-bracketed log-bisection for King62 tidal radius matching SatGen evolve.ltidal."""
    if rhs <= 0.0:
        return 9.999 * rh_sub
    a = RRES_KPC
    b = 9.999 * rh_sub
    if lt_hint > a and lt_hint < b:
        lo = lt_hint * 0.65
        hi = lt_hint * 1.55
        if lo < a:
            lo = a
        if hi > b:
            hi = b
        Mlo = _green_m_enc(lo / rh_sub, Minit, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
        Mhi = _green_m_enc(hi / rh_sub, Minit, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
        if (Mlo / (lo * lo * lo) - rhs) > 0.0 and (Mhi / (hi * hi * hi) - rhs) < 0.0:
            a = lo
            b = hi
        else:
            Ma = _green_m_enc(a / rh_sub, Minit, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
            if Ma / (a * a * a) - rhs <= 0.0:
                return a
            Mb = _green_m_enc(b / rh_sub, Minit, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
            if Mb / (b * b * b) - rhs >= 0.0:
                return b
    else:
        Ma = _green_m_enc(a / rh_sub, Minit, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
        if Ma / (a * a * a) - rhs <= 0.0:
            return a
        Mb = _green_m_enc(b / rh_sub, Minit, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
        if Mb / (b * b * b) - rhs >= 0.0:
            return b
    la = math.log(a)
    lb = math.log(b)
    for _ in range(28):
        lm = 0.5 * (la + lb)
        m = math.exp(lm)
        Mm = _green_m_enc(m / rh_sub, Minit, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
        fm = Mm / (m * m * m) - rhs
        if fm > 0.0:
            la = lm
        else:
            lb = lm
        if lb - la < 1e-3:
            break
    return math.exp(0.5 * (la + lb))


@njit(cache=True)
def _accel_2d(
    x: float, y: float, vx: float, vy: float,
    m_sat: float, Mh: float, ch: float, rh: float,
):
    r2 = x * x + y * y
    r = math.sqrt(r2)
    if r < 1e-3:
        r = 1e-3
        r2 = r * r
    M_enc, rho, sig, _ = _nfw_props(r, Mh, ch, rh)
    ag = -G_CONST * M_enc / (r2 * r)
    ax = ag * x
    ay = ag * y
    # Chandrasekhar DF (matching SatGen profiles.fDF, lnL_type=0, lnL_pref=0.75)
    v2 = vx * vx + vy * vy
    v = math.sqrt(v2)
    if v < 0.001:
        v = 0.001
    if m_sat > 0.0 and Mh > m_sat:
        lnL = LNL_PREF * math.log(Mh / m_sat)
        X = v / (ROOT2 * max(sig, 1e-6))
        coul = math.erf(X) - TWO_OVER_ROOT_PI * X * math.exp(-X * X)
        adf = -FOUR_PI_G2 * m_sat * rho * lnL * coul / (v * v * v)
        ax += adf * vx
        ay += adf * vy
    return ax, ay


@njit(cache=True)
def sample_zzli2020_nb(
    Mhost: float, Msub: float, z: float,
    sig_host: float, z_g: np.ndarray, W_g: np.ndarray,
    u_v: float, u_cum: float,
):
    """Exact match to SatGen init.ZZLi2020 (sample_unbound=True) using caller-supplied uniforms."""
    # u_v is a standard normal draw N(0,1); u_cum is U(0, 1)
    zeta = Msub / Mhost
    W = _lin_interp(z, z_g, W_g)
    nu = W / sig_host
    z043 = zeta ** 0.43
    A = 0.30 * nu - 3.33 * z043 + 0.56 * nu * z043
    B = -1.44 + 9.60 * z043
    v_by_vvir = 1.20 * math.exp(0.20 * u_v)
    lv = math.log(v_by_vvir / 1.04)
    eta = 0.89 * math.exp(-(lv * lv) / (2.0 * 0.20 * 0.20)) + A * (v_by_vvir + 1.0) + B
    if eta <= 0.0:
        one_minus_cos2t = u_cum
    else:
        cum = 0.9999 * u_cum
        one_minus_cos2t = (-1.0 / eta) * math.log(1.0 - cum * (1.0 - math.exp(-eta)))
    if one_minus_cos2t < 0.0:
        one_minus_cos2t = 0.0
    elif one_minus_cos2t > 1.0:
        one_minus_cos2t = 1.0
    theta = math.acos(math.sqrt(1.0 - one_minus_cos2t))
    return v_by_vvir, math.pi - theta


@njit(cache=True)
def evolve_sub_numba(
    ma: float, c_sub_in: float, rh_sub_init: float,
    iz_start: int, iz_end: int,
    h_M: np.ndarray, h_c: np.ndarray, h_rh: np.ndarray,
    tsample: np.ndarray,
    v_by_vvir: float, gamma_orb: float,
    gvdb_mm: np.ndarray, log_fb_g: np.ndarray, log_cs_g: np.ndarray, r_g: np.ndarray,
    phi_res: float, alpha_scale: float,
    n_rk4_substeps: int = 4,
    m_start_override: float = -1.0,
):
    """Evolve a single subhalo from iz_start down to iz_end (iz_start > iz_end) in host arrays.

    If m_start_override > 0, preserves the Green+19 tidal track referenced to peak mass `ma`
    and initial scale (c_sub_in, rh_sub_init), starting integration at bound mass m_start_override
    (used for stage 2 of two-stage indirect-infall stripping).

    Returns (alive: int, m_cur: float, r_now: float, r_min_frac: float).
    """
    if iz_start <= iz_end:
        m_out = m_start_override if m_start_override > 0.0 else ma
        return 1, m_out, 0.0, 10.0
    if h_M[iz_start] <= 0.0:
        return 0, 0.0, 0.0, 10.0

    c_sub = c_sub_in
    if c_sub < 1.0:
        c_sub = 1.0
    elif c_sub > 40.0:
        c_sub = 40.0
    log10ch = math.log10(c_sub)

    r0 = h_rh[iz_start]
    Vvir0 = math.sqrt(G_CONST * h_M[iz_start] / r0)
    V0 = v_by_vvir * Vvir0
    # Start at (x=r0, y=0) with radial velocity V0*cos(gamma), tangential V0*sin(gamma)
    x = r0
    y = 0.0
    vx = V0 * math.cos(gamma_orb)
    vy = V0 * math.sin(gamma_orb)

    m_cur = m_start_override if m_start_override > 0.0 else ma
    m_old = m_cur
    r_min_frac = 10.0
    lt_prev = -1.0
    for iz in range(iz_start, iz_end, -1):
        Mh = h_M[iz]
        ch = h_c[iz]
        rh = h_rh[iz]
        if Mh <= 0.0 or rh <= 0.0:
            return 0, 0.0, 0.0, r_min_frac
        dt = tsample[iz - 1] - tsample[iz]
        if dt <= 0.0:
            continue

        # 1. Tidal stripping at current state (matches SatGen order: ev.msub -> orb.integrate -> update_mass)
        r2 = x * x + y * y
        r = math.sqrt(r2)
        if r < 1e-3:
            r = 1e-3
            r2 = r * r
        M_enc, rho, _, tdyn = _nfw_props(r, Mh, ch, rh)
        L = x * vy - y * vx
        Om2 = (L * L) / (r2 * r2)
        dlnMdlnr = FOUR_PI * r2 * r * rho / max(M_enc, 1e-30)
        rhs = (M_enc / (r2 * r)) * (2.0 + Om2 * r2 * r / (G_CONST * max(M_enc, 1e-30)) - dlnMdlnr)

        fb = m_cur / ma
        if fb < phi_res:
            return 0, 0.0, 0.0, r_min_frac
        log10fb = math.log10(fb)
        lt = _ltidal_king62(rhs, ma, rh_sub_init, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g, lt_prev)
        lt_prev = lt
        if lt < rh_sub_init:
            M_lt = _green_m_enc(lt / rh_sub_init, ma, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
            alpha_v = 0.55 * (((c_sub / ch) / 2.0) ** (-1.0 / 3.0)) * alpha_scale
            dm = alpha_v * (m_cur - M_lt) * (dt / max(tdyn, 1e-6))
            if dm < 0.0:
                dm = 0.0
            m_new = m_cur - dm
        else:
            m_new = m_cur

        if not np.isfinite(m_new) or m_new <= phi_res * ma:
            return 0, 0.0, 0.0, r_min_frac

        # 2. Orbit integration (2D Cartesian RK4 with n_rk4_substeps)
        h_dt = dt / n_rk4_substeps
        for _ in range(n_rk4_substeps):
            ax1, ay1 = _accel_2d(x, y, vx, vy, m_old, Mh, ch, rh)
            x2 = x + 0.5 * h_dt * vx
            y2 = y + 0.5 * h_dt * vy
            vx2 = vx + 0.5 * h_dt * ax1
            vy2 = vy + 0.5 * h_dt * ay1
            ax2, ay2 = _accel_2d(x2, y2, vx2, vy2, m_old, Mh, ch, rh)
            x3 = x + 0.5 * h_dt * vx2
            y3 = y + 0.5 * h_dt * vy2
            vx3 = vx + 0.5 * h_dt * ax2
            vy3 = vy + 0.5 * h_dt * ay2
            ax3, ay3 = _accel_2d(x3, y3, vx3, vy3, m_old, Mh, ch, rh)
            x4 = x + h_dt * vx3
            y4 = y + h_dt * vy3
            vx4 = vx + h_dt * ax3
            vy4 = vy + h_dt * ay3
            ax4, ay4 = _accel_2d(x4, y4, vx4, vy4, m_old, Mh, ch, rh)
            x += (h_dt / 6.0) * (vx + 2.0 * vx2 + 2.0 * vx3 + vx4)
            y += (h_dt / 6.0) * (vy + 2.0 * vy2 + 2.0 * vy3 + vy4)
            vx += (h_dt / 6.0) * (ax1 + 2.0 * ax2 + 2.0 * ax3 + ax4)
            vy += (h_dt / 6.0) * (ay1 + 2.0 * ay2 + 2.0 * ay3 + ay4)

        r_now = math.sqrt(x * x + y * y)
        if not np.isfinite(r_now) or r_now <= 0.0:
            return 0, 0.0, 0.0, r_min_frac
        rf = r_now / max(rh, 1e-6)
        if rf < r_min_frac:
            r_min_frac = rf
        m_old = m_cur
        m_cur = m_new

    return 1, m_cur, math.sqrt(x * x + y * y), r_min_frac


@njit(cache=True)
def _accel_2d_grav_only(x: float, y: float, Mh: float, ch: float, rh: float):
    r2 = x * x + y * y
    r = math.sqrt(r2)
    if r < 1e-3:
        r = 1e-3
        r2 = r * r
    M_enc, _, _, _ = _nfw_props(r, Mh, ch, rh)
    ag = -G_CONST * M_enc / (r2 * r)
    return ag * x, ag * y


@njit(cache=True)
def evolve_sub_from_outer_numba(
    ma: float, c_sub_in: float, rh_sub_init: float,
    iz_acc: int, iz_end: int,
    h_M: np.ndarray, h_c: np.ndarray, h_rh: np.ndarray,
    tsample: np.ndarray,
    v_by_vvir: float, gamma_orb: float,
    gvdb_mm: np.ndarray, log_fb_g: np.ndarray, log_cs_g: np.ndarray, r_g: np.ndarray,
    phi_res: float, alpha_scale: float,
    n_rk4_substeps: int = 1,
    m_start_override: float = -1.0,
    r_start_mult: float = 1.8,
    max_dt_pre_gyr: float = 2.0,
):
    """Evolve a subhalo with dynamical pre-infall stripping outside R_vir (Mechanism B2).

    Starts from the virial-crossing orbit at iz_acc, integrates backwards in the extended
    NFW host potential (pure gravity) until r >= r_start_mult * R_vir(z) (capped by
    max_dt_pre_gyr, host existence, or orbital apocenter), then integrates forward with
    King62 tidal stripping + dynamical friction from iz_pre through iz_acc to iz_end.

    At r_start_mult <= 1.0, reduces identically to evolve_sub_numba from iz_acc.
    Returns (alive, m_cur, r_now, r_min_frac, m_at_rvir).
    """
    if iz_acc <= iz_end:
        m_out = m_start_override if m_start_override > 0.0 else ma
        return 1, m_out, 0.0, 10.0, m_out
    if h_M[iz_acc] <= 0.0 or h_rh[iz_acc] <= 0.0:
        return 0, 0.0, 0.0, 10.0, 0.0

    r0 = h_rh[iz_acc]
    Vvir0 = math.sqrt(G_CONST * h_M[iz_acc] / r0)
    V0 = v_by_vvir * Vvir0
    x = r0
    y = 0.0
    vx = V0 * math.cos(gamma_orb)
    vy = V0 * math.sin(gamma_orb)

    iz_pre = iz_acc
    Nz = h_M.shape[0]
    if r_start_mult > 1.0:
        t_acc = tsample[iz_acc]
        iz = iz_acc
        while iz + 1 < Nz:
            if h_M[iz + 1] <= 0.0 or h_rh[iz + 1] <= 0.0:
                break
            dt_back = tsample[iz] - tsample[iz + 1]
            if dt_back <= 0.0:
                iz += 1
                continue
            if (t_acc - tsample[iz + 1]) > max_dt_pre_gyr:
                break
            # Pure-gravity RK4 step backwards in time (step = -dt_back)
            Mh = h_M[iz + 1]
            ch = h_c[iz + 1]
            rh = h_rh[iz + 1]
            h_dt = -dt_back / 4.0
            xb, yb, vxb, vyb = x, y, vx, vy
            turned = False
            for _ in range(4):
                ax1, ay1 = _accel_2d_grav_only(xb, yb, Mh, ch, rh)
                x2 = xb + 0.5 * h_dt * vxb
                y2 = yb + 0.5 * h_dt * vyb
                vx2 = vxb + 0.5 * h_dt * ax1
                vy2 = vyb + 0.5 * h_dt * ay1
                ax2, ay2 = _accel_2d_grav_only(x2, y2, Mh, ch, rh)
                x3 = xb + 0.5 * h_dt * vx2
                y3 = yb + 0.5 * h_dt * vy2
                vx3 = vxb + 0.5 * h_dt * ax2
                vy3 = vyb + 0.5 * h_dt * ay2
                ax3, ay3 = _accel_2d_grav_only(x3, y3, Mh, ch, rh)
                x4 = xb + h_dt * vx3
                y4 = yb + h_dt * vy3
                vx4 = vxb + h_dt * ax3
                vy4 = vyb + h_dt * ay3
                ax4, ay4 = _accel_2d_grav_only(x4, y4, Mh, ch, rh)
                xb += (h_dt / 6.0) * (vxb + 2.0 * vx2 + 2.0 * vx3 + vx4)
                yb += (h_dt / 6.0) * (vyb + 2.0 * vy2 + 2.0 * vy3 + vy4)
                vxb += (h_dt / 6.0) * (ax1 + 2.0 * ax2 + 2.0 * ax3 + ax4)
                vyb += (h_dt / 6.0) * (ay1 + 2.0 * ay2 + 2.0 * ay3 + ay4)
                # In forward time, infall has r_dot = (x*vx+y*vy)/r < 0; stop if backward hits apocenter
                if (xb * vxb + yb * vyb) > 0.0:
                    turned = True
                    break
            if turned:
                break
            x, y, vx, vy = xb, yb, vxb, vyb
            iz += 1
            iz_pre = iz
            if math.sqrt(x * x + y * y) >= r_start_mult * rh:
                break

    c_sub = c_sub_in
    if c_sub < 1.0:
        c_sub = 1.0
    elif c_sub > 40.0:
        c_sub = 40.0
    log10ch = math.log10(c_sub)

    m_cur = m_start_override if m_start_override > 0.0 else ma
    m_old = m_cur
    m_at_rvir = m_cur
    r_min_frac = 10.0
    lt_prev = -1.0

    for iz in range(iz_pre, iz_end, -1):
        if iz == iz_acc:
            m_at_rvir = m_cur
        Mh = h_M[iz]
        ch = h_c[iz]
        rh = h_rh[iz]
        if Mh <= 0.0 or rh <= 0.0:
            return 0, 0.0, 0.0, r_min_frac, m_at_rvir
        dt = tsample[iz - 1] - tsample[iz]
        if dt <= 0.0:
            continue

        r2 = x * x + y * y
        r = math.sqrt(r2)
        if r < 1e-3:
            r = 1e-3
            r2 = r * r
        M_enc, rho, _, tdyn = _nfw_props(r, Mh, ch, rh)
        L = x * vy - y * vx
        Om2 = (L * L) / (r2 * r2)
        dlnMdlnr = FOUR_PI * r2 * r * rho / max(M_enc, 1e-30)
        rhs = (M_enc / (r2 * r)) * (2.0 + Om2 * r2 * r / (G_CONST * max(M_enc, 1e-30)) - dlnMdlnr)

        fb = m_cur / ma
        if fb < phi_res:
            return 0, 0.0, 0.0, r_min_frac, m_at_rvir
        log10fb = math.log10(fb)
        lt = _ltidal_king62(rhs, ma, rh_sub_init, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g, lt_prev)
        lt_prev = lt
        if lt < rh_sub_init:
            M_lt = _green_m_enc(lt / rh_sub_init, ma, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
            alpha_v = 0.55 * (((c_sub / ch) / 2.0) ** (-1.0 / 3.0)) * alpha_scale
            dm = alpha_v * (m_cur - M_lt) * (dt / max(tdyn, 1e-6))
            if dm < 0.0:
                dm = 0.0
            m_new = m_cur - dm
        else:
            m_new = m_cur

        if not np.isfinite(m_new) or m_new <= phi_res * ma:
            return 0, 0.0, 0.0, r_min_frac, m_at_rvir

        h_dt = dt / n_rk4_substeps
        for _ in range(n_rk4_substeps):
            ax1, ay1 = _accel_2d(x, y, vx, vy, m_old, Mh, ch, rh)
            x2 = x + 0.5 * h_dt * vx
            y2 = y + 0.5 * h_dt * vy
            vx2 = vx + 0.5 * h_dt * ax1
            vy2 = vy + 0.5 * h_dt * ay1
            ax2, ay2 = _accel_2d(x2, y2, vx2, vy2, m_old, Mh, ch, rh)
            x3 = x + 0.5 * h_dt * vx2
            y3 = y + 0.5 * h_dt * vy2
            vx3 = vx + 0.5 * h_dt * ax2
            vy3 = vy + 0.5 * h_dt * ay2
            ax3, ay3 = _accel_2d(x3, y3, vx3, vy3, m_old, Mh, ch, rh)
            x4 = x + h_dt * vx3
            y4 = y + h_dt * vy3
            vx4 = vx + h_dt * ax3
            vy4 = vy + h_dt * ay3
            ax4, ay4 = _accel_2d(x4, y4, vx4, vy4, m_old, Mh, ch, rh)
            x += (h_dt / 6.0) * (vx + 2.0 * vx2 + 2.0 * vx3 + vx4)
            y += (h_dt / 6.0) * (vy + 2.0 * vy2 + 2.0 * vy3 + vy4)
            vx += (h_dt / 6.0) * (ax1 + 2.0 * ax2 + 2.0 * ax3 + ax4)
            vy += (h_dt / 6.0) * (ay1 + 2.0 * ay2 + 2.0 * ay3 + ay4)

        r_now = math.sqrt(x * x + y * y)
        if not np.isfinite(r_now) or r_now <= 0.0:
            return 0, 0.0, 0.0, r_min_frac, m_at_rvir
        if iz <= iz_acc:
            rf = r_now / max(rh, 1e-6)
            if rf < r_min_frac:
                r_min_frac = rf
        m_old = m_cur
        m_cur = m_new

    return 1, m_cur, math.sqrt(x * x + y * y), r_min_frac, m_at_rvir


@njit(cache=True)
def _accel_2d_ext(
    x: float, y: float, vx: float, vy: float,
    m_sat: float, Mh: float, ch: float, rh: float,
    m_star: float, a_hern: float, df_mode: int, lnL_fixed: float,
):
    r2 = x * x + y * y
    r = math.sqrt(r2)
    if r < 1e-3:
        r = 1e-3
        r2 = r * r
    M_enc, rho, sig, _ = _nfw_props(r, Mh, ch, rh)
    if m_star > 0.0 and a_hern > 0.0:
        ra = r + a_hern
        M_enc += m_star * r2 / (ra * ra)
        rho += m_star * a_hern / (2.0 * math.pi * r * ra * ra * ra)
    ag = -G_CONST * M_enc / (r2 * r)
    ax = ag * x
    ay = ag * y
    if df_mode != 2 and m_sat > 0.0 and Mh > m_sat:
        v2 = vx * vx + vy * vy
        v = math.sqrt(v2)
        if v < 0.001:
            v = 0.001
        lnL = (LNL_PREF * math.log(Mh / m_sat)) if df_mode == 0 else lnL_fixed
        X = v / (ROOT2 * max(sig, 1e-6))
        coul = math.erf(X) - TWO_OVER_ROOT_PI * X * math.exp(-X * X)
        adf = -FOUR_PI_G2 * m_sat * rho * lnL * coul / (v * v * v)
        ax += adf * vx
        ay += adf * vy
    return ax, ay


@njit(cache=True)
def evolve_sub_ext_numba(
    ma: float, c_sub_in: float, rh_sub_init: float,
    iz_start: int, iz_end: int,
    h_M: np.ndarray, h_c: np.ndarray, h_rh: np.ndarray,
    m_star_arr: np.ndarray, a_hern_arr: np.ndarray,
    tsample: np.ndarray,
    v_by_vvir: float, gamma_orb: float,
    gvdb_mm: np.ndarray, log_fb_g: np.ndarray, log_cs_g: np.ndarray, r_g: np.ndarray,
    phi_res: float, alpha_scale: float,
    n_rk4_substeps: int = 1,
    m_start_override: float = -1.0,
    df_mode: int = 0,
    lnL_fixed: float = 4.0,
):
    """Generalized subhalo evolution with optional Hernquist central galaxy and configurable DF.

    df_mode: 0 = SatGen default (0.75*ln(M_h/m_sub)), 1 = fixed lnL_fixed (Du+25: 4.0), 2 = DF off.
    At m_star_arr == 0 and df_mode == 0, reduces identically to evolve_sub_numba.
    """
    if iz_start <= iz_end:
        m_out = m_start_override if m_start_override > 0.0 else ma
        return 1, m_out, 0.0, 10.0
    if h_M[iz_start] <= 0.0:
        return 0, 0.0, 0.0, 10.0

    c_sub = c_sub_in
    if c_sub < 1.0:
        c_sub = 1.0
    elif c_sub > 40.0:
        c_sub = 40.0
    log10ch = math.log10(c_sub)

    r0 = h_rh[iz_start]
    M_tot_0 = h_M[iz_start]
    ms0 = m_star_arr[iz_start]
    ah0 = a_hern_arr[iz_start]
    if ms0 > 0.0 and ah0 > 0.0:
        M_tot_0 += ms0 * (r0 * r0) / ((r0 + ah0) * (r0 + ah0))
    Vvir0 = math.sqrt(G_CONST * M_tot_0 / r0)
    V0 = v_by_vvir * Vvir0
    x = r0
    y = 0.0
    vx = V0 * math.cos(gamma_orb)
    vy = V0 * math.sin(gamma_orb)

    m_cur = m_start_override if m_start_override > 0.0 else ma
    m_old = m_cur
    r_min_frac = 10.0
    lt_prev = -1.0
    for iz in range(iz_start, iz_end, -1):
        Mh = h_M[iz]
        ch = h_c[iz]
        rh = h_rh[iz]
        ms = m_star_arr[iz]
        ah = a_hern_arr[iz]
        if Mh <= 0.0 or rh <= 0.0:
            return 0, 0.0, 0.0, r_min_frac
        dt = tsample[iz - 1] - tsample[iz]
        if dt <= 0.0:
            continue

        r2 = x * x + y * y
        r = math.sqrt(r2)
        if r < 1e-3:
            r = 1e-3
            r2 = r * r
        M_enc, rho, _, tdyn = _nfw_props(r, Mh, ch, rh)
        if ms > 0.0 and ah > 0.0:
            ra = r + ah
            M_enc += ms * r2 / (ra * ra)
            rho += ms * ah / (2.0 * math.pi * r * ra * ra * ra)
            rhobar = M_enc / ((4.0 / 3.0) * math.pi * r2 * r)
            tdyn = math.sqrt(THREE_PI_OVER_16G / max(rhobar, 1e-30))
        L = x * vy - y * vx
        Om2 = (L * L) / (r2 * r2)
        dlnMdlnr = FOUR_PI * r2 * r * rho / max(M_enc, 1e-30)
        rhs = (M_enc / (r2 * r)) * (2.0 + Om2 * r2 * r / (G_CONST * max(M_enc, 1e-30)) - dlnMdlnr)

        fb = m_cur / ma
        if fb < phi_res:
            return 0, 0.0, 0.0, r_min_frac
        log10fb = math.log10(fb)
        lt = _ltidal_king62(rhs, ma, rh_sub_init, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g, lt_prev)
        lt_prev = lt
        if lt < rh_sub_init:
            M_lt = _green_m_enc(lt / rh_sub_init, ma, log10fb, log10ch, gvdb_mm, log_fb_g, log_cs_g, r_g)
            alpha_v = 0.55 * (((c_sub / ch) / 2.0) ** (-1.0 / 3.0)) * alpha_scale
            dm = alpha_v * (m_cur - M_lt) * (dt / max(tdyn, 1e-6))
            if dm < 0.0:
                dm = 0.0
            m_new = m_cur - dm
        else:
            m_new = m_cur

        if not np.isfinite(m_new) or m_new <= phi_res * ma:
            return 0, 0.0, 0.0, r_min_frac

        h_dt = dt / n_rk4_substeps
        for _ in range(n_rk4_substeps):
            ax1, ay1 = _accel_2d_ext(x, y, vx, vy, m_old, Mh, ch, rh, ms, ah, df_mode, lnL_fixed)
            x2 = x + 0.5 * h_dt * vx
            y2 = y + 0.5 * h_dt * vy
            vx2 = vx + 0.5 * h_dt * ax1
            vy2 = vy + 0.5 * h_dt * ay1
            ax2, ay2 = _accel_2d_ext(x2, y2, vx2, vy2, m_old, Mh, ch, rh, ms, ah, df_mode, lnL_fixed)
            x3 = x + 0.5 * h_dt * vx2
            y3 = y + 0.5 * h_dt * vy2
            vx3 = vx + 0.5 * h_dt * ax2
            vy3 = vy + 0.5 * h_dt * ay2
            ax3, ay3 = _accel_2d_ext(x3, y3, vx3, vy3, m_old, Mh, ch, rh, ms, ah, df_mode, lnL_fixed)
            x4 = x + h_dt * vx3
            y4 = y + h_dt * vy3
            vx4 = vx + h_dt * ax3
            vy4 = vy + h_dt * ay3
            ax4, ay4 = _accel_2d_ext(x4, y4, vx4, vy4, m_old, Mh, ch, rh, ms, ah, df_mode, lnL_fixed)
            x += (h_dt / 6.0) * (vx + 2.0 * vx2 + 2.0 * vx3 + vx4)
            y += (h_dt / 6.0) * (vy + 2.0 * vy2 + 2.0 * vy3 + vy4)
            vx += (h_dt / 6.0) * (ax1 + 2.0 * ax2 + 2.0 * ax3 + ax4)
            vy += (h_dt / 6.0) * (ay1 + 2.0 * ay2 + 2.0 * ay3 + ay4)

        r_now = math.sqrt(x * x + y * y)
        if not np.isfinite(r_now) or r_now <= 0.0:
            return 0, 0.0, 0.0, r_min_frac
        rf = r_now / max(rh, 1e-6)
        if rf < r_min_frac:
            r_min_frac = rf
        m_old = m_cur
        m_cur = m_new

    return 1, m_cur, math.sqrt(x * x + y * y), r_min_frac
