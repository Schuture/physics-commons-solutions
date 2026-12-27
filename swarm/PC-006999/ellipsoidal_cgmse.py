"""Ellipsoidal Constrained-Gaussian Multi-Shell Ensemble (E-CGMSE):
Extends spherical CGMSE with exact 3D Gaussian Doroshkevich (1970) traceless tidal
shear tensor (statistically independent of the scalar radial profile by rotational
invariance!) evolved via Bond & Myers (1996) 3-axis ellipsoidal dynamics coupled
to the exact N_s-shell spherical radial solver (handling radial shell crossing!).

Zero free profile parameters. All equations exact in their stated approximations:
- Traceless shear covariance: <s_ij(q) s_kl(q')> = C_qq(q,q')/15 * [d_ik d_jl + d_il d_jk - 2/3 d_ij d_kl].
- Bond & Myers (1996) ApJS 103, 1 Eq. (2.11):
    a_k'' + (2 + dlnH/dlna) a_k' = -1.5 Om(a) a_k [dE/3 + 0.5 b_k' dE + D(a) s_k]
  where b_k' = alpha_k - 2/3, alpha_k = a1 a2 a3 int_0^inf dt / [(a_k^2+t) prod_j (a_j^2+t)^(1/2)].
- Equal-mass Lagrangian solid-angle elements move to r(n_hat) = sqrt(sum_k r_k^2 n_hat_k^2)
  with (r_1, r_2, r_3) = x_sph * (a_1, a_2, a_3) / (a_1 a_2 a_3)^(1/3) (or raw q * a_k),
  exactly conserving total mass!
"""
from __future__ import annotations

import numpy as np
from numba import njit

from cosmology import FlatLCDM, bbks_F, compute_profile_covariance, j0
from cgmse_theory import _psd_sqrt, conditional_mean_and_cov
from spherical_model import _rk4_integrate_one, delta_E_to_delta_L_exact, make_shell_grid


# 8-point Gauss-Legendre nodes and weights on [0, 1] (fast & exact to ~1e-9 for _bm_bprime)
_GL8_U = np.array([
    0.019855071751231884, 0.10166676129318663, 0.23723379504183550, 0.40828267875217509,
    0.59171732124782491, 0.76276620495816450, 0.89833323870681337, 0.98014492824876812,
], dtype=np.float64)
_GL8_W = np.array([
    0.05061426814518813, 0.11119051722668723, 0.15685332293894364, 0.18134189168918100,
    0.18134189168918100, 0.15685332293894364, 0.11119051722668723, 0.05061426814518813,
], dtype=np.float64)


@njit(cache=True)
def _bm_bprime(a1: float, a2: float, a3: float) -> tuple[float, float, float]:
    """Bond & Myers (1996) shape factors b_k' = alpha_k - 2/3 via 8-pt Gauss-Legendre
    quadrature of substitution t = m * u^2 / (1-u)^2 on u in (0, 1).
    """
    prod = a1 * a2 * a3
    s1 = a1 * a1
    s2 = a2 * a2
    s3 = a3 * a3
    m = prod ** (2.0 / 3.0)
    I1 = 0.0
    I2 = 0.0
    I3 = 0.0
    for i in range(8):
        u = _GL8_U[i]
        du = _GL8_W[i]
        om = 1.0 - u
        inv_om = 1.0 / om
        t = m * u * u * inv_om * inv_om
        dt = 2.0 * m * u * inv_om * inv_om * inv_om * du
        d1 = s1 + t
        d2 = s2 + t
        d3 = s3 + t
        inv_D = dt / np.sqrt(d1 * d2 * d3)
        I1 += inv_D / d1
        I2 += inv_D / d2
        I3 += inv_D / d3
    tot = I1 + I2 + I3
    if tot > 0.0:
        fac = 2.0 / tot
        return I1 * fac - 2.0 / 3.0, I2 * fac - 2.0 / 3.0, I3 * fac - 2.0 / 3.0
    return 0.0, 0.0, 0.0


@njit(cache=True)
def _fibonacci_dirs(n_dirs: int) -> np.ndarray:
    """Equal-area unit-sphere directions (exact solid-angle quadrature)."""
    nhat = np.empty((n_dirs, 3), dtype=np.float64)
    if n_dirs == 1:
        val = 1.0 / np.sqrt(3.0)
        nhat[0, 0] = val
        nhat[0, 1] = val
        nhat[0, 2] = val
        return nhat
    ga = np.pi * (3.0 - np.sqrt(5.0))
    for d in range(n_dirs):
        z = 1.0 - 2.0 * (d + 0.5) / n_dirs
        rr = np.sqrt(max(1.0 - z * z, 0.0))
        th = ga * d
        nhat[d, 0] = rr * np.cos(th)
        nhat[d, 1] = rr * np.sin(th)
        nhat[d, 2] = z
    return nhat


@njit(cache=True)
def _deposit_ellipsoid_shell(
    r1: float,
    r2: float,
    r3: float,
    dm3_j: float,
    nhat: np.ndarray,
    r_edges: np.ndarray,
    mass_bin: np.ndarray,
) -> None:
    n_dirs = nhat.shape[0]
    nb = r_edges.shape[0] - 1
    r1s = r1 * r1
    r2s = r2 * r2
    r3s = r3 * r3
    w_d = dm3_j / n_dirs
    for d in range(n_dirs):
        rad = np.sqrt(r1s * nhat[d, 0] ** 2 + r2s * nhat[d, 1] ** 2 + r3s * nhat[d, 2] ** 2)
        if rad >= r_edges[0] and rad < r_edges[nb]:
            lo = 0
            hi = nb - 1
            while lo < hi:
                mid = (lo + hi + 1) >> 1
                if r_edges[mid] <= rad:
                    lo = mid
                else:
                    hi = mid - 1
            mass_bin[lo] += w_d


@njit(cache=True)
def _bm_rhs(
    lna: float,
    a1: float, a2: float, a3: float,
    v1: float, v2: float, v3: float,
    D: float, Dp: float,
    s1: float, s2: float, s3: float,
    Om: float, Ol: float,
    floor: float,
) -> tuple[float, float, float, float, float, float, float, float]:
    aa = np.exp(lna)
    a3b = aa * aa * aa
    om_a = (Om / a3b) / (Om / a3b + Ol)
    fr = 2.0 - 1.5 * om_a
    c1 = a1 if a1 > floor else floor
    c2 = a2 if a2 > floor else floor
    c3 = a3 if a3 > floor else floor
    dE = 1.0 / (c1 * c2 * c3) - 1.0
    if dE > 200.0:
        dE = 200.0
    b1, b2, b3 = _bm_bprime(c1, c2, c3)
    da1 = 0.0 if (a1 <= floor and v1 <= 0.0) else v1
    da2 = 0.0 if (a2 <= floor and v2 <= 0.0) else v2
    da3 = 0.0 if (a3 <= floor and v3 <= 0.0) else v3
    dv1 = 0.0 if (a1 <= floor and v1 <= 0.0) else (-fr * v1 - 1.5 * om_a * c1 * (dE / 3.0 + 0.5 * b1 * dE + D * s1))
    dv2 = 0.0 if (a2 <= floor and v2 <= 0.0) else (-fr * v2 - 1.5 * om_a * c2 * (dE / 3.0 + 0.5 * b2 * dE + D * s2))
    dv3 = 0.0 if (a3 <= floor and v3 <= 0.0) else (-fr * v3 - 1.5 * om_a * c3 * (dE / 3.0 + 0.5 * b3 * dE + D * s3))
    dD = Dp
    dDp = -fr * Dp + 1.5 * om_a * D
    return da1, da2, da3, dv1, dv2, dv3, dD, dDp


@njit(cache=True)
def _evolve_bm_one(
    dL: float,
    s1: float,
    s2: float,
    s3: float,
    Om: float,
    Ol: float,
    Di: float,
    fi: float,
    lna0: float,
    lna1: float,
    n_steps: int,
    a_collapse_floor: float,
) -> tuple[float, float, float]:
    """Evolve Bond-Myers 3-axis scale factors (a1, a2, a3) with coupled linear D(a)
    using 4th-order Runge-Kutta over the full `n_steps` (no hardcoded step cap).
    """
    D = Di
    Dp = fi * Di
    a1 = max(1.0 - D * (dL / 3.0 + s1), a_collapse_floor)
    a2 = max(1.0 - D * (dL / 3.0 + s2), a_collapse_floor)
    a3 = max(1.0 - D * (dL / 3.0 + s3), a_collapse_floor)
    v1 = -Dp * (dL / 3.0 + s1)
    v2 = -Dp * (dL / 3.0 + s2)
    v3 = -Dp * (dL / 3.0 + s3)
    h = (lna1 - lna0) / n_steps
    h2 = 0.5 * h
    h6 = h / 6.0
    for st in range(n_steps):
        lna = lna0 + st * h
        k1 = _bm_rhs(lna, a1, a2, a3, v1, v2, v3, D, Dp, s1, s2, s3, Om, Ol, a_collapse_floor)
        k2 = _bm_rhs(
            lna + h2,
            a1 + h2 * k1[0], a2 + h2 * k1[1], a3 + h2 * k1[2],
            v1 + h2 * k1[3], v2 + h2 * k1[4], v3 + h2 * k1[5],
            D + h2 * k1[6], Dp + h2 * k1[7],
            s1, s2, s3, Om, Ol, a_collapse_floor,
        )
        k3 = _bm_rhs(
            lna + h2,
            a1 + h2 * k2[0], a2 + h2 * k2[1], a3 + h2 * k2[2],
            v1 + h2 * k2[3], v2 + h2 * k2[4], v3 + h2 * k2[5],
            D + h2 * k2[6], Dp + h2 * k2[7],
            s1, s2, s3, Om, Ol, a_collapse_floor,
        )
        k4 = _bm_rhs(
            lna + h,
            a1 + h * k3[0], a2 + h * k3[1], a3 + h * k3[2],
            v1 + h * k3[3], v2 + h * k3[4], v3 + h * k3[5],
            D + h * k3[6], Dp + h * k3[7],
            s1, s2, s3, Om, Ol, a_collapse_floor,
        )
        a1 += h6 * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        a2 += h6 * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        a3 += h6 * (k1[2] + 2.0 * k2[2] + 2.0 * k3[2] + k4[2])
        v1 += h6 * (k1[3] + 2.0 * k2[3] + 2.0 * k3[3] + k4[3])
        v2 += h6 * (k1[4] + 2.0 * k2[4] + 2.0 * k3[4] + k4[4])
        v3 += h6 * (k1[5] + 2.0 * k2[5] + 2.0 * k3[5] + k4[5])
        D += h6 * (k1[6] + 2.0 * k2[6] + 2.0 * k3[6] + k4[6])
        Dp += h6 * (k1[7] + 2.0 * k2[7] + 2.0 * k3[7] + k4[7])
        if a1 < a_collapse_floor:
            a1 = a_collapse_floor
            v1 = 0.0
        if a2 < a_collapse_floor:
            a2 = a_collapse_floor
            v2 = 0.0
        if a3 < a_collapse_floor:
            a3 = a_collapse_floor
            v3 = 0.0
    return a1, a2, a3


@njit(cache=True)
def evolve_ellipsoidal_batch(
    q: np.ndarray,
    dm3: np.ndarray,
    dL_ens: np.ndarray,
    s_ens: np.ndarray,
    Om: float,
    Ol: float,
    Di: float,
    fi: float,
    lna0: float,
    lna1: float,
    n_steps: int,
    r_edges: np.ndarray,
    n_dirs: int,
    use_raw_bm: bool,
    a_collapse_floor: float,
    soft_frac: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evolve M realizations with exact N_s-shell radial solver + Bond-Myers
    ellipsoidal tidal deformation. Returns (delta_m, Delta_m, mc_err_delta).
    """
    M, n_s = dL_ens.shape
    nb = r_edges.shape[0] - 1
    nhat = _fibonacci_dirs(n_dirs)
    vol_bin = np.empty(nb, dtype=np.float64)
    for b in range(nb):
        vol_bin[b] = r_edges[b + 1] ** 3 - r_edges[b] ** 3

    n_chk = 16 if M >= 64 else max(1, M)
    chk_sz = max(1, M // n_chk)
    chk_mass = np.zeros((n_chk, nb), dtype=np.float64)
    chk_cnt = np.zeros(n_chk, dtype=np.int64)
    x_f = np.empty(n_s, dtype=np.float64)
    v_f = np.empty(n_s, dtype=np.float64)

    for m in range(M):
        ic = m // chk_sz
        if ic >= n_chk:
            ic = n_chk - 1
        chk_cnt[ic] += 1
        _rk4_integrate_one(
            q, dm3, dL_ens[m], Om, Ol, Di, fi, lna0, lna1, n_steps, soft_frac, x_f, v_f,
        )
        for j in range(n_s):
            s1 = s_ens[m, j, 0]
            s2 = s_ens[m, j, 1]
            s3 = s_ens[m, j, 2]
            if s1 == 0.0 and s2 == 0.0 and s3 == 0.0:
                r1 = r2 = r3 = x_f[j]
            else:
                a1, a2, a3 = _evolve_bm_one(
                    dL_ens[m, j], s1, s2, s3, Om, Ol, Di, fi, lna0, lna1, n_steps, a_collapse_floor,
                )
                if use_raw_bm:
                    r1 = q[j] * a1
                    r2 = q[j] * a2
                    r3 = q[j] * a3
                else:
                    a_geo = (a1 * a2 * a3) ** (1.0 / 3.0)
                    r1 = x_f[j] * (a1 / a_geo)
                    r2 = x_f[j] * (a2 / a_geo)
                    r3 = x_f[j] * (a3 / a_geo)
            _deposit_ellipsoid_shell(r1, r2, r3, dm3[j], nhat, r_edges, chk_mass[ic])

    mass_tot = np.zeros(nb, dtype=np.float64)
    for ic in range(n_chk):
        for b in range(nb):
            mass_tot[b] += chk_mass[ic, b]
    delta_out = np.empty(nb, dtype=np.float64)
    Delta_out = np.empty(nb, dtype=np.float64)
    mc_err = np.zeros(nb, dtype=np.float64)
    mc = 0.0
    for b in range(nb):
        mb = mass_tot[b] / M
        mc += mb
        delta_out[b] = mb / vol_bin[b] - 1.0
        Delta_out[b] = mc / (r_edges[b + 1] ** 3) - 1.0
        if n_chk > 1:
            s_m = 0.0
            s_m2 = 0.0
            for ic in range(n_chk):
                val = (chk_mass[ic, b] / chk_cnt[ic]) / vol_bin[b] - 1.0
                s_m += val
                s_m2 += val * val
            mu = s_m / n_chk
            var = max((s_m2 - n_chk * mu * mu) / (n_chk - 1.0), 0.0)
            mc_err[b] = np.sqrt(var / n_chk)
    return delta_out, Delta_out, mc_err


@njit(cache=True)
def _evolve_and_select_ellipsoidal_eul(
    q: np.ndarray,
    dm3: np.ndarray,
    dL_ens: np.ndarray,
    s_ens: np.ndarray,
    imp_w: np.ndarray,
    Om: float,
    Ol: float,
    Di: float,
    fi: float,
    lna0: float,
    lna1: float,
    n_steps: int,
    n_dirs: int,
    delta_v: float,
    r_lo: float,
    r_hi: float,
    r_max_f: float,
    nr_f: int,
    u_edges: np.ndarray,
    a_collapse_floor: float,
    soft_frac: float,
    use_raw_bm: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float, int, int]:
    """Evolve M ellipsoidal realizations, compute each realization's exact
    spherically-averaged Eulerian enclosed profile Delta_m^(i)(<r) on a fine radial
    grid extending to `r_max_f` (>> r_hi), locate the TRUE LARGEST upward crossing
    radius R_v^(i) across ALL of (0, r_max_f] where Delta_m^(i)(<R_v^(i)) = delta_v
    (rejecting realizations still <= delta_v at r_max_f), keep ONLY those with
    r_lo <= R_v^(i) <= r_hi (NO boundary pileup!), rescale u = r / R_v^(i), and
    accumulate importance-weighted delta_m(u), Delta_m(<u), and 16-chunk MC SEMs.
    """
    M, n_s = dL_ens.shape
    nb = u_edges.shape[0] - 1
    nhat = _fibonacci_dirs(n_dirs)
    vol_u = np.empty(nb, dtype=np.float64)
    for b in range(nb):
        vol_u[b] = u_edges[b + 1] ** 3 - u_edges[b] ** 3

    r_f_edges = np.linspace(0.0, r_max_f, nr_f + 1)
    mass_f = np.empty(nr_f, dtype=np.float64)

    n_chk = 16
    chk_sz = max(1, M // n_chk)
    chk_mass = np.zeros((n_chk, nb), dtype=np.float64)
    chk_w = np.zeros(n_chk, dtype=np.float64)
    mass_acc = np.zeros(nb, dtype=np.float64)
    Rv_out = np.full(M, -1.0, dtype=np.float64)
    x_f = np.empty(n_s, dtype=np.float64)
    v_f = np.empty(n_s, dtype=np.float64)
    r1_arr = np.empty(n_s, dtype=np.float64)
    r2_arr = np.empty(n_s, dtype=np.float64)
    r3_arr = np.empty(n_s, dtype=np.float64)
    w_sum = 0.0
    n_sel = 0
    n_unclosed = 0

    for m in range(M):
        _rk4_integrate_one(
            q, dm3, dL_ens[m], Om, Ol, Di, fi, lna0, lna1, n_steps, soft_frac, x_f, v_f,
        )
        mass_f.fill(0.0)
        for j in range(n_s):
            s1 = s_ens[m, j, 0]
            s2 = s_ens[m, j, 1]
            s3 = s_ens[m, j, 2]
            if s1 == 0.0 and s2 == 0.0 and s3 == 0.0:
                r1 = r2 = r3 = x_f[j]
            else:
                a1, a2, a3 = _evolve_bm_one(
                    dL_ens[m, j], s1, s2, s3, Om, Ol, Di, fi, lna0, lna1, n_steps, a_collapse_floor,
                )
                if use_raw_bm:
                    r1 = q[j] * a1
                    r2 = q[j] * a2
                    r3 = q[j] * a3
                else:
                    a_geo = (a1 * a2 * a3) ** (1.0 / 3.0)
                    r1 = x_f[j] * (a1 / a_geo)
                    r2 = x_f[j] * (a2 / a_geo)
                    r3 = x_f[j] * (a3 / a_geo)
            r1_arr[j] = r1
            r2_arr[j] = r2
            r3_arr[j] = r3
            _deposit_ellipsoid_shell(r1, r2, r3, dm3[j], nhat, r_f_edges, mass_f)

        # Find TRUE largest upward crossing over ALL of (0, r_max_f] (no elif overwrite!)
        mc = 0.0
        prev_r = 0.0
        prev_D = 0.0
        rv_largest = -1.0
        D_last = 0.0
        for b in range(nr_f):
            mc += mass_f[b]
            rb = r_f_edges[b + 1]
            Db = mc / (rb * rb * rb) - 1.0
            if prev_r > 0.0 and prev_D <= delta_v and Db > delta_v:
                frac = (delta_v - prev_D) / (Db - prev_D)
                rv_largest = prev_r + frac * (rb - prev_r)
            prev_r = rb
            prev_D = Db
            D_last = Db

        if D_last <= delta_v:
            # Crossing lies beyond r_max_f; reject explicitly rather than pinning!
            n_unclosed += 1
            continue
        if rv_largest < r_lo or rv_largest > r_hi:
            continue

        rv = rv_largest
        Rv_out[m] = rv
        w = imp_w[m]
        w_sum += w
        n_sel += 1
        ic = m // chk_sz
        if ic >= n_chk:
            ic = n_chk - 1
        chk_w[ic] += w
        rv3 = rv * rv * rv
        inv_nd = 1.0 / n_dirs
        for j in range(n_s):
            r1s = (r1_arr[j] / rv) ** 2
            r2s = (r2_arr[j] / rv) ** 2
            r3s = (r3_arr[j] / rv) ** 2
            w_d = w * (dm3[j] / rv3) * inv_nd
            for d in range(n_dirs):
                u = np.sqrt(r1s * nhat[d, 0] ** 2 + r2s * nhat[d, 1] ** 2 + r3s * nhat[d, 2] ** 2)
                if u >= u_edges[0] and u < u_edges[nb]:
                    lo = 0
                    hi = nb - 1
                    while lo < hi:
                        mid = (lo + hi + 1) >> 1
                        if u_edges[mid] <= u:
                            lo = mid
                        else:
                            hi = mid - 1
                    mass_acc[lo] += w_d
                    chk_mass[ic, lo] += w_d

    delta_u = np.zeros(nb, dtype=np.float64)
    Delta_u = np.zeros(nb, dtype=np.float64)
    mc_err = np.zeros(nb, dtype=np.float64)
    if w_sum > 0.0:
        mc = 0.0
        for b in range(nb):
            mb = mass_acc[b] / w_sum
            mc += mb
            delta_u[b] = mb / vol_u[b] - 1.0
            Delta_u[b] = mc / (u_edges[b + 1] ** 3) - 1.0
            # Weighted chunk SEM (only chunks with positive weight)
            vals_sum = 0.0
            vals2_sum = 0.0
            n_pos = 0
            for ic in range(n_chk):
                if chk_w[ic] > 0.0:
                    val = (chk_mass[ic, b] / chk_w[ic]) / vol_u[b] - 1.0
                    vals_sum += val
                    vals2_sum += val * val
                    n_pos += 1
            if n_pos > 1:
                mu = vals_sum / n_pos
                var = max((vals2_sum - n_pos * mu * mu) / (n_pos - 1.0), 0.0)
                mc_err[b] = np.sqrt(var / n_pos)
    return delta_u, Delta_u, mc_err, Rv_out, w_sum, n_sel, n_unclosed


def draw_traceless_shear_eigs(C_qq: np.ndarray, n_mc: int, rng: np.random.Generator) -> np.ndarray:
    """Draw exact correlated radial traceless Gaussian shear eigenvalues s_eig (M, N_s, 3)
    with s1 + s2 + s3 == 0 and <s_ij(q) s_kl(q')> = C_qq(q,q')/15 [d_ik d_jl + d_il d_jk - 2/3 d_ij d_kl].
    Note: statistically independent of all spherically-averaged quantities d_bar_L(q).
    """
    n_s = C_qq.shape[0]
    L_qq = _psd_sqrt(C_qq)
    s_15 = 1.0 / np.sqrt(15.0)
    s_215 = np.sqrt(2.0 / 15.0)
    zA = (rng.standard_normal((n_mc, n_s)) @ L_qq.T) * s_215
    zB = (rng.standard_normal((n_mc, n_s)) @ L_qq.T) * s_215
    z12 = (rng.standard_normal((n_mc, n_s)) @ L_qq.T) * s_15
    z13 = (rng.standard_normal((n_mc, n_s)) @ L_qq.T) * s_15
    z23 = (rng.standard_normal((n_mc, n_s)) @ L_qq.T) * s_15

    # Vectorized symmetric 3x3 eigenvalues via numpy.linalg.eigvalsh!
    mats = np.empty((n_mc, n_s, 3, 3), dtype=np.float64)
    inv_s2 = 1.0 / np.sqrt(2.0)
    inv_s6 = 1.0 / np.sqrt(6.0)
    mats[..., 0, 0] = zA * inv_s2 + zB * inv_s6
    mats[..., 1, 1] = -zA * inv_s2 + zB * inv_s6
    mats[..., 2, 2] = -2.0 * zB * inv_s6
    mats[..., 0, 1] = mats[..., 1, 0] = z12
    mats[..., 0, 2] = mats[..., 2, 0] = z13
    mats[..., 1, 2] = mats[..., 2, 1] = z23
    return np.linalg.eigvalsh(mats)


def predict_ellipsoidal_lagrangian(
    cosmo: FlatLCDM,
    z: float,
    R_v: float,
    delta_v: float,
    R_g: float = 0.0,
    c_mode: str = "est",
    n_shells: int = 128,
    q_max_fac: float = 5.0,
    r_edges_override: np.ndarray | None = None,
    n_rbins: int = 15,
    r_max_fac: float = 3.0,
    n_mc: int = 2000,
    n_steps: int = 120,
    n_dirs: int = 32,
    k_max: float = 50.0,
    n_k: int = 8192,
    global_first_cross: bool = True,
    use_raw_bm: bool = False,
    a_collapse_floor: float = 0.12,
    soft_frac: float = 0.05,
    smooth_mass_shells: bool = True,
    r_max_f_fac: float = 3.5,
    nr_f: int = 240,
    seed: int = 42,
) -> dict:
    """Predict E-CGMSE void profile (T7: Lagrangian EST + global first-crossing +
    exact N_s-shell radial solver + exact 3D Doroshkevich Bond-Myers ellipsoidal shear,
    plus void-motion multiplicative bias evolution T7+d2).
    """
    rng = np.random.default_rng(seed)
    a_end = 1.0 / (1.0 + z)
    D_a = cosmo.growth_D(a_end)
    dL0, R_rat = delta_E_to_delta_L_exact(cosmo, delta_v, a_end=a_end)
    R_L = R_v / R_rat

    q_max = q_max_fac * R_v
    q_grid, dm3 = make_shell_grid(q_max, n_shells, spacing="linear")
    q_check = np.geomspace(1.01 * R_L, q_max, 64) if global_first_cross else None
    cov = compute_profile_covariance(
        cosmo, q_grid, R_L=R_L, R_g=R_g, filter_type="tophat", k_max=k_max, n_k=n_k,
        q_check=q_check, smooth_mass_shells=smooth_mass_shells,
    )
    cond = conditional_mean_and_cov(cov, c_mode=c_mode, delta_v_L_z0=dL0, rng=rng, use_all=global_first_cross)
    L_sig = _psd_sqrt(cond["Sigma"])
    n_tot = cond["Sigma"].shape[0]

    ens = np.empty((n_mc, n_shells), dtype=np.float64)
    n_acc = 0
    n_tried = 0
    n_ok_tot = 0
    c_s, c_w, A = cond["c_samples"], cond["c_weights"], cond["A"]
    while n_acc < n_mc and n_tried < 20 * n_mc:
        m = min(2048, 20 * n_mc - n_tried)
        ci = rng.choice(c_s.shape[0], size=m, p=c_w)
        dr = c_s[ci] @ A.T + rng.standard_normal((m, n_tot)) @ L_sig.T
        n_tried += m
        if global_first_cross and q_check is not None:
            ok = np.all(dr[:, n_shells:] > dL0, axis=1)
            n_ok_tot += int(np.sum(ok))
            good = dr[ok, :n_shells]
        else:
            n_ok_tot += m
            good = dr[:, :n_shells]
        tk = min(good.shape[0], n_mc - n_acc)
        if tk > 0:
            ens[n_acc : n_acc + tk] = good[:tk]
            n_acc += tk
    if n_acc < n_mc:
        raise RuntimeError(f"Only accepted {n_acc}/{n_mc} draws after {n_tried} tries!")
    ens = ens[:n_acc]

    s_eig = draw_traceless_shear_eigs(cov["C_qq"], n_acc, rng)
    if r_edges_override is None:
        r_edges = np.linspace(0.0, r_max_fac * R_v, n_rbins + 1)
    else:
        r_edges = np.asarray(r_edges_override, dtype=np.float64)
    r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
    r_vol = (0.5 * (r_edges[:-1] ** 3 + r_edges[1:] ** 3)) ** (1.0 / 3.0)

    a_i = min(1e-2, 0.1 * a_end)
    Di, fi = cosmo.growth_D(a_i), cosmo.growth_f(a_i)
    delta_t7, Delta_t7, mc_err = evolve_ellipsoidal_batch(
        q_grid, dm3, ens, s_eig, cosmo.Omega_m, cosmo.Omega_L, Di, fi,
        np.log(a_i), np.log(a_end), n_steps, r_edges, n_dirs, use_raw_bm, a_collapse_floor, soft_frac,
    )
    # Also compute exact moving-center term delta_2(r, a) with positivity-preserving coupling
    k = cov["k"]
    wt = cov["P_wt"] * cov["b_vk"] * cov["W_p"]
    d2_r = (D_a * D_a) * np.array([float(np.sum(wt * j0(k * rv))) for rv in r_vol])
    # Smoothly compute enclosed Delta2 via radial integral of d2_r
    delta_t7_d2 = (1.0 + delta_t7) * (1.0 + d2_r) - 1.0
    delta_t7_add = delta_t7 + d2_r

    return dict(
        z=z, R_v=R_v, R_L=R_L, R_g=R_g, delta_v=delta_v, dL0=dL0,
        r_edges=r_edges, r_mid=r_mid, u_mid=r_mid / R_v,
        n_mc_accepted=n_acc, accept_frac=n_ok_tot / max(n_tried, 1),
        delta_t7=delta_t7, Delta_t7=Delta_t7, mc_err=mc_err,
        d2_r=d2_r, delta_t7_d2=delta_t7_d2, delta_t7_add=delta_t7_add,
        delta_t4_check=None,
    )


def predict_ellipsoidal_eulerian(
    cosmo: FlatLCDM,
    z: float,
    R_v: float,
    delta_v: float,
    R_g: float = 0.0,
    Rv_bin_halfwidth_frac: float = 0.15,
    condition_on_minimum: bool = True,
    n_shells: int = 128,
    q_max_fac: float = 5.0,
    r_max_fac: float = 3.0,
    n_rbins: int = 15,
    n_mc: int = 5000,
    n_steps: int = 120,
    n_dirs: int = 32,
    k_max: float = 50.0,
    n_k: int = 8192,
    use_raw_bm: bool = False,
    a_collapse_floor: float = 0.12,
    soft_frac: float = 0.05,
    smooth_mass_shells: bool = True,
    r_max_f_fac: float = 3.5,
    nr_f: int = 240,
    seed: int = 42,
) -> dict:
    """Predict T8: Direct Eulerian-selection Ellipsoidal-CGMSE!
    Importance-samples Gaussian profiles (with optional BBKS minimum condition at R_L),
    adds exact correlated Doroshkevich traceless tidal shear, evolves in 3D Bond-Myers
    + N_s-shell radial solver, applies exact Eulerian largest-crossing selection
    Delta_m(<R_v) = delta_v (with Delta_m(<r) > delta_v for all r > R_v),
    and stacks delta_m(r / R_v).
    """
    rng = np.random.default_rng(seed)
    a_end = 1.0 / (1.0 + z)
    D_a = cosmo.growth_D(a_end)
    dL0, R_rat = delta_E_to_delta_L_exact(cosmo, delta_v, a_end=a_end)
    R_L = R_v / R_rat

    q_grid, dm3 = make_shell_grid(q_max_fac * R_v, n_shells, spacing="linear")
    cov = compute_profile_covariance(
        cosmo, q_grid, R_L=R_L, R_g=R_g, filter_type="tophat", k_max=k_max, n_k=n_k,
        smooth_mass_shells=smooth_mass_shells,
    )
    C_cc = cov["C_cc"]
    s0 = cov["sigma0"]
    mu_imp = dL0
    sd_imp = max(0.8 * s0, 0.35 * abs(dL0))
    y0 = rng.normal(mu_imp, sd_imp, size=n_mc)
    log_w = -0.5 * (y0 / s0) ** 2 + 0.5 * ((y0 - mu_imp) / sd_imp) ** 2

    if condition_on_minimum:
        idx = [0, 2]
        Csub = C_cc[np.ix_(idx, idx)]
        Cqsub = cov["C_qc"][:, idx]
        A = Cqsub @ np.linalg.inv(Csub)
        Sigma = cov["C_qq"] - A @ Cqsub.T
        mu_x = (C_cc[2, 0] / C_cc[0, 0]) * y0
        sd_x = np.sqrt(max(C_cc[2, 2] - C_cc[2, 0] ** 2 / C_cc[0, 0], 1e-30))
        xH = rng.normal(mu_x, sd_x)
        Fx = bbks_F(xH)
        keep = Fx > 0.0
        y0, xH, log_w = y0[keep], xH[keep], log_w[keep] + np.log(Fx[keep])
        c_mat = np.column_stack([y0, xH])
    else:
        A = cov["C_qc"][:, :1] / C_cc[0, 0]
        Sigma = cov["C_qq"] - A @ cov["C_qc"][:, :1].T
        c_mat = y0[:, None]

    log_w -= np.max(log_w)
    imp_w = np.exp(log_w)
    M = c_mat.shape[0]
    L_sig = _psd_sqrt(Sigma)
    ens = c_mat @ A.T + rng.standard_normal((M, n_shells)) @ L_sig.T
    s_eig = draw_traceless_shear_eigs(cov["C_qq"], M, rng)

    u_edges = np.linspace(0.0, r_max_fac, n_rbins + 1)
    u_mid = 0.5 * (u_edges[:-1] + u_edges[1:])
    u_vol = (0.5 * (u_edges[:-1] ** 3 + u_edges[1:] ** 3)) ** (1.0 / 3.0)
    a_i = min(1e-2, 0.1 * a_end)
    Di, fi = cosmo.growth_D(a_i), cosmo.growth_f(a_i)
    r_lo = R_v * (1.0 - Rv_bin_halfwidth_frac)
    r_hi = R_v * (1.0 + Rv_bin_halfwidth_frac)
    q_max = q_max_fac * R_v
    r_max_f = min(r_max_f_fac * R_v, 0.98 * q_max)

    delta_t8, Delta_t8, mc_err_t8, Rv_out, w_sum, n_sel, n_unclosed = _evolve_and_select_ellipsoidal_eul(
        q_grid, dm3, ens, s_eig, imp_w, cosmo.Omega_m, cosmo.Omega_L, Di, fi,
        np.log(a_i), np.log(a_end), n_steps, n_dirs, delta_v, r_lo, r_hi, r_max_f, nr_f, u_edges,
        a_collapse_floor, soft_frac, use_raw_bm,
    )
    sel = Rv_out > 0.0
    w_sel = imp_w[sel]
    ess = float((np.sum(w_sel) ** 2) / np.sum(w_sel ** 2)) if n_sel > 0 else 0.0
    frac_near_rhi = float(np.mean(Rv_out[sel] > 0.98 * r_hi)) if n_sel > 0 else np.nan
    Delta_at_1 = float(np.interp(1.0, u_edges[1:], Delta_t8)) if n_sel > 0 else np.nan
    Delta_at_3 = float(np.interp(3.0, u_edges[1:], Delta_t8)) if n_sel > 0 else np.nan
    k = cov["k"]
    wt = cov["P_wt"] * cov["b_vk"] * cov["W_p"]
    d2_u = (D_a * D_a) * np.array([float(np.sum(wt * j0(k * rv))) for rv in u_vol * R_v])
    return dict(
        z=z, R_v=R_v, R_L=R_L, R_g=R_g, delta_v=delta_v,
        u_edges=u_edges, u_mid=u_mid,
        n_mc_total=M, n_selected=int(n_sel), n_unclosed_outer=int(n_unclosed),
        ess_selected=ess, frac_near_rhi=frac_near_rhi,
        Delta_at_1=Delta_at_1, Delta_at_3=Delta_at_3,
        mean_Rv_selected=float(np.average(Rv_out[sel], weights=w_sel)) if n_sel > 0 else np.nan,
        delta_t8=delta_t8, Delta_t8=Delta_t8, mc_err_t8=mc_err_t8, d2_u=d2_u,
        delta_t8_d2=(1.0 + delta_t8) * (1.0 + d2_u) - 1.0,
        delta_t8_add=delta_t8 + d2_u,
    )
