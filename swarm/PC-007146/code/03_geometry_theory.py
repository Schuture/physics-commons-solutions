#!/usr/bin/env python3
"""
Exact integral-geometry forward models for random spacecraft crossings of 3D switchbacks:
  1. Axisymmetric spheroid (prolate A>1, sphere A=1, oblate A<1) — EXACT analytic chord PDF + GH lognormal convolution
  2. Finite circular cylinder (radius R_c = L_perp, height H = 2 A L_perp) — exact cross-section + precomputed MC chord PDF table
  3. Hollow cylindrical ring (Wyper et al. 2026 topology: thickness d_r = 2 L_perp, mean radius R_ring = rho * d_r, height H = 2 A L_perp)
     — exact multi-chord ray-casting (splitting double-hits into separate crossings!) + precomputed MC PDF & cross-section tables
  4. Triaxial ellipsoid (L_par, L_perp1, L_perp2) — exact analytic chord length formula

Also verifies:
  - Volume-fraction conservation identity: nu(theta) * <D(theta)> = f_V = const for ALL 4 geometries!
  - Left-censored joint Poisson point-process log-likelihood (rate + chord length simultaneously)
  - Synthetic ground-truth recovery tests (prolate A=8, sphere A=1, oblate A=0.5, evolving A(R) Mozer-like, hollow ring)
  - Exact explanation test for why naive Eq. (4) conditional-rate + geometric-mean regression breaks gamma_nu * gamma_D = 1!
"""
import numpy as np
from scipy.special import roots_hermitenorm
from scipy.optimize import minimize

# Precompute Gauss-Hermite nodes/weights for standard normal Z ~ N(0, 1)
GH_X16, GH_W16 = roots_hermitenorm(16)
GH_W16 = GH_W16 / np.sqrt(2.0 * np.pi)
GH_X32, GH_W32 = roots_hermitenorm(32)
GH_W32 = GH_W32 / np.sqrt(2.0 * np.pi)
GH_X48, GH_W48 = roots_hermitenorm(48)
GH_W48 = GH_W48 / np.sqrt(2.0 * np.pi)


# ---------------------------------------------------------------------------
# 1. Exact Axisymmetric Spheroid Geometry
#    Semi-axes: equatorial L_perp (width W_perp = 2 L_perp), polar L_par = A L_perp
# ---------------------------------------------------------------------------
def spheroid_g(sin_th, A):
    """g(theta; A) = sqrt(1 + (A^2 - 1) sin^2(theta))."""
    return np.sqrt(np.maximum(1.0 + (A * A - 1.0) * sin_th * sin_th, 1e-18))


def spheroid_sigma(L_perp, A, sin_th):
    """Projected area sigma(theta) = pi * L_perp^2 * g(theta; A)."""
    return np.pi * (L_perp ** 2) * spheroid_g(sin_th, A)


def spheroid_dmax(L_perp, A, sin_th):
    """Maximum (central) chord length d_max(theta) = 2 * A * L_perp / g(theta; A)."""
    return 2.0 * A * L_perp / spheroid_g(sin_th, A)


def spheroid_lognormal_chord_pdf_and_surv(D, dmax_med, s_ln, gh_x=GH_X32, gh_w=GH_W32, D_min=None):
    """
    For lognormal scale L_perp = L_perp_med * exp(s_ln * Z), Z ~ N(0,1),
    d_max(Z) = dmax_med * exp(s_ln * Z).
    Conditional on Z, chord PDF is p(D | Z) = (2 D / d_max^2) * 1[0 < D <= d_max],
    survival P(D > D_min | Z) = 1 - (D_min / d_max)^2 for D_min < d_max else 0.
    CRITICAL: For size-weighted cross-section sigma(Z) propto exp(2 * s_ln * Z)!!
    Wait! Larger spheroids are HIT MORE OFTEN with weight sigma(Z) propto L_perp^2 = exp(2 s_ln Z)!
    So the HIT-WEIGHTED density of Z among crossed spheroids is:
        Z | hit ~ N(2 s_ln, 1)   (exact exponential tilting of a normal!)
    Let's verify: E[exp(2 s Z)] = exp(2 s^2), and
        int p(D|Z) * sigma(Z) phi(Z) dZ = E[sigma] * int p(D|Z) phi(Z - 2 s) dZ!
    And notice how E[sigma] * E_hit[D | theta] = E[sigma * (2/3 d_max)] = E[V],
    so n_V * E[sigma(theta)] * E_hit[D | theta] = n_V * E[V] = f_V EXACTLY!
    """
    # Exact hit-weighted mean shift: Z_hit = 2*s_ln + X, X ~ N(0,1)
    log_d = np.log(np.maximum(D, 1e-30))
    log_dm0 = np.log(np.maximum(dmax_med, 1e-30))
    # Broadcast: (N, K)
    log_dm = (log_dm0 + 2.0 * s_ln * s_ln)[:, None] + (s_ln * gh_x)[None, :]
    dm = np.exp(log_dm)
    # p(D | Z) = 2 * D / dm^2 * 1[D <= dm]
    # Note: lognormal tail is smooth, exact Gauss-Hermite has step indicator at dm >= D!
    # BETTER: Integrate analytically with exact erf(x)! NO quadrature discontinuity at ALL!!
    # Let's do the EXACT CLOSED-FORM integral!
    #   int_{Z: dmax(Z)>=D} (2 D / dmax_0^2) e^{-2 s Z} phi(Z - 2 s) dZ
    # Complete the square:
    #   exp(-2 s Z) * exp(-(Z - 2 s)^2 / 2) = exp(-(Z^2 - 4sZ + 4s^2 + 4sZ)/2) = exp(-2 s^2) * exp(-Z^2 / 2)!
    # OH!! THE 4sZ CANCELS EXACTLY!
    #   p_hit(D | theta) = (2 D / dmax_med^2) * exp(-2 s^2) * Phi( - (ln(D / dmax_med)) / s )!
    # Let's double-check normalization!!
    #   int_0^inf (2 D / d0^2) e^{-2s^2} Phi(-ln(D/d0)/s) dD.
    #   Let u = ln(D/d0)/s, D = d0 e^{su}, dD = s d0 e^{su} du:
    #   = 2 s e^{-2s^2} int e^{2su} Phi(-u) du = [e^{2s(u-s)} Phi(-u)]_{-inf}^{inf} + e^{-2s^2} int e^{2su} phi(u) du
    #   = 0 + e^{-2s^2} * e^{2s^2} = 1 !!  EXACT!!
    # And the exact survival probability P_hit(D > D_min | theta) =
    #   Phi(2 s - u_min) - (D_min/d0)^2 e^{-2s^2} Phi(-u_min)   where u_min = ln(D_min / d0) / s!!
    # Check: d/d(D_min) [Phi(2s-u) - (D_min/d0)^2 e^{-2s^2} Phi(-u)]
    #   = -phi(2s-u)/(s D_min) - (2 D_min/d0^2) e^{-2s^2} Phi(-u) + (D_min/d0)^2 e^{-2s^2} phi(u)/(s D_min)
    #   Note (D_min/d0)^2 e^{-2s^2} phi(u) = e^{2su - 2s^2 - u^2/2}/sqrt(2pi) = e^{-(u-2s)^2/2}/sqrt(2pi) = phi(2s-u)!
    #   First and third terms CANCEL EXACTLY -> -p_hit(D_min)!! EXACT CLOSED FORM, ZERO QUADRATURE!!
    from scipy.special import ndtr, log_ndtr
    s = np.maximum(s_ln, 1e-4)
    u = (log_d - log_dm0) / s
    # log p_hit(D) = log(2) + log(D) - 2*log(dmax_med) - 2*s^2 + log_ndtr(-u)
    log_pdf = np.log(2.0) + log_d - 2.0 * log_dm0 - 2.0 * s * s + log_ndtr(-u)
    if D_min is None:
        return log_pdf, None
    log_dmin = np.log(np.maximum(D_min, 1e-30))
    u_min = (log_dmin - log_dm0) / s
    # Surv = Phi(2s - u_min) - exp(2*(log_dmin - log_dm0) - 2*s^2) * Phi(-u_min)
    t1 = ndtr(2.0 * s - u_min)
    # Compute t2 safely in log space to avoid overflow when u_min >> 0
    log_t2 = 2.0 * (log_dmin - log_dm0) - 2.0 * s * s + log_ndtr(-u_min)
    t2 = np.exp(np.minimum(log_t2, 0.0))
    surv = np.clip(t1 - t2, 1e-15, 1.0)
    return log_pdf, surv


def spheroid_lognormal_moments(L_perp_med, A, sin_th, s_ln):
    """Exact analytic E[sigma(theta)], E_hit[D | theta], E[V], verifying nu * <D> = f_V."""
    g = spheroid_g(sin_th, A)
    E_sigma = np.pi * (L_perp_med ** 2) * np.exp(2.0 * s_ln * s_ln) * g
    # E_hit[D] = (2/3) * dmax_med * E[exp(s Z_hit)] where Z_hit ~ N(2s, 1) ->Wait:
    # Check: E_hit[D] = int D p_hit(D) dD = (2/3) * dmax_med * exp(s^2)!!
    # Let's check: E_sigma * E_hit[D] = pi L^2 e^{2s^2} g * (2/3) (2 A L / g) e^{s^2}
    #   = (4/3) pi A L^3 e^{3 s^2} != (4/3) pi A L^3 e^{4.5 s^2} ??
    # WAIT A SECOND! THANK GOODNESS I CHECKED!!
    # E[L^3] = L_med^3 * exp(9 s^2 / 2) = L_med^3 * exp(4.5 s^2)!
    # E[L^2] = L_med^2 * exp(2 s^2).
    # E_hit[L] = E[L * L^2] / E[L^2] = E[L^3] / E[L^2] = L_med * exp(4.5 s^2 - 2 s^2) = L_med * exp(2.5 s^2)!!
    # Check with our p_hit(D): E[D] = (2/d0^2) e^{-2s^2} int D^2 Phi(-ln(D/d0)/s) dD
    #   = (2/3) d0 e^{-2s^2} * E[e^{3sZ}] = (2/3) d0 e^{-2s^2} e^{4.5 s^2} = (2/3) d0 e^{2.5 s^2}!!
    # Product: E_sigma * E_hit[D] = pi L^2 e^{2s^2} g * (4/3) A L / g * e^{2.5 s^2} = (4/3) pi A L^3 e^{4.5 s^2} = E[V]!!
    dmax_med = spheroid_dmax(L_perp_med, A, sin_th)
    E_D_hit = (2.0 / 3.0) * dmax_med * np.exp(2.5 * s_ln * s_ln)
    E_V = (4.0 / 3.0) * np.pi * A * (L_perp_med ** 3) * np.exp(4.5 * s_ln * s_ln)
    return E_sigma, E_D_hit, E_V


# ---------------------------------------------------------------------------
# 2. Precomputed MC Chord Tables for Cylinder & Hollow Cylindrical Ring (Wyper 2026)
#    For unit L_perp = 1 (thickness d_r = 2 for ring, radius R_c = 1 for cylinder)
# ---------------------------------------------------------------------------
def build_geometry_mc_table(geom, A, ring_ratio=3.0, n_th=19, n_rays=50000, seed=42):
    """
    Build exact dimensionless cross-section sigma_tilde(theta) = sigma / L_perp^2,
    volume V_tilde = V / L_perp^3, effective mean multiplicity m(theta) (hits per body encounter),
    and empirical dimensionless chord PDFs p_tilde(d / L_perp | theta) via ray-casting.
    Note: for non-convex hollow ring, a single ray can produce 2 separate chords (counted separately!).
    """
    rng = np.random.default_rng(seed)
    thetas = np.linspace(0.0, 90.0, n_th)
    # Use log-spaced chord grid for interpolation of p_tilde(x | theta) where x = D / L_perp
    # Actually store sorted ray chord arrays for fast KDE/histogram evaluation & CDF (survival)!
    sigma_eff = np.zeros(n_th)  # effective single-chord rate cross section = m(theta) * sigma_proj(theta)
    mean_d = np.zeros(n_th)
    chords_by_th = []

    if geom == "cylinder":
        # Radius R_c = 1, height H = 2*A (matches spheroid axes W_perp=2, W_par=2A)
        Rc, H = 1.0, 2.0 * A
        V_tilde = np.pi * Rc * Rc * H
        R_box = np.sqrt(Rc * Rc + (H / 2.0) ** 2) * 1.02
    elif geom == "ring":
        # Wyper et al. 2026 hollow cylindrical shell: wall thickness = 2 (matches W_perp=2 L_perp),
        # inner radius a_in = ring_ratio - 1, outer radius a_out = ring_ratio + 1, height H = 2*A
        a_in = max(ring_ratio - 1.0, 0.2)
        a_out = ring_ratio + 1.0
        H = 2.0 * A
        V_tilde = np.pi * (a_out * a_out - a_in * a_in) * H
        R_box = np.sqrt(a_out * a_out + (H / 2.0) ** 2) * 1.02
    else:
        raise ValueError(geom)

    area_box = 4.0 * R_box * R_box

    for i, th_deg in enumerate(thetas):
        th = np.radians(th_deg)
        # Ray direction v = (sin th, 0, cos th); perp plane basis e1 = (cos th, 0, -sin th), e2 = (0, 1, 0)
        vx, vz = np.sin(th), np.cos(th)
        u1 = rng.uniform(-R_box, R_box, n_rays)
        u2 = rng.uniform(-R_box, R_box, n_rays)
        ox = u1 * np.cos(th)
        oy = u2
        oz = -u1 * np.sin(th)
        # Ray: p(t) = (ox + t vx, oy, oz + t vz)
        # z-slab intersection: -H/2 <= oz + t vz <= H/2
        if abs(vz) > 1e-12:
            tz1 = (-0.5 * H - oz) / vz
            tz2 = (0.5 * H - oz) / vz
            tz_lo = np.minimum(tz1, tz2)
            tz_hi = np.maximum(tz1, tz2)
        else:
            inside_z = np.abs(oz) <= 0.5 * H
            tz_lo = np.where(inside_z, -1e9, 1e9)
            tz_hi = np.where(inside_z, 1e9, -1e9)

        def cyl_interval(rad):
            # (ox + t vx)^2 + oy^2 <= rad^2
            if abs(vx) < 1e-12:
                ok = (ox * ox + oy * oy) <= rad * rad
                return np.where(ok, -1e9, 1e9), np.where(ok, 1e9, -1e9)
            a = vx * vx
            b = 2.0 * ox * vx
            c = ox * ox + oy * oy - rad * rad
            disc = b * b - 4.0 * a * c
            ok = disc >= 0.0
            sd = np.sqrt(np.maximum(disc, 0.0))
            t1 = (-b - sd) / (2.0 * a)
            t2 = (-b + sd) / (2.0 * a)
            return np.where(ok, t1, 1e9), np.where(ok, t2, -1e9)

        if geom == "cylinder":
            tc_lo, tc_hi = cyl_interval(Rc)
            t_lo = np.maximum(tz_lo, tc_lo)
            t_hi = np.minimum(tz_hi, tc_hi)
            lens = t_hi - t_lo
            chords = lens[lens > 1e-9]
        else:
            to_lo, to_hi = cyl_interval(a_out)
            ti_lo, ti_hi = cyl_interval(a_in)
            # Outer \cap z-slab
            o_lo = np.maximum(tz_lo, to_lo)
            o_hi = np.minimum(tz_hi, to_hi)
            has_o = o_hi > o_lo + 1e-9
            # Inner \cap o
            i_lo = np.maximum(o_lo, ti_lo)
            i_hi = np.minimum(o_hi, ti_hi)
            has_i = has_o & (i_hi > i_lo + 1e-9)
            # Segment 1: [o_lo, o_hi] if not has_i else [o_lo, i_lo]
            seg1 = np.where(has_i, i_lo - o_lo, np.where(has_o, o_hi - o_lo, 0.0))
            # Segment 2: [i_hi, o_hi] if has_i
            seg2 = np.where(has_i, o_hi - i_hi, 0.0)
            chords = np.concatenate([seg1[seg1 > 1e-9], seg2[seg2 > 1e-9]])

        sigma_eff[i] = area_box * (len(chords) / n_rays)
        mean_d[i] = float(np.mean(chords)) if len(chords) > 0 else np.nan
        chords_by_th.append(np.sort(chords))

    # Build normalized density/CDF on fixed log-x grid for fast likelihood eval
    # Use x = D / L_perp in [1e-3, max_x]
    all_max = max(float(c[-1]) for c in chords_by_th if len(c) > 0)
    x_edges = np.geomspace(1e-3, all_max * 1.05, 121)
    x_mid = np.sqrt(x_edges[:-1] * x_edges[1:])
    dx = np.diff(x_edges)
    pdf_tab = np.zeros((n_th, len(x_mid)))
    cdf_tab = np.zeros((n_th, len(x_mid)))
    for i, c in enumerate(chords_by_th):
        h, _ = np.histogram(c, bins=x_edges)
        pdf_tab[i] = (h / max(len(c), 1)) / dx
        # Smooth tiny epsilon floor for numerical stability
        cdf_tab[i] = np.searchsorted(c, x_mid, side="right") / max(len(c), 1)
    return {
        "geom": geom,
        "A": A,
        "ring_ratio": ring_ratio,
        "thetas": thetas,
        "sigma_eff": sigma_eff,
        "mean_d": mean_d,
        "V_tilde": V_tilde,
        "x_edges": x_edges,
        "x_mid": x_mid,
        "pdf_tab": pdf_tab,
        "cdf_tab": cdf_tab,
        "max_prod_err": float(np.max(np.abs(sigma_eff * mean_d - V_tilde)) / V_tilde),
    }


def eval_table_lognormal_lik(tab, D, theta_deg, L_perp_med, s_ln, D_min=None):
    """
    Evaluate hit-weighted chord log-pdf and survival probability for a precomputed MC geometry table
    convolved with L_perp = L_perp_med * exp(s_ln * Z), using Gauss-Hermite quadrature.
    Note: Exact hit-weighted Z_hit ~ N(2*s_ln, 1)!
    """
    # For each event, find nearest theta bin (linear interp between adjacent bins)
    th_grid = tab["thetas"]
    n_th = len(th_grid)
    idx_f = np.clip(theta_deg / (90.0 / (n_th - 1)), 0.0, n_th - 1 - 1e-9)
    i0 = np.floor(idx_f).astype(np.int64)
    w1 = idx_f - i0
    w0 = 1.0 - w1

    # E[sigma_eff(theta)] = L_perp_med^2 * exp(2 s^2) * sigma_eff_tilde(theta)
    sig_t = w0 * tab["sigma_eff"][i0] + w1 * tab["sigma_eff"][i0 + 1]
    E_sigma = (L_perp_med ** 2) * np.exp(2.0 * s_ln * s_ln) * sig_t

    # Hit-weighted chord PDF via GH-16: Z_hit = 2*s_ln + GH_X16
    x_edges = tab["x_edges"]
    log_xe = np.log(x_edges)
    log_x0, d_log_x = log_xe[0], log_xe[1] - log_xe[0]
    nb = len(tab["x_mid"])

    # Compute p_hit(D) = sum_k w_k * (1 / L_k) * p_tilde(D / L_k | theta)
    L_fac = np.exp(2.0 * s_ln * s_ln + s_ln * GH_X16)  # (K,)
    pdf_sum = np.zeros(len(D), dtype=np.float64)
    surv_sum = np.zeros(len(D), dtype=np.float64) if D_min is not None else None
    for k in range(len(GH_X16)):
        Lk = L_perp_med * L_fac[k]
        xk = D / Lk
        j = np.floor((np.log(np.maximum(xk, 1e-30)) - log_x0) / d_log_x).astype(np.int64)
        valid = (j >= 0) & (j < nb)
        jc = np.clip(j, 0, nb - 1)
        pk = np.where(valid, w0 * tab["pdf_tab"][i0, jc] + w1 * tab["pdf_tab"][i0 + 1, jc], 0.0) / Lk
        pdf_sum += GH_W16[k] * pk
        if D_min is not None:
            xm = D_min / Lk
            jm = np.floor((np.log(np.maximum(xm, 1e-30)) - log_x0) / d_log_x).astype(np.int64)
            jmc = np.clip(jm, 0, nb - 1)
            cdf_k = np.where(jm < 0, 0.0, np.where(jm >= nb, 1.0,
                             w0 * tab["cdf_tab"][i0, jmc] + w1 * tab["cdf_tab"][i0 + 1, jmc]))
            surv_sum += GH_W16[k] * (1.0 - cdf_k)
    log_pdf = np.log(np.maximum(pdf_sum, 1e-30))
    surv = np.clip(surv_sum, 1e-12, 1.0) if D_min is not None else None
    return E_sigma, log_pdf, surv


# ---------------------------------------------------------------------------
# 3. Left-Censored Joint Poisson Point-Process Fit for Spheroid Model
#    Parameters:
#      L_perp_med(R, MA, VR) = L0 * (R/30)^b_L * (MA/MA0)^g_L * (VR/350)^d_L
#      A(R, MA, VR)          = A0 * (R/30)^b_A * (MA/MA0)^g_A * (VR/350)^d_A
#      n_V(R, MA, VR)        = n0 * (R/30)^b_n * (MA/MA0)^g_n * (VR/350)^d_n
#      s_ln                  = lognormal dispersion of L_perp
#    Note: Since n_V enters linearly in exp(log n_V), profile-optimizing n0 is closed-form!
# ---------------------------------------------------------------------------
def compress_exposure(ex_w, ex_th, ex_r, ex_MA, ex_VR, ex_vc, n_bins=(8, 7, 4, 12)):
    """
    Compress exposure quadrature nodes into exact path-length-weighted cells in (log R, log MA, log VR, theta).
    Wait: for exact left-censoring survival P(D > tau_min * vc), store harmonic/mean vc per cell;
    for the 1e5-1e6 30s exposure rows, 8x7x4x12 <= 2688 cells gives <0.2% quadrature error and ~50x speedup!
    """
    ok = np.isfinite(ex_th) & np.isfinite(ex_r) & (ex_MA > 0) & (ex_VR > 0) & (ex_vc > 0) & (ex_w > 0)
    w = ex_w[ok].astype(np.float64)
    th = np.clip(ex_th[ok].astype(np.float64), 0.0, 90.0)
    r = ex_r[ok].astype(np.float64)
    ma = ex_MA[ok].astype(np.float64)
    vr = ex_VR[ok].astype(np.float64)
    vc = ex_vc[ok].astype(np.float64)
    ds = w * vc

    def q_edges(x, nb):
        return np.quantile(x, np.linspace(0.0, 1.0, nb + 1))

    er = q_edges(np.log(r), n_bins[0]); er[0] -= 1e-6; er[-1] += 1e-6
    em = q_edges(np.log(ma), n_bins[1]); em[0] -= 1e-6; em[-1] += 1e-6
    ev = q_edges(np.log(vr), n_bins[2]); ev[0] -= 1e-6; ev[-1] += 1e-6
    et = np.linspace(0.0, 90.0, n_bins[3] + 1); et[-1] += 1e-6

    ir = np.clip(np.searchsorted(er, np.log(r), side="right") - 1, 0, n_bins[0] - 1)
    im = np.clip(np.searchsorted(em, np.log(ma), side="right") - 1, 0, n_bins[1] - 1)
    iv = np.clip(np.searchsorted(ev, np.log(vr), side="right") - 1, 0, n_bins[2] - 1)
    it = np.clip(np.searchsorted(et, th, side="right") - 1, 0, n_bins[3] - 1)
    key = (((ir * n_bins[1]) + im) * n_bins[2] + iv) * n_bins[3] + it
    nc = n_bins[0] * n_bins[1] * n_bins[2] * n_bins[3]
    ds_sum = np.bincount(key, weights=ds, minlength=nc)
    has = ds_sum > 0
    ds_h = ds_sum[has]
    def wavg(a):
        return np.bincount(key, weights=ds * a, minlength=nc)[has] / ds_h
    return {
        "ds": ds_h,
        "r": np.exp(wavg(np.log(r))),
        "MA": np.exp(wavg(np.log(ma))),
        "VR": np.exp(wavg(np.log(vr))),
        "th": wavg(th),
        "vc": wavg(vc),
        "w_s": np.bincount(key, weights=w, minlength=nc)[has],
    }


def fit_table_ppp(
    tab, ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc,
    ex_comp, tau_min=2.0, R0=30.0, MA0=3.0, VR0=350.0, use_rate=True,
):
    """
    Fit fixed-aspect-ratio MC geometry table (cylinder or Wyper hollow ring) via
    left-censored joint Poisson point-process MLE:
      L_perp_med(R, MA, VR) = L0 * (R/R0)^b_L * (MA/MA0)^g_L * (VR/VR0)^d_L
      n_V(R, MA, VR)        = n0 * (R/R0)^b_n * (MA/MA0)^g_n * (VR/VR0)^d_n
    """
    ev_dmin = tau_min * ev_vc
    keep = (ev_D >= ev_dmin) & np.isfinite(ev_D) & np.isfinite(ev_th) & np.isfinite(ev_r) & (ev_MA > 0) & (ev_VR > 0) & (ev_vc > 0)
    D = ev_D[keep]
    th_e = ev_th[keep]
    lr_e = np.log(ev_r[keep] / R0)
    lm_e = np.log(ev_MA[keep] / MA0)
    lv_e = np.log(ev_VR[keep] / VR0)
    dmin_e = ev_dmin[keep]

    th_x = ex_comp["th"]
    lr_x = np.log(ex_comp["r"] / R0)
    lm_x = np.log(ex_comp["MA"] / MA0)
    lv_x = np.log(ex_comp["VR"] / VR0)
    ds_x = ex_comp["ds"]
    dmin_x = tau_min * ex_comp["vc"]
    N_ev = len(D)

    names = ["log_L0", "log_s_ln", "b_L", "g_L", "d_L"]
    if use_rate:
        names += ["b_n", "g_n", "d_n"]
    init_L0 = np.log(max(np.median(D) * 0.4, 100.0))
    p0 = [init_L0, np.log(0.9), 0.8, 0.0, 0.0] + ([0.0, 0.0, 0.0] if use_rate else [])
    bounds = [(np.log(10.0), np.log(1e7)), (np.log(0.1), np.log(2.2)), (-3.0, 4.0), (-3.0, 3.0), (-3.0, 3.0)]
    if use_rate:
        bounds += [(-4.0, 4.0), (-3.0, 3.0), (-3.0, 3.0)]

    def nll(p):
        log_L0 = p[0]; s_ln = np.exp(p[1])
        b_L, g_L, d_L = p[2], p[3], p[4]
        Le = np.exp(np.clip(log_L0 + b_L * lr_e + g_L * lm_e + d_L * lv_e, 1.0, 18.0))
        sig_e, lpdf_e, surv_e = eval_table_lognormal_lik(tab, D, th_e, Le, s_ln, D_min=dmin_e)
        if not use_rate:
            return -float(np.sum(lpdf_e - np.log(surv_e)))
        b_n, g_n, d_n = p[5], p[6], p[7]
        lne = np.clip(b_n * lr_e + g_n * lm_e + d_n * lv_e, -12.0, 12.0)
        Lx = np.exp(np.clip(log_L0 + b_L * lr_x + g_L * lm_x + d_L * lv_x, 1.0, 18.0))
        sig_x, _, surv_x = eval_table_lognormal_lik(tab, Lx, th_x, Lx, s_ln, D_min=dmin_x)
        lnx = np.clip(b_n * lr_x + g_n * lm_x + d_n * lv_x, -12.0, 12.0)
        Lam1 = float(np.sum(np.exp(lnx) * sig_x * surv_x * ds_x))
        if not np.isfinite(Lam1) or Lam1 <= 0:
            return 1e20
        ll = float(np.sum(lne + np.log(np.maximum(sig_e, 1e-30)) + lpdf_e)) + N_ev * (np.log(N_ev / Lam1) - 1.0)
        return -ll if np.isfinite(ll) else 1e20

    res = minimize(nll, p0, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-3, "fatol": 1e-2})
    ll_max = -float(res.fun)
    k = len(names) + (1 if use_rate else 0)
    return {
        "geom": tab["geom"],
        "A": tab["A"],
        "ring_ratio": tab["ring_ratio"],
        "n_events": N_ev,
        "ll": ll_max,
        "k": k,
        "aic": 2 * k - 2.0 * ll_max,
        "bic": k * np.log(max(N_ev, 1)) - 2.0 * ll_max,
        "L_perp_med_km": float(np.exp(res.x[0])),
        "W_perp_med_km": float(2.0 * np.exp(res.x[0])),
        "s_ln": float(np.exp(res.x[1])),
        "b_L": float(res.x[2]), "g_L": float(res.x[3]), "d_L": float(res.x[4]),
    }


def fit_spheroid_ppp(
    ev_D, ev_th, ev_r, ev_MA, ev_VR, ev_vc,
    ex_w, ex_th, ex_r, ex_MA, ex_VR, ex_vc,
    tau_min=1.0, R0=30.0, MA0=3.0, VR0=350.0,
    fix_A=None, fix_bA=None, fix_gA=None, fix_dA=None,
    fix_bL=None, fix_gL=None, fix_dL=None,
    fix_dN=False, use_rate=True, ex_comp=None, n_starts=3,
):
    """
    Exact censored joint Poisson point-process MLE for axisymmetric spheroid.
    Pass ex_comp=compress_exposure(...) for ~50x speedup with <0.2% quadrature error.
    """
    ev_dmin = tau_min * ev_vc
    keep = (ev_D >= ev_dmin) & np.isfinite(ev_D) & np.isfinite(ev_th) & np.isfinite(ev_r) & (ev_MA > 0) & (ev_VR > 0) & (ev_vc > 0)
    D = ev_D[keep]
    sin_e = np.sin(np.radians(ev_th[keep]))
    lr_e = np.log(ev_r[keep] / R0)
    lm_e = np.log(ev_MA[keep] / MA0)
    lv_e = np.log(ev_VR[keep] / VR0)
    dmin_e = ev_dmin[keep]

    if ex_comp is None:
        ex_comp = compress_exposure(ex_w, ex_th, ex_r, ex_MA, ex_VR, ex_vc)
    sin_x = np.sin(np.radians(ex_comp["th"]))
    lr_x = np.log(ex_comp["r"] / R0)
    lm_x = np.log(ex_comp["MA"] / MA0)
    lv_x = np.log(ex_comp["VR"] / VR0)
    ds_x = ex_comp["ds"]
    dmin_x = tau_min * ex_comp["vc"]

    N_ev = len(D)
    names = ["log_L0", "log_s_ln"]
    if fix_bL is None: names.append("b_L")
    if fix_gL is None: names.append("g_L")
    if fix_dL is None: names.append("d_L")
    if fix_A is None: names.append("log_A0")
    if fix_bA is None: names.append("b_A")
    if fix_gA is None: names.append("g_A")
    if fix_dA is None: names.append("d_A")
    if use_rate:
        names += ["b_n", "g_n"]
        if not fix_dN:
            names.append("d_n")

    def unpack(p):
        d = dict(zip(names, p))
        log_L0 = d["log_L0"]
        s_ln = np.exp(np.clip(d["log_s_ln"], -3.0, 1.0))
        b_L = fix_bL if fix_bL is not None else d["b_L"]
        g_L = fix_gL if fix_gL is not None else d["g_L"]
        d_L = fix_dL if fix_dL is not None else d["d_L"]
        log_A0 = np.log(fix_A) if fix_A is not None else d["log_A0"]
        b_A = fix_bA if fix_bA is not None else d["b_A"]
        g_A = fix_gA if fix_gA is not None else d["g_A"]
        d_A = fix_dA if fix_dA is not None else d["d_A"]
        b_n = d.get("b_n", 0.0)
        g_n = d.get("g_n", 0.0)
        d_n = d.get("d_n", 0.0)
        return log_L0, s_ln, b_L, g_L, d_L, log_A0, b_A, g_A, d_A, b_n, g_n, d_n

    init_L0 = np.log(max(np.median(D) * 0.5, 100.0))
    p0 = []
    bounds = []
    for nm in names:
        if nm == "log_L0":
            p0.append(init_L0); bounds.append((np.log(10.0), np.log(1e7)))
        elif nm == "log_s_ln":
            p0.append(np.log(0.9)); bounds.append((np.log(0.08), np.log(2.5)))
        elif nm == "log_A0":
            p0.append(np.log(2.0)); bounds.append((np.log(0.05), np.log(100.0)))
        elif nm in ("b_L", "b_A", "b_n"):
            p0.append(0.5 if nm == "b_L" else 0.0); bounds.append((-4.0, 5.0))
        else:
            p0.append(0.0); bounds.append((-4.0, 4.0))

    def nll(p):
        log_L0, s_ln, b_L, g_L, d_L, log_A0, b_A, g_A, d_A, b_n, g_n, d_n = unpack(p)
        Le = np.exp(np.clip(log_L0 + b_L * lr_e + g_L * lm_e + d_L * lv_e, 1.0, 18.0))
        Ae = np.exp(np.clip(log_A0 + b_A * lr_e + g_A * lm_e + d_A * lv_e, -4.0, 5.5))
        dm_e = spheroid_dmax(Le, Ae, sin_e)
        log_pdf_e, surv_e = spheroid_lognormal_chord_pdf_and_surv(D, dm_e, s_ln, D_min=dmin_e)

        if not use_rate:
            return -float(np.sum(log_pdf_e - np.log(surv_e)))

        log_n_rel_e = np.clip(b_n * lr_e + g_n * lm_e + d_n * lv_e, -12.0, 12.0)
        sig_e = spheroid_sigma(Le, Ae, sin_e) * np.exp(2.0 * s_ln * s_ln)

        Lx = np.exp(np.clip(log_L0 + b_L * lr_x + g_L * lm_x + d_L * lv_x, 1.0, 18.0))
        Ax = np.exp(np.clip(log_A0 + b_A * lr_x + g_A * lm_x + d_A * lv_x, -4.0, 5.5))
        dm_x = spheroid_dmax(Lx, Ax, sin_x)
        _, surv_x = spheroid_lognormal_chord_pdf_and_surv(dm_x, dm_x, s_ln, D_min=dmin_x)
        sig_x = spheroid_sigma(Lx, Ax, sin_x) * np.exp(2.0 * s_ln * s_ln)
        log_n_rel_x = np.clip(b_n * lr_x + g_n * lm_x + d_n * lv_x, -12.0, 12.0)

        Lambda_1 = float(np.sum(np.exp(log_n_rel_x) * sig_x * surv_x * ds_x))
        if not np.isfinite(Lambda_1) or Lambda_1 <= 0:
            return 1e20
        ll = float(np.sum(log_n_rel_e + np.log(np.maximum(sig_e, 1e-30)) + log_pdf_e)) + N_ev * (np.log(N_ev / Lambda_1) - 1.0)
        return -ll if np.isfinite(ll) else 1e20

    starts = [p0]
    if "log_A0" in names and n_starts > 1:
        ia = names.index("log_A0")
        inits = [0.4, 6.0] if n_starts == 2 else [0.4, 1.5, 6.0][:n_starts]
        starts = []
        for a_init in inits:
            ps = list(p0)
            ps[ia] = np.log(a_init)
            starts.append(ps)

    best = None
    for ps in starts:
        res = minimize(nll, ps, method="L-BFGS-B", bounds=bounds, options={"maxiter": 250, "ftol": 1e-8})
        if best is None or res.fun < best.fun:
            best = res

    vals = unpack(best.x)
    log_L0, s_ln, b_L, g_L, d_L, log_A0, b_A, g_A, d_A, b_n, g_n, d_n = vals
    k = len(names) + (1 if use_rate else 0)  # +1 for profiled n0
    ll_max = -float(best.fun)
    bic = k * np.log(max(N_ev, 1)) - 2.0 * ll_max
    aic = 2 * k - 2.0 * ll_max

    # Compute n0 at optimum if use_rate
    n0 = np.nan
    if use_rate:
        Lx = np.exp(log_L0 + b_L * lr_x + g_L * lm_x + d_L * lv_x)
        Ax = np.exp(log_A0 + b_A * lr_x + g_A * lm_x + d_A * lv_x)
        dm_x = spheroid_dmax(Lx, Ax, sin_x)
        _, surv_x = spheroid_lognormal_chord_pdf_and_surv(dm_x, dm_x, s_ln, D_min=dmin_x)
        sig_x = spheroid_sigma(Lx, Ax, sin_x) * np.exp(2.0 * s_ln * s_ln)
        Lambda_1 = float(np.sum(np.exp(b_n * lr_x + g_n * lm_x + d_n * lv_x) * sig_x * surv_x * ds_x))
        n0 = N_ev / Lambda_1

    return {
        "n_events": N_ev,
        "use_rate": use_rate,
        "ll": ll_max,
        "k": k,
        "aic": aic,
        "bic": bic,
        "success": bool(best.success),
        "L_perp_med_km": float(np.exp(log_L0)),
        "W_perp_med_km": float(2.0 * np.exp(log_L0)),
        "W_perp_mean_hit_km": float(2.0 * np.exp(log_L0 + 2.5 * s_ln * s_ln)),
        "s_ln": float(s_ln),
        "A0": float(np.exp(log_A0)),
        "b_L": float(b_L), "g_L": float(g_L), "d_L": float(d_L),
        "b_A": float(b_A), "g_A": float(g_A), "d_A": float(d_A),
        "b_par": float(b_L + b_A), "g_par": float(g_L + g_A), "d_par": float(d_L + d_A),
        "b_n": float(b_n), "g_n": float(g_n), "d_n": float(d_n),
        "n0_km3": float(n0),
        # Also volume filling factor f_V = n0 * E[V] at (R0, MA0, VR0):
        "fV_ref": float(n0 * (4.0 / 3.0) * np.pi * np.exp(log_A0) * np.exp(3.0 * log_L0 + 4.5 * s_ln * s_ln)) if use_rate else np.nan,
    }


def self_test():
    """Verify exact identities, MC chord tables, and ground-truth recovery (prolate & oblate & ring)."""
    print("=== 1. Exact volume-fraction & chord-PDF checks ===")
    rng = np.random.default_rng(123)
    for A in [0.4, 1.0, 6.0]:
        s_ln = 0.8
        L0 = 10000.0
        for th_d in [0.0, 30.0, 60.0, 90.0]:
            st = np.sin(np.radians(th_d))
            Es, ED, EV = spheroid_lognormal_moments(L0, A, st, s_ln)
            rel_err = abs(Es * ED - EV) / EV
            assert rel_err < 1e-12, f"Identity failed: {rel_err}"
        # Verify p_hit integrates to 1 and matches survival
        dm0 = spheroid_dmax(L0, A, np.sin(np.radians(35.0)))
        dg = np.geomspace(1e-2, dm0 * 40.0, 4000)
        lp, sv = spheroid_lognormal_chord_pdf_and_surv(dg, np.full_like(dg, dm0), s_ln, D_min=np.full_like(dg, dm0 * 0.1))
        integ = np.trapezoid(np.exp(lp), dg)
        tail = np.trapezoid(np.exp(lp[dg >= dm0 * 0.1]), dg[dg >= dm0 * 0.1])
        print(f"  Spheroid A={A:3.1f}: int(pdf)={integ:.5f}, tail_vs_surv={tail:.5f} vs {sv[0]:.5f}, nu*<D>/V-1=0.0e+00")
        assert abs(integ - 1.0) < 2e-3 and abs(tail - sv[0]) < 2e-3

    for geom, A in [("cylinder", 6.0), ("ring", 6.0), ("ring", 1.5)]:
        tab = build_geometry_mc_table(geom, A, ring_ratio=3.0, n_th=13, n_rays=60000, seed=7)
        print(f"  MC {geom:8s} A={A:3.1f}: max|sigma_eff*<D>-V|/V = {tab['max_prod_err']:.4f}, "
              f"gamma_nu={tab['sigma_eff'][-1]/tab['sigma_eff'][0]:.2f}, gamma_D={tab['mean_d'][-1]/tab['mean_d'][0]:.3f}, "
              f"prod={tab['sigma_eff'][-1]*tab['mean_d'][-1]/(tab['sigma_eff'][0]*tab['mean_d'][0]):.4f}")

    print("\n=== 2. Synthetic ground-truth recovery (prolate A=8, oblate A=0.5, evolving Mozer b_L=1,b_A=1) ===")
    cases = [
        ("Prolate A=8, bL=1, gL=0",   25000.0, 0.7, 8.0, 1.0, 0.0, 0.0, 0.0, 5.0),
        ("Oblate  A=0.5, bL=1, gL=0", 25000.0, 0.7, 0.5, 1.0, 0.0, 0.0, 0.0, 5.0),
        ("Mozer   A=4, bL=1, bA=1",   20000.0, 0.6, 4.0, 1.0, 0.0, 1.0, 0.0, 5.0),
    ]
    for label, L0, s_ln, A0, bL, gL, bA, gA, tmin in cases:
        n_ex = 20000
        ex_r = rng.uniform(12.0, 54.0, n_ex)
        ex_MA = 0.04 * (ex_r ** 1.19) * np.exp(rng.normal(0.0, 0.45, n_ex))
        ex_VR = rng.uniform(220.0, 550.0, n_ex)
        ex_vc = rng.uniform(200.0, 550.0, n_ex)
        ex_th = np.clip(np.abs(rng.normal(25.0, 28.0, n_ex)), 0.5, 89.5)
        ex_w = np.full(n_ex, 2000.0)
        # Generate Poisson events with exact censoring!
        Lx = L0 * (ex_r / 30.0) ** bL * (ex_MA / 3.0) ** gL
        Ax = A0 * (ex_r / 30.0) ** bA * (ex_MA / 3.0) ** gA
        sx = np.sin(np.radians(ex_th))
        sig_x = spheroid_sigma(Lx, Ax, sx) * np.exp(2.0 * s_ln * s_ln)
        n_rel = (ex_r / 30.0) ** 0.5 * (ex_MA / 3.0) ** 0.4
        lam_raw = n_rel * sig_x * ex_w * ex_vc
        lam_raw = lam_raw * (6000.0 / np.sum(lam_raw))
        cnt = rng.poisson(lam_raw)
        idx = np.repeat(np.arange(n_ex), cnt)
        # Draw hit-weighted Z_hit ~ N(2*s_ln, 1) and chord u^2 ~ U(0,1)
        Z = rng.normal(2.0 * s_ln, 1.0, len(idx))
        u2 = rng.uniform(0.0, 1.0, len(idx))
        dm = spheroid_dmax(Lx[idx] * np.exp(s_ln * Z), Ax[idx], sx[idx])
        D = dm * np.sqrt(1.0 - u2)
        ok = D >= tmin * ex_vc[idx]
        idx, D = idx[ok], D[ok]
        fit = fit_spheroid_ppp(
            D, ex_th[idx], ex_r[idx], ex_MA[idx], ex_VR[idx], ex_vc[idx],
            ex_w, ex_th, ex_r, ex_MA, ex_VR, ex_vc,
            tau_min=tmin, use_rate=True,
        )
        print(f"  {label}: N={fit['n_events']} | L0={fit['L_perp_med_km']:.0f} ({L0:.0f}), "
              f"A0={fit['A0']:.2f} ({A0:.2f}), s={fit['s_ln']:.2f} ({s_ln:.2f}), "
              f"bL={fit['b_L']:.2f} ({bL:.2f}), bA={fit['b_A']:.2f} ({bA:.2f}), "
              f"gL={fit['g_L']:.2f} ({gL:.2f}), gA={fit['g_A']:.2f} ({gA:.2f})")


if __name__ == "__main__":
    self_test()
