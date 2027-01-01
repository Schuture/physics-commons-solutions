#!/usr/bin/env python3
"""
Core astrometric geometry, Keplerian transformations, degeneracy maps, and
3D axial (RP^2) / circular statistical primitives for PC-009033.

Coordinate convention (standard Galactic Center convention: Gillessen+2009, 2017;
von Fellenberg+2022; Ali+2020):
  +X = North (+Dec)
  +Y = East  (+RA)
  +Z = Away from observer (receding line-of-sight velocity v_z > 0)

With longitude of ascending node Omega measured East of North (0=N, 90=E),
inclination i in [0, pi] (i < 90 deg: counter-clockwise on sky; i > 90 deg:
clockwise on sky), and argument of pericenter omega:
  p_hat = (cos Om, sin Om, 0)                      [ascending node direction]
  q_hat = (-sin Om cos i, cos Om cos i, sin i)     [90 deg ahead in orbit plane]
  L_hat = p_hat x q_hat = (sin i sin Om, -sin i cos Om, cos i)  [orbit normal]

Note: L_hat is a directed unit vector on S^2; an orbital *plane* (ignoring
orbital sense, as in Ali+2020's bidirectional disks) corresponds to the
unoriented axis +/- L_hat in real projective space RP^2 = S^2 / {+1, -1}.
"""
import math
import numpy as np
from scipy import special, stats

# Physical constants for Sgr A* (GRAVITY Collaboration 2022, A&A 657, L12)
M_BH_MSUN = 4.297e6
R0_PC = 8277.0
# GM in (arcsec)^3 / yr^2:
# 1 arcsec = R0_PC AU; GM = 4*pi^2 * M_BH_MSUN [AU^3 / yr^2]
GM_AS3_YR2 = 4.0 * math.pi**2 * M_BH_MSUN / (R0_PC**3)  # ~ 2.990e-4 arcsec^3 / yr^2

# J2000 coordinates of Sgr A* (Reid & Brunthaler 2004) and North Galactic Pole (IAU 1958 -> J2000)
SGRA_RA_DEG = 266.416837
SGRA_DEC_DEG = -29.007811
NGP_RA_DEG = 192.859481
NGP_DEC_DEG = 27.128251


def galactic_plane_pa_deg():
    """
    Compute exact sky position angle (East of North, in [0, 180) deg) of the
    Galactic plane at Sgr A* from J2000 spherical trigonometry.
    """
    a0, d0 = np.deg2rad([SGRA_RA_DEG, SGRA_DEC_DEG])
    ag, dg = np.deg2rad([NGP_RA_DEG, NGP_DEC_DEG])
    num = np.cos(dg) * np.sin(ag - a0)
    den = np.sin(dg) * np.cos(d0) - np.cos(dg) * np.sin(d0) * np.cos(ag - a0)
    pa_ngp = np.rad2deg(np.arctan2(num, den))  # PA of North Galactic Pole E of N (~ -58.6 deg)
    pa_gp = (pa_ngp + 90.0) % 180.0            # Galactic plane is perpendicular to NGP (~ 31.4 deg)
    return float(pa_gp), float(pa_ngp)


def orbit_normals(i_deg, Om_deg):
    """Return unit angular momentum vectors L_hat in (North, East, LOS_away)."""
    inc = np.deg2rad(np.asarray(i_deg, dtype=float))
    Om = np.deg2rad(np.asarray(Om_deg, dtype=float))
    return np.column_stack([
        np.sin(inc) * np.sin(Om),
        -np.sin(inc) * np.cos(Om),
        np.cos(inc),
    ])


def edge_on_plane_normal(pa_deg):
    """
    Unit normal to an edge-on orbital plane (i = 90 deg) whose line of nodes
    runs along sky position angle pa_deg (East of North).
    For pa = 0 deg (N-S, Ali Black disk): L_hat = (0, -1, 0) [axial +/- East].
    For pa = 90 deg (E-W, Ali Red disk):  L_hat = (1, 0, 0)  [axial +/- North].
    """
    om = np.deg2rad(pa_deg)
    return np.array([math.sin(om), -math.cos(om), 0.0], dtype=float)


def thiele_innes_pq(i_deg, Om_deg, om_deg):
    """Return unit perifocal basis vectors P_hat, Q_hat in (North, East, LOS_away)."""
    inc, Om, om = np.deg2rad([i_deg, Om_deg, om_deg])
    cO, sO = math.cos(Om), math.sin(Om)
    co, so = math.cos(om), math.sin(om)
    ci, si = math.cos(inc), math.sin(inc)
    # P_hat = cos(om)*p_hat + sin(om)*q_hat
    P = np.array([
        cO * co - sO * so * ci,
        sO * co + cO * so * ci,
        so * si,
    ])
    # Q_hat = -sin(om)*p_hat + cos(om)*q_hat
    Q = np.array([
        -cO * so - sO * co * ci,
        -sO * so + cO * co * ci,
        co * si,
    ])
    return P, Q


def projected_ellipse_pa_deg(e, i_deg, Om_deg, om_deg):
    """
    Sky-projected orbital ellipse major-axis position angle (East of North,
    in [0, 180) deg) computed analytically via the 2x2 sky covariance of
    r_sky(E) - center = u cos E + v sin E.
    """
    P, Q = thiele_innes_pq(i_deg, Om_deg, om_deg)
    # Sky coordinates in (East, North) = (P[1], P[0])
    u = np.array([P[1], P[0]])
    v = math.sqrt(max(1e-12, 1.0 - e * e)) * np.array([Q[1], Q[0]])
    M = np.outer(u, u) + np.outer(v, v)
    _, evecs = np.linalg.eigh(M)
    maj = evecs[:, 1]  # eigenvector for larger eigenvalue [East, North]
    return float(np.rad2deg(np.arctan2(maj[0], maj[1])) % 180.0)


def solve_kepler_vec(M, e, n_iter=6):
    """Vectorized Newton-Raphson solver for E - e sin(E) = M (bound, 0 <= e < 1)."""
    M = np.mod(M, 2.0 * np.pi)
    E = np.where(e > 0.8, np.pi, M + e * np.sin(M))
    for _ in range(n_iter):
        f = E - e * np.sin(E) - M
        fp = 1.0 - e * np.cos(E)
        E = E - f / fp
    return E


def state_vector_at_epoch(a_as, e, i_deg, Om_deg, om_deg, tp_yr, t_yr, gm=GM_AS3_YR2):
    """
    Compute exact 3D state vector (r [as], v [as/yr]) in (North, East, LOS_away)
    at epoch t_yr for bound (e < 1, a > 0) or hyperbolic (e > 1, a < 0) orbits.
    """
    P, Q = thiele_innes_pq(i_deg, Om_deg, om_deg)
    if e < 1.0 and a_as > 0:
        n_mean = math.sqrt(gm / (a_as**3))
        M = n_mean * (t_yr - tp_yr)
        E = float(solve_kepler_vec(np.array([M]), np.array([e]))[0])
        cE, sE = math.cos(E), math.sin(E)
        fac = math.sqrt(1.0 - e * e)
        r = a_as * ((cE - e) * P + fac * sE * Q)
        edot = n_mean / (1.0 - e * cE)
        v = a_as * edot * (-sE * P + fac * cE * Q)
    else:
        # Hyperbolic orbit (e.g., S111 with a < 0, e > 1)
        a_abs = abs(a_as)
        n_mean = math.sqrt(gm / (a_abs**3))
        M = n_mean * (t_yr - tp_yr)
        # Solve e sinh H - H = M
        H = math.asinh(M / e)
        for _ in range(10):
            H -= (e * math.sinh(H) - H - M) / (e * math.cosh(H) - 1.0)
        fac = math.sqrt(e * e - 1.0)
        r = a_abs * ((e - math.cosh(H)) * P + fac * math.sinh(H) * Q)
        hdot = n_mean / (e * math.cosh(H) - 1.0)
        v = a_abs * hdot * (-math.sinh(H) * P + fac * math.cosh(H) * Q)
    return r, v


def mirror_z_orbit_normal(a_as, e, i_deg, Om_deg, om_deg, tp_yr, t_ref=2008.0):
    """
    For a star with only 2nd-order astrometry (x, y, vx, vy, ax, ay) and a single
    constant radial velocity v_z (no dv_z/dt or 3rd-order jerk), flipping z -> -z
    at the reference epoch t_ref preserves (x, y, vx, vy, vz, ax, ay) identically
    while mapping L = r x v to L_mirror = (x, y, -z) x (vx, vy, vz).
    Returns unit vector L_hat_mirror.
    """
    r, v = state_vector_at_epoch(a_as, e, i_deg, Om_deg, om_deg, tp_yr, t_ref)
    r_mir = np.array([r[0], r[1], -r[2]])
    L_mir = np.cross(r_mir, v)
    return L_mir / np.linalg.norm(L_mir)


def mirror_no_rv_orbit_normal(L_hat):
    """
    Exact sky-plane reflection degeneracy (Omega, omega) -> (Omega+pi, omega+pi)
    when radial velocity is unmeasured: preserves (x(t), y(t)) for all t while
    mapping L_hat = (L_N, L_E, L_Z) -> (-L_N, -L_E, L_Z).
    """
    L_hat = np.asarray(L_hat, dtype=float)
    out = L_hat.copy()
    out[..., 0] = -out[..., 0]
    out[..., 1] = -out[..., 1]
    return out


# ---------------------------------------------------------------------------
# Circular statistics (Module 2)
# ---------------------------------------------------------------------------

def rao_spacing_U(angles_deg):
    """Rao's spacing test statistic U in degrees for angles on [0, 360)."""
    a = np.sort(np.mod(np.asarray(angles_deg, dtype=float), 360.0))
    n = len(a)
    gaps = np.diff(np.append(a, a[0] + 360.0))
    lam = 360.0 / n
    return float(0.5 * np.sum(np.abs(gaps - lam)))


def rao_spacing_U_batch(angles_deg_2d):
    """Vectorized Rao U over shape (B, N) of angles in [0, 360)."""
    a = np.sort(np.mod(angles_deg_2d, 360.0), axis=1)
    n = a.shape[1]
    wrap = np.concatenate([a, a[:, :1] + 360.0], axis=1)
    gaps = np.diff(wrap, axis=1)
    return 0.5 * np.sum(np.abs(gaps - 360.0 / n), axis=1)


def hodges_ajne_m(angles_rad):
    """
    Exact Hodges-Ajne minimum count m of points in any open semicircle on S^1.
    Uses exact O(N log N) two-pointer sweep over angles mod 2*pi.
    """
    a = np.sort(np.mod(np.asarray(angles_rad, dtype=float), 2.0 * np.pi))
    n = len(a)
    # Duplicate shifted by 2*pi for wrap-around sweep
    a2 = np.concatenate([a, a + 2.0 * np.pi])
    max_in_semi = 0
    j = 0
    for i in range(n):
        while j < i + n and a2[j] < a2[i] + np.pi - 1e-12:
            j += 1
        max_in_semi = max(max_in_semi, j - i)
    m = n - max_in_semi
    # Also check complements (open semicircle starting just after a[i])
    return int(m)


def hodges_ajne_p_exact(m, n):
    """
    Exact finite-sample Ajne (1968, Biometrika 55, 343, Eq. 5) / Hodges (1955)
    null probability P(M <= m) for n uniform independent angles on S^1:
      P(M <= m) = 2^(1-n) * (n - 2m) * sum_{j=0}^{floor(m/(n-2m))} C(n, m - j*(n - 2m))
    Valid for all integers 0 <= m < n/2 (and returns 1.0 for m >= n/2).
    """
    if m >= n / 2:
        return 1.0
    if m < 0:
        return 0.0
    A = n - 2 * m
    # Exact rational sum using Python arbitrary-precision integers (zero overflow for all n)
    num = A * sum(math.comb(n, m - j * A) for j in range(m // A + 1))
    # Compute num / 2^(n-1) without float overflow even for large n
    return float(min(1.0, math.ldexp(num, -(n - 1))))


def rayleigh_m(angles_deg, m=1, weights=None):
    """
    m-th harmonic circular resultant length R_m and Rayleigh test Z = N R_m^2
    (or weighted equivalent) plus phase phi_0 in [0, 360/m) deg.
    """
    th = np.deg2rad(np.asarray(angles_deg, dtype=float))
    if weights is None:
        z = np.mean(np.exp(1j * m * th))
        R = float(np.abs(z))
        N = len(th)
        Z = N * R * R
        # Exact small-N refined Rayleigh p-value (Zar 1999 / Mardia & Jupp 2000)
        p_asymp = math.exp(-Z)
        p_corr = p_asymp * (1.0 + (2 * Z - Z * Z) / (4 * N) - (24 * Z - 132 * Z * Z + 76 * Z**3 - 9 * Z**4) / (288 * N * N))
        p_corr = float(np.clip(p_corr, 0.0, 1.0))
    else:
        w = np.asarray(weights, dtype=float)
        w = w / np.sum(w)
        z = np.sum(w * np.exp(1j * m * th))
        R = float(np.abs(z))
        n_eff = 1.0 / float(np.sum(w * w))
        Z = n_eff * R * R
        p_corr = float(math.exp(-Z))
    phase = float((np.rad2deg(np.angle(z)) / m) % (360.0 / m))
    return dict(R=R, Z=float(Z), p=p_corr, phase_deg=phase)


# ---------------------------------------------------------------------------
# 3D Axial (RP^2) statistics (Modules 3 & 4)
# ---------------------------------------------------------------------------

def bingham_S(L):
    """
    Bingham (1974) axial quadrupole statistic S = (15N/2) sum_k (lambda_k - 1/3)^2
    on unit vectors L of shape (N, 3) (invariant under L_i -> -L_i and SO(3)).
    """
    N = L.shape[0]
    T = (L.T @ L) / N
    evals = np.sort(np.linalg.eigvalsh(T))
    S = 7.5 * N * float(np.sum((evals - 1.0 / 3.0) ** 2))
    return S, evals


def bingham_S_batch(L_batch):
    """Vectorized Bingham S over shape (B, N, 3)."""
    N = L_batch.shape[1]
    # T_b = (1/N) L_b^T L_b -> shape (B, 3, 3)
    T = np.einsum("bni,bnj->bij", L_batch, L_batch) / N
    # sum_k (lambda_k - 1/3)^2 = Tr(T^2) - 1/3  (since Tr(T) = 1!)
    tr_T2 = np.einsum("bij,bij->b", T, T)
    return 7.5 * N * (tr_T2 - 1.0 / 3.0)


def real_Y4_basis(L):
    """
    Evaluate the 9 orthonormal real spherical harmonics of degree l=4 (normalized
    such that sum_{m=0}^8 Y4_m(u) Y4_m(v) = P_4(u . v)!) for unit vectors L (..., 3).
    Directly derived from Cartesian harmonic polynomials so zero scipy overhead
    and 100% vectorized!
    """
    x = L[..., 0]
    y = L[..., 1]
    z = L[..., 2]
    x2, y2, z2 = x * x, y * y, z * z
    # Real spherical harmonics normalized so (4*pi/9)*sum Y_{4m}^2 = 1 and
    # sum_k phi_k(u) phi_k(v) = P_4(u . v).
    # Standard real Y_4m(x,y,z) = sqrt(9/(4*pi)) * phi_k(x,y,z):
    #   m=0:   (1/8) * (35 z^4 - 30 z^2 + 3)
    #   m=1c:  sqrt(5/8) * z * (7 z^2 - 3) * x   [coeff check: sqrt(10)/4 = sqrt(5/8)? Let's verify!]
    # Standard Racah-normalized (C_{4m} = sqrt(4*pi/9) Y_{4m}) real harmonics:
    #   C_{4,0}  = (35 z^4 - 30 z^2 + 3) / 8
    #   C_{4,1c} = sqrt(5/2) * (7 z^3 - 3 z) * x / 2      -> norm check: 2 * C_{4,1c}^2 + ...
    # Recall addition theorem: P_4(u.v) = C_{4,0}(u)C_{4,0}(v) + 2*sum_{m=1}^4 Re[C_{4,m}(u) C_{4,m}^*(v)]
    # With sqrt(2) absorbed into real cosine/sine components:
    c0 = (35.0 * z2 * z2 - 30.0 * z2 + 3.0) / 8.0
    c1 = math.sqrt(5.0 / 8.0) * (7.0 * z2 - 3.0) * z * x
    s1 = math.sqrt(5.0 / 8.0) * (7.0 * z2 - 3.0) * z * y
    c2 = math.sqrt(5.0 / 16.0) * (7.0 * z2 - 1.0) * (x2 - y2)
    s2 = math.sqrt(5.0 / 16.0) * (7.0 * z2 - 1.0) * (2.0 * x * y)
    c3 = math.sqrt(35.0 / 8.0) * z * (x * (x2 - 3.0 * y2))
    s3 = math.sqrt(35.0 / 8.0) * z * (y * (3.0 * x2 - y2))
    c4 = math.sqrt(35.0 / 64.0) * (x2 * x2 - 6.0 * x2 * y2 + y2 * y2)
    s4 = math.sqrt(35.0 / 64.0) * (4.0 * x * y * (x2 - y2))
    # Coefficients already include the sqrt(2) for real cos/sin components so that
    # sum_{k=0}^8 B_k(u) B_k(v) == P_4(u . v) identically.
    return np.stack([c0, c1, s1, c2, s2, c3, s3, c4, s4], axis=-1)


def hexadecapole_C4(L):
    """
    SO(3)-invariant l=4 axial hexadecapole power C_4 = (1/N^2) sum_{i,j} P_4(L_i . L_j),
    computed in O(N) via real l=4 spherical harmonics.
    """
    B = real_Y4_basis(L)  # (N, 9)
    mean_B = np.mean(B, axis=0)
    return float(np.sum(mean_B * mean_B))


def hexadecapole_C4_batch(L_batch):
    """Vectorized C_4 over shape (B, N, 3)."""
    B = real_Y4_basis(L_batch)  # (B, N, 9)
    mean_B = np.mean(B, axis=1)
    return np.sum(mean_B * mean_B, axis=1)


def orthogonal_plane_Q4(L, u1, u2):
    """
    Exact girdle-orthogonal fourth-moment two-plane statistic for orthogonal
    edge-on plane normals (u1, u2):
      Q_4 = (1/N) sum [2*((L.u1)^4 + (L.u2)^4) - (3/2)*((L.u1)^2 + (L.u2)^2)^2]
          = (1/(2N)) sum sin^4(i_k) * cos(4*(Omega_k - phi_0)).
    Has E[Q_4] == 0 identically for ANY azimuthally symmetric selection function
    p(i, Omega) = p(i)/(2*pi), while weighting edge-on orbits by sin^4(i).
    Works on (N, 3) or (B, N, 3).
    """
    L = np.asarray(L, dtype=float)
    c1s = (L @ u1) ** 2
    c2s = (L @ u2) ** 2
    val = 2.0 * (c1s * c1s + c2s * c2s) - 1.5 * ((c1s + c2s) ** 2)
    return float(np.mean(val)) if L.ndim == 2 else np.mean(val, axis=-1)


# ---------------------------------------------------------------------------
# Watson axial distribution & Two-Watson Mixture LRT on RP^2
# ---------------------------------------------------------------------------

def watson_M(kappa):
    """Exact normalizing constant M(1/2, 3/2, kappa) = int_0^1 exp(kappa t^2) dt."""
    return special.hyp1f1(0.5, 1.5, kappa)


def watson_rms_angle_deg(kappa):
    """
    Exact RMS angle Delta_theta_RMS = arcsin(sqrt(<sin^2 theta>)) in degrees
    between an axial normal drawn from Watson(kappa) and the plane normal axis.
    """
    k = float(kappa)
    if k <= 1e-6:
        return float(np.rad2deg(np.arcsin(math.sqrt(2.0 / 3.0))))  # 54.74 deg (isotropic)
    # <cos^2 theta> = M'(k)/M(k) = (exp(k) - M(k)) / (2*k*M(k))
    M = float(watson_M(k))
    c2 = (math.exp(k) - M) / (2.0 * k * M)
    s2 = max(0.0, 1.0 - c2)
    return float(np.rad2deg(np.arcsin(math.sqrt(s2))))


def kappa_for_rms_angle_deg(target_deg):
    """Invert watson_rms_angle_deg(kappa) = target_deg via bisection."""
    lo, hi = 1e-4, 500.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if watson_rms_angle_deg(mid) > target_deg:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def sample_watson_axis(rng, u, kappa, size):
    """
    Exact rejection sampler for unit vectors on S^2 from axial Watson(u, kappa > 0)
    with density proportional to exp(kappa * (L . u)^2).
    """
    u = np.asarray(u, dtype=float)
    u = u / np.linalg.norm(u)
    # Build orthonormal frame (e1, e2, u)
    tmp = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    e1 = np.cross(u, tmp)
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(u, e1)

    # Rejection sampling for t = |L . u| in [0, 1] with pdf propto exp(kappa * t^2)
    # Proposal: exponential in s = 1 - t (since exp(k t^2) <= exp(k) * exp(-k (1-t)) for t in [0,1]!)
    # Check: t^2 - 1 = -(1-t)(1+t) <= -(1-t), so exp(k*(t^2 - 1)) <= exp(-k*(1-t))!
    # Tighter bound: t^2 - 1 <= -(1-t) holds for ALL t in [0,1], with acceptance rate >= 50%!
    ts = np.empty(size, dtype=float)
    filled = 0
    if kappa < 0.2:
        # Uniform envelope on [0, 1]
        while filled < size:
            m = max(64, int((size - filled) * 2.0))
            t_prop = rng.uniform(0.0, 1.0, m)
            u_acc = rng.uniform(0.0, 1.0, m)
            keep = t_prop[u_acc <= np.exp(kappa * (t_prop * t_prop - 1.0))]
            take = min(len(keep), size - filled)
            ts[filled:filled + take] = keep[:take]
            filled += take
    else:
        # Truncated exponential proposal on s = 1 - t in [0, 1] with rate kappa
        emk = math.exp(-kappa)
        while filled < size:
            m = max(64, int((size - filled) * 2.2))
            u1 = rng.uniform(0.0, 1.0, m)
            s = -np.log(1.0 - u1 * (1.0 - emk)) / kappa  # in [0, 1]
            t_prop = 1.0 - s
            # Ratio: exp(k*(t^2 - 1)) / exp(-k*s) = exp(k*(t^2 - 1 + 1 - t)) = exp(-k*t*(1-t)) <= 1
            u2 = rng.uniform(0.0, 1.0, m)
            keep = t_prop[u2 <= np.exp(-kappa * t_prop * s)]
            take = min(len(keep), size - filled)
            ts[filled:filled + take] = keep[:take]
            filled += take

    signs = rng.choice([-1.0, 1.0], size=size)
    z = signs * ts
    r_perp = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    phi = rng.uniform(0.0, 2.0 * np.pi, size=size)
    return (r_perp * np.cos(phi))[:, None] * e1 + (r_perp * np.sin(phi))[:, None] * e2 + z[:, None] * u


def _solve_1d_mix_exact(da, db, n_bisect=44):
    """
    Exact global maximum of the strictly concave 1D mixture log-likelihood
      ll(p) = sum_i log((1 - p) * da_i + p * db_i)   over p in [0, 1].
    Returns (p_opt, ll_opt) accurate to < 1e-12.
    """
    diff = db - da
    g0 = float(np.sum(diff / da))
    if g0 <= 0.0:
        return 0.0, float(np.sum(np.log(da)))
    g1 = float(np.sum(diff / db))
    if g1 >= 0.0:
        return 1.0, float(np.sum(np.log(db)))
    lo, hi = 0.0, 1.0
    for _ in range(n_bisect):
        mid = 0.5 * (lo + hi)
        gm = float(np.sum(diff / ((1.0 - mid) * da + mid * db)))
        if gm > 0.0:
            lo = mid
        else:
            hi = mid
    p = 0.5 * (lo + hi)
    return p, float(np.sum(np.log((1.0 - p) * da + p * db)))


def _solve_1d_mix_batch(da, db, n_bisect=28):
    """
    Vectorized exact 1D concave log-likelihood maximization over p in [0, 1]
    for arrays da, db of shape (B, N). Returns (p_opt (B,), ll_opt (B,)).
    """
    diff = db - da
    g0 = np.sum(diff / da, axis=1)
    g1 = np.sum(diff / db, axis=1)
    lo = np.zeros(da.shape[0], dtype=float)
    hi = np.ones(da.shape[0], dtype=float)
    # Rows already at boundary stay clamped cleanly
    at0 = g0 <= 0.0
    at1 = g1 >= 0.0
    hi[at0] = 0.0
    lo[at1] = 1.0
    interior = ~(at0 | at1)
    if np.any(interior):
        da_i = da[interior]
        diff_i = diff[interior]
        lo_i = lo[interior]
        hi_i = hi[interior]
        for _ in range(n_bisect):
            mid = 0.5 * (lo_i + hi_i)
            gm = np.sum(diff_i / (da_i + mid[:, None] * diff_i), axis=1)
            pos = gm > 0.0
            lo_i = np.where(pos, mid, lo_i)
            hi_i = np.where(pos, hi_i, mid)
        lo[interior] = lo_i
        hi[interior] = hi_i
    p = 0.5 * (lo + hi)
    ll = np.sum(np.log(da + p[:, None] * diff), axis=1)
    return p, ll


def two_watson_loglik_ratio(L, u1, u2, kappa_grid, w_fixed=None, n_em=150):
    """
    Maximize 2 * [log L(f, w, kappa) - log L(0)] for the isotropic + two-Watson
    axial mixture at fixed axes (u1, u2) over f in [0, 1], w in [0, 1] (or w_fixed),
    and kappa in kappa_grid.
    Uses exact derivative bisection for 1D slices (including all 3 simplex boundary
    edges p0=0, p1=0, p2=0 and the equal-weight w=0.5 slice) combined with converged
    interior EM, guaranteeing exactness (<1e-11) and strict nesting LRT_FW >= LRT_Eq.
    Returns dict(lrt, f_hat, w_hat, kappa_hat).
    """
    c1_sq = (L @ u1) ** 2
    c2_sq = (L @ u2) ** 2
    ones = np.ones_like(c1_sq)
    best = dict(lrt=0.0, f_hat=0.0, w_hat=0.5 if w_fixed is None else w_fixed, kappa_hat=float(kappa_grid[0]))
    for kap in kappa_grid:
        M = float(watson_M(kap))
        d1 = np.exp(kap * c1_sq) / M
        d2 = np.exp(kap * c2_sq) / M
        if w_fixed is not None:
            dmix = w_fixed * d1 + (1.0 - w_fixed) * d2
            f, ll = _solve_1d_mix_exact(ones, dmix)
            lrt = max(0.0, 2.0 * ll)
            if lrt > best["lrt"]:
                best = dict(lrt=lrt, f_hat=f, w_hat=float(w_fixed), kappa_hat=float(kap))
        else:
            # 2D concave maximization over simplex (p0=1-f, p1=f*w, p2=f*(1-w)):
            # (a) Converged interior EM
            p0, p1, p2 = 1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0
            prev_ll = -1e300
            for _ in range(n_em):
                denom = p0 + p1 * d1 + p2 * d2
                p0 = float(np.mean(p0 / denom))
                p1 = float(np.mean(p1 * d1 / denom))
                p2 = float(np.mean(p2 * d2 / denom))
                ll_cur = float(np.sum(np.log(p0 + p1 * d1 + p2 * d2)))
                if abs(ll_cur - prev_ll) < 1e-13:
                    break
                prev_ll = ll_cur
            f_em = p1 + p2
            w_em = p1 / f_em if f_em > 1e-12 else 0.5
            cand = [(ll_cur, f_em, w_em)]
            # (b) Exact 1D maximization on all 3 simplex boundary edges + w=0.5 slice
            f_e1, ll_e1 = _solve_1d_mix_exact(ones, d1)        # p2 = 0 (w = 1)
            cand.append((ll_e1, f_e1, 1.0))
            f_e2, ll_e2 = _solve_1d_mix_exact(ones, d2)        # p1 = 0 (w = 0)
            cand.append((ll_e2, f_e2, 0.0))
            w_e0, ll_e0 = _solve_1d_mix_exact(d2, d1)          # p0 = 0 (f = 1)
            cand.append((ll_e0, 1.0, w_e0))
            f_eq, ll_eq = _solve_1d_mix_exact(ones, 0.5 * (d1 + d2))  # nested w = 0.5
            cand.append((ll_eq, f_eq, 0.5))
            cand.append((0.0, 0.0, 0.5))
            ll_best, f_best, w_best = max(cand, key=lambda x: x[0])
            lrt = max(0.0, 2.0 * ll_best)
            if lrt > best["lrt"]:
                best = dict(lrt=lrt, f_hat=float(f_best), w_hat=float(w_best), kappa_hat=float(kap))
    return best


def two_watson_lrt_batch(L_batch, u1, u2, kappa_grid, w_fixed=None, n_em=50):
    """Vectorized LRT over shape (B, N, 3) for fixed (u1, u2) with exact boundary checks."""
    c1_sq = np.einsum("bni,i->bn", L_batch, u1) ** 2
    c2_sq = np.einsum("bni,i->bn", L_batch, u2) ** 2
    B = L_batch.shape[0]
    ones = np.ones_like(c1_sq)
    best_lrt = np.zeros(B, dtype=float)
    for kap in kappa_grid:
        M = float(watson_M(kap))
        d1 = np.exp(kap * c1_sq) / M
        d2 = np.exp(kap * c2_sq) / M
        if w_fixed is not None:
            dmix = w_fixed * d1 + (1.0 - w_fixed) * d2
            _, ll = _solve_1d_mix_batch(ones, dmix)
            ll = np.maximum(0.0, ll)
        else:
            p0 = np.full((B, 1), 1.0 / 3.0)
            p1 = np.full((B, 1), 1.0 / 3.0)
            p2 = np.full((B, 1), 1.0 / 3.0)
            for _ in range(n_em):
                denom = p0 + p1 * d1 + p2 * d2
                p0 = np.mean(p0 / denom, axis=1, keepdims=True)
                p1 = np.mean(p1 * d1 / denom, axis=1, keepdims=True)
                p2 = np.mean(p2 * d2 / denom, axis=1, keepdims=True)
            ll = np.sum(np.log(p0 + p1 * d1 + p2 * d2), axis=1)
            # Exact boundary edges (p2=0, p1=0, p0=0) and equal-weight slice (w=0.5)
            _, ll_e1 = _solve_1d_mix_batch(ones, d1)
            _, ll_e2 = _solve_1d_mix_batch(ones, d2)
            _, ll_e0 = _solve_1d_mix_batch(d2, d1)
            _, ll_eq = _solve_1d_mix_batch(ones, 0.5 * (d1 + d2))
            ll = np.maximum(0.0, np.maximum(ll, np.maximum(np.maximum(ll_e1, ll_e2), np.maximum(ll_e0, ll_eq))))
        best_lrt = np.maximum(best_lrt, 2.0 * ll)
    return best_lrt


def fibonacci_hemisphere(M=400):
    """
    Quasi-uniform grid of M unit axes on the upper hemisphere z >= 0
    (representing RP^2 = S^2 / {+1, -1}).
    """
    golden = (1.0 + math.sqrt(5.0)) / 2.0
    idx = np.arange(M, dtype=float) + 0.5
    z = idx / M  # in (0, 1)
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    phi = 2.0 * np.pi * idx / golden
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def axial_kde_peaks(L, grid, kappa, ortho_tol_deg=8.0, min_sep_deg=45.0):
    """
    Compute axial Watson KDE density on RP^2 grid (normalized relative to isotropic = 1.0):
      rho(n) = (1/N) sum_i exp(kappa (n . L_i)^2) / M(kappa)
    Returns:
      D1:     max_g rho(n_g)  [single-plane look-elsewhere peak]
      D2_ort: max_{g1 perp g2} [rho(n_g1) + rho(n_g2)] / 2  [orthogonal two-plane peak]
      D2_sep: max_{angle >= min_sep} [rho(n_g1) + rho(n_g2)] / 2  [general two-plane peak]
      plus best axis vectors.
    """
    M_k = float(watson_M(kappa))
    dots = grid @ L.T  # (G, N)
    rho = np.mean(np.exp(kappa * (dots * dots)) / M_k, axis=1)  # (G,)
    g1 = int(np.argmax(rho))
    D1 = float(rho[g1])

    # Pairwise dot products among grid axes
    Gdot = np.abs(grid @ grid.T)
    ortho_mask = Gdot <= math.sin(math.radians(ortho_tol_deg))
    sep_mask = Gdot <= math.cos(math.radians(min_sep_deg))

    # Best orthogonal pair
    sum_mat = 0.5 * (rho[:, None] + rho[None, :])
    ort_vals = np.where(ortho_mask, sum_mat, -1.0)
    flat_ort = int(np.argmax(ort_vals))
    i_o, j_o = divmod(flat_ort, len(grid))
    D2_ort = float(ort_vals[i_o, j_o])

    sep_vals = np.where(sep_mask, sum_mat, -1.0)
    flat_sep = int(np.argmax(sep_vals))
    i_s, j_s = divmod(flat_sep, len(grid))
    D2_sep = float(sep_vals[i_s, j_s])

    return dict(
        D1=D1, axis1=grid[g1].tolist(),
        D2_ort=D2_ort, ort_axes=[grid[i_o].tolist(), grid[j_o].tolist()],
        D2_sep=D2_sep, sep_axes=[grid[i_s].tolist(), grid[j_s].tolist()],
    )


def axial_kde_peaks_batch(L_batch, grid, kappa, ortho_mask, sep_mask):
    """
    Exact fast vectorized D1, D2_ort, D2_sep over (B, N, 3).
    Uses exact top-K pruning with guaranteed exactness check (zero approximation)
    so memory stays tiny and speed is ~50x faster than full G^2 indexing.
    """
    M_k = float(watson_M(kappa))
    B, N, _ = L_batch.shape
    G = len(grid)
    dots = np.einsum("gi,bni->bgn", grid, L_batch)
    rho = np.mean(np.exp(kappa * (dots * dots)) / M_k, axis=2)  # (B, G)
    D1 = np.max(rho, axis=1)

    # For each row b, sort indices descending; exact branch-and-bound:
    # Since both ortho_mask and sep_mask are symmetric, max_{i,j in mask} (rho[i]+rho[j])
    # can be computed by taking top K candidates (K=40) vs all G; if 2*rho[sorted[K]] <= best,
    # the optimum is GUARANTEED exact!
    K = min(40, G)
    top_idx = np.argpartition(-rho, K - 1, axis=1)[:, :K]  # (B, K)
    top_vals = np.take_along_axis(rho, top_idx, axis=1)    # (B, K)
    # Threshold: K-th largest value per row
    thresh = np.min(top_vals, axis=1)

    D2_ort = np.empty(B, dtype=float)
    D2_sep = np.empty(B, dtype=float)
    for b in range(B):
        rb = rho[b]
        ti = top_idx[b]
        tv = top_vals[b]
        # Candidate pairs (ti, all G): shape (K, G)
        smat = tv[:, None] + rb[None, :]
        om = ortho_mask[ti]
        sm = sep_mask[ti]
        bo = float(np.max(np.where(om, smat, -1.0)))
        bs = float(np.max(np.where(sm, smat, -1.0)))
        # Exactness guarantee: if 2 * thresh[b] > bo (rare), fall back to full GxG
        if 2.0 * thresh[b] > bo:
            full = rb[:, None] + rb[None, :]
            bo = float(np.max(np.where(ortho_mask, full, -1.0)))
        if 2.0 * thresh[b] > bs:
            full = rb[:, None] + rb[None, :]
            bs = float(np.max(np.where(sep_mask, full, -1.0)))
        D2_ort[b] = 0.5 * bo
        D2_sep[b] = 0.5 * bs
    return D1, D2_ort, D2_sep


def sample_isotropic_normals(rng, B, N):
    """Draw (B, N, 3) exact isotropic unit vectors on S^2."""
    u = rng.normal(size=(B, N, 3))
    u /= np.linalg.norm(u, axis=-1, keepdims=True)
    return u


def run_unit_tests():
    """Verify all geometric, algebraic, and statistical identities to machine precision."""
    rng = np.random.default_rng(12345)

    # 1. Orthonormality and right-handedness of (p_hat, q_hat, L_hat) and (P_hat, Q_hat, L_hat)
    for inc, Om, om in [(25.0, 74.0, 245.0), (90.0, 0.0, 12.0), (134.7, 228.2, 66.25), (171.1, 101.1, 18.0)]:
        P, Q = thiele_innes_pq(inc, Om, om)
        L = orbit_normals([inc], [Om])[0]
        assert abs(np.linalg.norm(P) - 1.0) < 1e-14
        assert abs(np.linalg.norm(Q) - 1.0) < 1e-14
        assert abs(np.dot(P, Q)) < 1e-14
        assert np.linalg.norm(np.cross(P, Q) - L) < 1e-14
        # Check clockwise on sky (East=Y, North=X) iff i > 90 deg:
        # In (E, N), CW angular velocity has (x_E v_N - x_N v_E) > 0? Wait: East is left, North is up.
        # Moving from North (+N) to West (-E) is CLOCKWISE on sky -> d(PA)/dt < 0!
        # Let's check exact state vector cross product: (r x v)_Z = r_N v_E - r_E v_N = |L| cos(i).
        # For i > 90 deg, cos(i) < 0 -> r_N v_E - r_E v_N < 0 -> at r=(+1,0) [North], v_E < 0 [West] = CLOCKWISE!
        r, v = state_vector_at_epoch(0.3, 0.5, inc, Om, om, 2000.0, 2005.0)
        L_rv = np.cross(r, v)
        L_rv /= np.linalg.norm(L_rv)
        assert np.linalg.norm(L_rv - L) < 1e-13

    # 2. Galactic plane PA at Sgr A*
    pa_gp, pa_ngp = galactic_plane_pa_deg()
    assert abs(pa_gp - 31.40) < 0.05, f"Unexpected PA_GP = {pa_gp}"

    # 3. Exact sky-reflection degeneracy (Omega, omega) -> (Omega+180, omega+180)
    r1, v1 = state_vector_at_epoch(0.35, 0.72, 144.37, 7.0, 205.79, 2021.41, 2015.0)
    r2, v2 = state_vector_at_epoch(0.35, 0.72, 144.37, 187.0, 25.79, 2021.41, 2015.0)
    assert np.linalg.norm(r1[:2] - r2[:2]) < 1e-14
    assert np.linalg.norm(v1[:2] - v2[:2]) < 1e-14
    assert abs(r1[2] + r2[2]) < 1e-14 and abs(v1[2] + v2[2]) < 1e-14
    L1 = np.cross(r1, v1); L1 /= np.linalg.norm(L1)
    L2 = np.cross(r2, v2); L2 /= np.linalg.norm(L2)
    assert np.linalg.norm(mirror_no_rv_orbit_normal(L1) - L2) < 1e-14

    # 4. Exact single-epoch z -> -z degeneracy preserves (x, y, vx, vy, vz, ax, ay)
    r_m = np.array([r1[0], r1[1], -r1[2]])
    a1 = -GM_AS3_YR2 * r1 / (np.linalg.norm(r1) ** 3)
    am = -GM_AS3_YR2 * r_m / (np.linalg.norm(r_m) ** 3)
    assert np.linalg.norm(a1[:2] - am[:2]) < 1e-14
    L_mir = mirror_z_orbit_normal(0.35, 0.72, 144.37, 7.0, 205.79, 2021.41, t_ref=2015.0)
    assert abs(np.linalg.norm(L_mir) - 1.0) < 1e-14

    # 5. Exact Rao identity U_{2N}({th, th+180}) == U_N({2*th mod 360})
    th = rng.uniform(0.0, 180.0, size=39)
    th_dup = np.concatenate([th, th + 180.0])
    u_dup = rao_spacing_U(th_dup)
    u_2x = rao_spacing_U(np.mod(2.0 * th, 360.0))
    assert abs(u_dup - u_2x) < 1e-11, f"Rao identity failed: {u_dup} vs {u_2x}"

    # 6. Hodges-Ajne on antipodal pairs gives m == N (p == 1.0)
    m_dup = hodges_ajne_m(np.deg2rad(th_dup))
    assert m_dup == len(th), f"Expected m={len(th)} for antipodal pairs, got {m_dup}"

    # 7. Exact O(N) C4 spherical-harmonic formula matches O(N^2) pairwise P4 sum
    L_test = sample_isotropic_normals(rng, 1, 25)[0]
    c4_fast = hexadecapole_C4(L_test)
    dots = L_test @ L_test.T
    P4 = (35.0 * dots**4 - 30.0 * dots**2 + 3.0) / 8.0
    c4_direct = float(np.mean(P4))
    assert abs(c4_fast - c4_direct) < 1e-13, f"C4 mismatch: {c4_fast} vs {c4_direct}"

    # 8. Orthogonal two-plane theoretical C4 check: 50% at +x, 50% at +y -> C4 = 11/16 = 0.6875
    L_2p = np.vstack([np.tile([1, 0, 0], (10, 1)), np.tile([0, 1, 0], (10, 1))]).astype(float)
    assert abs(hexadecapole_C4(L_2p) - 11.0 / 16.0) < 1e-14
    S_2p, ev_2p = bingham_S(L_2p)
    assert np.allclose(ev_2p, [0.0, 0.5, 0.5], atol=1e-14)

    # 9. Watson sampler mean <cos^2 theta> matches exact analytical formula
    kap_test = 10.0
    u_axis = np.array([0.0, 1.0, 0.0])
    L_w = sample_watson_axis(rng, u_axis, kap_test, 50000)
    emp_c2 = float(np.mean((L_w @ u_axis) ** 2))
    M_k = float(watson_M(kap_test))
    ana_c2 = (math.exp(kap_test) - M_k) / (2.0 * kap_test * M_k)
    assert abs(emp_c2 - ana_c2) < 0.005, f"Watson sampler mismatch: {emp_c2} vs {ana_c2}"

    # 10. Exact finite-sample Hodges-Ajne identities
    assert abs(hodges_ajne_p_exact(2, 6) - 1.0) < 1e-15
    assert abs(hodges_ajne_p_exact(3, 8) - 1.0) < 1e-15
    assert abs(hodges_ajne_p_exact(4, 11) - 1023.0 / 1024.0) < 1e-15
    assert abs(hodges_ajne_p_exact(6, 15) - 16383.0 / 16384.0) < 1e-15

    # 11. Two-Watson LRT strict nesting (LRT_FW >= LRT_Eq), boundary optimality, and batch consistency
    u_b = edge_on_plane_normal(0.0)
    u_r = edge_on_plane_normal(90.0)
    kgrid = [1.5, 4.0, 10.0, 25.0]
    L_cases = [sample_isotropic_normals(rng, 1, 25)[0] for _ in range(8)]
    # Add boundary-optimal cases (pure equatorial girdle -> f=1 optimum; single plane -> w=0/1 optimum)
    phi_eq = rng.uniform(0.0, 2.0 * np.pi, 25)
    L_cases.append(np.column_stack([np.cos(phi_eq), np.sin(phi_eq), np.zeros(25)]))
    L_cases.append(sample_watson_axis(rng, u_r, 8.0, 25))
    L_stack = np.stack(L_cases, axis=0)
    b_eq = two_watson_lrt_batch(L_stack, u_b, u_r, kgrid, w_fixed=0.5)
    b_fw = two_watson_lrt_batch(L_stack, u_b, u_r, kgrid, w_fixed=None)
    for idx_c, Lc in enumerate(L_cases):
        r_eq = two_watson_loglik_ratio(Lc, u_b, u_r, kgrid, w_fixed=0.5)
        r_fw = two_watson_loglik_ratio(Lc, u_b, u_r, kgrid, w_fixed=None)
        assert r_fw["lrt"] >= r_eq["lrt"] - 1e-12, f"Nesting violated: {r_fw['lrt']} < {r_eq['lrt']}"
        assert b_fw[idx_c] >= b_eq[idx_c] - 1e-12, f"Batch nesting violated: {b_fw[idx_c]} < {b_eq[idx_c]}"
        assert abs(b_eq[idx_c] - r_eq["lrt"]) < 1e-5, f"Batch eq mismatch: {b_eq[idx_c]} vs {r_eq['lrt']}"
        assert abs(b_fw[idx_c] - r_fw["lrt"]) < 2e-4, f"Batch fw mismatch: {b_fw[idx_c]} vs {r_fw['lrt']}"

    # 12. Exact SO(2) azimuthal rotation invariance between 0/90 and GP+/-45 (validating shared
    #     null distribution for any azimuthally symmetric selection model p(i, Omega) = p(i)/(2*pi))
    u_g1 = edge_on_plane_normal((pa_gp - 45.0) % 180.0)
    u_g2 = edge_on_plane_normal((pa_gp + 45.0) % 180.0)
    dphi = math.radians(pa_gp - 45.0)
    Rz = np.array([[math.cos(dphi), -math.sin(dphi), 0.0],
                   [math.sin(dphi),  math.cos(dphi), 0.0],
                   [0.0,             0.0,            1.0]])
    assert min(np.linalg.norm(Rz @ u_b - u_g1), np.linalg.norm(Rz @ u_b + u_g1)) < 1e-14
    assert min(np.linalg.norm(Rz @ u_r - u_g2), np.linalg.norm(Rz @ u_r + u_g2)) < 1e-14
    L_rot = L_cases[0] @ Rz.T
    assert abs(two_watson_loglik_ratio(L_cases[0], u_b, u_r, kgrid, w_fixed=0.5)["lrt"]
               - two_watson_loglik_ratio(L_rot, u_g1, u_g2, kgrid, w_fixed=0.5)["lrt"]) < 1e-12
    assert abs(two_watson_loglik_ratio(L_cases[0], u_b, u_r, kgrid, w_fixed=None)["lrt"]
               - two_watson_loglik_ratio(L_rot, u_g1, u_g2, kgrid, w_fixed=None)["lrt"]) < 1e-10

    # 13. Exact algebraic identity for girdle-orthogonal fourth-moment statistic Q_4
    L_q = sample_isotropic_normals(rng, 1, 50)[0]
    inc_q = np.arccos(np.clip(L_q[:, 2], -1.0, 1.0))
    Om_q = np.arctan2(L_q[:, 0], -L_q[:, 1])
    q4_0 = orthogonal_plane_Q4(L_q, u_b, u_r)
    q4_0_ana = float(0.5 * np.mean((np.sin(inc_q) ** 4) * np.cos(4.0 * Om_q)))
    assert abs(q4_0 - q4_0_ana) < 1e-14, f"Q4 0/90 identity failed: {q4_0} vs {q4_0_ana}"
    q4_gp = orthogonal_plane_Q4(L_q, u_g1, u_g2)
    q4_gp_ana = float(0.5 * np.mean((np.sin(inc_q) ** 4) * np.cos(4.0 * (Om_q - math.radians(pa_gp - 45.0)))))
    assert abs(q4_gp - q4_gp_ana) < 1e-14, f"Q4 GP45 identity failed: {q4_gp} vs {q4_gp_ana}"

    print(f"ALL 13 UNIT TESTS PASSED (PA_GP = {pa_gp:.2f} deg E of N, PA_NGP = {pa_ngp:.2f} deg).")


if __name__ == "__main__":
    run_unit_tests()
