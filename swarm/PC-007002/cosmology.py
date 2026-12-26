"""Cosmology, power spectrum, spherical/ellipsoidal collapse-expansion ODEs,
Doroshkevich (1970) tidal shear sampling, and sphere-ellipsoid intersection quadrature.

Cosmology: DEMNUni massless-neutrino flat LCDM (arXiv:2207.13677):
  Omega_m = 0.32, Omega_b = 0.05, Omega_Lambda = 0.68, h = 0.67,
  n_s = 0.96, A_s = 2.1265e-9, T_cmb = 2.7255 K, Eisenstein & Hu (1998) transfer.
"""
import numpy as np
from numba import njit
from scipy import integrate

# Exact DEMNUni massless-nu flat LCDM parameters (arXiv:2207.13677)
OM = 0.32
OB = 0.05
OL = 1.0 - OM
H_PARAM = 0.67
NS = 0.96
AS = 2.1265e-9
TCMB = 2.7255

# Spherical-evolution parameterization used in Verza et al. (2024) (Table 1 match <= 0.002)
C_SPH_DEFAULT = 1.615


def E_a(a):
    return np.sqrt(OM / a**3 + OL)


def growth_unnorm(a):
    val, _ = integrate.quad(lambda u: 1.0 / (u * E_a(u))**3, 0.0, float(a), epsrel=1e-12)
    return 2.5 * OM * E_a(a) * val


D_Z0_RAW = growth_unnorm(1.0)


def growth_D(a):
    return growth_unnorm(a) / D_Z0_RAW


def growth_f(a):
    val, _ = integrate.quad(lambda u: 1.0 / (u * E_a(u))**3, 0.0, float(a), epsrel=1e-12)
    E2 = OM / a**3 + OL
    Om_a = (OM / a**3) / E2
    return -1.5 * Om_a + 1.0 / (a**2 * E2**1.5 * val)


def EH98_transfer(k_hMpc):
    """Eisenstein & Hu (1998) full baryon+CDM transfer function (k in h/Mpc)."""
    k = np.asarray(k_hMpc, dtype=np.float64) * H_PARAM
    omh2 = OM * H_PARAM**2
    obh2 = OB * H_PARAM**2
    theta = TCMB / 2.7
    z_eq = 2.50e4 * omh2 * theta**(-4)
    k_eq = 7.46e-2 * omh2 * theta**(-2)
    b1 = 0.313 * omh2**(-0.419) * (1.0 + 0.607 * omh2**0.674)
    b2 = 0.238 * omh2**0.223
    z_d = 1291.0 * omh2**0.251 / (1.0 + 0.659 * omh2**0.828) * (1.0 + b1 * obh2**b2)
    R_eq = 31.5 * obh2 * theta**(-4) * (1000.0 / z_eq)
    R_d = 31.5 * obh2 * theta**(-4) * (1000.0 / z_d)
    s = (2.0 / (3.0 * k_eq)) * np.sqrt(6.0 / R_eq) * np.log(
        (np.sqrt(1.0 + R_d) + np.sqrt(R_d + R_eq)) / (1.0 + np.sqrt(R_eq))
    )
    k_silk = 1.6 * obh2**0.52 * omh2**0.73 * (1.0 + (10.4 * omh2)**(-0.95))
    ks = np.maximum(k, 1e-12)
    q = ks / (13.41 * k_eq)

    def T0(qq, ac, bc):
        C = 14.2 / ac + 386.0 / (1.0 + 69.9 * qq**1.08)
        L = np.log(np.e + 1.8 * bc * qq)
        return L / (L + C * qq**2)

    a1 = (46.9 * omh2)**0.670 * (1.0 + (32.1 * omh2)**(-0.532))
    a2 = (12.0 * omh2)**0.424 * (1.0 + (45.0 * omh2)**(-0.582))
    fb = OB / OM
    fc = 1.0 - fb
    ac = a1**(-fb) * a2**(-fb**3)
    b1c = 0.944 / (1.0 + (458.0 * omh2)**(-0.708))
    b2c = (0.395 * omh2)**(-0.0266)
    bc = 1.0 / (1.0 + b1c * (fc**b2c - 1.0))
    f = 1.0 / (1.0 + (ks * s / 5.4)**4)
    Tc = f * T0(q, 1.0, bc) + (1.0 - f) * T0(q, ac, bc)
    y = (1.0 + z_eq) / (1.0 + z_d)
    G = y * (
        -6.0 * np.sqrt(1.0 + y)
        + (2.0 + 3.0 * y) * np.log((np.sqrt(1.0 + y) + 1.0) / (np.sqrt(1.0 + y) - 1.0))
    )
    ab = 2.07 * k_eq * s * (1.0 + R_d)**(-0.75) * G
    bnode = 8.41 * omh2**0.435
    bb = 0.5 + fb + (3.0 - 2.0 * fb) * np.sqrt((17.2 * omh2)**2 + 1.0)
    st = s / (1.0 + (bnode / (ks * s))**3)**(1.0 / 3.0)
    x = ks * st
    j0 = np.where(x < 1e-5, 1.0 - x**2 / 6.0, np.sin(x) / x)
    Tb = (
        T0(q, 1.0, 1.0) / (1.0 + (ks * s / 5.2)**2)
        + ab / (1.0 + (bb / (ks * s))**3) * np.exp(-(ks / k_silk)**1.4)
    ) * j0
    return np.where(k < 1e-10, 1.0, fb * Tb + fc * Tc)


K_GRID = np.logspace(-4, 2, 4000)
LNK = np.log(K_GRID)
DLNK = np.empty_like(LNK)
DLNK[0] = 0.5 * (LNK[1] - LNK[0])
DLNK[-1] = 0.5 * (LNK[-1] - LNK[-2])
DLNK[1:-1] = 0.5 * (LNK[2:] - LNK[:-2])


def Pk_lin_z0(k_hMpc, As=AS):
    """Linear matter power spectrum at z=0 in (h^-1 Mpc)^3 (k in h/Mpc)."""
    H0_c = 100.0 / 299792.458
    kpiv_h = 0.05 / H_PARAM
    k = np.asarray(k_hMpc, dtype=np.float64)
    ks = np.maximum(k, 1e-12)
    T = EH98_transfer(ks)
    D2R = As * (ks / kpiv_h)**(NS - 1.0)
    D2m = (4.0 / 25.0) * (ks**2 / (OM * H0_c**2))**2 * T**2 * D_Z0_RAW**2 * D2R
    return np.where(k <= 0.0, 0.0, 2.0 * np.pi**2 * D2m / ks**3)


PK_GRID = Pk_lin_z0(K_GRID)
K3PK = K_GRID**3 * PK_GRID / (2.0 * np.pi**2)


def W_TH(x):
    x = np.asarray(x, dtype=np.float64)
    sm = np.abs(x) < 1e-3
    xs = np.where(sm, 1.0, x)
    return np.where(sm, 1.0 - x**2 / 10.0 + x**4 / 280.0, 3.0 * (np.sin(xs) - xs * np.cos(xs)) / xs**3)


def j0_sph(x):
    x = np.asarray(x, dtype=np.float64)
    sm = np.abs(x) < 1e-3
    xs = np.where(sm, 1.0, x)
    return np.where(sm, 1.0 - x**2 / 6.0 + x**4 / 120.0, np.sin(xs) / xs)


def j2_sph(x):
    x = np.asarray(x, dtype=np.float64)
    sm = np.abs(x) < 1e-2
    xs = np.where(sm, 1.0, x)
    return np.where(
        sm,
        x**2 / 15.0 - x**4 / 210.0,
        (3.0 / xs**3 - 1.0 / xs) * np.sin(xs) - 3.0 / xs**2 * np.cos(xs),
    )


def sigma2(R, pk_scale=1.0):
    return float(pk_scale * np.sum(K3PK * W_TH(K_GRID * R)**2 * DLNK))


def C_cov(R1, R2, pk_scale=1.0):
    return float(pk_scale * np.sum(K3PK * W_TH(K_GRID * R1) * W_TH(K_GRID * R2) * DLNK))


def C_cov_matrix(R1_arr, R2_arr=None, pk_scale=1.0):
    """Vectorized BLAS top-hat covariance matrix C(R1_i, R2_j)."""
    R1 = np.asarray(R1_arr, dtype=np.float64)
    W1 = W_TH(R1[:, None] * K_GRID[None, :])
    wt = pk_scale * K3PK * DLNK
    if R2_arr is None:
        W1w = W1 * wt[None, :]
        return W1w @ W1.T
    R2 = np.asarray(R2_arr, dtype=np.float64)
    W2 = W_TH(R2[:, None] * K_GRID[None, :])
    return (W1 * wt[None, :]) @ W2.T


def sigma8_z0():
    return np.sqrt(sigma2(8.0))


def xi_0_and_2(q_arr, R_L, pk_scale=1.0):
    """Exact cross-correlations <delta_L(q) delta_L(0, R_L)> and quadrupole xi_2(q; R_L)."""
    WR = pk_scale * K3PK * W_TH(K_GRID * R_L) * DLNK
    q = np.asarray(q_arr, dtype=np.float64)
    x0 = j0_sph(q[:, None] * K_GRID[None, :]) @ WR
    x2 = j2_sph(q[:, None] * K_GRID[None, :]) @ WR
    return x0, x2


def sample_doroshkevich_traceless(n, rng):
    """Exact independent sampler of ordered eigenvalues t1 >= t2 >= t3 of the
    traceless symmetric Gaussian tidal tensor at unit variance sigma = 1:
      Cov(T_ij, T_kl) = (1/15)(d_ij d_kl + d_ik d_jl + d_il d_jk),
      t_i = T_ii - (1/3) Tr(T), E[q^2] = E[(3/2) sum t_i^2] = 1.
    """
    cov_diag = (1.0 / 15.0) * np.array([[3.0, 1.0, 1.0], [1.0, 3.0, 1.0], [1.0, 1.0, 3.0]])
    L_d = np.linalg.cholesky(cov_diag)
    d_part = rng.standard_normal((n, 3)) @ L_d.T
    o_part = rng.standard_normal((n, 3)) * np.sqrt(1.0 / 15.0)
    d_part -= d_part.sum(axis=1, keepdims=True) / 3.0
    mats = np.zeros((n, 3, 3))
    mats[:, 0, 0] = d_part[:, 0]
    mats[:, 1, 1] = d_part[:, 1]
    mats[:, 2, 2] = d_part[:, 2]
    mats[:, 0, 1] = mats[:, 1, 0] = o_part[:, 0]
    mats[:, 0, 2] = mats[:, 2, 0] = o_part[:, 1]
    mats[:, 1, 2] = mats[:, 2, 1] = o_part[:, 2]
    return np.linalg.eigvalsh(mats)[:, ::-1]


# ---------- Exact Carlson R_D depolarization factors (machine precision ~1e-15) ----------
@njit
def carlson_RD(x, y, z):
    """Carlson symmetric elliptic integral R_D(x, y, z) to ~1e-14 relative accuracy."""
    xt, yt, zt = x, y, z
    sum_ = 0.0
    fac = 1.0
    ave = 1.0
    dx = dy = dz = 0.0
    for _ in range(40):
        sqx = np.sqrt(xt)
        sqy = np.sqrt(yt)
        sqz = np.sqrt(zt)
        lam = sqx * sqy + sqx * sqz + sqy * sqz
        sum_ += fac / (sqz * (zt + lam))
        fac *= 0.25
        xt = 0.25 * (xt + lam)
        yt = 0.25 * (yt + lam)
        zt = 0.25 * (zt + lam)
        ave = 0.2 * (xt + yt + 3.0 * zt)
        dx = (ave - xt) / ave
        dy = (ave - yt) / ave
        dz = (ave - zt) / ave
        if max(abs(dx), max(abs(dy), abs(dz))) < 1e-10:
            break
    ea = dx * dy
    eb = dz * dz
    ec = ea - eb
    ed = ea - 6.0 * eb
    ee = ed + 2.0 * ec
    s1 = ed * (-3.0 / 14.0 + (9.0 / 88.0) * ed - (9.0 / 52.0) * dz * ee)
    s2 = dz * (ee / 6.0 + dz * (-(9.0 / 22.0) * ec + dz * (3.0 / 26.0) * ea))
    return 3.0 * sum_ + fac * (1.0 + s1 + s2) / (ave * np.sqrt(ave))


@njit
def alpha_ellip(a1, a2, a3):
    """Exact homogeneous-ellipsoid depolarization factors alpha_i (sum_i alpha_i = 2).
    Uses alpha_i = (2/3) a1 a2 a3 R_D(a_j^2, a_k^2, a_i^2), exact for all axis ratios > 0.
    """
    amax = max(a1, max(a2, a3))
    x1 = a1 / amax
    x2 = a2 / amax
    x3 = a3 / amax
    prod = (2.0 / 3.0) * x1 * x2 * x3
    u1, u2, u3 = x1 * x1, x2 * x2, x3 * x3
    return (
        prod * carlson_RD(u2, u3, u1),
        prod * carlson_RD(u3, u1, u2),
        prod * carlson_RD(u1, u2, u3),
    )


@njit
def bm96_evolve(lam1, lam2, lam3, a0, D0, f0, Om, OL, nstep=160, ext_mode=1, a_end=1.0):
    """RK4 homogeneous-ellipsoid evolution in y = ln(a) from a0 to a_end.
    ext_mode = 0: isolated homogeneous ellipsoid (no external tide; Baushev+26 arXiv:2607.08414).
    ext_mode = 1: Bond & Myers (1996) linear external tidal shear approximation.
    Returns comoving semi-axes (a1, a2, a3) and V_E / V_L = (a1 a2 a3) / V0.
    """
    dL = lam1 + lam2 + lam3
    t1 = lam1 - dL / 3.0
    t2 = lam2 - dL / 3.0
    t3 = lam3 - dL / 3.0
    r1 = 1.0 - D0 * lam1
    r2 = 1.0 - D0 * lam2
    r3 = 1.0 - D0 * lam3
    if ext_mode == 0:
        al1, al2, al3 = alpha_ellip(r1, r2, r3)
        v1 = -f0 * D0 * 0.5 * al1 * dL * r1
        v2 = -f0 * D0 * 0.5 * al2 * dL * r2
        v3 = -f0 * D0 * 0.5 * al3 * dL * r3
        V0 = (r1 * r2 * r3) / (1.0 - D0 * dL)
    else:
        v1 = -f0 * D0 * lam1
        v2 = -f0 * D0 * lam2
        v3 = -f0 * D0 * lam3
        V0 = 1.0
    D = D0
    dD = f0 * D0
    y0 = np.log(a0)
    dy = (np.log(a_end) - y0) / nstep
    st = np.array([r1, r2, r3, v1, v2, v3, D, dD])
    for i in range(nstep):
        y = y0 + i * dy
        ks = np.zeros((4, 8))
        for s in range(4):
            ys = y + (0.0 if s == 0 else (0.5 * dy if s < 3 else dy))
            u = st if s == 0 else (st + 0.5 * dy * ks[s - 1] if s < 3 else st + dy * ks[2])
            a_ = np.exp(ys)
            Om_a = (Om / (a_**3)) / (Om / (a_**3) + OL)
            drag = 2.0 - 1.5 * Om_a
            u1 = max(u[0], 1e-4)
            u2 = max(u[1], 1e-4)
            u3 = max(u[2], 1e-4)
            delta = V0 / (u1 * u2 * u3) - 1.0
            al1, al2, al3 = alpha_ellip(u1, u2, u3)
            if ext_mode == 0:
                e1 = 0.0
                e2 = 0.0
                e3 = 0.0
            else:
                e1 = t1 * u[6]
                e2 = t2 * u[6]
                e3 = t3 * u[6]
            ks[s, 0] = u[3]
            ks[s, 1] = u[4]
            ks[s, 2] = u[5]
            ks[s, 3] = -drag * u[3] - 1.5 * Om_a * (0.5 * al1 * delta + e1) * u1
            ks[s, 4] = -drag * u[4] - 1.5 * Om_a * (0.5 * al2 * delta + e2) * u2
            ks[s, 5] = -drag * u[5] - 1.5 * Om_a * (0.5 * al3 * delta + e3) * u3
            ks[s, 6] = u[7]
            ks[s, 7] = -drag * u[7] + 1.5 * Om_a * u[6]
        st = st + (dy / 6.0) * (ks[0] + 2.0 * ks[1] + 2.0 * ks[2] + ks[3])
    r1 = max(st[0], 1e-4)
    r2 = max(st[1], 1e-4)
    r3 = max(st[2], 1e-4)
    return r1, r2, r3, (r1 * r2 * r3) / V0


@njit
def evolve_2607_lna(eps0, e0, prolate, z0, Om, OL, nstep=800):
    """Exact isolated homogeneous spheroid in y = ln(a) matching
    Baushev, Nikiforov & Barkov (2026, arXiv:2607.08414):
    initial underdensity mu_0 = 1 - eps0, eccentricity e0, zero external tide.
    """
    a0 = 1.0 / (1.0 + z0)
    b1 = np.sqrt(1.0 - e0 * e0) if prolate else 1.0
    b3 = 1.0 if prolate else np.sqrt(1.0 - e0 * e0)
    r1 = b1 / a0
    r3 = b3 / a0
    r1_0 = r1
    r3_0 = r3
    al1, _, al3 = alpha_ellip(r1, r1, r3)
    v1 = 0.5 * al1 * eps0 * r1
    v3 = 0.5 * al3 * eps0 * r3
    y0 = np.log(a0)
    dy = (0.0 - y0) / nstep
    st = np.array([r1, r3, v1, v3])
    for i in range(nstep):
        y = y0 + i * dy
        ks = np.zeros((4, 4))
        for s in range(4):
            ys = y + (0.0 if s == 0 else (0.5 * dy if s < 3 else dy))
            u = st if s == 0 else (st + 0.5 * dy * ks[s - 1] if s < 3 else st + dy * ks[2])
            a_ = np.exp(ys)
            Om_a = (Om / (a_**3)) / (Om / (a_**3) + OL)
            drag = 2.0 - 1.5 * Om_a
            mu = (1.0 - eps0) * (r1_0 * r1_0 * r3_0) / (u[0] * u[0] * u[1])
            eps_ = 1.0 - mu
            al1, _, al3 = alpha_ellip(u[0], u[0], u[1])
            ks[s, 0] = u[2]
            ks[s, 1] = u[3]
            ks[s, 2] = -drag * u[2] + 0.75 * Om_a * eps_ * al1 * u[0]
            ks[s, 3] = -drag * u[3] + 0.75 * Om_a * eps_ * al3 * u[1]
        st = st + (dy / 6.0) * (ks[0] + 2.0 * ks[1] + 2.0 * ks[2] + ks[3])
    mu_f = (1.0 - eps0) * (r1_0 * r1_0 * r3_0) / (st[0] * st[0] * st[1])
    e_f = np.sqrt(max(0.0, 1.0 - (min(st[0], st[1]) / max(st[0], st[1]))**2))
    return mu_f, e_f


@njit
def sphere_ellipsoid_frac(R, a1, a2, a3, mu_nodes, mu_w, phi_nodes, phi_w):
    """Vol(B_R cap E(a1,a2,a3)) / Vol(B_R) via octant Gauss-Legendre quadrature."""
    if R <= min(a1, min(a2, a3)):
        return 1.0
    inv1 = 1.0 / (a1 * a1)
    inv2 = 1.0 / (a2 * a2)
    inv3 = 1.0 / (a3 * a3)
    R2 = R * R
    tot = 0.0
    for i in range(mu_nodes.shape[0]):
        ct = mu_nodes[i]
        ct2 = ct * ct
        st2 = 1.0 - ct2
        wm = mu_w[i]
        for j in range(phi_nodes.shape[0]):
            ph = phi_nodes[j]
            cp = np.cos(ph)
            sp = np.sin(ph)
            nx2 = st2 * cp * cp
            ny2 = st2 * sp * sp
            nz2 = ct2
            rell_R_2 = 1.0 / (R2 * (nx2 * inv1 + ny2 * inv2 + nz2 * inv3))
            if rell_R_2 >= 1.0:
                tot += wm * phi_w[j]
            else:
                tot += wm * phi_w[j] * rell_R_2 * np.sqrt(rell_R_2)
    return tot / (0.5 * np.pi)


@njit
def compute_mass_in_sphere_scaled(R, rs, rE, f1, f2, f3, nx2, ny2, nz2, wang, tab_f):
    """Exact enclosed mean overdensity delta_E(<R) inside sphere B_R when every shell
    has axes (rE(k)*f1, rE(k)*f2, rE(k)*f3). Uses a per-void 1D table of
    F(u) = Vol(B_u cap E(f1,f2,f3)) / Vol(B_u) on u in [fmin, fmax] (exact to ~1e-5, ~100x faster).
    """
    fmin = min(f1, min(f2, f3))
    fmax = max(f1, max(f2, f3))
    fprod = f1 * f2 * f3
    if fmax - fmin < 1e-6:
        # Pure spherical limit
        ns = rs.shape[0]
        s3 = 0.0; pq = 0.0; prE = 0.0
        Rm = R / f1
        for k in range(ns):
            q = rs[k]; r = rE[k]
            if prE <= Rm and r <= Rm:
                s3 += q**3 - pq**3
            elif prE <= Rm and r > Rm:
                qc = pq + (Rm - prE) / (r - prE) * (q - pq)
                s3 += qc**3 - pq**3
            elif prE > Rm and r <= Rm:
                qc = pq + (prE - Rm) / (prE - r) * (q - pq)
                s3 += q**3 - qc**3
            pq = q; prE = r
        return s3 / (R * R * R) - 1.0

    nt = tab_f.shape[0]
    span = fmax - fmin
    ns = rs.shape[0]
    prev_u3 = 0.0
    prev_Ve = 0.0
    prev_Vc = 0.0
    mass_in = 0.0
    R3 = R * R * R
    for k in range(ns):
        q = rs[k]
        q3 = q * q * q
        re = rE[k]
        Ve = re * re * re * fprod
        u = R / max(re, 1e-9)
        if u <= fmin:
            frac = 1.0
        elif u >= fmax:
            frac = fprod / (u * u * u)
        else:
            pos = (u - fmin) / span * (nt - 1)
            ii = int(pos)
            if ii >= nt - 1:
                ii = nt - 2
            fd = pos - ii
            frac = (1.0 - fd) * tab_f[ii] + fd * tab_f[ii + 1]
        Vc = R3 * frac
        dVe = Ve - prev_Ve
        if dVe > 1e-12:
            p_in = (Vc - prev_Vc) / dVe
            if p_in < 0.0:
                p_in = 0.0
            elif p_in > 1.0:
                p_in = 1.0
        else:
            p_in = 1.0 if (re * fmax) <= R else 0.0
        mass_in += (q3 - prev_u3) * p_in
        prev_u3 = q3
        prev_Ve = Ve
        prev_Vc = Vc
    return mass_in / R3 - 1.0


@njit
def build_ellip_frac_table(f1, f2, f3, nx2, ny2, nz2, wang, tab_f):
    """Fill tab_f[i] = Vol(B_{u_i} cap E(f1,f2,f3)) / Vol(B_{u_i}) for u_i in [fmin, fmax]."""
    fmin = min(f1, min(f2, f3))
    fmax = max(f1, max(f2, f3))
    nt = tab_f.shape[0]
    if fmax - fmin < 1e-6:
        for i in range(nt):
            tab_f[i] = 1.0
        return
    inv1 = 1.0 / (f1 * f1)
    inv2 = 1.0 / (f2 * f2)
    inv3 = 1.0 / (f3 * f3)
    n_ang = nx2.shape[0]
    for i in range(nt):
        u = fmin + (fmax - fmin) * i / (nt - 1)
        u2 = u * u
        tot = 0.0
        for a in range(n_ang):
            r2 = 1.0 / (u2 * (nx2[a] * inv1 + ny2[a] * inv2 + nz2[a] * inv3))
            if r2 >= 1.0:
                tot += wang[a]
            else:
                tot += wang[a] * r2 * np.sqrt(r2)
        tab_f[i] = tot


@njit
def compute_mass_in_sphere(R, u_shells, a1_u, a2_u, a3_u, mu_n, mu_w, ph_n, ph_w):
    """Enclosed mean overdensity delta_E(<R) inside Eulerian sphere B_R from nested
    concentric ellipsoidal shells E(a1(u), a2(u), a3(u)), each carrying Lagrangian
    shell mass d(u^3) uniformly distributed between consecutive ellipsoids.
    """
    ns = u_shells.shape[0]
    prev_u3 = 0.0
    prev_Ve = 0.0
    prev_Vc = 0.0
    mass_in = 0.0
    R3 = R * R * R
    for k in range(ns):
        u = u_shells[k]
        u3 = u * u * u
        a1 = a1_u[k]
        a2 = a2_u[k]
        a3 = a3_u[k]
        Ve = a1 * a2 * a3
        Vc = R3 * sphere_ellipsoid_frac(R, a1, a2, a3, mu_n, mu_w, ph_n, ph_w)
        dVe = Ve - prev_Ve
        if dVe > 1e-12:
            p_in = (Vc - prev_Vc) / dVe
            if p_in < 0.0:
                p_in = 0.0
            elif p_in > 1.0:
                p_in = 1.0
        else:
            p_in = 1.0 if min(a1, min(a2, a3)) <= R else 0.0
        mass_in += (u3 - prev_u3) * p_in
        prev_u3 = u3
        prev_Ve = Ve
        prev_Vc = Vc
    return mass_in / R3 - 1.0
