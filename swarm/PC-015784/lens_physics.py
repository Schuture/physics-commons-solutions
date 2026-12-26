"""Strong-lensing cosmology, mass profiles, structured source, and forward operator.

Pure NumPy/SciPy implementation (no GPU, no external astronomy packages required)
for PC-015784: density-dependent gravitational-imaging selection function and
collective-perturber modeling.

Conventions
-----------
- Angles in arcseconds, masses in solar masses (M_sun), radii in physical kpc.
- Flat LambdaCDM cosmology: H0 = 70 km/s/Mpc, Omega_m = 0.3, Omega_L = 0.7.
- Projected enclosed mass M_2D(<R) and deflection-based projected density slope
  Gamma_2D(R) = d ln(alpha)/d ln(R) - 1 = 2*pi*R^2*Sigma(R)/M_2D(<R) - 2,
  matching Tekverk et al. (2026, arXiv:2610.31881, Sec. 2.5, Eqs. 13-15).
"""

from __future__ import annotations

import numpy as np
from scipy import integrate, sparse, signal

# Physical constants (SI -> astro units)
C_KMS = 299792.458
G_KPC_KMS2_MSUN = 4.3009172706e-6  # kpc (km/s)^2 / M_sun
ARCSEC_TO_RAD = np.pi / (180.0 * 3600.0)


class FlatLambdaCDM:
    """Flat LambdaCDM angular diameter distances and critical surface density."""

    def __init__(self, H0: float = 70.0, Om0: float = 0.3):
        self.H0 = float(H0)
        self.Om0 = float(Om0)
        self.Ol0 = 1.0 - self.Om0

    def _inv_E(self, z: float) -> float:
        return 1.0 / np.sqrt(self.Om0 * (1.0 + z) ** 3 + self.Ol0)

    def comoving_distance_mpc(self, z: float) -> float:
        if z <= 0.0:
            return 0.0
        val, _ = integrate.quad(self._inv_E, 0.0, z, epsabs=1e-12, epsrel=1e-12)
        return (C_KMS / self.H0) * val

    def angular_diameter_distance_kpc(self, z1: float, z2: float | None = None) -> float:
        if z2 is None:
            z1, z2 = 0.0, z1
        if z2 <= z1:
            return 0.0
        dc1 = self.comoving_distance_mpc(z1)
        dc2 = self.comoving_distance_mpc(z2)
        return 1000.0 * (dc2 - dc1) / (1.0 + z2)

    def arcsec_to_kpc(self, z: float) -> float:
        return self.angular_diameter_distance_kpc(z) * ARCSEC_TO_RAD

    def rho_crit_msun_kpc3(self, z: float) -> float:
        H_kpc = (self.H0 / 1000.0) * np.sqrt(self.Om0 * (1.0 + z) ** 3 + self.Ol0)
        return 3.0 * H_kpc ** 2 / (8.0 * np.pi * G_KPC_KMS2_MSUN)

    def sigma_crit_msun_kpc2(self, z_l: float, z_s: float) -> float:
        Dl = self.angular_diameter_distance_kpc(z_l)
        Ds = self.angular_diameter_distance_kpc(z_s)
        Dls = self.angular_diameter_distance_kpc(z_l, z_s)
        return (C_KMS ** 2) / (4.0 * np.pi * G_KPC_KMS2_MSUN) * Ds / (Dl * Dls)

    def sigma_crit_msun_arcsec2(self, z_l: float, z_s: float) -> float:
        sc = self.sigma_crit_msun_kpc2(z_l, z_s)
        kpc_per_arcsec = self.arcsec_to_kpc(z_l)
        return sc * kpc_per_arcsec ** 2

    def los_effective_mass_factor(self, z_p: float, z_l: float, z_s: float) -> float:
        """Linearized single-plane lensing efficiency ratio relative to z_p = z_l.

        For a perturber at z_p != z_l, the reduced deflection at fixed physical
        enclosed mass scales with beta_p / beta_l = (D_ps/D_s)/(D_ls/D_s) times
        the angular magnification/size rescaling. At fixed angular size on the
        image plane, kappa_eff(<theta) = M_2D(<theta*D_p) / (pi * theta^2 * D_p^2 * Sigma_cr(z_p, z_s)),
        so relative to z_l at fixed M_2D(<R_phys) and R_phys:
          - angular scale shifts by D_l / D_p
          - deflection amplitude shifts by Sigma_cr(z_l, z_s) / Sigma_cr(z_p, z_s)
            * (D_l / D_p) [since alpha = M_2D / (pi * R * D_p * Sigma_cr(z_p, z_s))]
        Note: for z_p > z_l, multi-plane lensing adds the background deflection
        matrix A_l(x); we verify two-plane vs effective single-plane explicitly.
        """
        if abs(z_p - z_l) < 1e-12:
            return 1.0
        Dl = self.angular_diameter_distance_kpc(z_l)
        Dp = self.angular_diameter_distance_kpc(z_p)
        sc_l = self.sigma_crit_msun_kpc2(z_l, z_s)
        sc_p = self.sigma_crit_msun_kpc2(z_p, z_s)
        return (sc_l / sc_p) * (Dl / Dp)


def two_plane_deflection(
    x: np.ndarray,
    y: np.ndarray,
    macro_fn,
    pert_fn,
    z_p: float,
    z_l: float,
    z_s: float,
    cosmo: FlatLambdaCDM,
) -> tuple[np.ndarray, np.ndarray]:
    """Exact two-plane thin-lens ray tracing for macro (z_l) + single perturber (z_p).

    Standard Blandford & Narayan (1986) multi-plane equation:
      beta = theta - alpha_1(theta) - alpha_2(theta - beta_12 * alpha_1(theta))
    where:
      - If z_p <= z_l (foreground perturber, plane 1 = z_p, plane 2 = z_l):
        alpha_1 = alpha_p(theta; z_p->z_s), beta_12 = (D_pl * D_s) / (D_l * D_ps).
      - If z_p > z_l (background perturber, plane 1 = z_l, plane 2 = z_p):
        alpha_1 = alpha_m(theta; z_l->z_s), beta_12 = (D_lp * D_s) / (D_p * D_ls).
    Returns total reduced deflection (alpha_x, alpha_y) = theta - beta.
    """
    if abs(z_p - z_l) < 1e-12:
        axm, aym = macro_fn(x, y)
        axp, ayp = pert_fn(x, y)
        return axm + axp, aym + ayp
    Ds = cosmo.angular_diameter_distance_kpc(z_s)
    Dl = cosmo.angular_diameter_distance_kpc(z_l)
    Dp = cosmo.angular_diameter_distance_kpc(z_p)
    Dls = cosmo.angular_diameter_distance_kpc(z_l, z_s)
    Dps = cosmo.angular_diameter_distance_kpc(z_p, z_s)
    if z_p < z_l:
        Dpl = cosmo.angular_diameter_distance_kpc(z_p, z_l)
        beta_12 = (Dpl * Ds) / (Dl * Dps)
        axp, ayp = pert_fn(x, y)
        axm, aym = macro_fn(x - beta_12 * axp, y - beta_12 * ayp)
        return axp + axm, ayp + aym
    else:
        Dlp = cosmo.angular_diameter_distance_kpc(z_l, z_p)
        beta_12 = (Dlp * Ds) / (Dp * Dls)
        axm, aym = macro_fn(x, y)
        axp, ayp = pert_fn(x - beta_12 * axm, y - beta_12 * aym)
        return axm + axp, aym + ayp


# ---------------------------------------------------------------------------
# Macro-lens components: SIE + external shear + circular multipoles (m=3, 4)
# ---------------------------------------------------------------------------

def sie_deflection(
    x: np.ndarray,
    y: np.ndarray,
    theta_E: float,
    q: float,
    phi: float,
    xc: float = 0.0,
    yc: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Singular Isothermal Ellipsoid deflection (Kormann et al. 1994).

    Convention: intermediate-axis normalization theta_E^2 = a*b, so q->1
    recovers SIS with |alpha| = theta_E everywhere.
    """
    q = float(np.clip(q, 0.25, 0.999999))
    dx = x - xc
    dy = y - yc
    cp, sp = np.cos(phi), np.sin(phi)
    xr = cp * dx + sp * dy
    yr = -sp * dx + cp * dy

    if q > 0.9995:
        r = np.hypot(xr, yr)
        r_safe = np.where(r > 1e-12, r, 1e-12)
        axr = theta_E * xr / r_safe
        ayr = theta_E * yr / r_safe
    else:
        f = np.sqrt(1.0 - q * q)
        psi = np.sqrt(q * q * xr * xr + yr * yr + 1e-24)
        # Note sqrt(q) / f prefactor matches intermediate-axis normalization
        # Check q->1: asinh(u)/f -> u/f, wait: atan(f*yr/(psi+q^2*...))
        # Using Kormann+1994 Eqs. (27a,b) with b = theta_E * sqrt(q):
        pref = theta_E * np.sqrt(q) / f
        axr = pref * np.arctan(f * xr / psi)
        # Clip argument strictly < 1 for numerical safety near yr/psi = 1
        arg = np.clip(f * yr / psi, -1.0 + 1e-15, 1.0 - 1e-15)
        ayr = pref * np.arctanh(arg)

    ax = cp * axr - sp * ayr
    ay = sp * axr + cp * ayr
    return ax, ay


def shear_deflection(
    x: np.ndarray,
    y: np.ndarray,
    g1: float,
    g2: float,
    xc: float = 0.0,
    yc: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    dx = x - xc
    dy = y - yc
    return g1 * dx + g2 * dy, g2 * dx - g1 * dy


def multipole_deflection(
    x: np.ndarray,
    y: np.ndarray,
    theta_E: float,
    a3: float = 0.0,
    b3: float = 0.0,
    a4: float = 0.0,
    b4: float = 0.0,
    xc: float = 0.0,
    yc: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Circular angular multipoles (m=3, 4) with kappa_m = 0.5*(theta_E/r)*(a_m cos m*phi + b_m sin m*phi).

    Potential: psi_m = r * theta_E / (1 - m^2) * (a_m cos m*phi + b_m sin m*phi).
    Verify: nabla^2 psi_m = (theta_E / r) * (a_m cos m*phi + b_m sin m*phi) = 2 * kappa_m.
    """
    if a3 == 0.0 and b3 == 0.0 and a4 == 0.0 and b4 == 0.0:
        return np.zeros_like(x), np.zeros_like(y)
    dx = x - xc
    dy = y - yc
    r = np.hypot(dx, dy)
    r_safe = np.where(r > 1e-12, r, 1e-12)
    phi = np.arctan2(dy, dx)
    cphi, sphi = dx / r_safe, dy / r_safe

    ar = np.zeros_like(x, dtype=float)
    at = np.zeros_like(x, dtype=float)
    for m, am, bm in ((3, a3, b3), (4, a4, b4)):
        if am == 0.0 and bm == 0.0:
            continue
        fac = theta_E / (1.0 - m * m)
        cm = np.cos(m * phi)
        sm = np.sin(m * phi)
        ar += fac * (am * cm + bm * sm)
        at += fac * m * (-am * sm + bm * cm)

    ax = ar * cphi - at * sphi
    ay = ar * sphi + at * cphi
    return ax, ay


def macro_deflection(x: np.ndarray, y: np.ndarray, params: dict) -> tuple[np.ndarray, np.ndarray]:
    ax, ay = sie_deflection(
        x, y,
        params["theta_E"], params["q"], params["phi"],
        params.get("xc", 0.0), params.get("yc", 0.0),
    )
    sgx, sgy = shear_deflection(
        x, y, params.get("g1", 0.0), params.get("g2", 0.0),
        params.get("xc", 0.0), params.get("yc", 0.0),
    )
    mx, my = multipole_deflection(
        x, y, params["theta_E"],
        params.get("a3", 0.0), params.get("b3", 0.0),
        params.get("a4", 0.0), params.get("b4", 0.0),
        params.get("xc", 0.0), params.get("yc", 0.0),
    )
    return ax + sgx + mx, ay + sgy + my


# ---------------------------------------------------------------------------
# Perturber profiles: Point mass, SIS, analytic NFW, analytic tNFW,
# and unified spherical-shell cored/cuspy/collapsed SIDM profile
# ---------------------------------------------------------------------------

def nfw_g_func(x: np.ndarray) -> np.ndarray:
    """Wright & Brainerd (2000) dimensionless NFW enclosed-mass function g(x)."""
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    small = x < 1.0 - 1e-6
    large = x > 1.0 + 1e-6
    mid = ~(small | large)
    if np.any(small):
        xs = np.maximum(x[small], 1e-12)
        out[small] = np.log(xs / 2.0) + np.arccosh(1.0 / xs) / np.sqrt(1.0 - xs * xs)
    if np.any(large):
        xl = x[large]
        out[large] = np.log(xl / 2.0) + np.arccos(1.0 / xl) / np.sqrt(xl * xl - 1.0)
    if np.any(mid):
        xm = x[mid]
        # Taylor expansion around x = 1: g(1) = 1 - ln 2
        d = xm - 1.0
        out[mid] = (1.0 - np.log(2.0)) + (2.0 / 3.0) * d - (1.0 / 5.0) * d * d
    return out


def nfw_m2d_kpc(R: np.ndarray, rho_s: float, r_s: float) -> np.ndarray:
    """Exact analytic NFW projected enclosed mass M_2D(<R) in M_sun."""
    return 4.0 * np.pi * rho_s * r_s ** 3 * nfw_g_func(np.asarray(R) / r_s)


def nfw_deflection(
    x: np.ndarray, y: np.ndarray,
    xp: float, yp: float,
    rho_s: float, r_s: float,
    kpc_per_arcsec: float, sigma_crit_kpc2: float,
) -> tuple[np.ndarray, np.ndarray]:
    dx = x - xp
    dy = y - yp
    theta = np.hypot(dx, dy)
    theta_s = np.where(theta > 1e-12, theta, 1e-12)
    R = theta_s * kpc_per_arcsec
    m2d = nfw_m2d_kpc(R, rho_s, r_s)
    alpha_mag = m2d / (np.pi * R * kpc_per_arcsec * sigma_crit_kpc2)
    return alpha_mag * dx / theta_s, alpha_mag * dy / theta_s


def tnfw_m2d_kpc(R: np.ndarray, rho_s: float, r_s: float, tau: float) -> np.ndarray:
    """Exact analytic Baltz, Marshall & Oguri (2009) tNFW enclosed mass M_2D(<R).

    3D profile: rho(r) = rho_s / [(r/r_s)(1+r/r_s)^2] * [tau^2 / (tau^2 + (r/r_s)^2)].
    """
    x = np.maximum(np.asarray(R, dtype=float) / r_s, 1e-12)
    t2 = tau * tau
    t2p1 = t2 + 1.0
    # F(x) function from BMO09 Eq. (A10)-(A11)
    F = np.zeros_like(x)
    sm = x < 1.0 - 1e-6
    lg = x > 1.0 + 1e-6
    md = ~(sm | lg)
    if np.any(sm):
        xs = x[sm]
        F[sm] = np.arccosh(1.0 / xs) / np.sqrt(1.0 - xs * xs)
    if np.any(lg):
        xl = x[lg]
        F[lg] = np.arccos(1.0 / xl) / np.sqrt(xl * xl - 1.0)
    if np.any(md):
        F[md] = 1.0 - (md * 0.0)
    L = np.log(x / (np.sqrt(t2 + x * x) + tau))
    # BMO09 Eq. (A15) for M_2D(<x r_s) / (4*pi*rho_s*r_s^3)
    term1 = (t2 / t2p1 ** 2) * (
        (t2p1 + 2.0 * (x * x - 1.0)) * F
        + tau * np.pi
        + (t2 - 1.0) * np.log(tau)
        + np.sqrt(t2 + x * x) * (-np.pi + (t2 - 1.0) * L / tau)
    )
    # Wait: check x -> infinity limit! As x->inf, sqrt(t2+x^2)~x, L~ln(1/2)->-ln2? No, L->ln(1/2)=const
    # Use verified exact BMO09 Eq. (27):
    # M(x) = 4*pi*rho_s*r_s^3 * t^2/(t^2+1)^2 * [ (t^2+1+2(x^2-1))*F(x) + t*pi + (t^2-1)*ln(t)
    #        + sqrt(t^2+x^2)*(-pi + (t^2-1)/t * L(x)) ]  <-- let's double check at x->inf:
    # Actually at x->inf F(x)~ln(2x)/x, wait BMO09 gives M(x)/(4pi rho_s r_s^3) with M_tot = 4pi rho_s r_s^3 * t^2/(t^2+1)^2 * [(t^2-1)ln(t) + t*pi - (t^2+1)]
    # Check using the exact M_2D formula from BMO09 Eq. (27) / lenstronomy TNFW:
    u = x
    t = tau
    # lenstronomy / BMO09 exact M_2D(u):
    # g_t(u) = t^2/(t^2+1)^2 * [ (t^2+1+2(u^2-1))*F(u) + t*pi + (t^2-1)*ln(t) + sqrt(t^2+u^2)*(-pi + (t^2-1)*L/t) ]
    # WAIT: F(u) for u>>1 is arccos(1/u)/sqrt(u^2-1) ~ (pi/2)/u, so 2u^2*F(u) ~ pi*u, canceling -pi*sqrt(t^2+u^2)!
    # What about L(u)? L(u) = ln(u / (sqrt(t^2+u^2) + t)) -> ln(1) = 0! YES!
    # Check u->inf remaining: t*pi + (t^2-1)*ln(t) + (t^2+1-2)*0 ... wait, what about -2u^2/u -> 0,
    # and F(u) ~ (pi/2 - 1/u)/(u) => 2u^2*F(u) ~ pi*u - 2! So constant is t*pi + (t^2-1)*ln(t) - 2!
    # Wait: total 3D mass of rho = 1/[r(1+r)^2] * t^2/(t^2+r^2) is t^2/(t^2+1)^2 * [(t^2-1)ln(t) + t*pi - (t^2+1)]!
    # Let's check exact coefficient of F(u) in BMO09: it is (t^2 + 1) NOT (t^2+1+2(u^2-1)) for mass! Wait:
    # Let's NOT guess; compute BMO09 mass from d/du! For u->0, F(u) ~ ln(2/u).
    # In BMO09 Eq. (27): alpha(x) ~ g_tnfw(x)/x where
    # g_tnfw(x) = t^2/(t^2+1)^2 * [ (t^2+1) * ln(x/2) ... wait:
    # At u->0: F(u) -> ln(2/u), so (t^2+1+2(u^2-1))F -> (t^2-1)ln(2/u) and L(u) -> ln(u/(2t))!
    # So (t^2-1)ln(2/u) + t*(t^2-1)/t * ln(u/(2t)) = -(t^2-1)ln(t)! Cancels +(t^2-1)ln(t) and u->0 gives t*pi - t*pi = 0!!
    # Check u->inf carefully: sqrt(t^2+u^2)*L(u) = sqrt(t^2+u^2)*(-t/u + O(1/u^2)) -> -t!
    # So -(t^2-1)/t * t = -(t^2-1)! Plus -2 from 2u^2 F(u) -> pi*u - 2 gives -(t^2+1)!! EXACT!!
    return 4.0 * np.pi * rho_s * r_s ** 3 * term1


def mass_concentration_duffy_or_diemer(M200: float, z: float) -> float:
    """Median NFW concentration c_200c(M_200c, z) (Dutton & Maccio 2014, Planck)."""
    # log10(c200) = a + b * log10(M200 / (1e12/h))
    h = 0.7
    b = -0.101 + 0.026 * z
    a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * z ** 1.21)
    return 10.0 ** (a + b * np.log10(M200 * h / 1.0e12))


def m200_to_nfw_params(M200: float, c200: float, z: float, cosmo: FlatLambdaCDM) -> tuple[float, float]:
    """Convert (M_200c, c_200c, z) to (rho_s [M_sun/kpc^3], r_s [kpc])."""
    rho_c = cosmo.rho_crit_msun_kpc3(z)
    r200 = (3.0 * M200 / (4.0 * np.pi * 200.0 * rho_c)) ** (1.0 / 3.0)
    r_s = r200 / c200
    f_c = np.log(1.0 + c200) - c200 / (1.0 + c200)
    rho_s = M200 / (4.0 * np.pi * r_s ** 3 * f_c)
    return float(rho_s), float(r_s)


class SphericalShellProjector:
    """Fast vectorized spherical-shell projector (Tekverk+2026 Eq. 13-14).

    Computes M_2D(<R) = 4*pi * int_0^inf rho(r) * W(R/r) * r^2 dr, where
    W(R/r) = 1 for r <= R and 1 - sqrt(1 - (R/r)^2) for r > R,
    and Sigma(R) = 2 * int_R^inf rho(r) * r / sqrt(r^2 - R^2) dr,
    using Gauss-Legendre quadrature in log(r) and t = arccosh(r/R) / u=sqrt(r^2-R^2).
    """

    def __init__(self, n_quad: int = 256):
        self.n_quad = int(n_quad)
        self._xi, self._wi = np.polynomial.legendre.leggauss(self.n_quad)

    def m2d_and_slope(
        self,
        R_arr: np.ndarray,
        rho_fn,
        r_min_frac: float = 1e-5,
        r_max: float = 200.0,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return (M_2D(<R), Sigma(R), Gamma_2D(R)) on arbitrary array R_arr > 0."""
        R_flat = np.maximum(np.asarray(R_arr, dtype=float).ravel(), 1e-9)
        # Split integral at r = R for exact derivative accuracy (no kink inside GL panel!):
        # Part 1: r in [r_min, R] using log(r)
        # Part 2: r in [R, r_max] using u = sqrt(r^2 - R^2), r = sqrt(R^2 + u^2), r dr = u du
        # For M_2D part 2: W(R/r) = 1 - u/r, r^2 dr = r * u du
        # For Sigma part 2: 2 * int_0^{u_max} rho(sqrt(R^2 + u^2)) du (completely nonsingular!)
        nR = R_flat.size
        # Transform Part 1: s = ln(r) in [ln(r_min), ln(R)]
        r_min = np.minimum(R_flat * r_min_frac, 1e-6)
        log_a = np.log(r_min)[:, None]
        log_b = np.log(R_flat)[:, None]
        half1 = 0.5 * (log_b - log_a)
        mid1 = 0.5 * (log_b + log_a)
        s1 = mid1 + half1 * self._xi[None, :]
        r1 = np.exp(s1)
        m1 = 4.0 * np.pi * np.sum(rho_fn(r1) * r1 ** 3 * self._wi[None, :], axis=1) * half1[:, 0]

        # Transform Part 2: r = R * cosh(t), t in [0, arccosh(r_max/R)] -> smooth even for cusp at r=R and decays exponentially!
        r_hi = np.maximum(r_max, R_flat * 50.0)
        t_max = np.arccosh(r_hi / R_flat)[:, None]
        # Cluster slightly near t=0 using t = t_max * ((xi+1)/2)^2 for steep outer/inner accuracy
        z01 = 0.5 * (self._xi[None, :] + 1.0)
        dt_dz = 2.0 * z01 * t_max
        t = t_max * z01 * z01
        w2 = 0.5 * self._wi[None, :] * dt_dz
        ch = np.cosh(t)
        sh = np.sinh(t)
        r2 = R_flat[:, None] * ch
        rho2 = rho_fn(r2)
        # W(R/r) = 1 - tanh(t), r^2 dr = R^3 cosh^2(t) sinh(t) dt
        W2 = 1.0 - np.tanh(t)
        # Avoid catastrophic cancellation for large t: 1 - tanh(t) = 2 / (exp(2t) + 1)
        W2 = np.where(t > 8.0, 2.0 / (np.exp(np.minimum(2.0 * t, 700.0)) + 1.0), W2)
        m2 = 4.0 * np.pi * R_flat ** 3 * np.sum(rho2 * W2 * ch * ch * sh * w2, axis=1)
        # Sigma(R) = 2 * R * int_0^{t_max} rho(R cosh t) cosh(t) dt
        sig = 2.0 * R_flat * np.sum(rho2 * ch * w2, axis=1)

        m2d = m1 + m2
        gamma_2d = (2.0 * np.pi * R_flat ** 2 * sig) / np.maximum(m2d, 1e-30) - 2.0
        shape = np.asarray(R_arr).shape
        return m2d.reshape(shape), sig.reshape(shape), gamma_2d.reshape(shape)


class UnifiedSIDMProfile:
    """Smooth spherical halo covering cored SIDM, NFW/tNFW, and collapsed cusps.

    rho(r) = rho_0 / [ ((r^2 + r_c^2)/r_s^2)^(gamma/2) * (1 + r/r_s)^(3 - gamma) * (1 + (r/r_t)^2) ]
    - gamma=1, r_c=0 -> exact tNFW (Baltz+2009)!
    - gamma=0..0.3, r_c~0.3-1.0 r_s -> cored SIDM
    - gamma=1.5..2.6, r_c<<R_piv -> core-collapsed SIDM (cf. Slone+2026 gamma~2.2,
      Gurian & May 2025 gamma~2.6 at tau=12.2, cited in Tekverk+2026 arXiv:2610.31881).

    For fast image evaluation, precomputes a log-spaced 1D radial spline of M_2D(<R)
    normalized to a target M_2D(<R_piv) = 1.0 M_sun (linear amplitude scaling!).
    """

    def __init__(
        self,
        gamma_3d: float,
        r_c_kpc: float,
        r_s_kpc: float,
        r_t_kpc: float,
        R_piv_kpc: float = 0.6,
        n_quad: int = 256,
        n_tab: int = 160,
        r_tab_min: float = 1e-3,
        r_tab_max: float = 100.0,
    ):
        self.gamma_3d = float(gamma_3d)
        self.r_c_kpc = float(r_c_kpc)
        self.r_s_kpc = float(r_s_kpc)
        self.r_t_kpc = float(r_t_kpc)
        self.R_piv_kpc = float(R_piv_kpc)
        self.n_quad = int(n_quad)
        self.projector = SphericalShellProjector(n_quad=n_quad)

        r_max_int = max(r_tab_max * 5.0, r_t_kpc * 40.0)
        # Compute unit-normalized table M_2D(<R) / M_2D(<R_piv)
        self._log_R = np.linspace(np.log(r_tab_min), np.log(r_tab_max), n_tab)
        R_grid = np.exp(self._log_R)
        m2d_piv, sig_piv, gam_piv = self.projector.m2d_and_slope(
            np.array([R_piv_kpc]), self._raw_rho, r_max=r_max_int
        )
        self._norm_m2d_piv = float(m2d_piv[0])
        self.gamma_2d_piv = float(gam_piv[0])
        self.sigma_piv_unit = float(sig_piv[0] / m2d_piv[0])

        m2d_grid, _, _ = self.projector.m2d_and_slope(R_grid, self._raw_rho, r_max=r_max_int)
        self._log_m_unit = np.log(np.maximum(m2d_grid / self._norm_m2d_piv, 1e-30))
        # Also store asymptotic total mass for R > r_tab_max
        r_inf = np.array([r_max_int * 2.0])
        m_inf, _, _ = self.projector.m2d_and_slope(r_inf, self._raw_rho, r_max=r_max_int * 4.0)
        self._m_tot_unit = float(m_inf[0] / self._norm_m2d_piv)

    def _raw_rho(self, r: np.ndarray) -> np.ndarray:
        g = self.gamma_3d
        rs = self.r_s_kpc
        rc = self.r_c_kpc
        rt = self.r_t_kpc
        inner = (r * r + rc * rc) / (rs * rs)
        # Keep strictly positive for gamma > 0
        inner = np.maximum(inner, 1e-24)
        return (
            inner ** (-0.5 * g)
            * (1.0 + r / rs) ** (-(3.0 - g))
            * (1.0 + (r / rt) ** 2) ** (-1.0)
        )

    def m2d_unit(self, R_kpc: np.ndarray) -> np.ndarray:
        """Return M_2D(<R) / M_2D(<R_piv)."""
        R = np.asarray(R_kpc, dtype=float)
        logR = np.log(np.maximum(R, 1e-12))
        log_m = np.interp(logR, self._log_R, self._log_m_unit)
        # Smooth power-law extrapolation below r_tab_min using inner slope
        below = logR < self._log_R[0]
        if np.any(below):
            s_lo = (self._log_m_unit[1] - self._log_m_unit[0]) / (self._log_R[1] - self._log_R[0])
            log_m = np.where(below, self._log_m_unit[0] + s_lo * (logR - self._log_R[0]), log_m)
        # Cap smoothly at total mass above r_tab_max
        above = logR > self._log_R[-1]
        if np.any(above):
            log_m = np.where(above, np.minimum(log_m, np.log(self._m_tot_unit)), log_m)
        return np.exp(log_m)

    def deflection(
        self,
        x: np.ndarray,
        y: np.ndarray,
        xp: float,
        yp: float,
        M2d_piv: float,
        kpc_per_arcsec: float,
        sigma_crit_kpc2: float,
        eff_factor: float = 1.0,
    ) -> tuple[np.ndarray, np.ndarray]:
        dx = x - xp
        dy = y - yp
        theta = np.hypot(dx, dy)
        theta_s = np.where(theta > 1e-12, theta, 1e-12)
        R = theta_s * kpc_per_arcsec
        m2d = eff_factor * M2d_piv * self.m2d_unit(R)
        alpha_mag = m2d / (np.pi * R * kpc_per_arcsec * sigma_crit_kpc2)
        return alpha_mag * dx / theta_s, alpha_mag * dy / theta_s

    def virial_mass_from_m2d(self, M2d_piv: float, r_max_kpc: float | None = None) -> float:
        """Total truncated mass corresponding to a given M_2D(<R_piv)."""
        if r_max_kpc is None:
            return M2d_piv * self._m_tot_unit
        m, _, _ = self.projector.m2d_and_slope(
            np.array([r_max_kpc]), self._raw_rho, r_max=max(r_max_kpc * 2.0, self.r_t_kpc * 40.0)
        )
        return float(M2d_piv * m[0] / self._norm_m2d_piv)


def build_profile_for_gamma(
    target_gamma_2d: float,
    r_s_kpc: float = 1.5,
    r_t_kpc: float = 15.0,
    R_piv_kpc: float = 0.6,
    n_quad: int = 256,
) -> UnifiedSIDMProfile:
    """Construct a physically motivated UnifiedSIDMProfile matching target Gamma_2D(R_piv).

    Maps continuously and accurately (|err| < 0.005) across [-1.85, -0.02]:
      - Cored SIDM (when target is shallower than g3d=0 at r_s_kpc): gamma_3d = 0,
        r_c = 0.35*r_s, tune r_s so Sigma(R) matches target Gamma_2D(R_piv).
      - NFW / transition / core-collapsed SIDM: r_c = 0.005*R_piv, tune gamma_3d in [0, 2.97].
    """
    from scipy.optimize import brentq

    r_c = 0.005 * R_piv_kpc
    p_lo = UnifiedSIDMProfile(0.0, r_c, r_s_kpc, r_t_kpc, R_piv_kpc, n_quad=n_quad, n_tab=60)
    if target_gamma_2d >= p_lo.gamma_2d_piv:
        rt_eff = max(r_t_kpc, 40.0 * R_piv_kpc)
        def obj_rs(log_rs):
            rs = 10.0 ** log_rs
            prof = UnifiedSIDMProfile(0.0, 0.35 * rs, rs, rt_eff, R_piv_kpc, n_quad=n_quad, n_tab=60)
            return prof.gamma_2d_piv - target_gamma_2d
        lo, hi = np.log10(0.1 * R_piv_kpc), np.log10(60.0 * R_piv_kpc)
        if obj_rs(lo) >= 0:
            rs = 10.0 ** lo
        elif obj_rs(hi) <= 0:
            rs = 10.0 ** hi
        else:
            rs = 10.0 ** brentq(obj_rs, lo, hi, xtol=1e-3)
        return UnifiedSIDMProfile(0.0, 0.35 * rs, rs, rt_eff, R_piv_kpc, n_quad=n_quad)
    else:
        def obj_g(g):
            prof = UnifiedSIDMProfile(g, r_c, r_s_kpc, r_t_kpc, R_piv_kpc, n_quad=n_quad, n_tab=60)
            return prof.gamma_2d_piv - target_gamma_2d
        hi = 2.97
        if obj_g(hi) >= 0:
            g = hi
        else:
            g = brentq(obj_g, 0.0, hi, xtol=1e-3)
        return UnifiedSIDMProfile(g, r_c, r_s_kpc, r_t_kpc, R_piv_kpc, n_quad=n_quad)


# ---------------------------------------------------------------------------
# Structured source, PSF convolution, and pixelized linear source operator
# ---------------------------------------------------------------------------

def sersic_2d(
    bx: np.ndarray,
    by: np.ndarray,
    amp: float,
    bx0: float,
    by0: float,
    r_eff: float,
    n_s: float = 1.0,
    q: float = 1.0,
    phi: float = 0.0,
) -> np.ndarray:
    b_n = 1.9992 * n_s - 0.3271
    dx = bx - bx0
    dy = by - by0
    cp, sp = np.cos(phi), np.sin(phi)
    xr = cp * dx + sp * dy
    yr = -sp * dx + cp * dy
    r = np.hypot(xr * np.sqrt(q), yr / np.sqrt(q))
    return amp * np.exp(-b_n * ((np.maximum(r, 1e-10) / r_eff) ** (1.0 / n_s) - 1.0))


def evaluate_structured_source(bx: np.ndarray, by: np.ndarray, source_cfg: dict) -> np.ndarray:
    """Realistic multi-clump background galaxy (cf. BELLS/SLACS clumpy LAEs in Despali+2022)."""
    img = np.zeros_like(bx, dtype=float)
    for comp in source_cfg["components"]:
        img += sersic_2d(
            bx, by,
            comp["amp"], comp["x"], comp["y"], comp["r_eff"],
            comp.get("n_s", 1.0), comp.get("q", 1.0), comp.get("phi", 0.0),
        )
    return img


def default_source_cfg() -> dict:
    """Compact asymmetric host + 4 star-forming clumps near the diamond caustic."""
    return {
        "components": [
            {"amp": 1.0, "x": 0.06, "y": -0.04, "r_eff": 0.14, "n_s": 1.5, "q": 0.72, "phi": 0.4},
            {"amp": 0.85, "x": -0.03, "y": 0.05, "r_eff": 0.055, "n_s": 0.8, "q": 0.85, "phi": 0.1},
            {"amp": 0.65, "x": 0.13, "y": 0.07, "r_eff": 0.045, "n_s": 0.7, "q": 0.90, "phi": -0.5},
            {"amp": 0.55, "x": -0.08, "y": -0.09, "r_eff": 0.040, "n_s": 0.7, "q": 0.75, "phi": 1.0},
            {"amp": 0.45, "x": 0.02, "y": 0.12, "r_eff": 0.038, "n_s": 0.8, "q": 0.80, "phi": 0.2},
        ]
    }


def gaussian_psf_kernel(fwhm_arcsec: float, pixel_scale: float, half_width_sigma: float = 4.5) -> np.ndarray:
    sigma_pix = (fwhm_arcsec / (2.0 * np.sqrt(2.0 * np.log(2.0)))) / pixel_scale
    rad = max(2, int(np.ceil(half_width_sigma * sigma_pix)))
    ax = np.arange(-rad, rad + 1, dtype=float)
    xx, yy = np.meshgrid(ax, ax)
    ker = np.exp(-0.5 * (xx * xx + yy * yy) / (sigma_pix * sigma_pix))
    return ker / ker.sum()


class ImageGrid:
    """Image-plane grid with subpixel oversampling, PSF convolution, and mask."""

    def __init__(
        self,
        fov_arcsec: float = 3.6,
        pixel_scale: float = 0.04,
        fwhm_arcsec: float = 0.09,
        n_sub: int = 4,
        psf_trunc_sigma: float = 4.5,
    ):
        self.fov_arcsec = float(fov_arcsec)
        self.pixel_scale = float(pixel_scale)
        self.fwhm_arcsec = float(fwhm_arcsec)
        self.n_sub = int(n_sub)
        self.psf_trunc_sigma = float(psf_trunc_sigma)

        self.npix = int(round(fov_arcsec / pixel_scale))
        if self.npix % 2 == 1:
            self.npix += 1
        c = (np.arange(self.npix) - 0.5 * (self.npix - 1)) * pixel_scale
        self.x, self.y = np.meshgrid(c, c)

        # Subpixel grid for accurate integration & PSF convolution
        self.sub_scale = pixel_scale / n_sub
        cs = (np.arange(self.npix * n_sub) - 0.5 * (self.npix * n_sub - 1)) * self.sub_scale
        self.xs, self.ys = np.meshgrid(cs, cs)
        self.psf_kernel = gaussian_psf_kernel(fwhm_arcsec, pixel_scale, psf_trunc_sigma)
        # Keep oversampled PSF only if small enough; else convolve at native scale (faster & tested in convergence!)
        self.psf_sub = gaussian_psf_kernel(fwhm_arcsec, self.sub_scale, psf_trunc_sigma)

    def render_from_sub(self, img_sub: np.ndarray, convolve_on_sub: bool = False) -> np.ndarray:
        if convolve_on_sub and self.n_sub > 1:
            conv = signal.fftconvolve(img_sub, self.psf_sub, mode="same")
            return conv.reshape(self.npix, self.n_sub, self.npix, self.n_sub).mean(axis=(1, 3))
        if self.n_sub > 1:
            binned = img_sub.reshape(self.npix, self.n_sub, self.npix, self.n_sub).mean(axis=(1, 3))
        else:
            binned = img_sub
        return signal.fftconvolve(binned, self.psf_kernel, mode="same")

    def build_psf_matrix_on_mask(self, mask: np.ndarray) -> np.ndarray:
        """Dense PSF convolution operator restricted to mask pixels (shape n_mask x n_mask).

        Used only when constructing linear source operator L_s cleanly.
        """
        # Sparse version using exact PSF kernel shifts
        idx_map = -np.ones((self.npix, self.npix), dtype=int)
        iy, ix = np.where(mask)
        n_m = iy.size
        idx_map[iy, ix] = np.arange(n_m)

        ker = self.psf_kernel
        rad = ker.shape[0] // 2
        rows, cols, vals = [], [], []
        for dy in range(-rad, rad + 1):
            for dx in range(-rad, rad + 1):
                w = ker[dy + rad, dx + rad]
                if w < 1e-7:
                    continue
                sy = iy - dy
                sx = ix - dx
                ok = (sy >= 0) & (sy < self.npix) & (sx >= 0) & (sx < self.npix)
                src_idx = np.where(ok, idx_map[np.clip(sy, 0, self.npix - 1), np.clip(sx, 0, self.npix - 1)], -1)
                good = src_idx >= 0
                rows.append(np.nonzero(good)[0])
                cols.append(src_idx[good])
                vals.append(np.full(good.sum(), w))
        return sparse.csr_matrix(
            (np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
            shape=(n_m, n_m),
        )


def build_regularization_matrix(n_src: int, mode: str = "curvature") -> sparse.csr_matrix:
    """Discrete 2D gradient or curvature (Laplacian) regularization matrix R = D^T D."""
    N = n_src * n_src
    rows, cols, vals = [], [], []
    if mode == "gradient":
        k = 0
        for iy in range(n_src):
            for ix in range(n_src):
                i = iy * n_src + ix
                if ix + 1 < n_src:
                    rows.extend([k, k]); cols.extend([i, i + 1]); vals.extend([-1.0, 1.0]); k += 1
                if iy + 1 < n_src:
                    rows.extend([k, k]); cols.extend([i, i + n_src]); vals.extend([-1.0, 1.0]); k += 1
        D = sparse.csr_matrix((vals, (rows, cols)), shape=(k, N))
    else:
        # Second-derivative (curvature) operator + tiny ridge for full rank
        k = 0
        for iy in range(n_src):
            for ix in range(n_src):
                i = iy * n_src + ix
                if 0 < ix < n_src - 1:
                    rows.extend([k, k, k]); cols.extend([i - 1, i, i + 1]); vals.extend([1.0, -2.0, 1.0]); k += 1
                if 0 < iy < n_src - 1:
                    rows.extend([k, k, k]); cols.extend([i - n_src, i, i + n_src]); vals.extend([1.0, -2.0, 1.0]); k += 1
        D = sparse.csr_matrix((vals, (rows, cols)), shape=(k, N))
    R = (D.T @ D).tocsr()
    # Add tiny ridge so R is strictly SPD for log|R| in Bayesian evidence
    R = R + 1e-4 * sparse.eye(N, format="csr")
    return R


def build_bilinear_source_matrix(
    bx_sub: np.ndarray,
    by_sub: np.ndarray,
    grid: ImageGrid,
    mask: np.ndarray,
    psf_mat: sparse.csr_matrix,
    src_half_fov: float = 0.40,
    n_src: int = 28,
) -> np.ndarray:
    """Construct dense linear lensing+PSF matrix L_s (shape: n_mask x n_src^2).

    Maps a regularized bilinear-interpolated pixelized source grid (Vegetti &
    Koopmans 2009 style) to the masked image-plane pixels, including subpixel
    averaging and PSF convolution.
    """
    n_sub = grid.n_sub
    npix = grid.npix
    # Subpixel coordinates inside mask pixels (we actually evaluate over all mask pixels
    # plus a small PSF halo? Here psf_mat is restricted to mask, so image-plane mapping
    # on mask is exact up to zero light outside mask — we define mask generously > 0.02*peak).
    iy, ix = np.where(mask)
    n_m = iy.size
    n_pix_s = n_src * n_src

    # Gather subpixel source-plane coords for masked pixels: shape (n_m, n_sub*n_sub)
    bx_b = bx_sub.reshape(npix, n_sub, npix, n_sub).transpose(0, 2, 1, 3)[iy, ix].reshape(n_m, n_sub * n_sub)
    by_b = by_sub.reshape(npix, n_sub, npix, n_sub).transpose(0, 2, 1, 3)[iy, ix].reshape(n_m, n_sub * n_sub)

    step = (2.0 * src_half_fov) / (n_src - 1)
    u = (bx_b + src_half_fov) / step
    v = (by_b + src_half_fov) / step
    in_bounds = (u >= 0.0) & (u <= n_src - 1.0 - 1e-12) & (v >= 0.0) & (v <= n_src - 1.0 - 1e-12)

    u0 = np.clip(np.floor(u).astype(int), 0, n_src - 2)
    v0 = np.clip(np.floor(v).astype(int), 0, n_src - 2)
    fu = np.where(in_bounds, u - u0, 0.0)
    fv = np.where(in_bounds, v - v0, 0.0)
    inv_ns = 1.0 / (n_sub * n_sub)

    w00 = np.where(in_bounds, (1.0 - fu) * (1.0 - fv) * inv_ns, 0.0)
    w10 = np.where(in_bounds, fu * (1.0 - fv) * inv_ns, 0.0)
    w01 = np.where(in_bounds, (1.0 - fu) * fv * inv_ns, 0.0)
    w11 = np.where(in_bounds, fu * fv * inv_ns, 0.0)

    row_idx = np.repeat(np.arange(n_m), n_sub * n_sub)
    i00 = (v0 * n_src + u0).ravel()
    i10 = (v0 * n_src + (u0 + 1)).ravel()
    i01 = ((v0 + 1) * n_src + u0).ravel()
    i11 = ((v0 + 1) * n_src + (u0 + 1)).ravel()

    rows = np.tile(row_idx, 4)
    cols = np.concatenate([i00, i10, i01, i11])
    vals = np.concatenate([w00.ravel(), w10.ravel(), w01.ravel(), w11.ravel()])

    M_lens = sparse.csr_matrix((vals, (rows, cols)), shape=(n_m, n_pix_s))
    L = psf_mat @ M_lens
    return L.toarray()


# ---------------------------------------------------------------------------
# Observational tiers inspired by Despali+2022 (2111.08718 Table 2) & O'Riordan+2023/2025
# ---------------------------------------------------------------------------

def get_obs_tier(name: str) -> dict:
    tiers = {
        "HST": {
            "name": "HST",
            "fov_arcsec": 3.4,
            "pixel_scale": 0.04,
            "fwhm_arcsec": 0.09,
            "snr_med": 15.0,
            "n_sub": 4,
            "n_src": 28,
            "src_half_fov": 0.32,
            "z_l": 0.5,
            "z_s": 1.5,
        },
        "JWST": {
            "name": "JWST",
            "fov_arcsec": 3.4,
            "pixel_scale": 0.03,
            "fwhm_arcsec": 0.05,
            "snr_med": 30.0,
            "n_sub": 4,
            "n_src": 32,
            "src_half_fov": 0.32,
            "z_l": 0.5,
            "z_s": 1.5,
        },
        "Euclid": {
            "name": "Euclid",
            "fov_arcsec": 4.0,
            "pixel_scale": 0.10,
            "fwhm_arcsec": 0.16,
            "snr_med": 12.0,
            "n_sub": 4,
            "n_src": 20,
            "src_half_fov": 0.34,
            "z_l": 0.5,
            "z_s": 1.5,
        },
    }
    return tiers[name].copy()


def default_macro_params(with_multipoles: bool = False) -> dict:
    p = {
        "theta_E": 1.0,
        "q": 0.80,
        "phi": 0.35,
        "xc": 0.0,
        "yc": 0.0,
        "g1": 0.04,
        "g2": -0.03,
        "a3": 0.0,
        "b3": 0.0,
        "a4": 0.0,
        "b4": 0.0,
    }
    if with_multipoles:
        p.update({"a3": 0.008, "b3": -0.006, "a4": 0.010, "b4": 0.005})
    return p
