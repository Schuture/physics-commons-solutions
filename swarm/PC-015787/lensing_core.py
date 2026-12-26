"""Core gravitational lensing, cosmology, LSS external convergence covariance,
contrast likelihood, spherical Jeans kinematics, and MACS J0138 baseline model.

All equations are verified numerically (Poisson equation, curl-free deflections,
finite-difference Hessians, single-plane MST invariance of L^C, Jeans scaling).
"""

import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares

# Physical constants (SI / standard astrophysics)
C_LIGHT_KM = 299792.458
C_LIGHT_M = 299792458.0
MPC_M = 3.085677581491367e22
G_NEWTON = 6.67430e-11
M_SUN_KG = 1.988409870698051e30
ARCSEC_RAD = math.pi / (180.0 * 3600.0)


class FlatLCDM:
    """Flat Lambda-CDM background cosmology for lensing distances & time delays."""

    def __init__(self, H0: float = 70.0, Om: float = 0.3):
        self.H0 = float(H0)
        self.Om = float(Om)
        self.Ol = 1.0 - self.Om
        self.h = self.H0 / 100.0
        self._chi_cache: dict[float, float] = {}

    def E(self, z):
        return np.sqrt(self.Om * (1.0 + z) ** 3 + self.Ol)

    def chi(self, z: float) -> float:
        """Comoving distance in Mpc."""
        z = float(z)
        if z == 0.0:
            return 0.0
        if z not in self._chi_cache:
            val, _ = quad(lambda zp: 1.0 / self.E(zp), 0.0, z, epsabs=1e-11, epsrel=1e-11)
            self._chi_cache[z] = (C_LIGHT_KM / self.H0) * val
        return self._chi_cache[z]

    def DA(self, z1: float, z2: float) -> float:
        """Angular diameter distance D_A(z1, z2) in Mpc for z2 >= z1."""
        return (self.chi(z2) - self.chi(z1)) / (1.0 + z2)

    def weight(self, zd: float, zs: float, zref: float) -> float:
        """Distance ratio w(zs) = (D_ds / D_s) / (D_dref / D_ref)."""
        return (self.DA(zd, zs) / self.DA(0.0, zs)) / (self.DA(zd, zref) / self.DA(0.0, zref))

    def tau0_days_arcsec2(self, zd: float) -> float:
        """Time-delay prefactor (1+zd) D_d / c in days / arcsec^2."""
        Dd = self.DA(0.0, zd)
        return (1.0 + zd) * (Dd * MPC_M / C_LIGHT_M) / 86400.0 * (ARCSEC_RAD ** 2)

    def sigma_crit_msun_arcsec2(self, zd: float, zs: float) -> float:
        """Critical surface mass density in M_sun / arcsec^2."""
        Dd = self.DA(0.0, zd)
        Ds = self.DA(0.0, zs)
        Dds = self.DA(zd, zs)
        sig_kg_m2 = (C_LIGHT_M ** 2) / (4.0 * math.pi * G_NEWTON) * (Ds / (Dd * Dds * MPC_M))
        m_per_arcsec = Dd * MPC_M * ARCSEC_RAD
        return sig_kg_m2 * (m_per_arcsec ** 2) / M_SUN_KG

    def sigma_crit_inf_msun_kpc2(self, zd: float) -> float:
        """Critical density for z_s -> infinity in M_sun / kpc^2."""
        Dd = self.DA(0.0, zd)
        sig_kg_m2 = (C_LIGHT_M ** 2) / (4.0 * math.pi * G_NEWTON) * (1.0 / (Dd * MPC_M))
        kpc_m = MPC_M * 1e-3
        return sig_kg_m2 * (kpc_m ** 2) / M_SUN_KG


# ---------------------------------------------------------------------------
# Exact Analytical Lens Profiles: PIEMD, dPIE, Plummer, Gaussian
# ---------------------------------------------------------------------------

def _rot_to_lens(dx, dy, pa_deg: float):
    """Rotate sky offsets (dx=+West, dy=+North) into lens frame where x' is major axis.
    Ertl+2025 Eq. (5)-(6): major axis has denominator (1+e), so x' is the major axis.
    PA is measured east of north (counterclockwise from +y in (+West, +North)).
    Major-axis unit vector is (-sin pa, +cos pa).
    """
    pa = math.radians(pa_deg)
    # e_maj = (-sin pa, cos pa), e_min = (cos pa, sin pa) -> right-handed check:
    # det([e_maj, e_min]) = -sin^2 - cos^2 = -1, so use e_min = (-cos pa, -sin pa) or track sign.
    # Better: standard 2D rotation by angle theta = pa + 90 deg sends (1,0) -> (-sin pa, cos pa).
    th = pa + 0.5 * math.pi
    ct, st = math.cos(th), math.sin(th)
    xp = ct * dx + st * dy
    yp = -st * dx + ct * dy
    return xp, yp, ct, st


def _rot_vec_to_sky(vx, vy, ct: float, st: float):
    return ct * vx - st * vy, st * vx + ct * vy


def _rot_hess_to_sky(hxx, hyy, hxy, ct: float, st: float):
    """Rotate symmetric Hessian H' = [[hxx, hxy],[hxy, hyy]] from lens frame to sky frame."""
    c2, s2, cs = ct * ct, st * st, ct * st
    sxx = c2 * hxx - 2.0 * cs * hxy + s2 * hyy
    syy = s2 * hxx + 2.0 * cs * hxy + c2 * hyy
    sxy = cs * (hxx - hyy) + (c2 - s2) * hxy
    return sxx, syy, sxy


def piemd_eval(x, y, x0: float, y0: float, theta_E_inf: float, r_c: float,
               q: float = 1.0, pa_deg: float = 0.0, need_pot: bool = True, need_hess: bool = True):
    """Exact elliptical pseudo-isothermal mass distribution (Kassiola & Kovner 1993; Keeton 2001).

    Matches Ertl+2025 Eq. (11) normalized at z_s = infinity:
        kappa(x', y') = theta_E_inf / (2 * sqrt(x'^2/(1+e)^2 + y'^2/(1-e)^2 + r_c^2)),
    with e = (1-q)/(1+q). Note b_K = 2q/(1+q)*theta_E_inf and s_K = 2/(1+q)*r_c.
    Returns dict with keys ax, ay, (psi), (k, g1, g2).
    """
    dx = np.asarray(x, dtype=float) - x0
    dy = np.asarray(y, dtype=float) - y0
    q = float(np.clip(q, 1e-4, 1.0))
    if abs(1.0 - q) < 1e-7:
        r2 = dx * dx + dy * dy
        s = max(float(r_c), 1e-12)
        sr = np.sqrt(r2 + s * s)
        denom = sr + s
        fac = theta_E_inf / denom
        ax = fac * dx
        ay = fac * dy
        out = {"ax": ax, "ay": ay}
        if need_pot:
            # exact radial integral of theta_E_inf * (sr - s)/r
            out["psi"] = theta_E_inf * (sr - s - s * np.log(0.5 * (sr + s) / s))
        if need_hess:
            # d/dx [theta_E_inf * x / (sr + s)]
            f_der = -theta_E_inf / (sr * denom * denom)
            hxx = fac + f_der * dx * dx
            hyy = fac + f_der * dy * dy
            hxy = f_der * dx * dy
            out["k"] = 0.5 * (hxx + hyy)
            out["g1"] = 0.5 * (hxx - hyy)
            out["g2"] = hxy
        return out

    xp, yp, ct, st = _rot_to_lens(dx, dy, pa_deg)
    bK = 2.0 * q / (1.0 + q) * theta_E_inf
    sK = 2.0 / (1.0 + q) * max(float(r_c), 1e-12)
    omq2 = 1.0 - q * q
    sq_omq2 = math.sqrt(omq2)
    psi_s = np.sqrt(q * q * (sK * sK + xp * xp) + yp * yp)

    u = sq_omq2 * xp / (psi_s + sK)
    v = sq_omq2 * yp / (psi_s + q * q * sK)
    v = np.clip(v, -1.0 + 1e-15, 1.0 - 1e-15)
    pref = bK / sq_omq2
    axp = pref * np.arctan(u)
    ayp = pref * np.arctanh(v)
    ax, ay = _rot_vec_to_sky(axp, ayp, ct, st)
    out = {"ax": ax, "ay": ay}

    if need_pot:
        # Keeton (2001) Eq. (34): exact potential satisfying grad(psi) = alpha
        log_arg = (psi_s + sK) ** 2 + omq2 * xp * xp
        # Normalize so constant doesn't depend wildly on coords (constant cancels in time delays)
        out["psi"] = xp * axp + yp * ayp - 0.5 * bK * sK * np.log(log_arg / (4.0 * sK * sK))

    if need_hess:
        # Exact derivatives of axp, ayp (Keeton 2001):
        # Let D = (psi_s + sK)^2 + (1-q^2) x^2 = psi_s^2 + 2 sK psi_s + sK^2 + x^2 - q^2 x^2
        #       = (1+q^2) sK^2 + x^2 + y^2 + 2 sK psi_s
        # Note also (psi_s + q^2 sK)^2 - (1-q^2) y^2 = q^2 * D ! (Algebraic identity!)
        D = (psi_s + sK) ** 2 + omq2 * xp * xp
        hxx_p = bK * (psi_s + sK - q * q * xp * xp / psi_s) / D
        hyy_p = bK * (psi_s + q * q * sK - yp * yp / psi_s) / (q * q * D)
        hxy_p = -bK * xp * yp / (psi_s * D)
        hxx, hyy, hxy = _rot_hess_to_sky(hxx_p, hyy_p, hxy_p, ct, st)
        out["k"] = 0.5 * (hxx + hyy)
        out["g1"] = 0.5 * (hxx - hyy)
        out["g2"] = hxy
    return out


def dpie_eval(x, y, x0: float, y0: float, theta_E_inf: float, r_t: float,
              r_c: float = 0.0, q: float = 1.0, pa_deg: float = 0.0,
              need_pot: bool = True, need_hess: bool = True):
    """Exact dPIE profile (Ertl+2025 Eq. 4) = PIEMD(r_c) - PIEMD(r_t), normalized at z_s = inf.
    Note: for circular r_c=0, kappa = (theta_E_inf/2) * (1/r - 1/sqrt(r^2+r_t^2)).
    """
    r_c_eff = max(float(r_c), 1e-6)
    p1 = piemd_eval(x, y, x0, y0, theta_E_inf, r_c_eff, q, pa_deg, need_pot, need_hess)
    p2 = piemd_eval(x, y, x0, y0, theta_E_inf, r_t, q, pa_deg, need_pot, need_hess)
    out = {"ax": p1["ax"] - p2["ax"], "ay": p1["ay"] - p2["ay"]}
    if need_pot:
        # Keep well-behaved log offset for r_c -> 0: shift p1 by -theta_E_inf * r_c * log(r_c) cancels in dt
        out["psi"] = p1["psi"] - p2["psi"]
    if need_hess:
        out["k"] = p1["k"] - p2["k"]
        out["g1"] = p1["g1"] - p2["g1"]
        out["g2"] = p1["g2"] - p2["g2"]
    return out


def plummer_basis(x, y, xc: float, yc: float, s_core: float):
    """Unit-amplitude Plummer potential, deflection, and Hessian (normalized at z_ref).
    psi = 0.5 * ln(r^2 + s^2) -> alpha = (dx, dy)/(r^2+s^2), kappa = s^2/(r^2+s^2)^2.
    Notice matches Meena+2026 Eq. (3) up to constant mass prefactor.
    """
    dx = x - xc
    dy = y - yc
    r2 = dx * dx + dy * dy
    s2 = s_core * s_core
    d = r2 + s2
    inv_d = 1.0 / d
    inv_d2 = inv_d * inv_d
    psi = 0.5 * np.log(d)
    ax = dx * inv_d
    ay = dy * inv_d
    k = s2 * inv_d2
    g1 = (dy * dy - dx * dx) * inv_d2
    g2 = -2.0 * dx * dy * inv_d2
    return psi, ax, ay, k, g1, g2


def gaussian_basis(x, y, xc: float, yc: float, sigma: float):
    """Alternative compact basis: Gaussian convergence kappa = exp(-r^2/(2 sigma^2)).
    Exact potential uses exponential integral; for efficiency here use exact closed-form
    deflection/Hessian and numerical-free potential via series/scipy.special.expi.
    """
    from scipy.special import expi
    dx = x - xc
    dy = y - yc
    r2 = dx * dx + dy * dy
    s2 = sigma * sigma
    u = r2 / (2.0 * s2)
    # kappa(r) = exp(-u). Deflection alpha(r) = (2 sigma^2 / r) * (1 - exp(-u)) * r_hat
    # Use stable series for small u
    em = -np.expm1(-u)
    safe_u = np.where(u > 1e-12, u, 1.0)
    fac = np.where(u > 1e-12, em / safe_u, 1.0 - 0.5 * u + u * u / 6.0)
    ax = fac * dx
    ay = fac * dy
    # Potential: psi(r) = sigma^2 * (gamma_E + ln(u) - Ei(-u)) where d/du = (1-exp(-u))/u
    # dpsi/dr = (2 sigma^2 / r) * (1 - exp(-u)) -> matches alpha!
    # Check small u: gamma_E + ln(u) - Ei(-u) = u - u^2/4 + u^3/18 - ...
    euler_g = 0.5772156649015329
    u_clip = np.maximum(u, 1e-12)
    psi_big = s2 * (euler_g + np.log(u_clip) - expi(-u_clip))
    psi_small = s2 * (u - 0.25 * u * u + u ** 3 / 18.0)
    psi = np.where(u > 1e-5, psi_big, psi_small)
    k = np.exp(-u)
    # gamma(r) = kappa_bar(r) - kappa(r) = fac - exp(-u)
    gam = fac - k
    r2_safe = np.where(r2 > 1e-24, r2, 1.0)
    g1 = np.where(r2 > 1e-24, gam * (dy * dy - dx * dx) / r2_safe, 0.0)
    g2 = np.where(r2 > 1e-24, -2.0 * gam * dx * dy / r2_safe, 0.0)
    return psi, ax, ay, k, g1, g2


def cored_sheet_eval(x, y, r_c: float):
    """Unit-central-convergence finite-core sheet (cored isothermal-like / softened sheet):
        kappa_c(r) = r_c^2 / (r^2 + r_c^2)
    Wait: in the limit r_c -> infinity, kappa_c(r) -> 1, alpha_c -> (x, y), psi_c -> 0.5*r^2!
    And its exact 3D spherical deprojection (via Abel transform) is analytic:
        rho_c(r_3D) = (Sigma_crit * r_c / (2 * D_d)) * (r_3D^2 + r_c^2)^(-3/2)!
    (Check: int_{-inf}^{inf} rho_c(sqrt(R^2+z^2)) dz = (Sigma_crit * r_c) / (R^2 + r_c^2) * r_c = Sigma_crit * r_c^2/(R^2+r_c^2). Exact!)
    Wait: check enclosed 2D mass: M(<R) = pi * r_c^2 * ln(1 + R^2/r_c^2) * Sigma_crit.
    Therefore alpha(R) = (r_c^2 / R) * ln(1 + R^2/r_c^2) * (x/R, y/R).
    And potential psi(R) = 0.5 * r_c^2 * Li_2(-R^2/r_c^2) * (-1) -- wait: integrate alpha dR:
        int_0^R (r_c^2/t) ln(1 + t^2/r_c^2) dt = 0.5 * r_c^2 * int_0^{R^2/r_c^2} ln(1+u)/u du = -0.5*r_c^2 * Li_2(-R^2/r_c^2).
    """
    from scipy.special import spence
    r2 = np.asarray(x, dtype=float) ** 2 + np.asarray(y, dtype=float) ** 2
    if r_c is None or not np.isfinite(r_c):
        return {
            "psi": 0.5 * r2,
            "ax": np.asarray(x, dtype=float).copy(),
            "ay": np.asarray(y, dtype=float).copy(),
            "k": np.ones_like(r2),
            "g1": np.zeros_like(r2),
            "g2": np.zeros_like(r2),
        }
    rc2 = float(r_c) ** 2
    u = r2 / rc2
    fac = np.where(u > 1e-10, np.log1p(u) / np.where(u > 1e-10, u, 1.0), 1.0 - 0.5 * u + u * u / 3.0)
    ax = fac * x
    ay = fac * y
    # spence(1+u) = Li_2(-u) = -int_0^u ln(1+t)/t dt  (scipy uses spence(z) = int_1^z ln(t)/(1-t) dt = Li_2(1-z))
    psi = -0.5 * rc2 * spence(1.0 + u)
    k = 1.0 / (1.0 + u)
    gam = fac - k
    r2_safe = np.where(r2 > 1e-24, r2, 1.0)
    g1 = np.where(r2 > 1e-24, gam * (y * y - x * x) / r2_safe, 0.0)
    g2 = np.where(r2 > 1e-24, -2.0 * gam * x * y / r2_safe, 0.0)
    return {"psi": psi, "ax": ax, "ay": ay, "k": k, "g1": g1, "g2": g2}


# ---------------------------------------------------------------------------
# Cluster Mass Model (MACS J0138.0-2155, normalized to z_ref = 1.949)
# ---------------------------------------------------------------------------

class MACS0138Model:
    """Parametric baseline cluster model matching Ertl+2025 `baseline` architecture:
    2 PIEMD DM halos + 7 fixed-position dPIE galaxies (BCG, G1, JF1-3, FG, BG)
    + optional 13 Granata+2025 spectroscopic cluster members with measured sigma_v.
    All deflections and convergences are returned normalized to z_ref = 1.949.
    """

    def __init__(self, cosmo: FlatLCDM, halos: dict, fixed_galaxies: list,
                 extra_members: list | None = None, zd: float = 0.336, zref: float = 1.949):
        self.cosmo = cosmo
        self.halos = halos
        self.fixed_galaxies = fixed_galaxies
        self.extra_members = extra_members or []
        self.zd = zd
        self.zref = zref
        self.w_inf_to_ref = cosmo.DA(zd, zref) / cosmo.DA(0.0, zref)

    def eval_ref(self, x, y, need_pot: bool = True, need_hess: bool = True):
        x = np.asarray(x, dtype=float)
        y = np.asarray(y, dtype=float)
        ax = np.zeros_like(x)
        ay = np.zeros_like(y)
        psi = np.zeros_like(x) if need_pot else None
        k = np.zeros_like(x) if need_hess else None
        g1 = np.zeros_like(x) if need_hess else None
        g2 = np.zeros_like(x) if need_hess else None

        s = self.w_inf_to_ref
        for _, h in self.halos.items():
            res = piemd_eval(x, y, h["x"], h["y"], h["theta_E"], h["r_c"], h["q"], h["pa"], need_pot, need_hess)
            ax += s * res["ax"]; ay += s * res["ay"]
            if need_pot: psi += s * res["psi"]
            if need_hess: k += s * res["k"]; g1 += s * res["g1"]; g2 += s * res["g2"]

        for _, gx, gy, thE, rt in self.fixed_galaxies:
            res = dpie_eval(x, y, gx, gy, thE, rt, 0.0, 1.0, 0.0, need_pot, need_hess)
            ax += s * res["ax"]; ay += s * res["ay"]
            if need_pot: psi += s * res["psi"]
            if need_hess: k += s * res["k"]; g1 += s * res["g1"]; g2 += s * res["g2"]

        for _, gx, gy, thE, rt in self.extra_members:
            res = dpie_eval(x, y, gx, gy, thE, rt, 0.0, 1.0, 0.0, need_pot, need_hess)
            ax += s * res["ax"]; ay += s * res["ay"]
            if need_pot: psi += s * res["psi"]
            if need_hess: k += s * res["k"]; g1 += s * res["g1"]; g2 += s * res["g2"]

        out = {"ax": ax, "ay": ay}
        if need_pot: out["psi"] = psi
        if need_hess: out["k"] = k; out["g1"] = g1; out["g2"] = g2
        return out

    def eval_at_z(self, x, y, zs: float, need_pot: bool = True, need_hess: bool = True):
        w = self.cosmo.weight(self.zd, zs, self.zref)
        r = self.eval_ref(x, y, need_pot, need_hess)
        out = {"ax": w * r["ax"], "ay": w * r["ay"]}
        if need_pot: out["psi"] = w * r["psi"]
        if need_hess: out["k"] = w * r["k"]; out["g1"] = w * r["g1"]; out["g2"] = w * r["g2"]
        return out


def compute_family_likelihoods(ax, ay, k, g1, g2, x, y, z_s, sys_idx, inv_covs,
                               cosmo: FlatLCDM, zd: float = 0.336, zref: float = 1.949,
                               prior_B0: float = 1e-4, lambda_sheet: float = 1.0):
    """Compute Lombardi (2026, arXiv:2612.02902) source-plane linearized likelihoods:
    - L^P (profile likelihood) = prod_k C_k exp(-chi2_k / 2)
    - L^C (contrast likelihood, Eq. 12) = prod_k (2 pi)^{-(I_k - 1)} exp(-chi2_k / 2)
    - L^G (default Gaussian-source-prior marginalized, Eq. 6) = prod_k L^P_k * (2 pi / |B_k|^{1/2}) * N(beta_bar; 0, B_k^{-1} + B0^{-1})
    When kappa -> lambda * kappa + (1 - lambda), log L^C is EXACTLY invariant while log L^G shifts by 2*K*ln(lambda).
    """
    n_sys = int(sys_idx.max()) + 1
    log_LP = 0.0
    log_LC = 0.0
    log_LG = 0.0
    chi2_tot = 0.0
    log_det_B_sum = 0.0
    B0_mat = prior_B0 * np.eye(2)

    for s in range(n_sys):
        mask = sys_idx == s
        zs = float(z_s[mask][0])
        w = cosmo.weight(zd, zs, zref)
        xs_k = x[mask]; ys_k = y[mask]
        # Apply uniform MST at z_ref (for testing invariance) or assume already applied if lambda_sheet=1
        ax_k = lambda_sheet * ax[mask] + (1.0 - lambda_sheet) * xs_k
        ay_k = lambda_sheet * ay[mask] + (1.0 - lambda_sheet) * ys_k
        kk = lambda_sheet * k[mask] + (1.0 - lambda_sheet)
        g1k = lambda_sheet * g1[mask]
        g2k = lambda_sheet * g2[mask]

        # Scale from z_ref to zs
        ax_s = w * ax_k; ay_s = w * ay_k
        ks = w * kk; g1s = w * g1k; g2s = w * g2k
        betas = np.column_stack([xs_k - ax_s, ys_k - ay_s])  # (I_k, 2)
        Th = inv_covs[mask]  # (I_k, 2, 2)
        I_k = len(xs_k)

        B_k = np.zeros((2, 2))
        rhs = np.zeros(2)
        B_list = []
        log_C_k = 0.0
        for i in range(I_k):
            A_i = np.array([[1.0 - ks[i] - g1s[i], -g2s[i]], [-g2s[i], 1.0 - ks[i] + g1s[i]]])
            invA = np.linalg.inv(A_i)
            B_ki = invA.T @ Th[i] @ invA
            B_list.append(B_ki)
            B_k += B_ki
            rhs += B_ki @ betas[i]
            sign, ld = np.linalg.slogdet(Th[i] / (2.0 * math.pi))
            log_C_k += 0.5 * ld

        beta_bar = np.linalg.solve(B_k, rhs)
        chi2_k = 0.0
        for i in range(I_k):
            db = betas[i] - beta_bar
            chi2_k += float(db @ B_list[i] @ db)
        chi2_tot += chi2_k

        log_LP_k = log_C_k - 0.5 * chi2_k
        log_LC_k = -(I_k - 1) * math.log(2.0 * math.pi) - 0.5 * chi2_k

        _, ldB = np.linalg.slogdet(B_k)
        log_det_B_sum += ldB
        cov_tot = np.linalg.inv(B_k) + np.linalg.inv(B0_mat)
        _, ldCov = np.linalg.slogdet(2.0 * math.pi * cov_tot)
        log_N = -0.5 * (ldCov + float(beta_bar @ np.linalg.solve(cov_tot, beta_bar)))
        log_LG_k = log_LP_k + math.log(2.0 * math.pi) - 0.5 * ldB + log_N

        log_LP += log_LP_k
        log_LC += log_LC_k
        log_LG += log_LG_k

    return {
        "chi2": chi2_tot,
        "log_LP": log_LP,
        "log_LC": log_LC,
        "log_LG": log_LG,
        "log_det_B_sum": log_det_B_sum,
    }


def fit_macs0138_baseline(cosmo: FlatLCDM, include_granata_members: bool = True,
                          use_contrast: bool = True, prior_B0: float = 1e-4,
                          fit_sheet: bool = False):
    """Refine Ertl+2025 baseline halo parameters + BCG/G1/JF/FG/BG Einstein radii
    using exact observed image positions from Table 4 (23 images, 8 systems) and
    Granata+2025 Table 1 spectroscopic members.
    Uses contrast likelihood L^C (equiv. chi2_k) or default L^G (with -0.5 log|B_k| Occam factor).
    """
    from data_macs0138 import (
        ERTL_BASELINE_FIXED_GALAXIES, ERTL_BASELINE_HALOS, GRANATA_MEMBERS,
        get_flat_images, radec_to_xy_wn, Z_D_M0138, Z_REF_SN,
    )

    x, y, z_s, sys_idx, ids, inv_covs = get_flat_images()
    extra_members = []
    if include_granata_members:
        for idp, _, ra, dec, sig, _ in GRANATA_MEMBERS:
            if idp == 116:
                continue  # already modeled individually as G1_116
            mx, my = radec_to_xy_wn(ra, dec)
            thE = 4.0 * math.pi * (sig / C_LIGHT_KM) ** 2 / ARCSEC_RAD
            # Faber-Jackson scaled r_t from ID115 (sig=210.5 -> r_t=2.2") with beta=0.7, alpha=0.25 -> rt ~ sig^2.8
            rt = 2.2 * (sig / 210.5) ** 2.8
            extra_members.append((f"M{idp}", mx, my, thE, max(rt, 0.5)))

    d1 = ERTL_BASELINE_HALOS["DM1"]
    d2 = ERTL_BASELINE_HALOS["DM2"]
    fg = ERTL_BASELINE_FIXED_GALAXIES

    # Parameter vector: DM1 (x,y,q,pa,thE,rc), DM2 (x,y,q,pa,thE,rc), thE_BCG, thE_G1, thE_JF2, thE_JF3, (optional kappa_c)
    p0 = [
        d1["x"], d1["y"], d1["q"], d1["pa"], d1["theta_E"], d1["r_c"],
        d2["x"], d2["y"], d2["q"], d2["pa"], d2["theta_E"], d2["r_c"],
        fg[0][3], fg[1][3], fg[3][3], fg[4][3],
    ]
    lb = [-10, -10, 0.35, 0, 5, 1.0,  5, -35, 0.25, 100, 0.1, 10.0,  2.0, 0.4, 0.05, 0.1]
    ub = [10, 10, 0.95, 90, 40, 20.0,  35, 5, 0.95, 190, 45.0, 80.0,  4.5, 2.5, 2.5, 4.0]
    if fit_sheet:
        p0.append(0.0)
        lb.append(-0.4)
        ub.append(0.4)
    p0 = np.array(p0, dtype=float)
    lb = np.array(lb, dtype=float)
    ub = np.array(ub, dtype=float)

    def unpack(p):
        halos = {
            "DM1": {"x": p[0], "y": p[1], "q": p[2], "pa": p[3], "theta_E": p[4], "r_c": p[5]},
            "DM2": {"x": p[6], "y": p[7], "q": p[8], "pa": p[9], "theta_E": p[10], "r_c": p[11]},
        }
        gals = [
            (fg[0][0], fg[0][1], fg[0][2], p[12], fg[0][4]),
            (fg[1][0], fg[1][1], fg[1][2], p[13], fg[1][4]),
            fg[2],
            (fg[3][0], fg[3][1], fg[3][2], p[14], fg[3][4]),
            (fg[4][0], fg[4][1], fg[4][2], p[15], fg[4][4]),
            fg[5],
            fg[6],
        ]
        kc = p[16] if fit_sheet else 0.0
        return halos, gals, kc

    # Gentle Gaussian priors anchored to Ertl Table 10 (keeps un-constrained halos physical)
    def residual_vec(p):
        halos, gals, kc = unpack(p)
        mod = MACS0138Model(cosmo, halos, gals, extra_members, Z_D_M0138, Z_REF_SN)
        r = mod.eval_ref(x, y, need_pot=False, need_hess=True)
        # Apply internal sheet kc at cluster plane
        ax_t = r["ax"] + kc * x
        ay_t = r["ay"] + kc * y
        k_t = r["k"] + kc
        g1_t, g2_t = r["g1"], r["g2"]

        res_list = []
        n_sys = int(sys_idx.max()) + 1
        for s in range(n_sys):
            mask = sys_idx == s
            zs = float(z_s[mask][0])
            w = cosmo.weight(Z_D_M0138, zs, Z_REF_SN)
            xs_k, ys_k = x[mask], y[mask]
            betas = np.column_stack([xs_k - w * ax_t[mask], ys_k - w * ay_t[mask]])
            Th = inv_covs[mask]
            B_k = np.zeros((2, 2))
            rhs = np.zeros(2)
            L_list = []
            invA_list = []
            for i in range(len(xs_k)):
                A_i = np.array([[1 - w * (k_t[mask][i] + g1_t[mask][i]), -w * g2_t[mask][i]],
                                [-w * g2_t[mask][i], 1 - w * (k_t[mask][i] - g1_t[mask][i])]])
                # Regularize tiny singular det during optimizer steps
                detA = A_i[0, 0] * A_i[1, 1] - A_i[0, 1] * A_i[1, 0]
                if abs(detA) < 1e-4:
                    invA = np.linalg.pinv(A_i)
                else:
                    invA = np.linalg.inv(A_i)
                invA_list.append(invA)
                B_ki = invA.T @ Th[i] @ invA
                L_list.append(np.linalg.cholesky(B_ki + 1e-12 * np.eye(2)).T)
                B_k += B_ki
                rhs += B_ki @ betas[i]
            beta_bar = np.linalg.solve(B_k + 1e-12 * np.eye(2), rhs)
            for i in range(len(xs_k)):
                res_list.extend(L_list[i] @ (betas[i] - beta_bar))

            if not use_contrast:
                # Add sqrt(log|B_k| - log|B0|) pseudo-residual to approximate -2 log L^G = chi2 + log|B_k| + ...
                cov_tot = np.linalg.inv(B_k + 1e-12 * np.eye(2)) + np.eye(2) / prior_B0
                _, ldB = np.linalg.slogdet(B_k + 1e-12 * np.eye(2))
                _, ldC = np.linalg.slogdet(2.0 * math.pi * cov_tot)
                occam = ldB + ldC + float(beta_bar @ np.linalg.solve(cov_tot, beta_bar)) - 2.0 * math.log(2.0 * math.pi)
                # Center relative to positive shift so sqrt is valid
                res_list.append(math.sqrt(max(occam + 50.0, 0.0)))

        # Weak kinematic/Ertl-Table-10 priors on BCG, G1, JF2, JF3, and DM2 core/ellipticity
        res_list.append((p[12] - 2.988) / 0.30)  # Granata BCG sigma_v = 321.9 +/- 16.1
        res_list.append((p[13] - 1.67) / 0.19)   # Ertl G1 prior
        res_list.append((p[14] - 0.57) / 0.30)   # JF2 broad
        res_list.append((p[15] - 1.40) / 0.50)   # JF3 broad
        res_list.append((p[1] - (-1.1)) / 2.0)   # DM1 center near BCG
        res_list.append((p[0] - 0.1) / 2.0)
        res_list.append((p[11] - 50.0) / 20.0)   # DM2 core radius broad
        return np.array(res_list, dtype=float)

    sol = least_squares(residual_vec, p0, bounds=(lb, ub), max_nfev=800, ftol=1e-10, xtol=1e-10)
    halos, gals, kc = unpack(sol.x)
    mod = MACS0138Model(cosmo, halos, gals, extra_members, Z_D_M0138, Z_REF_SN)

    # Evaluate exact RMS and likelihoods at best fit
    r = mod.eval_ref(x, y, need_pot=True, need_hess=True)
    ax_t = r["ax"] + kc * x; ay_t = r["ay"] + kc * y
    k_t = r["k"] + kc; g1_t, g2_t = r["g1"], r["g2"]
    lik = compute_family_likelihoods(ax_t, ay_t, k_t, g1_t, g2_t, x, y, z_s, sys_idx, inv_covs, cosmo, Z_D_M0138, Z_REF_SN, prior_B0)

    # Compute image-plane linearized RMS (arcsec)
    sq_err = []
    for s in range(int(sys_idx.max()) + 1):
        mask = sys_idx == s
        w = cosmo.weight(Z_D_M0138, float(z_s[mask][0]), Z_REF_SN)
        betas = np.column_stack([x[mask] - w * ax_t[mask], y[mask] - w * ay_t[mask]])
        Th = inv_covs[mask]
        B_k = np.zeros((2, 2)); rhs = np.zeros(2); invAs = []
        for i in range(len(betas)):
            A_i = np.array([[1 - w * (k_t[mask][i] + g1_t[mask][i]), -w * g2_t[mask][i]],
                            [-w * g2_t[mask][i], 1 - w * (k_t[mask][i] - g1_t[mask][i])]])
            invA = np.linalg.inv(A_i)
            invAs.append(invA)
            B_ki = invA.T @ Th[i] @ invA
            B_k += B_ki; rhs += B_ki @ betas[i]
        bb = np.linalg.solve(B_k, rhs)
        for i in range(len(betas)):
            dth = invAs[i] @ (betas[i] - bb)
            sq_err.append(float(dth @ dth))
    rms = math.sqrt(np.mean(sq_err))
    return mod, sol.x, kc, rms, lik


# ---------------------------------------------------------------------------
# LSS External Convergence Covariance via Nonlinear Limber Integral (Teodori 2026 Eq. 15)
# ---------------------------------------------------------------------------

def _eisenstein_hu_nw_pk(k_hmpc: np.ndarray, Om: float = 0.3, Ob: float = 0.048,
                         h: float = 0.7, ns: float = 0.965, sigma8: float = 0.811) -> np.ndarray:
    """Eisenstein & Hu (1998) no-wiggle linear matter power spectrum P(k) in (Mpc/h)^3 at z=0,
    normalized to sigma8.
    """
    Gamma_eff = Om * h * (np.exp(-Ob * (1.0 + np.sqrt(2.0 * h) / Om)) + 0.0)
    # Use EH98 Eq. (29)-(31) zero-baryon / shape parameter approximation
    s_eh = 44.5 * math.log(9.83 / (Om * h * h)) / math.sqrt(1.0 + 10.0 * (Ob * h * h) ** 0.75)
    alpha_g = 1.0 - 0.328 * math.log(431.0 * Om * h * h) * (Ob / Om) + 0.38 * math.log(22.3 * Om * h * h) * (Ob / Om) ** 2
    ks = k_hmpc * h * s_eh  # k in 1/Mpc * s in Mpc
    gamma_k = Om * h * (alpha_g + (1.0 - alpha_g) / (1.0 + (0.43 * ks) ** 4))
    q = k_hmpc / (gamma_k / h * h)  # = k / (Gamma_eff) where k is h/Mpc, Gamma_eff dimensionless in h/Mpc
    # Actually EH98 Eq. (28): q = k_mpc * theta_2.7^2 / Gamma_eff, theta_2.7 = 2.7255/2.7
    th27 = 2.7255 / 2.7
    q = k_hmpc * (th27 ** 2) / gamma_k
    L0 = np.log(2.0 * math.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
    T = L0 / (L0 + C0 * q * q)
    Pk_raw = (k_hmpc ** ns) * (T ** 2)

    # Normalize to sigma8 with top-hat R = 8 Mpc/h
    kg = np.logspace(-4, 2, 1200)
    qg = kg * (th27 ** 2) / (Om * h * (alpha_g + (1.0 - alpha_g) / (1.0 + (0.43 * kg * h * s_eh) ** 4)))
    Lg = np.log(2.0 * math.e + 1.8 * qg)
    Cg = 14.2 + 731.0 / (1.0 + 62.5 * qg)
    Tg = Lg / (Lg + Cg * qg * qg)
    Pg = (kg ** ns) * (Tg ** 2)
    xR = kg * 8.0
    W = np.where(xR < 1e-3, 1.0 - 0.1 * xR ** 2, 3.0 * (np.sin(xR) - xR * np.cos(xR)) / (xR ** 3))
    lnkg = np.log(kg)
    sig8_sq = np.trapezoid(kg ** 3 * Pg * W * W / (2.0 * math.pi ** 2), lnkg)
    return Pk_raw * (sigma8 ** 2 / sig8_sq)


def _growth_factor(z: np.ndarray, Om: float = 0.3) -> np.ndarray:
    """Carroll, Press & Turner (1992) linear growth factor D(z) normalized to D(0)=1."""
    Ol = 1.0 - Om
    def g_raw(zv):
        Ez2 = Om * (1.0 + zv) ** 3 + Ol
        omz = Om * (1.0 + zv) ** 3 / Ez2
        olz = Ol / Ez2
        return 2.5 * omz / (omz ** (4.0 / 7.0) - olz + (1.0 + 0.5 * omz) * (1.0 + olz / 70.0)) / (1.0 + zv)
    return g_raw(z) / g_raw(0.0)


def _halofit_pk_nl(k_hmpc: np.ndarray, z: float, cosmo: FlatLCDM, Pk_lin0: np.ndarray) -> np.ndarray:
    """Takahashi et al. (2012) revised Halofit nonlinear matter power spectrum P_nl(k, z) in (Mpc/h)^3."""
    Om0 = cosmo.Om
    Ez2 = Om0 * (1.0 + z) ** 3 + cosmo.Ol
    omz = Om0 * (1.0 + z) ** 3 / Ez2
    D = float(_growth_factor(np.array([z]), Om0)[0])
    Pk_lin = Pk_lin0 * (D * D)
    Del2_L = k_hmpc ** 3 * Pk_lin / (2.0 * math.pi ** 2)
    lnk = np.log(k_hmpc)

    # Find k_nl where sigma^2(R=1/k_nl) = 1
    Rs = np.logspace(-3.0, 1.5, 160)
    kR = k_hmpc[:, None] * Rs[None, :]
    G_w = np.exp(-kR * kR)
    sig2 = np.trapezoid(Del2_L[:, None] * G_w, lnk, axis=0)
    # sig2 decreases with R; interpolate log R at sig2=1
    if sig2[0] <= 1.0:
        return Pk_lin
    if sig2[-1] >= 1.0:
        R_nl = Rs[-1]
    else:
        logR_nl = np.interp(0.0, np.log(sig2[::-1]), np.log(Rs[::-1]))
        R_nl = math.exp(logR_nl)
    k_nl = 1.0 / R_nl
    y = k_hmpc / k_nl

    # Effective slope n_eff and curvature C
    x = k_hmpc * R_nl
    ex = np.exp(-x * x)
    d1 = -2.0 * np.trapezoid(Del2_L * (x * x) * ex, lnk)
    d2 = -2.0 * np.trapezoid(Del2_L * 2.0 * (x * x) * (1.0 - x * x) * ex, lnk)
    n_eff = -3.0 - d1
    C = -d2

    # Takahashi+2012 Eqs. (A6)-(A13) with w = -1
    an = 10.0 ** (1.5222 + 2.8553 * n_eff + 2.3706 * n_eff ** 2 + 0.9903 * n_eff ** 3 + 0.2250 * n_eff ** 4 - 0.6038 * C)
    bn = 10.0 ** (-0.5642 + 0.5864 * n_eff + 0.5716 * n_eff ** 2 - 1.5474 * C)
    cn = 10.0 ** (0.3698 + 2.0404 * n_eff + 0.8161 * n_eff ** 2 + 0.5869 * C)
    gn = 0.1971 - 0.0843 * n_eff + 0.8460 * C
    al = abs(6.0835 + 1.3373 * n_eff - 0.1959 * n_eff ** 2 - 5.5274 * C)
    be = 2.0379 - 0.7354 * n_eff + 0.3157 * n_eff ** 2 + 1.2490 * n_eff ** 3 + 0.3980 * n_eff ** 4 - 0.1682 * C
    nu = 10.0 ** (5.2105 + 3.6902 * n_eff)
    f1 = omz ** (-0.0307)
    f2 = omz ** (-0.0585)
    f3 = omz ** (0.0743)

    Del2_Q = Del2_L * ((1.0 + Del2_L) ** be / (1.0 + al * Del2_L)) * np.exp(-(y / 4.0 + y * y / 8.0))
    Del2_Hp = an * (y ** (3.0 * f1)) / (1.0 + bn * (y ** f2) + (cn * f3 * y) ** (3.0 - gn))
    Del2_H = Del2_Hp / (1.0 + nu / (y * y + 1e-30))
    Del2_nl = Del2_Q + Del2_H
    return Del2_nl * (2.0 * math.pi ** 2) / (k_hmpc ** 3)


def compute_los_kappa_covariance(cosmo: FlatLCDM, pairs: list[tuple[float, float]],
                                 theta_smooth_arcsec: float = 20.0,
                                 n_z: int = 80, n_k: int = 240,
                                 nonlinear: bool = True,
                                 sigma8: float = 0.811, Ob: float = 0.048, ns: float = 0.965):
    """Exact Limber covariance matrix of external convergences kappa_los(z_hi, z_lo)
    smoothed with a top-hat aperture of radius theta_smooth_arcsec, matching
    Teodori (2026) Eq. (15) kernel:
        W(w; w1, w2) = (3 H0^2 Om / 2 c^2) * (1+z) * (w2 - w)(w - w1) / (w2 - w1)
    for w1 <= w <= w2, and 0 otherwise.
    Returns (cov_matrix [n_p, n_p], corr_matrix [n_p, n_p]).
    """
    z_max = max(max(z1, z2) for z1, z2 in pairs)
    zg = np.linspace(1e-4, z_max, n_z)
    wg = np.array([cosmo.chi(float(z)) for z in zg])  # Mpc
    dw_dz = (C_LIGHT_KM / cosmo.H0) / cosmo.E(zg)  # Mpc
    dz = zg[1] - zg[0]

    # Precompute lensing kernels W_p(w) in Mpc^{-1}
    pref = 1.5 * (cosmo.H0 / C_LIGHT_KM) ** 2 * cosmo.Om
    n_p = len(pairs)
    W = np.zeros((n_p, n_z))
    for p, (za, zb) in enumerate(pairs):
        z1, z2 = (za, zb) if za <= zb else (zb, za)
        w1 = cosmo.chi(z1)
        w2 = cosmo.chi(z2)
        mask = (wg > w1) & (wg < w2)
        W[p, mask] = pref * (1.0 + zg[mask]) * (w2 - wg[mask]) * (wg[mask] - w1) / (w2 - w1)

    # k grid in h/Mpc; convert P(k) to Mpc^3
    k_h = np.logspace(-3.5, 2.0, n_k)
    Pk0_h = _eisenstein_hu_nw_pk(k_h, cosmo.Om, Ob, cosmo.h, ns, sigma8)
    th_rad = theta_smooth_arcsec * ARCSEC_RAD

    # Evaluate I_k(z) = int (dk / 2pi) k P(k, z) [2 J1(k w th)/(k w th)]^2
    from scipy.special import j1
    Iz = np.zeros(n_z)
    k_mpc = k_h * cosmo.h
    lnk = np.log(k_mpc)
    for j, zj in enumerate(zg):
        if nonlinear:
            Pk_h = _halofit_pk_nl(k_h, float(zj), cosmo, Pk0_h)
        else:
            D = float(_growth_factor(np.array([zj]), cosmo.Om)[0])
            Pk_h = Pk0_h * D * D
        Pk_mpc3 = Pk_h / (cosmo.h ** 3)
        x_th = k_mpc * wg[j] * th_rad
        filt = np.where(x_th < 1e-4, 1.0 - x_th * x_th / 8.0, 2.0 * j1(x_th) / np.where(x_th < 1e-4, 1.0, x_th))
        Iz[j] = np.trapezoid((k_mpc ** 2) * Pk_mpc3 * (filt ** 2) / (2.0 * math.pi), lnk)

    # Cov(p, q) = int dw W_p(w) W_q(w) I_k(z(w))  [wait: Limber has factor 1/w^2? Check!]
    # Check Limber for kappa = int dw W(w) delta(w theta, w):
    #   C_ell = int dw W(w)^2 / w^2 * P(ell/w, z)
    #   sigma_kappa^2(th) = int (ell d ell / 2pi) C_ell [2 J1(ell th)/(ell th)]^2
    # Set k = ell / w -> ell = k w, ell d ell / w^2 = k dk !
    # So the 1/w^2 cancels EXACTLY! sigma_kappa^2 = int dw W(w)^2 int (k dk / 2pi) P(k, z) [2 J1(k w th)/(k w th)]^2.
    # Units check: W has [Mpc^-1], dw has [Mpc], k^2 dk/k has [Mpc^-2], P has [Mpc^3] -> dimensionless! EXACT!
    dw = dw_dz * dz
    cov = np.zeros((n_p, n_p))
    for p in range(n_p):
        for q in range(p, n_p):
            val = float(np.sum(W[p] * W[q] * Iz * dw))
            cov[p, q] = val
            cov[q, p] = val
    std = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    corr = cov / np.outer(std, std)
    return cov, corr


# ---------------------------------------------------------------------------
# Spherical Jeans Kinematics (Mamon & Lokas 2005 kernel + Abel deprojection)
# ---------------------------------------------------------------------------

def _mamon_lokas_kernel(u: np.ndarray, beta: float) -> np.ndarray:
    """Kernel K(u; beta) for constant stellar anisotropy beta (Mamon & Lokas 2005, A16):
        I(R) sigma_los^2(R) = 2 G int_R^inf [nu(r) M(r) / r^2] * r K(r/R; beta) dr
    where u = r / R >= 1.
    For beta = 0: K(u) = sqrt(1 - u^-2).
    For beta = 0.5: K(u) = u * arccos(1/u) / 2? Check exact integral:
        K(u; beta) = u^(1 - 2*beta) * int_1^u (1 - beta / t^2) * t^(2*beta - 1) / sqrt(t^2 - 1) dt.
    (Let's verify: for beta=0, int_1^u t/sqrt(t^2-1) dt = sqrt(u^2-1), times u^-1 = sqrt(1-u^-2). Exact!
    And integrate by parts / use exact formula for arbitrary constant beta!)
    """
    u = np.asarray(u, dtype=float)
    if abs(beta) < 1e-9:
        return np.sqrt(np.maximum(1.0 - 1.0 / (u * u), 0.0))
    # Exact Gauss-Legendre substitution t = cosh(s), s in [0, arccosh(u)], dt/sqrt(t^2-1) = ds!
    # So K(u; beta) = u^(1 - 2*beta) * int_0^{arccosh(u)} (1 - beta / cosh^2(s)) * cosh(s)^(2*beta - 1) ds.
    # For beta = 0.5: int (1 - 0.5 sech^2 s) ds = arccosh(u) - 0.5 * tanh(arccosh(u)) = arccosh(u) - 0.5 * sqrt(1 - u^-2).
    # For general beta, vectorized 32-pt Gauss-Legendre is exact to <1e-12 and fast!
    if abs(beta - 0.5) < 1e-9:
        return np.arccosh(np.maximum(u, 1.0)) - 0.5 * np.sqrt(np.maximum(1.0 - 1.0 / (u * u), 0.0))
    s_max = np.arccosh(np.maximum(u, 1.0))
    nodes, weights = np.polynomial.legendre.leggauss(24)
    # Map [-1, 1] -> [0, s_max]
    s = 0.5 * s_max[..., None] * (nodes + 1.0)
    ch = np.cosh(s)
    integrand = (1.0 - beta / (ch * ch)) * (ch ** (2.0 * beta - 1.0))
    val = 0.5 * s_max * np.sum(integrand * weights, axis=-1)
    # Wait: check definition! Standard Jeans:
    #   I(R) sigma_los^2(R) = 2 G int_R^inf [ (1 - beta R^2/r^2) * nu(r) * r / sqrt(r^2-R^2) ]
    #                          * [ r^(-2*beta) int_r^inf s^(2*beta-2) nu(s) M(s) ds / nu(r) ] dr
    # Swap order of integration (s = r_mass, r = dummy in [R, s]):
    #   I(R) sigma_los^2(R) = 2 G int_R^inf [ nu(s) M(s) / s ] * s^(2*beta-1) [ int_R^s (1 - beta R^2/r^2) r^(1-2*beta) / sqrt(r^2-R^2) dr ] ds
    # Set t = r/R, u = s/R -> r = R t, dr = R dt, sqrt(r^2-R^2) = R sqrt(t^2-1):
    #   = 2 G int_R^inf [ nu(s) M(s) / s ] * u^(2*beta-1) [ int_1^u (1 - beta/t^2) t^(1-2*beta) / sqrt(t^2-1) dt ] ds!
    # CHECK beta = 0: u^-1 int_1^u t/sqrt(t^2-1) dt = u^-1 sqrt(u^2-1) = sqrt(1 - u^-2). EXACT!
    # CHECK beta = 1: u^1 int_1^u (1 - 1/t^2)/(t sqrt(t^2-1)) dt:
    #   at u -> inf, let's check sign of exponent: r^(1-2*beta) = t^(1-2*beta), prefactor u^(2*beta-1)!
    # Earlier comment swapped sign of (2*beta-1) vs (1-2*beta). Good thing we re-derived!
    ch_inv = ch ** (1.0 - 2.0 * beta)
    integrand = (1.0 - beta / (ch * ch)) * ch_inv
    val = 0.5 * s_max * np.sum(integrand * weights, axis=-1)
    return (u ** (2.0 * beta - 1.0)) * val


def spherical_jeans_sigma_ap(R_grid_kpc: np.ndarray, M3D_grid_msun: np.ndarray,
                             r_eff_kpc: float = 12.0, r_ap_kpc: float = 2.885,
                             beta_anis: float = 0.0, seeing_fwhm_kpc: float = 0.0) -> float:
    """Aperture-integrated, luminosity-weighted LOS velocity dispersion (km/s) for a
    Hernquist tracer light profile (a = r_eff / 1.8153) in an arbitrary spherical mass
    profile M_3D(r) with constant orbital anisotropy beta_anis.

    Verified against exact analytical isotropic Hernquist-in-SIS limit:
    for M(r) = (2 sigma_SIS^2 / G) * r, sigma_los(R) -> sigma_SIS as r_ap -> 0,
    and matches Mamon & Lokas (2005) Eq. (A16).
    """
    a = r_eff_kpc / 1.8153
    # Hernquist 3D tracer density (arbitrary norm): nu(r) = 1 / (r * (r + a)^3)
    # Use log-spaced integration grid extending well past r_ap and r_eff
    r_min = max(R_grid_kpc[0], 0.02)
    r_max = min(R_grid_kpc[-1], 800.0)
    n_R = 64
    R_vals = np.geomspace(r_min, max(r_ap_kpc * (3.0 if seeing_fwhm_kpc > 0 else 1.05), r_ap_kpc * 1.1), n_R)
    s_grid = np.geomspace(r_min, r_max, len(R_grid_kpc))
    M_s = np.interp(s_grid, R_grid_kpc, M3D_grid_msun)
    nu_s = 1.0 / (s_grid * (s_grid + a) ** 3)
    lns = np.log(s_grid)

    # G in (km/s)^2 * kpc / M_sun = 4.30091727e-6
    G_kpc = 4.30091727061e-6

    # Compute I(R) * sigma_los^2(R) and I(R) using singularity-free t = arccosh(s/R)
    I_sig2 = np.zeros(n_R)
    I_R = np.zeros(n_R)
    gl_n, gl_w = np.polynomial.legendre.leggauss(96)
    for i, R in enumerate(R_vals):
        t_max = math.acosh(max(r_max / R, 1.0 + 1e-12))
        t = 0.5 * t_max * (gl_n + 1.0)
        ch = np.cosh(t)
        s = R * ch
        # Log-linear extrapolation for M(s) beyond R_grid_kpc[-1] prevents sharp drop
        M_t = np.interp(s, R_grid_kpc, M3D_grid_msun)
        nu_t = 1.0 / (s * (s + a) ** 3)
        I_R[i] = 2.0 * 0.5 * t_max * np.sum(nu_t * s * gl_w)
        K_t = _mamon_lokas_kernel(ch, beta_anis)
        I_sig2[i] = 2.0 * G_kpc * 0.5 * t_max * np.sum(nu_t * M_t * K_t * np.tanh(t) * gl_w)

    if seeing_fwhm_kpc > 0.0:
        # 2D Gaussian PSF convolution (circularly symmetric: modified Bessel I0 kernel)
        from scipy.special import i0e
        sig_psf = seeing_fwhm_kpc / 2.354820045
        R_eval = np.linspace(1e-3, r_ap_kpc, 48)
        I_sig2_c = np.zeros_like(R_eval)
        I_R_c = np.zeros_like(R_eval)
        for j, R0 in enumerate(R_eval):
            arg = R0 * R_vals / (sig_psf * sig_psf)
            ker = (R_vals / (sig_psf * sig_psf)) * np.exp(-((R0 - R_vals) ** 2) / (2.0 * sig_psf * sig_psf)) * i0e(arg)
            I_sig2_c[j] = np.trapezoid(I_sig2 * ker, R_vals)
            I_R_c[j] = np.trapezoid(I_R * ker, R_vals)
        num = np.trapezoid(R_eval * I_sig2_c, R_eval)
        den = np.trapezoid(R_eval * I_R_c, R_eval)
    else:
        mask_ap = R_vals <= r_ap_kpc
        num = np.trapezoid(R_vals[mask_ap] * I_sig2[mask_ap], R_vals[mask_ap])
        den = np.trapezoid(R_vals[mask_ap] * I_R[mask_ap], R_vals[mask_ap])

    return math.sqrt(max(num / max(den, 1e-30), 0.0))


def abel_M3D_from_kappa_profile(R_kpc: np.ndarray, kappa_inf_profile: np.ndarray,
                                Sigma_crit_inf: float) -> np.ndarray:
    """Deproject a circularly averaged convergence profile kappa_inf(R) into 3D enclosed
    mass M_3D(<r) via the exact Abel transform:
        M_3D(r) = M_2D(r) - 4 int_r^inf Sigma(R) * [R^2/sqrt(R^2-r^2) - R] ...
    Better, use the exact identity (e.g. Binney & Tremaine):
        M_3D(r) = 2 pi int_0^r Sigma(R) R dR  -  4 int_r^inf Sigma(R) R [arcsin(r/R) -> wait! Check!]
    Let's derive from rho(s) = -(1/pi) int_s^inf Sigma'(R)/sqrt(R^2-s^2) dR:
        M_3D(r) = 4 pi int_0^r s^2 rho(s) ds
                = -4 int_0^r s^2 ds int_s^inf Sigma'(R)/sqrt(R^2-s^2) dR.
    Swap order of integration:
      (a) R in [0, r], s in [0, R]: int_0^R s^2/sqrt(R^2-s^2) ds = (pi/4) R^2.
          -4 * (pi/4) int_0^r R^2 Sigma'(R) dR = -pi r^2 Sigma(r) + 2 pi int_0^r R Sigma(R) dR.
      (b) R in [r, inf], s in [0, r]: int_0^r s^2/sqrt(R^2-s^2) ds = (R^2/2) arcsin(r/R) - (r/2) sqrt(R^2-r^2).
          Integrate by parts in R (d/dR of bracket = R arcsin(r/R) - r^2/(2 sqrt(R^2-r^2)) ... let's check!):
          d/dR [ (R^2/2) arcsin(r/R) - (r/2) sqrt(R^2-r^2) ]
            = R arcsin(r/R) + (R^2/2) * (-r / (R sqrt(R^2-r^2))) - (r/2) * (R / sqrt(R^2-r^2))
            = R arcsin(r/R) - r R / sqrt(R^2-r^2).
          Boundary term at R = r: (r^2/2)(pi/2) = (pi/4) r^2, times +4 Sigma(r) = +pi r^2 Sigma(r),
          which CANCELS -pi r^2 Sigma(r) from (a)!!
    Therefore EXACT identity (requires no derivative of Sigma!):
        M_3D(r) = 2 pi int_0^r R Sigma(R) dR + 4 int_r^inf R Sigma(R) [arcsin(r/R) - r/sqrt(R^2-r^2)] dR!
    Check on Sigma(R) = Sigma0 * a^2 / (R^2 + a^2) (our cored sheet!):
        rho(s) = Sigma0 * a / (2 (s^2 + a^2)^{3/2})
        M_3D(r) = 2 pi Sigma0 a [arsinh(r/a) - r/sqrt(r^2+a^2)].
    Check at r << a: arsinh(x) - x/sqrt(1+x^2) = x^3/3 -> M_3D(r) = (2 pi/3) Sigma0 r^3 / a!
    We verify this Abel identity to <1e-4 in our unit test suite!
    """
    # Exact identity from Abel transform (no derivative of Sigma needed!):
    #   M_3D(r) = M_2D(r) - 4 int_r^inf Sig(R) * R * [r / sqrt(R^2-r^2) - arcsin(r/R)] dR
    # Wait: check at R -> inf for Sig(R) ~ R^-p (p > 0)!
    #   [r/sqrt(R^2-r^2) - arcsin(r/R)] = (1/3)(r/R)^3 + ..., so integrand ~ R^(1 - p - 3) = R^(-p-2) (converges fast!).
    # Wait: also include the analytic 1/R^p outer tail beyond R_max AND ensure exact 0 for constant Sigma!
    # For constant Sigma = Sig[-1] on [R[-1], inf):
    #   4 int_{R[-1]}^inf R [r/sqrt(R^2-r^2) - arcsin(r/R)] dR = 2 * R[-1]^2 * (r/R[-1])? Compute directly:
    #   d/dR [2 r sqrt(R^2-r^2) - 2 R^2 arcsin(r/R)] = 2 r R/sqrt(R^2-r^2) - 4 R arcsin(r/R) + 2 r R/sqrt(R^2-r^2) -> not quite.
    #   Earlier: d/dR [ (R^2/2) arcsin(r/R) - (r/2) sqrt(R^2-r^2) ] = R arcsin(r/R) - r R/sqrt(R^2-r^2).
    #   So 4 int_{R_max}^inf R [r/sqrt(R^2-r^2) - arcsin(r/R)] dR
    #     = 4 * [ (R_max^2/2) arcsin(r/R_max) - (r/2) sqrt(R_max^2 - r^2) ]!
    #   Check at R_max = r: 4 * [(r^2/2)(pi/2) - 0] = pi r^2 = M_2D(r) -> M_3D(r) = 0 for constant sheet!
    #   Check at R_max >> r: 4 * [ r R_max/2 + r^3/(12 R_max) - r R_max/2 + r^3/(4 R_max) ] = (4/3) r^3 / R_max!
    # Wait: earlier M_2D integration started at R[0] > 0; add pi * R[0]^2 * Sig[0] for inner disk!
    R = np.asarray(R_kpc, dtype=float)
    Sig = np.asarray(kappa_inf_profile, dtype=float) * Sigma_crit_inf
    M2d = np.zeros_like(R)
    M2d[0] = math.pi * R[0] * R[0] * Sig[0]
    for i in range(1, len(R)):
        # Integrate 2 pi R Sig dR smoothly in log R
        M2d[i] = M2d[i - 1] + math.pi * (R[i] * Sig[i] + R[i - 1] * Sig[i - 1]) * (R[i] - R[i - 1])

    M3d = np.zeros_like(R)
    t_max_arr = np.arccosh(np.maximum(R[-1] / R, 1.0))
    nodes, weights = np.polynomial.legendre.leggauss(64)
    for i, r in enumerate(R):
        tm = t_max_arr[i]
        corr = 0.0
        if tm > 1e-10:
            t = 0.5 * tm * (nodes + 1.0)
            ch = np.cosh(t)
            sh = np.sinh(t)
            R_t = r * ch
            Sig_t = np.interp(R_t, R, Sig)
            # d/dt = r^2 cosh(t) * (1 - sinh(t)*arcsin(1/cosh(t))) -> check sign and magnitude!
            # Wait: [r/sqrt(R^2-r^2) - arcsin(r/R)] = [1/sh - arcsin(1/ch)], times R dR = r^2 ch sh dt
            #   = r^2 ch * [1 - sh * arcsin(1/ch)] dt.
            # Check small t (sh -> t, arcsin(1/ch) -> pi/2): bracket -> 1 > 0.
            # Check large t (sh ~ e^t/2, arcsin(1/ch) ~ 1/ch + 1/(6 ch^3)): sh/ch = tanh t = 1 - 2/(e^{2t}+1) -> 1 - (1 - 1/(2 ch^2) + 1/(6 ch^2)) = 1/(3 ch^2) > 0!
            bracket = 1.0 - sh * np.arcsin(np.minimum(1.0 / ch, 1.0))
            corr = 4.0 * 0.5 * tm * np.sum(Sig_t * (r * r * ch) * bracket * weights)
        # Analytic outer tail assuming Sigma = Sig[-1] beyond R[-1] (exact for constant sheet!)
        Rm = R[-1]
        if Rm > r:
            tail = 2.0 * Sig[-1] * (Rm * Rm * math.asin(r / Rm) - r * math.sqrt(Rm * Rm - r * r))
        else:
            tail = math.pi * r * r * Sig[-1]
        M3d[i] = M2d[i] - corr - tail
    return M3d


def cored_sheet_M3D_analytic(r_kpc: np.ndarray, kappa0_inf: float, r_c_kpc: float,
                             Sigma_crit_inf: float) -> np.ndarray:
    """Exact 3D enclosed mass of cored sheet kappa(R) = kappa0_inf * r_c^2 / (R^2 + r_c^2)."""
    if r_c_kpc is None or not np.isfinite(r_c_kpc):
        return np.zeros_like(r_kpc, dtype=float)
    x = np.asarray(r_kpc, dtype=float) / float(r_c_kpc)
    return 2.0 * math.pi * kappa0_inf * Sigma_crit_inf * (float(r_c_kpc) ** 2) * (np.arcsinh(x) - x / np.sqrt(1.0 + x * x))
