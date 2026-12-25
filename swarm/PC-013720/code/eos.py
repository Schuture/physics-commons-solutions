"""Equations of state for hybrid neutron stars (geometric units: G = c = 1, length in km).

Unit conversions:
  M_sun = 1.476625038050125 km  (G M_sun / c^2)
  M_sun_s = 4.925490947641267e-6 s  (G M_sun / c^3)
  c = 2.99792458e10 cm/s
  1 km = 1e5 cm
  G/c^2 * (1 g/cm^3) * (1 km)^2 = 7.424713824045796e-19
  G/c^4 * (1 dyn/cm^2) * (1 km)^2 = 8.261108252506631e-40
  1 MeV/fm^3 = 1.602176634e33 dyn/cm^2 = 1.32379497e-6 km^-2 (in G=c=1)
"""
from __future__ import annotations
from bisect import bisect_right
import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator, interp1d


class _FastPchip:
    """Scalar-fast exact evaluator for scipy PchipInterpolator/CubicSpline."""
    def __init__(self, pp):
        self.x = pp.x.tolist()
        self.c = pp.c.T.tolist()  # rows: [c0, c1, c2, c3] for (x - x_i)^3..^0
        self.n_m2 = len(self.x) - 2

    def val_and_deriv(self, xv: float) -> tuple[float, float]:
        i = bisect_right(self.x, xv) - 1
        if i < 0:
            i = 0
        elif i > self.n_m2:
            i = self.n_m2
        t = xv - self.x[i]
        c0, c1, c2, c3 = self.c[i]
        v = ((c0 * t + c1) * t + c2) * t + c3
        dv = (3.0 * c0 * t + 2.0 * c1) * t + c2
        return v, dv

    def val(self, xv: float) -> float:
        return self.val_and_deriv(xv)[0]

    def deriv(self, xv: float) -> float:
        return self.val_and_deriv(xv)[1]

C_CGS = 2.99792458e10
G_CGS = 6.67430e-8
MSUN_G = 1.988409870698051e33
EV_ERG = 1.602176634e-12
MEV_FM3_TO_DYN = EV_ERG * 1e6 * 1e39  # 1.602176634e33 dyn/cm^2

# Exact geometric units with length = 1 km, G = c = 1
MSUN_KM = G_CGS * MSUN_G / C_CGS**2 / 1e5          # 1.476625038 km
MSUN_S = G_CGS * MSUN_G / C_CGS**3                 # 4.925490948e-6 s
KM_TO_S = 1e5 / C_CGS                              # 3.335640952e-6 s
RHO_CGS_TO_KM2 = G_CGS / C_CGS**2 * 1e10           # g/cm^3 -> km^-2
P_CGS_TO_KM2 = G_CGS / C_CGS**4 * 1e10             # dyn/cm^2 -> km^-2
MEV_FM3_TO_KM2 = MEV_FM3_TO_DYN * P_CGS_TO_KM2     # MeV/fm^3 -> km^-2
ERG_PER_KM = C_CGS**4 / G_CGS * 1e5                # energy unit (1 km in G=c=1) -> erg

# Also exact CODATA/IAU nominal GM_sun if desired (diff ~ 1e-6)
# Use exact GM_sun = 1.3271244e26 cm^3/s^2 -> MSUN_KM = 1.476625038 km
GM_SUN_CGS = 1.3271244e26
MSUN_KM = GM_SUN_CGS / C_CGS**2 / 1e5
MSUN_S = GM_SUN_CGS / C_CGS**3
RHO_CGS_TO_KM2 = G_CGS / C_CGS**2 * 1e10
P_CGS_TO_KM2 = G_CGS / C_CGS**4 * 1e10
MEV_FM3_TO_KM2 = MEV_FM3_TO_DYN * P_CGS_TO_KM2
ERG_TO_KM = G_CGS / C_CGS**4 / 1e5  # erg -> km (so E_km / ERG_TO_KM = E_erg)


class BaseEOS:
    """Barotropic EOS interface in geometric units (km^-2).
    May optionally contain one sharp first-order phase transition at pressure p_t:
      for p < p_t: hadronic phase (eps_minus = eps(p_t^-))
      for p > p_t: quark phase (eps_plus = eps(p_t^+))
    """
    p_t: float | None = None
    eps_minus: float | None = None
    eps_plus: float | None = None
    p_min: float = 0.0
    p_max: float = 1e-1

    def eps_of_p(self, p: float, side: str = "auto") -> float:
        raise NotImplementedError

    def cs2_of_p(self, p: float, side: str = "auto") -> float:
        """dp/deps evaluated along the equilibrium curve."""
        raise NotImplementedError

    def gamma1_of_p(self, p: float, side: str = "auto") -> float:
        """Adiabatic index; equals gamma0 = (eps+p)/p * dp/deps for barotropic matter."""
        e = self.eps_of_p(p, side=side)
        cs2 = self.cs2_of_p(p, side=side)
        return (e + p) / p * cs2


class EnergyPolytropeCSS(BaseEOS):
    """Polytrope p = K * eps^gamma (p < p_t) + CSS quark phase (p > p_t).

    Matches Zhong, Miao, Pan & Yang (2026) arXiv:2611.22417 Sec. II.D:
      eps(p) = (p/K)^(1/gamma)                              for p < p_t
      eps(p) = eps_t + delta_eps + cs2^(-1) * (p - p_t)     for p > p_t
    Here K, eps_t, delta_eps can be passed in geometric units (km^-2) or MeV/fm^3.
    """
    def __init__(self, gamma: float, K_km: float,
                 eps_t_MeV: float | None = None,
                 delta_eps_MeV: float = 0.0,
                 cs2_q: float = 0.6):
        self.gamma = float(gamma)
        self.K = float(K_km)
        self.cs2_q = float(cs2_q)
        if eps_t_MeV is not None and delta_eps_MeV >= 0.0:
            self.eps_minus = eps_t_MeV * MEV_FM3_TO_KM2
            self.p_t = self.K * self.eps_minus**self.gamma
            self.delta_eps = delta_eps_MeV * MEV_FM3_TO_KM2
            self.eps_plus = self.eps_minus + self.delta_eps
            if delta_eps_MeV == 0.0 and cs2_q == 0.0:
                self.p_t = None
                self.eps_minus = None
                self.eps_plus = None
        self.p_min = 0.0
        self.p_max = 1e-1

    def eps_of_p(self, p: float, side: str = "auto") -> float:
        if p <= 0.0:
            return 0.0
        if self.p_t is not None:
            if side == "plus" or (side == "auto" and p > self.p_t):
                return self.eps_plus + (p - self.p_t) / self.cs2_q
            if side == "minus" or (side == "auto" and p <= self.p_t):
                return (p / self.K)**(1.0 / self.gamma)
        return (p / self.K)**(1.0 / self.gamma)

    def cs2_of_p(self, p: float, side: str = "auto") -> float:
        if p <= 0.0:
            return 0.0
        if self.p_t is not None:
            if side == "plus" or (side == "auto" and p > self.p_t):
                return self.cs2_q
        eps = (p / self.K)**(1.0 / self.gamma)
        return self.gamma * p / eps


class RestMassPolytrope(BaseEOS):
    """Standard relativistic rest-mass polytrope p = K * rho^gamma, eps = rho + p/(gamma-1).
    Useful for benchmark validation against Lindblom & Detweiler (1983), Hinderer (2008),
    and Damour & Nagar (2009) (e.g. gamma=2, K=100 in G=c=M_sun=1 units!).
    """
    def __init__(self, gamma: float = 2.0, K_msun: float = 100.0):
        self.gamma = float(gamma)
        # Convert K from G=c=M_sun=1 to km units: p = K_msun * rho^(gamma) -> p_km = K_km * rho_km^gamma
        # Since [p] = [rho] = L^-2, K_km = K_msun * MSUN_KM^(2*(gamma-1))
        self.K = float(K_msun) * MSUN_KM**(2.0 * (self.gamma - 1.0))
        self.p_t = None

    def eps_of_p(self, p: float, side: str = "auto") -> float:
        if p <= 0.0:
            return 0.0
        rho = (p / self.K)**(1.0 / self.gamma)
        return rho + p / (self.gamma - 1.0)

    def cs2_of_p(self, p: float, side: str = "auto") -> float:
        if p <= 0.0:
            return 0.0
        e = self.eps_of_p(p)
        return self.gamma * p / (e + p)


class PereiraHybridEOS(BaseEOS):
    """Pereira, Tonetto, Bejger, Zdunik & Haensel (2025) arXiv:2504.16911 hybrid EOS:
      - n_b <= n_0 (0.21 fm^-3): SLy4 unified EOS (Douchin & Haensel 2001)
      - n_0 < n_b <= n_1 (0.335 fm^-3): relativistic polytrope p = kappa_ef * n_b^gamma
        with gamma = 4.5, eps = p/(gamma-1) + n_b * m_b, matching p and mu=(eps+p)/n_b at n_0.
      - p > p_t = p(n_1): simplified MIT bag / CSS quark phase p = cs2_q * (eps - eps_star)
        with cs2_q = 1.0 (default), baryon density ratio n_q / n_h in [1.1, 1.9],
        and chemical/mechanical equilibrium:
          Delta eps / eps_h = (1 + p_t / eps_h) * (n_q / n_h - 1).
    """
    def __init__(self, sly4_path: str, nq_over_nh: float = 1.5, cs2_q: float = 1.0,
                 n0: float = 0.21, n1: float = 0.335, gamma_poly: float = 4.5,
                 sly4_interp: str = "loglog_pchip", pt_override_cgs: float | None = None):
        self.nq_over_nh = float(nq_over_nh)
        self.cs2_q = float(cs2_q)
        self.n0 = float(n0)
        self.n1 = float(n1)
        self.gamma_poly = float(gamma_poly)

        raw = np.loadtxt(sly4_path, skiprows=7)
        nb = raw[:, 1]
        rho_cgs = raw[:, 2]
        p_cgs = raw[:, 3]

        # Restrict to strictly increasing p and rho (Douchin & Haensel table is already monotonic)
        mask = np.ones(len(nb), dtype=bool)
        mask[1:] = (np.diff(p_cgs) > 0) & (np.diff(nb) > 0)
        nb, rho_cgs, p_cgs = nb[mask], rho_cgs[mask], p_cgs[mask]

        self.ln_nb = np.log(nb)
        self.ln_rho = np.log(rho_cgs)
        self.ln_p = np.log(p_cgs)

        if sly4_interp == "loglog_pchip":
            self._lnp_of_lnn = PchipInterpolator(self.ln_nb, self.ln_p)
            self._lnr_of_lnn = PchipInterpolator(self.ln_nb, self.ln_rho)
            self._lnr_of_lnp = PchipInterpolator(self.ln_p, self.ln_rho)
            p0_cgs = float(np.exp(self._lnp_of_lnn(np.log(n0))))
            r0_cgs = float(np.exp(self._lnr_of_lnn(np.log(n0))))
        elif sly4_interp == "loglog_spline":
            self._lnp_of_lnn = CubicSpline(self.ln_nb, self.ln_p)
            self._lnr_of_lnn = CubicSpline(self.ln_nb, self.ln_rho)
            self._lnr_of_lnp = CubicSpline(self.ln_p, self.ln_rho)
            p0_cgs = float(np.exp(self._lnp_of_lnn(np.log(n0))))
            r0_cgs = float(np.exp(self._lnr_of_lnn(np.log(n0))))
        elif sly4_interp == "linear":
            f_p = interp1d(nb, p_cgs)
            f_r = interp1d(nb, rho_cgs)
            self._lnp_of_lnn = None
            self._lnr_of_lnp = PchipInterpolator(self.ln_p, self.ln_rho)
            p0_cgs = float(f_p(n0))
            r0_cgs = float(f_r(n0))
        else:
            raise ValueError(f"Unknown sly4_interp: {sly4_interp}")

        self.p0 = p0_cgs * P_CGS_TO_KM2
        self.eps0 = r0_cgs * RHO_CGS_TO_KM2
        # Chemical potential mu0 = (eps0 + p0) / n0 (in km^-2 * fm^3)
        self.mu0 = (self.eps0 + self.p0) / n0
        self.kappa_ef = self.p0 / n0**gamma_poly
        # From eps = p/(gamma-1) + n*m_b => mu = gamma/(gamma-1)*p/n + m_b
        self.m_b = self.mu0 - (gamma_poly / (gamma_poly - 1.0)) * (self.p0 / n0)

        # Transition at n1
        if pt_override_cgs is not None:
            self.p_t = pt_override_cgs * P_CGS_TO_KM2
            n1_eff = (self.p_t / self.kappa_ef)**(1.0 / gamma_poly)
            self.n1_eff = n1_eff
        else:
            self.p_t = self.kappa_ef * n1**gamma_poly
            self.n1_eff = n1

        self.eps_minus = self.p_t / (gamma_poly - 1.0) + self.n1_eff * self.m_b
        # Chemical equilibrium: (eps_plus + p_t)/n_q = (eps_minus + p_t)/n_h
        # => eps_plus = (nq/nh)*(eps_minus + p_t) - p_t
        self.eps_plus = self.nq_over_nh * (self.eps_minus + self.p_t) - self.p_t
        self.delta_eps = self.eps_plus - self.eps_minus
        self.eps_star = self.eps_plus - self.p_t / self.cs2_q
        self.p_min = float(p_cgs[0]) * P_CGS_TO_KM2
        self.p_max = 1e-1

        # Store SLy4 fast spline evaluator for cs2 in crust/outer core
        self._fast_lnr = _FastPchip(self._lnr_of_lnp)
        self._lnp0_tbl = float(self.ln_p[0])
        self._lnr0_tbl = float(self.ln_rho[0])

        # Also store matching info in CGS for diagnostics
        self.p0_cgs = p0_cgs
        self.pt_cgs = self.p_t / P_CGS_TO_KM2
        self.rho_h_cgs = self.eps_minus / RHO_CGS_TO_KM2
        self.rho_q_cgs = self.eps_plus / RHO_CGS_TO_KM2

    def _sly4_eps_of_p(self, p: float) -> float:
        lnp = float(np.log(p / P_CGS_TO_KM2))
        if lnp < self._lnp0_tbl:
            slope = self._fast_lnr.deriv(self._lnp0_tbl)
            lnr = self._lnr0_tbl + slope * (lnp - self._lnp0_tbl)
        else:
            lnr = self._fast_lnr.val(lnp)
        return float(np.exp(lnr)) * RHO_CGS_TO_KM2

    def _sly4_cs2_of_p(self, p: float) -> float:
        lnp = float(np.log(p / P_CGS_TO_KM2))
        if lnp < self._lnp0_tbl:
            lnr, dlnr_dlnp = self._fast_lnr.val_and_deriv(self._lnp0_tbl)
            lnr = self._lnr0_tbl + dlnr_dlnp * (lnp - self._lnp0_tbl)
        else:
            lnr, dlnr_dlnp = self._fast_lnr.val_and_deriv(lnp)
        eps = float(np.exp(lnr)) * RHO_CGS_TO_KM2
        return (p / eps) / (dlnr_dlnp if dlnr_dlnp > 1e-8 else 1e-8)

    def eps_of_p(self, p: float, side: str = "auto") -> float:
        if p <= 0.0:
            return 0.0
        if side == "plus" or (side == "auto" and p > self.p_t):
            return self.eps_plus + (p - self.p_t) / self.cs2_q
        if p <= self.p0:
            return self._sly4_eps_of_p(p)
        nb = (p / self.kappa_ef)**(1.0 / self.gamma_poly)
        return p / (self.gamma_poly - 1.0) + nb * self.m_b

    def cs2_of_p(self, p: float, side: str = "auto") -> float:
        if p <= 0.0:
            return 0.0
        if side == "plus" or (side == "auto" and p > self.p_t):
            return self.cs2_q
        if p <= self.p0:
            return self._sly4_cs2_of_p(p)
        eps = self.eps_of_p(p, side="minus")
        return self.gamma_poly * p / (eps + p)

    def p_boundaries(self) -> list[float]:
        """Pressure points where derivatives or values jump (integrate piecewise)."""
        return [self.p0, self.p_t]


class TabulatedPTEOS(BaseEOS):
    """Tabulated EOS (columns: n_b [fm^-3], p [MeV/fm^3], eps [MeV/fm^3]),
    automatically detecting one sharp first-order phase transition (e.g. Counsell 500.dat).
    """
    def __init__(self, path: str, pt_cs2_thresh: float = 1e-3):
        raw = np.loadtxt(path)
        nb, p_mev, e_mev = raw[:, 0], raw[:, 1], raw[:, 2]
        p = p_mev * MEV_FM3_TO_KM2
        e = e_mev * MEV_FM3_TO_KM2
        # Detect flat plateau in p (dp/de < thresh above n_b > 0.08)
        dp = np.diff(p)
        de = np.diff(e)
        cs2 = dp / np.where(de > 0, de, 1e-99)
        flat = np.where((cs2 < pt_cs2_thresh) & (nb[:-1] > 0.08))[0]
        if len(flat) > 0:
            i_lo = int(flat[0])
            i_hi = int(flat[-1]) + 1
            # Extend slightly to capture transition corners
            self.p_t = float(0.5 * (p[i_lo] + p[i_hi]))
            self.eps_minus = float(e[i_lo])
            self.eps_plus = float(e[i_hi])
            self.nb_minus = float(nb[i_lo])
            self.nb_plus = float(nb[i_hi])
            # Lower branch: <= i_lo
            p_lo, e_lo = p[:i_lo + 1], e[:i_lo + 1]
            # Upper branch: >= i_hi
            p_hi, e_hi = p[i_hi:], e[i_hi:]
            # Ensure strictly increasing p on both branches
            m_lo = np.ones(len(p_lo), dtype=bool); m_lo[1:] = np.diff(p_lo) > 0
            m_hi = np.ones(len(p_hi), dtype=bool); m_hi[1:] = np.diff(p_hi) > 0
            self._lnp_lo = np.log(p_lo[m_lo]); self._lne_lo = np.log(e_lo[m_lo])
            self._lnp_hi = np.log(p_hi[m_hi]); self._lne_hi = np.log(e_hi[m_hi])
            self._lne_of_lnp_lo = PchipInterpolator(self._lnp_lo, self._lne_lo)
            self._dlne_lo = self._lne_of_lnp_lo.derivative()
            self._lne_of_lnp_hi = PchipInterpolator(self._lnp_hi, self._lne_hi)
            self._fast_lo = _FastPchip(self._lne_of_lnp_lo)
            self._fast_hi = _FastPchip(self._lne_of_lnp_hi)
            self.p_t = float(p_lo[m_lo][-1])
            self.eps_minus = float(e_lo[m_lo][-1])
            self.p_t_hi = float(p_hi[m_hi][0])
            self.eps_plus = float(e_hi[m_hi][0])
            self.p_t = 0.5 * (self.p_t + self.p_t_hi)
            # Re-anchor endpoints cleanly
            self.p_min = float(p_lo[m_lo][0])
            self.p_max = float(p_hi[m_hi][-1])
        else:
            self.p_t = None
            m = np.ones(len(p), dtype=bool); m[1:] = np.diff(p) > 0
            self._lnp_lo = np.log(p[m]); self._lne_lo = np.log(e[m])
            self._lne_of_lnp_lo = PchipInterpolator(self._lnp_lo, self._lne_lo)
            self._fast_lo = _FastPchip(self._lne_of_lnp_lo)
            self._fast_hi = None
            self.p_min = float(p[m][0]); self.p_max = float(p[m][-1])

    def eps_of_p(self, p: float, side: str = "auto") -> float:
        if p <= 0.0:
            return 0.0
        lnp = float(np.log(p))
        if self.p_t is not None and (side == "plus" or (side == "auto" and p > self.p_t)):
            lnp_c = lnp if lnp > self._lnp_hi[0] else float(self._lnp_hi[0])
            return float(np.exp(self._fast_hi.val(lnp_c)))
        if lnp < self._lnp_lo[0]:
            s = self._fast_lo.deriv(float(self._lnp_lo[0]))
            return float(np.exp(self._lne_lo[0] + s * (lnp - self._lnp_lo[0])))
        lnp_c = lnp if lnp < self._lnp_lo[-1] else float(self._lnp_lo[-1])
        return float(np.exp(self._fast_lo.val(lnp_c)))

    def cs2_of_p(self, p: float, side: str = "auto") -> float:
        if p <= 0.0:
            return 0.0
        lnp = float(np.log(p))
        if self.p_t is not None and (side == "plus" or (side == "auto" and p > self.p_t)):
            lnp_c = lnp if lnp > self._lnp_hi[0] else float(self._lnp_hi[0])
            lne, d = self._fast_hi.val_and_deriv(lnp_c)
            eps = float(np.exp(lne))
            return (p / eps) / (d if d > 1e-8 else 1e-8)
        lnp_c = lnp if lnp > self._lnp_lo[0] else float(self._lnp_lo[0])
        if lnp_c > self._lnp_lo[-1]:
            lnp_c = float(self._lnp_lo[-1])
        lne, d = self._fast_lo.val_and_deriv(lnp_c)
        if lnp < self._lnp_lo[0]:
            lne = float(self._lne_lo[0]) + d * (lnp - float(self._lnp_lo[0]))
        eps = float(np.exp(lne))
        return (p / eps) / (d if d > 1e-8 else 1e-8)
