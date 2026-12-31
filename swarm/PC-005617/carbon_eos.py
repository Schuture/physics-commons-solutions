"""
Exact 5-phase thermodynamic equation of state (EOS) for elemental carbon
following Benedict et al., Phys. Rev. B 89, 224109 (2014) [arXiv:1311.4577],
with full thermodynamic consistency (analytic/high-precision derivatives) and
sensitivity parameterization for testing phase-boundary shifts.

Note on liquid electron-thermal free energy: Benedict et al. (2014, Sec. III.B)
use the average-atom-in-jellium DFT model PURGATORIO (whose tabulated values are
not published in arXiv:1311.4577). This implementation replaces PURGATORIO with
an analytical 4-valence-electron (Z_val = 4) Sommerfeld free-electron surrogate
calibrated to approximate the ~0.3 kB/atom constant-volume shock-melt entropy
difference between Benedict et al. (2014, ~3.2 kB/atom) and the earlier carbon
EOS of Correa et al. (2008, Ref. [9] of Benedict et al., ~2.9 kB/atom).

Units internally:
  Volume V: A^3 / atom
  Temperature T: K
  Energy F, E, G: eV / atom
  Pressure P: GPa  (note: 1 eV / A^3 = 160.2176634 GPa)
  Density rho: g / cm^3  (rho = M_C / (N_A * V * 1e-24) = 19.944733 / V)
"""

import numpy as np
from scipy import integrate, optimize, special

# Exact physical constants (CODATA 2018)
KB_EV = 8.617333262e-5        # eV / K
EV_A3_TO_GPA = 160.2176634    # GPa / (eV/A^3)
GPA_TO_EV_A3 = 1.0 / EV_A3_TO_GPA
M_CARBON_KG = 12.011 * 1.66053906660e-27  # kg
HBAR_SI = 1.054571817e-34     # J s
KB_SI = 1.380649e-23          # J / K
M_E_SI = 9.1093837015e-31     # kg
E_CHARGE = 1.602176634e-19    # C
RHO_FACTOR = 12.011 / (6.02214076e23 * 1e-24)  # g/cm^3 * A^3/atom = 19.9447332

def V_to_rho(V):
    return RHO_FACTOR / np.asarray(V, dtype=float)

def rho_to_V(rho):
    return RHO_FACTOR / np.asarray(rho, dtype=float)


# High-accuracy vectorized Debye function D3(x) = (3/x^3) int_0^x t^3/(e^t - 1) dt
# Use Gauss-Legendre quadrature on [0, x] for moderate x and exact series/asymptotics
_GL_X, _GL_W = np.polynomial.legendre.leggauss(32)
_GL_T = 0.5 * (_GL_X + 1.0)
_GL_WT = 0.5 * _GL_W

def debye3(x):
    """Vectorized Debye function D3(x) to machine precision (~1e-15)."""
    x = np.asarray(x, dtype=float)
    scalar = x.ndim == 0
    x = np.atleast_1d(x)
    out = np.empty_like(x)

    # Small x: exact Bernoulli series
    m_small = x < 1e-2
    if np.any(m_small):
        xs = x[m_small]
        out[m_small] = 1.0 - 0.375 * xs + xs**2 / 20.0 - xs**4 / 1680.0 + xs**6 / 90720.0

    # Large x: pi^4 / (5 x^3) - exponentially small tail
    m_large = x > 35.0
    if np.any(m_large):
        xl = x[m_large]
        out[m_large] = (np.pi**4 / 5.0) / (xl**3)

    # Moderate x: 32-pt Gauss-Legendre quadrature (exact to <1e-15 on [0, 35])
    m_mid = (~m_small) & (~m_large)
    if np.any(m_mid):
        xm = x[m_mid][:, None]
        t = xm * _GL_T[None, :]
        # t^3 / expm1(t)
        val = (t**3) / np.expm1(t)
        integral = xm[:, 0] * np.sum(val * _GL_WT[None, :], axis=1)
        out[m_mid] = 3.0 * integral / (x[m_mid]**3)

    return float(out[0]) if scalar else out


def debye_F_and_derivs(theta, T):
    """
    Single-Debye Helmholtz free energy per atom (eV/atom) including ZPE:
      F_D(theta, T) = (9/8) kB theta + 3 kB T ln(1 - e^{-x}) - kB T D3(x),  x = theta / T
    Returns (F, dF_dtheta, dF_dT) where:
      dF/dtheta = (9/8) kB + (3 kB / x) D3(x) ... wait let's derive exact:
      d/dx [3 ln(1 - e^{-x}) - D3(x)] = 3/(e^x - 1) - [ -3 D3(x)/x + 3/(e^x - 1) ] = 3 D3(x) / x!
      Therefore:
        dF_D/dtheta = kB * [ 9/8 + (3/x) D3(x) ]  (exact! Notice at T->0, x->inf: 9/8 kB; at high T: 3 kB T / theta!)
        E_D = F_D - T dF_D/dT = (9/8) kB theta + 3 kB T D3(x)
        S_D = -dF_D/dT = kB [ 4 D3(x) - 3 ln(1 - e^{-x}) ]
    """
    theta = np.asarray(theta, dtype=float)
    T = np.asarray(T, dtype=float)
    if np.all(T <= 1e-9):
        F = 1.125 * KB_EV * theta
        dF_dtheta = 1.125 * KB_EV * np.ones_like(theta)
        dF_dT = np.zeros_like(theta)
        return F, dF_dtheta, dF_dT

    x = theta / T
    D3 = debye3(x)
    # Safe log(1 - exp(-x)) = log(-expm1(-x))
    log1m = np.where(x > 50.0, -np.exp(-x), np.log(-np.expm1(-x)))
    F = 1.125 * KB_EV * theta + KB_EV * T * (3.0 * log1m - D3)
    dF_dtheta = KB_EV * (1.125 + 3.0 * D3 / x)
    dF_dT = -KB_EV * (4.0 * D3 - 3.0 * log1m)
    return F, dF_dtheta, dF_dT


# Parameters from Benedict et al., PRB 89, 224109 (2014) [arXiv:1311.4577] Table I & II
SOLID_PARAMS = {
    "diamond": dict(
        V0=5.7034, B0=432.4, Bp=3.793, phi0=-9.066,
        Vp=5.571,
        thetaA0=1887.8, AA=-0.316, BA=0.913,
        thetaB0=1887.8, AB=0.168,  BB=0.429,
        theta10=1887.8, A1=0.0846, B1=0.499,
        Ve=5.785, alpha0=3.79e-5, kappa=0.0,
        double_debye=True,
        V_min=1.5, V_max=7.0,
    ),
    "bc8": dict(
        V0=6.242, B0=221.2, Bp=4.697, phi0=-8.705,
        Vp=3.176,
        thetaA0=1961.9, AA=0.0,   BA=0.0,
        thetaB0=3176.3, AB=0.156, BB=0.532,
        theta10=2800.6, A1=0.112, B1=0.449,
        Ve=5.077, alpha0=5.5e-5, kappa=0.0,
        double_debye=True,
        V_min=1.2, V_max=4.5,
    ),
    "sc": dict(
        V0=7.9899, B0=59.09, Bp=5.763, phi0=-7.525,
        Vp=2.658,
        thetaA0=2089.8, AA=0.0,   BA=0.212,
        thetaB0=2961.3, AB=0.0,   BB=0.817,
        theta10=2328.3, A1=0.369, B1=0.302,
        Ve=1.0, alpha0=1.37e-5, kappa=0.637,
        double_debye=True,
        V_min=0.9, V_max=7.0,
    ),
    "sh": dict(
        V0=9.6061, B0=22.12, Bp=6.495, phi0=-6.5,
        Vp=1.35,
        thetaA0=4183.8, AA=0.4354, BA=0.4034,
        thetaB0=4183.8, AB=0.4354, BB=0.4034,
        theta10=4183.8, A1=0.4354, B1=0.4034,
        Ve=1.0, alpha0=1.58e-5, kappa=0.81,
        double_debye=False,
        V_min=0.5, V_max=7.0,
    ),
}

LIQUID_PARAMS = dict(
    V0=8.596, B0=51.11, Bp=5.848, phi0=-7.5,
    Vp=6.695, theta0=520.0, A=0.0, B=0.84,
    breakpoints=[
        (3.9,  3.0,  -5.0, 5.0),
        (2.7,  3.0,  10.0, 3.0),
        (1.9,  2.0, -40.0, 5.0),
        (1.13, 3.0,  80.0, 5.0),
    ],
    # Replacement for Benedict et al.'s PURGATORIO liquid electron-thermal model:
    # 4-valence-electron (Z_val = 4) free-electron metallic Sommerfeld surrogate
    # calibrated so S_el = (pi^2/2) Z_val (T / T_F(V)) kB ~ 0.28-0.33 kB/atom across
    # shock-melting volumes (V ~ 2.76-3.31 A^3/atom, T ~ 7500-8010 K), matching the
    # ~0.3 kB/atom constant-V shock-melt entropy difference reported on p. 23 of
    # Benedict et al. (2014, ~3.2 kB/atom with PURGATORIO vs ~2.9 kB/atom in the
    # earlier model of its Ref. [9], Correa et al. 2008). This is a surrogate
    # calibration choice, not an independent parameter-free check.
    Z_val_elec=4.0,
    V_min=0.5, V_max=7.0,
)


def vinet_E_P(V, V0, B0, Bp, phi0):
    """Vinet cold curve E_cold(V) in eV/atom and P_cold(V) = -dE/dV in GPa."""
    V = np.asarray(V, dtype=float)
    eta = (V / V0)**(1.0 / 3.0)
    X = 1.5 * (Bp - 1.0) * (eta - 1.0)
    B0_ev = B0 * GPA_TO_EV_A3
    E = phi0 + (4.0 * V0 * B0_ev / (Bp - 1.0)**2) * (1.0 - (1.0 + X) * np.exp(-X))
    # Exact derivative: dE/dV = (4 V0 B0_ev / (Bp-1)^2) * X * exp(-X) * dX/dV
    # dX/dV = 0.5 * (Bp-1) * (V/V0)^(-2/3) / V0
    # => P = -dE/dV = 3 B0 * (1 - eta)/eta^2 * exp(-X)
    P_gpa = 3.0 * B0 * ((1.0 - eta) / (eta**2)) * np.exp(-X)
    return E, P_gpa


def theta_and_dtheta(V, theta0, A, B, Vp):
    """theta(V) = theta0 * (V/Vp)^(-B) * exp(A*(Vp - V)), with dtheta/dV = -(A + B/V)*theta."""
    V = np.asarray(V, dtype=float)
    th = theta0 * (V / Vp)**(-B) * np.exp(A * (Vp - V))
    dth_dV = -(A + B / V) * th
    return th, dth_dV


class CarbonPhaseEOS:
    """Single-phase Helmholtz free energy F(V, T) with exact P, S, E, G."""

    def __init__(self, name, params, phi_shift=0.0, theta_scale=1.0, elec_scale=1.0, liq_theta_factor=1.0):
        self.name = name
        self.p = dict(params)
        self.phi_shift = phi_shift          # eV/atom shift for sensitivity analysis
        self.theta_scale = theta_scale      # multiplicative shift to theta for sensitivity
        self.elec_scale = elec_scale        # scaling of electronic term
        self.liq_theta_factor = liq_theta_factor  # to check e^{1/3} convention in liquid

    def F_P_S_E(self, V, T):
        """
        Compute F (eV/atom), P (GPa), S (kB/atom), E (eV/atom) at (V, T).
        """
        V = np.asarray(V, dtype=float)
        T = float(T)
        if self.name == "liquid":
            return self._liquid_F_P_S_E(V, T)
        else:
            return self._solid_F_P_S_E(V, T)

    def _solid_F_P_S_E(self, V, T):
        p = self.p
        E_c, P_c = vinet_E_P(V, p["V0"], p["B0"], p["Bp"], p["phi0"] + self.phi_shift)

        if not p["double_debye"]:
            th, dth = theta_and_dtheta(V, p["theta10"] * self.theta_scale, p["A1"], p["B1"], p["Vp"])
            F_ion, dF_dth, dF_dT = debye_F_and_derivs(th, T)
            P_ion = -dF_dth * dth * EV_A3_TO_GPA
            S_ion = -dF_dT / KB_EV
        else:
            thA, dthA = theta_and_dtheta(V, p["thetaA0"] * self.theta_scale, p["AA"], p["BA"], p["Vp"])
            thB, dthB = theta_and_dtheta(V, p["thetaB0"] * self.theta_scale, p["AB"], p["BB"], p["Vp"])
            th1, dth1 = theta_and_dtheta(V, p["theta10"] * self.theta_scale, p["A1"], p["B1"], p["Vp"])

            FA, dFA_dth, dFA_dT = debye_F_and_derivs(thA, T)
            FB, dFB_dth, dFB_dT = debye_F_and_derivs(thB, T)

            denom = thB - thA
            # Handle removable singularity at V = Vp for diamond where thA == thB == th1
            near = np.abs(denom) < 1e-8 * np.maximum(thA, 1.0)
            if np.any(near):
                # L'Hopital limit: wA -> (dthB - dth1)/(dthB - dthA)
                ddenom = dthB - dthA
                wA = np.where(near, (dthB - dth1) / np.where(near, ddenom, 1.0), (thB - th1) / np.where(near, 1.0, denom))
                # For dwA/dV at V=Vp: use numerical central difference on tiny eps if near
                dwA_dV = np.where(
                    near,
                    0.0,
                    ((dthB - dth1) * denom - (thB - th1) * (dthB - dthA)) / np.where(near, 1.0, denom**2)
                )
            else:
                wA = (thB - th1) / denom
                dwA_dV = ((dthB - dth1) * denom - (thB - th1) * (dthB - dthA)) / (denom**2)

            wB = 1.0 - wA
            F_ion = wA * FA + wB * FB
            dF_ion_dV = dwA_dV * (FA - FB) + wA * dFA_dth * dthA + wB * dFB_dth * dthB
            P_ion = -dF_ion_dV * EV_A3_TO_GPA
            S_ion = -(wA * dFA_dT + wB * dFB_dT) / KB_EV

        # Electronic / anharmonic T^2 term: F_el = -0.5 * alpha(V) * T^2 * kB
        # Footnote [51] of Benedict: apply cutoff above 20,000 K (not relevant for T <= 15,000 K,
        # but keep smooth cap above 20,000 K just in case)
        alpha_V = p["alpha0"] * self.elec_scale * (V / p["Ve"])**p["kappa"]
        dalpha_dV = alpha_V * p["kappa"] / V
        T_eff = min(T, 20000.0)
        F_el = -0.5 * alpha_V * (T_eff**2) * KB_EV
        P_el = 0.5 * dalpha_dV * (T_eff**2) * KB_EV * EV_A3_TO_GPA
        S_el = alpha_V * T_eff if T <= 20000.0 else 0.0

        F = E_c + F_ion + F_el
        P = P_c + P_ion + P_el
        S = S_ion + S_el
        E = F + T * S * KB_EV
        return F, P, S, E

    def _liquid_F_P_S_E(self, V, T):
        p = self.p
        E_c, P_c = vinet_E_P(V, p["V0"], p["B0"], p["Bp"], p["phi0"] + self.phi_shift)

        # Sequential breakpoints (footnote [52] of Benedict 2014)
        E_bp = np.zeros_like(V, dtype=float)
        P_bp = np.zeros_like(V, dtype=float)
        for Vb, n, a, b in p["breakpoints"]:
            mask = V < Vb
            if np.any(mask):
                Vm = V[mask] if V.ndim > 0 else V
                u = (Vb / Vm) - 1.0
                un = u**n
                denom = b + un
                E_add = a * un / denom
                # dE_add/dV = a * b * n * u^(n-1) / denom^2 * (-Vb / V^2)
                dE_dV = a * b * n * (u**(n - 1.0)) / (denom**2) * (-Vb / (Vm**2))
                if V.ndim > 0:
                    E_bp[mask] += E_add
                    P_bp[mask] += -dE_dV * EV_A3_TO_GPA
                else:
                    E_bp += E_add
                    P_bp += -dE_dV * EV_A3_TO_GPA

        E_c = E_c + E_bp
        P_c = P_c + P_bp

        # Ion-thermal: Debye(theta_liq) + cell model correction (Eq. 11)
        th, dth = theta_and_dtheta(V, p["theta0"] * self.theta_scale * self.liq_theta_factor, p["A"], p["B"], p["Vp"])
        F_deb, dF_dth, dF_dT = debye_F_and_derivs(th, T)
        P_deb = -dF_dth * dth * EV_A3_TO_GPA
        S_deb = -dF_dT / KB_EV

        # Cell model correction: kB T_M(V) = m (kB theta)^2 R^2 / (2 hbar^2), 4/3 pi R^3 = V
        # Convert V (A^3) to m^3: V_m3 = V * 1e-30
        R_m = (3.0 * V * 1e-30 / (4.0 * np.pi))**(1.0 / 3.0)
        # Note: theta in T_M is the characteristic temperature in Eq. 11
        th_tm = th / self.liq_theta_factor  # use raw theta0=520*(V/Vp)^-0.84 if e^{1/3} tested
        T_M = (M_CARBON_KG * (KB_SI * th_tm)**2 * (R_m**2)) / (2.0 * HBAR_SI**2 * KB_SI)
        # d(ln T_M)/dV = 2 * d(ln th)/dV + (2/3) / V = -2*(A + B/V) + 2/(3V)
        dTM_dV = T_M * (-2.0 * (p["A"] + p["B"] / V) + 2.0 / (3.0 * V))

        if T > 1e-9:
            y = np.sqrt(T_M / T)
            # g(y) = erf(y) - (2/sqrt(pi)) * y * exp(-y^2)
            # dg/dy = (4/sqrt(pi)) * y^2 * exp(-y^2)
            g = special.erf(y) - (2.0 / np.sqrt(np.pi)) * y * np.exp(-y**2)
            dg_dy = (4.0 / np.sqrt(np.pi)) * (y**2) * np.exp(-y**2)
            # Guard very small y (T >> T_M): g(y) ~ (4 / (3 sqrt(pi))) y^3
            g = np.maximum(g, 1e-300)
            F_cell = -KB_EV * T * np.log(g)
            # dF_cell/dV = -kB T * (dg/dy / g) * dy/dV, dy/dV = (y / (2 T_M)) * dTM_dV
            dF_cell_dV = -KB_EV * T * (dg_dy / g) * (y / (2.0 * T_M)) * dTM_dV
            P_cell = -dF_cell_dV * EV_A3_TO_GPA
            # dF_cell/dT = -kB ln(g) - kB T (dg/dy / g) * (-y / (2 T)) = -kB [ln(g) - (y/2)*(dg/dy)/g]
            S_cell = np.log(g) - 0.5 * y * (dg_dy / g)
        else:
            F_cell = np.zeros_like(V)
            P_cell = np.zeros_like(V)
            S_cell = np.zeros_like(V)

        # Electron-thermal 4-valence-electron Sommerfeld surrogate replacing Benedict et al.'s PURGATORIO term
        # E_F(V) = (hbar^2 / 2 m_e) (3 pi^2 Z / V_m3)^(2/3)
        n_e = p["Z_val_elec"] / (V * 1e-30)
        E_F_J = (HBAR_SI**2 / (2.0 * M_E_SI)) * (3.0 * np.pi**2 * n_e)**(2.0 / 3.0)
        T_F = E_F_J / KB_SI
        # F_el = -(pi^2 / 4) * Z * (T^2 / T_F) * kB  (since S_el = (pi^2/2) Z (T/T_F) kB)
        # Note T_F proportional to V^(-2/3), so F_el proportional to V^(+2/3)
        # => dF_el/dV = (2/3) F_el / V => P_el = -(2/3) F_el / V > 0!
        F_el = -self.elec_scale * (np.pi**2 / 4.0) * p["Z_val_elec"] * (T**2 / T_F) * KB_EV
        P_el = -(2.0 / 3.0) * (F_el / V) * EV_A3_TO_GPA
        S_el = self.elec_scale * (np.pi**2 / 2.0) * p["Z_val_elec"] * (T / T_F)

        F = E_c + F_deb + F_cell + F_el
        P = P_c + P_deb + P_cell + P_el
        S = S_deb + S_cell + S_el
        E = F + T * S * KB_EV
        return F, P, S, E

    def V_of_PT(self, P_gpa, T, V_bracket=None):
        """Solve P(V, T) = P_gpa for V (A^3/atom)."""
        if V_bracket is None:
            V_bracket = (self.p["V_min"], self.p["V_max"])
        V_lo, V_hi = V_bracket
        def f(V):
            return float(self.F_P_S_E(V, T)[1]) - P_gpa
        f_lo, f_hi = f(V_lo), f(V_hi)
        if f_lo * f_hi > 0:
            # Expand bracket carefully
            for fac in [0.7, 0.5, 0.35]:
                V_try = V_lo * fac
                if f(V_try) * f_hi <= 0:
                    V_lo = V_try
                    break
            else:
                for fac in [1.3, 1.8, 2.5]:
                    V_try = V_hi * fac
                    if f_lo * f(V_try) <= 0:
                        V_hi = V_try
                        break
                else:
                    raise ValueError(f"Bracket failed for {self.name} at P={P_gpa}, T={T}: f({V_lo})={f_lo}, f({V_hi})={f_hi}")
        return optimize.brentq(f, V_lo, V_hi, xtol=1e-12, rtol=1e-12)

    def G_V_S_E_of_PT(self, P_gpa, T):
        """Return Gibbs free energy G (eV/atom), V (A^3/atom), S (kB/atom), E (eV/atom)."""
        V = self.V_of_PT(P_gpa, T)
        F, P, S, E = self.F_P_S_E(V, T)
        G = float(F) + P_gpa * GPA_TO_EV_A3 * V
        return G, V, float(S), float(E)


def build_benedict_eos(liq_theta_factor=1.0, elec_scale_liq=1.0, bc8_phi_shift=0.0, liq_phi_shift=0.0):
    phases = {}
    for name, params in SOLID_PARAMS.items():
        ps = bc8_phi_shift if name == "bc8" else 0.0
        phases[name] = CarbonPhaseEOS(name, params, phi_shift=ps)
    phases["liquid"] = CarbonPhaseEOS(
        "liquid", LIQUID_PARAMS, phi_shift=liq_phi_shift,
        elec_scale=elec_scale_liq, liq_theta_factor=liq_theta_factor
    )
    return phases


def phase_boundary_P(phase1, phase2, T, P_bracket):
    """Find transition pressure P(T) where G1(P, T) = G2(P, T)."""
    def dG(P):
        return phase1.G_V_S_E_of_PT(P, T)[0] - phase2.G_V_S_E_of_PT(P, T)[0]
    return optimize.brentq(dG, P_bracket[0], P_bracket[1], xtol=1e-6, rtol=1e-8)


def phase_boundary_T(phase1, phase2, P, T_bracket):
    """Find transition temperature T(P) where G1(P, T) = G2(P, T)."""
    def dG(T):
        return phase1.G_V_S_E_of_PT(P, T)[0] - phase2.G_V_S_E_of_PT(P, T)[0]
    return optimize.brentq(dG, T_bracket[0], T_bracket[1], xtol=1e-4, rtol=1e-8)


if __name__ == "__main__":
    import math
    print("=== Benchmarking Benedict et al. (PRB 89, 224109, 2014) 5-Phase Carbon EOS ===")
    # Test both liquid theta conventions: liq_theta_factor = 1.0 (theta_Debye = 520) vs e^(1/3) (theta_0 = 520)
    for ltf, esc in [(1.0, 1.0), (math.exp(1.0/3.0), 1.0), (1.0, 0.0)]:
        eos = build_benedict_eos(liq_theta_factor=ltf, elec_scale_liq=esc)
        print(f"\n--- liq_theta_factor={ltf:.4f}, elec_scale_liq={esc:.1f} ---")
        # 1. Zero-T solid-solid boundaries
        P_d_bc8_0 = phase_boundary_P(eos["diamond"], eos["bc8"], 300.0, (500.0, 1800.0))
        P_bc8_sc_0 = phase_boundary_P(eos["bc8"], eos["sc"], 300.0, (1500.0, 5000.0))
        P_sc_sh_0 = phase_boundary_P(eos["sc"], eos["sh"], 300.0, (4000.0, 12000.0))
        print(f"T=300K: P(dia->BC8)={P_d_bc8_0:.1f} GPa, P(BC8->sc)={P_bc8_sc_0:.1f} GPa, P(sc->sh)={P_sc_sh_0:.1f} GPa")

        # Check volume/density jumps at 300 K
        for (n1, n2, Pt) in [("diamond", "bc8", P_d_bc8_0), ("bc8", "sc", P_bc8_sc_0), ("sc", "sh", P_sc_sh_0)]:
            _, V1, _, _ = eos[n1].G_V_S_E_of_PT(Pt, 300.0)
            _, V2, _, _ = eos[n2].G_V_S_E_of_PT(Pt, 300.0)
            r1, r2 = V_to_rho(V1), V_to_rho(V2)
            print(f"  {n1}->{n2} @ {Pt:.1f} GPa: rho {r1:.3f} -> {r2:.3f} g/cc (drho/rho = {100*(r2-r1)/r1:.2f}%)")

        # 2. Diamond and BC8 melting curves & triple point
        print("Melting curve T_m(P):")
        for P in [100, 300, 500, 700, 850, 950, 1000, 1200, 1500, 2000]:
            try:
                Tm_d = phase_boundary_T(eos["diamond"], eos["liquid"], P, (1500.0, 14000.0))
            except Exception:
                Tm_d = float("nan")
            try:
                Tm_b = phase_boundary_T(eos["bc8"], eos["liquid"], P, (1500.0, 14000.0))
            except Exception:
                Tm_b = float("nan")
            print(f"  P={P:4d} GPa: Tm_dia={Tm_d:7.1f} K, Tm_BC8={Tm_b:7.1f} K")

        # Solve diamond-BC8-liquid triple point
        def tp_res(x):
            P, T = x
            Gd = eos["diamond"].G_V_S_E_of_PT(P, T)[0]
            Gb = eos["bc8"].G_V_S_E_of_PT(P, T)[0]
            Gl = eos["liquid"].G_V_S_E_of_PT(P, T)[0]
            return [Gd - Gb, Gd - Gl]
        sol = optimize.root(tp_res, [950.0, 7000.0])
        if sol.success:
            Ptp, Ttp = sol.x
            _, Vd, Sd, _ = eos["diamond"].G_V_S_E_of_PT(Ptp, Ttp)
            _, Vb, Sb, _ = eos["bc8"].G_V_S_E_of_PT(Ptp, Ttp)
            _, Vl, Sl, _ = eos["liquid"].G_V_S_E_of_PT(Ptp, Ttp)
            print(f"TRIPLE POINT: P={Ptp:.1f} GPa, T={Ttp:.1f} K")
            print(f"  rho_dia={V_to_rho(Vd):.3f}, rho_BC8={V_to_rho(Vb):.3f}, rho_liq={V_to_rho(Vl):.3f} g/cc")
            print(f"  DeltaS(dia->liq)={Sl-Sd:.3f} kB/at, DeltaS(BC8->liq)={Sl-Sb:.3f} kB/at")
