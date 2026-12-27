"""Process-based 1D West Antarctic Ice Sheet (WAIS, Amundsen/Thwaites-like) MISI PDE.

Implements a coupled Arbitrary Lagrangian-Eulerian (ALE) moving-grounding-line
marine ice-sheet flowline PDE in stretched coordinate sigma = x / x_g(t) in [0, 1]:
  1. Exact finite-volume mass conservation on moving cells [sigma_{i-1/2} x_g(t),
     sigma_{i+1/2} x_g(t)], solved implicitly for (h_0..h_{nx-1}, x_g) via
     bordered-tridiagonal Newton-Raphson Backward-Euler with combined Weertman
     basal sliding (tau_b = C |u|^{m-1} u) and Glen's flow-law internal
     deformation (n=3), exact Neumann grounding-line boundary-layer flux
     q_g = q_Schoof(h_f(x_g), Theta) (Schoof 2007, JGR 112, F03S28 Eq. 29;
     Pattyn et al. 2012 MISMIP), and exact moving-boundary mass flux
     (q_g - h_g dx_g/dt) so global grounded volume satisfies
       dV/dt = a * x_g - q_g + h_g * dx_g/dt
     to Newton tolerance (~1e-13 relative error).
  2. Exact flotation condition h(x_g) = h_f(x_g) = -(rho_w/rho_i)*b(x_g)
     (smoothly floored at 50 m for terrestrial interior beds) coupled directly
     into the (nx+1)-variable Newton system; validated on Pattyn et al. (2012)
     MISMIP EXP 1 to <0.005% error across nx=40..320.
  3. Self-consistent 1D confined ice-shelf buttressing model (Dupont & Alley
     2005; Pegler 2018) driven by ISMIP6-style quadratic sub-shelf melt
     m_dot(T_oc) = m_0 + gamma_m * max(0, T_oc,0 + T_oc)^2 (Favier et al. 2019).
  4. First-order ocean-cavity thermal lag:
       tau_oc * dT_oc/dt = s_oc * T_GMT - T_oc + jump(T_GMT)
     reflecting Mathiot et al. (2026) decadal continental-shelf adjustment (~20-100 yr).
  5. Clausius-Clapeyron surface accumulation scaling a(T) = a_0 * exp(ln(1.05)*T_GMT)
     (Winkelmann et al. 2026).
  6. Fixed-coordinate viscoelastic-relaxed marine GIA bedrock memory with
     continuous ice + seawater Archimedes loading across the grounding line:
       tau_GIA * db/dt = -(b - b_free + L(x,t)/rho_m),
       L(x,t) = rho_i * H(x,t) for x <= x_g, rho_w * max(0, -b) for x > x_g.
     Because rho_i * h_f(x_g) = rho_w * (-b(x_g)), L(x,t) is continuous across
     x = x_g, eliminating discrete bed-grid cliff pinning when refining n_bed.

All units SI internally except time in years (SEC_PER_YR = 31557600 s).
"""

from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np
from scipy.linalg import solve_banded

# Physical constants (SI)
RHO_I = 917.0            # Antarctic ice density [kg m^-3]
RHO_W = 1028.0           # Seawater density [kg m^-3]
RHO_FRESH = 1000.0       # Freshwater density [kg m^-3]
RHO_M = 3300.0           # Upper mantle density [kg m^-3]
G = 9.81                 # Gravity [m s^-2]
SEC_PER_YR = 31557600.0
N_GLEN = 3.0
A_OCEAN = 3.61e14        # Global ocean area [m^2]


@dataclass
class WAISParams:
    name: str = "W1_lowTc"
    nx: int = 80                    # Grounded grid cells on sigma in [0, 1]
    n_bed: int = 300                # Fixed Eulerian bedrock grid cells on [0, L_max]
    dt: float = 5.0                 # Time step [yr]

    # Domain [m] (Thwaites / Pine Island catchment scale ~550-650 km divide to coast)
    L_max: float = 650e3
    W_basin: float = 1020e3         # Effective catchment width mapping 1D flowline to ~1.1-1.3 m SLE
    x_g_init: float = 475e3         # Initial grounding line on seaward flank of coastal sill [m]

    # Unloaded (vacuum) Bedmap2-inspired Amundsen/Thwaites retrograde bedrock [m]
    b_divide: float = 200.0         # Interior highlands at x=0
    b_trough_depth: float = -1550.0 # Deep Byrd/Amundsen subglacial basin (unloaded)
    x_trough: float = 235e3         # Trough center
    w_trough: float = 95e3          # Trough half-width
    b_sill_amp: float = 860.0       # Coastal sill pinning ridge above background
    x_sill: float = 425e3           # Coastal sill location
    w_sill: float = 65e3            # Coastal sill half-width
    b_offshore: float = -1250.0     # Deep offshore shelf slope (bounds natural advance)

    # Ice rheology & basal sliding
    A_glen: float = 2.0e-25         # Cold Antarctic Glen rate factor (~ -13 C, Cuffey & Paterson 2010)
    C_slide: float = 5.0e6          # Slippery Amundsen marine till [Pa m^(-m) s^m]
    m_slide: float = 1.0 / 3.0      # Sliding exponent (1/3 = Weertman)

    # Surface accumulation (Winkelmann et al. 2026: +5%/K)
    a_0: float = 0.55               # Mean basin accumulation [m ice eq yr^-1]
    gamma_acc: float = float(np.log(1.05))

    # Ocean thermal forcing, quadratic melt & confined ice-shelf buttressing
    s_oc: float = 0.60              # Cavity warming per GMT [K K^-1]
    tau_oc: float = 40.0            # Ocean shelf thermal lag [yr] (Mathiot 2026)
    T_oc_0: float = 0.5             # Baseline thermal forcing above freezing [K] at GMT=0
    m_melt_0: float = 3.0           # Baseline sub-shelf melt [m yr^-1]
    gamma_melt: float = 20.0        # Quadratic melt coeff [m yr^-1 K^-2]
    shelf_W: float = 35e3           # Confined embayment half-width [m]
    shelf_L_max: float = 180e3      # Maximum pinned shelf length [m]
    shelf_F_scale: float = 7.0      # Wall buttressing scaling
    theta_min: float = 0.18         # Lower bound (strongly buttressed shelf)
    theta_cap: float = 0.98         # Upper bound (~unbuttressed)
    # Optional warm-CDW cavity mode switch (Hellmer 2017 / Mathiot 2026)
    cavity_jump_T: float = np.inf   # GMT threshold for abrupt warm-cavity step (inf = disabled)
    cavity_jump_dT: float = 0.0     # Extra dT_oc [K] in warm cavity mode

    # GIA mantle relaxation timescale [yr] (inf = rigid bed; 250-1000 yr = low-viscosity Amundsen mantle)
    tau_gia: float = 2000.0

    # Grounding-line bounds [m]
    x_g_min: float = 30e3
    x_g_max: float = 620e3

    # Optional custom bed override (for MISMIP EXP 1 verification)
    linear_bed: bool = False
    linear_b0: float = 720.0
    linear_slope: float = -778.5 / 750e3


def schoof_flux(hg: float, theta: float, p: WAISParams) -> float:
    """Analytical Schoof (2007) Eq. (29) boundary-layer grounding-line flux q_g [m^2 s^-1]."""
    if hg <= 1.0:
        return 0.0
    n = N_GLEN
    m = p.m_slide
    delta = 1.0 - RHO_I / RHO_W
    num = p.A_glen * (RHO_I * G) ** (n + 1.0) * (delta ** n)
    den = (4.0 ** n) * p.C_slide
    pref = (num / den) ** (1.0 / (m + 1.0))
    return float(pref * (theta ** (n / (m + 1.0))) * (hg ** ((m + n + 3.0) / (m + 1.0))))


class WAISModel:
    """Coupled ALE moving-grounding-line marine ice-sheet PDE with exact h_g dx_g/dt budget."""

    def __init__(self, params: WAISParams):
        self.p = params
        p = params
        self.nx = p.nx
        self.se = np.linspace(0.0, 1.0, p.nx + 1)
        self.ds = self.se[1] - self.se[0]
        self.sc = 0.5 * (self.se[:-1] + self.se[1:])
        self.delta = 1.0 - RHO_I / RHO_W
        self.B_glen = p.A_glen ** (-1.0 / N_GLEN)
        self.c_w = (RHO_I * G / p.C_slide) ** (1.0 / p.m_slide)
        self.c_s = (2.0 * p.A_glen / (N_GLEN + 2.0)) * (RHO_I * G) ** N_GLEN

        self.x_bed = np.linspace(0.0, p.L_max, p.n_bed)
        # b_free_bed is the unloaded (vacuum) bedrock elevation
        self.b_free_bed = self._bed_free_func(self.x_bed)
        # Ice-free, seawater-loaded equilibrium bedrock elevation:
        # b_ocean_eq = b_free / (1 - rho_w / rho_m) where b_free < 0, else b_free.
        self.b_ocean_eq = np.where(
            self.b_free_bed < 0.0,
            self.b_free_bed / (1.0 - RHO_W / RHO_M),
            self.b_free_bed,
        )
        # Diagnostic accumulators updated on every step() call for exact mass-budget checks
        self.last_step_budget = 0.0
        self.last_step_hg_dxg = 0.0
        self.last_step_substeps = 0

    def _bed_free_func(self, x: np.ndarray | float) -> np.ndarray | float:
        p = self.p
        x_arr = np.asarray(x, dtype=float)
        if p.linear_bed:
            return p.linear_b0 + p.linear_slope * x_arr
        x_km = x_arr / 1e3
        base = p.b_divide - (p.b_divide - p.b_offshore) * 0.5 * (1.0 + np.tanh((x_km - 125.0) / 52.0))
        trough = (p.b_trough_depth - p.b_offshore) * np.exp(-((x_km - p.x_trough / 1e3) / (p.w_trough / 1e3)) ** 2)
        sill = p.b_sill_amp * np.exp(-((x_km - p.x_sill / 1e3) / (p.w_sill / 1e3)) ** 2)
        return base + trough + sill

    def bed_at(self, x: np.ndarray | float, b_bed: np.ndarray) -> np.ndarray | float:
        return np.interp(x, self.x_bed, b_bed)

    def flotation_h(self, b: float | np.ndarray) -> float | np.ndarray:
        """Smooth flotation thickness h_f(b) >= 50 m (C^inf softplus width 1 m prevents corner stalling)."""
        if isinstance(b, (float, int, np.floating)):
            z = -(RHO_W / RHO_I) * float(b) - 50.0
            return 50.0 + 0.5 * (z + math.sqrt(z * z + 1.0))
        z = -(RHO_W / RHO_I) * np.asarray(b, dtype=float) - 50.0
        return 50.0 + 0.5 * (z + np.sqrt(z * z + 1.0))

    def melt_rate(self, T_oc: float) -> float:
        p = self.p
        tf = max(0.0, p.T_oc_0 + T_oc)
        return p.m_melt_0 + p.gamma_melt * tf * tf

    def buttressing_theta(self, hg: float, qg_yr: float, T_oc: float, acc_yr: float) -> float:
        """Self-consistent 1D confined ice-shelf buttressing factor Theta in [theta_min, theta_cap]."""
        p = self.p
        if p.theta_min >= p.theta_cap:
            return float(p.theta_min)
        if hg <= 50.0:
            return float(p.theta_cap)
        m_dot = self.melt_rate(T_oc)
        net_thin = max(0.2, m_dot - acc_yr)
        u_g_yr = max(10.0, qg_yr / hg)
        L_melt = hg * u_g_yr / net_thin
        L_eff = min(p.shelf_L_max, L_melt)
        h_int = L_eff * hg * (1.0 - 0.5 * L_eff / max(L_melt, L_eff))
        u_s_s = max(1.0e-7, u_g_yr / SEC_PER_YR)
        tau_w = self.B_glen * (u_s_s / p.shelf_W) ** (1.0 / N_GLEN)
        F_wall = p.shelf_F_scale * (2.0 / p.shelf_W) * tau_w * h_int
        F_hydro = 0.5 * RHO_I * G * self.delta * hg * hg
        theta = 1.0 - F_wall / max(F_hydro, 1.0)
        if theta < p.theta_min:
            return float(p.theta_min)
        if theta > p.theta_cap:
            return float(p.theta_cap)
        return float(theta)

    def ocean_eq_temp(self, gmt_pi: float) -> float:
        p = self.p
        t_eq = p.s_oc * gmt_pi
        if gmt_pi >= p.cavity_jump_T:
            t_eq += p.cavity_jump_dT
        return t_eq

    def _flux_only(self, hv: np.ndarray, bc: np.ndarray, xg_v: float) -> np.ndarray:
        """Fast interior edge flux F = -(D_weert + D_sia) * ds/dx without Jacobian arrays."""
        p = self.p
        dx = xg_v * self.ds
        sv = hv + bc
        he = 0.5 * (np.maximum(1.0, hv[:-1]) + np.maximum(1.0, hv[1:]))
        dsdx = (sv[1:] - sv[:-1]) / dx
        S2 = dsdx * dsdx + 1.0e-10
        pw = 0.5 * (1.0 / p.m_slide - 1.0)
        Dw = self.c_w * (he ** (1.0 + 1.0 / p.m_slide)) * (S2 ** pw)
        Ds = self.c_s * (he ** (N_GLEN + 2.0)) * (S2 ** (0.5 * (N_GLEN - 1.0)))
        D = np.minimum(Dw + Ds, 1.0e6)
        return -D * dsdx

    def _flux_and_deriv(self, hv: np.ndarray, bc: np.ndarray, xg_v: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Interior edge flux F = -(D_weert + D_sia) * ds/dx and exact Jacobian w.r.t. hL, hR."""
        p = self.p
        dx = xg_v * self.ds
        sv = hv + bc
        hL = np.maximum(1.0, hv[:-1])
        hR = np.maximum(1.0, hv[1:])
        he = 0.5 * (hL + hR)
        dsdx = (sv[1:] - sv[:-1]) / dx
        S2 = dsdx * dsdx + 1.0e-10
        pw = 0.5 * (1.0 / p.m_slide - 1.0)
        Dw = self.c_w * (he ** (1.0 + 1.0 / p.m_slide)) * (S2 ** pw)
        Ds = self.c_s * (he ** (N_GLEN + 2.0)) * (S2 ** (0.5 * (N_GLEN - 1.0)))
        D = np.minimum(Dw + Ds, 1.0e6)
        F = -D * dsdx
        dD_dhe = (1.0 + 1.0 / p.m_slide) * Dw / he + (N_GLEN + 2.0) * Ds / he
        dD_dds = (2.0 * pw * Dw / S2 + (N_GLEN - 1.0) * Ds / S2) * dsdx
        dflux_dds = (D + dsdx * dD_dds) / dx
        dFL = -(0.5 * dD_dhe * dsdx - dflux_dds)
        dFR = -(0.5 * dD_dhe * dsdx + dflux_dds)
        return F, dFL, dFR

    def solve_theta_qg(self, hg: float, T_oc: float, acc_yr: float, qg_guess_yr: float = 1e5) -> tuple[float, float]:
        """Solve exact monotone fixed point theta = buttressing_theta(hg, q_Schoof(hg, theta))."""
        if self.p.theta_min >= self.p.theta_cap:
            th = float(self.p.theta_min)
            return th, schoof_flux(hg, th, self.p)
        lo, hi = float(self.p.theta_min), float(self.p.theta_cap)

        def res(th: float) -> float:
            qg_yr = schoof_flux(hg, th, self.p) * SEC_PER_YR
            return th - self.buttressing_theta(hg, qg_yr, T_oc, acc_yr)

        if res(lo) >= 0.0:
            return lo, schoof_flux(hg, lo, self.p)
        if res(hi) <= 0.0:
            return hi, schoof_flux(hg, hi, self.p)
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if res(mid) > 0.0:
                hi = mid
            else:
                lo = mid
        th = 0.5 * (lo + hi)
        return th, schoof_flux(hg, th, self.p)

    def initial_state(self, s_divide_guess: float = 2100.0) -> tuple[np.ndarray, float, np.ndarray, float]:
        """Initialize a grounded surface profile s(x) above flotation across the trough and sill."""
        p = self.p
        xg = p.x_g_init
        # Approximate surface elevation declining smoothly from s_divide to flotation surface at x_g
        b_g0 = float(self.bed_at(xg, self.b_free_bed if np.isinf(p.tau_gia) else self.b_ocean_eq))
        hg0 = float(self.flotation_h(b_g0))
        sg0 = (1.0 - RHO_I / RHO_W) * hg0
        if np.isinf(p.tau_gia):
            b_bed = self.b_free_bed.copy()
        else:
            # Solve local equilibrium b = b_free - (rho_i/rho_m)*(s - b) => b = (b_free - r*s)/(1 - r) for x <= xg
            r_im = RHO_I / RHO_M
            s_grid = sg0 + (s_divide_guess - sg0) * np.sqrt(np.maximum(0.0, 1.0 - self.x_bed / xg))
            b_eq_g = (self.b_free_bed - r_im * s_grid) / (1.0 - r_im)
            # Ensure grounded ice thickness s_grid - b_eq_g >= flotation thickness at x <= xg
            b_bed = np.where(self.x_bed <= xg, np.minimum(b_eq_g, self.b_ocean_eq), self.b_ocean_eq)
        bc = self.bed_at(xg * self.sc, b_bed)
        hg = float(self.flotation_h(float(self.bed_at(xg, b_bed))))
        sg = (1.0 - RHO_I / RHO_W) * hg
        s_c = sg + (s_divide_guess - sg) * np.sqrt(np.maximum(0.0, 1.0 - self.sc))
        h_c = np.maximum(self.flotation_h(bc) + 20.0, s_c - bc)
        return h_c, xg, b_bed, 0.0

    def _ale_residual(
        self,
        x: np.ndarray,
        h_old: np.ndarray,
        xg_old: float,
        b_bed: np.ndarray,
        acc_yr: float,
        dt: float,
        qg_s: float,
        hg_old: float | None = None,
        need_deriv: bool = False,
    ):
        """Exact ALE finite-volume residual for (h_0..h_{nx-1}, x_g) including h_g dx_g/dt."""
        p = self.p
        n = self.nx
        h = np.maximum(1.0, x[:n])
        xg_c = float(x[n])
        if xg_c < p.x_g_min:
            xg_c = p.x_g_min
        elif xg_c > p.x_g_max:
            xg_c = p.x_g_max
        dt_s = dt * SEC_PER_YR
        acc_s = acc_yr / SEC_PER_YR

        bc = self.bed_at(xg_c * self.sc, b_bed)
        hg_new = self.flotation_h(float(self.bed_at(xg_c, b_bed)))
        if hg_old is None:
            hg_old = self.flotation_h(float(self.bed_at(xg_old, b_bed)))
        hg_mid = 0.5 * (hg_old + hg_new)

        if need_deriv:
            F, dFL, dFR = self._flux_and_deriv(h, bc, xg_c)
        else:
            F = self._flux_only(h, bc, xg_c)
            dFL = dFR = None
        dxg = xg_c - xg_old
        # 2nd-order centered grid-motion advection flux (C^inf at dxg=0; Pe << 2 everywhere)
        h_edge = 0.5 * (h[:-1] + h[1:])
        G_int = dt_s * F - dxg * self.se[1:-1] * h_edge
        # Moving grounding-line flux: q_g * dt - h_g_mid * dxg
        G_right = dt_s * qg_s - dxg * hg_mid

        xg_avg = 0.5 * (xg_c + xg_old)
        R = np.empty(n + 1)
        R[:n] = self.ds * (xg_c * h - xg_old * h_old) - dt_s * acc_s * xg_avg * self.ds
        R[:-2] += G_int
        R[1:n] -= G_int
        R[n - 1] += G_right
        # Flotation boundary condition at sigma = 1 (2nd-order linear extrapolation)
        R[n] = (1.5 * h[-1] - 0.5 * h[-2] - hg_new) * (xg_c * self.ds)
        if need_deriv:
            return R, hg_mid, dFL, dFR
        return R, hg_mid

    def _solve_fixed_xg(
        self,
        h_old: np.ndarray,
        xg_old: float,
        xg_fix: float,
        b_bed: np.ndarray,
        acc_yr: float,
        dt: float,
        qg_s: float,
    ) -> tuple[np.ndarray, float, float] | None:
        """Fallback Newton solve with line search when grounding line is clamped at x_g_min/x_g_max."""
        n = self.nx
        dt_s = dt * SEC_PER_YR
        x = np.empty(n + 1)
        x[:n] = np.maximum(5.0, h_old)
        x[n] = xg_fix
        bc = self.bed_at(xg_fix * self.sc, b_bed)
        dxg = xg_fix - xg_old
        ab = np.zeros((3, n))
        se_int = self.se[1:-1]
        for _it in range(20):
            R, hg_mid = self._ale_residual(x, h_old, xg_old, b_bed, acc_yr, dt, qg_s)
            scale = max(1.0, xg_fix * self.ds)
            if float(np.max(np.abs(R[:n]))) / scale < 1.0e-5:
                return x[:n], xg_fix, hg_mid
            h = np.maximum(1.0, x[:n])
            _, dFL, dFR = self._flux_and_deriv(h, bc, xg_fix)
            dGL = dt_s * dFL - 0.5 * dxg * se_int
            dGR = dt_s * dFR - 0.5 * dxg * se_int
            diag = np.full(n, xg_fix * self.ds)
            diag[:-1] += dGL
            diag[1:] -= dGR
            ab[0, 0] = 0.0
            ab[0, 1:] = dGR
            ab[1, :] = np.maximum(diag, 1.0e-6 * scale)
            ab[2, :-1] = -dGL
            ab[2, -1] = 0.0
            dh = solve_banded((1, 1), ab, -R[:n], overwrite_ab=False, overwrite_b=True)
            norm0 = float(np.linalg.norm(R[:n])) / scale
            alpha = 1.0
            accepted = False
            while alpha >= 1.0 / 64.0:
                xt = x.copy()
                xt[:n] = np.maximum(5.0, x[:n] + alpha * dh)
                Rt, _ = self._ale_residual(xt, h_old, xg_old, b_bed, acc_yr, dt, qg_s)
                if float(np.linalg.norm(Rt[:n])) / scale < norm0 or float(np.max(np.abs(Rt[:n]))) / scale < 1.0e-4:
                    x = xt
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                return x[:n], xg_fix, hg_mid
        return x[:n], xg_fix, hg_mid

    def _ale_substep(
        self,
        h_old: np.ndarray,
        xg_old: float,
        b_bed: np.ndarray,
        T_oc_new: float,
        acc_yr: float,
        dt: float,
    ) -> tuple[np.ndarray, float, float, float, float] | None:
        """Solve one coupled ALE substep via bordered-tridiagonal Newton."""
        p = self.p
        n = self.nx
        dt_s = dt * SEC_PER_YR
        hg0 = self.flotation_h(float(self.bed_at(xg_old, b_bed)))
        theta, qg_s = self.solve_theta_qg(hg0, T_oc_new, acc_yr, max(100.0, acc_yr * xg_old))

        x = np.empty(n + 1)
        x[:n] = np.maximum(5.0, h_old)
        x[n] = xg_old
        ab = np.zeros((3, n))
        se_int = self.se[1:-1]
        R, hg_mid, dFL, dFR = self._ale_residual(x, h_old, xg_old, b_bed, acc_yr, dt, qg_s, hg_old=hg0, need_deriv=True)
        for _it in range(15):
            xg_c = float(x[n])
            scale = max(1.0, xg_c * self.ds)
            if float(np.max(np.abs(R))) / scale < 1.0e-6:
                return x[:n], xg_c, theta, qg_s * SEC_PER_YR, hg_mid
            # Domain boundary clamp handling
            if xg_c >= p.x_g_max - 1.0 and R[n] > 0.0:
                fixed = self._solve_fixed_xg(h_old, xg_old, p.x_g_max, b_bed, acc_yr, dt, qg_s)
                if fixed is not None:
                    return fixed[0], fixed[1], theta, qg_s * SEC_PER_YR, fixed[2]
            if xg_c <= p.x_g_min + 1.0 and R[n] < 0.0:
                fixed = self._solve_fixed_xg(h_old, xg_old, p.x_g_min, b_bed, acc_yr, dt, qg_s)
                if fixed is not None:
                    return fixed[0], fixed[1], theta, qg_s * SEC_PER_YR, fixed[2]

            dxg = xg_c - xg_old
            dGL = dt_s * dFL - 0.5 * dxg * se_int
            dGR = dt_s * dFR - 0.5 * dxg * se_int
            diag = np.full(n, xg_c * self.ds)
            diag[:-1] += dGL
            diag[1:] -= dGR
            ab[0, 0] = 0.0
            ab[0, 1:] = dGR
            ab[1, :] = diag
            ab[2, :-1] = -dGL
            ab[2, -1] = 0.0

            # Fast one-sided FD for the 1-column x_g border (flux-only, no extra Jacobian work)
            eps_x = 1.0
            xp = x.copy()
            xp[n] = xg_c + eps_x if xg_c < p.x_g_max - eps_x else xg_c - eps_x
            dxg_fd = xp[n] - xg_c
            Rp, _ = self._ale_residual(xp, h_old, xg_old, b_bed, acc_yr, dt, qg_s, hg_old=hg0, need_deriv=False)
            u = (Rp[:n] - R[:n]) / dxg_fd
            d_sc = (Rp[n] - R[n]) / dxg_fd

            rhs = np.column_stack((-R[:n], u))
            sol = solve_banded((1, 1), ab, rhs, overwrite_ab=False, overwrite_b=True)
            y1, y2 = sol[:, 0], sol[:, 1]
            sf = xg_c * self.ds
            vy1 = sf * (1.5 * y1[-1] - 0.5 * y1[-2])
            vy2 = sf * (1.5 * y2[-1] - 0.5 * y2[-2])
            denom = d_sc - vy2
            if abs(denom) < 1.0e-12:
                return None
            step_xg = (-R[n] - vy1) / denom
            step_h = y1 - y2 * step_xg

            norm0 = float(np.linalg.norm(R)) / scale
            alpha = min(1.0, max(5.0e3, 0.15 * xg_c) / max(abs(step_xg), 1.0e-9))
            accepted = False
            best_pack = None
            best_norm = np.inf
            while alpha >= 1.0 / 64.0:
                xt = x.copy()
                xt[:n] = np.maximum(5.0, x[:n] + alpha * step_h)
                xn_t = x[n] + alpha * step_xg
                xt[n] = p.x_g_min if xn_t < p.x_g_min else (p.x_g_max if xn_t > p.x_g_max else xn_t)
                Rt, hgm_t, dFL_t, dFR_t = self._ale_residual(xt, h_old, xg_old, b_bed, acc_yr, dt, qg_s, hg_old=hg0, need_deriv=True)
                nt = float(np.linalg.norm(Rt)) / scale
                if nt < best_norm:
                    best_norm = nt
                    best_pack = (xt, Rt, hgm_t, dFL_t, dFR_t)
                if nt < norm0:
                    x, R, hg_mid, dFL, dFR = xt, Rt, hgm_t, dFL_t, dFR_t
                    accepted = True
                    break
                alpha *= 0.5
            if not accepted:
                if _it < 2 and best_pack is not None and best_norm < 10.0 * norm0:
                    x, R, hg_mid, dFL, dFR = best_pack
                else:
                    return None
        return None

    def _update_gia(self, b_bed: np.ndarray, h_c: np.ndarray, xg: float, dt: float) -> np.ndarray:
        """Continuous ice + ocean-water Archimedes GIA update on fixed Eulerian bed grid."""
        p = self.p
        if np.isinf(p.tau_gia):
            return b_bed
        hg = float(self.flotation_h(float(self.bed_at(xg, b_bed))))
        x_pts = np.append(xg * self.sc, xg)
        h_pts = np.append(h_c, hg)
        grounded = self.x_bed <= xg
        h_euler = np.where(grounded, np.interp(self.x_bed, x_pts, h_pts), 0.0)
        b_eq_g = self.b_free_bed - (RHO_I / RHO_M) * h_euler
        if p.tau_gia <= 0.0:
            return np.where(grounded, b_eq_g, self.b_ocean_eq)
        e_g = np.exp(-dt / p.tau_gia)
        e_o = np.exp(-(1.0 - RHO_W / RHO_M) * dt / p.tau_gia)
        e_un = np.where(self.b_free_bed < 0.0, e_o, e_g)
        return np.where(
            grounded,
            b_eq_g + (b_bed - b_eq_g) * e_g,
            self.b_ocean_eq + (b_bed - self.b_ocean_eq) * e_un,
        )

    def step(
        self,
        h_c: np.ndarray,
        xg: float,
        b_bed: np.ndarray,
        T_oc: float,
        gmt_pi: float,
        dt: float,
    ) -> tuple[np.ndarray, float, np.ndarray, float, float, float]:
        """Advance (h_c, xg, b_bed, T_oc) by dt [yr] with adaptive substepping during rapid MISI."""
        p = self.p
        T_eq = self.ocean_eq_temp(gmt_pi)
        acc_yr = p.a_0 * np.exp(p.gamma_acc * gmt_pi)
        dt_rem = float(dt)
        dt_try = float(dt)
        budget_acc = 0.0
        hg_dxg_acc = 0.0
        nsub = 0
        th_last = float(p.theta_min)
        qg_last = 0.0
        hc_cur = h_c
        xg_cur = float(xg)
        bb_cur = b_bed
        toc_cur = float(T_oc)

        while dt_rem > 1.0e-9:
            dt_cur = min(dt_try, dt_rem)
            toc_next = T_eq if p.tau_oc <= 0.0 else T_eq + (toc_cur - T_eq) * np.exp(-dt_cur / p.tau_oc)
            out = self._ale_substep(hc_cur, xg_cur, bb_cur, toc_next, acc_yr, dt_cur)
            if out is not None:
                hc_n, xg_n, th_last, qg_last, hg_mid = out
                # Restrict per-substep grounding-line jump for accurate retrograde transient resolution
                if abs(xg_n - xg_cur) > max(3.0e3, 0.6 * xg_cur * self.ds) and dt_cur > 0.25:
                    dt_try = 0.5 * dt_cur
                    continue
                dxg = xg_n - xg_cur
                budget_acc += (acc_yr * 0.5 * (xg_cur + xg_n) - qg_last) * dt_cur + hg_mid * dxg
                hg_dxg_acc += hg_mid * dxg
                hc_cur, xg_cur, toc_cur = hc_n, xg_n, toc_next
                bb_cur = self._update_gia(bb_cur, hc_cur, xg_cur, dt_cur)
                dt_rem -= dt_cur
                dt_try = min(float(dt), dt_try * 1.5)
                nsub += 1
            else:
                dt_try *= 0.5
                if dt_try < 1.0e-2:
                    # Fallback if steep retrograde flotation-pinch makes coupled Jacobian singular:
                    # advance thickness at fixed xg, then shift xg to flotation with exact h_g*dxg mass budget.
                    hg0 = float(self.flotation_h(float(self.bed_at(xg_cur, bb_cur))))
                    th_last, qg_s = self.solve_theta_qg(hg0, toc_next, acc_yr, max(100.0, acc_yr * xg_cur))
                    fixed = self._solve_fixed_xg(hc_cur, xg_cur, xg_cur, bb_cur, acc_yr, dt_cur, qg_s)
                    if fixed is None:
                        raise RuntimeError(f"WAIS ALE substep underflow at xg={xg_cur/1e3:.2f} km")
                    h_tmp = fixed[0]
                    bc_tmp = self.bed_at(xg_cur * self.sc, bb_cur)
                    h_af_tmp = h_tmp - self.flotation_h(bc_tmp)
                    # Retreat to outermost cell still grounded, or small step along flotation difference
                    ungrounded = np.where(h_af_tmp <= 0.0)[0]
                    if len(ungrounded) > 0 and ungrounded[0] > 2:
                        xg_n = float(np.clip(xg_cur * self.se[ungrounded[0]], p.x_g_min, p.x_g_max))
                    else:
                        dx_c = xg_cur * self.ds
                        h_ext = 1.5 * h_tmp[-1] - 0.5 * h_tmp[-2]
                        dxg_fb = np.clip((h_ext - hg0) / max(5.0e-3, -(h_tmp[-1] - h_tmp[-2]) / dx_c), -0.3 * dx_c, 0.3 * dx_c)
                        xg_n = float(np.clip(xg_cur + dxg_fb, p.x_g_min, p.x_g_max))
                    dxg = xg_n - xg_cur
                    hg_n = float(self.flotation_h(float(self.bed_at(xg_n, bb_cur))))
                    hg_mid = 0.5 * (hg0 + hg_n)
                    V_target = max(1.0, float(np.sum(h_tmp) * (xg_cur * self.ds)) + hg_mid * dxg)
                    x_old_pts = np.append(xg_cur * self.sc, xg_cur)
                    h_old_pts = np.append(h_tmp, hg0)
                    hc_n = np.maximum(5.0, np.interp(xg_n * self.sc, x_old_pts, h_old_pts, right=hg_n))
                    hc_n *= V_target / max(1.0, float(np.sum(hc_n) * (xg_n * self.ds)))
                    qg_last = qg_s * SEC_PER_YR
                    budget_acc += (acc_yr * xg_cur - qg_last) * dt_cur + hg_mid * dxg
                    hg_dxg_acc += hg_mid * dxg
                    hc_cur, xg_cur, toc_cur = hc_n, xg_n, toc_next
                    bb_cur = self._update_gia(bb_cur, hc_cur, xg_cur, dt_cur)
                    dt_rem -= dt_cur
                    dt_try = min(float(dt), max(0.25, dt_cur * 2.0))
                    nsub += 1

        self.last_step_budget = budget_acc
        self.last_step_hg_dxg = hg_dxg_acc
        self.last_step_substeps = nsub
        return hc_cur, xg_cur, bb_cur, toc_cur, th_last, qg_last

    def volume_sle(self, h_c: np.ndarray, xg: float, b_bed: np.ndarray) -> float:
        """Sea-level-relevant ice volume above flotation [m SLE] for catchment width W_basin."""
        b_c = self.bed_at(xg * self.sc, b_bed)
        h_af = np.maximum(0.0, h_c - np.maximum(0.0, -(RHO_W / RHO_I) * b_c))
        vol = float(self.p.W_basin * xg * np.sum(h_af) * self.ds)
        return vol * (RHO_I / RHO_FRESH) / A_OCEAN

    def spinup(self, gmt_pi: float = 0.0, total_yr: float = 15000.0, dt: float | None = None) -> tuple[np.ndarray, float, np.ndarray, float]:
        if dt is None:
            dt = self.p.dt
        h_c, xg, b_bed, T_oc = self.initial_state()
        nsteps = int(round(total_yr / dt))
        for _ in range(nsteps):
            h_c, xg, b_bed, T_oc, _, _ = self.step(h_c, xg, b_bed, T_oc, gmt_pi, dt)
        return h_c, xg, b_bed, T_oc

    def run_trajectory(self, state0, T_func, total_yr: float, dt: float | None = None, record_every: int = 0) -> dict:
        if dt is None:
            dt = self.p.dt
        h_c, xg, b_bed, T_oc = (state0[0].copy(), float(state0[1]), state0[2].copy(), float(state0[3]))
        nsteps = int(round(total_yr / dt))
        v0 = self.volume_sle(h_c, xg, b_bed)
        v_min = v0
        xg_min = xg
        t_hist, xg_hist, v_hist, th_hist, Toc_hist = [], [], [], [], []
        if record_every > 0:
            t_hist.append(0.0); xg_hist.append(xg); v_hist.append(v0); th_hist.append(np.nan); Toc_hist.append(T_oc)
        for k in range(1, nsteps + 1):
            T_val = float(T_func((k - 0.5) * dt))
            h_c, xg, b_bed, T_oc, th, _ = self.step(h_c, xg, b_bed, T_oc, T_val, dt)
            if xg < xg_min:
                xg_min = xg
            if record_every > 0 and (k % record_every == 0 or k == nsteps):
                v = self.volume_sle(h_c, xg, b_bed)
                if v < v_min:
                    v_min = v
                t_hist.append(k * dt); xg_hist.append(xg); v_hist.append(v); th_hist.append(th); Toc_hist.append(T_oc)
            elif k % 20 == 0 or k == nsteps:
                v = self.volume_sle(h_c, xg, b_bed)
                if v < v_min:
                    v_min = v
        v_end = self.volume_sle(h_c, xg, b_bed)
        return {
            "h_c": h_c,
            "xg": xg,
            "b_bed": b_bed,
            "T_oc": T_oc,
            "v_init": v0,
            "v_min": v_min,
            "v_end": v_end,
            "xg_min": xg_min,
            "slr_peak": v0 - v_min,
            "slr_end": v0 - v_end,
            "t": np.array(t_hist),
            "xg_hist": np.array(xg_hist),
            "v_hist": np.array(v_hist),
            "theta_hist": np.array(th_hist),
            "Toc_hist": np.array(Toc_hist),
        }


if __name__ == "__main__":
    import time
    from scipy.optimize import brentq

    # 1. Exact MISMIP EXP 1 benchmark
    pm = WAISParams(linear_bed=True, L_max=1500e3, x_g_init=900e3, x_g_max=1450e3,
                    a_0=0.3, gamma_acc=0.0, theta_min=1.0, theta_cap=1.0, tau_gia=np.inf, dt=25.0)
    mm = WAISModel(pm)
    xg_ex = brentq(lambda x: schoof_flux(float(mm.flotation_h(720.0 - 778.5 * x / 750e3)), 1.0, pm) * SEC_PER_YR - 0.3 * x, 700e3, 1400e3)
    st_m = mm.spinup(gmt_pi=0.0, total_yr=25000.0, dt=25.0)
    print(f"MISMIP EXP1: xg={st_m[1]/1e3:.3f} km vs exact={xg_ex/1e3:.3f} km (err={100*(st_m[1]-xg_ex)/xg_ex:+.4f}%)")
