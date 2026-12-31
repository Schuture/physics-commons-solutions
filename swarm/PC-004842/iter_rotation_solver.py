#!/usr/bin/env python3
"""
Self-contained coupled 1D steady-state (T_i, T_e, n_e, Omega_phi) core transport
solver for the 15 MA ITER baseline scenario (PC-004842).

Primary inputs:
  - data/iter_2511_03336.npz (CHEASE shaping, Zeff, q, NBI/ECRH/Ohm/pellet sources,
    and QuaLiKiz/GENE-Tango kinetic profiles from arXiv:2511.03336)
  - data/published_benchmarks.json (vector-extracted v_tor & linear gamma spectra
    from arXiv:2511.03336 and rotation/power-flow scans from arXiv:2512.23682)

All equations are in SI units unless explicitly suffixed (_keV, _MW, _Nm, _krad).
Smooth C^infty softplus regularization is used for BOTH critical-gradient stiffness
and ExB-shear quench so fixed-point / damped-Picard iteration converges to <1e-10
relative residual without hard-kink stalling.
"""
from __future__ import annotations
import os
import json
from dataclasses import dataclass, asdict
import numpy as np
from scipy.linalg import solve_banded

# Physical constants (SI)
E_CHARGE = 1.602176634e-19
M_PROTON = 1.67262192369e-27
M_DEUTERIUM = 2.01410178 * M_PROTON
M_ELECTRON = 9.1093837015e-31
EPS0 = 8.8541878128e-12
KEV = 1.0e3 * E_CHARGE
E_ALPHA = 3.52e6 * E_CHARGE
E_FUS = 17.59e6 * E_CHARGE
A_DT = 2.5
M_DT = A_DT * M_PROTON
M_ALPHA = 4.0 * M_PROTON

# ITER 15 MA baseline parameters
B0_ITER = 5.3
R0_NOM = 6.2
A_NOM = 2.0
RHO_PED = 0.90
T_NBI_NOM = 33.0  # N m for 33 MW / 1 MeV D-NBI at R_tan ~ 5.3 m (35.7 N m gross)

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")


def softplus(x, w):
    """Smooth C^infty approximation to max(x, 0) with transition width w > 0."""
    z = np.asarray(x, dtype=float) / w
    return w * np.logaddexp(0.0, z)


def bosch_hale_dt(T_keV):
    """D-T Maxwellian reactivity <sigma v> [m^3/s], Bosch & Hale (1992) Table VII."""
    T = np.maximum(np.asarray(T_keV, dtype=float), 0.2)
    BG = 34.3827
    mrc2 = 1124656.0
    C1, C2, C3 = 1.17302e-9, 1.51361e-2, 7.51886e-2
    C4, C5, C6, C7 = 4.60643e-3, 1.35000e-2, -1.06750e-4, 1.36600e-5
    denom = 1.0 + T * (C3 + T * (C5 + T * C7))
    numer = T * (C2 + T * (C4 + T * C6))
    theta = T / np.maximum(1.0 - numer / denom, 1e-6)
    xi = (BG * BG / (4.0 * theta)) ** (1.0 / 3.0)
    return C1 * theta * np.sqrt(xi / (mrc2 * T**3)) * np.exp(-3.0 * xi) * 1.0e-6


def _I_sd(n, a):
    pts, wts = np.polynomial.legendre.leggauss(32)
    x = 0.5 * (pts + 1.0)
    w = 0.5 * wts
    a3 = np.asarray(a, dtype=float)[..., None] ** 3
    return np.sum(w * (x**n) / (x**3 + a3), axis=-1)


def alpha_heating_split(Te_keV, ne_m3):
    """Classical Stix ion/electron slowing-down split (f_i, f_e) for 3.52 MeV alphas."""
    Te = np.maximum(Te_keV, 0.2)
    c_ion = 0.44
    E_c_keV = 14.8 * 4.0 * (c_ion ** (2.0 / 3.0)) * Te
    a = np.sqrt(E_c_keV / 3520.0)
    f_i = np.clip(2.0 * (a**3) * _I_sd(1, a), 0.0, 1.0)
    return f_i, 1.0 - f_i


def coulomb_log_e(Te_keV, ne_m3):
    Te = np.maximum(Te_keV, 0.05)
    ne = np.maximum(ne_m3, 1.0e18)
    return np.clip(31.3 - np.log(np.sqrt(ne) / (Te * 1.0e3)), 10.0, 25.0)


def ie_exchange_rate(Te_keV, Ti_keV, ne_m3):
    """Electron->ion collisional energy exchange Q_ei [W/m^3]."""
    Te = np.maximum(Te_keV, 0.1)
    ne = np.maximum(ne_m3, 1.0e18)
    lnL = coulomb_log_e(Te, ne)
    tau_e = 1.09e16 * (Te**1.5) / (ne * lnL)
    coeff = 3.0 * (M_ELECTRON / M_PROTON) * 0.44 * ne / tau_e
    return coeff * (Te - Ti_keV) * KEV


def radiation_loss(Te_keV, ne_m3, Zeff):
    """Bremsstrahlung + weak synchrotron core radiation [W/m^3]."""
    Te = np.maximum(Te_keV, 0.1)
    ne20 = np.maximum(ne_m3, 1.0e18) / 1.0e20
    p_brem = 5.35e3 * Zeff * (ne20**2) * np.sqrt(Te)
    p_sync = 6.0e2 * np.sqrt(ne20) * (Te / 10.0) ** 2.5
    return p_brem + p_sync


def nbi_torque_kinematic_Nm(P_nbi_MW=33.0, E_beam_MeV=1.0, R_tan_m=5.3):
    """Exact beam angular momentum torque T = (2 P R_tan) / v_beam [N m]."""
    E_b = E_beam_MeV * 1.0e6 * E_CHARGE
    v_b = np.sqrt(2.0 * E_b / M_DEUTERIUM)
    return float(2.0 * P_nbi_MW * 1.0e6 * R_tan_m / v_b)


def solve_fvm_conservative_1d(rho, Vp, A_diff, B_conv, S_src, y_bc, use_upwind=False):
    """
    Solve steady-state 1D conservative FVM ODE on cell centers rho_i in (0, rho_ped):
      -(1/V') d/d_rho [ A_diff(rho) dy/d_rho + B_conv(rho) y ] = S_src(rho)
    with zero-flux symmetry at rho=0 and Dirichlet y(rho_ped) = y_bc.
    Note: fluxes are evaluated on faces rho_{i+1/2}; cell faces sit halfway between centers
    with face 0 at rho=0 (flux=0) and face N at rho=rho_ped (Dirichlet half-cell).
    Uses exact Scharfetter-Gummel exponential weighting when Pe is non-zero!
    """
    N = len(rho)
    dr = rho[1] - rho[0]
    # Face arrays: f = 1..N-1 are interior faces, f = N is boundary at rho_ped
    # Cell-centered A_diff, B_conv -> harmonic/arithmetic face averages
    Af = np.zeros(N + 1)
    Bf = np.zeros(N + 1)
    Af[1:N] = 2.0 * A_diff[:-1] * A_diff[1:] / np.maximum(A_diff[:-1] + A_diff[1:], 1e-30)
    Bf[1:N] = 0.5 * (B_conv[:-1] + B_conv[1:])
    Af[N] = A_diff[-1]
    Bf[N] = B_conv[-1]

    # Flux J_{i+1/2} = -(A_f (y_{i+1} - y_i)/h + B_f * y_face)
    # Exact Scharfetter-Gummel for Pe = B_f * h / A_f:
    #   J_{i+1/2} = (A_f/h) [B_ber(+Pe)*y_i - B_ber(-Pe)*y_{i+1}], where B_ber(z) = z / (exp(z) - 1).
    #   Small-Pe check: (A/h)[(1-Pe/2)y_i - (1+Pe/2)y_{i+1}] = -A(y_{i+1}-y_i)/h - B*(y_i+y_{i+1})/2.
    def bernoulli(z):
        z = np.clip(z, -60.0, 60.0)
        out = np.empty_like(z, dtype=float)
        small = np.abs(z) < 1e-5
        zs = z[small]
        out[small] = 1.0 - 0.5 * zs + (zs**2) / 12.0 - (zs**4) / 720.0
        zl = z[~small]
        out[~small] = zl / np.expm1(zl)
        return out

    # Assemble tridiagonal ab for solve_banded((1,1), ab, rhs)
    ab = np.zeros((3, N))
    rhs = S_src * Vp * dr

    # Interior faces 1..N-1 (distance h = dr)
    Pe_int = Bf[1:N] * dr / np.maximum(Af[1:N], 1e-30)
    c_m = (Af[1:N] / dr) * bernoulli(Pe_int)    # coeff on y_i in J_{i+1/2}
    c_p = (Af[1:N] / dr) * bernoulli(-Pe_int)   # coeff on y_{i+1} in -J_{i+1/2}
    # Equation for cell i: J_{i+1/2} - J_{i-1/2} = S_i V'_i dr
    for i in range(N - 1):
        ab[1, i] += c_m[i]
        ab[0, i + 1] -= c_p[i]
        ab[2, i] -= c_m[i]
        ab[1, i + 1] += c_p[i]

    # Boundary face N at rho_ped (half-cell distance dr/2)
    h_b = 0.5 * dr
    Pe_b = Bf[N] * h_b / np.maximum(Af[N], 1e-30)
    cb_m = (Af[N] / h_b) * float(bernoulli(np.array([Pe_b]))[0])
    cb_p = (Af[N] / h_b) * float(bernoulli(np.array([-Pe_b]))[0])
    ab[1, N - 1] += cb_m
    rhs[N - 1] += cb_p * y_bc

    return solve_banded((1, 1), ab, rhs)


def solve_momentum_integrating_factor(rho, Vp, m_i, n_i, R2_avg, grad2, grad1,
                                      chi_phi, V_c, Pi_res_contra, tau_nbi, Omega_ped):
    """
    Exact integrating-factor solution of the 1st-order flux-surface-averaged
    toroidal angular momentum balance:
      V'(rho) * { -m_i n_i <R^2> [chi_phi <|grad rho|^2> dOmega/drho - V_c <|grad rho|> Omega]
                  + <Pi_res . grad rho> } = T_enc(rho) = int_0^rho tau_nbi V' drho'.
    The contravariant momentum flux <Pi_phi . grad rho> [N m / m^3] already contains the
    metric factors <|grad rho|^2> and <|grad rho|>, so its flux-surface integral multiplies
    V'(rho) (not S_area = V' <|grad rho|>). Dividing <Pi_phi . grad rho> by <|grad rho|>
    gives the physical surface-averaged flux Pi_phys [N m / m^2 = N/m], which satisfies
    S_area * Pi_phys = V' * <Pi_phi . grad rho> = T_enc.
    """
    # T_enc on cell-centered rho by cumulative midpoint integral from 0
    dr = rho[1] - rho[0]
    T_enc = np.cumsum(tau_nbi * Vp) * dr - 0.5 * tau_nbi * Vp * dr
    D = np.maximum(m_i * n_i * R2_avg * chi_phi * grad2, 1e-30)
    # Rewrite: dOmega/drho - p(rho) Omega = q(rho)
    #   p(rho) = (V_c <|grad rho|>) / (chi_phi <|grad rho|^2>)   [negative for inward pinch]
    #   q(rho) = (<Pi_res . grad rho> - T_enc / V') / D
    p_fun = (m_i * n_i * R2_avg * V_c * grad1) / D
    q_fun = (Pi_res_contra - T_enc / np.maximum(Vp, 1e-30)) / D
    # Integrate backward from rho_ped using exact midpoint trapezoidal rule on P(rho) = int_rho^rho_ped p(s) ds
    # Since d/drho [exp(-int_0^rho p) Omega] = exp(-int_0^rho p) q,
    # Omega(rho) = exp(-P(rho)) Omega_ped - int_rho^rho_ped exp(-P_rel(rho,s)) q(s) ds
    # with P_rel(rho, s) = int_rho^s p(u) du!
    N = len(rho)
    Om = np.zeros(N)
    # Extrapolate p, q linearly to rho_ped
    p_b = p_fun[-1] + 0.5 * (p_fun[-1] - p_fun[-2])
    q_b = q_fun[-1] + 0.5 * (q_fun[-1] - q_fun[-2])
    # Step backward from rho_ped to rho[N-1] (half cell)
    h_b = RHO_PED - rho[-1]
    p_m = 0.5 * (p_fun[-1] + p_b)
    q_m = 0.5 * (q_fun[-1] + q_b)
    Om[N - 1] = np.exp(-p_m * h_b) * Omega_ped - q_m * h_b * np.exp(-0.5 * p_m * h_b)
    for i in range(N - 2, -1, -1):
        h = rho[i + 1] - rho[i]
        pm = 0.5 * (p_fun[i] + p_fun[i + 1])
        qm = 0.5 * (q_fun[i] + q_fun[i + 1])
        Om[i] = np.exp(-pm * h) * Om[i + 1] - qm * h * np.exp(-0.5 * pm * h)
    return Om


class ITERGeometryAndData:
    """Loaded ITER 15 MA baseline profiles, sources, and CHEASE geometry from arXiv:2511.03336."""
    def __init__(self, data_dir=DATA_DIR):
        self.npz = np.load(os.path.join(data_dir, "iter_2511_03336.npz"))
        self.pub = json.load(open(os.path.join(data_dir, "published_benchmarks.json")))
        self.r_geom = self.npz["geom_a"] / self.npz["geom_a"][-1] * 0.96
        self.V_geom = self.npz["geom_vol"] * (830.0 / (self.npz["geom_vol"][-1] / 0.96**2))
        # Keep raw volume scaled cleanly to 803 m^3 at rho=0.96 -> ~830 m^3 at LCFS
        self.V_raw = self.npz["geom_vol"]
        self.a_max = float(self.npz["geom_a"][-1]) / 0.96

    def _interp_smooth(self, key, rho, sigma=0.015):
        arr = self.npz[key]
        xg = np.linspace(float(arr[0, 0]), float(arr[-1, 0]), 200)
        yg = np.interp(xg, arr[:, 0], arr[:, 1])
        if sigma > 0:
            dx = xg[1] - xg[0]
            sig = max(1.0, sigma / dx)
            hw = int(np.ceil(3.0 * sig))
            ker = np.exp(-0.5 * (np.arange(-hw, hw + 1) / sig) ** 2)
            ker /= ker.sum()
            yp = np.pad(yg, hw, mode="edge")
            yg = np.convolve(yp, ker, mode="valid")
        return np.interp(rho, xg, yg)

    def eval_grid(self, N=128):
        dr = RHO_PED / N
        rho = (np.arange(N) + 0.5) * dr
        R0 = np.interp(rho, self.r_geom, self.npz["geom_R0"])
        a_loc = np.interp(rho, self.r_geom, self.npz["geom_a"])
        kap = np.interp(rho, self.r_geom, self.npz["geom_kap"])
        delt = np.interp(rho, self.r_geom, self.npz["geom_del"])
        eps = np.clip(a_loc / np.maximum(R0, 1.0), 0.0, 0.4)
        # Smooth V(rho) and exact V'(rho) using quadratic-in-rho fit near LCFS
        rg_fit = np.linspace(0.0, RHO_PED, 400)
        Vg = np.interp(rg_fit, self.r_geom, self.V_raw)
        # Ensure V'(rho) > 0 and V(0)=0 smoothly (CHEASE volume ~ 803 m^3 at rho=0.96)
        V_fn = np.interp(rho, self.r_geom, self.V_raw)
        # Analytic derivative of smooth cubic-like V ~ c2*rho^2 * (1 + ...) via finite diff of fine interp
        Vp = np.gradient(np.interp(rho, self.r_geom, self.V_raw), rho)
        # Regularize Vp smoothly for rho near 0 using V ~ pi*(2*pi*R0)*kap*a^2
        Vp_ana = 2.0 * np.pi * R0 * (2.0 * np.pi * self.a_max * rho) * kap * self.a_max
        w_core = np.exp(-(rho / 0.12) ** 2)
        Vp = np.maximum(w_core * Vp_ana + (1.0 - w_core) * Vp, 1.0)
        # Metric factors for elongated Miller surface:
        # <|\nabla rho|> ~ (1/a_max) * sqrt(0.5*(1 + kappa^-2))
        grad1 = (1.0 / self.a_max) * np.sqrt(0.5 * (1.0 + kap**-2))
        grad2 = (1.0 / self.a_max**2) * 0.5 * (1.0 + kap**-2)
        R2_avg = R0**2 * (1.0 + 1.5 * eps**2)
        # Flux-surface area S_area = V' <|\nabla rho|> [m^2].
        # Note: contravariant fluxes <F . \nabla rho> multiply V' directly (not S_area);
        # physical surface-averaged fluxes F_phys = <F . \nabla rho> / <|\nabla rho|> multiply S_area.
        S_area = Vp * grad1

        # Baseline QuaLiKiz profiles (target for calibration)
        Te_qlk = self._interp_smooth("Te_qlk", rho, sigma=0.015)
        Ti_qlk = self._interp_smooth("Ti_qlk", rho, sigma=0.015)
        ne_qlk = self._interp_smooth("ne_qlk", rho, sigma=0.015) * 1.0e19
        Zeff = np.clip(self._interp_smooth("zeff", rho, sigma=0.02), 1.2, 3.0)
        q_full = np.interp(rho, self.npz["q_full"][:, 0], self.npz["q_full"][:, 1])
        # Extrapolate q smoothly from 0.80 -> 0.90 using monotonic edge slope
        m_hi = rho > 0.80
        if np.any(m_hi):
            q_arr = self.npz["q_full"]
            sl = (q_arr[-1, 1] - q_arr[-15, 1]) / max(q_arr[-1, 0] - q_arr[-15, 0], 1e-4)
            q_full[m_hi] = q_arr[-1, 1] + sl * (rho[m_hi] - q_arr[-1, 0])
        q_flat = np.interp(rho, self.npz["q_flat"][:, 0], self.npz["q_flat"][:, 1])
        q_flat[m_hi] = q_full[m_hi]

        # Sources (W/m^3 and m^-3/s)
        Se_nbi = np.maximum(self._interp_smooth("Se_nbi", rho, sigma=0.01), 0.0)
        Se_ecrh = np.maximum(self._interp_smooth("Se_ecrh", rho, sigma=0.008), 0.0)
        Se_ohm = np.maximum(self._interp_smooth("Se_ohm", rho, sigma=0.01), 0.0)
        Si_nbi = np.maximum(self._interp_smooth("Si_nbi", rho, sigma=0.01), 0.0)
        Sn_tot = np.maximum(self._interp_smooth("Sn_tot", rho, sigma=0.012), 0.0)
        Se_aux = Se_nbi + Se_ecrh + Se_ohm

        # NBI torque density profile proportional to total NBI heating deposition, normalized to T_NBI_NOM
        nbi_shape = Se_nbi + Si_nbi
        T_raw = float(np.sum(nbi_shape * Vp) * dr)
        tau_unit = nbi_shape / max(T_raw, 1e-30)  # integrates to 1.0 N m

        # Quasi-neutral fuel fraction: D-T + 2% He ash + Ne matching Zeff
        f_He = 0.02
        Z_imp = 10.0
        f_imp = np.clip((Zeff - 1.0 - 2.0 * f_He) / (Z_imp * (Z_imp - 1.0)), 0.0, 0.03)
        f_DT = np.clip(1.0 - 2.0 * f_He - Z_imp * f_imp, 0.7, 0.96)

        # Boundary conditions at rho_ped = 0.90
        Te_ped = float(self._interp_smooth("Te_qlk", np.array([RHO_PED]), sigma=0.015)[0])
        Ti_ped = float(self._interp_smooth("Ti_qlk", np.array([RHO_PED]), sigma=0.015)[0])
        ne_ped = float(self._interp_smooth("ne_qlk", np.array([RHO_PED]), sigma=0.015)[0]) * 1.0e19

        # Reference QLK toroidal velocity profile (extrapolated beyond 0.60 with exponential decay matching 2511.03336)
        v_qlk_raw = self.npz["vtor_qlk"]
        Om_qlk_ref = np.interp(rho, v_qlk_raw[:, 0], v_qlk_raw[:, 1] / 6.45)
        # Smooth continuation for rho > 0.6 using logarithmic slope at rho=0.55..0.60
        m6 = rho > 0.60
        if np.any(m6):
            om6 = float(v_qlk_raw[-1, 1] / 6.45)
            Om_qlk_ref[m6] = om6 * np.exp(-2.8 * (rho[m6] - 0.60))

        # Reference Chrystal/Luda profile from published_benchmarks.json (vtor_profiles.eps)
        vp = self.pub["arXiv_2511_03336"]["vtor_profiles"]
        rv = np.array(vp["rho_tor"]); vc = np.array(vp["vtor_chrystal_m_s"])
        Om_chr_ref = np.interp(rho, rv, vc / 6.45)
        if np.any(m6):
            om6c = float(vc[-1] / 6.45)
            Om_chr_ref[m6] = om6c * np.exp(-2.8 * (rho[m6] - 0.60))

        return dict(
            N=N, dr=dr, rho=rho, R0=R0, a_loc=a_loc, a_max=self.a_max, eps=eps, kap=kap, delt=delt,
            V=V_fn, Vp=Vp, S_area=S_area, grad1=grad1, grad2=grad2, R2_avg=R2_avg,
            Te_qlk=Te_qlk, Ti_qlk=Ti_qlk, ne_qlk=ne_qlk, Zeff=Zeff, q_full=q_full, q_flat=q_flat,
            Se_aux=Se_aux, Se_nbi=Se_nbi, Se_ecrh=Se_ecrh, Si_nbi=Si_nbi, Sn_tot=Sn_tot,
            tau_unit=tau_unit, f_DT=f_DT, f_He=f_He, f_imp=f_imp,
            Te_ped=Te_ped, Ti_ped=Ti_ped, ne_ped=ne_ped,
            Om_qlk_ref=Om_qlk_ref, Om_chr_ref=Om_chr_ref,
        )


@dataclass
class SolverParams:
    # Momentum transport parameters
    Pr: float = 1.0              # Prandtl number chi_phi / chi_i (0.04 for MTM per 2608.02763; 0.7-2.0 ITG/TEM)
    C_pinch: float = 2.0         # Inward Coriolis pinch number -R0 V_c / chi_phi (0..5)
    Omega_ped_krad: float = 2.0  # Pedestal-top toroidal rotation frequency [krad/s]
    T_nbi_Nm: float = T_NBI_NOM  # External NBI torque [N m]
    # Residual stress parameterization:
    #   Pi_res = -c_res_torque * T_scale * (radial shape)  OR dimensionless velocity-gradient equivalent:
    #   Pi_res = -m_i n_i <R^2> chi_phi * (u_res_s * (r/a))  -> tau_res_Nm integrated residual torque!
    tau_res_Nm: float = 0.0      # Equivalent intrinsic torque [N m] (>0 co-current peaked, <0 counter-current hollow)
    res_shape: str = "mid_core"  # "mid_core" (grad-driven), "profile_shear" (Peeters/DIII-D), or "uniform"
    # Heat/particle stiff transport & ExB shear quench parameters
    chi_i0: float = 0.25         # Base stiffness offset [m^2/s]
    chi_is: float = 0.85         # Stiff ITG slope multiplier (gyroBohm-scaled)
    kappa_ci: float = 3.2        # Critical R0/L_Ti
    chi_e0: float = 0.15         # Base electron diffusivity
    chi_es: float = 0.50         # Stiff electron slope multiplier
    kappa_ce: float = 3.5        # Critical R0/L_Te
    D_fac: float = 0.28          # D_n / chi_eff
    C_n: float = 0.85            # Inward particle pinch -R0 V_n / D_n
    # Smoothness & ExB shear quench
    w_stiff: float = 0.6         # Softplus width for critical gradient
    alpha_E: float = 1.0         # Waltz quench rule coefficient (typically 0.5..1.5)
    gamma_lin_csa: float = 0.17  # Dominant mode growth rate in c_s/a (2511.03336 Sec. IX: 0.17 EM, 0.28 ES, ~0.045 low-ky)
    quench_power: float = 1.0    # Quench exponent in (softplus(gamma - alpha_E*gamma_E)/gamma)^p
    quench_floor: float = 0.20   # Residual neoclassical/high-k floor fraction
    w_quench: float = 0.15       # Softplus width relative to gamma_lin
    quench_kind: str = "linear"  # "linear" (Waltz), "lorentz_quad" 1/(1+(aE*gE/g)^2), or "cutoff_quad" softplus(1-(aE*gE/g)^2)
    f_low_D: float = 0.0         # Optional two-scale particle test: fraction of D_n quenched while V_n stays unquenched
    # Optional prescribed rotation override (for exact 2511.03336, 2512.23682 & Chrystal 2020 comparisons)
    prescribed_Omega: str = ""   # "", "qlk", "chrystal", "zero", "rigid_10", "rigid_20", "rigid_30", "mult_10", "mult_20", "mult_30"
    use_flat_q: bool = False
    # Numerical controls
    N_rho: int = 128
    tol: float = 1e-10
    max_iter: int = 250
    relax: float = 0.25


def compute_gamma_E_csa(rho, Omega, q, Te_keV, a_max, R0, cal_factor=1.0):
    """
    ExB shearing rate gamma_E = (rho / q) * |dOmega/drho| / (c_s / a)  [dimensionless c_s/a].
    Note: at rho=0.5, q=1.17, Te=12.3 keV, a=2.05 m:
      QLK dOmega/drho = 4.1 krad/s => (rho/q)dOmega/drho/(cs/a) = 0.0052 (factor ~2.7 below 2511.03336's 0.014,
      which matches Miller/CHEASE geometric scaling |dOmega/drho|/(cs/a) = 0.012 and 0.065!).
    cal_factor lets us test BOTH exact cylindrical (1.0) and GENE-matched (2.15) conventions transparently.
    """
    dOm = np.gradient(Omega, rho)
    cs = np.sqrt(np.maximum(Te_keV, 0.1) * KEV / M_DT)
    cs_over_a = cs / a_max
    return cal_factor * (rho / np.maximum(q, 0.5)) * np.abs(dOm) / cs_over_a


def compute_omega_dia_pol(g, Ti_keV, ne_m3, k_neo=1.17, use_flat_q=False):
    """
    Non-toroidal radial-force-balance contribution to Omega_ExB = E_r / (R B_theta):
      Omega_dia+pol = (1/(e n_i)) dp_i/dpsi - (v_{theta,neo} B_phi)/(R B_theta)
                    = (1/e) * [ (T_i/n_i) dn_i/drho + (1 - k_neo) dT_i/drho ] / (dpsi/drho),
    with dpsi/drho = kappa * a_max^2 * rho * B0 / q (reducing to r B0 / q = R B_theta in the cylindrical limit),
    and Kim-Diamond-Groebner (1991) banana-regime neoclassical coefficient k_neo = +1.17 (k_neo = 0 for pure diamagnetic).
    """
    rho, kap, a_max = g["rho"], g["kap"], g["a_max"]
    q = g["q_flat"] if use_flat_q else g["q_full"]
    ni = g["f_DT"] * np.maximum(ne_m3, 1e18)
    dpsi_drho = kap * (a_max**2) * rho * B0_ITER / np.maximum(q, 0.5)
    dni = np.gradient(ni, rho)
    dTi = np.gradient(np.maximum(Ti_keV, 0.2), rho)
    term_V = 1.0e3 * ((np.maximum(Ti_keV, 0.2) / ni) * dni + (1.0 - k_neo) * dTi)
    om_dp = term_V / np.maximum(dpsi_drho, 1e-12)
    om_dp[:3] = om_dp[3]
    return om_dp


def residual_stress_torque_density(g, tau_res_Nm, shape="mid_core"):
    """
    Volumetric intrinsic torque density tau_r(rho) [N m / m^3] integrating to tau_res_Nm [N m]
    (sign: tau_res > 0 is co-current, meaning inward residual momentum flux <Pi_res . grad rho> < 0).
      - 'mid_core': peaked in mid-core gradient zone rho in [0.25, 0.75] (like AUG #29216 Fig. 10)
      - 'outer_core': peaked in outer core rho ~ 0.65
      - 'uniform': radially uniform torque density
    """
    if abs(tau_res_Nm) == 0.0:
        return np.zeros(g["N"])
    rho, Vp, dr = g["rho"], g["Vp"], g["dr"]
    if shape == "mid_core":
        w = np.exp(-((rho - 0.45) / 0.22) ** 2) * (rho / 0.45) ** 1.0
    elif shape == "outer_core":
        w = np.exp(-((rho - 0.65) / 0.18) ** 2)
    else:
        w = np.ones_like(rho)
    w_norm = w / max(float(np.sum(w * Vp) * dr), 1e-30)
    return tau_res_Nm * w_norm


def residual_stress_profile(g, tau_res_Nm, shape="mid_core"):
    """
    Construct contravariant residual-stress angular momentum flux <Pi_res . grad rho> [N m / m^3]
    from an equivalent intrinsic torque tau_res_Nm [N m] (sign: tau_res > 0 is co-current,
    meaning inward flux <Pi_res . grad rho> < 0).
    Integrating (1/V') d/drho (V' <Pi_res . grad rho>) = -tau_r gives:
      V' <Pi_res . grad rho> = -int_0^rho tau_r V' drho' = -T_res_enc(rho),
    so <Pi_res . grad rho> = -T_res_enc / V'.
    The physical surface-averaged flux in [N m / m^2 = N/m] is <Pi_res . grad rho> / <|grad rho|> = -T_res_enc / S_area.
    """
    if abs(tau_res_Nm) == 0.0:
        return np.zeros(g["N"])
    Vp, dr = g["Vp"], g["dr"]
    tau_r = residual_stress_torque_density(g, tau_res_Nm, shape=shape)
    T_res_enc = np.cumsum(tau_r * Vp) * dr - 0.5 * tau_r * Vp * dr
    return -T_res_enc / np.maximum(Vp, 1e-30)


def eval_spectrum_quench(gE_arr, ky, gamma, ky0=0.20, alpha_E=1.0, w_quench=0.15,
                         quench_floor=0.20, weights=None, quench_kind="linear"):
    """
    Mode-by-mode ExB-shear quench factor over an ion-scale linear spectrum gamma(ky).
    Uses mixing-length weight W(ky) = dky / (ky^2 + ky0^2) when weights is None, or explicit
    nonlinear flux weights (e.g. Fig. 12 Q_i(ky) from arXiv:2511.03336) when weights is given.
    Normalized identically to 1 at gE=0.
    """
    ky_a = np.asarray(ky, dtype=float)
    gam_a = np.asarray(gamma, dtype=float)
    if weights is not None:
        W = np.asarray(weights, dtype=float)
    else:
        dky = np.gradient(ky_a)
        W = dky / (ky_a**2 + ky0**2)
    g_2d = gam_a[None, :]
    gE_2d = np.asarray(gE_arr, dtype=float)[:, None]
    if quench_kind == "lorentz_quad":
        ratio = 1.0 / (1.0 + (alpha_E * gE_2d / np.maximum(g_2d, 1e-12)) ** 2)
        num = np.sum(W[None, :] * ratio, axis=1)
        den = np.sum(W)
    elif quench_kind == "cutoff_quad":
        x2 = (alpha_E * gE_2d / np.maximum(g_2d, 1e-12)) ** 2
        num = np.sum(W[None, :] * softplus(1.0 - x2, w_quench), axis=1)
        den = np.sum(W) * softplus(1.0, w_quench)
    else:
        g_eff = softplus(g_2d - alpha_E * gE_2d, w_quench * g_2d)
        g_eff0 = softplus(g_2d, w_quench * g_2d)
        num = np.sum(W[None, :] * g_eff, axis=1)
        den = np.sum(W[None, :] * g_eff0, axis=1)
    return quench_floor + (1.0 - quench_floor) * (num / np.maximum(den, 1e-30))


def eval_chi_and_D(g, Ti, Te, ne, Omega, params: SolverParams, cal_gE=2.15,
                   spec_quench=None, gamma_lin_profile=None,
                   include_dia_Er: bool = False, k_neo_pol: float = 1.17):
    """Smooth stiff critical-gradient diffusivities + smooth ExB shear quench (single-gamma, radial, or multi-ky)."""
    rho, R0, a_max = g["rho"], g["R0"], g["a_max"]
    q = g["q_flat"] if params.use_flat_q else g["q_full"]
    # Log gradients R0/L_X = -(R0 / a_max) * d(ln X)/drho (smoothed near axis)
    dTi = np.gradient(np.maximum(Ti, 0.2), rho)
    dTe = np.gradient(np.maximum(Te, 0.2), rho)
    dne = np.gradient(np.maximum(ne, 1e18), rho)
    RLTi = np.clip(-(R0 / a_max) * dTi / np.maximum(Ti, 0.2), -2.0, 20.0)
    RLTe = np.clip(-(R0 / a_max) * dTe / np.maximum(Te, 0.2), -2.0, 20.0)
    RLne = np.clip(-(R0 / a_max) * dne / np.maximum(ne, 1e18), -2.0, 12.0)

    # GyroBohm reference diffusivity chi_GB = (T_e/e)^{3/2} m_i^{1/2} / (a_max B^2)
    cs = np.sqrt(np.maximum(Te, 0.2) * KEV / M_DT)
    rho_s = cs * M_DT / (E_CHARGE * B0_ITER)
    chi_gb = (rho_s**2) * (cs / a_max)  # ~ 0.1..1.2 m^2/s in ITER core

    # Smooth ExB shear quench factor (C^infty everywhere, zero hard kink!)
    Om_ExB = Omega + compute_omega_dia_pol(g, Ti, ne, k_neo=k_neo_pol, use_flat_q=params.use_flat_q) if include_dia_Er else Omega
    gE_csa = compute_gamma_E_csa(rho, Om_ExB, q, Te, a_max, R0, cal_factor=cal_gE)
    if spec_quench is not None:
        F_E = eval_spectrum_quench(
            gE_csa, spec_quench["ky"], spec_quench["gamma"],
            ky0=spec_quench.get("ky0", 0.20), alpha_E=params.alpha_E,
            w_quench=params.w_quench, quench_floor=params.quench_floor,
            weights=spec_quench.get("weights", None),
            quench_kind=spec_quench.get("quench_kind", params.quench_kind),
        )
    else:
        g_lin = gamma_lin_profile if gamma_lin_profile is not None else params.gamma_lin_csa
        if params.quench_kind == "lorentz_quad":
            x = params.alpha_E * gE_csa / g_lin
            F_E = params.quench_floor + (1.0 - params.quench_floor) / (1.0 + x**2)
        elif params.quench_kind == "cutoff_quad":
            x2 = (params.alpha_E * gE_csa / g_lin) ** 2
            F_E = params.quench_floor + (1.0 - params.quench_floor) * (softplus(1.0 - x2, params.w_quench) / softplus(1.0, params.w_quench))
        else:
            g_eff_ratio = softplus(g_lin - params.alpha_E * gE_csa, params.w_quench * g_lin) / g_lin
            F_E = params.quench_floor + (1.0 - params.quench_floor) * (np.minimum(g_eff_ratio, 1.5) ** params.quench_power)
            # Normalize so F_E <= 1 at gE=0 (softplus(g, w*g)/g = 1 + w*log(1+exp(-1/w)) ~ 1.00019)
            F_E0 = params.quench_floor + (1.0 - params.quench_floor) * ((softplus(g_lin, params.w_quench * g_lin) / g_lin) ** params.quench_power)
            F_E = F_E / F_E0

    # Neoclassical floor (small ion thermal ~0.04-0.12 m^2/s)
    chi_neo = 0.08 * (Te / 10.0) ** (-0.5) * (q / 1.5) ** 2
    chi_i_unq = chi_neo + chi_gb * (params.chi_i0 + params.chi_is * softplus(RLTi - params.kappa_ci, params.w_stiff))
    chi_e_unq = 0.02 + chi_gb * (params.chi_e0 + params.chi_es * softplus(RLTe - params.kappa_ce, params.w_stiff))
    chi_i = chi_neo + F_E * (chi_i_unq - chi_neo)
    chi_e = 0.02 + F_E * (chi_e_unq - 0.02)
    # Cap only far outside physical range for numerical hygiene
    chi_i = np.clip(chi_i, 0.03, 50.0)
    chi_e = np.clip(chi_e, 0.02, 50.0)
    if params.f_low_D > 0.0:
        D_unq = np.clip(params.D_fac * 0.5 * (np.clip(chi_i_unq, 0.03, 50.0) + np.clip(chi_e_unq, 0.02, 50.0)), 0.02, 20.0)
        D_n = np.clip(D_unq * ((1.0 - params.f_low_D) + params.f_low_D * F_E), 0.02, 20.0)
        V_n = -params.C_n * D_unq / R0
    else:
        D_n = np.clip(params.D_fac * 0.5 * (chi_i + chi_e), 0.02, 20.0)
        V_n = -params.C_n * D_n / R0
    return chi_i, chi_e, D_n, V_n, F_E, gE_csa, RLTi, RLTe, RLne


def get_prescribed_omega(g, mode: str, pub):
    """Exact prescribed profiles from 2511.03336, 2512.23682, and Chrystal et al. (2020)."""
    rho = g["rho"]
    if mode == "qlk":
        return g["Om_qlk_ref"].copy()
    if mode == "chrystal":
        return g["Om_chr_ref"].copy()
    if mode == "zero":
        return np.zeros_like(rho)
    if mode in ("chrystal_sat0", "chrystal_sat1", "chrystal_sat1_noint",
                "chrystal_sat0_in06", "chrystal_sat1_in06",
                "chrystal_sat0_out06", "chrystal_sat1_out06"):
        ch_om = pub["Chrystal_2020_NF60_036003"]["fig8_profiles"]["omega_krad"]
        key = "SAT0_w_Rot" if "sat0" in mode else ("SAT1_wo_IntRot" if "noint" in mode else "SAT1_w_Rot")
        om = np.interp(rho, ch_om[key]["rho"], np.array(ch_om[key]["val"]) * 1e3)
        if mode.endswith("_in06"):
            om6 = float(np.interp(0.60, rho, om))
            return np.where(rho <= 0.60, om, om6)
        if mode.endswith("_out06"):
            om6 = float(np.interp(0.60, rho, om))
            return np.where(rho >= 0.60, om, om6)
        return om
    if mode.startswith("mult_"):
        amp = float(mode.split("_")[1]) / 20.0
        r20 = pub["arXiv_2512_23682"]["rotation_profiles_krad_s"]["20_krad"]
        return amp * np.interp(rho, r20["rho"], np.array(r20["val"]) * 1e3)
    if mode.startswith("rigid_"):
        amp = float(mode.split("_")[1]) * 1e3
        return g["Om_qlk_ref"].copy() + amp
    raise ValueError(f"Unknown prescribed_Omega={mode}")


def solve_coupled(geom_data: ITERGeometryAndData, params: SolverParams, cal_gE=2.15,
                  mom_solver: str = "if", init_mode: str = "default", grid_override=None,
                  spec_quench=None, gamma_lin_profile=None, Pr_profile=None, Cp_mode: str = "const",
                  include_dia_Er: bool = False, k_neo_pol: float = 1.17, Pr_shear_cfb: float = 0.0):
    """
    Solve coupled 1D (T_i, T_e, n_e, Omega_phi) steady state to residual < params.tol.
      - mom_solver: 'if' (exact integrating factor, default) or 'fvm' (Scharfetter-Gummel FVM)
      - init_mode: 'default' (QLK baseline), 'cold' (0.5x T, Omega=0), or 'hot' (1.8x T, Omega=50 krad/s)
      - grid_override: optional pre-evaluated geometry dict for PCHIP/Miller/inertia robustness checks
      - Pr_profile / Cp_mode: optional radially varying Pr(rho) and C_p(rho) checks (e.g. Zimmermann 2023 ad0489)
      - include_dia_Er / k_neo_pol: optional radial force balance (diamagnetic + banana-regime neoclassical poloidal E_r)
      - Pr_shear_cfb: optional nonlinear ExB-shear momentum feedback Pr(gE) = Pr*(0.15 + 0.85/(1 + c_fb*(gE/g_lin)^2))
    """
    g = grid_override if grid_override is not None else geom_data.eval_grid(params.N_rho)
    rho, Vp, dr, grad1, grad2, S_area, R2_avg, R0 = (
        g["rho"], g["Vp"], g["dr"], g["grad1"], g["grad2"], g["S_area"], g["R2_avg"], g["R0"]
    )
    # Coupled toroidal momentum metric factors: <R^2 |grad rho|^2> and <R^2 |grad rho|>
    # Default to decoupled <R^2><|grad rho|^2> and <R^2><|grad rho|> unless overridden by exact 2D Miller check.
    R2_grad2 = g.get("R2_grad2", R2_avg * grad2)
    R2_grad1 = g.get("R2_grad1", R2_avg * grad1)
    # Initial guess
    if init_mode == "cold":
        Ti = 0.5 * g["Ti_qlk"].copy()
        Te = 0.5 * g["Te_qlk"].copy()
        ne = 0.7 * g["ne_qlk"].copy()
    elif init_mode == "hot":
        Ti = 1.8 * g["Ti_qlk"].copy()
        Te = 1.8 * g["Te_qlk"].copy()
        ne = 1.3 * g["ne_qlk"].copy()
    else:
        Ti = g["Ti_qlk"].copy()
        Te = g["Te_qlk"].copy()
        ne = g["ne_qlk"].copy()
    if params.prescribed_Omega:
        Omega = get_prescribed_omega(g, params.prescribed_Omega, geom_data.pub)
    elif init_mode == "cold":
        Omega = np.zeros_like(rho)
    elif init_mode == "hot":
        Omega = np.full_like(rho, 50.0e3)
    else:
        Omega = np.full_like(rho, params.Omega_ped_krad * 1e3)

    tau_nbi = params.T_nbi_Nm * g["tau_unit"]
    tau_res_den = residual_stress_torque_density(g, params.tau_res_Nm, params.res_shape)
    Pi_res_contra = residual_stress_profile(g, params.tau_res_Nm, params.res_shape)

    resid_hist = []
    converged = False
    for it in range(params.max_iter):
        chi_i, chi_e, D_n, V_n, F_E, gE_csa, RLTi, RLTe, RLne = eval_chi_and_D(
            g, Ti, Te, ne, Omega, params, cal_gE=cal_gE,
            spec_quench=spec_quench, gamma_lin_profile=gamma_lin_profile,
            include_dia_Er=include_dia_Er, k_neo_pol=k_neo_pol,
        )

        # Fusion alpha power (50-50 D-T)
        ni = g["f_DT"] * ne
        sv = bosch_hale_dt(Ti)
        s_alpha = 0.25 * (ni**2) * sv
        p_alpha = s_alpha * E_ALPHA
        f_i, f_e = alpha_heating_split(Te, ne)
        q_ei = ie_exchange_rate(Te, Ti, ne)
        p_rad = radiation_loss(Te, ne, g["Zeff"])

        # Source vectors (SI: W/m^3, m^-3/s)
        S_i = g["Si_nbi"] + f_i * p_alpha + q_ei
        S_e = g["Se_aux"] + f_e * p_alpha - q_ei - p_rad
        S_n = g["Sn_tot"]

        # Solve 1D conservative FVM equations for n_e, T_i [keV], T_e [keV]
        ne_new = solve_fvm_conservative_1d(rho, Vp, Vp * grad2 * D_n, -Vp * grad1 * V_n, S_n, g["ne_ped"])
        ne_new = np.clip(ne_new, 0.5 * g["ne_ped"], 3.0e20)

        # Note: -div(n_i chi_i grad(T_i [J])) = S_i => divide by KEV to solve in keV!
        ni_use = g["f_DT"] * ne
        Ti_new = solve_fvm_conservative_1d(rho, Vp, Vp * grad2 * ni_use * chi_i * KEV, np.zeros_like(rho), S_i, g["Ti_ped"])
        Te_new = solve_fvm_conservative_1d(rho, Vp, Vp * grad2 * ne * chi_e * KEV, np.zeros_like(rho), S_e, g["Te_ped"])
        Ti_new = np.clip(Ti_new, 0.5 * g["Ti_ped"], 60.0)
        Te_new = np.clip(Te_new, 0.5 * g["Te_ped"], 60.0)

        # Toroidal angular momentum solve (integrating factor or conservative FVM cross-check)
        Pr_eff = Pr_profile if Pr_profile is not None else params.Pr
        if Pr_shear_cfb > 0.0:
            g_ref = gamma_lin_profile if gamma_lin_profile is not None else params.gamma_lin_csa
            Pr_eff = Pr_eff * (0.15 + 0.85 / (1.0 + Pr_shear_cfb * (gE_csa / g_ref) ** 2))
        if Cp_mode == "ad0489_RLn":
            Cp_eff = np.clip(0.85 * RLne - 0.20, 0.5, 5.0)
        elif Cp_mode == "ad0489_outer":
            Cp_eff = 0.8 + 3.2 * (rho / RHO_PED) ** 3
        else:
            Cp_eff = params.C_pinch
        if params.prescribed_Omega:
            Om_new = Omega
        else:
            chi_phi = np.maximum(Pr_eff * chi_i, 0.005)
            V_c = -Cp_eff * chi_phi / R0
            if mom_solver == "if":
                Om_new = solve_momentum_integrating_factor(
                    rho, Vp, M_DT, ni_use, np.ones_like(rho), R2_grad2, R2_grad1,
                    chi_phi, V_c, Pi_res_contra, tau_nbi, params.Omega_ped_krad * 1e3
                )
            elif mom_solver == "fvm":
                A_mom_i = Vp * M_DT * ni_use * R2_grad2 * chi_phi
                B_mom_i = -Vp * M_DT * ni_use * R2_grad1 * V_c
                Om_new = solve_fvm_conservative_1d(
                    rho, Vp, A_mom_i, B_mom_i, tau_nbi + tau_res_den, params.Omega_ped_krad * 1e3
                )
            else:
                raise ValueError(f"Unknown mom_solver={mom_solver}")
            Om_new = np.clip(Om_new, -1.5e5, 4.0e5)

        r_Ti = float(np.linalg.norm(Ti_new - Ti) / max(np.linalg.norm(Ti), 1e-12))
        r_Te = float(np.linalg.norm(Te_new - Te) / max(np.linalg.norm(Te), 1e-12))
        r_ne = float(np.linalg.norm(ne_new - ne) / max(np.linalg.norm(ne), 1e-12))
        r_Om = float(np.linalg.norm(Om_new - Omega) / max(np.linalg.norm(Omega), 1e3)) if not params.prescribed_Omega else 0.0
        rmax = max(r_Ti, r_Te, r_ne, r_Om)
        resid_hist.append(rmax)

        lam = params.relax
        Ti = (1.0 - lam) * Ti + lam * Ti_new
        Te = (1.0 - lam) * Te + lam * Te_new
        ne = (1.0 - lam) * ne + lam * ne_new
        if not params.prescribed_Omega:
            Omega = (1.0 - lam) * Omega + lam * Om_new
        if rmax < params.tol:
            converged = True
            break

    # Final diagnostics & exact global conservation checks
    chi_i, chi_e, D_n, V_n, F_E, gE_csa, RLTi, RLTe, RLne = eval_chi_and_D(
        g, Ti, Te, ne, Omega, params, cal_gE=cal_gE,
        spec_quench=spec_quench, gamma_lin_profile=gamma_lin_profile,
        include_dia_Er=include_dia_Er, k_neo_pol=k_neo_pol,
    )
    ni = g["f_DT"] * ne
    s_alpha = 0.25 * (ni**2) * bosch_hale_dt(Ti)
    p_alpha = s_alpha * E_ALPHA
    P_alpha_MW = float(np.sum(p_alpha * Vp) * dr / 1e6)
    P_fus_MW = P_alpha_MW * (E_FUS / E_ALPHA)
    P_aux_MW = float(np.sum((g["Se_aux"] + g["Si_nbi"]) * Vp) * dr / 1e6)
    P_rad_MW = float(np.sum(radiation_loss(Te, ne, g["Zeff"]) * Vp) * dr / 1e6)
    P_sep_MW = P_aux_MW + P_alpha_MW - P_rad_MW
    Q_fus = P_fus_MW / max(P_aux_MW, 1e-9)

    # Check global & local toroidal momentum conservation with real geometry:
    # Contravariant fluxes <Pi . grad rho> [N m / m^3] satisfy V' * <Pi_tot . grad rho> = T_enc [N m].
    # Physical surface-averaged fluxes Pi_phys = <Pi . grad rho> / <|grad rho|> [N m / m^2 = N/m]
    # satisfy S_area * Pi_phys = V' * <Pi_tot . grad rho> = T_enc [N m].
    Pr_eff = Pr_profile if Pr_profile is not None else params.Pr
    if Pr_shear_cfb > 0.0:
        g_ref = gamma_lin_profile if gamma_lin_profile is not None else params.gamma_lin_csa
        Pr_eff = Pr_eff * (0.15 + 0.85 / (1.0 + Pr_shear_cfb * (gE_csa / g_ref) ** 2))
    if Cp_mode == "ad0489_RLn":
        Cp_eff = np.clip(0.85 * RLne - 0.20, 0.5, 5.0)
    elif Cp_mode == "ad0489_outer":
        Cp_eff = 0.8 + 3.2 * (rho / RHO_PED) ** 3
    else:
        Cp_eff = params.C_pinch
    chi_phi = np.maximum(Pr_eff * chi_i, 0.005)
    V_c = -Cp_eff * chi_phi / R0
    dOm_drho = np.gradient(Omega, rho)
    Pi_diff_contra = -M_DT * ni * R2_grad2 * chi_phi * dOm_drho
    Pi_conv_contra = M_DT * ni * R2_grad1 * V_c * Omega
    Pi_tot_contra = Pi_diff_contra + Pi_conv_contra + Pi_res_contra
    Pi_diff = Pi_diff_contra / grad1
    Pi_conv = Pi_conv_contra / grad1
    Pi_res = Pi_res_contra / grad1

    T_enc = np.cumsum(tau_nbi * Vp) * dr - 0.5 * tau_nbi * Vp * dr
    T_calc = Vp * Pi_tot_contra  # identically equal to S_area * (Pi_diff + Pi_conv + Pi_res)
    T_rho085_enc = float(np.interp(0.85, rho, T_enc))
    T_rho085_calc = float(np.interp(0.85, rho, T_calc))
    # Exact half-cell boundary torque at rho_ped - 0.25*dr (consistent with integrating-factor step)
    Om_ped_val = float(params.Omega_ped_krad * 1e3)
    A_mom = Vp * M_DT * ni * R2_grad2 * chi_phi
    B_mom = Vp * M_DT * ni * R2_grad1 * V_c
    T_res_enc_arr = -Vp * Pi_res_contra
    A_m = A_mom[-1] + 0.25 * (A_mom[-1] - A_mom[-2])
    B_m = B_mom[-1] + 0.25 * (B_mom[-1] - B_mom[-2])
    T_res_m = T_res_enc_arr[-1] + 0.25 * (T_res_enc_arr[-1] - T_res_enc_arr[-2])
    dOm_b = (Om_ped_val - Omega[-1]) / (0.5 * dr)
    Om_b = 0.5 * (Omega[-1] + Om_ped_val)
    T_boundary_calc = float(-A_m * dOm_b + B_m * Om_b - T_res_m)
    T_boundary_target = float(params.T_nbi_Nm - 0.25 * tau_nbi[-1] * Vp[-1] * dr)
    T_target = float(params.T_nbi_Nm)
    # Face-centered torque conservation across interior faces (rho >= 0.1)
    dOm_f = np.diff(Omega) / dr
    Om_f = 0.5 * (Omega[:-1] + Omega[1:])
    A_f = 0.5 * (A_mom[:-1] + A_mom[1:])
    B_f = 0.5 * (B_mom[:-1] + B_mom[1:])
    T_res_f = 0.5 * (T_res_enc_arr[:-1] + T_res_enc_arr[1:])
    T_face_calc = -A_f * dOm_f + B_f * Om_f - T_res_f
    T_face_enc = np.cumsum(tau_nbi * Vp)[:-1] * dr
    m_face = (rho[:-1] + 0.5 * dr) >= 0.10
    if not params.prescribed_Omega:
        torque_rho085_rel = float(abs(T_rho085_calc - T_rho085_enc) / max(abs(T_rho085_enc), 1e-6))
        torque_edge_rel = float(abs(T_boundary_calc - T_boundary_target) / max(abs(T_boundary_target), 1e-6))
        torque_face_max_rel = float(np.max(np.abs(T_face_calc[m_face] - T_face_enc[m_face]) / np.maximum(np.abs(T_face_enc[m_face]), 1e-6)))
    else:
        torque_rho085_rel = None
        torque_edge_rel = None
        torque_face_max_rel = None
    # Also compute exact boundary flux of heat and particles using last cell half-step
    q_i_edge = -ni[-1] * chi_i[-1] * grad2[-1] * KEV * (g["Ti_ped"] - Ti[-1]) / (0.5 * dr)
    q_e_edge = -ne[-1] * chi_e[-1] * grad2[-1] * KEV * (g["Te_ped"] - Te[-1]) / (0.5 * dr)
    P_sep_flux_MW = float((Vp[-1] * (q_i_edge + q_e_edge)) / 1e6)
    Af_n = Vp[-1] * grad2[-1] * D_n[-1]
    Bf_n = -Vp[-1] * grad1[-1] * V_n[-1]
    hb_n = 0.5 * dr
    Pe_n = float(np.clip(Bf_n * hb_n / max(Af_n, 1e-30), -60.0, 60.0))
    ber_p = (1.0 - 0.5 * Pe_n + Pe_n**2 / 12.0) if abs(Pe_n) < 1e-5 else Pe_n / np.expm1(Pe_n)
    ber_m = (1.0 + 0.5 * Pe_n + Pe_n**2 / 12.0) if abs(Pe_n) < 1e-5 else (-Pe_n) / np.expm1(-Pe_n)
    Gamma_n_edge = float((Af_n / hb_n) * (ber_p * ne[-1] - ber_m * g["ne_ped"]))
    S_n_total = float(np.sum(g["Sn_tot"] * Vp) * dr)
    particle_cons_rel = float(abs(Gamma_n_edge - S_n_total) / max(abs(S_n_total), 1e-6))

    # Confinement times W_th/P_loss and L_phi/T_nbi
    W_th_J = float(np.sum(1.5 * (ne * Te + ni * Ti) * KEV * Vp) * dr)
    L_phi_Nms = float(np.sum(M_DT * ni * R2_avg * Omega * Vp) * dr)
    tau_E_s = W_th_J / max(P_sep_MW * 1e6, 1.0)
    tau_phi_s = L_phi_Nms / max(params.T_nbi_Nm, 1e-6) if not params.prescribed_Omega else None
    m_hol = (rho > 0.25) & (rho < 0.85)
    is_hollow = bool(np.any(dOm_drho[m_hol] > 0.0))

    return dict(
        converged=converged,
        iters=it + 1,
        final_resid=float(resid_hist[-1]),
        params=asdict(params),
        rho=rho, Ti=Ti, Te=Te, ne=ne, Omega=Omega, vtor_km_s=Omega * R0 / 1e3,
        chi_i=chi_i, chi_e=chi_e, chi_phi=chi_phi, F_E=F_E, gE_csa=gE_csa,
        RLTi=RLTi, RLTe=RLTe, RLne=RLne,
        Pi_diff=Pi_diff, Pi_conv=Pi_conv, Pi_res=Pi_res,
        T_calc_Nm=T_calc, T_enc_Nm=T_enc, S_area=S_area,
        P_alpha_MW=P_alpha_MW, P_fus_MW=P_fus_MW, P_aux_MW=P_aux_MW,
        P_rad_MW=P_rad_MW, P_sep_MW=P_sep_MW, P_sep_flux_MW=P_sep_flux_MW,
        Q_fus=Q_fus,
        W_th_MJ=W_th_J / 1e6, L_phi_Nms=L_phi_Nms, tau_E_s=tau_E_s, tau_phi_s=tau_phi_s,
        Ti0=float(Ti[0]), Te0=float(Te[0]), ne0_e20=float(ne[0] / 1e20),
        Omega0_krad=float(Omega[0] / 1e3),
        Omega_rho05_krad=float(np.interp(0.5, rho, Omega) / 1e3),
        vtor0_km_s=float(Omega[0] * R0[0] / 1e3),
        Mach0=float((Omega[0] * R0[0]) / np.sqrt(max(float(Te[0]), 0.1) * KEV / M_DT)),
        gE_rho05=float(np.interp(0.5, rho, gE_csa)),
        dOm_drho_max_krad=float(np.max(np.abs(dOm_drho)) / 1e3),
        max_dOm_drho_pos_krad=float(np.max(dOm_drho[m_hol]) / 1e3),
        hollow_frac=float(np.mean(dOm_drho[m_hol] > 0.0)),
        is_hollow=is_hollow,
        energy_cons_rel=float(abs(P_sep_flux_MW - P_sep_MW) / max(abs(P_sep_MW), 1e-6)),
        particle_cons_rel=particle_cons_rel,
        torque_rho085_calc_Nm=T_rho085_calc,
        torque_rho085_enc_Nm=T_rho085_enc,
        torque_rho085_rel=torque_rho085_rel,
        torque_edge_Nm=T_boundary_calc,
        torque_target_Nm=T_target,
        torque_edge_rel=torque_edge_rel,
        torque_face_max_rel=torque_face_max_rel,
    )


def verify_solver():
    """
    Analytical MMS/exact ODE verification of momentum & FVM solvers (both unit and
    ITER-like non-unit metric factors), real CHEASE ITER geometry torque-conservation
    and IF-vs-FVM cross-verification, plus 2511.03336 ExB shear calibration check.
    """
    # 1. Exact closed-form constant-coefficient inward-pinch advection-diffusion ODE
    #    with ITER-like NON-UNIT metric factors (grad1 = 0.42 m^-1, grad2 = 0.42^2 m^-2,
    #    V' = 1000.0 m^3, m_i n_i <R^2> = 2e-5 kg/m):
    #    -(1/V') d/drho [ V' (A_eff dy/drho + B_eff y) ] = S0,  y(L) = yb
    #    Integrating once: -(A_eff dy/drho + B_eff y) = S0 * rho.
    #    Exact: y(r) = yb*exp(c*(L-r)) + (s/c^2)*[(c*L - 1)*exp(c*(L-r)) - (c*r - 1)]
    #    where c = B_eff / A_eff and s = S0 / A_eff.
    #    (Any erroneous extra factor of <|grad rho|> in V' causes >130% error here.)
    errs_fvm, errs_if = [], []
    m_n_R2 = 2.0e-5
    chi0, Vc0, g1_c, g2_c, Vp0, S0, L, yb = 1.5, -0.5, 0.42, 0.42**2, 1000.0, 0.05, RHO_PED, 2000.0
    A_eff = m_n_R2 * chi0 * g2_c
    B_eff = -m_n_R2 * Vc0 * g1_c
    c = B_eff / A_eff
    s_eff = S0 / A_eff
    for N in [32, 64, 128, 256]:
        dr = L / N
        rho = (np.arange(N) + 0.5) * dr
        Vp = np.full(N, Vp0)
        y_ex = yb * np.exp(c * (L - rho)) + (s_eff / c**2) * ((c * L - 1.0) * np.exp(c * (L - rho)) - (c * rho - 1.0))
        y_fvm = solve_fvm_conservative_1d(rho, Vp, Vp * A_eff, Vp * B_eff, np.full(N, S0), yb)
        y_if = solve_momentum_integrating_factor(
            rho, Vp, 1.0, m_n_R2, np.ones(N), np.full(N, g2_c), np.full(N, g1_c),
            np.full(N, chi0), np.full(N, Vc0), np.zeros(N), np.full(N, S0), yb
        )
        errs_fvm.append(float(np.linalg.norm(y_fvm - y_ex) / np.linalg.norm(y_ex)))
        errs_if.append(float(np.linalg.norm(y_if - y_ex) / np.linalg.norm(y_ex)))
    ord_fvm = [float(np.log2(errs_fvm[i] / errs_fvm[i + 1])) for i in range(len(errs_fvm) - 1)]
    ord_if = [float(np.log2(errs_if[i] / errs_if[i + 1])) for i in range(len(errs_if) - 1)]

    # 2. Real CHEASE ITER geometry torque-conservation & IF-vs-FVM cross-verification
    #    (tests real V', <|grad rho|>, <|grad rho|^2>, <R^2>, NBI deposition, and residual stress)
    gd = ITERGeometryAndData()
    real_geom_check = {}
    for case_lbl, tau_res_test in [("nbi_only_33Nm", 0.0), ("nbi_33Nm_res_m45Nm", -45.0)]:
        by_N = []
        for N in [64, 128, 256, 512]:
            g = gd.eval_grid(N)
            rho, Vp, dr, grad1, grad2, R2_avg, R0, S_area = (
                g["rho"], g["Vp"], g["dr"], g["grad1"], g["grad2"], g["R2_avg"], g["R0"], g["S_area"]
            )
            ni = g["f_DT"] * g["ne_qlk"]
            chi_phi = 0.5 + 1.5 * rho**2  # smooth ITER-like diffusivity profile [m^2/s]
            V_c = -2.0 * chi_phi / R0
            tau_nbi = T_NBI_NOM * g["tau_unit"]
            tau_res_den = residual_stress_torque_density(g, tau_res_test, shape="mid_core")
            Pi_res_contra = residual_stress_profile(g, tau_res_test, shape="mid_core")
            Om_ped_test = 2.0e3

            Om_if = solve_momentum_integrating_factor(
                rho, Vp, M_DT, ni, R2_avg, grad2, grad1,
                chi_phi, V_c, Pi_res_contra, tau_nbi, Om_ped_test
            )
            A_mom = Vp * M_DT * ni * R2_avg * chi_phi * grad2
            B_mom = -Vp * M_DT * ni * R2_avg * V_c * grad1
            Om_fvm = solve_fvm_conservative_1d(rho, Vp, A_mom, B_mom, tau_nbi + tau_res_den, Om_ped_test)

            # Evaluate torque carried by Om_if via both V'*<Pi.grad rho> and S_area*Pi_phys
            dOm = np.gradient(Om_if, rho)
            Pi_diff_c = -M_DT * ni * R2_avg * chi_phi * grad2 * dOm
            Pi_conv_c = M_DT * ni * R2_avg * V_c * grad1 * Om_if
            Pi_tot_c = Pi_diff_c + Pi_conv_c + Pi_res_contra
            T_calc = Vp * Pi_tot_c
            T_calc_via_S = S_area * (Pi_tot_c / grad1)
            assert np.allclose(T_calc, T_calc_via_S, rtol=1e-13, atol=1e-13)
            T_enc = np.cumsum(tau_nbi * Vp) * dr - 0.5 * tau_nbi * Vp * dr

            T50_c, T50_e = float(np.interp(0.50, rho, T_calc)), float(np.interp(0.50, rho, T_enc))
            T85_c, T85_e = float(np.interp(0.85, rho, T_calc)), float(np.interp(0.85, rho, T_enc))
            # Half-cell boundary check
            T_res_arr = -Vp * Pi_res_contra
            A_m = A_mom[-1] + 0.25 * (A_mom[-1] - A_mom[-2])
            B_m = -B_mom[-1] - 0.25 * (B_mom[-1] - B_mom[-2])
            T_res_m = T_res_arr[-1] + 0.25 * (T_res_arr[-1] - T_res_arr[-2])
            T_b_c = float(-A_m * (Om_ped_test - Om_if[-1]) / (0.5 * dr) + B_m * 0.5 * (Om_if[-1] + Om_ped_test) - T_res_m)
            T_b_e = float(T_NBI_NOM - 0.25 * tau_nbi[-1] * Vp[-1] * dr)
            # Face-centered max relative torque residual on rho >= 0.10
            dOm_f = np.diff(Om_if) / dr
            Om_f = 0.5 * (Om_if[:-1] + Om_if[1:])
            T_f_c = -0.5 * (A_mom[:-1] + A_mom[1:]) * dOm_f - 0.5 * (B_mom[:-1] + B_mom[1:]) * Om_f - 0.5 * (T_res_arr[:-1] + T_res_arr[1:])
            T_f_e = np.cumsum(tau_nbi * Vp)[:-1] * dr
            mf = (rho[:-1] + 0.5 * dr) >= 0.10
            face_max_rel = float(np.max(np.abs(T_f_c[mf] - T_f_e[mf]) / np.maximum(np.abs(T_f_e[mf]), 1e-6)))
            if_vs_fvm = float(np.linalg.norm(Om_if - Om_fvm) / max(np.linalg.norm(Om_if), 1e-12))

            by_N.append(dict(
                N_rho=N,
                T_rho050_calc_Nm=T50_c, T_rho050_enc_Nm=T50_e,
                T_rho050_rel=float(abs(T50_c - T50_e) / max(abs(T50_e), 1e-6)),
                T_rho085_calc_Nm=T85_c, T_rho085_enc_Nm=T85_e,
                T_rho085_rel=float(abs(T85_c - T85_e) / max(abs(T85_e), 1e-6)),
                T_edge_calc_Nm=T_b_c, T_edge_enc_Nm=T_b_e,
                T_edge_rel=float(abs(T_b_c - T_b_e) / max(abs(T_b_e), 1e-6)),
                T_face_max_rel=face_max_rel,
                if_vs_fvm_L2_rel=if_vs_fvm,
            ))
        real_geom_check[case_lbl] = by_N
        # Hard guard: torque conservation at N=256 must hold to < 1e-3 at rho=0.85 and boundary
        n256 = [x for x in by_N if x["N_rho"] == 256][0]
        assert n256["T_rho085_rel"] < 1e-3, f"Torque conservation failed at rho=0.85: {n256}"
        assert n256["T_edge_rel"] < 1e-3, f"Torque conservation failed at boundary: {n256}"
        assert n256["if_vs_fvm_L2_rel"] < 5e-3, f"IF vs FVM mismatch on real geometry: {n256}"

    # 2b. Exact physical invariance tests on real CHEASE geometry (N=256):
    #     linear superposition (pedestal + NBI + residual stress), zero-torque Pr-invariance,
    #     pure-NBI 1/Pr scaling, and zero-source/zero-BC triviality.
    g256 = gd.eval_grid(256)
    ni_t = g256["f_DT"] * g256["ne_qlk"]
    chi_t = 0.5 + 1.5 * g256["rho"] ** 2
    Vc_t = -2.0 * chi_t / g256["R0"]
    tau_t = T_NBI_NOM * g256["tau_unit"]
    Pi_res_t = residual_stress_profile(g256, 15.0, "mid_core")
    z256 = np.zeros(256)
    Om_p = solve_momentum_integrating_factor(g256["rho"], g256["Vp"], M_DT, ni_t, g256["R2_avg"], g256["grad2"], g256["grad1"], chi_t, Vc_t, z256, z256, 2.0e3)
    Om_n = solve_momentum_integrating_factor(g256["rho"], g256["Vp"], M_DT, ni_t, g256["R2_avg"], g256["grad2"], g256["grad1"], chi_t, Vc_t, z256, tau_t, 0.0)
    Om_r = solve_momentum_integrating_factor(g256["rho"], g256["Vp"], M_DT, ni_t, g256["R2_avg"], g256["grad2"], g256["grad1"], chi_t, Vc_t, Pi_res_t, z256, 0.0)
    Om_a = solve_momentum_integrating_factor(g256["rho"], g256["Vp"], M_DT, ni_t, g256["R2_avg"], g256["grad2"], g256["grad1"], chi_t, Vc_t, Pi_res_t, tau_t, 2.0e3)
    Om_p2 = solve_momentum_integrating_factor(g256["rho"], g256["Vp"], M_DT, ni_t, g256["R2_avg"], g256["grad2"], g256["grad1"], 2.0 * chi_t, 2.0 * Vc_t, z256, z256, 2.0e3)
    Om_n2 = solve_momentum_integrating_factor(g256["rho"], g256["Vp"], M_DT, ni_t, g256["R2_avg"], g256["grad2"], g256["grad1"], 2.0 * chi_t, 2.0 * Vc_t, z256, tau_t, 0.0)
    Om_0 = solve_momentum_integrating_factor(g256["rho"], g256["Vp"], M_DT, ni_t, g256["R2_avg"], g256["grad2"], g256["grad1"], chi_t, Vc_t, z256, z256, 0.0)
    invariances = dict(
        superposition_rel=float(np.linalg.norm((Om_p + Om_n + Om_r) - Om_a) / max(np.linalg.norm(Om_a), 1e-12)),
        zero_torque_Pr_invariance_rel=float(np.linalg.norm(Om_p2 - Om_p) / max(np.linalg.norm(Om_p), 1e-12)),
        pure_nbi_inv_Pr_scaling_rel=float(np.linalg.norm(2.0 * Om_n2 - Om_n) / max(np.linalg.norm(Om_n), 1e-12)),
        zero_source_zero_bc_norm=float(np.linalg.norm(Om_0)),
    )
    assert invariances["superposition_rel"] < 1e-13
    assert invariances["zero_torque_Pr_invariance_rel"] < 1e-13
    assert invariances["pure_nbi_inv_Pr_scaling_rel"] < 1e-13
    assert invariances["zero_source_zero_bc_norm"] < 1e-13

    # 3. Check NBI torque kinematics & ExB shear against 2511.03336 Sec. IX
    T_gross = nbi_torque_kinematic_Nm(33.0, 1.0, 5.3)
    T_abs = nbi_torque_kinematic_Nm(30.6, 1.0, 5.3)
    g = gd.eval_grid(128)
    gE_q_raw = float(np.interp(0.5, g["rho"], compute_gamma_E_csa(g["rho"], g["Om_qlk_ref"], g["q_full"], g["Te_qlk"], g["a_max"], g["R0"], 1.0)))
    gE_c_raw = float(np.interp(0.5, g["rho"], compute_gamma_E_csa(g["rho"], g["Om_chr_ref"], g["q_full"], g["Te_qlk"], g["a_max"], g["R0"], 1.0)))
    cal_gE = 0.058 / gE_c_raw  # calibrate to Chrystal 0.058 c_s/a at rho=0.5 (check QLK against 0.014!)
    return dict(
        fvm_rel_err=errs_fvm, fvm_orders=ord_fvm,
        if_rel_err=errs_if, if_orders=ord_if,
        mms_nonunit_grad1=g1_c,
        real_geometry_torque_check=real_geom_check,
        physical_invariances=invariances,
        T_nbi_gross_33MW_Nm=T_gross, T_nbi_absorbed_30p6MW_Nm=T_abs,
        gE_rho05_qlk_cyl=gE_q_raw, gE_rho05_chr_cyl=gE_c_raw,
        cal_gE_to_2511=cal_gE,
        gE_rho05_qlk_cal=gE_q_raw * cal_gE, gE_rho05_chr_cal=gE_c_raw * cal_gE,
        paper_gE_rho05_qlk=0.014, paper_gE_rho05_chr=0.058,
    )


if __name__ == "__main__":
    v = verify_solver()
    print(json.dumps(v, indent=2))
    gd = ITERGeometryAndData()
    res = solve_coupled(gd, SolverParams(prescribed_Omega="qlk", relax=0.10, max_iter=400), cal_gE=v["cal_gE_to_2511"])
    print(f"Baseline QLK coupled: conv={res['converged']} it={res['iters']} res={res['final_resid']:.2e} "
          f"Ti0={res['Ti0']:.2f} Te0={res['Te0']:.2f} ne0={res['ne0_e20']:.2f}e20 "
          f"P_fus={res['P_fus_MW']:.1f} MW P_aux={res['P_aux_MW']:.1f} MW P_rad={res['P_rad_MW']:.1f} MW "
          f"P_sep={res['P_sep_MW']:.1f} MW (flux={res['P_sep_flux_MW']:.1f}, err={res['energy_cons_rel']:.2e}) Q={res['Q_fus']:.2f}")
    res_sc = solve_coupled(gd, SolverParams(prescribed_Omega="", relax=0.10, max_iter=400), cal_gE=v["cal_gE_to_2511"])
    print(f"Self-consistent check: conv={res_sc['converged']} it={res_sc['iters']} res={res_sc['final_resid']:.2e} "
          f"Om0={res_sc['Omega0_krad']:.2f} krad/s T85={res_sc['torque_rho085_calc_Nm']:.4f}/{res_sc['torque_rho085_enc_Nm']:.4f} Nm "
          f"(rel={res_sc['torque_rho085_rel']:.2e}) Tedge_rel={res_sc['torque_edge_rel']:.2e}")
