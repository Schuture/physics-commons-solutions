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


def solve_momentum_integrating_factor(rho, Vp, S_area, m_i, n_i, R2_avg, grad2, grad1,
                                      chi_phi, V_c, Pi_res, tau_nbi, Omega_ped):
    """
    Exact integrating-factor solution of the 1st-order toroidal momentum balance:
      -m_i n_i <R^2> [chi_phi <grad^2> dOmega/drho - V_c <grad> Omega] + Pi_res = T_enc / S_area
    where T_enc(rho) = int_0^rho tau_nbi V' drho'.
    Used both for exact analytical verification and cross-checking the FVM solver.
    """
    # Include boundary point rho_ped so Omega(rho_ped) = Omega_ped exactly
    rg = np.append(rho, RHO_PED)
    # T_enc on cell-centered rho by cumulative trapezoid from 0
    dr = rho[1] - rho[0]
    T_enc = np.cumsum(tau_nbi * Vp) * dr - 0.5 * tau_nbi * Vp * dr
    D = np.maximum(m_i * n_i * R2_avg * chi_phi * grad2, 1e-30)
    # Rewrite: dOmega/drho - p(rho) Omega = q(rho)
    #   p(rho) = (V_c <grad>) / (chi_phi <grad^2>)   [negative for inward pinch!]
    #   q(rho) = (Pi_res - T_enc / S_area) / D
    p_fun = (m_i * n_i * R2_avg * V_c * grad1) / D
    q_fun = (Pi_res - T_enc / np.maximum(S_area, 1e-30)) / D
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
        # <|\nabla rho|> ~ (1/a_max) * (1 + kappa^-2)/(2) * ... with sqrt((1+kap^2)/2)/kap
        grad1 = (1.0 / self.a_max) * np.sqrt(0.5 * (1.0 + kap**-2))
        grad2 = (1.0 / self.a_max**2) * 0.5 * (1.0 + kap**-2)
        R2_avg = R0**2 * (1.0 + 1.5 * eps**2)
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
    gamma_lin_csa: float = 0.17  # Dominant mode growth rate in c_s/a (2511.03336 Sec. 8: 0.17 EM, 0.28 ES, ~0.045 low-ky)
    quench_power: float = 1.0    # Quench exponent in (softplus(gamma - alpha_E*gamma_E)/gamma)^p
    quench_floor: float = 0.20   # Residual neoclassical/high-k floor fraction
    w_quench: float = 0.15       # Softplus width relative to gamma_lin
    # Optional prescribed rotation override (for exact 2511.03336 & 2512.23682 comparisons)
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


def residual_stress_profile(g, tau_res_Nm, shape="mid_core"):
    """
    Construct radial residual-stress angular momentum flux Pi_res(rho) [N/m] from an
    equivalent intrinsic torque tau_res_Nm [N m] (sign: tau_res > 0 is co-current,
    meaning INWARD residual momentum flux Pi_res < 0!).
      - 'mid_core': peaked in mid-core gradient zone rho in [0.25, 0.75] (like AUG #29216 Fig. 10)
      - 'profile_shear': proportional to curvature of thermal pressure / gradient (R/L_Te - R/L_ne)
      - 'uniform': radially uniform torque density
    """
    if abs(tau_res_Nm) == 0.0:
        return np.zeros(g["N"])
    rho, Vp, dr, S_area = g["rho"], g["Vp"], g["dr"], g["S_area"]
    if shape == "mid_core":
        w = np.exp(-((rho - 0.45) / 0.22) ** 2) * (rho / 0.45) ** 1.0
    elif shape == "outer_core":
        w = np.exp(-((rho - 0.65) / 0.18) ** 2)
    else:
        w = np.ones_like(rho)
    w_norm = w / max(float(np.sum(w * Vp) * dr), 1e-30)
    tau_r = tau_res_Nm * w_norm  # W-like torque density [N m / m^3]
    # Integrating (1/V') d/drho (S Pi_res) = -tau_r gives S Pi_res = -int_0^rho tau_r V' drho
    T_res_enc = np.cumsum(tau_r * Vp) * dr - 0.5 * tau_r * Vp * dr
    return -T_res_enc / np.maximum(S_area, 1e-30)


def eval_chi_and_D(g, Ti, Te, ne, Omega, params: SolverParams, cal_gE=2.15):
    """Smooth stiff critical-gradient diffusivities + smooth ExB shear quench."""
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
    gE_csa = compute_gamma_E_csa(rho, Omega, q, Te, a_max, R0, cal_factor=cal_gE)
    g_lin = params.gamma_lin_csa
    g_eff_ratio = softplus(g_lin - params.alpha_E * gE_csa, params.w_quench * g_lin) / g_lin
    F_E = params.quench_floor + (1.0 - params.quench_floor) * (np.minimum(g_eff_ratio, 1.5) ** params.quench_power)
    # Normalize so F_E <= 1 at gE=0 (softplus(g, w*g)/g = 1 + w*log(1+exp(-1/w)) ~ 1.00019)
    F_E0 = params.quench_floor + (1.0 - params.quench_floor) * ((softplus(g_lin, params.w_quench * g_lin) / g_lin) ** params.quench_power)
    F_E = F_E / F_E0

    # Neoclassical floor (small ion thermal ~0.04-0.12 m^2/s)
    chi_neo = 0.08 * (Te / 10.0) ** (-0.5) * (q / 1.5) ** 2
    chi_i = chi_neo + F_E * chi_gb * (params.chi_i0 + params.chi_is * softplus(RLTi - params.kappa_ci, params.w_stiff))
    chi_e = 0.02 + F_E * chi_gb * (params.chi_e0 + params.chi_es * softplus(RLTe - params.kappa_ce, params.w_stiff))
    # Cap only far outside physical range for numerical hygiene
    chi_i = np.clip(chi_i, 0.03, 50.0)
    chi_e = np.clip(chi_e, 0.02, 50.0)
    D_n = np.clip(params.D_fac * 0.5 * (chi_i + chi_e), 0.02, 20.0)
    V_n = -params.C_n * D_n / R0
    return chi_i, chi_e, D_n, V_n, F_E, gE_csa, RLTi, RLTe, RLne


def get_prescribed_omega(g, mode: str, pub):
    """Exact prescribed profiles from 2511.03336 and 2512.23682."""
    rho = g["rho"]
    if mode == "qlk":
        return g["Om_qlk_ref"].copy()
    if mode == "chrystal":
        return g["Om_chr_ref"].copy()
    if mode == "zero":
        return np.zeros_like(rho)
    if mode.startswith("mult_"):
        amp = float(mode.split("_")[1]) / 20.0
        r20 = pub["arXiv_2512_23682"]["rotation_profiles_krad_s"]["20_krad"]
        return amp * np.interp(rho, r20["rho"], np.array(r20["val"]) * 1e3)
    if mode.startswith("rigid_"):
        amp = float(mode.split("_")[1]) * 1e3
        return g["Om_qlk_ref"].copy() + amp
    raise ValueError(f"Unknown prescribed_Omega={mode}")


def solve_coupled(geom_data: ITERGeometryAndData, params: SolverParams, cal_gE=2.15):
    """Solve coupled 1D (T_i, T_e, n_e, Omega_phi) steady state to residual < params.tol."""
    g = geom_data.eval_grid(params.N_rho)
    rho, Vp, dr, grad1, grad2, S_area, R2_avg, R0 = (
        g["rho"], g["Vp"], g["dr"], g["grad1"], g["grad2"], g["S_area"], g["R2_avg"], g["R0"]
    )
    # Initial guess: smooth baseline QLK profiles
    Ti = g["Ti_qlk"].copy()
    Te = g["Te_qlk"].copy()
    ne = g["ne_qlk"].copy()
    if params.prescribed_Omega:
        Omega = get_prescribed_omega(g, params.prescribed_Omega, geom_data.pub)
    else:
        Omega = np.full_like(rho, params.Omega_ped_krad * 1e3)

    tau_nbi = params.T_nbi_Nm * g["tau_unit"]
    Pi_res = residual_stress_profile(g, params.tau_res_Nm, params.res_shape)

    resid_hist = []
    converged = False
    for it in range(params.max_iter):
        chi_i, chi_e, D_n, V_n, F_E, gE_csa, RLTi, RLTe, RLne = eval_chi_and_D(g, Ti, Te, ne, Omega, params, cal_gE=cal_gE)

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

        # Toroidal angular momentum solve (exact integrating factor!)
        if params.prescribed_Omega:
            Om_new = Omega
        else:
            chi_phi = np.maximum(params.Pr * chi_i, 0.005)
            V_c = -params.C_pinch * chi_phi / R0
            Om_new = solve_momentum_integrating_factor(
                rho, Vp, S_area, M_DT, ni_use, R2_avg, grad2, grad1,
                chi_phi, V_c, Pi_res, tau_nbi, params.Omega_ped_krad * 1e3
            )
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
    chi_i, chi_e, D_n, V_n, F_E, gE_csa, RLTi, RLTe, RLne = eval_chi_and_D(g, Ti, Te, ne, Omega, params, cal_gE=cal_gE)
    ni = g["f_DT"] * ne
    s_alpha = 0.25 * (ni**2) * bosch_hale_dt(Ti)
    p_alpha = s_alpha * E_ALPHA
    P_alpha_MW = float(np.sum(p_alpha * Vp) * dr / 1e6)
    P_fus_MW = P_alpha_MW * (E_FUS / E_ALPHA)
    P_aux_MW = float(np.sum((g["Se_aux"] + g["Si_nbi"]) * Vp) * dr / 1e6)
    P_rad_MW = float(np.sum(radiation_loss(Te, ne, g["Zeff"]) * Vp) * dr / 1e6)
    P_sep_MW = P_aux_MW + P_alpha_MW - P_rad_MW
    Q_fus = P_fus_MW / max(P_aux_MW, 1e-9)

    # Check global momentum conservation residual from actual Om derivative
    chi_phi = np.maximum(params.Pr * chi_i, 0.005)
    V_c = -params.C_pinch * chi_phi / R0
    dOm_drho = np.gradient(Omega, rho)
    Pi_diff = -M_DT * ni * R2_avg * chi_phi * grad2 * dOm_drho
    Pi_conv = M_DT * ni * R2_avg * V_c * grad1 * Omega
    Pi_tot = Pi_diff + Pi_conv + Pi_res
    T_boundary_calc = float(S_area[-1] * Pi_tot[-1])
    T_target = float(params.T_nbi_Nm)
    # Also compute exact boundary flux of heat using last cell half-step
    q_i_edge = -ni[-1] * chi_i[-1] * grad2[-1] * KEV * (g["Ti_ped"] - Ti[-1]) / (0.5 * dr)
    q_e_edge = -ne[-1] * chi_e[-1] * grad2[-1] * KEV * (g["Te_ped"] - Te[-1]) / (0.5 * dr)
    P_sep_flux_MW = float((Vp[-1] * (q_i_edge + q_e_edge)) / 1e6)

    # Confinement times W_th/P_loss and L_phi/T_nbi
    W_th_J = float(np.sum(1.5 * (ne * Te + ni * Ti) * KEV * Vp) * dr)
    L_phi_Nms = float(np.sum(M_DT * ni * R2_avg * Omega * Vp) * dr)
    tau_E_s = W_th_J / max(P_sep_MW * 1e6, 1.0)
    tau_phi_s = L_phi_Nms / max(params.T_nbi_Nm, 1e-6) if not params.prescribed_Omega else float("nan")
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
        P_alpha_MW=P_alpha_MW, P_fus_MW=P_fus_MW, P_aux_MW=P_aux_MW,
        P_rad_MW=P_rad_MW, P_sep_MW=P_sep_MW, P_sep_flux_MW=P_sep_flux_MW,
        Q_fus=Q_fus,
        W_th_MJ=W_th_J / 1e6, L_phi_Nms=L_phi_Nms, tau_E_s=tau_E_s, tau_phi_s=tau_phi_s,
        Ti0=float(Ti[0]), Te0=float(Te[0]), ne0_e20=float(ne[0] / 1e20),
        Omega0_krad=float(Omega[0] / 1e3),
        Omega_rho05_krad=float(np.interp(0.5, rho, Omega) / 1e3),
        vtor0_km_s=float(Omega[0] * R0[0] / 1e3),
        gE_rho05=float(np.interp(0.5, rho, gE_csa)),
        dOm_drho_max_krad=float(np.max(np.abs(dOm_drho)) / 1e3),
        max_dOm_drho_pos_krad=float(np.max(dOm_drho[m_hol]) / 1e3),
        hollow_frac=float(np.mean(dOm_drho[m_hol] > 0.0)),
        is_hollow=is_hollow,
        energy_cons_rel=float(abs(P_sep_flux_MW - P_sep_MW) / max(abs(P_sep_MW), 1e-6)),
        torque_edge_Nm=T_boundary_calc,
        torque_target_Nm=T_target,
    )


def verify_solver():
    """Analytical MMS/exact ODE verification of momentum & FVM solvers + 2511.03336 ExB shear check."""
    # 1. Exact closed-form constant-coefficient inward-pinch advection-diffusion ODE:
    #    -d/dr [A0 dy/dr + B0 y] = S0  with J(0)=0, y(L)=yb (B0 = +c*A0 > 0 => inward pinch V_c = -B0!)
    #    Integrating once: -(y' + c y) = s*r  (s = S0/A0), y(L) = yb
    #    Exact: y(r) = yb*exp(c*(L-r)) + (s/c^2)*[(c*L - 1)*exp(c*(L-r)) - (c*r - 1)]
    errs_fvm, errs_if = [], []
    A0, B0, S0, L, yb = 1.0, 2.0, 3.0, RHO_PED, 5.0
    c = B0 / A0; s = S0 / A0
    for N in [32, 64, 128, 256]:
        dr = L / N
        rho = (np.arange(N) + 0.5) * dr
        Vp = np.ones(N)
        y_ex = yb * np.exp(c * (L - rho)) + (s / c**2) * ((c * L - 1.0) * np.exp(c * (L - rho)) - (c * rho - 1.0))
        y_fvm = solve_fvm_conservative_1d(rho, Vp, np.full(N, A0), np.full(N, B0), np.full(N, S0), yb)
        y_if = solve_momentum_integrating_factor(
            rho, Vp, np.ones(N), 1.0, np.ones(N), np.ones(N), np.ones(N), np.ones(N),
            np.full(N, A0), np.full(N, -B0), np.zeros(N), np.full(N, S0), yb
        )
        errs_fvm.append(float(np.linalg.norm(y_fvm - y_ex) / np.linalg.norm(y_ex)))
        errs_if.append(float(np.linalg.norm(y_if - y_ex) / np.linalg.norm(y_ex)))
    ord_fvm = [float(np.log2(errs_fvm[i] / errs_fvm[i+1])) for i in range(len(errs_fvm)-1)]
    ord_if = [float(np.log2(errs_if[i] / errs_if[i+1])) for i in range(len(errs_if)-1)]

    # 2. Check NBI torque kinematics & ExB shear against 2511.03336 Sec. 8
    T_gross = nbi_torque_kinematic_Nm(33.0, 1.0, 5.3)
    T_abs = nbi_torque_kinematic_Nm(30.6, 1.0, 5.3)
    gd = ITERGeometryAndData()
    g = gd.eval_grid(128)
    gE_q_raw = float(np.interp(0.5, g["rho"], compute_gamma_E_csa(g["rho"], g["Om_qlk_ref"], g["q_full"], g["Te_qlk"], g["a_max"], g["R0"], 1.0)))
    gE_c_raw = float(np.interp(0.5, g["rho"], compute_gamma_E_csa(g["rho"], g["Om_chr_ref"], g["q_full"], g["Te_qlk"], g["a_max"], g["R0"], 1.0)))
    cal_gE = 0.058 / gE_c_raw  # calibrate to Chrystal 0.058 c_s/a at rho=0.5 (check QLK against 0.014!)
    return dict(
        fvm_rel_err=errs_fvm, fvm_orders=ord_fvm,
        if_rel_err=errs_if, if_orders=ord_if,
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
    res = solve_coupled(gd, SolverParams(prescribed_Omega="qlk"), cal_gE=v["cal_gE_to_2511"])
    print(f"Baseline QLK coupled: conv={res['converged']} it={res['iters']} res={res['final_resid']:.2e} "
          f"Ti0={res['Ti0']:.2f} Te0={res['Te0']:.2f} ne0={res['ne0_e20']:.2f}e20 "
          f"P_fus={res['P_fus_MW']:.1f} MW P_aux={res['P_aux_MW']:.1f} MW P_rad={res['P_rad_MW']:.1f} MW "
          f"P_sep={res['P_sep_MW']:.1f} MW (flux={res['P_sep_flux_MW']:.1f}, err={res['energy_cons_rel']:.2e}) Q={res['Q_fus']:.2f}")
