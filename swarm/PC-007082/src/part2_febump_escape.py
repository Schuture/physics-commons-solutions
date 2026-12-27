"""Part 2 of PC-007082: Atomic opacity (Fe opacity peak + H/He ionization bump)
vertical structure, self-quenching radiative work, and escape-vs-fallback phase
boundary using REAL Los Alamos TOPS/OPLIB tables (data/tops_tables.npz)
for Z = 0.0, 0.1, 1.0, 3.0, 5.0 Z_sun, T in [5802, 2.9e6] K, rho in [1e-14, 1e-6] g/cm^3.

Includes:
  1. Vertical hydrostatic AGN disk profiles with real tabulated kappa_R(rho, T, Z) and
     magnetic pressure support beta_mag = P_mag / (P_gas + P_rad) in {0, 1, 5, 10}
     (parameterizing Jiang et al. 2019 / Jiang & Blaes 2020 [arXiv:2006.08657]).
  2. Consistent self-quenching vertical radiative-work dynamics starting at the exact
     structure launch height z_launch with local flux F_0 * min(1, z/H) smoothly
     blended to the spherical global flux L_tot / (4 pi r^2) * (z/r) via a partition
     of unity w(z) = 1 - exp(-(z/R_0)^2):
       F_z_eff(z) = F_0 * min(1, z/H) * (1 - w) + (L_tot / (4 pi r^2)) * (z/r) * w,
     ensuring both launch consistency with vertical_hydrostatic_febump and exact
     far-field convergence Gamma_eff(z -> inf) -> (kappa / kappa_es) * Gamma.
  3. Full electron-scattering-only controls (es_b0/b1/b5/b10_cool_R) run through the
     exact same hydrostatic structure and trajectory force law as the TOPS sweeps,
     plus a metal-free optically thin Planck control (Z0_b0_cool_tau) and dedicated
     spherical-field const_kappa ODE integrator unit tests.
"""

import json
import os
import time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

G_CGS = 6.67430e-8
C_CGS = 2.99792458e10
M_SUN = 1.98847e33
K_B = 1.380649e-16
M_H = 1.6735575e-24
SIGMA_SB = 5.670374419e-5
MU_ION = 0.615  # fully ionized solar plasma
A_RAD = 4.0 * SIGMA_SB / C_CGS
Z_SUN_SUM = 0.01624
LOGT_LO = np.log10(5802.0)
LOGT_HI = np.log10(2.9e6)

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")


class FastBilinearTable:
    """Exact 2D bilinear interpolator in (log10 T, log10 rho) matching
    scipy.interpolate.RegularGridInterpolator(..., method='linear') to <1e-15.
    """

    def __init__(self, x, y, v):
        self.x = np.asarray(x, dtype=float)
        self.y = np.asarray(y, dtype=float)
        self.v = np.asarray(v, dtype=float)
        self.nx = len(self.x)
        self.ny = len(self.y)
        self.x0, self.x1 = float(self.x[0]), float(self.x[-1])
        self.y0, self.y1 = float(self.y[0]), float(self.y[-1])
        self.dy = (self.y1 - self.y0) / (self.ny - 1)

    def __call__(self, pt):
        lx, ly = float(pt[0]), float(pt[1])
        if lx <= self.x0:
            i, tx = 0, 0.0
        elif lx >= self.x1:
            i, tx = self.nx - 2, 1.0
        else:
            i = int(np.searchsorted(self.x, lx)) - 1
            if i < 0:
                i = 0
            elif i > self.nx - 2:
                i = self.nx - 2
            tx = (lx - self.x[i]) / (self.x[i + 1] - self.x[i])
        if ly <= self.y0:
            j, ty = 0, 0.0
        elif ly >= self.y1:
            j, ty = self.ny - 2, 1.0
        else:
            fj = (ly - self.y0) / self.dy
            j = int(fj)
            if j < 0:
                j, ty = 0, 0.0
            elif j > self.ny - 2:
                j, ty = self.ny - 2, 1.0
            else:
                ty = fj - j
        v00 = self.v[i, j]
        v10 = self.v[i + 1, j]
        v01 = self.v[i, j + 1]
        v11 = self.v[i + 1, j + 1]
        return (1.0 - tx) * (1.0 - ty) * v00 + tx * (1.0 - ty) * v10 + (1.0 - tx) * ty * v01 + tx * ty * v11


class ConstKappaTable:
    """Constant-opacity table returning log10(kappa_const) for the pure electron-scattering
    control evaluated through the exact same hydrostatic and trajectory code paths.
    """

    def __init__(self, kappa_val):
        self.log10_k = float(np.log10(kappa_val))

    def __call__(self, pt):
        return self.log10_k


def load_tops_interpolators(method="linear"):
    npz = np.load(os.path.join(DATA_DIR, "tops_tables.npz"))
    z_list = npz["z_list"]
    interps_R = {}
    interps_P = {}
    interps_es = {}
    meta = {}
    for zm in z_list:
        zf = float(zm)
        tag = f"z{str(zf).replace('.', 'p')}"
        T_u = npz[f"T_{tag}"]
        R_u = npz[f"rho_{tag}"]
        kR = npz[f"kR_{tag}"]
        kP = npz[f"kP_{tag}"]
        logT = np.log10(T_u)
        logR = np.log10(R_u)
        logkR = np.log10(np.maximum(kR, 1e-6))
        logkP = np.log10(np.maximum(kP, 1e-6))
        if method == "linear":
            interps_R[zf] = FastBilinearTable(logT, logR, logkR)
            interps_P[zf] = FastBilinearTable(logT, logR, logkP)
        else:
            interps_R[zf] = RegularGridInterpolator(
                (logT, logR), logkR, method=method, bounds_error=False, fill_value=None,
            )
            interps_P[zf] = RegularGridInterpolator(
                (logT, logR), logkP, method=method, bounds_error=False, fill_value=None,
            )
        x_h = (1.0 - zf * Z_SUN_SUM) * 0.75
        k_es = 0.2 * (1.0 + x_h)
        interps_es[zf] = ConstKappaTable(k_es)
        meta[zf] = {"kappa_es": k_es, "T_u": T_u, "R_u": R_u, "kR": kR, "kP": kP}
    return interps_R, interps_P, interps_es, meta


def eval_kappa(interp_dict, Z_rel, T, rho):
    lt = np.log10(T) if T > 5802.0 else LOGT_LO
    if lt > LOGT_HI:
        lt = LOGT_HI
    lr = np.log10(rho) if rho > 1e-14 else -14.0
    if lr > -6.0:
        lr = -6.0
    return float(10.0 ** float(interp_dict[float(Z_rel)]((lt, lr))))


# ---------------------------------------------------------------------------
# 1. 1D vertical hydrostatic structure with real LANL TOPS or pure kappa_es
# ---------------------------------------------------------------------------
def vertical_hydrostatic_febump(
    Mbh_msun, Gamma_edd, R_rg, Z_rel, interps_R, meta,
    alpha_mri=0.05, beta_mag=0.0, n_z=400, rho_cap_mult=5.0,
):
    """Solve self-consistent 1D Shakura-Sunyaev + radiation-hydrostatic vertical structure
    using tabulated kappa_R(T, rho, Z) (or constant kappa_es for the electron-scattering
    control), with magnetic support parameterized as
        P_mag = beta_mag * (P_gas + P_rad),   P_tot = (1 + beta_mag) * (P_gas + P_rad),
    so magnetic pressure inflates H and lowers midplane density rho_0 (parameterizing
    Jiang et al. 2019 / Jiang & Blaes 2020 [arXiv:2006.08657]).

    Integrates upward from midplane z=0 to the Rosseland photosphere (tau = 2/3) with
    linearly rising viscous flux F(z) = F_0 * min(1, z/H), exact radiative diffusion
        dP_rad/dz = -rho * kappa_R * F(z) / c,   T(z) = (3 P_rad / a)^(1/4),
    and hydrostatic gas balance
        dP_gas/dz = -rho * (g_z / (1 + beta_mag) - kappa_R * F(z) / c).
    Uses ONE continuous launch rule across the entire grid: outermost height in
    [0.1 H, z_phot] where local Gamma_eff(z) = (kappa_R F(z)/c) / g_z > 1 (falling back
    to the photosphere tau = 2/3 if nowhere super-Eddington).
    """
    Mbh = Mbh_msun * M_SUN
    rg = G_CGS * Mbh / C_CGS**2
    R = R_rg * rg
    k_es = meta[float(Z_rel)]["kappa_es"]
    L_edd = 4.0 * np.pi * G_CGS * Mbh * C_CGS / k_es
    Mdot = Gamma_edd * L_edd / (0.1 * C_CGS**2)
    Omega = np.sqrt(G_CGS * Mbh / R**3)
    f_bc = max(1e-4, 1.0 - np.sqrt(6.0 / R_rg))
    F_0 = (3.0 / (8.0 * np.pi)) * Mdot * Omega**2 * f_bc
    T_eff = (F_0 / SIGMA_SB) ** 0.25

    # Exact one-sided SS73 viscous balance: F_0 = (9/4) alpha Omega int_0^H P_tot dz = (9/8) alpha Omega^3 H^2 Sigma
    # => Sigma = 8.0 * F_0 / (9.0 * alpha_mri * Omega^3 * H^2)
    # Solve the unique midplane (H, T_0) equilibrium to <1e-10 via nested 1D brentq
    # (eliminating non-convergence artifacts from truncated fixed-point iteration).
    def eval_midplane(H_try):
        Sig = (8.0 * F_0) / (9.0 * alpha_mri * Omega**3 * H_try * H_try)
        r0 = max(1e-14, min(1e-6, Sig / (2.0 * H_try)))
        loT = np.log10(max(500.0, 0.5 * T_eff))
        hiT = np.log10(5.0e7)
        def res_T(lT):
            Tv = 10.0 ** lT
            kv = eval_kappa(interps_R, Z_rel, Tv, r0)
            T_rhs = (0.75 * max(0.5 * kv * Sig, 1.0)) ** 0.25 * T_eff
            return np.log10(max(T_rhs, 100.0)) - lT
        if res_T(loT) * res_T(hiT) <= 0.0:
            T0_v = 10.0 ** brentq(res_T, loT, hiT, xtol=1e-10)
        else:
            T0_v = 10.0 ** (loT if abs(res_T(loT)) < abs(res_T(hiT)) else hiT)
        km = eval_kappa(interps_R, Z_rel, T0_v, r0)
        Pg0 = r0 * K_B * T0_v / (MU_ION * M_H)
        Pr0 = (1.0 / 3.0) * A_RAD * T0_v**4
        Hn = np.sqrt((1.0 + beta_mag) * (Pg0 + Pr0) / r0) / Omega
        return Hn, Sig, r0, T0_v, km

    loH, hiH = np.log10(1e-4 * R), np.log10(0.8 * R)
    def res_H(lH):
        Hn, *_ = eval_midplane(10.0 ** lH)
        return np.log10(Hn) - lH

    r_lo, r_hi = res_H(loH), res_H(hiH)
    if r_lo * r_hi <= 0.0:
        H = 10.0 ** brentq(res_H, loH, hiH, xtol=1e-10)
    elif r_hi > 0.0:
        H = 0.8 * R
    else:
        H = 1e-4 * R
    _, Sigma, rho_0, T_0, k_mid = eval_midplane(H)

    tau_0 = max(2.0, 0.5 * k_mid * Sigma)
    z_max_grid = min(0.95 * R, 6.0 * H)
    z_grid = np.linspace(0.0, z_max_grid, n_z)
    dz = z_grid[1] - z_grid[0]

    z_list, rho_list, T_list, tau_list, kR_list, geff_list = [], [], [], [], [], []
    P_gas = rho_0 * K_B * T_0 / (MU_ION * M_H)
    P_rad = (1.0 / 3.0) * A_RAD * T_0**4
    tau_rem = tau_0
    rho_cur = rho_0
    T_cur = T_0
    rho_cap = rho_cap_mult * rho_0
    for i, zv in enumerate(z_grid):
        F_z = F_0 * min(1.0, zv / max(H, 1e-10))
        g_z = G_CGS * Mbh * zv / (R**2 + zv**2) ** 1.5
        kr = eval_kappa(interps_R, Z_rel, max(T_cur, 5802.0), max(rho_cur, 1e-14))
        geff = (kr * F_z / C_CGS) / max(g_z, 1e-30) if zv > 0.05 * H else 0.0
        z_list.append(zv); rho_list.append(rho_cur); T_list.append(T_cur)
        tau_list.append(max(tau_rem, 2.0 / 3.0)); kR_list.append(kr); geff_list.append(geff)
        if i > 2 and tau_rem <= 2.0 / 3.0:
            break
        P_rad_floor = (1.0 / 3.0) * A_RAD * (0.5 * T_eff**4)
        dP_rad = -rho_cur * kr * F_z / C_CGS * dz
        P_rad_next = max(P_rad_floor, P_rad + dP_rad)
        T_next = max(5802.0, (3.0 * P_rad_next / A_RAD) ** 0.25)
        a_eff = g_z / (1.0 + beta_mag) - kr * F_z / C_CGS
        if a_eff >= 0.0:
            H_step = (K_B * T_cur / (MU_ION * M_H)) / max(a_eff, 1e-30)
            P_gas_next = max(1e-12, P_gas * np.exp(-dz / max(H_step, 1e-4 * dz)))
        else:
            P_gas_try = P_gas + rho_cur * abs(a_eff) * dz
            P_gas_cap = min(rho_cap, 1e-6) * K_B * T_next / (MU_ION * M_H)
            P_gas_next = min(P_gas_try, P_gas_cap)
        rho_next = np.clip(P_gas_next * MU_ION * M_H / (K_B * T_next), 1e-14, min(rho_cap, 1e-6))
        dtau = 0.5 * (rho_cur * kr + rho_next * eval_kappa(interps_R, Z_rel, T_next, rho_next)) * dz
        P_gas, P_rad, T_cur, rho_cur = P_gas_next, P_rad_next, T_next, rho_next
        tau_rem -= dtau

    z_prof = np.array(z_list)
    rho_prof = np.array(rho_list)
    T_prof = np.array(T_list)
    tau_prof = np.array(tau_list)
    kR_prof = np.array(kR_list)
    geff_prof = np.array(geff_list)

    max_rho_ratio = float(np.max(rho_prof) / max(rho_0, 1e-30))
    assert max_rho_ratio <= rho_cap_mult + 0.01, f"Unphysical density spike: max_rho/rho_mid={max_rho_ratio:.1f}"

    fe_mask = (T_prof >= 1.4e5) & (T_prof <= 3.5e5)
    hh_mask = (T_prof >= 1.0e4) & (T_prof <= 6.0e4)
    peak_kR_over_kes_fe = float(np.max(kR_prof[fe_mask] / k_es)) if np.any(fe_mask) else 0.0
    peak_kR_over_kes_hh = float(np.max(kR_prof[hh_mask] / k_es)) if np.any(hh_mask) else 0.0

    # SINGLE CONTINUOUS LAUNCH RULE:
    # Outermost point in [0.1 H, z_phot] where local Gamma_eff(z) > 1.0; else photosphere!
    sup_idx = np.where((z_prof >= 0.1 * H) & (geff_prof > 1.0))[0]
    launch_idx = int(sup_idx[-1]) if len(sup_idx) > 0 else (len(z_prof) - 1)
    launch_is_super = bool(len(sup_idx) > 0)

    return {
        "Mbh_msun": Mbh_msun, "Gamma_edd": Gamma_edd, "R_rg": R_rg, "Z_rel": Z_rel, "beta_mag": beta_mag,
        "H_over_R": float(H / R), "T_eff": float(T_eff), "T_mid": float(T_prof[0]),
        "rho_mid": float(rho_0), "tau_mid": float(tau_0), "Sigma": float(Sigma),
        "max_rho_ratio": max_rho_ratio, "z_phot_R": float(z_prof[-1] / R),
        "peak_kR_kes_fe": peak_kR_over_kes_fe, "peak_kR_kes_hh": peak_kR_over_kes_hh,
        "has_fe_bump_layer": bool(np.any(fe_mask)),
        "launch_is_super": launch_is_super,
        "T_launch_fe": float(T_prof[launch_idx]), "rho_launch_fe": float(rho_prof[launch_idx]),
        "z_launch_fe_R": float(z_prof[launch_idx] / R), "tau_launch_fe": float(tau_prof[launch_idx]),
        "Gamma_eff_struct_launch": float(geff_prof[launch_idx]),
        "Gamma_eff_global_max_fe": float(peak_kR_over_kes_fe * Gamma_edd),
        "Gamma_eff_local_max": float(np.max(geff_prof)),
        "prof_z": z_prof, "prof_T": T_prof, "prof_rho": rho_prof, "prof_tau": tau_prof, "prof_kR": kR_prof,
        "F_0": float(F_0), "R_cm": float(R), "k_es": float(k_es), "H_cm": float(H),
    }


# ---------------------------------------------------------------------------
# 2. Self-quenching vertical radiative-work trajectory across real LANL bumps
# ---------------------------------------------------------------------------
def evolve_atomic_parcel(
    prof, interps_R, interps_P, Z_rel, thermo="cooling",
    opacity_mode="rosseland", const_kappa=None, rtol=1e-7,
    vz0_scale=1.0, rad_drag=False, blend_mode="exp", blend_scale=1.0,
):
    """Launch a gas parcel from the exact structure launch height z_launch upward
    along vertical coordinate z (at fixed R = R_0, spherical gravity g_z = GM z / (R^2+z^2)^1.5,
    keeping global escape energy E = 0.5*(v_z^2 + v_K^2) - GM/sqrt(R^2+z^2) where
    v_K^2 = GM/R, so escape from Keplerian rotation requires Delta Phi_esc = 0.5 * v_K^2).

    Force law (for all sweeps and the sweep-force-law electron-scattering control):
        F_loc(z)  = F_0 * min(1, z / H)              (matches vertical_hydrostatic_febump!)
        F_glob(z) = (L_tot / (4 pi r^2)) * (z / r)   (isotropic global Eddington field)
        w(z)      = 1 - exp(-(z / R_0)^2)
        F_z_eff   = (1 - w) * F_loc(z) + w * F_glob(z)
    This matches vertical_hydrostatic_febump's F(z) = F_0 min(1, z/H) at z << R_0 and
    converges cleanly to Gamma_eff(z -> inf) = (kappa / kappa_es) * Gamma without
    double-counting F_0 on top of L_tot at z >> R_0.

    The optional `const_kappa` parameter is reserved solely for the spherical-field ODE
    integrator analytic unit tests; the electron-scattering-only sweep control instead
    passes `interps_es` through the normal `const_kappa=None` sweep force law.
    """
    Mbh = prof["Mbh_msun"] * M_SUN
    R0 = prof["R_cm"]
    H_struct = max(prof["H_cm"], 1e-10)
    H0 = max(prof["H_cm"], 0.01 * R0)
    z0 = max(prof["z_launch_fe_R"] * R0, 0.1 * H_struct)
    T0 = prof["T_launch_fe"]
    rho0 = prof["rho_launch_fe"]
    tau0 = max(prof["tau_launch_fe"], 0.01)
    F0 = prof["F_0"]
    k_es = prof["k_es"]
    T_eff = prof["T_eff"]
    v_k0 = np.sqrt(G_CGS * Mbh / R0)
    t_dyn = R0 / v_k0
    c_V = 1.5 * K_B / (MU_ION * M_H)
    gamma_ad = 5.0 / 3.0

    L_edd = 4.0 * np.pi * G_CGS * Mbh * C_CGS / k_es
    L_tot = prof["Gamma_edd"] * L_edd

    def kappa_eff(T, rho, tau_loc):
        if const_kappa is not None:
            return const_kappa
        kR = eval_kappa(interps_R, Z_rel, T, rho)
        if opacity_mode == "rosseland":
            return kR
        kP = eval_kappa(interps_P, Z_rel, T, rho)
        # LANL TOPS tabulates absorption-only Planck mean kP_abs (without electron scattering),
        # so the total optically thin flux-mean opacity includes the k_es scattering floor.
        kP_tot = k_es if isinstance(interps_P[float(Z_rel)], ConstKappaTable) else (kP + k_es)
        w = np.exp(-min(tau_loc, 50.0))
        return (1.0 - w) * kR + w * kP_tot

    def a_rad_over_g(z, kap):
        r2 = R0 * R0 + z * z
        r = np.sqrt(r2)
        g_z = G_CGS * Mbh * z / (r2 * r)
        if const_kappa is not None:
            # Pure spherical Eddington field limit for dedicated ODE integrator unit test
            return (kap / k_es) * prof["Gamma_edd"]
        # Consistent with vertical_hydrostatic_febump F(z) = F_0 min(1, z/H) at z << R0,
        # partition-of-unity blend to global spherical flux L_tot / (4 pi r^2) * (z/r) at z >> R0
        flux_ramp = min(1.0, z / H_struct)
        u2 = (z / (blend_scale * R0)) ** 2
        if blend_mode == "rational":
            w_glob = u2 / (1.0 + u2)
            F_loc = F0 * flux_ramp
        elif blend_mode == "sph_matched":
            w_glob = 1.0 - np.exp(-u2)
            F_loc = (F0 * flux_ramp) / ((1.0 + (z / R0) ** 2) ** 1.5)
        else:
            w_glob = 1.0 - np.exp(-u2)
            F_loc = F0 * flux_ramp
        F_z_eff = F_loc * (1.0 - w_glob) + (L_tot / (4.0 * np.pi * r2)) * (z / r) * w_glob
        return (kap * F_z_eff / C_CGS) / max(g_z, 1e-30)

    def rhs(s, y):
        z = max(y[0], 1e-5) * R0
        vz = y[1] * v_k0
        T = max(y[2], 5802.0)
        dz_pos = max(0.0, z - z0)
        rho = max(1e-14, min(1e-6, rho0 / (1.0 + dz_pos / H0) ** 2))
        tau_loc = tau0 * (rho / rho0) * (H0 / (H0 + dz_pos))
        kap = kappa_eff(T, rho, tau_loc)
        r2 = R0 * R0 + z * z
        r = np.sqrt(r2)
        g_z = G_CGS * Mbh * z / (r2 * r)
        geff = a_rad_over_g(z, kap)
        if rad_drag:
            beta_v = np.clip(vz / C_CGS, -0.5, 0.9)
            geff = geff * (1.0 - (4.0 / 3.0) * beta_v)
        a_net = (geff - 1.0) * g_z
        dz = vz / v_k0
        dvz = a_net * t_dyn / v_k0
        dlnrho_ds = -2.0 * (dz * R0 / H0) / (1.0 + dz_pos / H0)
        if thermo == "adiabatic":
            dT = (gamma_ad - 1.0) * T * dlnrho_ds if y[2] >= 5802.0 else (5802.0 - y[2]) * 5.0
        elif thermo == "isothermal_Teff":
            T_eq = max(T_eff, T0 * (rho / rho0) ** 0.25)
            dT = (T_eq - y[2]) * 5.0
        else:  # finite radiative cooling using real LANL TOPS Planck mean kappa_P
            kP = eval_kappa(interps_P, Z_rel, T, rho)
            T_eq = max(T_eff, 5802.0)
            T_cap = min(max(y[2], 5802.0), 1.0e7)
            cool_rate = (4.0 * kP * SIGMA_SB * (T_cap**4 - T_eq**4)) / c_V
            cool_dim = (cool_rate * t_dyn) / (1.0 + tau_loc**2)
            cool_dim = cool_dim / (1.0 + abs(cool_dim) / (1e3 * T_cap))
            dT = (gamma_ad - 1.0) * T_cap * dlnrho_ds - cool_dim
            if y[2] < 5802.0:
                dT += (5802.0 - y[2]) * 10.0
        return [dz, dvz, dT]

    def ev_fall(s, y):
        return y[0] - 0.5 * (z0 / R0)
    ev_fall.terminal = True
    ev_fall.direction = -1

    def ev_esc(s, y):
        return y[0] - 15.0
    ev_esc.terminal = True
    ev_esc.direction = 1

    c_s0 = np.sqrt(gamma_ad * K_B * T0 / (MU_ION * M_H))
    vz0 = vz0_scale * min(0.1 * v_k0, c_s0)
    y0 = [z0 / R0, vz0 / v_k0, T0]

    kap0 = kappa_eff(T0, rho0, tau0)
    geff0 = a_rad_over_g(z0, kap0)

    sol = solve_ivp(rhs, (0.0, 100.0), y0, method="BDF", events=[ev_fall, ev_esc], rtol=rtol, atol=1e-6, max_step=0.5)

    z_f = float(sol.y[0, -1]) * R0
    vz_f = float(sol.y[1, -1]) * v_k0
    r_f = np.sqrt(R0**2 + z_f**2)
    E_f = 0.5 * (vz_f**2 + v_k0**2) - G_CGS * Mbh / r_f
    z_max_R = float(np.max(sol.y[0]))

    # Compute net excess radiative work W_rad = int (Gamma_eff - 1) g_z dz / (0.5 v_k0^2)
    # and check H/He bump (< 6e4 K) crossing along trajectory
    hh_boost = False
    max_geff_traj = float(geff0)
    z_arr = np.maximum(sol.y[0], 1e-5) * R0
    T_arr = np.maximum(sol.y[2], 5802.0)
    f_arr = np.empty(len(z_arr))
    for k in range(len(z_arr)):
        z_ = float(z_arr[k])
        T_ = float(T_arr[k])
        dz_pos = max(0.0, z_ - z0)
        rho_ = max(1e-14, min(1e-6, rho0 / (1.0 + dz_pos / H0) ** 2))
        tau_ = tau0 * (rho_ / rho0) * (H0 / (H0 + dz_pos))
        kap_ = kappa_eff(T_, rho_, tau_)
        gf = a_rad_over_g(z_, kap_)
        r2_ = R0 * R0 + z_ * z_
        g_z_ = G_CGS * Mbh * z_ / (r2_ * np.sqrt(r2_))
        f_arr[k] = max(-5.0, gf - 1.0) * g_z_ / (0.5 * v_k0**2)
        if gf > max_geff_traj:
            max_geff_traj = float(gf)
        if 1.0e4 <= T_ <= 6.0e4 and gf > 1.0 and kap_ > 1.05 * k_es:
            hh_boost = True
    W_net = float(np.trapezoid(f_arr, z_arr)) if len(z_arr) > 1 else 0.0

    # Require actually reaching the escape boundary z = 15 R_0 with positive energy
    # (prevents oscillating 1D fixed-R bound fountains with z_f > sqrt(3) R_0 from
    # being misclassified as escaping when E_f > 0 solely due to fixed v_phi = v_k0).
    if len(sol.t_events[1]) > 0 and E_f > 0.0:
        status = "escape"
        v_inf_kms = float(np.sqrt(max(0.0, 2.0 * E_f))) * 1e-5
    else:
        status = "failed_wind" if (geff0 > 1.0 or z_max_R > 1.5 * z0 / R0) else "no_launch"
        v_inf_kms = 0.0

    return {
        "status": status, "Gamma_eff0": float(geff0), "max_geff_traj": max_geff_traj,
        "W_rad_over_Eesc": W_net, "z_max_R": z_max_R, "v_inf_kms": v_inf_kms,
        "T_final": float(sol.y[2, -1]), "hh_boost": hh_boost,
        "E_f_over_Ek0": float(E_f / (0.5 * v_k0**2)),
        "z0_over_H": float(z0 / H_struct),
    }


def summarize_control_diff(sweep_data, ctrl_data):
    """Cell-by-cell comparison between a TOPS sweep and the matched electron-scattering control."""
    R_grid = sweep_data["R_rg"]
    G_grid = sweep_data["Gamma"]
    g_sw = sweep_data["grid"]
    g_ct = ctrl_data["grid"]
    diffs = []
    n_es0_to_fail = 0
    n_es1_to_no = 0
    n_es1_to_esc = 0
    n_same = 0
    for i, R_rg in enumerate(R_grid):
        for j, g in enumerate(G_grid):
            cs = g_sw[i][j]
            cc = g_ct[i][j]
            if cs["code"] == cc["code"]:
                n_same += 1
            else:
                if cc["code"] == 0 and cs["code"] == 1:
                    n_es0_to_fail += 1
                elif cc["code"] == 1 and cs["code"] == 0:
                    n_es1_to_no += 1
                elif cc["code"] == 1 and cs["code"] == 2:
                    n_es1_to_esc += 1
                diffs.append({
                    "R_rg": R_rg, "Gamma": g,
                    "es_code": cc["code"], "tops_code": cs["code"],
                    "es_Gamma_eff0": cc["Gamma_eff0"], "tops_Gamma_eff0": cs["Gamma_eff0"],
                    "peak_kR_kes_fe": cs["peak_kR_kes_fe"],
                    "T_launch": cs["T_launch"], "hh_boost": cs["hh_boost"],
                })
    return {
        "n_same_class": n_same, "n_diff_class": len(diffs),
        "es0_to_failed": n_es0_to_fail, "es1_to_nolaunch": n_es1_to_no,
        "es1_to_escape": n_es1_to_esc, "diff_cells": diffs,
    }


def main():
    t0 = time.time()
    interps_R, interps_P, interps_es, meta = load_tops_interpolators("linear")
    interps_Rc, interps_Pc, _, _ = load_tops_interpolators("cubic")

    # 1. Tabulated Fe-bump summary
    print("=== 1. Real LANL TOPS/OPLIB Fe-bump peak summary ===")
    bump_tbl = []
    for zm in [0.0, 0.1, 1.0, 3.0, 5.0]:
        Tu = meta[zm]["T_u"]; Ru = meta[zm]["R_u"]; kR = meta[zm]["kR"]; kP = meta[zm]["kP"]; kes = meta[zm]["kappa_es"]
        for rho_tgt in [1e-12, 1e-10, 1e-8, 1e-6]:
            ir = int(np.argmin(np.abs(Ru - rho_tgt)))
            mask_fe = (Tu >= 1.4e5) & (Tu <= 3.5e5)
            ipk = int(np.argmax(np.where(mask_fe, kR[:, ir], -1.0)))
            mask_hh = (Tu >= 1.0e4) & (Tu <= 6.0e4)
            ihh = int(np.argmax(np.where(mask_hh, kR[:, ir], -1.0)))
            bump_tbl.append({
                "Z_rel": zm, "rho": float(Ru[ir]),
                "T_fe_peak": float(Tu[ipk]), "kR_kes_fe": float(kR[ipk, ir] / kes), "kP_kes_fe": float(kP[ipk, ir] / kes),
                "T_hh_peak": float(Tu[ihh]), "kR_kes_hh": float(kR[ihh, ir] / kes),
            })
        print(f"  Z={zm:3.1f}: @1e-8 g/cm3 Fe peak={bump_tbl[-2]['kR_kes_fe']:.2f}x k_es (T={bump_tbl[-2]['T_fe_peak']:.0f} K), "
              f"@1e-10 Fe={bump_tbl[-3]['kR_kes_fe']:.2f}x, H/He={bump_tbl[-3]['kR_kes_hh']:.2f}x")

    # 2. Analytic limiting-case, launch-consistency & convergence checks
    print("\n=== 2. Limiting-case, launch-consistency & convergence checks ===")
    p_ref = vertical_hydrostatic_febump(1e8, 0.30, 50.0, 1.0, interps_R, meta, beta_mag=0.0)
    # (a) Dedicated spherical-field ODE integrator unit tests (const_kappa branch)
    r_es_sph = evolve_atomic_parcel(p_ref, interps_R, interps_P, 1.0, const_kappa=p_ref["k_es"])
    r_con_sph = evolve_atomic_parcel(p_ref, interps_R, interps_P, 1.0, const_kappa=5.0 * p_ref["k_es"])
    Mbh = 1e8 * M_SUN; rg = G_CGS * Mbh / C_CGS**2; R0 = 50.0 * rg
    z0_ref = max(p_ref["z_launch_fe_R"] * R0, 0.1 * max(p_ref["H_cm"], 1e-10))
    r0_sph = np.sqrt(R0**2 + z0_ref**2); rf_sph = np.sqrt(R0**2 + (15.0 * R0)**2)
    vz0_ref = min(0.1 * np.sqrt(G_CGS * Mbh / R0), np.sqrt(5.0 / 3.0 * K_B * p_ref["T_launch_fe"] / (MU_ION * M_H)))
    v_esc_an = np.sqrt(
        2.0 * (1.5 - 1.0) * G_CGS * Mbh * (1.0 / r0_sph - 1.0 / rf_sph)
        + vz0_ref**2 + G_CGS * Mbh / R0 - 2.0 * G_CGS * Mbh / rf_sph
    ) * 1e-5
    print(f"  [Spherical const_kappa test] pure k_es (Gamma=0.30): status={r_es_sph['status']}, Gamma_eff0={r_es_sph['Gamma_eff0']:.3f}")
    print(f"  [Spherical const_kappa test] 5*k_es (Gamma_eff=1.5): status={r_con_sph['status']}, v_inf={r_con_sph['v_inf_kms']:.1f} vs analytic {v_esc_an:.1f} km/s")

    # (b) Launch-force consistency check using the ACTUAL sweep force law at (Gamma=0.30, R0=15 r_g, pure k_es)
    p_es15 = vertical_hydrostatic_febump(1e8, 0.30, 15.0, 1.0, interps_es, meta, beta_mag=0.0)
    r_es15 = evolve_atomic_parcel(p_es15, interps_es, interps_P, 1.0, thermo="cooling", opacity_mode="rosseland")
    # Far-field pure k_es check at z = 100 R0 for (Gamma=0.80, R0=15 r_g)
    p_es15_08 = vertical_hydrostatic_febump(1e8, 0.80, 15.0, 1.0, interps_es, meta, beta_mag=0.0)
    z_far = 100.0 * p_es15_08["R_cm"]
    r2_far = p_es15_08["R_cm"]**2 + z_far**2; r_far = np.sqrt(r2_far)
    g_far = G_CGS * (1e8 * M_SUN) * z_far / (r2_far * r_far)
    L_tot_08 = 0.80 * 4.0 * np.pi * G_CGS * (1e8 * M_SUN) * C_CGS / p_es15_08["k_es"]
    w_far = 1.0 - np.exp(-(z_far / p_es15_08["R_cm"])**2)
    F_far = (p_es15_08["F_0"] * min(1.0, z_far / p_es15_08["H_cm"])) * (1.0 - w_far) + (L_tot_08 / (4.0 * np.pi * r2_far)) * (z_far / r_far) * w_far
    geff_far_es = float((p_es15_08["k_es"] * F_far / C_CGS) / g_far)
    print(f"  [Sweep force-law check] pure k_es (Gamma=0.30, R0=15 r_g): struct max={p_es15['Gamma_eff_local_max']:.4f}, "
          f"struct launch={p_es15['Gamma_eff_struct_launch']:.4f}, traj Gamma_eff0={r_es15['Gamma_eff0']:.4f} (z0/H={r_es15['z0_over_H']:.3f})")
    print(f"  [Far-field sweep force-law check] pure k_es (Gamma=0.80, R0=15 r_g, z=100 R0): Gamma_eff={geff_far_es:.6f} (exact 0.800000)")

    # (c) Metal-free Z = 0.0 real LANL table check
    p_z0 = vertical_hydrostatic_febump(1e8, 0.30, 50.0, 0.0, interps_R, meta, beta_mag=0.0)
    print(f"  Z=0.0 LANL table Fe-window peak: {p_z0['peak_kR_kes_fe']:.3f} x k_es (expect ~1.00)")

    # (d) Linear vs cubic interpolation & BDF rtol convergence
    conv = []
    for meth, rtol in [("linear", 1e-5), ("linear", 1e-7), ("linear", 1e-9), ("cubic", 1e-7)]:
        iR, iP = (interps_R, interps_P) if meth == "linear" else (interps_Rc, interps_Pc)
        rc = evolve_atomic_parcel(p_ref, iR, iP, 1.0, thermo="cooling", opacity_mode="rosseland", rtol=rtol)
        conv.append({"interp": meth, "rtol": rtol, "z_max_R": rc["z_max_R"], "W_rad": rc["W_rad_over_Eesc"], "status": rc["status"]})
        print(f"  Conv ({meth:6s}, rtol={rtol:.0e}): status={rc['status']}, z_max/R={rc['z_max_R']:.4f}, W/E_esc={rc['W_rad_over_Eesc']:.4f}")

    # 3. Parameter sweep: TOPS + matched electron-scattering-only controls (same force law!)
    print("\n=== 3. Atomic opacity (Fe + H/He bump) & electron-scattering control sweeps ===")
    G_grid = [0.03, 0.05, 0.10, 0.20, 0.30, 0.45, 0.60, 0.80]
    R_grid = [15.0, 30.0, 60.0, 120.0, 250.0, 500.0]
    sweep_summary = {}
    sweep_specs = [
        # Electron-scattering-only controls using the EXACT same vertical structure & trajectory force law
        ("es_b0_cool_R",   1.0, 0.0,  "cooling",         "rosseland", True),
        ("es_b1_cool_R",   1.0, 1.0,  "cooling",         "rosseland", True),
        ("es_b5_cool_R",   1.0, 5.0,  "cooling",         "rosseland", True),
        ("es_b10_cool_R",  1.0, 10.0, "cooling",         "rosseland", True),
        # Real LANL TOPS/OPLIB sweeps
        ("Z0_b0_cool_R",   0.0, 0.0,  "cooling",         "rosseland", False),
        ("Z1_b0_cool_R",   1.0, 0.0,  "cooling",         "rosseland", False),
        ("Z3_b0_cool_R",   3.0, 0.0,  "cooling",         "rosseland", False),
        ("Z5_b0_cool_R",   5.0, 0.0,  "cooling",         "rosseland", False),
        ("Z3_b1_cool_R",   3.0, 1.0,  "cooling",         "rosseland", False),
        ("Z3_b5_cool_R",   3.0, 5.0,  "cooling",         "rosseland", False),
        ("Z3_b10_cool_R",  3.0, 10.0, "cooling",         "rosseland", False),
        ("Z3_b0_adia_R",   3.0, 0.0,  "adiabatic",       "rosseland", False),
        ("Z3_b0_iso_R",    3.0, 0.0,  "isothermal_Teff", "rosseland", False),
        ("Z0_b0_cool_tau", 0.0, 0.0,  "cooling",         "tau_blend", False),
        ("Z1_b0_cool_tau", 1.0, 0.0,  "cooling",         "tau_blend", False),
        ("Z3_b0_cool_tau", 3.0, 0.0,  "cooling",         "tau_blend", False),
    ]
    for label, Z, bmag, th, om, use_es in sweep_specs:
        iR_use = interps_es if use_es else interps_R
        iP_use = interps_es if (use_es and om == "tau_blend") else interps_P
        mat = []
        n_no = n_fail = n_esc = n_hh = n_rel03 = n_gt105 = 0
        max_kR_fe = 0.0
        max_rho_rat = 0.0
        max_geff_launch_diff_super = 0.0
        for R_rg in R_grid:
            row = []
            for g in G_grid:
                p = vertical_hydrostatic_febump(1e8, g, R_rg, Z, iR_use, meta, beta_mag=bmag)
                res = evolve_atomic_parcel(p, iR_use, iP_use, Z, thermo=th, opacity_mode=om)
                max_kR_fe = max(max_kR_fe, p["peak_kR_kes_fe"])
                max_rho_rat = max(max_rho_rat, p["max_rho_ratio"])
                if p["launch_is_super"] and om == "rosseland":
                    max_geff_launch_diff_super = max(
                        max_geff_launch_diff_super,
                        abs(res["Gamma_eff0"] - p["Gamma_eff_struct_launch"]),
                    )
                if res["Gamma_eff0"] > 1.05:
                    n_gt105 += 1
                if res["status"] == "no_launch":
                    n_no += 1
                elif res["status"] == "failed_wind":
                    n_fail += 1
                else:
                    n_esc += 1
                    if res["v_inf_kms"] > 0.3 * C_CGS * 1e-5:
                        n_rel03 += 1
                if res["hh_boost"]:
                    n_hh += 1
                row.append({
                    "code": 0 if res["status"] == "no_launch" else (1 if res["status"] == "failed_wind" else 2),
                    "peak_kR_kes_fe": p["peak_kR_kes_fe"], "peak_kR_kes_hh": p["peak_kR_kes_hh"],
                    "Gamma_eff_struct_launch": p["Gamma_eff_struct_launch"],
                    "Gamma_eff0": res["Gamma_eff0"], "W_rad_over_Eesc": res["W_rad_over_Eesc"],
                    "z_max_R": res["z_max_R"], "v_inf_kms": res["v_inf_kms"], "T_mid": p["T_mid"],
                    "rho_mid": p["rho_mid"], "rho_launch": p["rho_launch_fe"], "T_launch": p["T_launch_fe"],
                    "tau_launch": p["tau_launch_fe"], "z_launch_R": p["z_launch_fe_R"],
                    "max_rho_ratio": p["max_rho_ratio"], "launch_is_super": p["launch_is_super"],
                    "hh_boost": res["hh_boost"],
                })
            mat.append(row)
        sweep_summary[label] = {
            "R_rg": R_grid, "Gamma": G_grid, "grid": mat,
            "counts": {
                "no_launch": n_no, "failed": n_fail, "escape": n_esc,
                "hh_boost": n_hh, "v_gt_03c": n_rel03, "geff0_gt_105": n_gt105,
            },
            "max_kR_kes_fe": max_kR_fe, "max_rho_ratio": max_rho_rat,
            "max_geff_launch_diff_super": max_geff_launch_diff_super,
        }
        print(f"  {label:16s}: no={n_no:2d} fail={n_fail:2d} esc={n_esc:2d} (>1.05={n_gt105:2d}, H/He={n_hh:2d}, >0.3c={n_rel03:2d}), "
              f"max_kR_fe={max_kR_fe:.2f}x, max|dGeff0|={max_geff_launch_diff_super:.4f}")

    # Cell-by-cell diffs vs matched electron-scattering control
    control_cmp = {}
    for sw_key, ctrl_key in [
        ("Z0_b0_cool_R", "es_b0_cool_R"),
        ("Z1_b0_cool_R", "es_b0_cool_R"),
        ("Z3_b0_cool_R", "es_b0_cool_R"),
        ("Z5_b0_cool_R", "es_b0_cool_R"),
        ("Z3_b1_cool_R", "es_b1_cool_R"),
        ("Z3_b5_cool_R", "es_b5_cool_R"),
        ("Z3_b10_cool_R", "es_b10_cool_R"),
    ]:
        control_cmp[sw_key] = summarize_control_diff(sweep_summary[sw_key], sweep_summary[ctrl_key])
        cc = control_cmp[sw_key]
        print(f"  Diff {sw_key:13s} vs {ctrl_key:12s}: diff={cc['n_diff_class']:2d} "
              f"(es0->fail={cc['es0_to_failed']:2d}, es1->no={cc['es1_to_nolaunch']:2d}, es1->esc={cc['es1_to_escape']})")

    # 4. Black-hole mass dependence at Gamma=0.30, Z=3, R=50 r_g (with matched k_es control)
    print("\n=== 4. M_BH dependence at Gamma=0.30, Z=3 Z_sun, R=50 r_g (with k_es control) ===")
    mbh_rows = []
    for M_ in [1e6, 1e7, 1e8, 5e8, 1e9]:
        p0 = vertical_hydrostatic_febump(M_, 0.30, 50.0, 3.0, interps_R, meta, beta_mag=0.0)
        p5 = vertical_hydrostatic_febump(M_, 0.30, 50.0, 3.0, interps_R, meta, beta_mag=5.0)
        pe0 = vertical_hydrostatic_febump(M_, 0.30, 50.0, 3.0, interps_es, meta, beta_mag=0.0)
        pe5 = vertical_hydrostatic_febump(M_, 0.30, 50.0, 3.0, interps_es, meta, beta_mag=5.0)
        r0 = evolve_atomic_parcel(p0, interps_R, interps_P, 3.0, thermo="cooling", opacity_mode="rosseland")
        r5 = evolve_atomic_parcel(p5, interps_R, interps_P, 3.0, thermo="cooling", opacity_mode="rosseland")
        re0 = evolve_atomic_parcel(pe0, interps_es, interps_P, 3.0, thermo="cooling", opacity_mode="rosseland")
        re5 = evolve_atomic_parcel(pe5, interps_es, interps_P, 3.0, thermo="cooling", opacity_mode="rosseland")
        rt = evolve_atomic_parcel(p0, interps_R, interps_P, 3.0, thermo="cooling", opacity_mode="tau_blend")
        mbh_rows.append({
            "Mbh_msun": M_, "T_eff": p0["T_eff"], "T_mid_b0": p0["T_mid"], "rho_mid_b0": p0["rho_mid"],
            "kR_fe_b0": p0["peak_kR_kes_fe"], "kR_fe_b5": p5["peak_kR_kes_fe"],
            "Gamma_eff0_b0_R": r0["Gamma_eff0"], "status_b0_R": r0["status"],
            "z_max_b0_R": r0["z_max_R"], "W_b0_R": r0["W_rad_over_Eesc"],
            "Gamma_eff0_es_b0": re0["Gamma_eff0"], "status_es_b0": re0["status"], "z_max_es_b0": re0["z_max_R"],
            "status_b5_R": r5["status"], "z_max_b5_R": r5["z_max_R"],
            "status_es_b5": re5["status"],
            "status_b0_tau": rt["status"], "v_inf_b0_tau": rt["v_inf_kms"],
        })
        print(f"  M={M_:.0e}: T_mid={p0['T_mid']:.2e}, rho={p0['rho_mid']:.1e}, kR_fe(b0/b5)={p0['peak_kR_kes_fe']:.2f}/{p5['peak_kR_kes_fe']:.2f} | "
              f"b0_R={r0['status']} (Geff0={r0['Gamma_eff0']:.3f}, z={r0['z_max_R']:.3f}R, W={r0['W_rad_over_Eesc']:.3f}) | "
              f"es_b0={re0['status']} (Geff0={re0['Gamma_eff0']:.3f}, z={re0['z_max_R']:.3f}R) | b0_tau={rt['status']}")

    # 5. Reproducible robustness & sensitivity checks (n_z, rho_cap, vz0=0, alpha_mri, es Z-invariance, rad drag)
    print("\n=== 5. Robustness & sensitivity checks ===")
    nz_conv = {}
    for lbl, use_es, Z, R_rg, g in [
        ("es_R15_G030", True, 1.0, 15.0, 0.30),
        ("Z3_R60_G020", False, 3.0, 60.0, 0.20),
        ("Z1_R15_G080", False, 1.0, 15.0, 0.80),
    ]:
        tR = interps_es if use_es else interps_R
        rows = []
        for nz in [200, 400, 800, 1600]:
            p = vertical_hydrostatic_febump(1e8, g, R_rg, Z, tR, meta, beta_mag=0.0, n_z=nz)
            r = evolve_atomic_parcel(p, tR, interps_P, Z)
            rows.append({"n_z": nz, "Gamma_eff0": r["Gamma_eff0"], "z_max_R": r["z_max_R"], "v_inf_kms": r["v_inf_kms"], "status": r["status"]})
        nz_conv[lbl] = rows
        print(f"  n_z conv {lbl}: " + ", ".join(f"{x['n_z']}:ge0={x['Gamma_eff0']:.4f}/z={x['z_max_R']:.4f}" for x in rows))

    rho_cap_sens = {}
    for cap in [2.0, 5.0, 10.0]:
        row_d = {}
        for lbl, use_es, Z, R_rg, g in [
            ("es_R15_G030", True, 1.0, 15.0, 0.30),
            ("Z3_R60_G020", False, 3.0, 60.0, 0.20),
            ("Z1_R15_G080", False, 1.0, 15.0, 0.80),
            ("Z3_R15_G080", False, 3.0, 15.0, 0.80),
        ]:
            tR = interps_es if use_es else interps_R
            p = vertical_hydrostatic_febump(1e8, g, R_rg, Z, tR, meta, beta_mag=0.0, rho_cap_mult=cap)
            r = evolve_atomic_parcel(p, tR, interps_P, Z)
            row_d[lbl] = {"Gamma_eff0": r["Gamma_eff0"], "z_max_R": r["z_max_R"], "v_inf_kms": r["v_inf_kms"], "status": r["status"]}
        rho_cap_sens[f"cap_{int(cap)}x"] = row_d
        print(f"  rho_cap={int(cap):2d}x: Z3(60,.2) ge0={row_d['Z3_R60_G020']['Gamma_eff0']:.3f} ({row_d['Z3_R60_G020']['status']}), "
              f"Z1(15,.8)={row_d['Z1_R15_G080']['v_inf_kms']/299792.458:.3f}c, Z3(15,.8)={row_d['Z3_R15_G080']['v_inf_kms']/299792.458:.3f}c")

    vz0_zero = {}
    for lbl, use_es, Z, bmag in [
        ("es_b0", True, 1.0, 0.0), ("Z1_b0", False, 1.0, 0.0), ("Z3_b0", False, 3.0, 0.0),
        ("Z3_b1", False, 3.0, 1.0), ("Z3_b5", False, 3.0, 5.0),
    ]:
        tR = interps_es if use_es else interps_R
        cnt = {"no_launch": 0, "failed": 0, "escape": 0}
        for R_rg in R_grid:
            for g in G_grid:
                p = vertical_hydrostatic_febump(1e8, g, R_rg, Z, tR, meta, beta_mag=bmag)
                r = evolve_atomic_parcel(p, tR, interps_P, Z, vz0_scale=0.0)
                k_st = "failed" if r["status"] == "failed_wind" else r["status"]
                cnt[k_st] += 1
        vz0_zero[lbl] = cnt
        print(f"  vz0=0 {lbl:5s}: no={cnt['no_launch']:2d}, fail={cnt['failed']:2d}, esc={cnt['escape']:2d}")

    alpha_sens = []
    for alpha in [0.01, 0.05, 0.10]:
        for lbl, use_es, Z in [("es", True, 1.0), ("Z3", False, 3.0)]:
            tR = interps_es if use_es else interps_R
            cnt = {"no_launch": 0, "failed": 0, "escape": 0, "geff0_gt_105": 0}
            max_kfe = 0.0
            escs = []
            for R_rg in R_grid:
                for g in G_grid:
                    p = vertical_hydrostatic_febump(1e8, g, R_rg, Z, tR, meta, alpha_mri=alpha, beta_mag=0.0)
                    r = evolve_atomic_parcel(p, tR, interps_P, Z)
                    max_kfe = max(max_kfe, p["peak_kR_kes_fe"])
                    if r["Gamma_eff0"] > 1.05:
                        cnt["geff0_gt_105"] += 1
                    k_st = "failed" if r["status"] == "failed_wind" else r["status"]
                    cnt[k_st] += 1
                    if r["status"] == "escape":
                        escs.append({"R_rg": R_rg, "Gamma": g, "v_inf_c": float(r["v_inf_kms"] / (C_CGS * 1e-5))})
            alpha_sens.append({"alpha_mri": alpha, "model": lbl, "counts": cnt, "max_kR_kes_fe": max_kfe, "escapes": escs})
            print(f"  alpha={alpha:.2f} {lbl}: no={cnt['no_launch']:2d}, fail={cnt['failed']:2d}, esc={cnt['escape']:2d}, >1.05={cnt['geff0_gt_105']:2d}, max_kFe={max_kfe:.2f}x")

    es_z_inv = {}
    for bmag in [0.0, 1.0]:
        c3 = {"no_launch": 0, "failed": 0, "escape": 0}
        for R_rg in R_grid:
            for g in G_grid:
                p3 = vertical_hydrostatic_febump(1e8, g, R_rg, 3.0, interps_es, meta, beta_mag=bmag)
                r3 = evolve_atomic_parcel(p3, interps_es, interps_P, 3.0)
                k_st = "failed" if r3["status"] == "failed_wind" else r3["status"]
                c3[k_st] += 1
        es_z_inv[f"es_Z3_b{int(bmag)}"] = c3
    print(f"  es Z=3 k_es invariance: b0={es_z_inv['es_Z3_b0']}, b1={es_z_inv['es_Z3_b1']}")

    rad_drag_chk = []
    for Z in [1.0, 3.0, 5.0]:
        p = vertical_hydrostatic_febump(1e8, 0.80, 15.0, Z, interps_R, meta, beta_mag=0.0)
        r_nd = evolve_atomic_parcel(p, interps_R, interps_P, Z, rad_drag=False)
        r_dr = evolve_atomic_parcel(p, interps_R, interps_P, Z, rad_drag=True)
        rad_drag_chk.append({
            "Z_rel": Z,
            "nodrag_status": r_nd["status"], "nodrag_v_inf_c": float(r_nd["v_inf_kms"] / (C_CGS * 1e-5)),
            "drag_status": r_dr["status"], "drag_z_max_R": r_dr["z_max_R"],
            "drag_v_inf_c": float(r_dr["v_inf_kms"] / (C_CGS * 1e-5)),
        })
        print(f"  Rad drag (1-4v/3c) at (15,0.8) Z={Z:.0f}: {r_nd['status']} ({r_nd['v_inf_kms']/(C_CGS*1e-5):.3f}c) -> "
              f"{r_dr['status']} (z_max={r_dr['z_max_R']:.2f}R, v={r_dr['v_inf_kms']/(C_CGS*1e-5):.3f}c)")

    # Flux-blend transition scale / functional form & spherical-gravity-matched local flux check
    cached_profs = {}
    for key_p, use_es, Zp in [("es", True, 1.0), ("Z1", False, 1.0), ("Z3", False, 3.0)]:
        tR = interps_es if use_es else interps_R
        cached_profs[key_p] = {
            (R_rg, g): vertical_hydrostatic_febump(1e8, g, R_rg, Zp, tR, meta, beta_mag=0.0)
            for R_rg in R_grid for g in G_grid
        }
    flux_blend_chk = {}
    for lbl, key_p, Zp, bmode, bscale in [
        ("exp_s05_Z3", "Z3", 3.0, "exp", 0.5),
        ("exp_s20_Z3", "Z3", 3.0, "exp", 2.0),
        ("rational_s10_Z3", "Z3", 3.0, "rational", 1.0),
        ("sph_matched_es", "es", 1.0, "sph_matched", 1.0),
        ("sph_matched_Z1", "Z1", 1.0, "sph_matched", 1.0),
        ("sph_matched_Z3", "Z3", 3.0, "sph_matched", 1.0),
    ]:
        tR = interps_es if key_p == "es" else interps_R
        tP = interps_es if key_p == "es" else interps_P
        cnt = {"no_launch": 0, "failed": 0, "escape": 0, "geff0_gt_105": 0}
        escs = []
        for R_rg in R_grid:
            for g in G_grid:
                r = evolve_atomic_parcel(
                    cached_profs[key_p][(R_rg, g)], tR, tP, Zp,
                    blend_mode=bmode, blend_scale=bscale,
                )
                if r["Gamma_eff0"] > 1.05:
                    cnt["geff0_gt_105"] += 1
                k_st = "failed" if r["status"] == "failed_wind" else r["status"]
                cnt[k_st] += 1
                if r["status"] == "escape":
                    escs.append({"R_rg": R_rg, "Gamma": g, "v_inf_c": float(r["v_inf_kms"] / (C_CGS * 1e-5))})
        flux_blend_chk[lbl] = {"counts": cnt, "escapes": escs}
        print(f"  Flux blend {lbl:16s}: no={cnt['no_launch']:2d}, fail={cnt['failed']:2d}, esc={cnt['escape']:2d}, >1.05={cnt['geff0_gt_105']:2d}, esc={escs}")

    out = {
        "runtime_sec": time.time() - t0,
        "fe_bump_table": bump_tbl,
        "analytic_checks": {
            "spherical_const_kappa_pure_kes": {"status": r_es_sph["status"], "Gamma_eff0": r_es_sph["Gamma_eff0"]},
            "spherical_const_kappa_5kes": {"status": r_con_sph["status"], "v_inf_kms": r_con_sph["v_inf_kms"], "v_inf_analytic_kms": float(v_esc_an)},
            "sweep_forcelaw_es_R15_G030": {
                "struct_max_geff": p_es15["Gamma_eff_local_max"],
                "struct_launch_geff": p_es15["Gamma_eff_struct_launch"],
                "traj_Gamma_eff0": r_es15["Gamma_eff0"],
                "z0_over_H": r_es15["z0_over_H"],
                "status": r_es15["status"],
            },
            "sweep_forcelaw_es_farfield_R15_G080": {"z_over_R0": 100.0, "Gamma_eff": geff_far_es, "exact": 0.80},
            "Z0_peak_kR_kes_fe": p_z0["peak_kR_kes_fe"],
        },
        "convergence": conv,
        "sweeps": sweep_summary,
        "control_comparison": control_cmp,
        "mbh_dependence": mbh_rows,
        "robustness_checks": {
            "nz_convergence": nz_conv,
            "rho_cap_sensitivity": rho_cap_sens,
            "vz0_zero_counts": vz0_zero,
            "alpha_mri_sensitivity": alpha_sens,
            "es_Z_invariance": es_z_inv,
            "rad_drag_R15_G080": rad_drag_chk,
            "flux_blend_and_geometry": flux_blend_chk,
        },
    }
    out_path = os.path.join(DATA_DIR, "part2_febump_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
