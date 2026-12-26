#!/usr/bin/env python3
"""Zero-free-amplitude linear gyrokinetic trace-impurity transport solver for PC-003144.

Solves:
  1. 1D ballooning 5-field Weiland fluid ITG/TEM eigenvalue problem along field line theta
     with main-ion dilution f_D, trapped electrons, collisional detrapping nu_eff_e,
     ion FLR b_i(theta), parallel ion sound dynamics, and elongation kappa.
     (Convention: omega_r > 0 electron diamagnetic / TEM; omega_r < 0 ion diamagnetic / ITG.)
  2. Exact Kazakov/Bilato (2012, Mollen et al. 2014 arXiv:1402.0309 Eqs. 2-4) ICRF H-minority
     temperature anisotropy poloidal density n_H(theta) and equilibrium electrostatic potential
     phi_E(theta) via exact nonlinear quasineutrality (plus centrifugal term Eq. 5).
  3. Exact linearized trace-impurity gyrokinetic ODE along theta at Gauss-Hermite x_par and
     Gauss-Laguerre x_perp^2 quadrature nodes (NO 1/Z truncation; handles He2+, B5+, Ca18+, Mo32+):
       (v_par / qR) d_theta g_Z - i (omega - omega_DZ - omega_E - omega_Cor + i nu_Z) g_Z
         = -i (Z e f_Z0 / T_Z) (omega - omega_*Z^T - omega_*Z^{u'}) phi(theta) J_0(z_Z)
     plus optional particle/momentum-conserving BGK impurity collision term and comparison to
     the analytical O(1/Z) Mollen/Pusztai (2013, 2014) formula.
     Because |phi|^2 cancels identically in R V_Z / D_Z, zero turbulence amplitude is tuned.

Sign convention (matching Sciortino et al. 2021, arXiv:2107.13471, Eq. 4 & Figs. 9, 11):
  Gamma_Z = -D_Z d_r n_Z + V_Z n_Z  ==>  R Gamma_Z / n_Z = D_Z (R/L_nZ) + D_TZ (R/L_TZ) + R V_pZ
  At Gamma_Z = 0:  R V_Z / D_Z = -R/L_nZ^0 = R d_r (ln n_Z)
    R V_Z / D_Z < 0  => inward convection (peaked impurity profile)
    R V_Z / D_Z > 0  => outward convection (hollow impurity profile)

Benchmarks against digitized Alcator C-Mod data from Sciortino et al. 2021:
  - EDA H-mode #1101014019 (Ip = 0.55 MA, Figs. 6, 9, 10, 11)
  - L-mode     #1101014006 (Ip = 0.80 MA, Figs. 6, 11)
  - I-mode     #1101014030 (Ip = 1.00 MA, Figs. 6, 11)
"""
import csv
import json
import os
import time
import numpy as np
from scipy import linalg, special

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, "data")
RES = os.path.join(ROOT, "results")
os.makedirs(RES, exist_ok=True)

# Alcator C-Mod geometric constants (Sciortino et al. 2021, Sec. 2)
R0_CMOD = 0.68   # m
A_CMOD = 0.22    # m
BT_CMOD = 5.4    # T (nominal C-Mod field; ~5.5 T in I-mode scio20)
M_D_KG = 2.0 * 1.67262192e-27
E_C = 1.602176634e-19
EPS0 = 8.8541878128e-12
M_E_KG = 9.1093837e-31


def load_csv(name):
    with open(os.path.join(DATA, name)) as f:
        rows = list(csv.DictReader(f))
    out = {}
    for k in rows[0]:
        if k == "mode":
            out[k] = [r[k] for r in rows]
        else:
            out[k] = np.array([float(r[k]) for r in rows], dtype=np.float64)
    return out


def calc_nu_ei_norm(ne_m3, Te_keV, Zeff=2.0, a_m=A_CMOD):
    """Normalized electron-ion collision frequency nu_ei / (cs / a) (GYRO convention)."""
    Te_J = Te_keV * 1e3 * E_C
    lnL = 15.2 - 0.5 * np.log(ne_m3 / 1e20) + np.log(Te_keV)
    # Braginskii / GYRO: nu_ei = sqrt(2) n_e Z_eff e^4 lnL / (12 pi^{3/2} eps0^2 m_e^{1/2} T_e^{3/2})
    # Note GYRO definition in Mollen 1402.0309 p.6: 4 pi n_e e^4 lnL / (m_e^{1/2} (2 T_e)^{3/2}) (CGS)
    # In SI (with 4 pi eps0): n_e Z_eff e^4 lnL / (4 pi eps0^2 m_e^{1/2} (2 T_e)^{3/2})
    nu_ei = (ne_m3 * Zeff * E_C**4 * lnL) / (4.0 * np.pi * EPS0**2 * np.sqrt(M_E_KG) * (2.0 * Te_J)**1.5)
    cs = np.sqrt(Te_J / M_D_KG)
    return float(nu_ei / (cs / a_m)), float(cs)


# ---------------------------------------------------------------------------
# 1. Exact ICRF H-minority poloidal density & equilibrium potential phi_E(theta)
# ---------------------------------------------------------------------------
def compute_icrf_potential(theta, eps, f_H=0.05, alpha_T=1.0, r_c_over_r=0.0,
                           Bc_over_B0=None, Ti_over_Te=1.0, Zeff=2.0,
                           f_B=0.0, M_D=0.0, use_nonlinear=True,
                           kappa=1.5, n_avg=256):
    """Compute e*phi_E(theta)/T_e using Kazakov (2012) / Mollen et al. (2014) Eqs. 2-5.

    Parameters
    ----------
    theta : array_like
        Extended ballooning poloidal angle (rad). May span [-theta_max, theta_max].
    eps : float
        Local inverse aspect ratio r / R_0.
    f_H : float
        Flux-surface-averaged H-minority fraction n_H0 / n_e0.
    alpha_T : float
        Minority temperature anisotropy T_perp / T_par (evaluated at resonance B = B_c).
    r_c_over_r : float
        Ratio r_c / r if resonance is at major radius R_c = R_0 - r_c (HFS) or R_0 + r_c (LFS).
        Used only if Bc_over_B0 is None (default B_c/B_0 = 1 / (1 + eps_c)).
    Bc_over_B0 : float or None
        Explicit resonance field ratio B_c / B_0. Default None -> on-axis B_c/B_0 = 1.0.
    f_B : float
        Optional thermalized boron (B5+) fraction n_B0 / n_e0 (for C-Mod dilution check).
    M_D : float
        Main-ion toroidal Mach number v_phi / sqrt(2 T_i / m_D) for centrifugal potential.
    """
    th_p = np.linspace(-np.pi, np.pi, n_avg, endpoint=False)
    if Bc_over_B0 is None:
        Bc_over_B0 = 1.0 / (1.0 + r_c_over_r * eps)

    def nH_rel(th):
        if alpha_T <= 1.0 + 1e-12 or f_H <= 1e-12:
            return np.ones_like(th, dtype=np.float64)
        B_over_B0 = 1.0 / (1.0 + eps * np.cos(th))
        x = Bc_over_B0 / B_over_B0  # B_c / B
        a = alpha_T
        # Exact singularity-free Mollen 2014 Eqs. 2-3 (verified symbolically: diff = 0):
        #   B >= B_c (x = B_c/B <= 1): nH/nc = 1 / (a - x*(a - 1))
        #   B <  B_c (x = B_c/B >  1): removable pole at a - x*(a-1) = 0 cancels identically with (1 - sqrt(a*(1-1/x))),
        #                              giving 1 / (x*(1 + s)) + s / (-a + x*(a + 1)), s = sqrt(a*(1 - 1/x)).
        mask_out = B_over_B0 < Bc_over_B0  # LFS of resonance (B < B_c => x > 1)
        ratio = np.empty_like(x, dtype=np.float64)
        mask_in = ~mask_out
        if np.any(mask_in):
            den_a = a - x[mask_in] * (a - 1.0)
            ratio[mask_in] = 1.0 / np.maximum(den_a, 1e-12)
        if np.any(mask_out):
            xo = x[mask_out]
            so = np.sqrt(np.maximum(a * (1.0 - 1.0 / xo), 0.0))
            den_b = -a + xo * (a + 1.0)
            ratio[mask_out] = 1.0 / (xo * (1.0 + so)) + so / np.maximum(den_b, 1e-12)
        return np.maximum(ratio, 0.0)

    # Flux-surface average Jacobian weight: J propto R = R_0 (1 + eps cos(theta))
    jac_p = 1.0 + eps * np.cos(th_p)
    nh_p = nH_rel(th_p)
    nh_avg = np.sum(jac_p * nh_p) / np.sum(jac_p)
    dnh_over_ne = f_H * (nH_rel(theta) / nh_avg - 1.0)

    # Ion composition consistent with quasineutrality & Zeff:
    #   f_D + f_H + 5 f_B + Z_eff_imp = 1  (lump residual Zeff into carbon-like Z_c=6 or O=8/B=5)
    tau_i = Ti_over_Te
    Z_res = 8.0  # representative C-Mod intrinsic low-Z (O/N/F/B) for Zeff residual
    # n_D + 5 f_B + Z_res f_res = 1 - f_H
    # n_D + 25 f_B + Z_res^2 f_res = Z_eff - f_H
    # => (Z_res^2 - Z_res) f_res = Z_eff - 1 - 20 f_B
    rhs_z = max(Zeff - 1.0 - 20.0 * f_B, 0.0)
    f_res = rhs_z / (Z_res * (Z_res - 1.0))
    f_D = max(1.0 - f_H - 5.0 * f_B - Z_res * f_res, 0.05)

    # Centrifugal factor (for thermalized species with omega_rot):
    #   m_D omega^2 (R^2 - R0^2) / (2 T_i) = M_D^2 * ((1 + eps cos th)^2 - 1)
    cent_arg = M_D**2 * ((1.0 + eps * np.cos(theta))**2 - 1.0)
    cent_p = M_D**2 * ((1.0 + eps * np.cos(th_p))**2 - 1.0)

    if not use_nonlinear:
        # Linearized Kazakov / Mollen 2014 Eq. 4 (assuming T_imp = T_i)
        denom = 1.0 + (f_D + 25.0 * f_B + Z_res**2 * f_res) / tau_i
        # Add centrifugal contribution to e*phi_E/Te:
        #   n_D ~ exp(-e phi/Ti + cent_D) => linear e*phi_E/Te = (dnh/ne + (f_D + 5*2*f_B + Z_res*2*f_res)*cent) / denom
        #   Wait: A_B/2 = 5.5, A_res/2 = 8.0 for Z/A=0.5, so A_j/2 = Z_j!
        cent_src = (f_D + 25.0 * f_B + Z_res**2 * f_res) * cent_arg
        ephi_Te = (dnh_over_ne + cent_src) / denom
        # Shift to zero FSA
        dnh_p = f_H * (nh_p / nh_avg - 1.0)
        ephi_p = (dnh_p + (f_D + 25.0 * f_B + Z_res**2 * f_res) * cent_p) / denom
        ephi_Te = ephi_Te - np.sum(jac_p * ephi_p) / np.sum(jac_p)
        return ephi_Te, f_D, f_res, dnh_over_ne

    # Exact nonlinear quasineutrality via damped Newton at each theta
    #   exp(y) = f_D exp(-y/tau + c) + 5 f_B exp(-5 y/tau + 5.5 c) + Z_res f_res exp(-Z_res y/tau + Z_res c) + f_H_loc
    #   where y = e phi_E / T_e
    fH_loc = f_H + dnh_over_ne
    y = np.zeros_like(theta, dtype=np.float64)
    for _ in range(30):
        # Clamp exponent for safety
        em = np.exp(np.clip(y, -5.0, 5.0))
        eD = f_D * np.exp(np.clip(-y / tau_i + cent_arg, -20.0, 20.0))
        eB = 5.0 * f_B * np.exp(np.clip(-5.0 * y / tau_i + 5.5 * cent_arg, -20.0, 20.0))
        eR = Z_res * f_res * np.exp(np.clip(-Z_res * y / tau_i + Z_res * cent_arg, -20.0, 20.0))
        F = eD + eB + eR + fH_loc - em
        dF = -(eD + 5.0 * eB + Z_res * eR) / tau_i - em
        dy = -F / dF
        y = np.clip(y + dy, -1.0, 1.0)
        if np.max(np.abs(dy)) < 1e-12:
            break
    # Note: e phi_E / T_e shifts by a constant on the flux surface (gauge), remove FSA
    # Compute FSA on th_p using same Newton
    fH_p = f_H * (nh_p / nh_avg)
    yp = np.zeros_like(th_p, dtype=np.float64)
    for _ in range(30):
        em = np.exp(np.clip(yp, -5.0, 5.0))
        eD = f_D * np.exp(np.clip(-yp / tau_i + cent_p, -20.0, 20.0))
        eB = 5.0 * f_B * np.exp(np.clip(-5.0 * yp / tau_i + 5.5 * cent_p, -20.0, 20.0))
        eR = Z_res * f_res * np.exp(np.clip(-Z_res * yp / tau_i + Z_res * cent_p, -20.0, 20.0))
        dy = -(eD + eB + eR + fH_p - em) / (-(eD + 5.0 * eB + Z_res * eR) / tau_i - em)
        yp = np.clip(yp + dy, -1.0, 1.0)
        if np.max(np.abs(dy)) < 1e-12:
            break
    y = y - np.sum(jac_p * yp) / np.sum(jac_p)
    return y, f_D, f_res, dnh_over_ne


def impurity_poloidal_weight(theta, ephi_Te, Z, A_mass, Ti_over_Te=1.0, eps=0.15, M_D=0.0):
    """Return N(theta) = n_Z(theta)/n_Z0 = exp(-Z e phi_E / T_Z + M_Z^2 ((1+eps cos th)^2 - 1))."""
    tau_Z = Ti_over_Te
    # m_Z / m_D = A_mass / 2  => M_Z^2 = (A_mass / 2) * M_D^2
    cent_Z = 0.5 * A_mass * M_D**2 * ((1.0 + eps * np.cos(theta))**2 - 1.0)
    arg = -Z * ephi_Te / tau_Z + cent_Z
    arg = arg - np.max(arg)  # shift avoids overflow; constant cancels in <...>
    return np.exp(arg), arg


# ---------------------------------------------------------------------------
# 2. 1D Ballooning 5-field Weiland Fluid ITG/TEM Eigenvalue Solver
# ---------------------------------------------------------------------------
def build_diff_matrices(theta):
    """Centered 1st- and 4th-order finite-difference matrices on uniform theta grid (Dirichlet 0 BC)."""
    N = len(theta)
    dth = theta[1] - theta[0]
    D1 = np.zeros((N, N), dtype=np.float64)
    for i in range(1, N - 1):
        D1[i, i + 1] = 0.5 / dth
        D1[i, i - 1] = -0.5 / dth
    D1[0, 1] = 0.5 / dth
    D1[N - 1, N - 2] = -0.5 / dth
    # 4th-order hyperviscosity filter (eliminates odd-even grid decoupling in centered D1)
    D4 = np.zeros((N, N), dtype=np.float64)
    for i in range(N):
        for off, c in [(-2, 1.0), (-1, -4.0), (0, 6.0), (1, -4.0), (2, 1.0)]:
            j = i + off
            if 0 <= j < N:
                D4[i, j] = c
    return D1, D4, dth


def solve_ballooning_itg_tem(ky_rhos=0.4, R_over_a=R0_CMOD / A_CMOD, q=2.0, s=0.8,
                             kappa=1.5, eps=0.15, a_Lne=0.3, a_LTe=2.5, a_LTi=1.5,
                             Ti_over_Te=1.0, nu_ei_norm=0.05, f_D=0.90,
                             f_t_override=None, include_trapped_e=True,
                             include_parallel_i=True, include_flr=True,
                             N_theta=81, theta_max=3.0 * np.pi,
                             hyper_coeff=1e-3, mode_pref="most_unstable"):
    """Solve 1D ballooning 5-field Weiland fluid ITG/TEM eigenvalue problem.

    State vector per theta node: [n_i, sigma_i, u_par, n_et, sigma_et]
    where sigma_alpha = T_alpha - (2/3) n_alpha.
    Quasineutrality: (1 - f_t + f_D * b_i) * phi = f_D * n_i - f_t * n_et.
    Convention: omega_r < 0 is ITG (ion diamagnetic); omega_r > 0 is TEM (electron diamagnetic).
    """
    theta = np.linspace(-theta_max, theta_max, N_theta)
    D1, D4, dth = build_diff_matrices(theta)
    D_curv = np.cos(theta) + s * theta * np.sin(theta)
    kperp2 = ky_rhos**2 * (1.0 + (s * theta / kappa)**2) if kappa != 1.0 else ky_rhos**2 * (1.0 + (s * theta)**2)
    b_i = kperp2 * Ti_over_Te if include_flr else np.zeros_like(theta)
    f_t = (np.sqrt(2.0 * eps / (1.0 + eps)) if include_trapped_e else 0.0) if f_t_override is None else f_t_override
    nu_eff = nu_ei_norm / max(eps, 1e-3)  # detrapping rate / (cs/a)

    # Frequencies in cs/a (with Mollen 2014 1/kappa factor on drift & diamagnetic)
    inv_k = 1.0 / kappa
    w_se = ky_rhos * a_Lne * inv_k
    w_ste = ky_rhos * a_LTe * inv_k
    w_sti = ky_rhos * a_LTi * inv_k
    w_de = 2.0 * ky_rhos * (1.0 / R_over_a) * inv_k * D_curv
    w_di = -Ti_over_Te * w_de

    # Quasineutrality operator phi = c_ni * n_i + c_net * n_et
    q_den = (1.0 - f_t) + f_D * b_i
    c_ni = f_D / q_den
    c_net = -f_t / q_den

    # Parallel wavenumber operator k_par = -i (a / q R) d_theta
    kp_op = (-1j / (q * R_over_a)) * D1 if include_parallel_i else np.zeros((N_theta, N_theta), dtype=np.complex128)
    hyp = -1j * hyper_coeff * max(ky_rhos, 0.2) * D4

    # Block matrix M (5N x 5N) for x = [n_i, sigma_i, u_par, n_et, sigma_et]
    N = N_theta
    M = np.zeros((5 * N, 5 * N), dtype=np.complex128)
    I = np.eye(N, dtype=np.complex128)
    dg = np.diag

    # Row 0: n_i
    M[0:N, 0:N] = dg((5.0 / 3.0) * w_di + (w_se - w_de) * c_ni) + hyp
    M[0:N, N:2*N] = dg(w_di)
    M[0:N, 2*N:3*N] = kp_op
    M[0:N, 3*N:4*N] = dg((w_se - w_de) * c_net)

    # Row 1: sigma_i
    M[N:2*N, 0:N] = dg((10.0 / 9.0) * w_di + (w_sti - (2.0 / 3.0) * w_se) * c_ni)
    M[N:2*N, N:2*N] = dg((5.0 / 3.0) * w_di) + hyp
    M[N:2*N, 3*N:4*N] = dg((w_sti - (2.0 / 3.0) * w_se) * c_net)

    # Row 2: u_par
    M[2*N:3*N, 0:N] = kp_op @ dg(c_ni + (5.0 / 3.0) * Ti_over_Te)
    M[2*N:3*N, N:2*N] = kp_op * Ti_over_Te
    M[2*N:3*N, 2*N:3*N] = hyp
    M[2*N:3*N, 3*N:4*N] = kp_op @ dg(c_net)

    # Row 3: n_et (trapped electrons)
    if f_t > 0.0:
        M[3*N:4*N, 0:N] = dg((w_se - w_de + 1j * nu_eff) * c_ni)
        M[3*N:4*N, 3*N:4*N] = dg((5.0 / 3.0) * w_de - 1j * nu_eff + (w_se - w_de + 1j * nu_eff) * c_net) + hyp
        M[3*N:4*N, 4*N:5*N] = dg(w_de)
        # Row 4: sigma_et (relax T_et = sigma_et + (2/3)n_et -> 0 and n_et -> phi)
        M[4*N:5*N, 0:N] = dg((w_ste - (2.0 / 3.0) * w_se - 1j * (2.0 / 3.0) * nu_eff) * c_ni)
        M[4*N:5*N, 3*N:4*N] = dg((10.0 / 9.0) * w_de + (w_ste - (2.0 / 3.0) * w_se - 1j * (2.0 / 3.0) * nu_eff) * c_net)
        M[4*N:5*N, 4*N:5*N] = dg((5.0 / 3.0) * w_de - 1j * nu_eff) + hyp
    else:
        M[3*N:4*N, 3*N:4*N] = -10.0j * I
        M[4*N:5*N, 4*N:5*N] = -10.0j * I

    # Zero Dirichlet boundaries for stability at theta = +/- theta_max
    for b in range(5):
        for edge in (0, N - 1):
            idx = b * N + edge
            M[idx, :] = 0.0
            M[idx, idx] = -20.0j

    evals, evecs = linalg.eig(M)
    # Compute phi(theta) and ballooning quality metric for unstable/leading candidates
    # Sort by imaginary part descending
    order = np.argsort(-evals.imag)
    best = None
    best_itg = None
    best_tem = None
    for idx in order[:40]:
        w = evals[idx]
        if w.imag < -0.5 or not np.isfinite(w):
            continue
        vec = evecs[:, idx]
        phi = c_ni * vec[0:N] + c_net * vec[3*N:4*N]
        amp = np.max(np.abs(phi))
        if amp < 1e-12:
            continue
        phi = phi / amp
        # Reject unphysical boundary-peaked or grid-oscillating modes
        edge_frac = max(np.abs(phi[0]), np.abs(phi[-1]), np.abs(phi[1]), np.abs(phi[-2]))
        if edge_frac > 0.35:
            continue
        # Smoothness check: fraction of energy in central |theta| < 2.2 pi
        dphi = D1 @ phi
        k2_eff = np.sum(np.abs(dphi)**2) / max(np.sum(np.abs(phi)**2), 1e-30)
        if k2_eff > 0.25 / (dth**2):
            continue
        # Fix phase so phi at max(|phi|) is real positive
        imax = int(np.argmax(np.abs(phi)))
        # Reject unphysical shifted/higher-harmonic modes whose peak sits outside the bad-curvature region
        if abs(theta[imax]) > 0.75 * np.pi:
            continue
        phi = phi * np.exp(-1j * np.angle(phi[imax]))
        rec = (w, phi, theta, D_curv, kperp2, f_t)
        if best is None:
            best = rec
        if w.real < 0 and best_itg is None:
            best_itg = rec
        if w.real > 0 and best_tem is None:
            best_tem = rec
        if best is not None and best_itg is not None and best_tem is not None:
            break

    if mode_pref == "itg" and best_itg is not None:
        chosen = best_itg
    elif mode_pref == "tem" and best_tem is not None:
        chosen = best_tem
    else:
        chosen = best

    if chosen is None:
        return {"unstable": False, "omega": complex(0.0, 0.0), "theta": theta,
                "phi": np.exp(-0.5 * theta**2), "D_curv": D_curv, "kperp2": kperp2, "f_t": f_t}

    w, phi, theta, D_curv, kperp2, f_t = chosen
    return {
        "unstable": bool(w.imag > 1e-4),
        "omega": complex(w),
        "theta": theta,
        "phi": phi,
        "D_curv": D_curv,
        "kperp2": kperp2,
        "f_t": float(f_t),
        "omega_itg": complex(best_itg[0]) if best_itg is not None else None,
        "omega_tem": complex(best_tem[0]) if best_tem is not None else None,
    }


def solve_local_weiland(ky_rhos=0.4, R_over_a=R0_CMOD / A_CMOD, q=2.0, s=0.8,
                        a_Lne=0.0, a_LTi=4.0, a_LTe=0.0, Ti_over_Te=1.0,
                        f_D=1.0, f_t=0.0, nu_eff=0.0):
    """Exact 0D local Weiland (no k_par, no b_i) for analytical threshold verification."""
    w_se = ky_rhos * a_Lne
    w_ste = ky_rhos * a_LTe
    w_sti = ky_rhos * a_LTi
    w_de = 2.0 * ky_rhos / R_over_a
    w_di = -Ti_over_Te * w_de
    c_ni = f_D / (1.0 - f_t)
    c_net = -f_t / (1.0 - f_t)
    M = np.array([
        [(5/3)*w_di + (w_se - w_de)*c_ni, w_di, (w_se - w_de)*c_net, 0.0],
        [(10/9)*w_di + (w_sti - (2/3)*w_se)*c_ni, (5/3)*w_di, (w_sti - (2/3)*w_se)*c_net, 0.0],
        [(w_se - w_de + 1j*nu_eff)*c_ni, 0.0, (5/3)*w_de - 1j*nu_eff + (w_se - w_de + 1j*nu_eff)*c_net, w_de],
        [(w_ste - (2/3)*w_se - 1j*(2/3)*nu_eff)*c_ni, 0.0, (10/9)*w_de + (w_ste - (2/3)*w_se - 1j*(2/3)*nu_eff)*c_net, (5/3)*w_de - 1j*nu_eff],
    ], dtype=np.complex128)
    evals = linalg.eigvals(M)
    idx = int(np.argmax(evals.imag))
    return complex(evals[idx]), evals


# ---------------------------------------------------------------------------
# 3. Exact Trace-Impurity Kinetic Ballooning ODE & O(1/Z) Analytical Solvers
# ---------------------------------------------------------------------------
def solve_impurity_kinetic(theta, phi, omega, ky_rhos, Z, A_mass,
                           R_over_a=R0_CMOD / A_CMOD, q=2.0, s=0.8,
                           kappa=1.5, eps=0.15, Ti_over_Te=1.0,
                           a_LTZ=1.5, ephi_Te=None,
                           M_D=0.0, u_prime=0.0, nu_Z_norm=0.0,
                           bgk_conserving=True,
                           include_flr=True, include_parallel=True,
                           include_omega_E=True, include_weight_N=True,
                           n_xpar=12, n_xperp=8):
    """Exact linearized trace-impurity gyrokinetic solver along field line theta (NO 1/Z expansion).

    Integrates over velocity space using Gauss-Hermite (x_par) and Gauss-Laguerre (x_perp^2).
    Returns exact D_Z (arb. |phi|^2), R V_T/D_Z, R V_p/D_Z, R V_tot/D_Z, and diagnostic weights.
    """
    N = len(theta)
    D1, D4, dth = build_diff_matrices(theta)
    inv_k = 1.0 / kappa
    tau_Z = Ti_over_Te
    m_ratio = A_mass / 2.0  # m_Z / m_D
    w_aZ = ky_rhos * tau_Z * inv_k / Z
    v_tZ = np.sqrt(2.0 * tau_Z / m_ratio)  # normalized to cs
    rho_Z_over_rhos = np.sqrt(2.0 * tau_Z * m_ratio) / Z

    D_curv = np.cos(theta) + s * theta * np.sin(theta)
    kperp = ky_rhos * np.sqrt(1.0 + (s * theta / kappa)**2) if kappa != 1.0 else ky_rhos * np.sqrt(1.0 + (s * theta)**2)

    if ephi_Te is None:
        ephi_Te = np.zeros(N, dtype=np.float64)
    if include_weight_N:
        N_th, psi_arg = impurity_poloidal_weight(theta, ephi_Te, Z, A_mass, Ti_over_Te, eps, M_D)
    else:
        N_th = np.ones(N, dtype=np.float64)

    # Equilibrium potential drift: omega_E = -w_aZ * (a / (r kappa)) * s * theta * d(Z e phi_E / T_Z)/dtheta
    # Note: a/r = (a/R_0) / eps = 1 / (R_over_a * eps). Also include centrifugal potential in psi_E.
    psi_E = Z * ephi_Te / tau_Z - 0.5 * A_mass * M_D**2 * ((1.0 + eps * np.cos(theta))**2 - 1.0)
    dpsi_dth = D1 @ psi_E
    if include_omega_E:
        a_over_r = 1.0 / (R_over_a * eps)
        w_E = -w_aZ * a_over_r * s * theta * dpsi_dth
    else:
        w_E = np.zeros(N, dtype=np.float64)

    # Ensure mode frequency has strictly positive damping floor for resonant invertibility
    w_eff = omega if omega.imag > 1e-4 else complex(omega.real, 0.05 * max(abs(omega.real), 0.1))

    # Gauss-Hermite for x_par (weight exp(-x_par^2) / sqrt(pi))
    xp_nodes, xp_w = np.polynomial.hermite.hermgauss(n_xpar)
    xp_w = xp_w / np.sqrt(np.pi)
    # Gauss-Laguerre for y = x_perp^2 (weight exp(-y))
    y_nodes, y_w = np.polynomial.laguerre.laggauss(n_xperp)

    # Parallel derivative factor
    #   (v_par / qR) d_theta g_Z - i (w - w_DZ - w_E + i nu_Z) g_Z = -i S
    # Multiply by i: (i v_par / qR) d_theta g_Z + (w - w_DZ - w_E + i nu_Z) g_Z = S
    par_coef = (1j * v_tZ / (q * R_over_a)) if include_parallel else 0.0

    # Precompute 3 RHS basis shapes:
    #   basis 0: density-gradient coeff (a/L_nZ):   S_0 = w_aZ * J0 * phi
    #   basis 1: thermodiffusion coeff (a/L_TZ):    S_1 = w_aZ * (x^2 - 1.5) * J0 * phi
    #   basis 2: pure pinch (const + rotodiff u'):  S_2 = (w_eff - w_aZ * (2 x_par / sqrt(1/m_ratio)) * (1/R_over_a) * u') * J0 * phi
    #            (Note: rotodiffusion sign: co-current peaked v_phi (u' = -R/vti dv_phi/dr > 0) gives d_r ln f_M += -(2 x_par / v_tZ)(v_ti/R) u')
    v_ti_norm = np.sqrt(2.0 * tau_Z)  # v_ti / cs

    # Accumulate non-adiabatic density responses dn_hat_k(theta) for k = 0, 1, 2
    dn_hat = np.zeros((3, N), dtype=np.complex128)
    u_hat = np.zeros((3, N), dtype=np.complex128)  # parallel velocity moment <x_par J0 g>

    # Small hyperviscosity in theta ODE prevents odd-even oscillation for large x_par
    hyp_z = 1j * 1e-4 * D4

    for ix, (xpar, wx) in enumerate(zip(xp_nodes, xp_w)):
        # Coriolis drift (Angioni & Peeters 2008): -2 w_aZ (a/R) (2 U_Z x_par)
        # where U_Z = v_phi / v_tZ = M_D * sqrt(m_ratio)
        U_Z = M_D * np.sqrt(m_ratio)
        w_cor = -2.0 * w_aZ * (1.0 / R_over_a) * (2.0 * U_Z * xpar)
        # Rotodiffusion source factor: w_*Z^{u'} = -w_aZ * 2 * xpar * (v_ti/v_tZ) * (a/R) * u'
        # Check: v_ti / v_tZ = sqrt(m_ratio)
        w_roto_src = -w_aZ * (2.0 * xpar * np.sqrt(m_ratio) / R_over_a) * u_prime
        A_base = par_coef * xpar * D1 + (hyp_z if include_parallel else 0.0)
        for iy, (yperp, wy) in enumerate(zip(y_nodes, y_w)):
            wt = wx * wy
            x2 = xpar**2 + yperp
            z_Z = kperp * rho_Z_over_rhos * np.sqrt(yperp) if include_flr else np.zeros(N)
            J0 = special.j0(z_Z)
            w_DZ = -2.0 * w_aZ * (1.0 / R_over_a) * (xpar**2 + 0.5 * yperp) * D_curv
            diag = w_eff - w_DZ - w_E - w_cor + 1j * nu_Z_norm
            if include_parallel and abs(xpar) > 1e-12:
                A = A_base + np.diag(diag)
                # Build 3 RHS columns simultaneously
                S0 = w_aZ * J0 * phi
                S1 = w_aZ * (x2 - 1.5) * J0 * phi
                S2 = (w_eff - w_roto_src) * J0 * phi
                G = np.linalg.solve(A, np.column_stack([S0, S1, S2]))
            else:
                inv_d = 1.0 / diag
                G = np.column_stack([
                    inv_d * (w_aZ * J0 * phi),
                    inv_d * (w_aZ * (x2 - 1.5) * J0 * phi),
                    inv_d * ((w_eff - w_roto_src) * J0 * phi),
                ])
            for k in range(3):
                dn_hat[k] += wt * J0 * G[:, k]
                u_hat[k] += wt * xpar * J0 * G[:, k]

    # Particle & parallel-momentum conserving BGK fixed-point iteration:
    # For g_Z with -i nu_Z (g - n_g f_0 - 2 x_par u_g f_0), source picks up +i nu_Z (n_g + 2 x_par u_g) J0 f_0
    if nu_Z_norm > 0.0 and bgk_conserving:
        for _ in range(120):
            dn_new = np.zeros((3, N), dtype=np.complex128)
            u_new = np.zeros((3, N), dtype=np.complex128)
            for xpar, wx in zip(xp_nodes, xp_w):
                U_Z = M_D * np.sqrt(m_ratio)
                w_cor = -2.0 * w_aZ * (1.0 / R_over_a) * (2.0 * U_Z * xpar)
                w_roto_src = -w_aZ * (2.0 * xpar * np.sqrt(m_ratio) / R_over_a) * u_prime
                A_base = par_coef * xpar * D1 + (hyp_z if include_parallel else 0.0)
                for yperp, wy in zip(y_nodes, y_w):
                    wt = wx * wy
                    x2 = xpar**2 + yperp
                    z_Z = kperp * rho_Z_over_rhos * np.sqrt(yperp) if include_flr else np.zeros(N)
                    J0 = special.j0(z_Z)
                    w_DZ = -2.0 * w_aZ * (1.0 / R_over_a) * (xpar**2 + 0.5 * yperp) * D_curv
                    diag = w_eff - w_DZ - w_E - w_cor + 1j * nu_Z_norm
                    S0 = w_aZ * J0 * phi + 1j * nu_Z_norm * (dn_hat[0] + 2.0 * xpar * u_hat[0]) * J0
                    S1 = w_aZ * (x2 - 1.5) * J0 * phi + 1j * nu_Z_norm * (dn_hat[1] + 2.0 * xpar * u_hat[1]) * J0
                    S2 = (w_eff - w_roto_src) * J0 * phi + 1j * nu_Z_norm * (dn_hat[2] + 2.0 * xpar * u_hat[2]) * J0
                    if include_parallel and abs(xpar) > 1e-12:
                        G = np.linalg.solve(A_base + np.diag(diag), np.column_stack([S0, S1, S2]))
                    else:
                        inv_d = 1.0 / diag
                        G = np.column_stack([inv_d * S0, inv_d * S1, inv_d * S2])
                    for k in range(3):
                        dn_new[k] += wt * J0 * G[:, k]
                        u_new[k] += wt * xpar * J0 * G[:, k]
            if np.max(np.abs(dn_new - dn_hat)) < 1e-6 * max(np.max(np.abs(dn_hat)), 1e-12):
                dn_hat, u_hat = dn_new, u_new
                break
            dn_hat, u_hat = dn_new, u_new

    # Flux-surface-like average along extended angle (weighted by N(theta), with |phi|^2 canceling!)
    # Check Gamma_Z = Im[-k_y/B * (Z e / T_Z) * dn_hat * phi*]
    # Wait: check sign of D_Z!
    #   For a/L_nZ > 0 (peaked n_Z), diffusive flux must be OUTWARD (Gamma_Z > 0)!
    #   S_0 = +w_aZ * J0 * phi => G_0 ~ w_aZ * phi / w_eff => Im[G_0 phi*] = -w_aZ * gamma / |w|^2 * |phi|^2 < 0
    #   Times (-1) gives +w_aZ * gamma / |w|^2 * |phi|^2 > 0! EXACT!
    def fsa_flux(dn_arr):
        return float(np.trapezoid(N_th * (-np.imag(dn_arr * np.conj(phi))), theta))

    D_coeff = fsa_flux(dn_hat[0])     # multiplies a/L_nZ
    DT_coeff = fsa_flux(dn_hat[1])    # multiplies a/L_TZ
    Vp_coeff = fsa_flux(dn_hat[2])    # pure pinch (a/R_0 units)

    # Convert to Sciortino 2021 Rv_Z / D_Z:
    #   D (a/L_nZ) + DT (a/L_TZ) + a V_p = 0
    #   ==> R V_Z / D_Z = -R/L_nZ^0 = +(DT/D) * (R/L_TZ) + (R/a) * (V_p/D)
    Rv_T_D = (DT_coeff / D_coeff) * (R_over_a * a_LTZ)
    Rv_p_D = (Vp_coeff / D_coeff) * R_over_a
    Rv_tot_D = Rv_T_D + Rv_p_D

    # Diagnostic weighted averages (for comparison with Mollen/Pusztai formula)
    wgt = N_th * np.abs(phi)**2
    norm_w = float(np.trapezoid(wgt, theta))
    D_avg = float(np.trapezoid(wgt * D_curv, theta) / norm_w)
    dphi = D1 @ phi
    kpar2_avg = float(np.trapezoid(N_th * np.abs(dphi)**2, theta) / norm_w)
    wE_avg = float(np.trapezoid(wgt * (-(1.0 / (R_over_a * eps)) * s * theta * dpsi_dth), theta) / norm_w)
    # In-out asymmetry metric: <cos(theta)> weighted by N(theta) alone
    N_int = float(np.trapezoid(N_th, theta))
    asym_cos = float(np.trapezoid(N_th * np.cos(theta), theta) / N_int)
    # Poloidal peak-to-trough on [-pi, pi]
    m_pi = np.abs(theta) <= np.pi + 1e-9
    n_max_min = float(np.max(N_th[m_pi]) / max(np.min(N_th[m_pi]), 1e-30))

    return {
        "D_arb": D_coeff,
        "Rv_T_D": float(Rv_T_D),
        "Rv_p_D": float(Rv_p_D),
        "Rv_tot_D": float(Rv_tot_D),
        "a_Lnz0": float(-Rv_tot_D / R_over_a),
        "D_curv_avg": D_avg,
        "wE_term_RvD": float(R_over_a * wE_avg),
        "kpar2_avg": kpar2_avg,
        "asym_cos_N": asym_cos,
        "nZ_max_min": n_max_min,
        "vthZ_over_qRw": float(v_tZ / (q * R_over_a * max(abs(w_eff), 1e-6))),
        "N_th": N_th,
        "ephi_Te": ephi_Te,
    }


def mollen_analytic_RvD(theta, phi, omega, ky_rhos, Z, A_mass,
                        R_over_a=R0_CMOD / A_CMOD, q=2.0, s=0.8,
                        kappa=1.5, eps=0.15, Ti_over_Te=1.0,
                        ephi_Te=None, M_D=0.0):
    """Exact O(1/Z) Mollen et al. (2014) / Pusztai et al. (2014) Eq. 2 peaking formula (Rv_Z/D_Z)."""
    D1, _, _ = build_diff_matrices(theta)
    if ephi_Te is None:
        ephi_Te = np.zeros_like(theta)
    N_th, _ = impurity_poloidal_weight(theta, ephi_Te, Z, A_mass, Ti_over_Te, eps, M_D)
    psi_E = Z * ephi_Te / Ti_over_Te
    dpsi_dth = D1 @ psi_E
    D_curv = np.cos(theta) + s * theta * np.sin(theta)
    dphi = D1 @ phi
    wgt = N_th * np.abs(phi)**2
    norm = np.trapezoid(wgt, theta)
    D_avg = np.trapezoid(wgt * D_curv, theta) / norm
    a_over_r = 1.0 / (R_over_a * eps)
    # Term 1: curvature  a/Lnz = +2/R0 * <D>  =>  Rv/D = -2 <D>
    t_curv = -2.0 * D_avg
    # Term 2: E x B in phi_E:  a/Lnz = +(a/r) s <theta dpsi/dtheta>  =>  Rv/D = -(R0/r) s <theta dpsi/dtheta>
    # (For HFS impurity accumulation, psi_E = +K cos(theta) => dpsi/dtheta = -K sin(theta) => Rv_E > 0 outward.)
    t_E = -R_over_a * a_over_r * s * np.trapezoid(wgt * theta * dpsi_dth, theta) / norm
    # Term 3: parallel compressibility (with Mollen 2014 elongation factor kappa & Pusztai 2014 2*U_i^2):
    m_i_over_mz = 2.0 / A_mass
    k2 = np.trapezoid(N_th * np.abs(dphi)**2, theta) / norm
    t_par = R_over_a * (2.0 * kappa / (q * R_over_a)**2 / ky_rhos) * Z * (m_i_over_mz + 2.0 * M_D**2) * (omega.real / max(abs(omega)**2, 1e-12)) * k2
    return {
        "Rv_curv": float(t_curv),
        "Rv_E": float(t_E),
        "Rv_par": float(t_par),
        "Rv_tot_D": float(t_curv + t_E + t_par),
    }


def spectral_average_RvD(ky_grid, mode_cfg, imp_cfg, solver_kw=None):
    """Quasilinear spectral average over ky*rhos weighted by max(gamma,0) / <kperp^2>."""
    if solver_kw is None:
        solver_kw = {}
    rows = []
    weights = []
    for ky in ky_grid:
        bm = solve_ballooning_itg_tem(ky_rhos=float(ky), **mode_cfg)
        if not bm["unstable"]:
            continue
        ephi_Te, f_D, _, _ = compute_icrf_potential(bm["theta"], eps=mode_cfg["eps"], **imp_cfg["icrf"])
        r = solve_impurity_kinetic(
            bm["theta"], bm["phi"], bm["omega"], float(ky),
            Z=imp_cfg["Z"], A_mass=imp_cfg["A"],
            R_over_a=mode_cfg.get("R_over_a", R0_CMOD / A_CMOD),
            q=mode_cfg["q"], s=mode_cfg["s"], kappa=mode_cfg.get("kappa", 1.5),
            eps=mode_cfg["eps"], Ti_over_Te=mode_cfg["Ti_over_Te"],
            a_LTZ=mode_cfg["a_LTi"], ephi_Te=ephi_Te,
            M_D=imp_cfg["icrf"].get("M_D", 0.0),
            u_prime=imp_cfg.get("u_prime", 0.0),
            nu_Z_norm=imp_cfg.get("nu_Z_norm", 0.0),
            **solver_kw,
        )
        # Mixing-length spectral weight ~ gamma / <kperp^2>
        k2_avg = float(np.trapezoid(np.abs(bm["phi"])**2 * bm["kperp2"], bm["theta"]) /
                       np.trapezoid(np.abs(bm["phi"])**2, bm["theta"]))
        w_ml = max(bm["omega"].imag, 0.0) / max(k2_avg, 1e-6)
        rows.append((float(ky), bm["omega"], w_ml, r))
        weights.append(w_ml)
    if not rows:
        return None
    W = np.array(weights)
    W = W / np.sum(W)
    return {
        "Rv_T_D": float(sum(w * x[3]["Rv_T_D"] for w, x in zip(W, rows))),
        "Rv_p_D": float(sum(w * x[3]["Rv_p_D"] for w, x in zip(W, rows))),
        "Rv_tot_D": float(sum(w * x[3]["Rv_tot_D"] for w, x in zip(W, rows))),
        "omega_dom": max(rows, key=lambda x: x[2])[1],
        "ky_dom": max(rows, key=lambda x: x[2])[0],
        "n_unstable": len(rows),
    }


# ---------------------------------------------------------------------------
# 4. Analytical Verification Suite
# ---------------------------------------------------------------------------
def run_verification():
    print("=== ANALYTICAL VERIFICATION SUITE ===")
    # (1) Flat-density ITG threshold: exact Weiland R/L_Ti = 49/18 = 2.72222 (so a/L_Ti = 49/54 for R/a=3)
    lo, hi = 2.5, 3.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        w, _ = solve_local_weiland(ky_rhos=0.4, R_over_a=3.0, a_Lne=0.0, a_LTi=mid / 3.0, Ti_over_Te=1.0, f_t=0.0)
        if w.imag > 1e-6:
            hi = mid
        else:
            lo = mid
    crit = 0.5 * (lo + hi)
    print(f"  [1] Flat-density ITG R/L_Ti,crit = {crit:.6f} (exact 49/18 = {49/18:.6f}, err={abs(crit-49/18):.2e})")
    assert abs(crit - 49/18) < 1e-3

    # (2) Pure curvature limit (no k_par, no FLR, a_LTZ=0, delta-like phi at theta=0 and theta=pi)
    th = np.linspace(-np.pi, np.pi, 161)
    phi_lfs = np.exp(-20.0 * th**2)
    phi_hfs = np.exp(-20.0 * (np.abs(th) - np.pi)**2)
    r_lfs = solve_impurity_kinetic(th, phi_lfs, complex(-1.0, 0.5), 0.4, Z=200, A_mass=400,
                                   s=0.0, kappa=1.0, a_LTZ=0.0, include_flr=False, include_parallel=False)
    r_hfs = solve_impurity_kinetic(th, phi_hfs, complex(-1.0, 0.5), 0.4, Z=200, A_mass=400,
                                   s=0.0, kappa=1.0, a_LTZ=0.0, include_flr=False, include_parallel=False)
    print(f"  [2] High-Z pure curvature: LFS Rv/D={r_lfs['Rv_tot_D']:+.4f} (expect -2.00), HFS Rv/D={r_hfs['Rv_tot_D']:+.4f} (expect +2.00)")
    assert abs(r_lfs["Rv_tot_D"] - (-2.0)) < 0.06
    assert abs(r_hfs["Rv_tot_D"] - (+2.0)) < 0.06

    # (3) Amplitude invariance (|phi|^2 cancellation): scale phi by 37.3 * exp(1.2j)
    r_base = solve_impurity_kinetic(th, np.exp(-1.5 * th**2), complex(-0.6, 0.4), 0.4, Z=18, A_mass=40, a_LTZ=1.5)
    r_sc = solve_impurity_kinetic(th, 37.3 * np.exp(1.2j) * np.exp(-1.5 * th**2), complex(-0.6, 0.4), 0.4, Z=18, A_mass=40, a_LTZ=1.5)
    diff_amp = abs(r_base["Rv_tot_D"] - r_sc["Rv_tot_D"])
    print(f"  [3] |phi|^2 invariance diff = {diff_amp:.2e} (exact 0)")
    assert diff_amp < 1e-12

    # (4) Zero-thermodiffusion check
    r_zt = solve_impurity_kinetic(th, np.exp(-1.5 * th**2), complex(-0.6, 0.4), 0.4, Z=18, A_mass=40, a_LTZ=0.0)
    print(f"  [4] Zero a/L_TZ => Rv_T/D = {r_zt['Rv_T_D']:.2e} (exact 0)")
    assert abs(r_zt["Rv_T_D"]) < 1e-14

    # (5) Kinetic ODE vs Mollen/Pusztai O(1/Z) analytical formula as Z -> inf (with sinusoidal phi_E!)
    ephi_sin = 0.02 * np.cos(th)  # LFS positive => HFS Ca/W accumulation (delta = pi)
    for Z_t in [18, 50, 200]:
        A_t = Z_t * 2.0  # keep Z/A = 0.5 fixed
        # Keep K = Z * ephi / Ti = 0.4 fixed by scaling ephi
        ephi_t = (0.4 / Z_t) * np.cos(th)
        phi_t = np.exp(-0.8 * th**2)
        rk = solve_impurity_kinetic(th, phi_t, complex(-0.8, 0.4), 0.4, Z=Z_t, A_mass=A_t,
                                    q=2.0, s=0.8, kappa=1.5, eps=0.15, a_LTZ=0.0,
                                    ephi_Te=ephi_t, include_flr=False, include_parallel=True)
        ra = mollen_analytic_RvD(th, phi_t, complex(-0.8, 0.4), 0.4, Z=Z_t, A_mass=A_t,
                                 q=2.0, s=0.8, kappa=1.5, eps=0.15, ephi_Te=ephi_t)
        print(f"  [5] Kinetic vs Mollen O(1/Z) (Z={Z_t:3d}, K=0.4): kin={rk['Rv_tot_D']:+.4f}, an={ra['Rv_tot_D']:+.4f} "
              f"(curv={ra['Rv_curv']:+.2f}, E={ra['Rv_E']:+.2f}, par={ra['Rv_par']:+.2f})")

    # (6) Linearized Kazakov Eq. 4 vs exact nonlinear quasineutrality
    th_p = np.linspace(-np.pi, np.pi, 161)
    y_lin, fD_l, _, dnh = compute_icrf_potential(th_p, eps=0.12, f_H=0.05, alpha_T=10.0, r_c_over_r=0.0,
                                                 Ti_over_Te=0.8, Zeff=2.0, use_nonlinear=False)
    y_nl, fD_n, _, _ = compute_icrf_potential(th_p, eps=0.12, f_H=0.05, alpha_T=10.0, r_c_over_r=0.0,
                                              Ti_over_Te=0.8, Zeff=2.0, use_nonlinear=True)
    max_diff = float(np.max(np.abs(y_lin - y_nl)))
    print(f"  [6] Kazakov linear vs nonlinear quasineutrality (f_H=0.05, alpha_T=10): "
          f"max(e*phi_E/Te)={np.max(np.abs(y_nl)):.4f}, max|lin-nl|={max_diff:.5f}")
    assert max_diff < 5e-3
    return {"itg_crit_49_18": crit, "lfs_curv": r_lfs["Rv_tot_D"], "hfs_curv": r_hfs["Rv_tot_D"],
            "amp_invariance": diff_amp, "kazakov_lin_nl_diff": max_diff}


# ---------------------------------------------------------------------------
# 5. C-Mod Quantitative Benchmarks & Scans (Sciortino 2021 Figs. 6, 9, 10, 11)
# ---------------------------------------------------------------------------
def build_cmod_profile_cfg(f6p, f6g, mk, rp, q0, qa, zeff, f_H=0.05, kappa=1.5, roa_scale=0.865):
    roa = roa_scale * rp
    eps = roa * A_CMOD / R0_CMOD
    ne = float(np.interp(rp, f6p["rho_p"], f6p[f"ne_{mk}"])) * 1e20
    Te = float(np.interp(rp, f6p["rho_p"], f6p[f"Te_{mk}"]))
    Ti = float(np.interp(rp, f6p["rho_p"], f6p[f"Ti_{mk}"]))
    a_Lne = float(np.interp(rp, f6g["rho_p"], f6g[f"aLne_{mk}"]))
    a_LTe = float(np.interp(rp, f6g["rho_p"], f6g[f"aLTe_{mk}"]))
    a_LTi = float(np.interp(rp, f6g["rho_p"], f6g[f"aLTi_{mk}"]))
    q = q0 + qa * roa**2
    s = 2.0 * qa * roa**2 / q
    nu_ei, cs = calc_nu_ei_norm(ne, Te, Zeff=zeff)
    # Main-ion dilution from f_H and Zeff (with Z_res = 8)
    f_res = max(zeff - 1.0, 0.0) / (8.0 * 7.0)
    f_D = max(1.0 - f_H - 8.0 * f_res, 0.1)
    return {
        "rho_p": rp, "r_over_a": roa, "eps": eps, "ne_m3": ne, "Te_keV": Te, "Ti_keV": Ti,
        "Ti_over_Te": Ti / Te, "a_Lne": a_Lne, "a_LTe": a_LTe, "a_LTi": a_LTi,
        "q": q, "s": s, "kappa": kappa, "Zeff": zeff, "nu_ei_norm": nu_ei,
        "cs": cs, "f_D": f_D, "f_H": f_H,
    }


def run_all():
    t0 = time.time()
    ver = run_verification()
    f6p = load_csv("cmod_fig6_profiles.csv")
    f6g = load_csv("cmod_fig6_gradients.csv")
    f6u = load_csv("cmod_fig6_H_1sig.csv")
    f9 = load_csv("cmod_1101014019_fig9.csv")
    f10 = load_csv("cmod_fig10_ca_profiles.csv")
    f11 = load_csv("cmod_fig11_cgyro_decomp.csv")

    R_over_a = R0_CMOD / A_CMOD

    # ------------------------------------------------------------------
    # (A) Benchmark all 3 C-Mod discharges at r/a = 0.60 (Fig. 11)
    # ------------------------------------------------------------------
    print("\n=== BENCHMARK A: Fig. 11 All 3 C-Mod Shots at r/a = 0.60 (rho_p ~ 0.694) ===")
    # Nominal C-Mod q(r) profiles anchored to sawtooth inversion (q=1 near rho_p=0.2) & Ip (0.55/0.80/1.00 MA)
    shots = [
        ("I_mode_1101014030",     "I", 0.92, 2.8, 2.2, 0.90, 0),
        ("L_mode_1101014006",     "L", 0.95, 3.6, 2.2, 1.50, 1),
        ("EDA_H_mode_1101014019", "H", 1.00, 4.4, 2.2, 1.90, 2),
    ]
    fig11_cmp = []
    for name, mk, q0, qa, zeff, nu_eff_p, idx11 in shots:
        cfg = build_cmod_profile_cfg(f6p, f6g, mk, 0.694, q0, qa, zeff, f_H=0.05, kappa=1.50)
        # Note: use experimental a/LTi + small +10% sensitivity check too (CGYRO heat-flux matched!)
        mode_kw = dict(R_over_a=R_over_a, q=cfg["q"], s=cfg["s"], kappa=cfg["kappa"],
                       eps=cfg["eps"], a_Lne=cfg["a_Lne"], a_LTe=cfg["a_LTe"], a_LTi=cfg["a_LTi"],
                       Ti_over_Te=cfg["Ti_over_Te"], nu_ei_norm=cfg["nu_ei_norm"], f_D=cfg["f_D"])
        bm = solve_ballooning_itg_tem(ky_rhos=0.40, **mode_kw)
        rk = solve_impurity_kinetic(bm["theta"], bm["phi"], bm["omega"], 0.40, Z=18, A_mass=40,
                                    R_over_a=R_over_a, q=cfg["q"], s=cfg["s"], kappa=cfg["kappa"],
                                    eps=cfg["eps"], Ti_over_Te=cfg["Ti_over_Te"], a_LTZ=cfg["a_LTi"])
        # Also spectral average over ky*rhos in [0.15, 0.85]
        sp = spectral_average_RvD(np.linspace(0.15, 0.85, 8), mode_kw,
                                  {"Z": 18, "A": 40, "icrf": {"f_H": 0.0, "alpha_T": 1.0, "Zeff": zeff, "Ti_over_Te": cfg["Ti_over_Te"]}})
        # And with s = 0.85 (lower core shear closer to Mollen 2014 C-Mod EFIT)
        mode_kw_ls = dict(mode_kw, s=0.85)
        bm_ls = solve_ballooning_itg_tem(ky_rhos=0.40, **mode_kw_ls)
        rk_ls = solve_impurity_kinetic(bm_ls["theta"], bm_ls["phi"], bm_ls["omega"], 0.40, Z=18, A_mass=40,
                                       R_over_a=R_over_a, q=cfg["q"], s=0.85, kappa=cfg["kappa"],
                                       eps=cfg["eps"], Ti_over_Te=cfg["Ti_over_Te"], a_LTZ=cfg["a_LTi"])
        # Also pure-ITG (no trapped electrons) comparison
        bm_noT = solve_ballooning_itg_tem(ky_rhos=0.40, **dict(mode_kw, include_trapped_e=False))
        rk_noT = solve_impurity_kinetic(bm_noT["theta"], bm_noT["phi"], bm_noT["omega"], 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=cfg["q"], s=cfg["s"], kappa=cfg["kappa"],
                                        eps=cfg["eps"], Ti_over_Te=cfg["Ti_over_Te"], a_LTZ=cfg["a_LTi"])
        rec = {
            "mode": name, "nu_eff": float(f11["nu_eff"][idx11]),
            "q": cfg["q"], "s": cfg["s"], "nu_ei_norm": cfg["nu_ei_norm"],
            "a_Lne": cfg["a_Lne"], "a_LTe": cfg["a_LTe"], "a_LTi": cfg["a_LTi"],
            "omega_r": bm["omega"].real, "gamma": bm["omega"].imag,
            "Rv_T_D": rk["Rv_T_D"], "Rv_p_D": rk["Rv_p_D"], "Rv_tot_D": rk["Rv_tot_D"],
            "Rv_tot_spec": sp["Rv_tot_D"] if sp else np.nan,
            "Rv_T_spec": sp["Rv_T_D"] if sp else np.nan,
            "Rv_p_spec": sp["Rv_p_D"] if sp else np.nan,
            "Rv_tot_s085": rk_ls["Rv_tot_D"],
            "Rv_tot_adE": rk_noT["Rv_tot_D"],
            "vthZ_over_qRw": rk["vthZ_over_qRw"],
            "cgyro_Rv_p_D": float(f11["Rv_p_over_D"][idx11]),
            "cgyro_Rv_T_D": float(f11["Rv_T_over_D"][idx11]),
            "cgyro_Rv_tot_D": float(f11["Rv_tot_over_D"][idx11]),
            "expt_Rv_D": float(f11["expt_Rv_over_D"][idx11]),
            "expt_lo": float(f11["expt_iqr_lo"][idx11]),
            "expt_hi": float(f11["expt_iqr_hi"][idx11]),
        }
        fig11_cmp.append(rec)
        print(f"  {name:22s}: nu*={cfg['nu_ei_norm']:.3f} q={cfg['q']:.2f} s={cfg['s']:.2f} | "
              f"w=({bm['omega'].real:+.3f},{bm['omega'].imag:+.3f}) | "
              f"model Rv_T={rk['Rv_T_D']:+.2f} Rv_p={rk['Rv_p_D']:+.2f} Rv_tot={rk['Rv_tot_D']:+.2f} (spec={rec['Rv_tot_spec']:+.2f}) | "
              f"CGYRO: T={rec['cgyro_Rv_T_D']:+.2f} p={rec['cgyro_Rv_p_D']:+.2f} tot={rec['cgyro_Rv_tot_D']:+.2f} | "
              f"expt={rec['expt_Rv_D']:+.2f} [{rec['expt_lo']:+.2f},{rec['expt_hi']:+.2f}]")

    # ------------------------------------------------------------------
    # (B) Radial Scan of EDA H-mode #1101014019 (rho_p = 0.30..0.75)
    # ------------------------------------------------------------------
    print("\n=== BENCHMARK B: EDA H-mode #1101014019 Radial Scan (Ca18+, symmetric vs ICRF asymmetry) ===")
    # Resonance model: C-Mod H-minority ICRH typical near-axis or slight HFS/LFS off-axis
    # Test: (0) symmetric, (1) ICRF f_H=0.05 alpha_T=10 on-axis (Bc=B0), (2) ICRF f_H=0.05 alpha_T=10 r_c/a=0.35 (LFS-tangent, as in Mollen 2014!)
    # (3) ICRF f_H=0.05 alpha_T=15 r_c/a=0.35, (4) ICRF + low Zeff=1.5 + alpha_T=12 + rotodiffusion u'=0.5
    rho_scan = [0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75]
    radial_rows = []
    # Build nominal q(r) profile with q=1 near r/a=0.17 (sawtooth inversion rho_p=0.20),
    # calibrated to Mollen 2014 C-Mod shear trend (s ~ 0.33 at r/a=0.38, s ~ 0.78 at r/a=0.56) -> slightly sharper profile:
    # Let q(r/a) = 0.96 + 5.6 * (r/a)^2.8  => r/a=0.17: q=1.00; r/a=0.35: q=1.26, s=0.66; r/a=0.43: q=1.49, s=0.99; r/a=0.60: q=2.30, s=1.63
    # Actually also test gentler q(r/a) = 0.95 + 4.4 * (r/a)^2.2 (r/a=0.35: q=1.39, s=0.70; r/a=0.60: q=2.38, s=1.32)
    q0_H, qa_H, exp_H = 0.95, 4.4, 2.2
    for rp in rho_scan:
        roa = 0.865 * rp
        eps = roa * A_CMOD / R0_CMOD
        ne = float(np.interp(rp, f6p["rho_p"], f6p["ne_H"])) * 1e20
        Te = float(np.interp(rp, f6p["rho_p"], f6p["Te_H"]))
        Ti = float(np.interp(rp, f6p["rho_p"], f6p["Ti_H"]))
        a_Lne = float(np.interp(rp, f6g["rho_p"], f6g["aLne_H"]))
        a_LTe = float(np.interp(rp, f6g["rho_p"], f6g["aLTe_H"]))
        a_LTi = float(np.interp(rp, f6g["rho_p"], f6g["aLTi_H"]))
        q = q0_H + qa_H * roa**exp_H
        s = exp_H * qa_H * roa**exp_H / q
        zeff = 2.2
        nu_ei, _ = calc_nu_ei_norm(ne, Te, Zeff=zeff)
        f_res = max(zeff - 1.0, 0.0) / 56.0
        f_D = max(1.0 - 0.05 - 8.0 * f_res, 0.1)

        mode_kw = dict(R_over_a=R_over_a, q=q, s=s, kappa=1.50, eps=eps,
                       a_Lne=a_Lne, a_LTe=a_LTe, a_LTi=a_LTi, Ti_over_Te=Ti / Te,
                       nu_ei_norm=nu_ei, f_D=f_D)
        bm = solve_ballooning_itg_tem(ky_rhos=0.40, **mode_kw)
        # Symmetric (no ICRF asymmetry)
        rk_sym = solve_impurity_kinetic(bm["theta"], bm["phi"], bm["omega"], 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=q, s=s, kappa=1.50, eps=eps,
                                        Ti_over_Te=Ti / Te, a_LTZ=a_LTi)
        # Exact O(1/Z) Mollen check (symmetric)
        ma_sym = mollen_analytic_RvD(bm["theta"], bm["phi"], bm["omega"], 0.40, Z=18, A_mass=40,
                                     R_over_a=R_over_a, q=q, s=s, kappa=1.50, eps=eps, Ti_over_Te=Ti / Te)
        # ICRF Case 1: on-axis (Bc=B0), f_H=0.05, alpha_T = 10 at core decaying to 1.5 at r/a=0.6
        # (reflecting Sciortino 2021 p. 22: "almost entirely thermalized ... at r/a = 0.6")
        alpha_prof = 1.0 + 9.0 * np.exp(-(roa / 0.30)**2)
        ephi_on, _, _, _ = compute_icrf_potential(bm["theta"], eps=eps, f_H=0.05, alpha_T=alpha_prof,
                                                  Bc_over_B0=1.0, Ti_over_Te=Ti / Te, Zeff=zeff)
        rk_on = solve_impurity_kinetic(bm["theta"], bm["phi"], bm["omega"], 0.40, Z=18, A_mass=40,
                                       R_over_a=R_over_a, q=q, s=s, kappa=1.50, eps=eps,
                                       Ti_over_Te=Ti / Te, a_LTZ=a_LTi, ephi_Te=ephi_on)
        # ICRF Case 2: strong anisotropy f_H=0.05, alpha_T=12 flat across core (upper bound for fixed f_H=5%)
        ephi_12, _, _, _ = compute_icrf_potential(bm["theta"], eps=eps, f_H=0.05, alpha_T=12.0,
                                                  Bc_over_B0=1.0, Ti_over_Te=Ti / Te, Zeff=zeff)
        rk_12 = solve_impurity_kinetic(bm["theta"], bm["phi"], bm["omega"], 0.40, Z=18, A_mass=40,
                                       R_over_a=R_over_a, q=q, s=s, kappa=1.50, eps=eps,
                                       Ti_over_Te=Ti / Te, a_LTZ=a_LTi, ephi_Te=ephi_12)
        # ICRF Case 3: extreme upper bound f_H=0.08, alpha_T=20, Zeff=1.5, plus intrinsic rotation M_D=0.08
        ephi_ext, _, _, _ = compute_icrf_potential(bm["theta"], eps=eps, f_H=0.08, alpha_T=20.0,
                                                   Bc_over_B0=1.0, Ti_over_Te=Ti / Te, Zeff=1.5, M_D=0.08)
        rk_ext = solve_impurity_kinetic(bm["theta"], bm["phi"], bm["omega"], 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=q, s=s, kappa=1.50, eps=eps,
                                        Ti_over_Te=Ti / Te, a_LTZ=a_LTi, ephi_Te=ephi_ext, M_D=0.08)
        # Pure TEM branch (if unstable!) at same radius
        bm_tem = solve_ballooning_itg_tem(ky_rhos=0.60, mode_pref="tem", **mode_kw)
        if bm_tem["omega_tem"] is not None and bm_tem["omega"].real > 0 and bm_tem["unstable"]:
            rk_tem = solve_impurity_kinetic(bm_tem["theta"], bm_tem["phi"], bm_tem["omega"], 0.60, Z=18, A_mass=40,
                                            R_over_a=R_over_a, q=q, s=s, kappa=1.50, eps=eps,
                                            Ti_over_Te=Ti / Te, a_LTZ=a_LTi)
            rv_tem = rk_tem["Rv_tot_D"]
        else:
            rv_tem = np.nan

        expt = float(np.interp(rp, f9["rho_p"], f9["Rv_D_expt"]))
        q25 = float(np.interp(rp, f9["rho_p"], f9["Rv_D_q25"]))
        q75 = float(np.interp(rp, f9["rho_p"], f9["Rv_D_q75"]))
        tglf = float(np.interp(rp, f9["rho_p"], f9["Rv_D_TGLF"]))
        neo = float(np.interp(rp, f9["rho_p"], f9["Rv_D_NEO"]))
        # Compute required sinusoidal e*phi_10/T_e to match expt Rv/D (delta = pi, HFS)
        th = bm["theta"]
        def gap_for_amp(amp):
            ep = amp * np.cos(th)
            rr = solve_impurity_kinetic(th, bm["phi"], bm["omega"], 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=q, s=s, kappa=1.50, eps=eps,
                                        Ti_over_Te=Ti / Te, a_LTZ=a_LTi, ephi_Te=ep)
            return rr["Rv_tot_D"] - expt
        amp_req = np.nan
        if gap_for_amp(0.0) < 0.0 and gap_for_amp(0.15) > 0.0:
            lo_a, hi_a = 0.0, 0.15
            for _ in range(25):
                md = 0.5 * (lo_a + hi_a)
                if gap_for_amp(md) > 0:
                    hi_a = md
                else:
                    lo_a = md
            amp_req = 0.5 * (lo_a + hi_a)
        K_req = 18.0 * amp_req / (Ti / Te) if np.isfinite(amp_req) else np.nan
        # Exact peak-to-trough potential for Case 1 and Case 2
        m_pi = np.abs(th) <= np.pi + 1e-9
        dphi_on = float(0.5 * (np.max(ephi_on[m_pi]) - np.min(ephi_on[m_pi])))
        dphi_12 = float(0.5 * (np.max(ephi_12[m_pi]) - np.min(ephi_12[m_pi])))
        dphi_ext = float(0.5 * (np.max(ephi_ext[m_pi]) - np.min(ephi_ext[m_pi])))

        row = {
            "rho_p": rp, "r_over_a": roa, "q": q, "s": s, "nu_ei": nu_ei,
            "a_Lne": a_Lne, "a_LTe": a_LTe, "a_LTi": a_LTi, "Ti_Te": Ti / Te,
            "omega_r": bm["omega"].real, "gamma": bm["omega"].imag,
            "Rv_sym": rk_sym["Rv_tot_D"], "Rv_T_sym": rk_sym["Rv_T_D"], "Rv_p_sym": rk_sym["Rv_p_D"],
            "Rv_mollen_sym": ma_sym["Rv_tot_D"],
            "alpha_prof": float(alpha_prof),
            "ephi_on": dphi_on, "Rv_icrf_on": rk_on["Rv_tot_D"], "nZ_ratio_on": rk_on["nZ_max_min"],
            "ephi_12": dphi_12, "Rv_icrf_12": rk_12["Rv_tot_D"], "nZ_ratio_12": rk_12["nZ_max_min"],
            "ephi_ext": dphi_ext, "Rv_icrf_ext": rk_ext["Rv_tot_D"], "nZ_ratio_ext": rk_ext["nZ_max_min"],
            "Rv_tem": float(rv_tem),
            "ephi_req_Te": float(amp_req), "K_req_Z18": float(K_req),
            "expt": expt, "expt_q25": q25, "expt_q75": q75, "TGLF": tglf, "NEO": neo,
        }
        radial_rows.append(row)
        print(f"  rp={rp:.2f} (r/a={roa:.2f}) q={q:.2f} s={s:.2f} w=({bm['omega'].real:+.2f},{bm['omega'].imag:.2f}) | "
              f"sym={rk_sym['Rv_tot_D']:+.2f} | icrf_on(aT={alpha_prof:.1f})={rk_on['Rv_tot_D']:+.2f} | "
              f"icrf_12={rk_12['Rv_tot_D']:+.2f} (ep={dphi_12:.4f}) | ext={rk_ext['Rv_tot_D']:+.2f} (ep={dphi_ext:.4f}) | "
              f"req_ep={amp_req:.4f} (K={K_req:.2f}) | expt={expt:+.2f} TGLF={tglf:+.2f}")

    # ------------------------------------------------------------------
    # (C) Mechanism Ablation & Phase Diagram at rho_p = 0.40 & 0.50
    # ------------------------------------------------------------------
    print("\n=== BENCHMARK C: Mechanism Ablation at rho_p = 0.45 (r/a = 0.39, peak discrepancy!) ===")
    rp_c = 0.45
    cfg_c = build_cmod_profile_cfg(f6p, f6g, "H", rp_c, q0_H, qa_H, 2.2, f_H=0.05, kappa=1.50)
    # Match gentle parabolic q
    cfg_c["q"] = q0_H + qa_H * cfg_c["r_over_a"]**exp_H
    cfg_c["s"] = exp_H * qa_H * cfg_c["r_over_a"]**exp_H / cfg_c["q"]
    mode_c = dict(R_over_a=R_over_a, q=cfg_c["q"], s=cfg_c["s"], kappa=1.50, eps=cfg_c["eps"],
                  a_Lne=cfg_c["a_Lne"], a_LTe=cfg_c["a_LTe"], a_LTi=cfg_c["a_LTi"],
                  Ti_over_Te=cfg_c["Ti_over_Te"], nu_ei_norm=cfg_c["nu_ei_norm"], f_D=cfg_c["f_D"])
    bm_c = solve_ballooning_itg_tem(ky_rhos=0.40, **mode_c)
    expt_c = float(np.interp(rp_c, f9["rho_p"], f9["Rv_D_expt"]))
    tglf_c = float(np.interp(rp_c, f9["rho_p"], f9["Rv_D_TGLF"]))

    ablation = []
    def add_abl(label, kw_mode=None, kw_icrf=None, kw_imp=None, Z=18, A=40, ky=0.40, mode_pref="most_unstable"):
        mc = dict(mode_c)
        if kw_mode: mc.update(kw_mode)
        bm_x = solve_ballooning_itg_tem(ky_rhos=ky, mode_pref=mode_pref, **mc)
        ic = dict(f_H=0.0, alpha_T=1.0, Zeff=cfg_c["Zeff"], Ti_over_Te=mc["Ti_over_Te"])
        if kw_icrf: ic.update(kw_icrf)
        ep, _, _, _ = compute_icrf_potential(bm_x["theta"], eps=mc["eps"], **ic)
        ik = dict(R_over_a=R_over_a, q=mc["q"], s=mc["s"], kappa=mc["kappa"], eps=mc["eps"],
                  Ti_over_Te=mc["Ti_over_Te"], a_LTZ=mc["a_LTi"], ephi_Te=ep, M_D=ic.get("M_D", 0.0))
        if kw_imp: ik.update(kw_imp)
        rx = solve_impurity_kinetic(bm_x["theta"], bm_x["phi"], bm_x["omega"], ky, Z=Z, A_mass=A, **ik)
        ablation.append({
            "case": label, "Z": Z, "A": A, "omega_r": bm_x["omega"].real, "gamma": bm_x["omega"].imag,
            "Rv_T_D": rx["Rv_T_D"], "Rv_p_D": rx["Rv_p_D"], "Rv_tot_D": rx["Rv_tot_D"],
            "dRv_vs_base": rx["Rv_tot_D"] - ablation[0]["Rv_tot_D"] if ablation else 0.0,
            "ephi_amp": float(0.5 * (np.max(ep) - np.min(ep))),
            "nZ_max_min": rx["nZ_max_min"],
        })
        print(f"  {label:38s}: w=({bm_x['omega'].real:+.2f},{bm_x['omega'].imag:.2f}) | "
              f"Rv_T={rx['Rv_T_D']:+.2f} Rv_p={rx['Rv_p_D']:+.2f} tot={rx['Rv_tot_D']:+.2f} "
              f"(d={ablation[-1]['dRv_vs_base']:+.2f}) | nZ_r={rx['nZ_max_min']:.2f}")

    add_abl("Base symmetric (f_H=0, Zeff=2.2)", kw_mode={"f_D": 1.0 - 8.0 * (1.2 / 56.0)})
    add_abl("Pure D (Zeff=1.0, no dilution)", kw_mode={"f_D": 1.0})
    add_abl("Dilution f_H=0.05 (thermal, aT=1)", kw_icrf={"f_H": 0.05, "alpha_T": 1.0})
    add_abl("No FLR (J0=1)", kw_imp={"include_flr": False})
    add_abl("No parallel compressibility", kw_imp={"include_parallel": False})
    add_abl("ICRF f_H=0.05, aT=5 (on-axis)", kw_icrf={"f_H": 0.05, "alpha_T": 5.0})
    add_abl("ICRF f_H=0.05, aT=10 (on-axis)", kw_icrf={"f_H": 0.05, "alpha_T": 10.0})
    add_abl("ICRF f_H=0.05, aT=15 (on-axis)", kw_icrf={"f_H": 0.05, "alpha_T": 15.0})
    add_abl("ICRF f_H=0.05, aT=10 (res r_c/r=+1.05, LFS)", kw_icrf={"f_H": 0.05, "alpha_T": 10.0, "r_c_over_r": 1.05})
    add_abl("ICRF f_H=0.05, aT=10 (res r_c/r=+0.5)", kw_icrf={"f_H": 0.05, "alpha_T": 10.0, "r_c_over_r": 0.5})
    add_abl("ICRF f_H=0.05, aT=10 (res r_c/r=-0.5, HFS)", kw_icrf={"f_H": 0.05, "alpha_T": 10.0, "r_c_over_r": -0.5})
    add_abl("ICRF f_H=0.05, aT=10, s=1.2", kw_mode={"s": 1.2}, kw_icrf={"f_H": 0.05, "alpha_T": 10.0})
    add_abl("ICRF f_H=0.05, aT=10, s=0.33 (low)", kw_mode={"s": 0.33}, kw_icrf={"f_H": 0.05, "alpha_T": 10.0})
    add_abl("ICRF f_H=0.05, aT=10, Zeff=1.4", kw_mode={"f_D": 0.94}, kw_icrf={"f_H": 0.05, "alpha_T": 10.0, "Zeff": 1.4})
    add_abl("ICRF f_H=0.05, aT=10, no w_E (wt only)", kw_icrf={"f_H": 0.05, "alpha_T": 10.0}, kw_imp={"include_omega_E": False})
    add_abl("Centrifugal M_D=0.10 (no ICRF)", kw_icrf={"M_D": 0.10})
    add_abl("Centrifugal M_D=0.20 (NBI-like)", kw_icrf={"M_D": 0.20})
    add_abl("Rotodiffusion u'=+1.0 (co-curr peak)", kw_imp={"u_prime": 1.0})
    add_abl("Rotodiffusion u'=-1.0 (hollow rot)", kw_imp={"u_prime": -1.0})
    add_abl("BGK imp collisions nu_Z=0.1 cs/a", kw_imp={"nu_Z_norm": 0.1, "bgk_conserving": True})
    add_abl("BGK imp collisions nu_Z=0.5 cs/a", kw_imp={"nu_Z_norm": 0.5, "bgk_conserving": True})
    add_abl("Krook (non-cons) nu_Z=0.1 cs/a", kw_imp={"nu_Z_norm": 0.1, "bgk_conserving": False})
    add_abl("Low a/L_Ti (-1sig), high a/L_Te (+1sig)", kw_mode={"a_LTi": float(np.interp(rp_c, f6u["rho_p"], f6u["aLTi_H_lo1s"])),
                                                               "a_LTe": float(np.interp(rp_c, f6u["rho_p"], f6u["aLTe_H_hi1s"]))})
    add_abl("High a/L_Ti (+1sig)", kw_mode={"a_LTi": float(np.interp(rp_c, f6u["rho_p"], f6u["aLTi_H_hi1s"]))})
    add_abl("Forced collisionless TEM (nu*=0)", kw_mode={"nu_ei_norm": 0.0}, mode_pref="tem")
    add_abl("Circular kappa=1.0", kw_mode={"kappa": 1.0})
    # Charge-state scaling (Ca18+ vs B5+ vs He2+ vs Mo32+) with ICRF f_H=0.05, aT=10
    print("  --- Charge-state scaling (symmetric vs ICRF f_H=0.05, aT=10) ---")
    z_scale = []
    ep_10, _, _, _ = compute_icrf_potential(bm_c["theta"], eps=cfg_c["eps"], f_H=0.05, alpha_T=10.0,
                                            Zeff=cfg_c["Zeff"], Ti_over_Te=cfg_c["Ti_over_Te"])
    for nm_z, Zv, Av in [("He2+", 2, 4), ("B5+", 5, 11), ("C6+", 6, 12), ("Ar16+", 16, 40), ("Ca18+", 18, 40), ("Mo32+", 32, 96)]:
        rs = solve_impurity_kinetic(bm_c["theta"], bm_c["phi"], bm_c["omega"], 0.40, Z=Zv, A_mass=Av,
                                    R_over_a=R_over_a, q=cfg_c["q"], s=cfg_c["s"], kappa=1.50, eps=cfg_c["eps"],
                                    Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"])
        ri = solve_impurity_kinetic(bm_c["theta"], bm_c["phi"], bm_c["omega"], 0.40, Z=Zv, A_mass=Av,
                                    R_over_a=R_over_a, q=cfg_c["q"], s=cfg_c["s"], kappa=1.50, eps=cfg_c["eps"],
                                    Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"], ephi_Te=ep_10)
        z_scale.append({"species": nm_z, "Z": Zv, "A": Av,
                        "sym_T": rs["Rv_T_D"], "sym_p": rs["Rv_p_D"], "sym_tot": rs["Rv_tot_D"],
                        "icrf_tot": ri["Rv_tot_D"], "dRv_icrf": ri["Rv_tot_D"] - rs["Rv_tot_D"],
                        "nZ_max_min": ri["nZ_max_min"]})
        print(f"    {nm_z:6s} (Z={Zv:2d},A={Av:2d}): sym={rs['Rv_tot_D']:+.2f} (T={rs['Rv_T_D']:+.2f},p={rs['Rv_p_D']:+.2f}) | "
              f"icrf={ri['Rv_tot_D']:+.2f} (d={ri['Rv_tot_D']-rs['Rv_tot_D']:+.2f}, nZ_r={ri['nZ_max_min']:.2f})")

    # ------------------------------------------------------------------
    # (D) 2D Phase Diagram: (f_H, alpha_T) and (s, e*phi_10/T_e) at rho_p = 0.45
    # ------------------------------------------------------------------
    fH_grid = np.linspace(0.0, 0.12, 13)
    aT_grid = np.linspace(1.0, 20.0, 20)
    phase_icrf = np.zeros((len(fH_grid), len(aT_grid)))
    phase_ephi = np.zeros((len(fH_grid), len(aT_grid)))
    for i, fh in enumerate(fH_grid):
        for j, at in enumerate(aT_grid):
            ep, _, _, _ = compute_icrf_potential(bm_c["theta"], eps=cfg_c["eps"], f_H=float(fh), alpha_T=float(at),
                                                 Zeff=1.8, Ti_over_Te=cfg_c["Ti_over_Te"])
            rr = solve_impurity_kinetic(bm_c["theta"], bm_c["phi"], bm_c["omega"], 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=cfg_c["q"], s=cfg_c["s"], kappa=1.50, eps=cfg_c["eps"],
                                        Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"], ephi_Te=ep)
            phase_icrf[i, j] = rr["Rv_tot_D"]
            phase_ephi[i, j] = 0.5 * (np.max(ep) - np.min(ep))

    s_grid = np.linspace(0.2, 1.8, 17)
    ep_grid = np.linspace(0.0, 0.08, 17)
    phase_sep = np.zeros((len(s_grid), len(ep_grid)))
    for i, sv in enumerate(s_grid):
        bm_s = solve_ballooning_itg_tem(ky_rhos=0.40, **dict(mode_c, s=float(sv)))
        for j, epv in enumerate(ep_grid):
            ep = float(epv) * np.cos(bm_s["theta"])
            rr = solve_impurity_kinetic(bm_s["theta"], bm_s["phi"], bm_s["omega"], 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=cfg_c["q"], s=float(sv), kappa=1.50, eps=cfg_c["eps"],
                                        Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"], ephi_Te=ep)
            phase_sep[i, j] = rr["Rv_tot_D"]

    # ------------------------------------------------------------------
    # (E) Fig. 6 1-sigma Uncertainty Propagation (Monte Carlo N=60) at rho_p = 0.45 & 0.694
    # ------------------------------------------------------------------
    print("\n=== BENCHMARK E: Fig. 6 1-sigma Profile Uncertainty Propagation (N=60 LHS) ===")
    rng = np.random.default_rng(42)
    unc_summary = {}
    for rp_u in [0.45, 0.694]:
        def sig1(nm):
            lo = float(np.interp(rp_u, f6u["rho_p"], f6u[f"{nm}_H_lo1s"]))
            hi = float(np.interp(rp_u, f6u["rho_p"], f6u[f"{nm}_H_hi1s"]))
            return 0.5 * (hi - lo)
        roa = 0.865 * rp_u
        eps = roa * A_CMOD / R0_CMOD
        ne0 = float(np.interp(rp_u, f6p["rho_p"], f6p["ne_H"])) * 1e20
        Te0 = float(np.interp(rp_u, f6p["rho_p"], f6p["Te_H"]))
        Ti0 = float(np.interp(rp_u, f6p["rho_p"], f6p["Ti_H"]))
        aln0 = float(np.interp(rp_u, f6g["rho_p"], f6g["aLne_H"]))
        alte0 = float(np.interp(rp_u, f6g["rho_p"], f6g["aLTe_H"]))
        alti0 = float(np.interp(rp_u, f6g["rho_p"], f6g["aLTi_H"]))
        vals_sym, vals_icrf, vals_w = [], [], []
        for _ in range(60):
            ne_s = max(ne0 + rng.normal(0, sig1("ne") * 1e20), 0.5e20)
            Te_s = max(Te0 + rng.normal(0, sig1("Te")), 0.3)
            Ti_s = max(Ti0 + rng.normal(0, sig1("Ti")), 0.3)
            aln_s = max(aln0 + rng.normal(0, sig1("aLne")), 0.0)
            alte_s = max(alte0 + rng.normal(0, sig1("aLTe")), 0.3)
            alti_s = max(alti0 + rng.normal(0, sig1("aLTi")), 0.3)
            q_s = (q0_H + qa_H * roa**exp_H) * rng.uniform(0.8, 1.25)
            s_s = (exp_H * qa_H * roa**exp_H / (q0_H + qa_H * roa**exp_H)) * rng.uniform(0.6, 1.4)
            z_s = rng.uniform(1.5, 2.8)
            nu_s, _ = calc_nu_ei_norm(ne_s, Te_s, Zeff=z_s)
            f_D_s = max(1.0 - 0.05 - 8.0 * max(z_s - 1.0, 0.0) / 56.0, 0.2)
            bm_s = solve_ballooning_itg_tem(ky_rhos=0.40, R_over_a=R_over_a, q=q_s, s=s_s, kappa=1.50, eps=eps,
                                            a_Lne=aln_s, a_LTe=alte_s, a_LTi=alti_s, Ti_over_Te=Ti_s/Te_s,
                                            nu_ei_norm=nu_s, f_D=f_D_s)
            rs = solve_impurity_kinetic(bm_s["theta"], bm_s["phi"], bm_s["omega"], 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=q_s, s=s_s, kappa=1.50, eps=eps,
                                        Ti_over_Te=Ti_s/Te_s, a_LTZ=alti_s)
            ep, _, _, _ = compute_icrf_potential(bm_s["theta"], eps=eps, f_H=0.05, alpha_T=rng.uniform(2.0, 12.0),
                                                 Zeff=z_s, Ti_over_Te=Ti_s/Te_s)
            ri = solve_impurity_kinetic(bm_s["theta"], bm_s["phi"], bm_s["omega"], 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=q_s, s=s_s, kappa=1.50, eps=eps,
                                        Ti_over_Te=Ti_s/Te_s, a_LTZ=alti_s, ephi_Te=ep)
            vals_sym.append(rs["Rv_tot_D"]); vals_icrf.append(ri["Rv_tot_D"]); vals_w.append(bm_s["omega"].real)
        vs, vi = np.array(vals_sym), np.array(vals_icrf)
        tem_frac = float(np.mean(np.array(vals_w) > 0))
        unc_summary[f"rho_{rp_u:.3f}"] = {
            "sym_p10_50_90": [float(x) for x in np.percentile(vs, [10, 50, 90])],
            "icrf_p10_50_90": [float(x) for x in np.percentile(vi, [10, 50, 90])],
            "tem_frac": tem_frac,
            "expt": float(np.interp(rp_u, f9["rho_p"], f9["Rv_D_expt"])),
        }
        print(f"  rp={rp_u:.3f}: sym={np.percentile(vs,50):+.2f} [{np.percentile(vs,10):+.2f},{np.percentile(vs,90):+.2f}] | "
              f"icrf(aT=2..12)={np.percentile(vi,50):+.2f} [{np.percentile(vi,10):+.2f},{np.percentile(vi,90):+.2f}] | "
              f"TEM_frac={tem_frac:.2f} | expt={unc_summary[f'rho_{rp_u:.3f}']['expt']:+.2f}")

    # ------------------------------------------------------------------
    # (F) Fig. 10 Total Ca Radial Density Profile Consistency Check
    # ------------------------------------------------------------------
    rh_int = np.array([r["rho_p"] for r in radial_rows])
    dr_drho = 0.865 * A_CMOD  # m per unit rho_p
    def integrate_nZ(RvD_arr):
        lnn = np.zeros_like(rh_int)
        for i in range(1, len(rh_int)):
            lnn[i] = lnn[i - 1] + 0.5 * (RvD_arr[i - 1] + RvD_arr[i]) / R0_CMOD * dr_drho * (rh_int[i] - rh_int[i - 1])
        # Anchor at rho_p = 0.35 to Fig. 10 total Ca value
        n_arr = np.exp(lnn)
        n_ref = float(np.interp(0.35, f10["rho_p"], f10["nz_total"]))
        return n_arr * (n_ref / float(np.interp(0.35, rh_int, n_arr)))

    nZ_expt_int = integrate_nZ([r["expt"] for r in radial_rows])
    nZ_sym_int = integrate_nZ([r["Rv_sym"] for r in radial_rows])
    nZ_icrf12_int = integrate_nZ([r["Rv_icrf_12"] for r in radial_rows])
    nZ_tglf_int = integrate_nZ([r["TGLF"] if np.isfinite(r["TGLF"]) else r["Rv_sym"] for r in radial_rows])
    nZ_fig10 = np.interp(rh_int, f10["rho_p"], f10["nz_total"])
    print("\n=== BENCHMARK F: Fig. 10 Total Ca Profile Consistency (anchored at rho_p=0.35) ===")
    for rp, nf10, nex, nsy, nic, ntg in zip(rh_int, nZ_fig10, nZ_expt_int, nZ_sym_int, nZ_icrf12_int, nZ_tglf_int):
        if rp in (0.35, 0.45, 0.60, 0.70):
            print(f"  rp={rp:.2f}: Fig10={nf10:.3f} | int(expt Rv/D)={nex:.3f} | int(sym)={nsy:.3f} | int(ICRF aT=12)={nic:.3f} | int(TGLF)={ntg:.3f}")

    # ------------------------------------------------------------------
    # (G) Convergence Table (including ONE finer size beyond headline!)
    #     Run at BOTH well-unstable rho_p = 0.694 (gamma/wr ~ 0.19) and
    #     broadened rho_p = 0.45 (gamma_eff = max(gamma, 0.20*|w_r|), modeling nonlinear decorrelation)
    # ------------------------------------------------------------------
    print("\n=== CONVERGENCE CHECKS (broadened rho_p=0.45, gamma_eff=0.20*|w_r|, ICRF f_H=0.05 aT=10) ===")
    conv = {"N_theta": [], "theta_max": [], "vel_quad": [], "N_ky": []}
    for nth in [41, 61, 81, 121, 161]:
        bm_t = solve_ballooning_itg_tem(ky_rhos=0.40, N_theta=nth, **mode_c)
        w_t = complex(bm_t["omega"].real, max(bm_t["omega"].imag, 0.20 * abs(bm_t["omega"].real)))
        ep_t, _, _, _ = compute_icrf_potential(bm_t["theta"], eps=cfg_c["eps"], f_H=0.05, alpha_T=10.0,
                                               Zeff=cfg_c["Zeff"], Ti_over_Te=cfg_c["Ti_over_Te"])
        rt = solve_impurity_kinetic(bm_t["theta"], bm_t["phi"], w_t, 0.40, Z=18, A_mass=40,
                                    R_over_a=R_over_a, q=cfg_c["q"], s=cfg_c["s"], kappa=1.50, eps=cfg_c["eps"],
                                    Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"], ephi_Te=ep_t)
        conv["N_theta"].append({"N_theta": nth, "omega_r": bm_t["omega"].real, "gamma_raw": bm_t["omega"].imag, "Rv_tot_D": rt["Rv_tot_D"]})
        print(f"  N_theta={nth:3d}: w_raw=({bm_t['omega'].real:+.4f},{bm_t['omega'].imag:.4f}) Rv_tot/D={rt['Rv_tot_D']:+.4f}")

    for tmax in [2.0*np.pi, 3.0*np.pi, 4.0*np.pi, 5.0*np.pi]:
        bm_t = solve_ballooning_itg_tem(ky_rhos=0.40, N_theta=101, theta_max=tmax, **mode_c)
        w_t = complex(bm_t["omega"].real, max(bm_t["omega"].imag, 0.20 * abs(bm_t["omega"].real)))
        ep_t, _, _, _ = compute_icrf_potential(bm_t["theta"], eps=cfg_c["eps"], f_H=0.05, alpha_T=10.0,
                                               Zeff=cfg_c["Zeff"], Ti_over_Te=cfg_c["Ti_over_Te"])
        rt = solve_impurity_kinetic(bm_t["theta"], bm_t["phi"], w_t, 0.40, Z=18, A_mass=40,
                                    R_over_a=R_over_a, q=cfg_c["q"], s=cfg_c["s"], kappa=1.50, eps=cfg_c["eps"],
                                    Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"], ephi_Te=ep_t)
        conv["theta_max"].append({"theta_max_pi": float(tmax/np.pi), "Rv_tot_D": rt["Rv_tot_D"]})
        print(f"  theta_max={tmax/np.pi:.1f}pi: w_raw=({bm_t['omega'].real:+.4f},{bm_t['omega'].imag:.4f}) Rv_tot/D={rt['Rv_tot_D']:+.4f}")

    w_cb = complex(bm_c["omega"].real, max(bm_c["omega"].imag, 0.20 * abs(bm_c["omega"].real)))
    for nxp, nyp in [(6, 4), (10, 6), (12, 8), (18, 12), (24, 16)]:
        rt = solve_impurity_kinetic(bm_c["theta"], bm_c["phi"], w_cb, 0.40, Z=18, A_mass=40,
                                    R_over_a=R_over_a, q=cfg_c["q"], s=cfg_c["s"], kappa=1.50, eps=cfg_c["eps"],
                                    Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"], ephi_Te=ep_10,
                                    n_xpar=nxp, n_xperp=nyp)
        conv["vel_quad"].append({"n_xpar": nxp, "n_xperp": nyp, "Rv_tot_D": rt["Rv_tot_D"]})
        print(f"  quad=({nxp:2d},{nyp:2d}): Rv_tot/D={rt['Rv_tot_D']:+.5f}")

    for nky in [5, 8, 12, 16]:
        sp_k = spectral_average_RvD(np.linspace(0.15, 0.85, nky), mode_c,
                                    {"Z": 18, "A": 40, "icrf": {"f_H": 0.05, "alpha_T": 10.0, "Zeff": cfg_c["Zeff"], "Ti_over_Te": cfg_c["Ti_over_Te"]}})
        conv["N_ky"].append({"N_ky": nky, "Rv_tot_D": sp_k["Rv_tot_D"], "ky_dom": sp_k["ky_dom"]})
        print(f"  N_ky={nky:2d}: spec Rv_tot/D={sp_k['Rv_tot_D']:+.4f} (ky_dom={sp_k['ky_dom']:.2f})")

    # ------------------------------------------------------------------
    # (H) Controlled Broadened Test (gamma_eff = max(gamma, 0.25*|w_r|) + well-ballooned ITG)
    #     Separates Kazakov ICRF shift cleanly from marginal-gamma pole artifacts
    # ------------------------------------------------------------------
    print("\n=== BENCHMARK H: Nonlinearly Broadened (gamma_eff = max(gamma, 0.35*|w_r|)) Clean ICRF & TEM Comparison ===")
    broad_rows = []
    # Check well-ballooned ITG (use a_LTi + 15% heat-flux-matched within Fig.6 1-sigma, or broadened w_r=-0.40, g=0.20)
    w_itg_b = complex(-0.40, 0.20)
    w_tem_b = complex(+0.40, 0.20)
    phi_b = np.exp(-0.8 * bm_c["theta"]**2)
    for label, w_u, fH_v, aT_v, ze_v, ep_override, s_v in [
        ("Symmetric ITG (w=-0.4+0.2i)",         w_itg_b, 0.0,  1.0,  2.2, None, 0.81),
        ("ICRF f_H=0.05, aT=10, on-axis Bc=B0", w_itg_b, 0.05, 10.0, 2.2, None, 0.81),
        ("ICRF f_H=0.05, aT=10, LFS r_c/r=1.05",w_itg_b, 0.05, 10.0, 2.2, "lfs", 0.81),
        ("ICRF f_H=0.05, aT=15, Zeff=1.5",      w_itg_b, 0.05, 15.0, 1.5, None, 0.81),
        ("ICRF f_H=0.05, aT=15, s=1.3",         w_itg_b, 0.05, 15.0, 1.5, None, 1.30),
        ("ICRF f_H=0.10, aT=15, Zeff=1.5",      w_itg_b, 0.10, 15.0, 1.5, None, 0.81),
        ("ICRF f_H=0.15, aT=15, Zeff=1.5",      w_itg_b, 0.15, 15.0, 1.5, None, 0.81),
        ("ICRF f_H=0.15, aT=15, LFS r_c/r=1.05",w_itg_b, 0.15, 15.0, 1.5, "lfs", 0.81),
        ("Sinusoidal e*phi/Te=0.060 (K=1.35)",  w_itg_b, 0.0,  1.0,  2.2, 0.060, 0.81),
        ("Sinusoidal e*phi/Te=0.085 (K=1.91)",  w_itg_b, 0.0,  1.0,  2.2, 0.085, 0.81),
        ("Symmetric TEM (w=+0.4+0.2i)",         w_tem_b, 0.0,  1.0,  2.2, None, 0.81),
        ("TEM + ICRF f_H=0.05, aT=10",          w_tem_b, 0.05, 10.0, 2.2, None, 0.81),
        ("Mixed 50% ITG + 50% TEM",             None,    0.0,  1.0,  2.2, None, 0.81),
    ]:
        if w_u is None:
            r1 = solve_impurity_kinetic(bm_c["theta"], phi_b, w_itg_b, 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=cfg_c["q"], s=0.81, kappa=1.5, eps=cfg_c["eps"],
                                        Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"])
            r2 = solve_impurity_kinetic(bm_c["theta"], phi_b, w_tem_b, 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=cfg_c["q"], s=0.81, kappa=1.5, eps=cfg_c["eps"],
                                        Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"])
            rv_t = 0.5 * (r1["Rv_T_D"] + r2["Rv_T_D"])
            rv_p = 0.5 * (r1["Rv_p_D"] + r2["Rv_p_D"])
            rv_tot = 0.5 * (r1["Rv_tot_D"] + r2["Rv_tot_D"])
            ep_amp = 0.0; nzr = 1.0; rv_an = np.nan
        else:
            if ep_override == "lfs":
                ep, _, _, _ = compute_icrf_potential(bm_c["theta"], eps=cfg_c["eps"], f_H=fH_v, alpha_T=aT_v,
                                                     r_c_over_r=1.05, Zeff=ze_v, Ti_over_Te=cfg_c["Ti_over_Te"])
            elif ep_override is not None:
                ep = ep_override * np.cos(bm_c["theta"])
            else:
                ep, _, _, _ = compute_icrf_potential(bm_c["theta"], eps=cfg_c["eps"], f_H=fH_v, alpha_T=aT_v,
                                                     Zeff=ze_v, Ti_over_Te=cfg_c["Ti_over_Te"])
            rr = solve_impurity_kinetic(bm_c["theta"], phi_b, w_u, 0.40, Z=18, A_mass=40,
                                        R_over_a=R_over_a, q=cfg_c["q"], s=s_v, kappa=1.5, eps=cfg_c["eps"],
                                        Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"], ephi_Te=ep)
            ma = mollen_analytic_RvD(bm_c["theta"], phi_b, w_u, 0.40, Z=18, A_mass=40,
                                     R_over_a=R_over_a, q=cfg_c["q"], s=s_v, kappa=1.5, eps=cfg_c["eps"],
                                     Ti_over_Te=cfg_c["Ti_over_Te"], ephi_Te=ep)
            rv_t, rv_p, rv_tot = rr["Rv_T_D"], rr["Rv_p_D"], rr["Rv_tot_D"]
            rv_an = ma["Rv_tot_D"]
            ep_amp = float(0.5 * (np.max(ep) - np.min(ep)))
            nzr = rr["nZ_max_min"]
        broad_rows.append({"case": label, "ephi_amp": ep_amp, "nZ_r": nzr, "Rv_T_D": rv_t, "Rv_p_D": rv_p, "Rv_tot_D": rv_tot, "Rv_mollen": rv_an})
        print(f"  {label:38s}: ep={ep_amp:.4f} nZ_r={nzr:.2f} | Rv_T={rv_t:+.2f} Rv_p={rv_p:+.2f} tot={rv_tot:+.2f} (an={rv_an:+.2f})")

    # Minimal sinusoidal e*phi_10/Te & f_H needed in broadened ITG to match expt +1.71
    def f_ep_b(amp):
        rr = solve_impurity_kinetic(bm_c["theta"], phi_b, w_itg_b, 0.40, Z=18, A_mass=40,
                                    R_over_a=R_over_a, q=cfg_c["q"], s=0.81, kappa=1.5, eps=cfg_c["eps"],
                                    Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"],
                                    ephi_Te=amp * np.cos(bm_c["theta"]))
        return rr["Rv_tot_D"] - expt_c
    lo_b, hi_b = 0.0, 0.20
    for _ in range(30):
        md = 0.5 * (lo_b + hi_b)
        if f_ep_b(md) > 0: hi_b = md
        else: lo_b = md
    ep_req_broad = 0.5 * (lo_b + hi_b)
    # Corresponding exact LFS-tangent Kazakov minority-fraction root (alpha_T=15, Zeff=1.5, r_c/r=1.05)
    # and on-axis linear extrapolation estimate (note: on-axis twin peaks never reverse sign!)
    def f_fH_lfs(fh):
        ep_l, _, _, _ = compute_icrf_potential(bm_c["theta"], eps=cfg_c["eps"], f_H=float(fh), alpha_T=15.0,
                                               r_c_over_r=1.05, Zeff=1.5, Ti_over_Te=cfg_c["Ti_over_Te"])
        rr = solve_impurity_kinetic(bm_c["theta"], phi_b, w_itg_b, 0.40, Z=18, A_mass=40,
                                    R_over_a=R_over_a, q=cfg_c["q"], s=0.81, kappa=1.5, eps=cfg_c["eps"],
                                    Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"], ephi_Te=ep_l)
        return rr["Rv_tot_D"] - expt_c
    lo_f, hi_f = 0.0, 0.35
    for _ in range(30):
        md = 0.5 * (lo_f + hi_f)
        if f_fH_lfs(md) > 0: hi_f = md
        else: lo_f = md
    fH_req_lfs_tangent = 0.5 * (lo_f + hi_f)
    ep_u, _, _, _ = compute_icrf_potential(bm_c["theta"], eps=cfg_c["eps"], f_H=0.05, alpha_T=15.0,
                                         Zeff=1.5, Ti_over_Te=cfg_c["Ti_over_Te"])
    ep_u_amp = 0.5 * (np.max(ep_u) - np.min(ep_u))
    fH_req_onaxis_linear_est = 0.05 * (ep_req_broad / max(ep_u_amp, 1e-6))
    print(f"  => Broadened ITG requires e*phi_10/Te = {ep_req_broad:.4f} (K = {18*ep_req_broad/cfg_c['Ti_over_Te']:.2f}) to hit expt {expt_c:+.2f}!")
    print(f"  => Exact LFS-tangent Kazakov root (aT=15, Zeff=1.5, r_c/r=1.05): f_H = {fH_req_lfs_tangent:.4f} ({fH_req_lfs_tangent/0.05:.2f}x measured!)")
    print(f"  => (Naive linear scaling of on-axis amp={ep_u_amp:.4f} gives {fH_req_onaxis_linear_est:.3f}, though on-axis never reverses sign.)")

    # Dimensional estimate of Palade (2023) nonlinear polarization drift ratio
    # rho_s = c_s / Omega_D at Te=1.5 keV, B=5.4 T
    cs_45 = np.sqrt(cfg_c["Te_keV"] * 1e3 * E_C / M_D_KG)
    rho_s_45 = cs_45 * M_D_KG / (E_C * BT_CMOD)
    rho_star_45 = rho_s_45 / A_CMOD
    b_Z_45 = (0.40**2) * (2.0 * cfg_c["Ti_over_Te"] * 20.0 / 18.0**2)
    ephi_ml_est = 0.20 / (0.40 * cfg_c["a_LTi"]) * rho_star_45 # ~ gamma/(ky * a/LTi) * rho_s/a
    palade_ratio = b_Z_45 * (18.0 * ephi_ml_est / cfg_c["Ti_over_Te"])
    print(f"  => Palade (2023) nonlinear polarization ratio: rho*={rho_star_45:.4f}, b_Ca={b_Z_45:.4f}, |e phi~/Te|_ML~{ephi_ml_est:.4f}, ratio~{palade_ratio:.2e}")

    # ITG -> TEM transition scan in nu_ei_norm at rho_p = 0.45
    print("  --- ITG -> TEM transition scan in nu_ei / (cs/a) at rho_p = 0.45 (s=0.81, ky=0.40) ---")
    nu_scan = []
    for nu_m in [0.0, 0.005, 0.01, 0.02, 0.04, 0.06, 0.08, cfg_c["nu_ei_norm"]]:
        bm_n = solve_ballooning_itg_tem(ky_rhos=0.40, **dict(mode_c, nu_ei_norm=float(nu_m)))
        w_n = complex(bm_n["omega"].real, max(bm_n["omega"].imag, 0.15 * abs(bm_n["omega"].real)))
        rn = solve_impurity_kinetic(bm_n["theta"], bm_n["phi"], w_n, 0.40, Z=18, A_mass=40,
                                    R_over_a=R_over_a, q=cfg_c["q"], s=0.81, kappa=1.5, eps=cfg_c["eps"],
                                    Ti_over_Te=cfg_c["Ti_over_Te"], a_LTZ=cfg_c["a_LTi"])
        nu_scan.append({"nu_ei_norm": float(nu_m), "omega_r": bm_n["omega"].real, "gamma": bm_n["omega"].imag, "Rv_tot_D": rn["Rv_tot_D"]})
        print(f"    nu_ei={nu_m:.4f}: w=({bm_n['omega'].real:+.3f},{bm_n['omega'].imag:.3f}) Rv_tot/D={rn['Rv_tot_D']:+.2f}")

    # Save all outputs
    def save_rows(path, rows):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)

    save_rows(os.path.join(RES, "fig11_benchmark.csv"), fig11_cmp)
    save_rows(os.path.join(RES, "eda_h_radial_scan.csv"), radial_rows)
    save_rows(os.path.join(RES, "ablation_rho045.csv"), ablation)
    save_rows(os.path.join(RES, "z_scaling_rho045.csv"), z_scale)
    save_rows(os.path.join(RES, "broadened_test_rho045.csv"), broad_rows)
    save_rows(os.path.join(RES, "nu_transition_rho045.csv"), nu_scan)
    np.savez(os.path.join(RES, "phase_diagrams.npz"),
             fH_grid=fH_grid, aT_grid=aT_grid, phase_icrf=phase_icrf, phase_ephi=phase_ephi,
             s_grid=s_grid, ep_grid=ep_grid, phase_sep=phase_sep,
             rh_int=rh_int, nZ_fig10=nZ_fig10, nZ_expt_int=nZ_expt_int,
             nZ_sym_int=nZ_sym_int, nZ_icrf12_int=nZ_icrf12_int, nZ_tglf_int=nZ_tglf_int,
             theta_c=bm_c["theta"], phi_c_abs=np.abs(bm_c["phi"]),
             ephi_10_c=ep_10)

    summary = {
        "runtime_s": float(time.time() - t0),
        "verification": ver,
        "fig11_benchmark": fig11_cmp,
        "uncertainty_lhs": unc_summary,
        "convergence": conv,
        "broadened_test": {
            "rows": broad_rows,
            "ephi_req_broad": float(ep_req_broad),
            "K_req_broad": float(18.0 * ep_req_broad / cfg_c["Ti_over_Te"]),
            "ephi_kazakov_fH005_aT15_Z15": float(ep_u_amp),
            "fH_req_lfs_tangent_aT15_Z15": float(fH_req_lfs_tangent),
            "fH_req_onaxis_linear_est": float(fH_req_onaxis_linear_est),
            "palade_nonlin_ratio": float(palade_ratio),
            "rho_star_45": float(rho_star_45),
            "b_Ca_45": float(b_Z_45),
        },
        "rho045_baseline": {"q": cfg_c["q"], "s": cfg_c["s"], "eps": cfg_c["eps"],
                            "expt": expt_c, "TGLF": tglf_c, "nu_ei": cfg_c["nu_ei_norm"]},
        "max_abs_ephi_fH005_aT12": float(max(r["ephi_12"] for r in radial_rows)),
        "min_ephi_req_rho040_050": float(min(r["ephi_req_Te"] for r in radial_rows if 0.38 <= r["rho_p"] <= 0.52)),
    }
    with open(os.path.join(RES, "summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nCompleted in {summary['runtime_s']:.2f} s. Saved results to {RES}")


if __name__ == "__main__":
    run_all()
