"""
2D OTCS Equilibrium Structure, Overstretching Length, Off-Diagonal Speiser Stress
d(P_xz)/dz, and 2D Eigenmode Reconstruction & Growth-Rate Coupling.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import math
import numpy as np
from otcs_2d_core import (
    b_weak1_scalar, bz_profile, a_eq_profile, a_tilde_scalar,
    hermite_even_eval, flux_tube_volume_and_Cd
)


def diagnose_2d_otcs_equilibrium(delta1, delta2=0.2, tau=0.1,
                                 bz0=0.03, alpha_h=3.0, zeta_h=None, ell_h=None,
                                 L_zeta=None, n_zeta=61):
    """
    Compute exact 2D OTCS equilibrium profiles along tailward coordinate zeta in [0, L_zeta]:
      - b_lobe(zeta) = 1/theta(zeta)
      - L_H(zeta) = theta(zeta)/delta2 (magnetic field-line / outer Harris scale)
      - L_TCS(zeta): exact HWHM of embedded current sheet jy(zeta, xi) = dbx/dxi
      - L_eff(zeta) = b_lobe(zeta) / jy(zeta, 0)
      - rho_i_loc(zeta) = theta(zeta) (in units of rho_{0,perp,i} at zeta=0, isothermal plasma sheet)
      - f_xz(zeta) = (jy*bz - dP_xx/dzeta) / (jy*bz) = (dP_xz/dxi) / (jy*bz):
        exact fraction of equatorial magnetic tension supported by off-diagonal Speiser stress!
      - kappa_i(zeta) = (bz(zeta)/b_lobe(zeta)) * sqrt(L_eff(zeta) / rho_i_loc(zeta))
      - V(zeta), C_d(zeta), C_{d,eff}(zeta)
    """
    L0 = 1.0 / delta2
    if L_zeta is None:
        L_zeta = 60.0 * L0
    if zeta_h is None:
        zeta_h = 0.5 * L_zeta
    if ell_h is None:
        ell_h = 5.0 * L0

    gl_x, gl_w = np.polynomial.legendre.leggauss(48)
    zeta = np.linspace(0.0, L_zeta, n_zeta)
    V_a, LH_a, Leff_a, Cd_a, Cd_eff_a, bz_a, th_a = flux_tube_volume_and_Cd(
        zeta, delta1, delta2, tau, bz0, alpha_h, zeta_h, ell_h, gl_x, gl_w
    )
    b_lobe = 1.0 / th_a
    jy0 = b_lobe / Leff_a
    # Measure exact HWHM L_TCS of jy(zeta, xi) = d(bx)/dxi
    L_TCS = np.empty(n_zeta, dtype=np.float64)
    for i in range(n_zeta):
        d2g = delta2 / th_a[i]
        xi_s = np.linspace(0.0, min(6.0 / d2g, 80.0), 400)
        bx_s = np.array([b_weak1_scalar(x, delta1, d2g, tau) / th_a[i] for x in xi_s])
        jy_s = np.gradient(bx_s, xi_s)
        half_j = 0.5 * jy_s[0]
        idx = np.where(jy_s <= half_j)[0]
        if len(idx) > 0:
            j_idx = idx[0]
            if j_idx > 0:
                t = (half_j - jy_s[j_idx - 1]) / (jy_s[j_idx] - jy_s[j_idx - 1])
                L_TCS[i] = xi_s[j_idx - 1] + t * (xi_s[j_idx] - xi_s[j_idx - 1])
            else:
                L_TCS[i] = xi_s[0]
        else:
            L_TCS[i] = xi_s[-1]

    # Exact equatorial P_xx(zeta, 0) in magnetic-pressure units (B00^2 / (4*pi) = 2 * P_zz(0,0)):
    # Total vertical pressure balance: P_zz(zeta, 0) = b_lobe(zeta)^2 / 2 = 0.5 / theta(zeta)^2
    # Wait: in our units, force balance is dP_xx/dzeta + dP_xz/dxi = jy * bz,
    # where at delta1 = 0 (isotropic Harris-Schindler), P_xx = P_zz = 0.5 * b_lobe^2 = 0.5 * theta^{-2},
    # and dP_xx/dzeta = -theta^{-3} * d(theta)/dzeta = -theta^{-2} * delta2 * bz = -jy0 * bz => dP_xz/dxi = 0 EXACTLY!
    # For delta1 > 0 (weakly anisotropic OTCS):
    #   P_zz(zeta, 0) = 0.5 * b_lobe(zeta)^2 (vertical force balance with lobe magnetic pressure),
    #   P_xx(zeta, 0) = (T_i_par / T_i_perp * (1/(1+tau)) + tau/(1+tau)) * P_zz(zeta, 0)
    #                 = [ (1/(1-delta1) + tau) / (1 + tau) ] * 0.5 * b_lobe(zeta)^2  (exact in weak-d1 lobe-balanced OTCS!)
    #   Wait: check sign of tension balance:
    #     -dP_xx/dzeta = [ (1/(1-delta1) + tau) / (1 + tau) ] * (delta2 / th^2) * bz  (Harris tension!)
    #     jy0 * bz     = (b_lobe / L_eff) * bz = (1 / (th * L_eff)) * bz               (TOTAL OTCS tension!)
    #   Because the embedded Speiser current jy0 >> delta2/th^2 (enhanced by factor L_H / L_eff >> 1!),
    #   the isotropic-like pressure gradient -dP_xx/dzeta can ONLY balance a fraction of jy0 * bz;
    #   the REMAINDER MUST BE BALANCED BY OFF-DIAGONAL SPEISER STRESS dP_xz/dxi = jy0*bz + dP_xx/dzeta!!
    aniso_p_fac = (1.0 / (1.0 - delta1) + tau) / (1.0 + tau)
    P_zz_0 = 0.5 * b_lobe * b_lobe
    P_xx_0 = aniso_p_fac * P_zz_0
    dPxx_dzeta = np.gradient(P_xx_0, zeta)
    tension = jy0 * bz_a
    dPxz_dxi = tension + dPxx_dzeta  # since dP_xx/dzeta < 0, tension - |dP_xx/dzeta| = dP_xz/dxi > 0!
    f_xz = dPxz_dxi / np.maximum(tension, 1e-14)

    # Local ion curvature parameter kappa_i = (bz / b_lobe) * sqrt(L_eff / rho_i_loc)
    # Note: rho_i_loc = theta (in rho_0i units) for isothermal plasma sheet
    rho_i_loc = th_a
    kappa_i = (bz_a / b_lobe) * np.sqrt(Leff_a / rho_i_loc)

    return {
        "zeta": zeta,
        "bz": bz_a,
        "b_lobe": b_lobe,
        "theta": th_a,
        "L_H": LH_a,
        "L_TCS": L_TCS,
        "L_eff": Leff_a,
        "rho_i_loc": rho_i_loc,
        "L_TCS_over_rho_loc": L_TCS / rho_i_loc,
        "L_eff_over_rho_loc": Leff_a / rho_i_loc,
        "L_H_over_L_eff": LH_a / Leff_a,
        "jy0": jy0,
        "f_xz": f_xz,
        "kappa_i": kappa_i,
        "V": V_a,
        "Cd": Cd_a,
        "Cd_eff": Cd_eff_a,
    }


def reconstruct_2d_eigenmode(res_2d, Nx, Nz, bc_earth="dirichlet", n_z_grid=121, n_x_grid=81):
    """
    Reconstruct 2D eigenfunction a1(zeta, xi), equatorial perturbed normal field
    dbz(zeta, 0) = d(a1)/dzeta, effective kx_eff, and peak location zeta_peak.
    """
    L_zeta = res_2d["L_zeta"]
    alpha_z = res_2d["alpha_z"]
    c_min = res_2d["c_min"]
    zeta = np.linspace(0.0, L_zeta, n_z_grid)
    xi = np.linspace(-4.5 / alpha_z, 4.5 / alpha_z, n_x_grid)
    norm_x = math.sqrt(2.0 / L_zeta)
    Phi = np.empty((Nx, n_z_grid), dtype=np.float64)
    dPhi = np.empty((Nx, n_z_grid), dtype=np.float64)
    for m in range(Nx):
        km = ((m + 1) if bc_earth == "dirichlet" else (m + 0.5)) * math.pi / L_zeta
        if bc_earth == "dirichlet":
            Phi[m] = norm_x * np.sin(km * zeta)
            dPhi[m] = norm_x * km * np.cos(km * zeta)
        else:
            Phi[m] = norm_x * np.cos(km * zeta)
            dPhi[m] = -norm_x * km * np.sin(km * zeta)
    Psi = np.array([hermite_even_eval(Nz, alpha_z, x) for x in xi]).T  # (Nz, n_x_grid)
    C_mat = c_min.reshape((Nx, Nz))
    a1_2d = Phi.T @ C_mat @ Psi      # (n_z_grid, n_x_grid)
    da1_dz = dPhi.T @ C_mat @ Psi
    # Sign convention: positive peak at equator
    iz0 = n_x_grid // 2
    eq_prof = a1_2d[:, iz0]
    if eq_prof[np.argmax(np.abs(eq_prof))] < 0.0:
        a1_2d = -a1_2d
        da1_dz = -da1_dz
        eq_prof = -eq_prof
    scale = 1.0 / max(np.max(np.abs(eq_prof)), 1e-12)
    a1_2d *= scale
    da1_dz *= scale
    eq_prof = a1_2d[:, iz0]
    dbz_eq = da1_dz[:, iz0]

    # Exact spectral kx_eff from C_mat (orthonormal basis!)
    km_arr = np.array([(((m + 1) if bc_earth == "dirichlet" else (m + 0.5)) * math.pi / L_zeta) for m in range(Nx)])
    c_sq_m = np.sum(C_mat ** 2, axis=1)
    kx_eff = math.sqrt(float(np.sum((km_arr ** 2) * c_sq_m) / np.sum(c_sq_m)))
    zeta_peak = float(zeta[np.argmax(np.abs(eq_prof))])
    # Locations of positive earthward dbz peak (dipolarization front!) and negative tailward dbz minimum (X-line seed!)
    zeta_df = float(zeta[np.argmax(dbz_eq)])
    zeta_xline = float(zeta[np.argmin(dbz_eq)])

    return {
        "zeta": zeta,
        "xi": xi,
        "a1_eq": eq_prof,
        "dbz_eq": dbz_eq,
        "kx_eff": kx_eff,
        "zeta_peak": zeta_peak,
        "zeta_df": zeta_df,
        "zeta_xline": zeta_xline,
    }
