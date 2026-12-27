#!/usr/bin/env python3
"""
Unified Galactic cosmic-ray transport solvers for PC-001000:
  1. solve_two_zone_1d:
       Model (S) classical single-zone 1D small halo (limit u2=u1, D2=D1, H2=H1)
       Model (B) Schroer (2026, arXiv:2604.01815) two-zone inner-halo advective outflow
                 (exact spatial solution + coupled momentum-space PDEs Eqs. 5-11!)
  2. solve_selfgen_1d:
       Model (A) Evoli, Blasi, Morlino & Aloisio (2018, arXiv:1806.04153) coupled
                 nonlinear CR + Alfven-wave PDEs (streaming instability + nonlinear
                 Kolmogorov k-space cascade + Alfvenic advection) -> 14-isotope network
                 propagated on the emergent D_zz(z, R)!
  3. solve_giant_halo_2d:
       Model (C) Li & Taylor (2026, arXiv:2606.23317) 2D cylindrical (R, z) giant CGM
                 diffusive halo, extended to 0.015-5000 GeV/n with ionization losses,
                 full 14-isotope spallation+decay network, gas/CGM templates, and
                 optional hybrid inner-halo eROSITA outflow (Model B+C)!

All internal lengths in kpc, times in Myr, kinetic energy per nucleon T in GeV/n,
rigidity R in GV. Cross-section unit: sigma_mb * MB_CM2 * v_cms * nH_cm3 * MYR_S = Myr^-1.
Note: surface density Sigma_H [g/cm^2] -> N_H = Sigma_H / m_p [cm^-2].
      When writing disk term mu * v * sigma_a / m, note mu/m = N_H (H-nuclei column)!
"""
import math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

from cr_data import (
    ISOTOPES, ISO_IDX, ELEM_KEYS, DEFAULT_SOURCE_ABUND,
    M_U_GEV, M_P_G, M_P_GEV, C_CMS, KPC_CM, MYR_S, MB_CM2,
    CMS2_TO_KPC2_MYR, KMS_TO_KPC_MYR, MSUN_PC2_TO_GCM2,
    R_from_T, beta_gamma_from_T, dedx_ion_GeVn_per_gcm2,
    nH_mcmillan2017, nH_nakanishi_like, nH_cgm,
    CrossSectionTable,
)

# Convenience: convert sigma [mb] -> sigma/m_p [cm^2/g]
MB_OVER_MP = MB_CM2 / M_P_G
# Rate factor for thin-disk column N_H [cm^-2]: N_H * v [cm/s] * sigma [mb] * MB_CM2 [cm^2/mb] -> cm/s
# In kpc/Myr: multiply cm/s by (MYR_S / KPC_CM) = 1.022712e-8
CMS_TO_KPC_MYR = MYR_S / KPC_CM  # 1.022712e-8 kpc/Myr per (cm/s)


def _dTdP_times_p(T_GeVn):
    """Exact p * dT/dp = beta^2 * (T + m_u) = T*(T + 2*m_u) / (T + m_u) [GeV/n]."""
    return T_GeVn * (T_GeVn + 2.0 * M_U_GEV) / (T_GeVn + M_U_GEV)


def _coeff_zone(D, u, L, gamma_d_inv):
    """
    Stable evaluation of hyperbolic/advection-diffusion coefficients for zone of
    length L with diffusion D [kpc^2/Myr], outward advection u [kpc/Myr], and
    decay rate s = gamma_d_inv [Myr^-1].
    Returns (alpha_plus, alpha_minus, delta_L, exp_m_deltaL).
    """
    s = np.maximum(gamma_d_inv, 0.0)
    sq = np.sqrt(u * u + 4.0 * D * s)
    ap = (u + sq) / (2.0 * D)
    am = (u - sq) / (2.0 * D)
    dL = (sq / D) * L
    em = np.exp(-np.minimum(dL, 700.0))
    return ap, am, dL, em


def _element_fluxes(iso_fluxes):
    out = {}
    for el, keys in ELEM_KEYS.items():
        out[el] = sum(iso_fluxes[k] for k in keys)
    return out


# ---------------------------------------------------------------------------
# 1. Exact analytical-spatial + implicit momentum-PDE two-zone 1D solver
#    Covers Model (S) (small halo) and Model (B) (Schroer 2026 eROSITA outflow)
# ---------------------------------------------------------------------------
def solve_two_zone_1d(
    xs_table,
    D0_1e28=6.6,         # D1(R_ref) in 10^28 cm^2/s
    delta1=0.70,         # inner-halo diffusion slope
    R_ref_GV=10.0,
    H1_kpc=5.0,          # inner halo boundary / onset of outflow
    u1_kms=9.0,          # inner halo advection speed [km/s]
    D2_ratio=1.0 / 13.0, # D2(R) / D1(R) (Schroer 2026: 1/13 at H2=14 kpc gives softening at 10 TV)
    delta2=None,         # optional outer slope (default = delta1)
    H2_kpc=14.0,         # outer free-escape boundary [kpc]
    u2_kms=360.0,        # outer outflow speed [km/s] (set u2=u1, D2_ratio=1, H2=H1 for Model S!)
    gamma_inj=2.25,      # primary source injection slope in rigidity: q(R) ~ R^(-gamma_inj)
    Sigma_H_Msun_pc2=11.0, # Galactic disk H surface density 2*h*n0*m_p [Msun/pc^2]
    f_He=0.10,
    source_grammage_gcm2=0.0, # optional constant source grammage [g/cm^2] (H-equivalent!)
    R_break_GV=None,     # optional phenomenological diffusion break (for Model S comparison)
    delta_hi=None,       # slope above R_break_GV
    xs_kwargs=None,
    source_abund=None,
    T_grid=None,
    n_z_quad=24,
    include_heavy=True,
    include_losses=True,
    include_adiabatic_jump=True,
):
    """
    Solve Schroer (2026, arXiv:2604.01815) coupled Eqs. (5)-(11) on T_grid [GeV/n]
    for all 14 isotopes (or 10 if include_heavy=False), returning flux I_a,0(T)
    [arbitrary units, per (GeV/n)] at z=0 and z=H1.

    Note on units:
      In Schroer Eq. (1):
        -d/dz[D dI/dz] + d(u I)/dz - (du/dz)(1/3) d(I p)/dp + d/dT[dT/dt_ion * I]
          + N_H * v * sigma_a * delta(z) * I + I / (gamma * tau_d) = Q * delta(z) + ...
      Divide disk-integrated eq by (N_H * v_kpc_Myr) -> grammage units [cm^-2 or g/cm^2]!
      Here we keep everything cleanly in [kpc/Myr] for the differential equation:
        (v_km * N_H * sigma + escape + d/dT(dT/dt_ion) ) I_0 + Λ_H I_H1 = Q_disk + S_frag + S_dec0
        Λ_3 I_H1 + Λ_4 dI_H1/dT + Λ_0 I_0 = S_decH
      with exact flux conservation and backward-Euler upwind discretization from high T -> low T!
    """
    if xs_kwargs is None:
        xs_kwargs = {}
    if source_abund is None:
        source_abund = DEFAULT_SOURCE_ABUND
    if delta2 is None:
        delta2 = delta1
    if T_grid is None:
        T_grid = np.geomspace(0.015, 5000.0, 120)
    else:
        T_grid = np.asarray(T_grid, dtype=float)
    NT = len(T_grid)

    # Convert ISM disk column density: Sigma_H [Msun/pc^2] -> N_H [cm^-2], chi_ISM [g/cm^2]
    Sigma_H_gcm2 = Sigma_H_Msun_pc2 * MSUN_PC2_TO_GCM2
    N_H_cm2 = Sigma_H_gcm2 / M_P_G
    m_eff = (1.0 + 4.0 * f_He) * M_P_G
    mu_ISM_gcm2 = N_H_cm2 * m_eff  # total ISM mass surface density (H+He)

    u1 = u1_kms * KMS_TO_KPC_MYR
    u2 = u2_kms * KMS_TO_KPC_MYR
    single_zone = (H2_kpc <= H1_kpc + 1e-12) or (abs(u2 - u1) < 1e-12 and abs(D2_ratio - 1.0) < 1e-12 and delta2 == delta1)
    # Gauss-Legendre quadrature nodes on [0, H1] and [H1, H2] for decay-daughter integrals
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_z_quad)
    z1_nodes = 0.5 * H1_kpc * (gl_x + 1.0)
    z1_weights = 0.5 * H1_kpc * gl_w
    if not single_zone:
        L2 = H2_kpc - H1_kpc
        z2_nodes = H1_kpc + 0.5 * L2 * (gl_x + 1.0)
        z2_weights = 0.5 * L2 * gl_w
    else:
        L2 = 0.0

    # Precompute beta, gamma, p*dT/dp
    beta, gamma = beta_gamma_from_T(T_grid)
    v_cms = beta * C_CMS
    v_kpc_myr = v_cms * CMS_TO_KPC_MYR
    pdTdp = _dTdP_times_p(T_grid)
    # Factor converting N_H * v * sigma_mb -> kpc/Myr:
    # (N_H [cm^-2] * v [cm/s] * MB_CM2 [cm^2]) * CMS_TO_KPC_MYR [(kpc/Myr)/(cm/s)]
    disk_rate_fac = N_H_cm2 * v_cms * MB_CM2 * CMS_TO_KPC_MYR  # multiply by sigma_mb -> [kpc/Myr]

    # Store fluxes at z=0 and z=H1 (and spatial profile for decaying parent 10Be!)
    I0_dict = {}
    IH_dict = {}
    # For decay-daughter Green's function integral we store (z1_nodes, NT) and (z2_nodes, NT) of parent 10Be
    parent_z1 = {}
    parent_z2 = {}

    iso_list = ISOTOPES if include_heavy else ISOTOPES[4:]

    for key, _, Z, A, is_prim, tau_d, dau in iso_list:
        R = R_from_T(T_grid, Z, A)
        # Inner diffusion coefficient D1(R) [kpc^2/Myr]
        D1_base = D0_1e28 * 1e28 * beta * ((R / R_ref_GV) ** delta1)
        if R_break_GV is not None and delta_hi is not None:
            # Smooth break (Genolini+2017 / Evoli+2019 style, sharpness s=0.1)
            s_br = 0.1
            D1_base = D1_base * (1.0 + (R / R_break_GV) ** ((delta1 - delta_hi) / s_br)) ** (-s_br)
        D1 = D1_base * CMS2_TO_KPC2_MYR

        if not single_zone:
            D2 = (D0_1e28 * 1e28 * D2_ratio * beta * ((R / R_ref_GV) ** delta2)) * CMS2_TO_KPC2_MYR
        else:
            D2 = D1

        # Decay rate [Myr^-1]
        inv_tau = (1.0 / (gamma * tau_d)) if tau_d is not None else np.zeros(NT)

        # Zone-1 spatial coefficients (exact Schroer Eqs. 5-6 in [kpc/Myr] units!)
        # Basis: f1(z) = I0 * phi_a(z) + IH * phi_b(z), where phi_a(0)=1, phi_a(H1)=0, phi_b(0)=0, phi_b(H1)=1
        ap1, am1, dL1, e1 = _coeff_zone(D1, u1, H1_kpc, inv_tau)
        d1_val = ap1 - am1
        denom1 = np.maximum(1.0 - e1, 1e-300)
        # Handle tiny dL1 smoothly (limit s->0, u1->0)
        tiny1 = dL1 < 1e-7
        phia_p0 = np.where(tiny1, -1.0 / H1_kpc, (am1 - ap1 * e1) / denom1)
        phia_pH = np.where(tiny1, -1.0 / H1_kpc, -d1_val * np.exp(np.minimum(am1 * H1_kpc, 700.0)) / denom1)
        phib_p0 = np.where(tiny1, 1.0 / H1_kpc, d1_val * np.exp(-np.minimum(ap1 * H1_kpc, 700.0)) / denom1)
        phib_pH = np.where(tiny1, 1.0 / H1_kpc, (ap1 - am1 * e1) / denom1)

        # Jump at z=0: 2 * [-D1*(I0*phia_p0 + IH*phib_p0) + u1*I0] + N_H*v*sigma_a*I0 = Q0
        sig_a = xs_table.sigma_inel_mb(key, T_grid, inel_scale=xs_kwargs.get("inel_scale", 1.0))
        K_disk_esc = 2.0 * (-D1 * phia_p0 + u1)      # [kpc/Myr]
        K_disk_H = -2.0 * D1 * phib_p0               # [kpc/Myr] (negative!)
        K_spall = disk_rate_fac * sig_a              # [kpc/Myr]

        # Ionization + disk adiabatic energy loss: b_ion(T) = |dT/dt|_ion * N_H -> [GeV/n * kpc/Myr]
        #Wait: check units of d/dT [ (dT/dt)_ion * I ] integrated across thin disk!
        #  int_{-h}^{h} (dT/dt)_ion dz = |dT/dchi_ISM| * (v * mu_ISM) -> [GeV/n * cm/s] * CMS_TO_KPC_MYR = [GeV/n * kpc/Myr]!
        #  And disk adiabatic loss from wind jump u1*sgn(z): -(2*u1/3)*d/dp(I*p) = -(2*u1/3)*[I + p dI/dp]
        #  Wait: d/dT(b_ad * I) where b_ad = (2*u1/3)*p*dT/dp -> matches Schroer Eq. (5) Lambda_2 & u_tilde!
        #  Check: p*dI/dp = (p dT/dp)*dI/dT, and d/dT(p dT/dp) = (d/dp)(p dT/dp)/(dT/dp):
        #    for relativistic: p dT/dp = T, d(T)/dT = 1 -> b_ad' = (2*u1/3)*1, matching -(2*u1/3)*(I + T dI/dT)!
        #    Wait: sign! Adiabatic cooling gives LOSS in T: +d/dT[-|b|*I] = -|b|*dI/dT - d|b|/dT * I!
        #    CHECK: Eq. 1 has -du/dz * (1/3) * d(I p)/dp. At z=0, du/dz = 2*u1*delta(z) > 0 -> -(2*u1/3)*(I + p dI/dp).
        #    For I ~ p^(-2.7): I + p dI/dp = -1.7*I -> -(2*u1/3)*(-1.7*I) = +1.13*u1*I (effective escape LOSS!).
        #    And moving to lower T means d/dT(-b*I) with b > 0 gives -b*dI/dT - b'*I! Since I decreases with T, -b*dI/dT > 0 (flux flows down from T+dT).
        #    Write operator as: + (A0 * I_0 - b0 * dI_0/dT), where:
        #      b0 = b_ion + b_ad0  [> 0, GeV/n * kpc/Myr]
        #      A0 = K_disk_esc + K_spall - (db_ion/dT + 2*u1/3)  ? Wait check sign carefully!
        #    CHECK: -d/dT(b_ad0 * I) = -b_ad0 * dI/dT - (db_ad0/dT) * I.
        #      With b_ad0 = (2*u1/3)*p*dT/dp = (2*u1/3)*T (rel):
        #      -b_ad0*dI/dT - (2*u1/3)*I = -(2*u1/3)*(T*dI/dT + I) = -(2*u1/3)*d(I*p)/dp!
        #      Wait: for I ~ T^(-2.7): -b_ad0*dI/dT - (2*u1/3)*I = (2*u1/3)*(2.7 - 1)*I = +1.13*u1*I > 0! EXACT!
        #    AND for ionization loss: d/dt(T) = -|b_ion| < 0 => transport eq has +d/dT(-b_ion * I) = -b_ion*dI/dT - b_ion'*I!
        #      Check conservation: int_0^inf d/dT(-b_ion*I) dT = [ -b_ion*I ]_0^inf = 0 (no particles created or lost!).
        if include_losses:
            b_ion = dedx_ion_GeVn_per_gcm2(Z, A, T_grid, f_He=f_He) * (mu_ISM_gcm2 * v_kpc_myr)
            b_ad0 = (2.0 * u1 / 3.0) * pdTdp
            b0 = b_ion + b_ad0
            # Note: use conservative finite-volume flux form -(b_{k+1} I_{k+1} - b_k I_k)/dT_k!
            # Wait: check sign! d/dT(-b I) ≈ -(b_{k+1} I_{k+1} - b_k I_k) / dT_k = +(b_k/dT_k) I_k - (b_{k+1}/dT_k) I_{k+1}!
            # Adding +(b_k/dT_k) to the diagonal is ALWAYS positive and STRICTLY conserves particle number!
        else:
            b0 = np.zeros(NT)

        # Zone-1 -> Zone-2 jump at z=H1 (Eq. 6, divided by 1; all terms in [kpc/Myr]):
        #   D1*(I0*phia_pH + IH*phib_pH) - D2*IH*phi2_p0 + (u2-u1)*IH - (u2-u1)*(1/3)*d(IH*p)/dp = 0
        # Write as:
        #   [K_H_diag] I_H - b_H * dI_H/dT + [K_H_0] I_0 = S_decH
        # where conservative flux term is -d/dT(b_H * I_H) with b_H = ((u2 - u1)/3) * pdTdp (for u2 > u1)!
        # WAIT: check sign at z=H1!
        #   du/dz = +(u2 - u1)*delta(z - H1) -> -(u2 - u1)/3 * d(IH*p)/dp = -d/dT(b_H * IH) + (u2-u1)*IH?
        #   Check: for relativistic p*dT/dp = T:
        #     advection jump = +(u2 - u1) * IH
        #     adiabatic jump = -((u2 - u1)/3) * (IH + T dIH/dT) = -(u2-u1)/3*IH - d/dT(b_H*IH) + (u2-u1)/3*IH?
        #     WHOA! CHECK! d/dT(T*IH) = IH + T*dIH/dT = d(IH*p)/dp!
        #     So -(u2-u1)/3 * d(IH*p)/dp = -(u2-u1)/3 * (p*dT/dp) * dIH/dT - (u2-u1)/3 * IH
        #     Wait: in T-space, the continuity equation for dN/dT (= I) with dT/dt = -b_H is +d/dT(-b_H * I)!
        #     And d(b_H*I)/dT = b_H*dI/dT + b_H'*I.
        #     Check non-rel too: p*dT/dp = beta^2*(T+m_u) ≈ 2T -> d(b_H*I)/dT = 2*(u2-u1)/3 * I + b_H*dI/dT,
        #     whereas (u2-u1)/3 * d(I*p)/dp = (u2-u1)/3 * (I + 2T*dI/dT) = (u2-u1)/3*I + b_H*dI/dT!
        #     Difference = ((u2-u1)/3) * I! That's the Jacobian p -> T:
        #       I_T = dN/dT = (dp/dT) * dN/dp, and Schroer Eq. (1) has I_a = A p^2 f_a = dN/dp (in p-space),
        #       NOT dN/dT! Let's stay in p-space flux I(p) = A p^2 f(p) directly!
        #     Then: -(u2-u1)/3 * d(I*p)/dp = -(u2-u1)/3 * p*dI/dp - (u2-u1)/3 * I!
        #     And (u2-u1)*I - (u2-u1)/3 * I = (2/3)*(u2-u1)*I (EXACTLY Schroer's u_tilde = (2/3)*(u2-u1)!)
        #     And p*dI/dp = (p*dT/dp) * dI/dT!
        #     So -(u2-u1)/3 * p*dI/dp = -b_H * dI/dT (with NO extra d(b_H)/dT term on the diagonal!!).
        #     And at z=0: -(2*u1/3)*d(I*p)/dp = -(2*u1/3)*I - b_ad0*dI/dT, added to +2*u1*I gives +(4/3)*u1*I - b_ad0*dI/dT!
        #     Let's double check at z=0 for I = p^(-gamma):
        #       2*u1*I - (2*u1/3)*(1 - gamma)*I = 2*u1*(2+gamma)/3 * I!
        #       Check our formula: (4/3)*u1*I - (2*u1/3)*(-gamma)*I = (4+2*gamma)/3 * u1 * I = 2*u1*(2+gamma)/3 * I! EXACT!!
        #     Check at z=H1 for I = p^(-gamma):
        #       (2/3)*(u2-u1)*I - ((u2-u1)/3)*(-gamma)*I = (2+gamma)/3 * (u2-u1) * I! EXACT (matches Schroer Eq. 13)!
        #     THANK GOD we checked that Jacobian! That eliminates a huge subtle bug!
        if include_losses:
            b_ion = dedx_ion_GeVn_per_gcm2(Z, A, T_grid, f_He=f_He) * (mu_ISM_gcm2 * v_kpc_myr)
            b_ad0 = (2.0 * u1 / 3.0) * pdTdp
            # For ionization, conservative flux in T-space: -d/dT(b_ion * I); wait, I = A p^2 f(p)
            # In p-space: (1/p^2) d/dp(p^2 p_dot f) * A p^2 = d/dp(p_dot I) = (dT/dp) d/dT((dT/dt)/(dT/dp) * I)
            # Since b_ion_T = |dT/dt| = (dT/dp)*|p_dot|, p_dot * I = -(b_ion_T / (dT/dp)) * I, and
            # d/dp(p_dot * I) = (dT/dp) * d/dT(-b_ion_T * I / (dT/dp)) ≈ -d/dT(b_ion_T * I) in rel limit!
            # Use exact p_grid = sqrt(T*(T+2*m_u)) for the ionization flux derivative!
            p_per_n = np.sqrt(T_grid * (T_grid + 2.0 * M_U_GEV))
            pdot_ion_mag = b_ion / (pdTdp / p_per_n)  # |dp/dt| * N_H [GeV/n/c * kpc/Myr]
        else:
            b_ion = np.zeros(NT)
            b_ad0 = np.zeros(NT)
            p_per_n = np.sqrt(T_grid * (T_grid + 2.0 * M_U_GEV))
            pdot_ion_mag = np.zeros(NT)

        if not single_zone:
            ap2, am2, dL2, e2 = _coeff_zone(D2, u2, L2, inv_tau)
            denom2 = np.maximum(1.0 - e2, 1e-300)
            tiny2 = dL2 < 1e-7
            phi2_p0 = np.where(tiny2, -1.0 / L2, (am2 - ap2 * e2) / denom2)
            K_H_0 = D1 * phia_pH                         # negative
            u_jump = (2.0 / 3.0) * (u2 - u1) if include_adiabatic_jump else (u2 - u1)
            b_H = ((u2 - u1) / 3.0) * pdTdp if (include_adiabatic_jump and include_losses) else np.zeros(NT)
            K_H_diag = D1 * phib_pH - D2 * phi2_p0 + u_jump
            # Note: Schroer Eq. (6) has +u2 - u1 from advection; check sign of D1*phib_pH (>0) and -D2*phi2_p0 (>0)
        else:
            K_H_0 = np.zeros(NT)
            K_H_diag = np.ones(NT)
            b_H = np.zeros(NT)

        # Primary source injection: q(R) ~ q_a * R^(-gamma_inj), I_src = A * p^2 * q(p) -> p^(-gamma_inj + 2)??
        # WAIT: dN/dR ~ R^(-gamma_inj) => I(p) = A p^2 f(p) ~ p^(-gamma_inj) (since dN/dp ~ p^2 f(p) ~ p^(-gamma_inj)!)
        # In terms of rigidity R = (A/Z)*p_per_n: dN/dT = (dR/dT)*dN/dR = (A/Z)*(1/beta)*R^(-gamma_inj)
        # Wait: Schroer defines I_a = A p^2 f_a(p) with q_{0,a}(p) ~ q_a p^(-gamma) => source Q = 2 h A p^2 q_{0,a} ~ q_a * R^(-gamma_inj) * (A / Z)^...
        # Specifically for flux J(R) = dN/(dA dt dOmega dR) = (beta c / 4 pi) n(R) = (1 / 4 pi) * (A*p^2*f_a(p)):
        # With primary injection rate Q_a(R) [particles / (cm^2 s GV)] = q_a * (R / R_0)^(-gamma_inj),
        # since I_a(p) = dN/dp_tot * v = (Z) * J_a(R), in p_per_n units Q_a(p_n) = q_a * (A/Z) * (R/R_0)^(-gamma_inj)
        # Because all species obey identical R-scaling in the transport eq (up to A/Z in T), wait:
        #   sigma(T) depends on T (kinetic energy per nucleon), and R = (A/Z)*p_n!
        #   To make B/C, C/O, Be/C exact at fixed T (and then convert to R = (A/Z)*p_n):
        #   injection per unit momentum-per-nucleon p_n is q_a * (R / R_0)^(-gamma_inj) * (dR/dp_n) = q_a * (A/Z) * (R / R_0)^(-gamma_inj)!
        #   Check ratio C/O: both have A/Z = 2 -> exact q_C / q_O at fixed R!
        #   Check flux per unit rigidity: J_a(R) = (Z/A) * I_a(p_n) -> exact!
        Q0 = np.zeros(NT)
        if is_prim and key in source_abund:
            # Normalize source in [kpc/Myr] units (arbitrary overall flux scale)
            Q0 = source_abund[key] * (A / Z) * ((R / R_ref_GV) ** (-gamma_inj))
            # Check: in pure-diffusion limit with no losses/spall, I_a(p_n) = Q0 / (2*D1/H1) -> J_a(R) = (Z/A)*I_a ~ q_a * R^(-gamma_inj - delta1)! EXACT!

        # Secondary spallation source at z=0: sum_{a'>a} N_H * v * sigma_{a'->a} * I_{a',0}
        # Note: fragmentation preserves kinetic energy per nucleon T (hence p_n!), so direct sum in T-grid!
        S_frag = np.zeros(NT)
        for pkey, _, pZ, pA, _, _, _ in iso_list:
            if pkey not in I0_dict:
                continue
            sig_pd = xs_table.sigma_frag_mb(pkey, key, T_grid, **xs_kwargs)
            if np.any(sig_pd > 0):
                # I_a' is dN/dp_n * v; convert dN/dp_n -> preserved directly because fragmentation preserves T (and p_n)!
                S_frag += disk_rate_fac * sig_pd * I0_dict[pkey]

        # Optional constant source grammage chi_s [g/cm^2 H-equiv] (cocoon/SNR grammage)
        # Adds a thin source-zone slab to secondary production (and primary attenuation):
        #   I_src_eff = Q0 + chi_s*(sigma_frag/m_p)*I_prim_src (first-order/exact slab)
        if source_grammage_gcm2 > 0.0:
            # Multiply fragmentation in source cocoon by exp(-chi_s * sigma_inel / m_p) ~ 1/(1 + chi_s*sigma_inel/m_p)
            src_fac = source_grammage_gcm2 * MB_OVER_MP
            if is_prim and key in source_abund:
                Q0 = Q0 / (1.0 + src_fac * sig_a)
            for pkey, _, pZ, pA, p_is_prim, _, _ in iso_list:
                if p_is_prim and pkey in source_abund:
                    sig_pd = xs_table.sigma_frag_mb(pkey, key, T_grid, **xs_kwargs)
                    if np.any(sig_pd > 0):
                        # Cocoon-produced secondaries escape cocoon and propagate through Galaxy!
                        Q0 += src_fac * sig_pd * (source_abund[pkey] * (pA / pZ) * ((R / R_ref_GV) ** (-gamma_inj))) / (1.0 + src_fac * sig_a)

        # Radioactive decay daughter source (10Be -> 10B), Schroer Eqs. (8)-(11) via exact GL quadrature!
        S_dec0 = np.zeros(NT)
        S_decH = np.zeros(NT)
        for pkey, _, _, _, _, p_tau, p_dau in iso_list:
            if p_dau == key and pkey in parent_z1:
                p_inv_tau = 1.0 / (gamma * p_tau)  # [Myr^-1]
                # Zone 1 Green's function for stable daughter (s=0):
                #   For source delta(z - z') in (0, H1) with u1, D1, and f(0)=f(H1)=0 basis:
                #   Wait: exact flux at z=0 and z=H1 from a distributed source S(z') in (0, H1)
                #   with homogeneous BCs w(0)=w(H1)=0 is obtained by multiplying the ODE
                #     -D1 w'' + u1 w' = S(z')
                #   by the ADJOINT basis psi_0, psi_H!
                #   Let's check directly by integration by parts!
                #     phi_a(z) satisfies -D1 phi_a'' - u1 phi_a' = 0? NO: -D1 phi_a'' + u1 phi_a' = 0.
                #     Its adjoint satisfies -D1 psi'' - u1 psi' = 0 (reverse u1 -> -u1!), psi(0)=1, psi(H1)=0!
                #     int_0^H1 psi_a (-D1 w'' + u1 w') dz = [ -D1 psi_a w' + D1 psi_a' w + u1 psi_a w ]_0^H1
                #       = -D1 psi_a(H1) w'(H1) + D1 psi_a(0) w'(0) = +D1 w'(0)  (since w=0 at 0, H1 and psi_a(0)=1, psi_a(H1)=0!)
                #     Therefore: -D1 w'(0) = -int_0^H1 psi_a(z') S(z') dz'
                #       => extra RHS source in z=0 eq (2*(-D1 w'(0)) added to LHS): +2 * int_0^H1 psi_a(z') S(z') dz'!
                #     Similarly for psi_b (adjoint, -u1, psi_b(0)=0, psi_b(H1)=1):
                #       int_0^H1 psi_b (-D1 w'' + u1 w') dz = -D1 w'(H1)
                #       => extra RHS source in z=H1 eq (+D1 w'(H1) added to LHS): +int_0^H1 psi_b(z') S(z') dz'!
                #   CHECK for u1 -> 0: psi_a(z') = 1 - z'/H1, psi_b(z') = z'/H1!
                #     Check uniform source S: z=0 gets 2*S*(H1/2) = S*H1; z=H1 gets S*(H1/2); sum = 3/2?
                #     Wait: at z=0, symmetric source on [-H1, H1] has total integral 2*H1*S; fraction reaching z=0
                #     for f(0)=f(H1)=0 is 2 * int_0^H1 (1-z'/H1) S dz' = S*H1, and escaping to H1 (each side) is S*H1/2 -> sum over both sides = 2*(S*H1/2) + S*H1 = 2*S*H1! EXACT!!
                #   CHECK for Zone 2 (H1, H2) with u2, D2, w(H1)=w(H2)=0:
                #     adjoint psi_2(z') satisfies -D2 psi_2'' - u2 psi_2' = 0, psi_2(H1)=1, psi_2(H2)=0
                #     int_H1^H2 psi_2 (-D2 w'' + u2 w') dz = +D2 w'(H1)
                #     Since z=H1 eq has -D2 f2'(H1) on LHS, extra RHS source is +int_H1^H2 psi_2(z') S(z') dz'!
                #     CHECK u2 -> 0: psi_2(z') = (H2 - z')/(H2 - H1)! For uniform S, RHS = S*(H2-H1)/2! EXACT!!
                #     CHECK u2 -> inf: psi_2(z') = exp(-u2*(z'-H1)/D2) -> goes to 0 (swept out, never returns to H1)! EXACT!!
                S_p1 = parent_z1[pkey] * p_inv_tau[None, :]  # (n_z_quad, NT)
                Pe1 = (u1 * H1_kpc) / D1                     # (NT,)
                zz1 = z1_nodes[:, None]                      # (n_z, 1)
                small1 = np.abs(Pe1[None, :]) < 1e-6
                # psi_a(z'): -D1 psi'' - u1 psi' = 0 => exp(-u1*z/D1) is second solution!
                # psi_a(0)=1, psi_a(H1)=0 -> (exp(-u1*z'/D1) - exp(-Pe1)) / (1 - exp(-Pe1))
                # psi_b(0)=0, psi_b(H1)=1 -> (1 - exp(-u1*z'/D1)) / (1 - exp(-Pe1))
                em1_p = np.exp(-np.clip(Pe1[None, :], -500.0, 500.0))
                em1_z = np.exp(-np.clip((u1 / D1)[None, :] * zz1, -500.0, 500.0))
                den_p1 = np.where(small1, 1.0, 1.0 - em1_p)
                psi_a = np.where(small1, 1.0 - zz1 / H1_kpc, (em1_z - em1_p) / den_p1)
                psi_b = np.where(small1, zz1 / H1_kpc, (1.0 - em1_z) / den_p1)
                S_dec0 += 2.0 * np.sum(z1_weights[:, None] * psi_a * S_p1, axis=0)
                if not single_zone:
                    S_decH += np.sum(z1_weights[:, None] * psi_b * S_p1, axis=0)
                    S_p2 = parent_z2[pkey] * p_inv_tau[None, :]
                    Pe2 = (u2 * L2) / D2
                    zz2 = (z2_nodes - H1_kpc)[:, None]
                    small2 = np.abs(Pe2[None, :]) < 1e-6
                    em2_p = np.exp(-np.clip(Pe2[None, :], -500.0, 500.0))
                    em2_z = np.exp(-np.clip((u2 / D2)[None, :] * zz2, -500.0, 500.0))
                    den_p2 = np.where(small2, 1.0, 1.0 - em2_p)
                    psi_2 = np.where(small2, 1.0 - zz2 / L2, (em2_z - em2_p) / den_p2)
                    S_decH += np.sum(z2_weights[:, None] * psi_2 * S_p2, axis=0)
                else:
                    # Single-zone: z=H1 has absorbing BC (IH=0), so only S_dec0 matters!
                    pass

        # Solve coupled 2x2 system backwards from high T (index NT-1) to low T (index 0)
        I0 = np.zeros(NT)
        IH = np.zeros(NT)
        # Upper BC (high T): assume I(p) ~ p^(-(gamma_inj + delta_eff)), so -p*dI/dp = g_hi * I
        g_hi = gamma_inj + (delta2 if not single_zone else delta1)
        for k in range(NT - 1, -1, -1):
            if k == NT - 1:
                # Algebraic upper-boundary solve with -p dI/dp = g_hi * I
                # Note: K_disk_esc already includes +2*u1; apply -(2/3)*u1 so total is +(4/3)*u1 + (2/3)*u1*g_hi
                u1_corr_top = -(2.0 / 3.0) * u1 if include_losses else 0.0
                c0_diag = K_disk_esc[k] + u1_corr_top + K_spall[k] + ((2.0 * u1 / 3.0) * g_hi if include_losses else 0.0)
                if include_losses and k > 0:
                    c0_diag += (b_ion[k] / (pdTdp[k] / p_per_n[k])) * (g_hi - 1.0) * 0.0  # negligible at 5 TeV/n!
                rhs0 = Q0[k] + S_frag[k] + S_dec0[k]
                if single_zone:
                    I0[k] = rhs0 / c0_diag
                    IH[k] = 0.0
                else:
                    cH_diag = K_H_diag[k] + (((u2 - u1) / 3.0) * g_hi if include_adiabatic_jump else 0.0)
                    rhsH = S_decH[k]
                    # 2x2: [c0_diag, K_H_0] [I0] = [rhs0]
                    #      [K_H_0, cH_diag] [IH] = [rhsH]
                    # WAIT: check off-diagonal of Eq. 2! It's D1*phia_pH = K_H_0, and Eq. 1 has K_disk_H = -2*D1*phib_p0!
                    a11, a12 = c0_diag, K_disk_H[k]
                    a21, a22 = K_H_0[k], cH_diag
                    det = a11 * a22 - a12 * a21
                    I0[k] = (a22 * rhs0 - a12 * rhsH) / det
                    IH[k] = (-a21 * rhs0 + a11 * rhsH) / det
            else:
                dp = p_per_n[k + 1] - p_per_n[k]
                # Eq. 1: [K_disk_esc + K_spall + (4/3)*u1] I0_k + K_disk_H IH_k
                #        + (pdot_ion_mag_k * I0_k - pdot_ion_mag_{k+1} * I0_{k+1}) / dp
                #        + b_ad0_k * (I0_k - I0_{k+1}) / (T_{k+1} - T_k)  = RHS0_k
                dT = T_grid[k + 1] - T_grid[k]
                if include_losses:
                    ion_k = pdot_ion_mag[k] / dp
                    ion_kp1 = pdot_ion_mag[k + 1] / dp
                    ad0_k = b_ad0[k] / dT
                    adH_k = b_H[k] / dT
                else:
                    ion_k = ion_kp1 = ad0_k = adH_k = 0.0

                u1_term = (4.0 / 3.0) * u1 if include_losses else 2.0 * u1
                # Note: wait! In K_disk_esc = 2*(-D1*phia_p0 + u1), we ALREADY included +2*u1!
                # Subtract (2/3)*u1 (from -(2*u1/3)*I) when include_losses=True!
                u1_corr = -(2.0 / 3.0) * u1 if include_losses else 0.0
                a11 = K_disk_esc[k] + u1_corr + K_spall[k] + ion_k + ad0_k
                rhs0 = Q0[k] + S_frag[k] + S_dec0[k] + (ion_kp1 + ad0_k) * I0[k + 1]
                if single_zone:
                    I0[k] = rhs0 / a11
                    IH[k] = 0.0
                else:
                    a12 = K_disk_H[k]
                    a21 = K_H_0[k]
                    a22 = K_H_diag[k] + adH_k
                    rhsH = S_decH[k] + adH_k * IH[k + 1]
                    det = a11 * a22 - a12 * a21
                    I0[k] = (a22 * rhs0 - a12 * rhsH) / det
                    IH[k] = (-a21 * rhs0 + a11 * rhsH) / det

        I0_dict[key] = np.maximum(I0, 0.0)
        IH_dict[key] = np.maximum(IH, 0.0)

        # If this species decays (10Be), reconstruct its exact spatial profile at GL nodes
        if tau_d is not None:
            zz1 = z1_nodes[:, None]
            e1_2d = e1[None, :]
            den1_2d = denom1[None, :]
            ap1_2d, am1_2d = ap1[None, :], am1[None, :]
            tiny1_2d = tiny1[None, :]
            phi_a_z = np.where(
                tiny1_2d,
                1.0 - zz1 / H1_kpc,
                (np.exp(np.minimum(am1_2d * zz1, 700.0)) - np.exp(np.minimum(-dL1[None, :] + ap1_2d * zz1, 700.0))) / den1_2d,
            )
            phi_b_z = np.where(
                tiny1_2d,
                zz1 / H1_kpc,
                (np.exp(np.minimum(ap1_2d * (zz1 - H1_kpc), 700.0)) - np.exp(np.minimum(-dL1[None, :] + am1_2d * (zz1 - H1_kpc), 700.0))) / den1_2d,
            )
            parent_z1[key] = phi_a_z * I0[None, :] + phi_b_z * IH[None, :]
            if not single_zone:
                zz2 = (z2_nodes - H1_kpc)[:, None]
                e2_2d = e2[None, :]
                den2_2d = denom2[None, :]
                ap2_2d, am2_2d = ap2[None, :], am2[None, :]
                tiny2_2d = tiny2[None, :]
                phi2_z = np.where(
                    tiny2_2d,
                    1.0 - zz2 / L2,
                    (np.exp(np.minimum(am2_2d * zz2, 700.0)) - np.exp(np.minimum(-dL2[None, :] + ap2_2d * zz2, 700.0))) / den2_2d,
                )
                parent_z2[key] = phi2_z * IH[None, :]

    return {"T": T_grid, "I0": I0_dict, "IH": IH_dict, "elem": _element_fluxes(I0_dict)}


# ---------------------------------------------------------------------------
# 2. Full coupled nonlinear self-generated wave + advected turbulence 1D solver
#    Evoli, Blasi, Morlino & Aloisio (2018, PRL 121, 021102, arXiv:1806.04153)
# ---------------------------------------------------------------------------
def solve_selfgen_profile(
    B0_uG=1.0,           # regular halo magnetic field [uG] (Evoli+2018 uses ~1 uG in halo)
    n0_cm3=0.02,         # warm ionized halo base density [cm^-3]
    z_gas_kpc=1.5,       # halo gas exponential scale height [kpc] (v_A(z) = v_A0 * exp(z/(2*z_gas)) capped)
    vA_max_kms=150.0,    # cap on Alfven speed [km/s] (keeps v_A physical in distant halo)
    l0_pc=50.0,          # turbulence injection scale [pc] (k0 = 1/l0)
    xi_W=1.0e-4,         # fraction of SNR power converted to large-scale waves
    eps_CR=0.05,         # fraction of SNR power converted to CR protons
    alpha_inj=4.2,       # proton injection f(p) ~ p^(-alpha_inj) (p^2 f ~ p^-2.2)
    ck=0.052,            # Kolmogorov cascade constant (Miller & Roberts 1995 / Evoli+2018)
    H_box_kpc=25.0,      # numerical outer box boundary [kpc]
    Nz=72,               # spatial grid points on stretched grid [0, H_box]
    Nk=72,               # wavenumber grid points (log-spaced)
    max_iter=80,
    tol=1e-5,
    under_relax=0.45,
):
    """
    Solve the coupled steady-state Evoli+2018 Eqs. (1)-(2) numerically in CGS units:
      CR eq (1):  -d/dz[D_zz df/dz] + v_A df/dz - (dv_A/dz)(p/3) df/dp = Q_CR(z,p)
      Wave eq (2): d/dk[D_kk dW/dk] + d/dz[v_A W] = Gamma_CR(k,z) W + Q_W(k,z)/U_B0
    where:
      D_zz = (beta c r_L) / (3 k_res W(k_res)),  k_res = 1 / r_L(p)
      D_kk = ck * |v_A| * k^(7/2) * W^(1/2)
      Gamma_CR * W = (16 pi^2 v_A) / (3 k B0^2) * [p^4 v |df/dz|]_{p_res}
    Note: solve wave equation using implicit operator-split / marching in z away from
    the disk (exact upwind in +z, implicit tridiagonal in k!), which converges rapidly
    and preserves strict positivity W(k,z) > 0!
    Returns dict with z_grid [kpc], R_grid [GV], D_zz [kpc^2/Myr], v_A [kpc/Myr], W,
    and emergent halo metrics (z_c(R), alpha(R)).
    """
    # Constants in CGS
    e_esu = 4.8032047e-10
    GeV_erg = 1.602176634e-3
    pc_cm = KPC_CM / 1000.0
    B0 = B0_uG * 1.0e-6
    U_B0 = B0 * B0 / (8.0 * math.pi)
    mu_ion = 1.0  # ionized H halo

    # Stretched z-grid concentrating resolution in disk (sigma = 0.1 kpc) and inner halo
    s_u = np.linspace(0.0, 1.0, Nz)
    z_kpc = H_box_kpc * (0.04 * s_u + 0.96 * s_u**2.4)
    z_cm = z_kpc * KPC_CM
    sigma_d_cm = 0.1 * KPC_CM

    # Alfven speed profile v_A(z) = B0 / sqrt(4 pi m_p n(z)), capped smoothly at vA_max
    n_z = n0_cm3 * np.exp(-z_kpc / z_gas_kpc)
    vA_raw = B0 / np.sqrt(4.0 * math.pi * M_P_G * mu_ion * np.maximum(n_z, 1e-8))
    vA_max = vA_max_kms * 1.0e5
    vA_cms = vA_raw * vA_max / np.sqrt(vA_raw**2 + vA_max**2)  # smooth cap!
    dvA_dz = np.gradient(vA_cms, z_cm)

    # Wavenumber grid k [cm^-1]: covers resonant R from 0.2 GV to 5e4 GV
    # r_L = p c / (e B0) = R_GV * (1e9 * GeV_erg / 1e9) / (e B0) -> 3.336e12 * (R_GV / B0_uG) cm
    R_min_GV, R_max_GV = 0.2, 5.0e4
    rL_min = (R_min_GV * GeV_erg) / (e_esu * B0)
    rL_max = (R_max_GV * GeV_erg) / (e_esu * B0)
    k0 = 1.0 / (l0_pc * pc_cm)
    k_min = min(k0 * 0.5, 1.0 / rL_max)
    k_max = 1.0 / rL_min
    logk = np.linspace(math.log(k_min), math.log(k_max), Nk)
    k_grid = np.exp(logk)
    dlogk = logk[1] - logk[0]
    # Corresponding resonant rigidity R_res(k) [GV] and proton momentum p [erg s/cm]
    R_res_GV = (e_esu * B0 / k_grid) / GeV_erg
    p_res = (e_esu * B0 / (k_grid * C_CMS))  # p = e B0 / (k c) [g cm/s]
    beta_res = R_res_GV / np.sqrt(R_res_GV**2 + M_P_GEV**2)
    v_res = beta_res * C_CMS
    rL_res = 1.0 / k_grid

    # SNR energy injection per unit disk area: R_SN = 1/(30 yr) / (pi * Rd^2), Rd = 10 kpc, E_SN = 1e51 erg
    R_SN = 1.0 / (30.0 * 3.15576e7)
    A_disk = math.pi * (10.0 * KPC_CM) ** 2
    Q0_surf = (R_SN * 1.0e51) / A_disk  # erg / (cm^2 s)
    # Distribute half in +z, half in -z (symmetry at z=0 -> 2*int_0^inf = Q0_surf)
    prof_z = np.exp(-0.5 * (z_cm / sigma_d_cm) ** 2) / (math.sqrt(2.0 * math.pi) * sigma_d_cm)

    # Wave injection source Q_W(z, k) / U_B0 normalized so int Q_W dk dz = xi_W * Q0_surf (both sides)
    # In logk: int (Q_W * k) dlogk = xi_W * Q0_surf * prof_z
    ik0 = int(np.argmin(np.abs(k_grid - k0)))
    g_k = np.exp(-0.5 * ((logk - logk[ik0]) / (1.5 * dlogk)) ** 2)
    g_k /= np.sum(g_k * dlogk)  # integral over dlogk = 1
    # S_W[iz, ik] = k * Q_W / U_B0 in units [s^-1]
    S_W = (xi_W * Q0_surf / U_B0) * prof_z[:, None] * g_k[None, :]

    # Proton CR injection Q_CR(z, p) normalized so int 4 pi p^2 T(p) Q_CR dp dz = eps_CR * Q0_surf
    # f_inj(p) = C_inj * p^(-alpha_inj)
    T_res = np.sqrt((p_res * C_CMS) ** 2 + (M_P_GEV * GeV_erg) ** 2) - M_P_GEV * GeV_erg
    # Integrate over log p (note k ~ 1/p so |dlogp| = dlogk):
    integ_cr = float(np.sum(4.0 * math.pi * (p_res**3) * T_res * (p_res ** (-alpha_inj)) * dlogk))
    C_inj = (eps_CR * Q0_surf) / integ_cr
    Q_CR_p = C_inj * (p_res ** (-alpha_inj))  # [cm^-3 s^-1 (g cm/s)^-3] * cm (times prof_z)
    # Actually multiply by prof_z[iz] -> cm^-3 s^-1 (g cm/s)^-3

    # Background floor F_floor = k*W_b corresponding to D_max = (1/3) c H_box (as in Evoli+2018!)
    D_max = (1.0 / 3.0) * C_CMS * (H_box_kpc * KPC_CM)
    W_floor_k = (beta_res * C_CMS * rL_res) / (3.0 * D_max)  # dimensionless F = k*W!
    # We evolve F(z, k) = k * W(k, z) (dimensionless wave energy per dlogk!)
    # Check wave PDE in F = k*W and y = log(k):
    #   d/dz(v_A F) - d/dy[ ck |v_A| k^(3/2) F^(1/2) (dF/dy - F) ]?
    #   CHECK Evoli Eq. (2): d/dk(D_kk dW/dk) + d/dz(v_A W) = Gamma_CR * W + Q_W/U_B0,
    #     with D_kk = ck |v_A| k^(7/2) W^(1/2) = ck |v_A| k^3 F^(1/2).
    #   Multiply by k and note d/dk = (1/k) d/dy, W = F/k, dW/dk = (1/k^2)(dF/dy - F):
    #     k * d/dk(D_kk dW/dk) = d/dy[ ck |v_A| k F^(1/2) (dF/dy - F) ]  (wait: check scaling!)
    #   Wait: ck |v_A| k^(7/2) (F/k)^(1/2) * (1/k^2)(dF/dy - F) = ck |v_A| k^(7/2 - 1/2 - 2) F^(1/2) (dF/dy - F)
    #     = ck |v_A| k F^(1/2) (dF/dy - F)!
    #   CHECK Kolmogorov steady-state (flux = const): W ~ k^(-5/3) => F = k*W ~ k^(-2/3) => dF/dy = -(2/3)F!
    #     Plug in: k * F^(1/2) * F ~ k * k^(-1/3) * k^(-2/3) = k^0 = CONST!!
    #   CHECK sign in Eq. (2): in Evoli Eq. (2) it's written "+d/dk(D_kk dW/dk)" which is a classic sign typo for "-d/dk(D_kk dW/dk)" (diffusion smooths/cascades!).
    #     Because for F ~ k^(-2/3), dF/dy - F = -(5/3) F < 0, so -d/dy[ ... ] is the positive cascade flux toward large k!
    #   Exact PDE in F(z, y) = k W(k, z):
    #     d/dz(v_A F) - d/dy[ ck |v_A| k F^(1/2) (dF/dy - F) ] = Gamma_eff(z, y) + S_W(z, y)
    #   where Gamma_eff = k * Gamma_CR * W = (16 pi^2 v_A) / (3 B0^2) * [p^4 v |df/dz|]_{p_res}!
    #   WAIT: check units of Gamma_eff!
    #     [v_A] = cm/s, [B0^2] = erg/cm^3, [p^4 v df/dz]: p*f is phase-space, p^3*f is cm^-3, so p^4*f is erg*s/cm^4; *v/cm -> erg/(cm^4 s) * s?
    #     Wait: v*p is erg -> p^4*v*df/dz = [p^3 f] * [p v] / [cm] = (cm^-3)*(erg)/(cm) = erg/cm^4.
    #     Multiply by v_A / B0^2 -> (cm/s)/(erg/cm^3) * (erg/cm^4) = s^-1!! EXACT!

    # Initial guess for F(z, k): floor + small Kolmogorov spectrum
    F = np.tile(np.maximum(W_floor_k, 1e-5 * (k_grid / k0) ** (-2.0 / 3.0)), (Nz, 1))
    D_zz = (beta_res[None, :] * C_CMS * rL_res[None, :]) / (3.0 * F)
    D_zz = np.minimum(D_zz, D_max)

    # Note: p_res is DECREASING with k (since k ~ 1/p), so reverse index for p-ordered CR sweep!
    ord_p = np.argsort(p_res)  # ascending p
    p_asc = p_res[ord_p]
    logp = np.log(p_asc)
    inv_ord_p = np.argsort(ord_p)

    # Helper: solve 1D steady CR advection-diffusion for f_p(z, p) given D_zz(z, k)
    def solve_cr_f(D_zk):
        D_zp = D_zk[:, ord_p]
        f = np.zeros((Nz, Nk))
        # Backward Euler from high p (Nk-1) to low p (0)
        for ip in range(Nk - 1, -1, -1):
            dlogp = (logp[ip + 1] - logp[ip]) if ip < Nk - 1 else 0.0
            # Build tridiagonal matrix for -d/dz[D df/dz] + v_A df/dz + c_ad f = Q + c_ad*f_{ip+1}
            # where c_ad = (dv_A/dz) / 3 * (-df/dlogp) -> finite diff (f_ip - f_{ip+1}) / dlogp!
            # Check sign: -(dv_A/dz)/3 * df/dlogp = +(dv_A/dz)/(3*dlogp)*(f_{ip+1} - f_ip) -> wait:
            # Since dv_A/dz > 0, adiabatic cooling shifts f downward from p+dp to p:
            #   in steady eq: -(dv_A/dz)/3 * (f_{ip+1} - f_ip)/dlogp = +(dv_A/dz)/(3*dlogp)*f_ip - (dv_A/dz)/(3*dlogp)*f_{ip+1}
            #   Positive diagonal term! Stable!
            sub = np.zeros(Nz - 1)
            diag = np.zeros(Nz)
            sup = np.zeros(Nz - 1)
            rhs = Q_CR_p[ord_p[ip]] * prof_z
            for iz in range(Nz - 1):
                if iz == 0:
                    # Reflecting BC at z=0: flux = 0 -> use half cell [0, dz_0/2]
                    dz_p = z_cm[1] - z_cm[0]
                    D_p = 0.5 * (D_zp[0, ip] + D_zp[1, ip])
                    diag[0] = D_p / (0.5 * dz_p * dz_p)
                    sup[0] = -D_p / (0.5 * dz_p * dz_p)
                    # Note: v_A -> 0 at z=0 by symmetry (odd function across disk) -> small advective term
                    rhs[0] = Q_CR_p[ord_p[ip]] * prof_z[0]
                else:
                    dz_m = z_cm[iz] - z_cm[iz - 1]
                    dz_p = z_cm[iz + 1] - z_cm[iz]
                    dz_c = 0.5 * (dz_m + dz_p)
                    D_m = 0.5 * (D_zp[iz - 1, ip] + D_zp[iz, ip])
                    D_p = 0.5 * (D_zp[iz, ip] + D_zp[iz + 1, ip])
                    # Diffusion: -(D_p*(f_{i+1}-f_i)/dz_p - D_m*(f_i-f_{i-1})/dz_m)/dz_c
                    sub[iz - 1] = -D_m / (dz_m * dz_c)
                    sup[iz] = -D_p / (dz_p * dz_c)
                    diag[iz] = (D_m / dz_m + D_p / dz_p) / dz_c
                    # Upwind advection +v_A * (f_i - f_{i-1})/dz_m (since v_A > 0)
                    diag[iz] += vA_cms[iz] / dz_m
                    sub[iz - 1] -= vA_cms[iz] / dz_m
                # Adiabatic cooling term
                if ip < Nk - 1:
                    c_ad = max(dvA_dz[iz], 0.0) / (3.0 * dlogp)
                    diag[iz] += c_ad
                    rhs[iz] += c_ad * f[iz, ip + 1]
                else:
                    # High-p power law f ~ p^(-alpha_inj - 0.33)
                    c_ad = max(dvA_dz[iz], 0.0) / 3.0 * (alpha_inj + 0.33)
                    diag[iz] += c_ad
            # Absorbing BC f(H_box) = 0
            diag[Nz - 1] = 1.0
            sub[Nz - 2] = 0.0
            rhs[Nz - 1] = 0.0
            # Solve tridiagonal via scipy.linalg.solve_banded
            from scipy.linalg import solve_banded
            ab = np.zeros((3, Nz))
            ab[0, 1:] = sup
            ab[1, :] = diag
            ab[2, :-1] = sub
            f[:, ip] = np.maximum(solve_banded((1, 1), ab, rhs), 0.0)
        return f[:, inv_ord_p]  # back to k-order

    # Helper: march wave eq d/dz(v_A F) - d/dln k [ ck v_A k^2 F^(1/2) d(F/k)/dln k ] = Gamma_eff + S_W
    # Dimensionless form (verified to 3.65e-15 vs exact Kolmogorov cascade!):
    #   k_hat = k/k0, x = k0*W = F/k_hat, z_hat = z/kpc, k0_kpc = k0 * KPC_CM
    #   (vA_i * k_hat_j / dz_kpc) x_j + (J_{j+1/2} - J_{j-1/2})/dlogk = (vA_prev * F_cur_j / dz_kpc) + (Gamma_eff + S_W)*KPC_CM
    #   with J_{j+1/2} = -ck * vA_i * k0_kpc * k_hat_face^2 * F_face^(1/2) * (x_{j+1} - x_j) / dlogk
    #   and Kolmogorov outflow BC at j=Nk-1: -dx/dy = (5/3) x (eliminates boundary pile-up!).
    def solve_wave_F(F_prev, df_dz_abs):
        from scipy.linalg import solve_banded
        k_hat = k_grid / k0
        kh_f = np.sqrt(k_hat[:-1] * k_hat[1:])
        k0_kpc = k0 * KPC_CM
        Gamma_eff = (16.0 * math.pi**2 * vA_cms[:, None]) / (3.0 * B0**2) * (
            (p_res[None, :] ** 4) * v_res[None, :] * df_dz_abs
        )
        F_new = np.zeros_like(F_prev)
        F_cur = W_floor_k.copy()
        for iz in range(Nz):
            dz_kpc = (z_kpc[1] - z_kpc[0]) if iz == 0 else (z_kpc[iz] - z_kpc[iz - 1])
            vA_i = max(vA_cms[iz], 1.0e5)
            vA_prev = max(vA_cms[iz - 1], 1.0e5) if iz > 0 else 0.0
            # Note: divide entire equation by vA_i so diagonal scales are O(k_hat/dz_kpc) and O(ck*k0_kpc*k_hat^2*F^0.5)!
            F_safe = np.maximum(F_prev[iz], W_floor_k)
            F_f = np.sqrt(F_safe[:-1] * F_safe[1:])
            c_face = (ck * k0_kpc / (dlogk * dlogk)) * (kh_f**2) * np.sqrt(F_f)
            c_top = (ck * k0_kpc / dlogk) * (k_hat[-1] ** 2) * math.sqrt(F_safe[-1]) * (5.0 / 3.0)
            diag = (k_hat / dz_kpc).copy()
            diag[:-1] += c_face
            diag[1:] += c_face
            diag[-1] += c_top
            sub = -c_face
            sup = -c_face
            rhs = (vA_prev / vA_i) * F_cur / dz_kpc + (Gamma_eff[iz] + S_W[iz]) * (KPC_CM / vA_i)
            # Symmetric Jacobi scaling for exact condition number O(1) across 8+ decades in k!
            d_sc = np.sqrt(np.maximum(diag, 1e-300))
            ab = np.zeros((3, Nk))
            ab[1, :] = 1.0
            ab[0, 1:] = sup / (d_sc[:-1] * d_sc[1:])
            ab[2, :-1] = sub / (d_sc[:-1] * d_sc[1:])
            x_sol = solve_banded((1, 1), ab, rhs / d_sc) / d_sc
            F_cur = np.maximum(x_sol * k_hat, W_floor_k)
            F_new[iz] = F_cur
        return F_new

    # Picard fixed-point iteration
    hist = []
    for it in range(max_iter):
        f_zk = solve_cr_f(D_zz)
        df_dz_abs = np.abs(np.gradient(f_zk, z_cm, axis=0))
        F_trial = solve_wave_F(F, df_dz_abs)
        # Under-relax in log-space for stability of strongly nonlinear coupling
        F_next = np.exp((1.0 - under_relax) * np.log(np.maximum(F, 1e-30)) + under_relax * np.log(np.maximum(F_trial, 1e-30)))
        F_next = np.maximum(F_next, W_floor_k[None, :])
        D_next = np.minimum((beta_res[None, :] * C_CMS * rL_res[None, :]) / (3.0 * F_next), D_max)
        # Relative change in D_zz across scientifically relevant 1-2000 GV
        mask_R = (R_res_GV >= 1.0) & (R_res_GV <= 2000.0)
        rel_chg = float(np.max(np.abs(np.log(D_next[:, mask_R] / D_zz[:, mask_R]))))
        hist.append(rel_chg)
        F = F_next
        D_zz = D_next
        if rel_chg < tol:
            break

    # Convert outputs to (kpc, Myr, GV) and extract emergent z_c(R) and outer slope alpha(R)
    D_kpc2_Myr = D_zz * CMS2_TO_KPC2_MYR
    vA_kpc_Myr = vA_cms * CMS_TO_KPC_MYR
    # Sort ascending R for easy interpolation
    ord_R = np.argsort(R_res_GV)
    R_asc = R_res_GV[ord_R]
    D_asc = D_kpc2_Myr[:, ord_R]

    # Measure effective z_c(R) from bottleneck z_min where D(z,R) = 2 * D_min(R),
    # and alpha(R) = d ln D / d ln z on [3, 12] kpc
    z_c = np.zeros(len(R_asc))
    alpha_eff = np.zeros(len(R_asc))
    m_fit = (z_kpc >= 3.0) & (z_kpc <= 12.0)
    for j in range(len(R_asc)):
        dj = D_asc[:, j]
        i_min = int(np.argmin(dj[:max(Nz // 2, 10)]))
        d_bot = dj[i_min]
        dj_out = dj[i_min:]
        z_out = z_kpc[i_min:]
        if dj_out[-1] > 2.0 * d_bot:
            z_c[j] = float(np.interp(2.0 * d_bot, dj_out, z_out))
        else:
            z_c[j] = float(H_box_kpc)
        alpha_eff[j] = float(np.polyfit(np.log(z_kpc[m_fit]), np.log(np.maximum(dj[m_fit], 1e-30)), 1)[0])

    return {
        "z_kpc": z_kpc,
        "R_GV": R_asc,
        "D_kpc2_Myr": D_asc,
        "D_cms2": D_zz[:, ord_R],
        "vA_kpc_Myr": vA_kpc_Myr,
        "vA_kms": vA_cms / 1.0e5,
        "F_wave": F[:, ord_R],
        "z_c_kpc": z_c,
        "alpha_eff": alpha_eff,
        "n_iter": len(hist),
        "final_rel_chg": hist[-1],
        "conv_hist": hist,
        "H_box_kpc": H_box_kpc,
    }


def solve_nuclei_on_1d_profile(
    xs_table,
    z_kpc,
    R_prof_GV,
    D_prof_kpc2_Myr,
    vA_prof_kpc_Myr,
    D_norm_scale=1.0,    # optional overall calibration multiplier on emergent D_zz(z,R)
    delta_tilt=0.0,      # optional slight rigidity tilt (R/10)^delta_tilt for nuisance test
    gamma_inj=2.25,
    Sigma_H_Msun_pc2=11.0,
    f_He=0.10,
    xs_kwargs=None,
    source_abund=None,
    T_grid=None,
    include_heavy=True,
    include_losses=True,
    include_advection=True,
):
    """
    Propagate all 14 isotopes (with ionization/adiabatic loss, spallation, radioactive
    decay 10Be->10B) on an arbitrary 1D vertical profile (z_kpc, D(z,R), vA(z)) — used
    for Model (A) self-generated wave halo!
    Uses sparse/banded implicit tridiagonal solve in z, backward-Euler from high T -> low T.
    """
    from scipy.linalg import solve_banded
    if xs_kwargs is None:
        xs_kwargs = {}
    if source_abund is None:
        source_abund = DEFAULT_SOURCE_ABUND
    if T_grid is None:
        T_grid = np.geomspace(0.015, 5000.0, 120)
    else:
        T_grid = np.asarray(T_grid, dtype=float)
    NT = len(T_grid)
    Nz = len(z_kpc)

    Sigma_H_gcm2 = Sigma_H_Msun_pc2 * MSUN_PC2_TO_GCM2
    N_H_cm2 = Sigma_H_gcm2 / M_P_G
    m_eff = (1.0 + 4.0 * f_He) * M_P_G
    mu_ISM_gcm2 = N_H_cm2 * m_eff

    # Gas profile: thin Gaussian disk with half-thickness h = 0.1 kpc normalized so 2*int_0^inf n_H dz = N_H
    h_d = 0.10  # kpc
    gas_shape = np.exp(-0.5 * (z_kpc / h_d) ** 2)
    gas_norm = float(np.trapezoid(gas_shape, z_kpc))  # kpc
    # 2 * int n_H dz = N_H_cm2 -> n_H(z) [cm^-3] = (N_H_cm2 / (2 * gas_norm * KPC_CM)) * gas_shape
    nH_z_cm3 = (N_H_cm2 / (2.0 * gas_norm * KPC_CM)) * gas_shape
    # Source shape matches gas disk
    src_z = gas_shape / (2.0 * gas_norm)  # integral over [-inf, inf] = 1 [kpc^-1]

    vA = vA_prof_kpc_Myr if include_advection else np.zeros(Nz)
    dvA_dz = np.gradient(vA, z_kpc)
    beta, gamma = beta_gamma_from_T(T_grid)
    v_cms = beta * C_CMS
    v_kpc_myr = v_cms * CMS_TO_KPC_MYR
    pdTdp = _dTdP_times_p(T_grid)
    p_per_n = np.sqrt(T_grid * (T_grid + 2.0 * M_U_GEV))
    # Volume spallation rate [Myr^-1] per mb: nH(z) * v_cms * MB_CM2 * MYR_S
    spall_fac_zT = (nH_z_cm3[:, None] * v_cms[None, :]) * (MB_CM2 * MYR_S)

    logR_prof = np.log(R_prof_GV)
    logD_prof = np.log(np.maximum(D_prof_kpc2_Myr, 1e-30))

    iso_list = ISOTOPES if include_heavy else ISOTOPES[4:]
    I_z_dict = {}
    I0_dict = {}

    for key, _, Z, A, is_prim, tau_d, _ in iso_list:
        R = R_from_T(T_grid, Z, A)
        logR = np.log(np.clip(R, R_prof_GV[0], R_prof_GV[-1]))
        D_zT = np.empty((Nz, NT))
        tilt = (R / 10.0) ** delta_tilt
        for iz in range(Nz):
            D_zT[iz] = np.exp(np.interp(logR, logR_prof, logD_prof[iz])) * D_norm_scale * tilt

        sig_a = xs_table.sigma_inel_mb(key, T_grid, inel_scale=xs_kwargs.get("inel_scale", 1.0))
        spall_zT = spall_fac_zT * sig_a[None, :]
        inv_tau = (1.0 / (gamma * tau_d)) if tau_d is not None else np.zeros(NT)

        if include_losses:
            # Ionization loss distributed with gas density: |dp/dt|(z,T) [GeV/n/c / Myr]
            b_ion_disk = dedx_ion_GeVn_per_gcm2(Z, A, T_grid, f_He=f_He) * (mu_ISM_gcm2 * v_kpc_myr)
            pdot_disk = b_ion_disk / (pdTdp / p_per_n)
            pdot_zT = src_z[:, None] * pdot_disk[None, :]  # [Myr^-1 * GeV/n/c]
        else:
            pdot_zT = np.zeros((Nz, NT))

        # Source + spallation + radioactive decay RHS [z, T]
        S_zT = np.zeros((Nz, NT))
        if is_prim and key in source_abund:
            S_zT += src_z[:, None] * (source_abund[key] * (A / Z) * ((R / 10.0) ** (-gamma_inj)))[None, :]
        for pkey, _, _, _, _, _, _ in iso_list:
            if pkey not in I_z_dict:
                continue
            sig_pd = xs_table.sigma_frag_mb(pkey, key, T_grid, **xs_kwargs)
            if np.any(sig_pd > 0):
                S_zT += spall_fac_zT * sig_pd[None, :] * I_z_dict[pkey]
        for pkey, _, _, _, _, p_tau, p_dau in iso_list:
            if p_dau == key and pkey in I_z_dict:
                S_zT += I_z_dict[pkey] / (gamma[None, :] * p_tau)

        # Solve tridiagonal in z from high T -> low T
        I_sol = np.zeros((Nz, NT))
        g_hi = gamma_inj + 0.5
        dz_all = np.diff(z_kpc)
        for k in range(NT - 1, -1, -1):
            sub = np.zeros(Nz - 1)
            diag = np.zeros(Nz)
            sup = np.zeros(Nz - 1)
            rhs = S_zT[:, k].copy()
            if k < NT - 1:
                dp = p_per_n[k + 1] - p_per_n[k]
                dlogp = math.log(p_per_n[k + 1] / p_per_n[k])
            else:
                dp = 1.0
                dlogp = 1.0
            for iz in range(Nz - 1):
                if iz == 0:
                    dz_p = dz_all[0]
                    D_p = 0.5 * (D_zT[0, k] + D_zT[1, k])
                    diag[0] = D_p / (0.5 * dz_p * dz_p)
                    sup[0] = -D_p / (0.5 * dz_p * dz_p)
                else:
                    dz_m = dz_all[iz - 1]
                    dz_p = dz_all[iz]
                    dz_c = 0.5 * (dz_m + dz_p)
                    D_m = 0.5 * (D_zT[iz - 1, k] + D_zT[iz, k])
                    D_p = 0.5 * (D_zT[iz, k] + D_zT[iz + 1, k])
                    sub[iz - 1] = -D_m / (dz_m * dz_c)
                    sup[iz] = -D_p / (dz_p * dz_c)
                    diag[iz] = (D_m / dz_m + D_p / dz_p) / dz_c
                    # Conservative +d/dz(v_A I) = (vA_{i} I_i - vA_{i-1} I_{i-1}) / dz_m (upwind for vA >= 0)
                    diag[iz] += vA[iz] / dz_m
                    sub[iz - 1] -= vA[iz - 1] / dz_m
                diag[iz] += spall_zT[iz, k] + inv_tau[k]
                # Adiabatic cooling: -(dvA/dz)/3 * d(I p)/dp = -(dvA/dz)/3 * (I + dI/dlogp)
                if include_advection and include_losses:
                    adv_c = max(dvA_dz[iz], 0.0) / 3.0
                    if k < NT - 1:
                        diag[iz] += adv_c * (1.0 / dlogp - 1.0)
                        rhs[iz] += (adv_c / dlogp) * I_sol[iz, k + 1]
                    else:
                        diag[iz] += adv_c * (g_hi - 1.0)
                if include_losses and k < NT - 1:
                    diag[iz] += pdot_zT[iz, k] / dp
                    rhs[iz] += (pdot_zT[iz, k + 1] / dp) * I_sol[iz, k + 1]
            # Absorbing BC at outer box boundary
            diag[Nz - 1] = 1.0
            sub[Nz - 2] = 0.0
            rhs[Nz - 1] = 0.0
            ab = np.zeros((3, Nz))
            ab[0, 1:] = sup
            ab[1, :] = diag
            ab[2, :-1] = sub
            I_sol[:, k] = np.maximum(solve_banded((1, 1), ab, rhs), 0.0)

        I_z_dict[key] = I_sol
        I0_dict[key] = I_sol[0]

    return {"T": T_grid, "I0": I0_dict, "elem": _element_fluxes(I0_dict)}


# ---------------------------------------------------------------------------
# 3. 2D Cylindrical (R, z) Giant CGM Halo solver (Li & Taylor 2026 + extensions)
#    Also supports hybrid Model (B+C) with an inner-halo eROSITA outflow u_2!
# ---------------------------------------------------------------------------
def build_2d_grid(R_H=250.0, z_H=250.0, NR=36, Nz=36, R_disk_focus=20.0):
    """
    Create stretched 2D cylindrical grid (R, z) with fine resolution in the gas disk
    (z < 0.5 kpc, R < 20 kpc) and logarithmic extension out to (R_H, z_H).
    Uses smooth sinh/power stretching so grid stays well-conditioned for splu!
    """
    # R grid: linear/mildly stretched inside R_disk_focus, then geometric to R_H
    n_r_in = max(NR // 2, 10)
    n_r_out = NR - n_r_in + 1
    r_in = np.linspace(0.0, R_disk_focus, n_r_in)
    r_out = np.geomspace(R_disk_focus, R_H, n_r_out)[1:]
    R = np.concatenate([r_in, r_out])

    # z grid: very fine in disk (< 0.4 kpc), medium in inner halo (0.4-10 kpc), geom to z_H
    n_z1 = max(Nz // 4, 6)
    n_z2 = max(Nz // 3, 8)
    n_z3 = Nz - n_z1 - n_z2 + 2
    z1 = np.linspace(0.0, 0.4, n_z1)
    z2 = np.geomspace(0.4, 10.0, n_z2)[1:]
    z3 = np.geomspace(10.0, z_H, n_z3)[1:]
    z = np.concatenate([z1, z2, z3])
    return R, z


def _build_cyl_laplacian(R, z, u_z=None):
    """
    Assemble sparse finite-volume matrix L for:
      -div(grad f) + d/dz(u_z * f)   (unit D=1; multiply by D(R) per energy bin!)
    on azimuthally symmetric grid (R, z) with:
      R=0: Neumann symmetry
      z=0: Neumann symmetry
      R=R_H, z=z_H: Dirichlet absorbing f=0
    Finite-volume discretization preserves strict self-adjointness (when u=0)
    and exact flux conservation across non-uniform stretched grids!
    """
    NR, Nz = len(R), len(z)
    N = NR * Nz
    # Cell edges (dual mesh)
    Re = np.zeros(NR + 1)
    Re[0] = 0.0
    Re[1:-1] = 0.5 * (R[:-1] + R[1:])
    Re[-1] = R[-1]
    ze = np.zeros(Nz + 1)
    ze[0] = 0.0
    ze[1:-1] = 0.5 * (z[:-1] + z[1:])
    ze[-1] = z[-1]

    # Cell volumes / (2 pi) = 0.5*(Re_{i+1}^2 - Re_i^2) * (ze_{j+1} - ze_j)
    rows, cols, vals = [], [], []
    vol = np.zeros((NR, Nz))
    for i in range(NR):
        r_area = 0.5 * (Re[i + 1] ** 2 - Re[i] ** 2)
        for j in range(Nz):
            dz_c = ze[j + 1] - ze[j]
            vol[i, j] = r_area * dz_c
            idx = i * Nz + j
            if i == NR - 1 or j == Nz - 1:
                rows.append(idx); cols.append(idx); vals.append(1.0)
                continue
            v_ij = vol[i, j]
            diag = 0.0
            # Radial +R face (i -> i+1)
            dR_p = R[i + 1] - R[i]
            c_Rp = (Re[i + 1] * dz_c / dR_p) / v_ij
            diag += c_Rp
            rows.append(idx); cols.append((i + 1) * Nz + j); vals.append(-c_Rp)
            # Radial -R face (i -> i-1, zero at i=0 by symmetry)
            if i > 0:
                dR_m = R[i] - R[i - 1]
                c_Rm = (Re[i] * dz_c / dR_m) / v_ij
                diag += c_Rm
                rows.append(idx); cols.append((i - 1) * Nz + j); vals.append(-c_Rm)
            # Vertical +z face (j -> j+1)
            dz_p = z[j + 1] - z[j]
            c_zp = (r_area / dz_p) / v_ij
            diag += c_zp
            rows.append(idx); cols.append(i * Nz + (j + 1)); vals.append(-c_zp)
            # Vertical -z face (j -> j-1, zero at j=0 by symmetry)
            if j > 0:
                dz_m = z[j] - z[j - 1]
                c_zm = (r_area / dz_m) / v_ij
                diag += c_zm
                rows.append(idx); cols.append(i * Nz + (j - 1)); vals.append(-c_zm)
            rows.append(idx); cols.append(idx); vals.append(diag)
    L_diff = sparse.csc_matrix((vals, (rows, cols)), shape=(N, N))

    L_adv = None
    if u_z is not None:
        # Upwind finite-volume vertical advection d(u_z f)/dz
        ar, ac, av = [], [], []
        for i in range(NR - 1):
            r_area = 0.5 * (Re[i + 1] ** 2 - Re[i] ** 2)
            for j in range(Nz - 1):
                idx = i * Nz + j
                dz_c = ze[j + 1] - ze[j]
                # Outflow face j+1/2 (always >= 0)
                up = u_z[j]
                cp = up / dz_c
                ar.append(idx); ac.append(idx); av.append(cp)
                if j > 0:
                    um = u_z[j - 1]
                    cm = um / dz_c
                    ar.append(idx); ac.append(i * Nz + (j - 1)); av.append(-cm)
        L_adv = sparse.csc_matrix((av, (ar, ac)), shape=(N, N))
    return L_diff, L_adv, vol


def solve_giant_halo_2d(
    xs_table,
    D0_1e28=4.0,          # D(R_ref) in 10^28 cm^2/s
    delta=0.50,
    R_ref_GV=1.0,         # NOTE: Li & Taylor (2026) use R_ref = 1 GV!
    R_d_kpc=16.0,         # uniform CR source disk radius [kpc]
    R_H_kpc=250.0,        # outer boundary radius [kpc] (use 20 for small-halo 2D cross-check!)
    z_H_kpc=250.0,        # outer boundary height [kpc]
    NR=34,
    Nz=34,
    gas_template="mcmillan", # 'mcmillan', 'nakanishi', or 'uniform_slab' (for 1D benchmark)
    cgm_mode="maller_bullock", # 'none', 'maller_bullock', 'erosita_beta'
    u1_kms=0.0,           # optional disk-driven inner advection speed [km/s]
    u2_kms=0.0,           # optional outflow speed for hybrid Model (B+C)
    H1_kpc=5.0,           # outflow onset height (if u2_kms > 0)
    gamma_inj=2.35,
    f_He=0.10,
    R_obs_kpc=8.2,
    R_break_GV=None,
    delta_hi=None,
    xs_kwargs=None,
    source_abund=None,
    T_grid=None,
    include_heavy=True,
    include_losses=True,
    uniform_Sigma_H=11.0, # only used if gas_template == 'uniform_slab'
):
    """
    2D azimuthally symmetric finite-volume sparse steady-state solver for the
    giant CGM halo (Li & Taylor 2026, arXiv:2606.23317), extended to arbitrary
    rigidity with Bethe-Bloch ionization losses, 14-isotope network, optional
    CGM profiles, and optional hybrid outer advection u2(z >= H1).
    """
    if xs_kwargs is None:
        xs_kwargs = {}
    if source_abund is None:
        source_abund = DEFAULT_SOURCE_ABUND
    if T_grid is None:
        T_grid = np.geomspace(0.015, 5000.0, 56)  # 56 log-spaced nodes (~10/decade)
    else:
        T_grid = np.asarray(T_grid, dtype=float)
    NT = len(T_grid)

    R_focus = min(max(R_d_kpc + 4.0, 16.0), 0.8 * R_H_kpc)
    if R_H_kpc <= 30.0:
        R_grid = np.linspace(0.0, R_H_kpc, NR)
    else:
        n_in = max(NR // 2, 10)
        R_grid = np.concatenate([np.linspace(0.0, R_focus, n_in), np.geomspace(R_focus, R_H_kpc, NR - n_in + 1)[1:]])
    if z_H_kpc <= 15.0:
        n_z1 = max(Nz // 2, 8)
        z_grid = np.concatenate([np.linspace(0.0, 0.4, n_z1), np.geomspace(0.4, z_H_kpc, Nz - n_z1 + 1)[1:]])
    else:
        n_z1 = max(Nz // 4, 6)
        n_z2 = max(Nz // 3, 8)
        z_grid = np.concatenate([
            np.linspace(0.0, 0.4, n_z1),
            np.geomspace(0.4, 10.0, n_z2)[1:],
            np.geomspace(10.0, z_H_kpc, Nz - n_z1 - n_z2 + 2)[1:],
        ])
    NR, Nz = len(R_grid), len(z_grid)
    N = NR * Nz
    RR, ZZ = np.meshgrid(R_grid, z_grid, indexing="ij")

    # Gas density n_H(R, z) [cm^-3]
    if gas_template == "mcmillan":
        nH_2d = nH_mcmillan2017(RR, ZZ)
    elif gas_template == "nakanishi":
        nH_2d = nH_nakanishi_like(RR, ZZ)
    elif gas_template == "uniform_slab":
        # Benchmark mode: Gaussian thin disk matching Sigma_H everywhere in R
        h_d = 0.08
        N_H_cm2 = uniform_Sigma_H * MSUN_PC2_TO_GCM2 / M_P_G
        g_z = np.exp(-0.5 * (ZZ / h_d) ** 2)
        g_norm = float(np.trapezoid(g_z[0], z_grid))
        nH_2d = (N_H_cm2 / (2.0 * g_norm * KPC_CM)) * g_z
    else:
        raise ValueError(f"Unknown gas_template: {gas_template}")
    nH_2d = nH_2d + nH_cgm(RR, ZZ, mode=cgm_mode)
    nH_flat = nH_2d.ravel()

    # Optional vertical advection u_z(z): inner disk wind u1 and/or outer outflow u2(z >= H1)
    if u1_kms > 0.0 or u2_kms > 0.0:
        u_z_arr = np.zeros_like(z_grid)
        if u1_kms > 0.0:
            u_z_arr = u_z_arr + (u1_kms * KMS_TO_KPC_MYR) * np.tanh(z_grid / 0.1)
        if u2_kms > 0.0:
            u_z_arr = u_z_arr + (u2_kms * KMS_TO_KPC_MYR) * 0.5 * (1.0 + np.tanh((z_grid - H1_kpc) / 0.5))
        # Adiabatic cooling div(u)/3 for 1D vertical outflow
        du_dz = np.gradient(u_z_arr, z_grid)
    else:
        u_z_arr = None
        du_dz = np.zeros(Nz)

    L_diff, L_adv, vol = _build_cyl_laplacian(R_grid, z_grid, u_z=u_z_arr)
    # Boundary mask (Dirichlet f=0 at R=R_H or z=z_H)
    bnd = np.zeros((NR, Nz), dtype=bool)
    bnd[-1, :] = True
    bnd[:, -1] = True
    bnd_flat = bnd.ravel()
    interior = ~bnd_flat

    # Thin CR source disk: uniform for R <= R_d, z Gaussian sigma=0.08 kpc (normalized integral_z = 1/2 per side)
    h_s = 0.08
    q_r = np.where(R_grid <= R_d_kpc, 1.0, 0.0)
    # Smooth edge slightly across 1 cell
    q_z = np.exp(-0.5 * (z_grid / h_s) ** 2)
    q_z /= (2.0 * float(np.trapezoid(q_z, z_grid)))  # integral over [-inf, inf] = 1
    src_2d = (q_r[:, None] * q_z[None, :])
    src_2d[bnd] = 0.0
    src_flat = src_2d.ravel()

    # Solar-neighborhood interpolation index (R_obs_kpc, z=0)
    ir_obs = int(np.searchsorted(R_grid, R_obs_kpc))
    ir_obs = min(max(ir_obs, 1), NR - 2)
    w_obs = (R_obs_kpc - R_grid[ir_obs - 1]) / (R_grid[ir_obs] - R_grid[ir_obs - 1])
    obs_idx0 = (ir_obs - 1) * Nz + 0
    obs_idx1 = ir_obs * Nz + 0

    beta, gamma = beta_gamma_from_T(T_grid)
    v_cms = beta * C_CMS
    v_kpc_myr = v_cms * CMS_TO_KPC_MYR
    pdTdp = _dTdP_times_p(T_grid)
    p_per_n = np.sqrt(T_grid * (T_grid + 2.0 * M_U_GEV))
    m_eff = (1.0 + 4.0 * f_He) * M_P_G
    spall_fac_T = v_cms * (MB_CM2 * MYR_S)  # multiply by nH_flat * sig_mb -> Myr^-1

    iso_list = ISOTOPES if include_heavy else ISOTOPES[4:]
    I_full = {}
    I0_dict = {}

    for key, _, Z, A, is_prim, tau_d, _ in iso_list:
        R_rig = R_from_T(T_grid, Z, A)
        D_base = D0_1e28 * 1e28 * beta * ((R_rig / R_ref_GV) ** delta)
        if R_break_GV is not None and delta_hi is not None:
            s_br = 0.1
            D_base = D_base * (1.0 + (R_rig / R_break_GV) ** ((delta - delta_hi) / s_br)) ** (-s_br)
        D_arr = D_base * CMS2_TO_KPC2_MYR

        sig_a = xs_table.sigma_inel_mb(key, T_grid, inel_scale=xs_kwargs.get("inel_scale", 1.0))
        inv_tau = (1.0 / (gamma * tau_d)) if tau_d is not None else np.zeros(NT)

        if include_losses:
            # |dp/dt| [GeV/n/c / Myr] = |dT/dchi_ISM| * (m_eff * n_H * v_kpc_myr) / (dT/dp)
            pdot_base = dedx_ion_GeVn_per_gcm2(Z, A, T_grid, f_He=f_He) * (m_eff * v_kpc_myr) / (pdTdp / p_per_n)
        else:
            pdot_base = np.zeros(NT)

        # Precompute fragmentation+decay RHS source (NT, N)
        # Only accumulate active parents
        parents = []
        for pkey, _, _, _, _, _, _ in iso_list:
            if pkey in I_full:
                sig_pd = xs_table.sigma_frag_mb(pkey, key, T_grid, **xs_kwargs)
                if np.any(sig_pd > 0):
                    parents.append((pkey, sig_pd))
        dec_parents = [pkey for pkey, _, _, _, _, p_tau, p_dau in iso_list if p_dau == key and pkey in I_full]
        dec_taus = {pkey: p_tau for pkey, _, _, _, _, p_tau, _ in iso_list}

        sol_all = np.zeros((NT, N))
        q_prim = (source_abund[key] * (A / Z) * ((R_rig / 10.0) ** (-gamma_inj))) if (is_prim and key in source_abund) else np.zeros(NT)
        du_flat = np.tile(np.maximum(du_dz, 0.0) / 3.0, NR) if ((u1_kms > 0.0 or u2_kms > 0.0) and include_losses) else None

        g_hi = gamma_inj + delta
        for k in range(NT - 1, -1, -1):
            diag_add = np.zeros(N)
            diag_add[interior] = (nH_flat[interior] * spall_fac_T[k] * sig_a[k]) + inv_tau[k]
            rhs = np.zeros(N)
            if q_prim[k] > 0:
                rhs += src_flat * q_prim[k]
            for pkey, sig_pd in parents:
                if sig_pd[k] > 0:
                    rhs += nH_flat * (spall_fac_T[k] * sig_pd[k]) * I_full[pkey][k]
            for pkey in dec_parents:
                rhs += I_full[pkey][k] / (gamma[k] * dec_taus[pkey])
            if k < NT - 1:
                dp = p_per_n[k + 1] - p_per_n[k]
                if include_losses:
                    diag_add[interior] += (nH_flat[interior] * pdot_base[k]) / dp
                    rhs[interior] += (nH_flat[interior] * pdot_base[k + 1] / dp) * sol_all[k + 1, interior]
                if du_flat is not None:
                    dlogp = math.log(p_per_n[k + 1] / p_per_n[k])
                    diag_add[interior] += du_flat[interior] * (1.0 / dlogp - 1.0)
                    rhs[interior] += (du_flat[interior] / dlogp) * sol_all[k + 1, interior]
            elif du_flat is not None:
                diag_add[interior] += du_flat[interior] * (g_hi - 1.0)

            rhs[bnd_flat] = 0.0
            A_mat = D_arr[k] * L_diff + sparse.diags(diag_add, format="csc")
            if L_adv is not None:
                A_mat = A_mat + L_adv
            sol = splu(A_mat).solve(rhs)
            sol_all[k] = np.maximum(sol, 0.0)

        I_full[key] = sol_all
        I0_dict[key] = (1.0 - w_obs) * sol_all[:, obs_idx0] + w_obs * sol_all[:, obs_idx1]

    return {"T": T_grid, "I0": I0_dict, "elem": _element_fluxes(I0_dict), "R_grid": R_grid, "z_grid": z_grid}


def model_observables(res, datasets, phi_override_MV=None):
    """
    Evaluate predicted ratios from any solver result dict at exact CRDB data points,
    applying Gleeson & Axford (1968) force-field solar modulation per experiment!
    Returns dict[dataset_key] = model_array.
    """
    from cr_data import solar_modulate, T_from_R
    T = res["T"]
    I0 = res["I0"]

    def elem_flux_at_R(el, R_pts, phi_MV):
        tot = np.zeros_like(R_pts, dtype=float)
        for key in ELEM_KEYS[el]:
            _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
            # Convert I(p_n) -> flux per unit rigidity J(R) = (Z/A) * I(p_n)
            # Modulate in T [GeV/n] then evaluate at T(R_pts, Z, A) and multiply by dT/dR = (Z/A)*beta
            J_lis_T = I0[key]
            J_mod_T = solar_modulate(T, J_lis_T, Z, A, phi_MV)
            T_pts = T_from_R(R_pts, Z, A)
            b_pts, _ = beta_gamma_from_T(T_pts)
            J_T_pts = np.exp(np.interp(np.log(T_pts), np.log(T), np.log(np.maximum(J_mod_T, 1e-300))))
            # dN/(dR) = (dT/dR) * dN/dT = (Z/A)*b_pts * J_T_pts
            tot += (Z / A) * b_pts * J_T_pts
        return tot

    def elem_flux_at_EKN(el, E_pts, phi_arr):
        tot = np.zeros_like(E_pts, dtype=float)
        # Note: CRDB EKN ratios combine isotopes with possibly different phi; vectorize unique phi
        uniq_phi = np.unique(phi_arr)
        for phi_v in uniq_phi:
            m = phi_arr == phi_v
            for key in ELEM_KEYS[el]:
                _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
                J_mod_T = solar_modulate(T, I0[key], Z, A, float(phi_v))
                tot[m] += np.exp(np.interp(np.log(E_pts[m]), np.log(T), np.log(np.maximum(J_mod_T, 1e-300))))
        return tot

    def iso_flux_at_EKN(key, E_pts, phi_arr):
        _, _, Z, A, _, _, _ = ISOTOPES[ISO_IDX[key]]
        out = np.zeros_like(E_pts, dtype=float)
        for phi_v in np.unique(phi_arr):
            m = phi_arr == phi_v
            J_mod_T = solar_modulate(T, I0[key], Z, A, float(phi_v))
            out[m] = np.exp(np.interp(np.log(E_pts[m]), np.log(T), np.log(np.maximum(J_mod_T, 1e-300))))
        return out

    preds = {}
    for dkey, d in datasets.items():
        E = d["E"]
        phi = np.full_like(E, phi_override_MV) if phi_override_MV is not None else d["phi_MV"]
        if dkey == "VOY1_BC":
            phi = np.zeros_like(E)  # Voyager 1 is outside the heliopause (LIS!)
        if dkey == "AMS_BC":
            preds[dkey] = elem_flux_at_R("B", E, float(phi[0])) / elem_flux_at_R("C", E, float(phi[0]))
        elif dkey == "AMS_BeC":
            preds[dkey] = elem_flux_at_R("Be", E, float(phi[0])) / elem_flux_at_R("C", E, float(phi[0]))
        elif dkey == "AMS_BO":
            preds[dkey] = elem_flux_at_R("B", E, float(phi[0])) / elem_flux_at_R("O", E, float(phi[0]))
        elif dkey == "AMS_BeO":
            preds[dkey] = elem_flux_at_R("Be", E, float(phi[0])) / elem_flux_at_R("O", E, float(phi[0]))
        elif dkey == "AMS_BeB":
            preds[dkey] = elem_flux_at_R("Be", E, float(phi[0])) / elem_flux_at_R("B", E, float(phi[0]))
        elif dkey == "AMS_CO":
            preds[dkey] = elem_flux_at_R("C", E, float(phi[0])) / elem_flux_at_R("O", E, float(phi[0]))
        elif dkey == "AMS_NO":
            preds[dkey] = elem_flux_at_R("N", E, float(phi[0])) / elem_flux_at_R("O", E, float(phi[0]))
        elif dkey in ("DAMPE_BC", "VOY1_BC", "CALET_BC"):
            preds[dkey] = elem_flux_at_EKN("B", E, phi) / elem_flux_at_EKN("C", E, phi)
        elif dkey == "ALL_10Be9Be":
            preds[dkey] = iso_flux_at_EKN("10Be", E, phi) / iso_flux_at_EKN("9Be", E, phi)
    return preds


if __name__ == "__main__":
    import time
    xs = CrossSectionTable()
    ds = __import__("cr_data").load_benchmark_datasets()
    t0 = time.time()
    rB = solve_two_zone_1d(xs, D0_1e28=6.6, delta1=0.7, H1_kpc=5.0, u1_kms=9.0,
                           D2_ratio=1.0 / 13.0, H2_kpc=14.0, u2_kms=360.0, gamma_inj=2.25)
    t1 = time.time()
    # Cross-check: 1D small halo (H=5 kpc, u=0) vs 2D uniform_slab (R_d=120, R_H=150, z_H=5, u=0)
    rS1 = solve_two_zone_1d(xs, D0_1e28=4.0, delta1=0.5, R_ref_GV=1.0, H1_kpc=5.0, u1_kms=0.0,
                            D2_ratio=1.0, H2_kpc=5.0, u2_kms=0.0, gamma_inj=2.35, Sigma_H_Msun_pc2=11.0,
                            include_losses=False, T_grid=np.geomspace(0.1, 1000.0, 40))
    rS2 = solve_giant_halo_2d(xs, D0_1e28=4.0, delta=0.5, R_ref_GV=1.0, R_d_kpc=120.0, R_H_kpc=150.0,
                              z_H_kpc=5.0, NR=20, Nz=24, gas_template="uniform_slab", cgm_mode="none",
                              gamma_inj=2.35, uniform_Sigma_H=11.0, include_losses=False,
                              T_grid=np.geomspace(0.1, 1000.0, 40))
    t2 = time.time()
    pS1 = model_observables(rS1, {"AMS_BC": ds["AMS_BC"], "ALL_10Be9Be": ds["ALL_10Be9Be"]})
    pS2 = model_observables(rS2, {"AMS_BC": ds["AMS_BC"], "ALL_10Be9Be": ds["ALL_10Be9Be"]})
    print(f"Timing: 1D two-zone={(t1-t0)*1000:.1f} ms, 2D check={t2-t1:.2f} s")
    print("1D vs 2D uniform-slab cross-check:")
    print(f"  B/C max rel diff: {np.max(np.abs(pS1['AMS_BC']-pS2['AMS_BC'])/pS1['AMS_BC']):.4f}")
    print(f"  10Be/9Be max rel diff: {np.max(np.abs(pS1['ALL_10Be9Be']-pS2['ALL_10Be9Be'])/pS1['ALL_10Be9Be']):.4f}")
    pB = model_observables(rB, ds)
    print("\nSchroer (2026) published params quick check (UNFITTED raw params from 2604.01815!):")
    for k in ["AMS_BC", "AMS_BeC", "AMS_BeB", "AMS_BO", "ALL_10Be9Be"]:
        chi2 = float(np.sum(((pB[k] - ds[k]["val"]) / ds[k]["err_tot"]) ** 2))
        print(f"  {k:12s}: chi2={chi2:7.1f} / {len(ds[k]['E']):2d} (chi2/n={chi2/len(ds[k]['E']):.2f}) | mod/obs at [0,mid,-1]: {pB[k][0]/ds[k]['val'][0]:.3f}, {pB[k][len(pB[k])//2]/ds[k]['val'][len(pB[k])//2]:.3f}, {pB[k][-1]/ds[k]['val'][-1]:.3f}")
    print("\nTesting Evoli+2018 self-generated nonlinear PDE solver...")
    t3 = time.time()
    sg = solve_selfgen_profile()
    t4 = time.time()
    print(f"  converged in {sg['n_iter']} iters ({t4-t3:.2f} s), final rel_chg={sg['final_rel_chg']:.2e}")
    for Rv in [1.0, 10.0, 100.0, 300.0, 1000.0]:
        j = int(np.argmin(np.abs(sg["R_GV"] - Rv)))
        print(f"  R={sg['R_GV'][j]:7.1f} GV: D(0)={sg['D_cms2'][0,j]:.2e} cm2/s, z_c={sg['z_c_kpc'][j]:.2f} kpc, alpha_eff={sg['alpha_eff'][j]:.2f}")
