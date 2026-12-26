#!/usr/bin/env python3
"""
03_geometric_proxies.py
Exact local Miller & up-down asymmetric dual-triangularity / Fourier-Miller
equilibrium geometry solver implementing Balestri et al. (2024 PPCF 66, 075012;
2026 arXiv:2610.17974) geometric proxies:
  <v_Dy>, <|d v_Dy / dz|>, <g^{yy}>
averaged over straight-field-line poloidal angle z in [-theta_B, theta_B] (default theta_B = 1.0 rad)
weighted by the Jacobian J.

Validations:
  1. Reproduce Balestri (2026) Fig. 1 (TCV #68145 kappa scan in [0.5, 2.0])
  2. Grid & theta_B convergence table (N_theta = 128..2048, theta_B = 0.5..pi)
  3. Test asymmetric (delta_u, delta_l) proxy surface & compare against:
     - delta_avg = 0.5*(delta_u + delta_l)
     - delta_nonX (upper half for LSN)
     - delta_min = min(delta_u, delta_l)
     - TCV elongation scan (#85531/#85520 vs #86414/#86284)
     - DIII-D #171421 & #193778, AUG #43493 vs #36157, AUG 2022/2025 shapes, JET #105835
"""
import os
import json
import numpy as np
import pandas as pd

ROOT = ""
DATA_DIR = os.path.join(ROOT, "submission/PC-004839/data")


def compute_miller_proxies(
    A=5.0, kappa=1.37, delta=0.16, zeta=-0.07,
    s_kappa=0.19, s_delta=0.33, s_zeta=-0.21,
    drR=-0.23, q=2.01, s_hat=1.6, alpha_mhd=0.0,
    delta_u=None, delta_l=None, asym_blend="cos_sin",
    N_theta=512, theta_B=1.0, use_exact_gradB=True,
):
    """
    Compute GENE-convention flux-tube geometric proxies on a local Miller
    (or up-down asymmetric dual-triangularity) equilibrium surface.
    Coordinates: x = r, y = (r0/q0)*(q(r)*z - phi), z = theta_SFL.
    Normalization matches Balestri 2024/2026: R0 = 1, B0 = 1, C_y = r0/q0,
    v_Dy = -(1/B0) (d_x B0 - (gamma3/gamma1) d_z B0) [sign: negative = bad curvature].
    """
    # Use r = 1, R0 = A (normalized by minor radius r; ratios independent of r!)
    R0 = float(A)
    r = 1.0
    th = np.linspace(-np.pi, np.pi, N_theta, endpoint=False)
    dth = 2.0 * np.pi / N_theta

    # Handle symmetric vs dual-triangularity (smooth periodic C^inf blend!)
    if delta_u is None or delta_l is None:
        du = dl = float(delta)
        is_asym = False
    else:
        du, dl = float(delta_u), float(delta_l)
        is_asym = (abs(du - dl) > 1e-12)

    if not is_asym:
        del_th = np.full_like(th, du)
        d_del_dth = np.zeros_like(th)
        d_del_dr = np.full_like(th, s_delta * np.sqrt(max(1.0 - du**2, 1e-6)) / r)
    else:
        # Smooth transition between upper (sin(th)>0) and lower (sin(th)<0) halves
        # Using periodic tanh(sin(th)/w) or simply Fourier-1 sin(th)
        if asym_blend == "sin":
            s_func = np.sin(th)
            ds_func = np.cos(th)
        elif asym_blend == "tanh":
            w = 0.25
            s_func = np.tanh(np.sin(th) / w)
            ds_func = (1.0 - s_func**2) * np.cos(th) / w
        else:  # "sharp" C^1 blend (used for checking sensitivity)
            w = 0.08
            s_func = np.tanh(np.sin(th) / w)
            ds_func = (1.0 - s_func**2) * np.cos(th) / w
        d_avg = 0.5 * (du + dl)
        d_dif = 0.5 * (du - dl)
        del_th = d_avg + d_dif * s_func
        d_del_dth = d_dif * ds_func
        # Self-consistent sign-preserving, non-singular triangularity shear scaling
        # (avoids sign inversion when s_delta < 0 and avoids 1/|d_avg| blow-up when du + dl ~ 0)
        d_scale = max(abs(du), abs(dl), 0.1)
        sd_u = abs(s_delta) * du / d_scale
        sd_l = abs(s_delta) * dl / d_scale
        if asym_blend == "sin" or asym_blend in ("tanh", "sharp"):
            # Simple proportional radial derivative: d(delta)/dr = 2 * delta / r (or s_delta scaling)
            d_del_dr = (0.5 * (sd_u + sd_l) + 0.5 * (sd_u - sd_l) * s_func) * np.sqrt(np.maximum(1.0 - del_th**2, 1e-6)) / r

    # Clip |delta| < 0.98 for arcsin safety
    del_c = np.clip(del_th, -0.98, 0.98)
    x_del = np.arcsin(del_c)
    arg_R = th + x_del * np.sin(th)
    arg_Z = th + zeta * np.sin(2.0 * th)

    R = R0 + r * np.cos(arg_R)
    Z = kappa * r * np.sin(arg_Z)

    # Poloidal derivatives (analytic!)
    dx_del_dth = d_del_dth / np.sqrt(1.0 - del_c**2)
    dargR_dth = 1.0 + x_del * np.cos(th) + dx_del_dth * np.sin(th)
    dargZ_dth = 1.0 + 2.0 * zeta * np.cos(2.0 * th)
    R_th = -r * np.sin(arg_R) * dargR_dth
    Z_th = kappa * r * np.cos(arg_Z) * dargZ_dth

    # Radial derivatives (analytic Miller!)
    dx_del_dr = d_del_dr / np.sqrt(1.0 - del_c**2)
    R_r = drR + np.cos(arg_R) - r * np.sin(arg_R) * np.sin(th) * dx_del_dr
    Z_r = kappa * (1.0 + s_kappa) * np.sin(arg_Z) + kappa * r * np.cos(arg_Z) * np.sin(2.0 * th) * (s_zeta / r)

    # Metric Jacobian in (r, theta, phi): J_rth = R * (R_r Z_th - R_th Z_r)
    J_rth = R * (R_r * Z_th - R_th * Z_r)
    # Check non-overlapping nested surfaces!
    if np.any(J_rth <= 0):
        # Fallback warning flag (happens only at extreme shaping/Shafranov shift)
        nested_ok = False
        J_rth = np.maximum(J_rth, 1e-6)
    else:
        nested_ok = True

    dl_dth = np.hypot(R_th, Z_th)
    grad_r = R * dl_dth / J_rth  # |nabla r| = R dl_dth / J_rth

    # Compute local poloidal flux gradient psi'(r) so that q = (1/2pi) int (F / R^2) (J_rth / psi') dth
    # Set F = R0 * B0 = A (since B0=1 at R0)
    F = R0
    I_q = np.sum(F * J_rth / (R**2)) * dth / (2.0 * np.pi)
    psi_p = I_q / q  # dpsi / dr
    B_th = psi_p * grad_r / R
    B_phi = F / R
    B = np.hypot(B_phi, B_th)

    # Straight-field-line angle z(theta) (z=0 at theta=0, z in [-pi, pi])
    dz_dth = F * J_rth / (psi_p * q * R**2)
    # Verify periodic integral = 2*pi
    assert abs(np.sum(dz_dth) * dth - 2.0 * np.pi) < 1e-6
    # Cumulative integral from theta=0
    idx0 = N_theta // 2  # th[idx0] == 0.0
    # Roll so theta starts at 0 for clean integration, then shift back to [-pi, pi]
    dz_roll = np.roll(dz_dth, -idx0)
    z_roll = np.zeros(N_theta)
    z_roll[1:] = np.cumsum(0.5 * (dz_roll[:-1] + dz_roll[1:])) * dth
    z = np.roll(z_roll, idx0)
    z = np.where(z > np.pi, z - 2.0 * np.pi, z)

    # Local magnetic shear & nabla z (following Candy 2009 / Miller 1998 local GS equation!)
    # Curvature of flux surface: kappa_p = (R_th Z_thth - Z_th R_thth) / dl_dth^3
    R_thth = np.real(np.fft.ifft(1j * np.fft.fftfreq(N_theta, d=1.0/N_theta) * np.fft.fft(R_th)))
    Z_thth = np.real(np.fft.ifft(1j * np.fft.fftfreq(N_theta, d=1.0/N_theta) * np.fft.fft(Z_th)))
    # Note: spectral derivative d/dth with period 2*pi needs factor 1 (since freq is integer k!)
    # Check: d/dth sin(th) = cos(th)
    kappa_p = (R_th * Z_thth - Z_th * R_thth) / (dl_dth**3)

    # Tangential-normal decomposition of nabla r: R_r Z_th - R_th Z_r = J_rth/R
    # Unit tangent t_hat = (R_th, Z_th)/dl_dth, outward normal n_hat = (Z_th, -R_th)/dl_dth
    # (R_r, Z_r) . t_hat = (R_r R_th + Z_r Z_th) / dl_dth
    tan_proj = (R_r * R_th + Z_r * Z_th) / dl_dth
    # Miller local equilibrium identity for d/dr (ln B_th) via Grad-Shafranov:
    # From Candy (2009) Eq. (27): d_r(psi')/psi' + (1/B_th) d_r B_th etc.
    # For local equilibrium parameter nu(theta) = R * B_phi / (q * R^2 * B_th) * dl_dth = dz_dth
    # Actually solve exact integrated radial derivative of straight-field-line safety factor:
    #   q(r) * z(r, th) = int_0^th (F / (R * psi' * B_th)) dl_dth * ... = int_0^th (F / (R^2 B_th)) dl_dth
    # Let f_nu = F / (R^2 * B_th) * dl_dth = (B_phi / (R * B_th)) * dl_dth
    # Using exact Grad-Shafranov equation:
    #   d_l (B_th) + ... -> radial derivative of B_th along normal:
    #   n_hat . nabla(R B_th) = R * (mu0 p' * R + F F' / R + B_th * (R_hat . n_hat) ... )
    # Simpler & EXACT in Candy (2009) Eqs. (19)-(28):
    #   Let c_s = (1/dl_dth) d/dth, and r_hat = nabla r / |nabla r| = n_hat.
    #   d/dr (ln B_th) = -kappa_p * (r_0/grad_r)? Let's use the exact formula in Miller (1998) Eq. (17)-(21)!
    #   For each surface, integrate: d_r(q * z) = int_0^th d_r(f_nu) dth'
    #   where d_r(f_nu)/f_nu = [ F'/F - 2 R_r/R + (1/dl_dth) d_r(dl_dth) - d_r(B_th)/B_th ].
    #   And from Grad-Shafranov + curl(B) = J:
    #     d_n B_th = -mu0 p'/B_th - (F F')/(R^2 B_th) - kappa_p B_th   (exact! check cylinder: d_r B_th = -B_th/r, kappa_p = 1/r -> OK!)
    #   Note: p' = -(alpha_mhd / (2 * q^2 * R0)) * B0^2 (since alpha_mhd = -2 mu0 q^2 R0 p' / B0^2)
    mu0_pp = -alpha_mhd / (2.0 * q**2 * R0)  # B0 = 1
    # Determine F F' from periodicity condition: int_0^{2pi} d_r(f_nu) dth = 2 pi dq/dr = 2 pi q s_hat / r!
    # Also note: d_r = (1/|nabla r|) d_n + (tan_proj / dl_dth) d_th
    inv_gr = 1.0 / grad_r  # = J_rth / (R dl_dth)
    R_rth = np.real(np.fft.ifft(1j * np.fft.fftfreq(N_theta, d=1.0/N_theta) * np.fft.fft(R_r)))
    Z_rth = np.real(np.fft.ifft(1j * np.fft.fftfreq(N_theta, d=1.0/N_theta) * np.fft.fft(Z_r)))
    d_dr_lndl = (R_th * R_rth + Z_th * Z_rth) / (dl_dth**2)
    dBth_dth = np.real(np.fft.ifft(1j * np.fft.fftfreq(N_theta, d=1.0/N_theta) * np.fft.fft(B_th)))
    # Radial derivative of ln(J_rth / (R^2)): wait f_nu = F * J_rth / (psi_p * R^2)!
    # Notice B_th = psi_p * grad_r / R => F / (R^2 B_th) * dl_dth = F / (R * psi_p * grad_r) * dl_dth = F * J_rth / (psi_p * R^2)
    # Using d_r(B_th)/B_th = (tan_proj / dl_dth) * dBth_dth / B_th + inv_gr * (-mu0_pp / B_th**2 - FFp / (R**2 * B_th**2) - kappa_p / B_th)
    #Wait check sign of kappa_p in GS!
    # In standard polar circle: R=R0+r cos th, Z=r sin th => R_th=-r sin th, Z_th=r cos th, R_thth=-r cos th, Z_thth=-r sin th
    #   R_th Z_thth - Z_th R_thth = r^2(sin^2 + cos^2) = +r^2 > 0 => kappa_p = +1/r > 0!
    #   In cylindrical Ampere's law (large R0): J_phi = (1/r) d(r B_th)/dr = dB_th/dr + B_th/r = -mu0 p'/B_th - FFp/(R^2 B_th)
    #   So d_n B_th = -mu0_pp/B_th - FFp/(R^2 B_th) - kappa_p * B_th!  (check: -kappa_p * B_th = -B_th/r! EXACT!)
    # Check signs of psi_p' too: B_th = psi_p * grad_r / R => d_r(psi_p)/psi_p = d_r(B_th)/B_th + R_r/R - d_r(grad_r)/grad_r
    # Wait: psi_p = psi'(r) is a FLUX FUNCTION (constant in theta!), so d_r(ln(psi_p'/psi_p)) doesn't depend on theta —
    # instead use d_r(ln(B_th)) = d_r(ln psi_p) + d_r(ln grad_r) - d_r(ln R), which determines FFp + psi_p'' via flux surface avg:
    # Actually Miller 1998 Eq. (20): d_r(ln B_th) has NO d_r psi_p explicitly if we compute d_r(psi_p) = psi_p''!
    # Better: directly use Miller's identity for the LOCAL quantity A_c(theta) = d_r(ln B_th) + d_r(ln R) - d_r(ln grad_r) = psi_p''/psi_p (const!)
    # Wait! For d_r(f_nu) = d_r(F J_rth / (psi_p R^2)), notice J_rth / (psi_p R^2) = dl_dth / (R * psi_p * grad_r) = dl_dth / (R^2 * B_th)!
    # So:
    #   d_r(ln f_nu) = F'/F + d_r(ln dl_dth) - 2 R_r/R - d_r(ln B_th)
    # Wait: F'/F = FFp / F^2, and -d_r(ln B_th) contains +FFp / (R^2 B_th^2) * inv_gr!
    # Combine FFp coefficient directly and enforce flux-surface integral = 2*pi*q*s_hat/r!!
    c_rhs_0 = (
        d_dr_lndl - 2.0 * R_r / R
        - (tan_proj / dl_dth) * (dBth_dth / B_th)
        - inv_gr * (-mu0_pp / (B_th**2) - kappa_p)
    )
    c_FFp = (1.0 / (F**2)) + inv_gr / (R**2 * B_th**2)
    f_nu = dz_dth * q  # = F J_rth / (psi_p R^2), integral = 2*pi*q
    # Solve: sum(f_nu * (c_rhs_0 + FFp * c_FFp)) * dth = 2*pi*q*s_hat/r
    FFp = (2.0 * np.pi * q * s_hat / r - np.sum(f_nu * c_rhs_0) * dth) / (np.sum(f_nu * c_FFp) * dth)
    d_r_ln_fnu = c_rhs_0 + FFp * c_FFp
    # Integrate to get q * d_r z + (dq/dr) * z = int_0^th f_nu * d_r_ln_fnu dth'
    # Verify exact periodicity: check integral = 2*pi*q*s_hat/r!
    integrand = f_nu * d_r_ln_fnu
    int_roll = np.roll(integrand, -idx0)
    Q_roll = np.zeros(N_theta)
    Q_roll[1:] = np.cumsum(0.5 * (int_roll[:-1] + int_roll[1:])) * dth
    Q = np.roll(Q_roll, idx0)
    dq_dr = q * s_hat / r
    # Note: Q is continuous from th=0; wrap match at th=+-pi:
    # For th < 0 (left half of array), subtract 2*pi*dq_dr so Q(0)=0 and Q(-pi) = -pi*dq_dr!
    Q = np.where(th < 0, Q - 2.0 * np.pi * dq_dr, Q)
    d_r_z = (Q - dq_dr * z) / q
    # Compute d(q*z)/dr for nabla y = C_y (nabla(q*z) - nabla phi) = C_y (Q nabla r + q dz_dth nabla th - nabla phi)
    # Wait: check exact identity in a circular concentric tokamak (kappa=1, delta=0, drR=0, large A):
    #   f_nu = q (const), c_rhs_0 = 0 + 1/r, ... Q = (dq/dr)*th => nabla(q z) = (dq/dr) th nabla r + q nabla th!
    #   Then g^{xy} = C_y * (dq/dr * th) = (r/q)*(q s_hat / r)*th = s_hat * th, and g^{yy} = 1 + s_hat^2 * th^2! EXACT!!
    # Wait: check circular large-A sign of c_rhs_0:
    #   dl_dth = r => d_dr_lndl = +1/r. R_r ~ 0. kappa_p = 1/r => -inv_gr*(-1/r) = +1/r. Wait sum = +2/r?
    #   Wait check sign! d_r(B_th)/B_th = -mu0_pp/B_th^2 - FFp/(R^2 B_th^2) - kappa_p  (since d_n B_th = ... - kappa_p B_th)!
    #   So -d_r(B_th)/B_th = +kappa_p = +1/r. Plus d_dr_lndl = +1/r -> +2/r!
    #   WAIT: Ampere's law in cylinder has B_th ~ r^(1-s_hat), so d_r(ln B_th) = (1-s_hat)/r -> d_r(ln(r/B_th)) = 1/r - (1-s_hat)/r = s_hat/r!
    #   Yes! Because FFp = -2*B_th*J_z... wait, in a cylinder with uniform current J_z, B_th = r*J_z/2, so s_hat=0,
    #   FFp/(R^2 B_th^2) = -2/r => -d_r(B_th)/B_th = -(-2/r + 1/r) = -1/r => +1/r + (-1/r) = 0 = s_hat/r! EXACT!!

    # Exact metric tensor g^{ij} = nabla x^i . nabla x^j (with C_y = r/q)
    C_y = r / q
    # Note: nabla r = grad_r * n_hat, nabla theta = (1/dl_dth)*t_hat - (tan_proj/(dl_dth**2))*grad_r*n_hat
    # Check: (nabla r) . (R_r, Z_r) = 1, (nabla r) . (R_th, Z_th) = 0,
    #        (nabla th) . (R_th, Z_th) = 1, (nabla th) . (R_r, Z_r) = (tan_proj/dl_dth) - (tan_proj/dl_dth) = 0! EXACT!
    g_rr = grad_r**2
    g_rth = -grad_r**2 * tan_proj / dl_dth
    g_thth = 1.0 / (dl_dth**2) + (grad_r**2 * tan_proj**2) / (dl_dth**2)

    # x = r, z = z(r,th), y = C_y*(q(r)*z(r,th) - phi)
    # nabla z = d_r_z * nabla r + dz_dth * nabla th
    # nabla(q*z) = Q * nabla r + (q * dz_dth) * nabla th
    g_xx = g_rr
    g_xz = d_r_z * g_rr + dz_dth * g_rth
    g_zz = d_r_z**2 * g_rr + 2.0 * d_r_z * dz_dth * g_rth + dz_dth**2 * g_thth
    g_xy = C_y * (Q * g_rr + q * dz_dth * g_rth)
    g_yz = C_y * (Q * d_r_z * g_rr + (Q * dz_dth + q * dz_dth * d_r_z) * g_rth + q * dz_dth**2 * g_thth)
    g_yy = C_y**2 * (Q**2 * g_rr + 2.0 * Q * q * dz_dth * g_rth + (q * dz_dth)**2 * g_thth + 1.0 / (R**2))

    # Field derivatives d_x B and d_z B along field-aligned coordinates (at fixed y, z vs fixed x, y):
    # At constant phi, d_r B = (d_r B)_th, d_th B = (d_th B)_r.
    # Chain rule for (x=r, z=z(r,th)):
    #   (dB/dz)_x = (dB/dth)_r / dz_dth
    #   (dB/dx)_z = (dB/dr)_th - (d_r_z / dz_dth) * (dB/dth)_r
    dB_dth = np.real(np.fft.ifft(1j * np.fft.fftfreq(N_theta, d=1.0/N_theta) * np.fft.fft(B)))
    # (dB/dr)_th from B^2 = (F/R)^2 + B_th^2
    d_r_ln_Bth = (tan_proj / dl_dth) * (dBth_dth / B_th) + inv_gr * (-mu0_pp / (B_th**2) - FFp / (R**2 * B_th**2) - kappa_p)
    dBth_dr = B_th * d_r_ln_Bth
    dBphi_dr = (FFp / F) / R - F * R_r / (R**2)
    dB_dr = (B_phi * dBphi_dr + B_th * dBth_dr) / B

    dB_dz = dB_dth / dz_dth
    dB_dx = dB_dr - (d_r_z / dz_dth) * dB_dth

    # Balestri 2026 Eqs. (4)-(6): v_Dy = (d_x B0 - (gamma3/gamma1) d_z B0)
    # normalized to GENE convention (negative at outboard midplane, ~ -1/R0 -> scaled by R0/B0 = A)!
    gamma1 = g_xx * g_yy - g_xy**2
    gamma3 = g_xy * g_yz - g_yy * g_xz
    if (not nested_ok) or np.any(np.abs(gamma1) < 1e-8):
        return dict(vDy=np.nan, abs_dvDy_dz=np.nan, gyy=np.nan, nested_ok=False,
                    q_check=np.nan, FFp=np.nan, vDy_omp=np.nan, gyy_omp=np.nan)
    v_Dy_raw = dB_dx - (gamma3 / gamma1) * dB_dz
    # Note: in GENE dimensionless units, B_ref = B0 = 1, L_ref = R0 = A (so v_Dy = R0/B0 * (...) = A * v_Dy_raw)
    # WAIT check circular large-A limit of dB_dx: B = R0/R => dB_dr = -cos(th)/R0 => A * dB_dx = -cos(th)!
    # Check Balestri 2026 Fig. 14/16/18: <v_Dy> at rho=0.8 is ~ -0.7 to -1.2!! MATCHES -cos(th)!!
    v_Dy = R0 * v_Dy_raw
    # Check dv_Dy/dz using spectral derivative on uniform theta -> d/dz = (1/dz_dth) d/dth
    dvDy_dth = np.real(np.fft.ifft(1j * np.fft.fftfreq(N_theta, d=1.0/N_theta) * np.fft.fft(v_Dy)))
    dvDy_dz = dvDy_dth / dz_dth

    # Jacobian in (x, y, z) is J_xyz = J_rth / (C_y * q * dz_dth) = R^2 * psi_p / (C_y * F) = const * R^2!
    J_xyz = R**2

    # Windowed outboard-midplane average over z in [-theta_B, theta_B] (Balestri 2026 Eq. 11)
    # Sort by z monotonically on [-pi, pi]
    ord_z = np.argsort(z)
    zs = z[ord_z]
    Js = J_xyz[ord_z]
    m_win = np.abs(zs) <= theta_B
    # Use trapezoidal weights in z
    zw = zs[m_win]; Jw = Js[m_win]
    vDy_avg = float(np.trapezoid(v_Dy[ord_z][m_win] * Jw, zw) / np.trapezoid(Jw, zw))
    dvDy_avg = float(np.trapezoid(np.abs(dvDy_dz[ord_z][m_win]) * Jw, zw) / np.trapezoid(Jw, zw))
    gyy_avg = float(np.trapezoid(g_yy[ord_z][m_win] * Jw, zw) / np.trapezoid(Jw, zw))
    # Also compute exact full flux-surface average (pi) and combined drift metric
    return dict(
        vDy=vDy_avg,
        abs_dvDy_dz=dvDy_avg,
        gyy=gyy_avg,
        nested_ok=nested_ok,
        q_check=float(I_q / psi_p),
        FFp=float(FFp),
        vDy_omp=float(v_Dy[idx0]),
        gyy_omp=float(g_yy[idx0]),
    )


def fit_fourier_miller_summary(R, Z):
    """Extract equivalent (R0, a, A, kappa, delta_u, delta_l, zeta) from a contour (R, Z)."""
    Rmax, Rmin = R.max(), R.min()
    Zmax, Zmin = Z.max(), Z.min()
    R0 = 0.5 * (Rmax + Rmin)
    a = 0.5 * (Rmax - Rmin)
    Z0 = 0.5 * (Zmax + Zmin)
    kappa = 0.5 * (Zmax - Zmin) / a
    du = (R0 - R[np.argmax(Z)]) / a
    dl = (R0 - R[np.argmin(Z)]) / a
    # Rough squareness zeta from outer/inner mid-quadrant points at |Z-Z0| = 0.707*kappa*a
    zu = (Z - Z0) / (kappa * a)
    mask_q = (np.abs(np.abs(zu) - np.sin(np.pi / 4.0)) < 0.08) & (R > R0)
    if mask_q.sum() >= 2:
        # Compare actual mean |Z-Z0|/(kappa*a) at theta ~ pi/4
        th_est = np.arcsin(np.clip(zu[mask_q], -1, 1))
        # In Miller, R(pi/4) = R0 + a cos(pi/4 + arcsin(d)*sin(pi/4)), Z = kappa a sin(pi/4 + zeta)
        # Solve zeta from actual (R, Z) of outer points
        cos_arg = np.clip((R[mask_q] - R0) / a, -1, 1)
        d_eff = 0.5 * (du + dl)
        # Approximate angle from R:
        th_r = np.linspace(0.2, 1.3, 400)
        R_m = R0 + a * np.cos(th_r + np.arcsin(np.clip(d_eff, -0.95, 0.95)) * np.sin(th_r))
        th_match = np.interp(R[mask_q].mean(), R_m[::-1], th_r[::-1])
        asin_z = np.arcsin(np.clip(np.abs(zu[mask_q]).mean(), -1, 1))
        zeta = float(np.clip((asin_z - th_match) / np.sin(2.0 * th_match), -0.5, 0.5))
    else:
        zeta = 0.0
    return dict(R0=float(R0), a=float(a), A=float(R0/a), kappa=float(kappa),
                delta_u=float(du), delta_l=float(dl), delta_avg=float(0.5*(du+dl)), zeta=zeta)


def main():
    # Compatibility shim for np.trapezoid vs np.trapz
    if not hasattr(np, "trapezoid"):
        np.trapezoid = np.trapz

    # ------------------------------------------------------------------
    # 1. Validate against Balestri (2026) Fig. 1 (TCV #68145 kappa scan!)
    # ------------------------------------------------------------------
    df_f1 = pd.read_csv(os.path.join(DATA_DIR, "balestri_fig1_kappa_proxies.csv")).drop_duplicates("kappa").sort_values("kappa").reset_index(drop=True)
    rows_val = []
    for _, row in df_f1.iterrows():
        kp = float(row["kappa"])
        sk = (kp - 1.0) / kp
        # Table 1 of Balestri 2026: A=5, q=2.01, s_hat=1.6, |delta|=0.16, zeta=-0.07, |s_delta|=0.33, s_zeta=-0.21, drR=-0.23
        p_nt = compute_miller_proxies(A=5.0, kappa=kp, delta=-0.16, zeta=-0.07,
                                      s_kappa=sk, s_delta=-0.33, s_zeta=-0.21, drR=-0.23, q=2.01, s_hat=1.6)
        p_pt = compute_miller_proxies(A=5.0, kappa=kp, delta=+0.16, zeta=-0.07,
                                      s_kappa=sk, s_delta=+0.33, s_zeta=-0.21, drR=-0.23, q=2.01, s_hat=1.6)
        rows_val.append(dict(
            kappa=kp,
            model_rel_vDy=1.0 - p_nt["vDy"] / p_pt["vDy"],
            model_rel_dvDy_dz=1.0 - p_nt["abs_dvDy_dz"] / p_pt["abs_dvDy_dz"],
            model_rel_gyy=1.0 - p_nt["gyy"] / p_pt["gyy"],
            ref_rel_vDy=float(row["rel_vDy"]),
            ref_rel_dvDy_dz=float(row["rel_dvDy_dz"]),
            ref_rel_gyy=float(row["rel_gyy"]),
            nt_vDy=p_nt["vDy"], pt_vDy=p_pt["vDy"],
            nt_dvDy=p_nt["abs_dvDy_dz"], pt_dvDy=p_pt["abs_dvDy_dz"],
            nt_gyy=p_nt["gyy"], pt_gyy=p_pt["gyy"],
            nested_ok=p_nt["nested_ok"] and p_pt["nested_ok"],
        ))
    df_val = pd.DataFrame(rows_val)
    df_val.to_csv(os.path.join(DATA_DIR, "proxy_validation_balestri_fig1.csv"), index=False)
    print("[1. Validation vs Balestri 2026 Fig. 1 (TCV #68145 kappa scan)]")
    for nm, mcol, rcol in [("vDy", "model_rel_vDy", "ref_rel_vDy"),
                           ("dvDy_dz", "model_rel_dvDy_dz", "ref_rel_dvDy_dz"),
                           ("gyy", "model_rel_gyy", "ref_rel_gyy")]:
        valid = df_val[[mcol, rcol]].dropna()
        rmse = np.sqrt(np.mean((valid[mcol] - valid[rcol])**2))
        corr = np.corrcoef(valid[mcol], valid[rcol])[0, 1]
        # Zero crossing
        sgn = np.sign(valid[mcol].values)
        idx = np.where(np.diff(sgn) != 0)[0]
        kv = df_val.loc[valid.index, "kappa"].values
        k0_m = np.interp(0.0, [valid[mcol].iloc[idx[0]+1], valid[mcol].iloc[idx[0]]],
                         [kv[idx[0]+1], kv[idx[0]]]) if len(idx) else np.nan
        idxr = np.where(np.diff(np.sign(df_val[rcol].values)) != 0)[0]
        k0_r = np.interp(0.0, [df_val[rcol].iloc[idxr[0]+1], df_val[rcol].iloc[idxr[0]]],
                         [df_val["kappa"].iloc[idxr[0]+1], df_val["kappa"].iloc[idxr[0]]]) if len(idxr) else np.nan
        print(f"  {nm:8s}: RMSE={rmse:.4f}, r={corr:.4f}, zero_cross model={k0_m:.3f} vs Balestri={k0_r:.3f} (n={len(valid)})")

    # ------------------------------------------------------------------
    # 2. Convergence in N_theta and sensitivity to theta_B
    # ------------------------------------------------------------------
    conv_rows = []
    ref_2048 = compute_miller_proxies(N_theta=2048, delta=-0.16, s_delta=-0.33)
    for Nth in [64, 128, 256, 512, 1024, 2048]:
        pr = compute_miller_proxies(N_theta=Nth, delta=-0.16, s_delta=-0.33)
        conv_rows.append(dict(sweep="N_theta", value=Nth, vDy=pr["vDy"], abs_dvDy_dz=pr["abs_dvDy_dz"], gyy=pr["gyy"],
                              rel_err_vDy=abs(pr["vDy"]/ref_2048["vDy"]-1),
                              rel_err_dvDy=abs(pr["abs_dvDy_dz"]/ref_2048["abs_dvDy_dz"]-1),
                              rel_err_gyy=abs(pr["gyy"]/ref_2048["gyy"]-1)))
    for tb in [0.5, 0.75, 1.0, 1.5, 2.0, np.pi]:
        p_nt = compute_miller_proxies(delta=-0.16, s_delta=-0.33, theta_B=tb)
        p_pt = compute_miller_proxies(delta=+0.16, s_delta=+0.33, theta_B=tb)
        conv_rows.append(dict(sweep="theta_B", value=float(tb),
                              vDy=1-p_nt["vDy"]/p_pt["vDy"],
                              abs_dvDy_dz=1-p_nt["abs_dvDy_dz"]/p_pt["abs_dvDy_dz"],
                              gyy=1-p_nt["gyy"]/p_pt["gyy"],
                              rel_err_vDy=np.nan, rel_err_dvDy=np.nan, rel_err_gyy=np.nan))
    df_conv = pd.DataFrame(conv_rows)
    df_conv.to_csv(os.path.join(DATA_DIR, "proxy_convergence_sensitivity.csv"), index=False)
    print("\n[2. Convergence (N_theta=512 vs 2048)]")
    r512 = df_conv[(df_conv["sweep"]=="N_theta") & (df_conv["value"]==512)].iloc[0]
    print(f"  rel err: vDy={r512['rel_err_vDy']:.2e}, dvDy={r512['rel_err_dvDy']:.2e}, gyy={r512['rel_err_gyy']:.2e}")

    # ------------------------------------------------------------------
    # 3. Compute zero-free-shape-parameter geometric proxies for ALL devices
    # ------------------------------------------------------------------
    # Load Balestri Table 2 & vector shape summaries
    # For each equilibrium, compute NT proxy and matched-PT (flipped delta, or AUG #36157!) proxy!
    # Also compute sensitivity to asym_blend = "sin" vs "tanh" vs "sharp"
    cases = [
        # (name, machine, A, kappa, s_kappa, delta_u, delta_l, zeta, s_zeta, s_delta_mag, drR, q, s_hat, pt_du, pt_dl, pt_A, pt_kappa, pt_q, pt_shat, exp_H98, exp_ratio_NT_PT, gene_QPT_QNT)
        dict(name="TCV_85531_k150", machine="TCV", A=4.5, kappa=1.40, s_kappa=0.19,
             du=-0.22, dl=-0.22, zeta=-0.05, s_zeta=-0.15, sd_mag=0.40, drR=-0.22, q=2.5, s_hat=1.6,
             pt_du=+0.19, pt_dl=+0.19, pt_A=4.5, pt_kappa=1.35, pt_q=2.5, pt_shat=1.6,
             exp_H98=0.90, exp_ratio_NT_PT=1.50, gene_QPT_QNT=np.nan, note="Balestri 2026 Fig 9-11 rho~0.85, 0.5MW step"),
        dict(name="TCV_86414_k095", machine="TCV", A=4.5, kappa=0.98, s_kappa=-0.02,
             du=-0.17, dl=-0.21, zeta=0.0, s_zeta=0.0, sd_mag=0.35, drR=-0.20, q=2.5, s_hat=1.6,
             pt_du=+0.18, pt_dl=+0.16, pt_A=4.5, pt_kappa=0.95, pt_q=2.5, pt_shat=1.6,
             exp_H98=0.77, exp_ratio_NT_PT=1.02, gene_QPT_QNT=np.nan, note="Balestri 2026 Fig 9-11 rho~0.85, 0.5MW step"),
        dict(name="TCV_68145_rTEM", machine="TCV", A=5.0, kappa=1.37, s_kappa=0.19,
             du=-0.16, dl=-0.16, zeta=-0.07, s_zeta=-0.21, sd_mag=0.33, drR=-0.23, q=2.01, s_hat=1.6,
             pt_du=+0.16, pt_dl=+0.16, pt_A=5.0, pt_kappa=1.37, pt_q=2.01, pt_shat=1.6,
             exp_H98=np.nan, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=1.50, note="Balestri 2024/2026 Table 1 rho=0.8"),
        dict(name="TCV_80450_matched", machine="TCV", A=3.57, kappa=1.35, s_kappa=0.15,
             du=-0.35, dl=-0.35, zeta=-0.05, s_zeta=-0.10, sd_mag=0.60, drR=-0.25, q=2.2, s_hat=1.7,
             pt_du=+0.35, pt_dl=+0.35, pt_A=3.57, pt_kappa=1.35, pt_q=2.2, pt_shat=1.7,
             exp_H98=np.nan, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=np.nan, note="Marinoni 2026 eps=0.28, LCFS davg~-0.5"),
        dict(name="DIIID_171421_lim", machine="DIII-D", A=4.0, kappa=1.28, s_kappa=0.04,
             du=-0.16, dl=-0.16, zeta=-0.05, s_zeta=-0.13, sd_mag=0.34, drR=-0.35, q=1.99, s_hat=1.75,
             pt_du=+0.16, pt_dl=+0.16, pt_A=4.0, pt_kappa=1.28, pt_q=1.99, pt_shat=1.75,
             exp_H98=0.95, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=1.76, note="Balestri 2026 Table 2 & Fig 23a rho=0.8"),
        dict(name="DIIID_armor_avg", machine="DIII-D", A=3.89, kappa=1.35, s_kappa=0.15,
             du=-0.35, dl=-0.35, zeta=-0.05, s_zeta=-0.10, sd_mag=0.60, drR=-0.30, q=2.3, s_hat=1.8,
             pt_du=+0.35, pt_dl=+0.35, pt_A=3.89, pt_kappa=1.35, pt_q=2.3, pt_shat=1.8,
             exp_H98=1.18, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=np.nan, note="Paz-Soldan 2024 median f_GW<=1, LCFS d~-0.5"),
        dict(name="AUG_43493_core", machine="AUG", A=4.12, kappa=1.46, s_kappa=0.20,
             du=-0.353, dl=+0.128, zeta=0.0, s_zeta=0.0, sd_mag=0.35, drR=-0.25, q=4.39, s_hat=2.46,
             pt_du=+0.169, pt_dl=+0.236, pt_A=3.75, pt_kappa=1.39, pt_q=3.69, pt_shat=2.97,
             exp_H98=0.70, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=1.59, note="Balestri 2026 Fig 17/23b rho=0.85 vs PT #36157"),
        dict(name="AUG_43493_LCFS", machine="AUG", A=3.55, kappa=1.66, s_kappa=0.35,
             du=-0.52, dl=+0.048, zeta=0.0, s_zeta=0.0, sd_mag=0.50, drR=-0.30, q=5.30, s_hat=3.2,
             pt_du=+0.263, pt_dl=+0.442, pt_A=3.29, pt_kappa=1.64, pt_q=4.0, pt_shat=3.2,
             exp_H98=0.70, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=np.nan, note="Vanovac 2026 text LCFS delta_top=-0.52, delta_bot=+0.048"),
        dict(name="AUG_2022_weak", machine="AUG", A=3.55, kappa=1.55, s_kappa=0.25,
             du=-0.35, dl=+0.08, zeta=0.0, s_zeta=0.0, sd_mag=0.35, drR=-0.25, q=4.5, s_hat=2.8,
             pt_du=+0.26, pt_dl=+0.44, pt_A=3.29, pt_kappa=1.55, pt_q=4.0, pt_shat=2.8,
             exp_H98=0.65, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=np.nan, note="Vanovac 2026 Sec 1 prior AUG typical"),
        dict(name="JET_105835_core", machine="JET", A=3.51, kappa=1.50, s_kappa=0.33,
             du=-0.177, dl=+0.198, zeta=-0.001, s_zeta=-0.10, sd_mag=0.60, drR=-0.30, q=3.78, s_hat=2.62,
             pt_du=+0.30, pt_dl=+0.30, pt_A=4.5, pt_kappa=1.50, pt_q=3.78, pt_shat=2.62,
             exp_H98=0.82, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=2.36, note="Balestri 2026 Fig 19/23c & Table 2 (PT sym d=0.3, A=4.5)"),
        # Also JET matched-A flipped check!
        dict(name="JET_105835_symA", machine="JET", A=4.50, kappa=1.50, s_kappa=0.33,
             du=-0.30, dl=-0.30, zeta=-0.001, s_zeta=-0.10, sd_mag=0.60, drR=-0.30, q=3.78, s_hat=2.62,
             pt_du=+0.30, pt_dl=+0.30, pt_A=4.50, pt_kappa=1.50, pt_q=3.78, pt_shat=2.62,
             exp_H98=0.82, exp_ratio_NT_PT=np.nan, gene_QPT_QNT=2.36, note="Balestri 2026 Table 2 symmetric Miller ref"),
    ]
    out_rows = []
    for c in cases:
        p_nt = compute_miller_proxies(
            A=c["A"], kappa=c["kappa"], delta=0.5*(c["du"]+c["dl"]), zeta=c["zeta"],
            s_kappa=c["s_kappa"], s_delta=-c["sd_mag"] if c["du"]+c["dl"]<0 else c["sd_mag"],
            s_zeta=c["s_zeta"], drR=c["drR"], q=c["q"], s_hat=c["s_hat"],
            delta_u=c["du"], delta_l=c["dl"], asym_blend="tanh"
        )
        p_pt = compute_miller_proxies(
            A=c["pt_A"], kappa=c["pt_kappa"], delta=0.5*(c["pt_du"]+c["pt_dl"]), zeta=c["zeta"],
            s_kappa=c["s_kappa"], s_delta=c["sd_mag"],
            s_zeta=c["s_zeta"], drR=c["drR"], q=c["pt_q"], s_hat=c["pt_shat"],
            delta_u=c["pt_du"], delta_l=c["pt_dl"], asym_blend="tanh"
        )
        # Composite zero-parameter stabilization index S_bal: mean of (a_NT/a_PT - 1) oriented positive = stabilizing!
        # Wait: Balestri Fig. 1 uses 1 - a_NT/a_PT < 0 for stabilization; so -(1 - a_NT/a_PT) = a_NT/a_PT - 1 > 0!
        # Note vDy < 0, so more negative vDy -> vDy_NT / vDy_PT > 1 => (vDy_NT/vDy_PT - 1) > 0!
        s_vDy = (p_nt["vDy"] / p_pt["vDy"]) - 1.0
        s_dv = (p_nt["abs_dvDy_dz"] / p_pt["abs_dvDy_dz"]) - 1.0
        s_gyy = (p_nt["gyy"] / p_pt["gyy"]) - 1.0
        # Geometric-mean ratio and arithmetic mean
        s_comb = (s_vDy + s_dv + s_gyy) / 3.0
        # Also test symmetric-delta-only approximations:
        # Compare d_avg, d_nonX (d_u for LSN), d_min
        out_rows.append(dict(
            name=c["name"], machine=c["machine"],
            A=c["A"], kappa=c["kappa"], du=c["du"], dl=c["dl"],
            delta_avg=0.5*(c["du"]+c["dl"]),
            delta_nonX=c["du"],
            delta_min=min(c["du"], c["dl"]),
            delta_diff_PT_avg=0.5*(c["pt_du"]+c["pt_dl"]) - 0.5*(c["du"]+c["dl"]),
            nt_vDy=p_nt["vDy"], pt_vDy=p_pt["vDy"],
            nt_dvDy=p_nt["abs_dvDy_dz"], pt_dvDy=p_pt["abs_dvDy_dz"],
            nt_gyy=p_nt["gyy"], pt_gyy=p_pt["gyy"],
            stab_vDy=s_vDy, stab_dvDy=s_dv, stab_gyy=s_gyy, stab_mean3=s_comb,
            stab_vDy_gyy=0.5*(s_vDy + s_gyy),
            exp_H98=c["exp_H98"], exp_ratio_NT_PT=c["exp_ratio_NT_PT"], gene_QPT_QNT=c["gene_QPT_QNT"],
            note=c["note"],
        ))
    df_cases = pd.DataFrame(out_rows)
    df_cases.to_csv(os.path.join(DATA_DIR, "proxy_multimachine_cases.csv"), index=False)
    print("\n[3. Zero-Parameter Geometric Proxy Predictions Across Devices]")
    cols_show = ["name", "kappa", "du", "dl", "delta_avg", "stab_vDy", "stab_dvDy", "stab_gyy", "stab_mean3", "exp_H98", "gene_QPT_QNT"]
    print(df_cases[cols_show].to_string(index=False, float_format=lambda x: f"{x:+.3f}" if abs(x)<10 else f"{x:.2f}"))

    # ------------------------------------------------------------------
    # 4. Also compare our analytic proxies directly against Balestri Fig. 14/16/18!
    # ------------------------------------------------------------------
    df_p = pd.read_csv(os.path.join(DATA_DIR, "balestri_profiles_proxies.csv"))
    print("\n[4. Reference Balestri Vector Proxy Values (Figs. 14, 16, 18)]")
    for (case, rho_t) in [("TCV_85531_NT_k150", 0.85), ("TCV_85520_PT_k150", 0.85),
                          ("TCV_86414_NT_k095", 0.85), ("TCV_86284_PT_k095", 0.85),
                          ("DIIID_171421_NT", 0.80), ("DIIID_171421_PT", 0.80),
                          ("AUG_43493_NT", 0.85), ("AUG_36157_PT", 0.85),
                          ("AUG_43493_NT", 0.98), ("AUG_36157_PT", 0.98)]:
        vals = {}
        for qn in ["vDy", "dvDy_dz", "gyy"]:
            g = df_p[(df_p["case"]==case) & (df_p["qty"]==qn)].sort_values("rho_tor")
            if len(g):
                vals[qn] = float(np.interp(rho_t, g["rho_tor"], g["value"]))
        print(f"  {case:20s} rho={rho_t:.2f}: vDy={vals.get('vDy',np.nan):+.3f}, dvDy={vals.get('dvDy_dz',np.nan):.3f}, gyy={vals.get('gyy',np.nan):.3f}")

    # ------------------------------------------------------------------
    # 5. Compute 2D (delta_u, delta_l) proxy asymmetry surface at fixed kappa=1.5, A=3.8
    #    Test explicitly whether upper-half / average / minimum triangularity governs!
    # ------------------------------------------------------------------
    grid_d = np.linspace(-0.55, 0.35, 19)
    surf_rows = []
    # Fixed PT reference (delta_u = +0.3, delta_l = +0.3)
    p_ref = compute_miller_proxies(A=3.8, kappa=1.5, delta=+0.3, s_kappa=0.25, s_delta=+0.6,
                                   zeta=0.0, s_zeta=0.0, drR=-0.25, q=3.0, s_hat=2.0)
    for du in grid_d:
        for dl in grid_d:
            pr = compute_miller_proxies(A=3.8, kappa=1.5, delta=0.5*(du+dl), s_kappa=0.25, s_delta=0.6,
                                        zeta=0.0, s_zeta=0.0, drR=-0.25, q=3.0, s_hat=2.0,
                                        delta_u=du, delta_l=dl, asym_blend="tanh")
            surf_rows.append(dict(
                du=float(du), dl=float(dl),
                d_avg=float(0.5*(du+dl)), d_min=float(min(du, dl)),
                stab_vDy=float(pr["vDy"]/p_ref["vDy"]-1),
                stab_dvDy=float(pr["abs_dvDy_dz"]/p_ref["abs_dvDy_dz"]-1),
                stab_gyy=float(pr["gyy"]/p_ref["gyy"]-1),
                stab_mean3=float(((pr["vDy"]/p_ref["vDy"]-1)+(pr["abs_dvDy_dz"]/p_ref["abs_dvDy_dz"]-1)+(pr["gyy"]/p_ref["gyy"]-1))/3.0),
            ))
    df_surf = pd.DataFrame(surf_rows)
    df_surf.to_csv(os.path.join(DATA_DIR, "proxy_surface_du_dl.csv"), index=False)
    # Check effective up-down weighting w_u * delta_u + (1 - w_u) * delta_l in linear fit of stab_mean3 (symmetric test!)
    X_w = np.column_stack([np.ones(len(df_surf)), df_surf["du"], df_surf["dl"]])
    for col in ["stab_vDy", "stab_dvDy", "stab_gyy", "stab_mean3"]:
        bw, *_ = np.linalg.lstsq(X_w, df_surf[col].values, rcond=None)
        w_u = bw[1] / (bw[1] + bw[2]) if abs(bw[1]+bw[2]) > 1e-9 else np.nan
        r2 = 1.0 - np.var(df_surf[col].values - X_w @ bw) / np.var(df_surf[col].values)
        print(f"  [Up-down symmetry check {col:10s}] coef_du={bw[1]:+.3f}, coef_dl={bw[2]:+.3f}, w_u={w_u:.3f}, R2={r2:.4f}")

    # Test sensitivity of asym_blend for AUG #43493 (du=-0.52, dl=+0.048) vs symmetric (-0.236, -0.236)
    print("\n[5. Asymmetry Sensitivity for AUG #43493 LCFS (du=-0.52, dl=+0.048)]")
    p_pt_a = compute_miller_proxies(A=3.55, kappa=1.66, delta=+0.35, s_kappa=0.35, s_delta=+0.50, zeta=0.0, s_zeta=0.0, drR=-0.30, q=5.3, s_hat=3.2)
    for bl in ["sin", "tanh", "sharp"]:
        p_as = compute_miller_proxies(A=3.55, kappa=1.66, delta=-0.236, s_kappa=0.35, s_delta=-0.50, zeta=0.0, s_zeta=0.0, drR=-0.30, q=5.3, s_hat=3.2,
                                      delta_u=-0.52, delta_l=+0.048, asym_blend=bl)
        print(f"  blend={bl:5s}: s_vDy={p_as['vDy']/p_pt_a['vDy']-1:+.3f}, s_dvDy={p_as['abs_dvDy_dz']/p_pt_a['abs_dvDy_dz']-1:+.3f}, s_gyy={p_as['gyy']/p_pt_a['gyy']-1:+.3f}")
    p_sym = compute_miller_proxies(A=3.55, kappa=1.66, delta=-0.236, s_kappa=0.35, s_delta=-0.50, zeta=0.0, s_zeta=0.0, drR=-0.30, q=5.3, s_hat=3.2)
    print(f"  sym_davg   : s_vDy={p_sym['vDy']/p_pt_a['vDy']-1:+.3f}, s_dvDy={p_sym['abs_dvDy_dz']/p_pt_a['abs_dvDy_dz']-1:+.3f}, s_gyy={p_sym['gyy']/p_pt_a['gyy']-1:+.3f}")
    p_strong = compute_miller_proxies(A=3.55, kappa=1.66, delta=-0.52, s_kappa=0.35, s_delta=-0.50, zeta=0.0, s_zeta=0.0, drR=-0.30, q=5.3, s_hat=3.2)
    print(f"  sym_dtop   : s_vDy={p_strong['vDy']/p_pt_a['vDy']-1:+.3f}, s_dvDy={p_strong['abs_dvDy_dz']/p_pt_a['abs_dvDy_dz']-1:+.3f}, s_gyy={p_strong['gyy']/p_pt_a['gyy']-1:+.3f}")


if __name__ == "__main__":
    main()
