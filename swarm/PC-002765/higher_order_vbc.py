"""
Part D: Non-perturbative Tseliakhovich-Hirata (2010) supersonic streaming velocity v_bc,
nonlinearity / 3rd-order breakdown assessment, and exact dxe * v_bc magnetogenesis
at k = 10 h/kpc (= 10^4 h/Mpc = 6736 Mpc^-1).

Uses <= 2 CPU threads.
"""
from __future__ import annotations
import numpy as np
from numba import njit, prange
from recomb import (
    CosmologyBackground, PLANCK2018,
    C_CGS, K_B_CGS, H_PLANCK_CGS, M_E_CGS, M_P_CGS,
    E_I_H, E_ALPHA_H, LAMBDA_2S1S, LAM_ALPHA_CM, MPC_CM,
)
from boltzmann_fast import solve_mode_fast, _alpha_B_jit, _interp_bg
import mag_second_order as m2


@njit
def _dxe_coeffs_complex(a, Hcal, xe, xH, Tb, T0, n_H0, F_fudge, db_re, db_im, dTb_re, dTb_im):
    """Complex-valued (rate_diag, src_re, src_im) for d(dxe)/deta = -rate * dxe + src (dg=0, psi=0)."""
    z = 1.0 / a - 1.0
    if z > 1800.0:
        return 0.0, 0.0, 0.0
    T_g = T0 / a
    n_H = n_H0 * a ** (-3)
    t4 = Tb / 1e4
    aB = _alpha_B_jit(Tb, F_fudge)
    dln_aB = -0.6166 - 0.6703 * 0.5300 * t4 ** 0.5300 / (1.0 + 0.6703 * t4 ** 0.5300)
    fac = a * (MPC_CM / C_CGS)
    if z < 700.0:
        r = aB * n_H * xe * fac
        return r, -r * (db_re + dln_aB * dTb_re), -r * (db_im + dln_aB * dTb_im)
    H_cgs = Hcal * C_CGS / (a * MPC_CM)
    aBg = _alpha_B_jit(T_g, F_fudge)
    saha = (2.0 * np.pi * 9.1093837015e-28 * K_B_CGS * T_g / H_PLANCK_CGS ** 2) ** 1.5
    bB = aBg * saha * np.exp(-0.25 * E_I_H / (K_B_CGS * T_g))
    K_H = LAM_ALPHA_CM ** 3 / (8.0 * np.pi * H_cgs)
    num = 1.0 + K_H * LAMBDA_2S1S * n_H * (1.0 - xH)
    den = 1.0 + K_H * (LAMBDA_2S1S + bB) * n_H * (1.0 - xH)
    C_r = num / den
    ex_a = np.exp(-E_ALPHA_H / (K_B_CGS * T_g))
    R_ion = bB * ex_a * (1.0 - xH)
    R_rec = aB * n_H * xe * xH
    frac_xH = xH / max(xe, 1e-12)
    # Linear coefficients of db and dTb (dg=0, psi=0 since Silk-damped high-k)
    dtn_b = K_H * LAMBDA_2S1S * n_H * (1.0 - xH)
    dtb_b = K_H * bB * n_H * (1.0 - xH)
    dCr_b = C_r * (dtn_b / num - (dtn_b + dtb_b) / den)
    dxH_0 = C_r * (R_ion - R_rec)
    c_b = fac / max(xH, 1e-12) * (C_r * (-R_rec) + dCr_b * (R_ion - R_rec))
    c_T = fac / max(xH, 1e-12) * (C_r * (-R_rec * dln_aB))
    dtn_x = -K_H * LAMBDA_2S1S * n_H * xH
    dtb_x = -K_H * bB * n_H * xH
    dCr_x = C_r * (dtn_x / num - (dtn_x + dtb_x) / den)
    dRi_x = -bB * ex_a * xH
    dRr_x = R_rec * (1.0 + frac_xH)
    c_x = fac / max(xH, 1e-12) * (C_r * (dRi_x - dRr_x) + dCr_x * (R_ion - R_rec) - dxH_0)
    r = -c_x if c_x < 0.0 else 0.0
    return r, c_b * db_re + c_T * dTb_re, c_b * db_im + c_T * dTb_im


@njit
def solve_th10_mode_jit(
    k, vbc_rec, a_rec, mu,
    eta_out,
    dc0, tc0, db0, tb0, dTb0, dxe0,
    H0_Mpc, Ob, Oc, T0, n_H0, f_He, F_fudge,
    lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t,
    with_dxe, with_bp, cfl_vbc, dt_lna_max,
):
    """
    Solve the Tseliakhovich-Hirata (2010) coupled linear ODE in the BARYON frame
    starting at eta_out[0] with initial real perturbations (dc0, tc0, db0, tb0, dTb0, dxe0)
    (normalized to zeta_in = -1).
    CDM drifts with velocity +v_bc(a) = vbc_rec * (a_rec / a) along k*mu.
    Uses exact rotating-phase transformation for the advection operator:
      dc_tilde = dc * exp(+i * k * mu * int v_bc deta)
    so there is NO oscillation stiffness in dc_tilde or tc_tilde even for k*v_bc*deta ~ 1000!
    Wait: check that!
      (d/deta + i k v_bc mu) dc = -tc  =>  d(dc_tilde)/deta = -tc_tilde
      (d/deta + H + i k v_bc mu) tc = -1.5 H0^2 a^-1 (Oc dc + Ob db)
      => d(tc_tilde)/deta + H tc_tilde = -1.5 H0^2 a^-1 (Oc dc_tilde + Ob db * exp(+i phi_bc))!
      And in baryon Euler, gravity uses Oc dc_tilde * exp(-i phi_bc) + Ob db!
    Phase-resolved RK2/CN resolves exp(+-i phi_bc) with d(phi_bc) <= cfl_vbc!
    Returns arrays (n_out,) of real/imag for db, vb (=tb/k), dTb, dxe, dc, vc.
    """
    n_out = eta_out.shape[0]
    db_re = np.zeros(n_out); db_im = np.zeros(n_out)
    vb_re = np.zeros(n_out); vb_im = np.zeros(n_out)
    dT_re = np.zeros(n_out); dT_im = np.zeros(n_out)
    dx_re = np.zeros(n_out); dx_im = np.zeros(n_out)
    dc_re = np.zeros(n_out); dc_im = np.zeros(n_out)

    db_r, db_i = db0, 0.0
    tb_r, tb_i = tb0, 0.0
    dT_r, dT_i = dTb0, 0.0
    dx_r, dx_i = dxe0, 0.0
    dct_r, dct_i = dc0, 0.0
    tct_r, tct_i = tc0, 0.0
    phi_bc = 0.0  # int k * mu * v_bc(eta) deta

    db_re[0] = db_r; vb_re[0] = tb_r / k; dT_re[0] = dT_r; dx_re[0] = dx_r; dc_re[0] = dct_r

    k2 = k * k
    H02 = H0_Mpc * H0_Mpc
    eta = eta_out[0]
    i_out = 1
    while i_out < n_out:
        eta_target = eta_out[i_out]
        while eta < eta_target - 1e-14:
            a, Hc, R, kp, xe, xH, Tb, gC, cs2 = _interp_bg(
                eta, lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t
            )
            kv = abs(k * mu * vbc_rec * (a_rec / a))
            cs_eff = np.sqrt(max(cs2, 0.0))
            dt = min(dt_lna_max / Hc, 0.12 / max(k * cs_eff, Hc))
            if kv > 1e-12:
                dt = min(dt, cfl_vbc / kv)
            if eta + dt > eta_target:
                dt = eta_target - eta
            if dt <= 1e-15 * eta:
                break

            eta_m = eta + 0.5 * dt
            eta_n = eta + dt
            a_m, Hc_m, R_m, kp_m, xe_m, xH_m, Tb_m, gC_m, cs2_m = _interp_bg(
                eta_m, lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t
            )
            a_n, _, _, _, _, _, _, _, _ = _interp_bg(
                eta_n, lneta_min, inv_dx, a_t, Hc_t, R_t, kp_t, xe_t, xH_t, Tb_t, gC_t, cs2_t
            )
            kv_m = k * mu * vbc_rec * (a_rec / a_m)
            dphi = kv_m * dt
            phi_m = phi_bc + 0.5 * dphi
            cp = np.cos(phi_m); sp = np.sin(phi_m)  # exp(+i phi_m) = cp + i sp; exp(-i phi_m) = cp - i sp

            # Save old
            db0r, db0i = db_r, db_i
            tb0r, tb0i = tb_r, tb_i
            dT0r, dT0i = dT_r, dT_i
            dx0r, dx0i = dx_r, dx_i
            dc0r, dc0i = dct_r, dct_i
            tc0r, tc0i = tct_r, tct_i

            drag = kp_m / R_m
            th_b = 0.5 + 0.5 * (drag * dt) / (2.0 + drag * dt)
            om_b = 1.0 - th_b
            grav_pref = -1.5 * H02 * (a_m ** -1)
            rat = (T0 / a_m) / Tb_m
            rT = gC_m * rat
            thT = 0.5 + 0.5 * (rT * dt) / (2.0 + rT * dt)
            omT = 1.0 - thT
            dxe_fac = xe_m / (1.0 + f_He + xe_m)
            dxe_fac2 = (1.0 + f_He) / (1.0 + f_He + xe_m)

            # 2-iteration midpoint Crank-Nicolson (with exact implicit damping for drag, rT, rx)
            for it in range(2):
                wt0 = 1.0 if it == 0 else 0.5
                wtn = 0.0 if it == 0 else 0.5
                dbm_r = wt0 * db0r + wtn * db_r; dbm_i = wt0 * db0i + wtn * db_i
                dTm_r = wt0 * dT0r + wtn * dT_r; dTm_i = wt0 * dT0i + wtn * dT_i
                dxm_r = wt0 * dx0r + wtn * dx_r; dxm_i = wt0 * dx0i + wtn * dx_i
                dcm_r = wt0 * dc0r + wtn * dct_r; dcm_i = wt0 * dc0i + wtn * dct_i

                # psi_c = grav_pref * (Oc * dc_tilde + Ob * db * exp(+i phi_m)) / k^2
                # Notice gravity force in theta eq is +k^2 * psi = grav_pref * (Oc dc + Ob db)!
                dbe_r = dbm_r * cp - dbm_i * sp
                dbe_i = dbm_r * sp + dbm_i * cp
                fc_r = grav_pref * (Oc * dcm_r + Ob * dbe_r)
                fc_i = grav_pref * (Oc * dcm_i + Ob * dbe_i)

                # dc * exp(-i phi_m)
                dce_r = dcm_r * cp + dcm_i * sp
                dce_i = -dcm_r * sp + dcm_i * cp
                fb_r = grav_pref * (Oc * dce_r + Ob * dbm_r)
                fb_i = grav_pref * (Oc * dce_i + Ob * dbm_i)

                if with_bp:
                    p_r = k2 * cs2_m * (dbm_r + dTm_r + dxe_fac * dxm_r)
                    p_i = k2 * cs2_m * (dbm_i + dTm_i + dxe_fac * dxm_i)
                else:
                    p_r = 0.0; p_i = 0.0

                # Update tc_tilde, dc_tilde (note sign: d(tc)/deta + H tc = +grav_pref*(Oc dc + Ob db)?
                # WAIT: check MB95 sign!
                #   MB95: d(theta)/deta + H theta = +k^2 * psi,  Poisson: k^2 phi = -1.5 H0^2 a^-1 delta!
                #   SO +k^2 psi = -1.5 H0^2 a^-1 delta! That MATCHES grav_pref = -1.5 H0^2 a^-1!
                #   And d(delta)/deta = -theta!
                denom_c = 1.0 + 0.5 * dt * Hc_m
                tct_r = (tc0r + dt * (fc_r - 0.5 * Hc_m * tc0r)) / denom_c
                tct_i = (tc0i + dt * (fc_i - 0.5 * Hc_m * tc0i)) / denom_c
                dct_r = dc0r - 0.5 * dt * (tc0r + tct_r)
                dct_i = dc0i - 0.5 * dt * (tc0i + tct_i)

                # Update tb, db (implicit drag + Hc)
                denom_b = 1.0 + th_b * dt * (Hc_m + drag)
                tb_r = (tb0r + dt * (fb_r + p_r - om_b * (Hc_m + drag) * tb0r)) / denom_b
                tb_i = (tb0i + dt * (fb_i + p_i - om_b * (Hc_m + drag) * tb0i)) / denom_b
                db_r = db0r - 0.5 * dt * (tb0r + tb_r)
                db_i = db0i - 0.5 * dt * (tb0i + tb_i)
                ddb_r = -0.5 * (tb0r + tb_r)
                ddb_i = -0.5 * (tb0i + tb_i)

                # Update dTb
                sT_r = (2.0 / 3.0) * ddb_r + gC_m * (rat - 1.0) * dxe_fac2 * dxm_r
                sT_i = (2.0 / 3.0) * ddb_i + gC_m * (rat - 1.0) * dxe_fac2 * dxm_i
                denom_T = 1.0 + thT * dt * rT
                dT_r = (dT0r + dt * (sT_r - omT * rT * dT0r)) / denom_T
                dT_i = (dT0i + dt * (sT_i - omT * rT * dT0i)) / denom_T

                # Update dxe
                if with_dxe:
                    rx, sx_r, sx_i = _dxe_coeffs_complex(
                        a_m, Hc_m, xe_m, xH_m, Tb_m, T0, n_H0, F_fudge,
                        dbm_r, dbm_i, dTm_r, dTm_i,
                    )
                    thx = 0.5 + 0.5 * (rx * dt) / (2.0 + rx * dt)
                    omx = 1.0 - thx
                    dx_r = (dx0r + dt * (sx_r - omx * rx * dx0r)) / (1.0 + thx * dt * rx)
                    dx_i = (dx0i + dt * (sx_i - omx * rx * dx0i)) / (1.0 + thx * dt * rx)
                else:
                    dx_r = 0.0; dx_i = 0.0

            phi_bc += dphi
            eta = eta_n

        db_re[i_out] = db_r; db_im[i_out] = db_i
        vb_re[i_out] = tb_r / k; vb_im[i_out] = tb_i / k
        dT_re[i_out] = dT_r; dT_im[i_out] = dT_i
        dx_re[i_out] = dx_r; dx_im[i_out] = dx_i
        cpn = np.cos(phi_bc); spn = np.sin(phi_bc)
        dc_re[i_out] = dct_r * cpn + dct_i * spn
        dc_im[i_out] = -dct_r * spn + dct_i * cpn
        i_out += 1

    return db_re, db_im, vb_re, vb_im, dT_re, dT_im, dx_re, dx_im, dc_re, dc_im


def compute_streaming_velocity_rms(bg: CosmologyBackground, z_eval: float = 1000.0) -> dict:
    """Compute exact sigma_{v_bc}(z) and sigma_{v_gb}(z) from linear Boltzmann transfers."""
    k_v = np.geomspace(1e-4, 10.0, 120)
    z_g = np.array([z_eval])
    tab = m2.build_transfer_table(bg, k_v, z_g, lmax_nu=25, cfl=0.10, dt_lna_max=0.008)
    Dz2 = bg.A_s * (k_v / bg.k_pivot) ** (bg.n_s - 1.0)
    v_bc = tab["v_b"][:, 0] - tab["v_c"][:, 0]
    v_gb = tab["dv_gb"][:, 0]
    sig_vbc = float(np.sqrt(np.trapezoid(Dz2 * v_bc ** 2, np.log(k_v))))
    sig_vgb = float(np.sqrt(np.trapezoid(Dz2 * v_gb ** 2, np.log(k_v))))
    # Also compute k-contribution peak
    dvar = Dz2 * v_bc ** 2
    k_peak = float(k_v[int(np.argmax(dvar))])
    # Also check v_bc at z=1090, 1000, 500, 100, 10
    z_list = np.array([1090.0, 1000.0, 500.0, 300.0, 100.0, 30.0, 10.0])
    tab_z = m2.build_transfer_table(bg, k_v, z_list, lmax_nu=25, cfl=0.10, dt_lna_max=0.008)
    sig_vbc_z = []
    sig_vgb_z = []
    for iz in range(len(z_list)):
        vb_c = tab_z["v_b"][:, iz] - tab_z["v_c"][:, iz]
        vg_b = tab_z["dv_gb"][:, iz]
        sig_vbc_z.append(float(np.sqrt(np.trapezoid(Dz2 * vb_c ** 2, np.log(k_v)))))
        sig_vgb_z.append(float(np.sqrt(np.trapezoid(Dz2 * vg_b ** 2, np.log(k_v)))))
    return dict(
        z_eval=z_eval,
        sig_vbc_c=sig_vbc,
        sig_vbc_kms=sig_vbc * C_CGS / 1e5,
        sig_vgb_c=sig_vgb,
        sig_vgb_kms=sig_vgb * C_CGS / 1e5,
        k_peak_Mpc=k_peak,
        z_list=z_list,
        sig_vbc_z_kms=np.array(sig_vbc_z) * C_CGS / 1e5,
        sig_vgb_z_kms=np.array(sig_vgb_z) * C_CGS / 1e5,
        sig_vbc_z_c=np.array(sig_vbc_z),
        sig_vgb_z_c=np.array(sig_vgb_z),
    )


def compute_dxe_vbc_nonperturbative(
    bg: CosmologyBackground,
    k_eval: np.ndarray,
    z_match: float = 1000.0,
    z_end: float = 10.0,
    sig_vbc_rec: float | None = None,
    n_v: int = 10,
    n_mu: int = 12,
    v_max_sig: float = 3.5,
) -> dict:
    """
    Compute the exact non-perturbative baryon-frame dxe(k; v_bc) * v_gb(L) magnetic field
    Q_dxe_vbc(k, z) averaged over the 3D Maxwellian P(v_bc) and angle mu = k_hat . v_bc_hat.

    Exact equation in a patch of streaming velocity v_bc (where v_gb ~ -v_bc post-recomb):
      (d/deta + H + kp/R) v_{b,perp}(k, eta) = (kp/R) * dxe(k, eta; v_bc, mu) * v_{gb,perp}(eta)
      d(a^2 B_perp)/deta = -k * C0(a) * v_{b,perp}(k, eta)
    Notice v_{gb,perp}^2 = v_gb^2 * (1 - mu^2), and we also check replacing v_gb by exact
    sigma_{v_gb}(z) (uncorrelated/partially correlated with v_bc) vs v_gb = -v_bc!
    Wait: check correlation! Since v_bc = v_b - v_c and v_gb = v_g - v_b, at z < 1000 both are
    evaluated from the exact same linear k_2 modes, so compute <v_bc(z_rec) . v_gb(z)> / sig_vbc^2!
    """
    # Compute exact v_bc and v_gb correlation across z
    z_g = np.concatenate([
        np.linspace(z_match, 700.0, 50, endpoint=False),
        np.geomspace(700.0, z_end, 80),
    ])
    a_g = 1.0 / (1.0 + z_g)
    eta_g = np.array([bg.eta_of_a(x) for x in a_g])
    Hc_g = bg.H_cal_of_a(a_g)
    R_g = bg.R_b_of_a(a_g)
    kp_g = np.array([bg.kappa_prime_Mpc(x) for x in a_g])
    C0_g = bg.mass_ratio_factor * bg.E_drag_pref0_G * a_g ** (-2)

    k_L = np.geomspace(1e-4, 10.0, 100)
    tab_L = m2.build_transfer_table(bg, k_L, z_g, lmax_nu=25, cfl=0.10, dt_lna_max=0.008)
    Dz2_L = bg.A_s * (k_L / bg.k_pivot) ** (bg.n_s - 1.0)
    vbc_0 = tab_L["v_b"][:, 0] - tab_L["v_c"][:, 0]
    sig_vbc_0 = float(np.sqrt(np.trapezoid(Dz2_L * vbc_0 ** 2, np.log(k_L))))
    if sig_vbc_rec is None:
        sig_vbc_rec = sig_vbc_0
    a_rec = 1.0 / (1.0 + z_match)
    # Exact projection of v_gb(z) onto v_bc(z_match) and orthogonal residual!
    #   v_gb(z) = alpha(z) * v_bc(z_match) + v_gb_orth(z)
    #   where alpha(z) = <v_gb(z) . v_bc(z_match)> / sig_vbc^2,
    #         sig_orth^2(z) = <v_gb(z)^2> - alpha(z)^2 * sig_vbc^2.
    alpha_z = np.zeros(len(z_g))
    sig_vgb_z = np.zeros(len(z_g))
    sig_orth_z = np.zeros(len(z_g))
    for iz in range(len(z_g)):
        vgb = tab_L["dv_gb"][:, iz]
        cov = float(np.trapezoid(Dz2_L * vgb * vbc_0, np.log(k_L)))
        var_g = float(np.trapezoid(Dz2_L * vgb ** 2, np.log(k_L)))
        alpha_z[iz] = cov / max(sig_vbc_0 ** 2, 1e-30)
        sig_vgb_z[iz] = np.sqrt(max(var_g, 0.0))
        sig_orth_z[iz] = np.sqrt(max(var_g - alpha_z[iz] ** 2 * sig_vbc_0 ** 2, 0.0))

    # Gauss-Maxwellian quadrature in u = v_bc / sig_vbc (3D: P(u) du = sqrt(2/pi) * 3*sqrt(3)...
    #   with sig_1 = sig_vbc/sqrt(3), P(u) du = sqrt(54/pi) * u^2 * exp(-1.5 * u^2) du; check int u^2 P(u) du = 1!)
    u_grid = np.linspace(0.5 * v_max_sig / n_v, v_max_sig * (1.0 - 0.5 / n_v), n_v)
    du = v_max_sig / n_v
    w_u = np.sqrt(54.0 / np.pi) * u_grid ** 2 * np.exp(-1.5 * u_grid ** 2) * du
    w_u /= np.sum(w_u)  # exact normalization
    mu_grid = np.linspace(-1.0 + 1.0 / n_mu, 1.0 - 1.0 / n_mu, n_mu)
    w_mu = np.full(n_mu, 1.0 / n_mu)

    # Check both: (a) v_bc = 0 (matches linear!), (b) Maxwellian-averaged TH10 with exact v_gb = alpha*v_bc + v_orth!
    # Also compute TH10-suppressed (db, dTb, dxe) transfer functions for Biermann battery!
    F_fudge = 1.14
    Q_vbc0 = np.zeros((len(k_eval), len(z_g)))
    Q_vbc_avg = np.zeros((len(k_eval), len(z_g)))
    Q_vbc_1sig = np.zeros((len(k_eval), len(z_g)))
    dxe_rms_0 = np.zeros((len(k_eval), len(z_g)))
    dxe_rms_avg = np.zeros((len(k_eval), len(z_g)))
    db_rms_0 = np.zeros((len(k_eval), len(z_g)))
    db_rms_avg = np.zeros((len(k_eval), len(z_g)))
    dT_rms_avg = np.zeros((len(k_eval), len(z_g)))

    for ik, k in enumerate(k_eval):
        Dz = np.sqrt(bg.A_s * (k / bg.k_pivot) ** (bg.n_s - 1.0))
        skip_z = float(max(2000.0, min(5e7, 1e6 * (k / (6.0 * 4061.0)) ** (2.0 / 3.0)))) if k >= 3.0 else None
        r0 = solve_mode_fast(
            bg, float(k), np.array([z_match]),
            lmax_g=60 if k > 3.0 else 200, lmax_nu=20,
            with_pol=True, with_delta_xe=True, with_baryon_pressure=True,
            cfl=0.10, dt_lna_max=0.008, skip_rad_below_z=skip_z,
        )
        dc0 = float(r0["delta_c"][0]); tc0 = float(r0["v_c"][0] * k)
        db0 = float(r0["delta_b"][0]); tb0 = float(r0["v_b"][0] * k)
        dTb0 = float(r0["delta_Tb"][0]); dxe0 = float(r0["delta_xe"][0])

        # Helper to integrate B_perp(eta) from dxe(eta) and wind v_par(eta) (parallel to v_bc) & v_orth(eta)
        def integrate_B(dx_r, dx_i, v_par_amp, mu_val):
            # v_perp^2 = (1 - mu^2) * v_par^2 + (2/3) * sig_orth^2 (for isotropic 3D v_orth!)
            # Actually exact: B^2 = (1 - mu^2) |B_par|^2 + (2/3) |B_orth|^2!
            # Wait: for v_par = alpha(z) * u * sig_vbc_0, B_par is coherent with u*mu;
            #       for v_orth, component perpendicular to k_hat has variance (2/3) * sig_orth^2(z) (since 2 of 3 dims are perp to k_hat)!
            # Check exact linear limit (u -> 0 in dxe):
            #   <v_perp^2> = <v_gb^2> * (2/3) = (alpha^2 * sig_vbc^2 * <u^2*(1-mu^2)> + (2/3)*sig_orth^2)
            #   CHECK: <u^2> = 1, <1 - mu^2> = 2/3 => EXACTLY (2/3) * sig_vgb^2!!
            vb_pr = 0.0; vb_pi = 0.0; B_pr = 0.0; B_pi = 0.0
            vb_or = 0.0; vb_oi = 0.0; B_or = 0.0; B_oi = 0.0
            B2 = np.zeros(len(z_g))
            for iz in range(len(z_g) - 1):
                d_eta = eta_g[iz + 1] - eta_g[iz]
                Hm = 0.5 * (Hc_g[iz] + Hc_g[iz + 1])
                Rm = 0.5 * (R_g[iz] + R_g[iz + 1])
                kpm = 0.5 * (kp_g[iz] + kp_g[iz + 1])
                C0m = 0.5 * (C0_g[iz] + C0_g[iz + 1])
                drag = kpm / Rm
                dxr_m = 0.5 * (dx_r[iz] + dx_r[iz + 1])
                dxi_m = 0.5 * (dx_i[iz] + dx_i[iz + 1])
                al_m = 0.5 * (alpha_z[iz] + alpha_z[iz + 1])
                so_m = 0.5 * (sig_orth_z[iz] + sig_orth_z[iz + 1])
                th = 0.5 + 0.5 * (drag * d_eta) / (2.0 + drag * d_eta)
                om = 1.0 - th
                den = 1.0 + th * d_eta * (Hm + drag)
                # Parallel component (alpha * v_par_amp)
                vp_m = al_m * v_par_amp
                vbp_rn = (vb_pr + d_eta * (drag * dxr_m * vp_m - om * (Hm + drag) * vb_pr)) / den
                vbp_in = (vb_pi + d_eta * (drag * dxi_m * vp_m - om * (Hm + drag) * vb_pi)) / den
                vbpm_r = th * vbp_rn + om * vb_pr
                vbpm_i = th * vbp_in + om * vb_pi
                B_pr += -k * C0m * vbpm_r * d_eta
                B_pi += -k * C0m * vbpm_i * d_eta
                vb_pr, vb_pi = vbp_rn, vbp_in
                # Orthogonal component (sig_orth)
                vbo_rn = (vb_or + d_eta * (drag * dxr_m * so_m - om * (Hm + drag) * vb_or)) / den
                vbo_in = (vb_oi + d_eta * (drag * dxi_m * so_m - om * (Hm + drag) * vb_oi)) / den
                vbom_r = th * vbo_rn + om * vb_or
                vbom_i = th * vbo_in + om * vb_oi
                B_or += -k * C0m * vbom_r * d_eta
                B_oi += -k * C0m * vbom_i * d_eta
                vb_or, vb_oi = vbo_rn, vbo_in
                B2[iz + 1] = ((1.0 - mu_val ** 2) * (B_pr ** 2 + B_pi ** 2) + (2.0 / 3.0) * (B_or ** 2 + B_oi ** 2))
            return B2

        # (a) v_bc = 0 limit (exact linear squeezed-limit check!)
        db0_r, db0_i, _, _, dT0_r, dT0_i, dx0_r, dx0_i, _, _ = solve_th10_mode_jit(
            float(k), 0.0, a_rec, 0.0, eta_g,
            dc0, tc0, db0, tb0, dTb0, dxe0,
            bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0,
            0.0 if bg.recomb_model == "recfast_nohe" else bg.f_He, F_fudge,
            bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
            bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
            True, True, 0.08, 0.008,
        )
        # Note: for v_bc = 0, average over u^2*(1-mu^2) -> 2/3 * sig_vbc_0^2!
        B2_lin = np.zeros(len(z_g))
        for iu, u in enumerate(u_grid):
            for im, mu in enumerate(mu_grid):
                B2_lin += w_u[iu] * w_mu[im] * integrate_B(dx0_r * Dz, dx0_i * Dz, u * sig_vbc_0, mu)
        Q_vbc0[ik] = np.sqrt(B2_lin)
        dxe_rms_0[ik] = np.sqrt(db0_r * 0.0 + dx0_r ** 2 + dx0_i ** 2) * Dz
        db_rms_0[ik] = np.sqrt(db0_r ** 2 + db0_i ** 2) * Dz

        # (b) Exact Maxwellian-averaged TH10!
        B2_avg = np.zeros(len(z_g))
        dx2_avg = np.zeros(len(z_g))
        db2_avg = np.zeros(len(z_g))
        dT2_avg = np.zeros(len(z_g))
        for iu, u in enumerate(u_grid):
            vbc_u = u * sig_vbc_rec
            for im, mu in enumerate(mu_grid):
                dbr, dbi, _, _, dTr, dTi, dxr, dxi, _, _ = solve_th10_mode_jit(
                    float(k), vbc_u, a_rec, float(mu), eta_g,
                    dc0, tc0, db0, tb0, dTb0, dxe0,
                    bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0,
                    0.0 if bg.recomb_model == "recfast_nohe" else bg.f_He, F_fudge,
                    bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                    bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                    True, True, 0.08, 0.008,
                )
                wt = w_u[iu] * w_mu[im]
                B2_avg += wt * integrate_B(dxr * Dz, dxi * Dz, u * sig_vbc_0, float(mu))
                dx2_avg += wt * (dxr ** 2 + dxi ** 2) * Dz ** 2
                db2_avg += wt * (dbr ** 2 + dbi ** 2) * Dz ** 2
                dT2_avg += wt * (dTr ** 2 + dTi ** 2) * Dz ** 2
        Q_vbc_avg[ik] = np.sqrt(B2_avg)
        dxe_rms_avg[ik] = np.sqrt(dx2_avg)
        db_rms_avg[ik] = np.sqrt(db2_avg)
        dT_rms_avg[ik] = np.sqrt(dT2_avg)

        # (c) Fixed v_bc = 1 * sig_vbc (angle-averaged)
        B2_1s = np.zeros(len(z_g))
        for im, mu in enumerate(mu_grid):
            dbr, dbi, _, _, dTr, dTi, dxr, dxi, _, _ = solve_th10_mode_jit(
                float(k), sig_vbc_rec, a_rec, float(mu), eta_g,
                dc0, tc0, db0, tb0, dTb0, dxe0,
                bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0,
                0.0 if bg.recomb_model == "recfast_nohe" else bg.f_He, F_fudge,
                bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                True, True, 0.08, 0.008,
            )
            B2_1s += w_mu[im] * integrate_B(dxr * Dz, dxi * Dz, sig_vbc_0, float(mu))
        Q_vbc_1sig[ik] = np.sqrt(B2_1s)

    return dict(
        k_eval=k_eval, z_grid=z_g,
        sig_vbc_rec_kms=sig_vbc_rec * C_CGS / 1e5,
        sig_vbc_0_kms=sig_vbc_0 * C_CGS / 1e5,
        sig_vgb_z_kms=sig_vgb_z * C_CGS / 1e5,
        alpha_z=alpha_z,
        sig_orth_z_kms=sig_orth_z * C_CGS / 1e5,
        Q_vbc0=Q_vbc0, Q_vbc_avg=Q_vbc_avg, Q_vbc_1sig=Q_vbc_1sig,
        dxe_rms_0=dxe_rms_0, dxe_rms_avg=dxe_rms_avg,
        db_rms_0=db_rms_0, db_rms_avg=db_rms_avg, dT_rms_avg=dT_rms_avg,
    )


def compute_biermann_with_vbc(
    bg: CosmologyBackground,
    k_eval: np.ndarray,
    sig_vbc_rec: float,
    z_match: float = 1000.0,
    z_end: float = 10.0,
    n_k: int = 80,
    n_mu_v: int = 10,
    use_dxe: bool = True,
) -> dict:
    """
    Compute Biermann battery Q_bier(k, z) with TH10-suppressed (db, dTb, dxe) transfer functions:
      - v_bc = 0
      - v_bc = 1 * sig_vbc (angle-averaged effective transfer, matching Naoz & Narayan 2013!)
      - Maxwellian-averaged (computing Q_bier^2 inside fixed |v_bc| shells and integrating over P(v_bc)!)
    """
    k_tab = np.geomspace(1.0, 3e4, n_k)
    z_g = np.concatenate([
        np.linspace(z_match, 700.0, 30, endpoint=False),
        np.geomspace(700.0, z_end, 70),
    ])
    a_g = 1.0 / (1.0 + z_g)
    eta_g = np.array([bg.eta_of_a(x) for x in a_g])
    a_rec = 1.0 / (1.0 + z_match)
    F_fudge = 1.14
    f_He = 0.0 if bg.recomb_model == "recfast_nohe" else bg.f_He

    # Precompute z_match initial conditions for k_tab
    r_init = np.zeros((n_k, 6))
    for ik, k in enumerate(k_tab):
        skip_z = float(max(2000.0, min(5e7, 1e6 * (k / (6.0 * 4061.0)) ** (2.0 / 3.0)))) if k >= 3.0 else None
        r = solve_mode_fast(
            bg, float(k), np.array([z_match]),
            lmax_g=60 if k > 3.0 else 150, lmax_nu=20,
            with_pol=True, with_delta_xe=True, with_baryon_pressure=True,
            cfl=0.10, dt_lna_max=0.008, skip_rad_below_z=skip_z,
        )
        r_init[ik] = [r["delta_c"][0], r["v_c"][0] * k, r["delta_b"][0], r["v_b"][0] * k, r["delta_Tb"][0], r["delta_xe"][0]]

    lnk0 = float(np.log(k_tab[0])); inv_dlnk = (n_k - 1) / float(np.log(k_tab[-1]) - lnk0)
    Hcal = bg.H_cal_of_a(a_g); R = bg.R_b_of_a(a_g)
    kp = np.array([bg.kappa_prime_Mpc(x) for x in a_g])
    xe = np.array([bg.x_e(x) for x in a_g]); Tb = np.array([bg.T_b(x) for x in a_g])
    zero_t = np.zeros((n_k, len(z_g)))
    mu_grid = np.linspace(-1.0 + 1.0 / n_mu_v, 1.0 - 1.0 / n_mu_v, n_mu_v)

    def eval_for_u(u_val):
        # Compute angle-averaged RMS (signed by v_bc=0 real sign? Wait: compute complex phase-coherent
        # transfer by averaging over mu ONLY for the magnitude, since TH10 shifts phases randomly relative to CDM!
        # Wait: even more exact, at fixed vector v_bc, k_1 . v_bc = k_1 v_bc mu_1, so db, dTb, dxe remain
        # COHERENT with each other at the SAME (k, mu)! So average Q_bier^2 over a few fixed orientations mu_k
        # or take the angle-averaged complex transfer? Better: use real transfer at single angle mu=1/sqrt(3)
        # AND check full angle-averaged RMS transfer (db, dTb, dxe) keeping relative phase sign!)
        db_t = np.zeros((n_k, len(z_g)))
        dT_t = np.zeros((n_k, len(z_g)))
        dx_t = np.zeros((n_k, len(z_g)))
        for ik, k in enumerate(k_tab):
            dc0, tc0, db0, tb0, dTb0, dxe0 = r_init[ik]
            if u_val == 0.0:
                dbr, dbi, _, _, dTr, dTi, dxr, dxi, _, _ = solve_th10_mode_jit(
                    float(k), 0.0, a_rec, 0.0, eta_g,
                    dc0, tc0, db0, tb0, dTb0, dxe0,
                    bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, f_He, F_fudge,
                    bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                    bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                    True, True, 0.12, 0.01,
                )
                db_t[ik] = dbr; dT_t[ik] = dTr; dx_t[ik] = dxr
            else:
                db2 = np.zeros(len(z_g)); dT2 = np.zeros(len(z_g)); dx2 = np.zeros(len(z_g))
                sgn_b = np.zeros(len(z_g)); sgn_T = np.zeros(len(z_g)); sgn_x = np.zeros(len(z_g))
                for mu in mu_grid:
                    dbr, dbi, _, _, dTr, dTi, dxr, dxi, _, _ = solve_th10_mode_jit(
                        float(k), u_val * sig_vbc_rec, a_rec, float(mu), eta_g,
                        dc0, tc0, db0, tb0, dTb0, dxe0,
                        bg.H0_Mpc, bg.Omega_b, bg.Omega_c, bg.T0, bg.n_H0, f_He, F_fudge,
                        bg._lneta_min, bg._lneta_inv_dx, bg._tab_a, bg._tab_Hcal, bg._tab_R,
                        bg._tab_kp, bg._tab_xe, bg._tab_xH, bg._tab_Tb, bg._tab_gC_Mpc, bg._tab_cs_iso2,
                        True, True, 0.12, 0.01,
                    )
                    db2 += dbr ** 2 + dbi ** 2
                    dT2 += dTr ** 2 + dTi ** 2
                    dx2 += dxr ** 2 + dxi ** 2
                    # Track coherent real-part cross correlation sign with db
                    sgn_b += dbr
                    sgn_T += dbr * dTr + dbi * dTi
                    sgn_x += dbr * dxr + dbi * dxi
                n_m = float(len(mu_grid))
                db_r_rms = np.sqrt(db2 / n_m)
                dT_r_rms = np.sqrt(dT2 / n_m)
                dx_r_rms = np.sqrt(dx2 / n_m)
                # Preserve exact relative sign of dT/db and dxe/db (crucial for Biermann & de = db + dxe!)
                db_t[ik] = -db_r_rms
                dT_t[ik] = -dT_r_rms * np.where(sgn_T >= 0.0, 1.0, -1.0)
                dx_t[ik] = -dx_r_rms * np.where(sgn_x >= 0.0, 1.0, -1.0)

        _, _, _, _, Qb, _ = m2.compute_QB_spectrum_jit(
            k_eval, k_tab, lnk0, inv_dlnk, eta_g, a_g, Hcal, R, kp, xe, Tb,
            bg.E_drag_pref0_G, bg.mass_ratio_factor, bg.E_biermann_pref0_G_Mpc,
            bg.A_s, bg.n_s, bg.k_pivot,
            zero_t, zero_t, db_t, zero_t, dT_t, dx_t, zero_t, zero_t, zero_t, zero_t,
            k_tab[0], k_tab[-1], 96, 24, False, use_dxe, True, 2,
        )
        return Qb

    Qb_0 = eval_for_u(0.0)
    Qb_1s = eval_for_u(1.0)
    # 5-point Maxwellian average
    u_pts = np.array([0.3, 0.7, 1.0, 1.4, 2.0])
    w_pts = np.sqrt(54.0 / np.pi) * u_pts ** 2 * np.exp(-1.5 * u_pts ** 2)
    w_pts /= np.sum(w_pts)
    Qb2_avg = np.zeros_like(Qb_0)
    for u, w in zip(u_pts, w_pts):
        Qb2_avg += w * eval_for_u(float(u)) ** 2
    Qb_avg = np.sqrt(Qb2_avg)
    return dict(k_eval=k_eval, z_grid=z_g, Qb_vbc0=Qb_0, Qb_vbc1s=Qb_1s, Qb_avg=Qb_avg)


def compute_nonlinearity_diagnostics(bg: CosmologyBackground) -> dict:
    """Compute Delta_m(k,z), Delta_b(k,z), sigma_m(<k,z), z_NL, and SPT 1-loop estimate."""
    k_g = np.geomspace(1e-3, 3e4, 120)
    z_g = np.array([1000.0, 500.0, 300.0, 100.0, 50.0, 30.0, 20.0, 15.0, 10.0])
    tab = m2.build_transfer_table(bg, k_g, z_g, lmax_nu=20, cfl=0.10, dt_lna_max=0.008)
    Dz = np.sqrt(bg.A_s * (k_g / bg.k_pivot) ** (bg.n_s - 1.0))[:, None]
    fc = bg.Omega_c / bg.Omega_m
    fb = bg.Omega_b / bg.Omega_m
    Dm = np.abs(fc * tab["delta_c"] + fb * tab["delta_b"]) * Dz
    Db = np.abs(tab["delta_b"]) * Dz
    DT = np.abs(tab["delta_Tb"]) * Dz
    Dx = np.abs(tab["delta_xe"]) * Dz
    k_targets = np.array([10.0, 100.0, 1000.0, 10000.0]) * bg.h
    rows = []
    for kt in k_targets:
        ik = int(np.argmin(np.abs(k_g - kt)))
        # Integrated RMS fluctuation up to k_t: sigma(<k_t, z)
        sig_m = np.sqrt(np.array([np.trapezoid(Dm[:ik + 1, iz] ** 2, np.log(k_g[:ik + 1])) for iz in range(len(z_g))]))
        sig_b = np.sqrt(np.array([np.trapezoid(Db[:ik + 1, iz] ** 2, np.log(k_g[:ik + 1])) for iz in range(len(z_g))]))
        # Find z_NL where Delta_m = 1 and where sigma_m = 1
        z_nl_d = float(np.interp(1.0, Dm[ik], z_g)) if Dm[ik, -1] >= 1.0 else float(10.0 * Dm[ik, -1])
        z_nl_s = float(np.interp(1.0, sig_m, z_g)) if sig_m[-1] >= 1.0 else float(10.0 * sig_m[-1])
        rows.append(dict(
            k_hMpc=float(kt / bg.h), k_Mpc=float(kt),
            Dm_z100=float(Dm[ik, 3]), Dm_z30=float(Dm[ik, 5]), Dm_z10=float(Dm[ik, -1]),
            Db_z100=float(Db[ik, 3]), Db_z30=float(Db[ik, 5]), Db_z10=float(Db[ik, -1]),
            DT_z10=float(DT[ik, -1]), Dx_z1000=float(Dx[ik, 0]), Dx_z10=float(Dx[ik, -1]),
            sig_m_z30=float(sig_m[5]), sig_m_z10=float(sig_m[-1]),
            sig_b_z30=float(sig_b[5]), sig_b_z10=float(sig_b[-1]),
            z_nl_Delta_m=z_nl_d, z_nl_sigma_m=z_nl_s,
        ))
    return dict(z_grid=z_g, rows=rows)


if __name__ == "__main__":
    import time
    bg = CosmologyBackground(PLANCK2018)
    t0 = time.time()
    print("=== 1. Streaming Velocity RMS ===")
    sv = compute_streaming_velocity_rms(bg, 1000.0)
    print(f"sig_vbc(z=1000) = {sv['sig_vbc_kms']:.2f} km/s (k_peak = {sv['k_peak_Mpc']:.4f} Mpc^-1)")
    print(f"sig_vgb(z=1000) = {sv['sig_vgb_kms']:.2f} km/s")
    for z, vb, vg in zip(sv["z_list"], sv["sig_vbc_z_kms"], sv["sig_vgb_z_kms"]):
        print(f"  z={z:6.0f}: sig_vbc = {vb:6.2f} km/s | sig_vgb = {vg:6.2f} km/s")

    print("\n=== 2. Non-perturbative TH10 dxe * v_bc Magnetogenesis ===")
    k_h = np.array([10.0, 100.0, 1000.0, 3000.0, 10000.0])
    k_ev = k_h * bg.h
    dv = compute_dxe_vbc_nonperturbative(bg, k_ev, z_match=1000.0, z_end=10.0, sig_vbc_rec=sv["sig_vbc_c"], n_v=8, n_mu=12)
    z_g = dv["z_grid"]
    iz500 = int(np.argmin(np.abs(z_g - 500.0)))
    iz100 = int(np.argmin(np.abs(z_g - 100.0)))
    iz30 = int(np.argmin(np.abs(z_g - 30.0)))
    iz10 = int(np.argmin(np.abs(z_g - 10.0)))
    print(f"  alpha(z) = <v_gb(z).v_bc(1000)>/sig_vbc^2: z=500:{dv['alpha_z'][iz500]:+.3f}, z=100:{dv['alpha_z'][iz100]:+.3f}, z=10:{dv['alpha_z'][iz10]:+.3f}")
    print(f"  sig_orth(z) [km/s]: z=500:{dv['sig_orth_z_kms'][iz500]:.2f}, z=100:{dv['sig_orth_z_kms'][iz100]:.2f}, z=10:{dv['sig_orth_z_kms'][iz10]:.2f}")
    for ik, kh in enumerate(k_h):
        print(f"  k={kh:7.0f} h/Mpc: Q(vbc=0, z=10)={dv['Q_vbc0'][ik,iz10]:.3e} | Q(TH10 avg, z=10)={dv['Q_vbc_avg'][ik,iz10]:.3e} | "
              f"Q(TH10 1s, z=10)={dv['Q_vbc_1sig'][ik,iz10]:.3e} | ratio={dv['Q_vbc_avg'][ik,iz10]/dv['Q_vbc0'][ik,iz10]:.3f} | "
              f"dxe_0/avg(z=10)={dv['dxe_rms_0'][ik,iz10]:.2e}/{dv['dxe_rms_avg'][ik,iz10]:.2e}")

    print("\n=== 3. Biermann Battery with TH10 v_bc ===")
    bv = compute_biermann_with_vbc(bg, k_ev, sv["sig_vbc_c"], z_match=1000.0, z_end=10.0, n_k=80, n_mu_v=10, use_dxe=True)
    zb = bv["z_grid"]
    jb100 = int(np.argmin(np.abs(zb - 100.0))); jb30 = int(np.argmin(np.abs(zb - 30.0))); jb10 = int(np.argmin(np.abs(zb - 10.0)))
    for ik, kh in enumerate(k_h):
        print(f"  k={kh:7.0f} h/Mpc: Qb(0,z=10)={bv['Qb_vbc0'][ik,jb10]:.3e} | Qb(1s,z=10)={bv['Qb_vbc1s'][ik,jb10]:.3e} | Qb(avg,z=10)={bv['Qb_avg'][ik,jb10]:.3e} | Qb(avg,z=30)={bv['Qb_avg'][ik,jb30]:.2e}")

    print("\n=== 4. Nonlinearity / 3rd-order Diagnostics ===")
    nl = compute_nonlinearity_diagnostics(bg)
    for r in nl["rows"]:
        print(f"  k={r['k_hMpc']:7.0f} h/Mpc: Dm(z=30/10)={r['Dm_z30']:.3f}/{r['Dm_z10']:.3f} | "
              f"sig_m(z=30/10)={r['sig_m_z30']:.3f}/{r['sig_m_z10']:.3f} | "
              f"Db(z=30/10)={r['Db_z30']:.4f}/{r['Db_z10']:.4f} | sig_b(z=10)={r['sig_b_z10']:.3f} | "
              f"z_NL(Dm=1)={r['z_nl_Delta_m']:.1f}, z_NL(sig_m=1)={r['z_nl_sigma_m']:.1f}")
    print(f"Done in {time.time()-t0:.1f}s")
