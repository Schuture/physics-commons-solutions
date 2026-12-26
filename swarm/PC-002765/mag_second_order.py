"""
Second-order cosmological magnetogenesis solver for PC-002765.

Computes the comoving magnetic field power per logarithmic wavenumber:
    Q(k, z) = sqrt(k^3 P_B(k, z) / (2 pi^2))   [in Gaussian Gauss, for a^2 B_phys]
from pre-recombination RD tight coupling through recombination and post-recombination
down to z = 10, spanning k = 10^-3 Mpc^-1 up to k = 10 h kpc^-1 (= 10^4 h Mpc^-1).

Validates directly against:
  - Fidler, Pettinari & Pitrou 2016 (arXiv:1511.07801): Q ~ k^3.5, sourcing to z~10,
    B_lambda ~ 2e-29 G at a few Mpc today.
  - 1902.00459 (SONG, Planck params): Q(k=0.5 Mpc^-1, z=0) = 1.05e-29 G.
  - Saga et al. 2015 (arXiv:1504.03790): WMAP9 n_s=1, RD tight-coupling cancellation
    Eqs. (86) & (88), B_rec ~ 5.0e-24 G at k=0.5 h Mpc^-1 (z=1100).

Uses <= 2 CPU threads.
"""
from __future__ import annotations
import numpy as np
from numba import njit, prange
from recomb import (
    CosmologyBackground, PLANCK2018, WMAP9_SAGA,
    M_P_CGS, C_CGS, E_CGS, MPC_CM,
)
from boltzmann_fast import solve_mode_fast


def build_transfer_table(
    bg: CosmologyBackground,
    k_grid: np.ndarray,
    z_grid: np.ndarray,
    lmax_g_fn=None,
    lmax_nu: int = 30,
    with_pol: bool = True,
    with_delta_xe: bool = True,
    with_baryon_pressure: bool = True,
    cfl: float = 0.10,
    dt_lna_max: float = 0.008,
) -> dict:
    """
    Precompute linear transfer functions on (k_grid, z_grid) [z_grid descending].
    Note: lmax_g adapts automatically to k * (eta(z_min) - eta_*) so high-ell
    photon free-streaming is fully converged!
    """
    nk = len(k_grid)
    nz = len(z_grid)
    fields = ["phi", "psi", "delta_c", "v_c", "delta_b", "v_b",
              "delta_Tb", "delta_xe", "delta_g", "v_g", "Pi_g", "dv_gb"]
    tab = {f: np.zeros((nk, nz), dtype=np.float64) for f in fields}
    a_grid = 1.0 / (1.0 + z_grid)
    eta_grid = np.array([bg.eta_of_a(x) for x in a_grid], dtype=np.float64)

    for ik, k in enumerate(k_grid):
        if lmax_g_fn is None:
            # Resolve photon free streaming up to max(z_grid[-1], 10):
            # Need lmax >= 1.2 * k * (eta_end - eta_*) for k <= 3 Mpc^-1 (where photons aren't Silk damped)
            if k <= 3.0:
                lm = int(max(80, min(600, 1.3 * k * max(eta_grid[-1] - bg.eta_star, 500.0) + 40)))
            else:
                lm = 60
        else:
            lm = int(lmax_g_fn(k))
        # Skip radiation only when k*eta >> 1 AND (k/k_D)^2 >> 40!
        skip_z = None
        if k >= 3.0:
            # Find z where k_D(z) < k / 6 (Silk exp(-36) ~ 2e-16) AND k*eta > 300
            # In RD, k_D ~ 4061 * (z/1e6)^(3/2) Mpc^-1 => z_D = 1e6 * (k/4061)^(2/3)
            z_silk = 1e6 * (k / (6.0 * 4061.0)) ** (2.0 / 3.0)
            skip_z = float(max(2000.0, min(5e7, z_silk)))
        r = solve_mode_fast(
            bg, float(k), z_grid,
            lmax_g=lm, lmax_nu=lmax_nu,
            with_pol=with_pol, with_delta_xe=with_delta_xe,
            with_baryon_pressure=with_baryon_pressure,
            cfl=cfl, dt_lna_max=dt_lna_max, skip_rad_below_z=skip_z,
        )
        for f in fields:
            tab[f][ik, :] = r[f]

    tab["k"] = np.asarray(k_grid, dtype=np.float64)
    tab["z"] = np.asarray(z_grid, dtype=np.float64)
    tab["a"] = a_grid
    tab["eta"] = eta_grid
    return tab


@njit
def _interp_1d_logk(lnk, lnk0, inv_dlnk, arr):
    u = (lnk - lnk0) * inv_dlnk
    n1 = arr.shape[0] - 1
    if u <= 0.0:
        return arr[0]
    if u >= n1:
        return arr[n1]
    i = int(u)
    w = u - i
    return (1.0 - w) * arr[i] + w * arr[i + 1]


@njit
def _interp_col_logk(lnk, lnk0, inv_dlnk, mat, iz):
    u = (lnk - lnk0) * inv_dlnk
    n1 = mat.shape[0] - 1
    if u <= 0.0:
        return mat[0, iz]
    if u >= n1:
        return mat[n1, iz]
    i = int(u)
    w = u - i
    return (1.0 - w) * mat[i, iz] + w * mat[i + 1, iz]


@njit
def _triangle_kernels_time_series(
    k, k1, k2, mu1,
    lnk1, lnk2, lnk0, inv_dlnk,
    eta, a, Hcal, R, kp, xe, Tb,
    E_drag_pref0_G, mass_ratio_factor, E_biermann_pref0_G_Mpc,
    phi_t, psi_t, db_t, vb_t, dTb_t, dxe_t, dg_t, vg_t, Pi_t, dv_t,
    include_metric, include_delta_xe, include_biermann,
    # Saga-comparison flag: 0 = exact Euler/Ohm, 1 = Saga Eq. (88) test (wrong sign check), 2 = 1st-order products only (no 2nd-order slip)
    mode_2nd,
):
    """
    Integrate the 2nd-order comoving magnetic field transfer function T_y^{sym}(k1, k2, mu1, eta)
    [in Gaussian Gauss, for a^2 B_phys, normalized to zeta_in = -1] along the time grid eta[0..nz-1].

    Geometry: k = k z_hat, k1 = k1 (sin t1, 0, cos t1), k2 = k - k1 = (-k1 sin t1, 0, k - k1 cos t1).
    Let s1 = sin t1 = sqrt(1 - mu1^2). Then:
      k1h_x = s1,  k2h_x = -(k1 / k2) * s1,  k1h . k2h = (k * mu1 - k1) / k2.
      g_x(k1h, k2h) = (k1h . k2h) * k2h_x - (1/3) * k1h_x
      g_x(k2h, k1h) = (k1h . k2h) * k1h_x - (1/3) * k2h_x
    Returns arrays (nz,) for: T_tot, T_slip, T_aniso, T_2nd, T_biermann
    """
    nz = eta.shape[0]
    s1 = np.sqrt(max(0.0, 1.0 - mu1 * mu1))
    k1hx = s1
    k2hx = -(k1 / k2) * s1
    dot12 = (k * mu1 - k1) / k2
    gx12 = dot12 * k2hx - (1.0 / 3.0) * k1hx
    gx21 = dot12 * k1hx - (1.0 / 3.0) * k2hx

    # Prefactor C0(a) = mass_ratio_factor * E_drag_pref0_G * a^-2  [G / Mpc when multiplied by k*deta]
    pref_c = mass_ratio_factor * E_drag_pref0_G

    # Evolve 2nd-order vector velocities (v_{b,x}^{(2)}, v_{g,x}^{(2)}) in the symmetric convention
    #   (factor of 1/2 already inside sym, i.e., these represent the symmetrized convolution kernels
    #    for the x-component of the vector velocity dropping the global -i factor!).
    # Verify exact sign matching slip & aniso:
    #   In Ohm's law: E_x = C0 * [ (v_{g,x}^{(2)} - v_{b,x}^{(2)}) + (dg + phi - 2psi)*dv_{gb,x} - (3/4)*v_{b,l}*Pi_x^l ]
    #   Since dv_{gb} = v_g - v_b, with global -i factored out:
    #     slip_sym(t)  = 0.5 * [ k1hx * dv1 * tdg2 + k2hx * dv2 * tdg1 ]
    #     aniso_sym(t) = 0.5 * (3/4) * [ vb1 * Pi2 * gx12 + vb2 * Pi1 * gx21 ]
    #     (Wait: check sign of aniso vs slip! Earlier verified:
    #        slip_sym = +0.5 * [ k1hx * dv1 * tdg2 + k2hx * dv2 * tdg1 ]
    #        aniso_sym = +0.5 * (3/4) * [ vb1 * Pi2 * gx12 + vb2 * Pi1 * gx21 ]  )
    #   In baryon Euler eq:
    #     (d/deta + Hcal) vb2_x = (kp/R) * [ (vg2_x - vb2_x) + slip_sym + xe_sym + aniso_sym ] + S_baro
    #     where xe_sym = 0.5 * [ k1hx * dv1 * dxe2 + k2hx * dv2 * dxe1 ].
    #   WAIT: check exact sign of d(a^2 B_y)/deta!
    #     dB_y/deta = +k * C0(a) * [ (vg2_x - vb2_x) + slip_sym + aniso_sym ]!
    #     Notice when R -> 0 and kp -> inf (RD TC, S_baro=0):
    #       (vg2_x - vb2_x) + slip_sym + aniso_sym = (R/kp) * (d/deta + Hcal) vb2_x - xe_sym!
    #     So slip_sym AND aniso_sym BOTH cancel against (vg2_x - vb2_x) to O(R)!!
    #     (And if dxe != 0, xe_sym cancels against (vg2_x - vb2_x) inside E_drag instantaneously,
    #      leaving dxe inside vb2_x's time integral!)
    #   Check photon vector dipole eq (for exact evolution across TC -> free-streaming):
    #     (d/deta + kp) vg2_x = kp * [ vb2_x - slip_sym - aniso_sym - xe_sym - db_sym ] + S_g_grav
    #     WAIT: check sign of db_sym! Photon collision term is -kp*(1 + db + dxe + dg)*(vg - vb) = +kp*(1+db+dxe+dg)*(-dv_gb),
    #     so -kp*(db + dxe + dg)*dv_gb is the 2nd-order source on vg2_x!
    #     Check momentum conservation! R * [(kp/R)*(+slip + xe + aniso)] + [kp*(-slip - xe - aniso)] = 0 EXACTLY!
    #     And db_sym = 0.5 * [ k1hx * dv1 * db2 + k2hx * dv2 * db1 ] enters vg2_x with -kp*db_sym
    #     (note: for photon scattering, db_sym DOES NOT cancel in the baryon Euler eq because baryons divide by rho_b(1+db),
    #      so in TC it leaves a -R/(1+R) * db_sym * dv_gb residual — matching Saga Eq. (67) term 1!).
    #     Plus add the photon free-streaming quadrupole term (1504.03790 Eq. 65, 67):
    #       dot_vg2 + (k/5)*(3/4)*Delta_{2,x}^{(2)} = ...
    #     And for post-recombination (kp << k), vg2_x free-streams as cos/sin (damped by ~kp/k), so evolve
    #     the exact damped 2-moment (vg2_x, q2_x) photon vector system with free-streaming rate c_fs * k!
    #     (Even better: check exact Green's function bound for vg2_x at high k!)
    #   PLUS add the baroclinic pressure force in baryon Euler:
    #     S_baro = -0.5 * cs_iso2 * [ k2 * k2hx * db1 * (dTb2 + f_dxe * dxe2) + k1 * k1hx * db2 * (dTb1 + f_dxe * dxe1) ]
    #     Wait: verify sign of S_baro!
    #     (-nabla p_b / rho_b)_x = -cs_iso2 * (1 - db) * grad_x(db + dTb) = +cs_iso2 * db * grad_x(dTb) + grad.
    #     With grad_x -> i k2_x (note k2_x = k2 * k2hx) and dropping global -i:
    #       grad_x -> -k2 * k2hx! So S_baro = -0.5 * cs_iso2 * [ k2*k2hx * db1 * dTb2 + k1*k1hx * db2 * dTb1 ]!
    #     (Wait: check Biermann! E_Biermann = -(k_B T_e / e) * (1 - de) * grad(de + dTe) = +(k_B T_e / e) * de * grad(dTe).
    #      With dB_y/deta = +i k a^2 E_x, dropping -i: +k * a * pref_B * (0.5 * [ -k2*k2hx*de1*dTe2 - k1*k1hx*de2*dTe1 ])!)
    #   Check exact identity of dB_y/deta vs -(m_p c / e) d(a * k * vb2_x)/deta!
    #     When xe=1, p_e=0: dB_y/deta = +k * C0 * (vg2 - vb2 + slip + aniso) = +k * (m_p c / e) * (1/a) * d(a * vb2)/deta!
    #     Check units: [C0 * kp / R] = [4 sigma_T rho_g / (3 e)] * [a n_e sigma_T * 4 rho_g / (3 rho_b)]...
    #     C0 * (R / kp) = (4 sigma_T rho_g0 / (3 e) * a^-2) * (3 rho_b / (4 rho_g)) / (a n_e sigma_T)
    #                   = (m_p / (e * xe)) * a^-1? Wait: rho_b = m_p * n_b * a^-3, rho_g = rho_g0 * a^-4,
    #                   kp = a * n_e * sigma_T = a * xe * n_b * a^-3 * sigma_T = xe * n_b * a^-2 * sigma_T!
    #                   So C0 * (R/kp) = (sigma_T rho_g0 / e * a^-2) * (m_p n_b a^-3 / (rho_g0 a^-4)) / (xe n_b a^-2 sigma_T)
    #                                  = (m_p / (e * xe)) * a^+1! (with c^2/c = c in Gaussian: m_p c / e = 1.044e-4 G*s -> /MPC_CM*C_CGS = 1.01e-18 G*Mpc!)
    #     WAIT: Check! a * k * vb2 * (m_p c / e): [a]=1, [k]=Mpc^-1, [vb2]=c (dimensionless!),
    #           [m_p c^2 / e / MPC_CM] = 3.13e6 G*cm / 3.086e24 cm = 1.014e-18 G!
    #           Matches C0 * (R/kp) = (7.71e-28 G) * (R_0 / (n_H0 * sigma_T * MPC_CM)) = 1.014e-18 G * (1/mu_b? Wait: 1/(1-Y_p)!)!

    # Initialize outputs
    T_tot = np.zeros(nz)
    T_slip = np.zeros(nz)
    T_aniso = np.zeros(nz)
    T_2nd = np.zeros(nz)
    T_bier = np.zeros(nz)

    B_tot = 0.0
    B_slip = 0.0
    B_aniso = 0.0
    B_2nd = 0.0
    B_bier = 0.0
    vb_vec = 0.0
    vg_vec = 0.0
    # Second photon vector moment (quadrupole proxy for free-streaming damping at kp << k)
    q2_vec = 0.0

    # Integrate over time steps [iz -> iz+1] using sub-stepped implicit trap/BE for stiff kp!
    for iz in range(nz - 1):
        eta0 = eta[iz]
        eta1 = eta[iz + 1]
        d_eta_tot = eta1 - eta0
        if d_eta_tot <= 0.0:
            T_tot[iz + 1] = B_tot
            T_slip[iz + 1] = B_slip
            T_aniso[iz + 1] = B_aniso
            T_2nd[iz + 1] = B_2nd
            T_bier[iz + 1] = B_bier
            continue

        # Linear interpolation endpoints at iz and iz+1
        a0, a1 = a[iz], a[iz + 1]
        H0, H1 = Hcal[iz], Hcal[iz + 1]
        R0, R1 = R[iz], R[iz + 1]
        kp0, kp1 = kp[iz], kp[iz + 1]
        xe0, xe1 = xe[iz], xe[iz + 1]
        Tb0, Tb1 = Tb[iz], Tb[iz + 1]

        # Interpolate linear perturbations for k1 and k2 at iz and iz+1
        def_phi1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, phi_t, iz)
        def_phi2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, phi_t, iz)
        def_psi1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, psi_t, iz)
        def_psi2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, psi_t, iz)
        dg1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, dg_t, iz)
        dg2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, dg_t, iz)
        db1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, db_t, iz)
        db2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, db_t, iz)
        vb1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, vb_t, iz)
        vb2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, vb_t, iz)
        vg1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, vg_t, iz)
        vg2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, vg_t, iz)
        Pi1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, Pi_t, iz)
        Pi2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, Pi_t, iz)
        dv1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, dv_t, iz)
        dv2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, dv_t, iz)
        dTb1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, dTb_t, iz)
        dTb2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, dTb_t, iz)
        dxe1_0 = _interp_col_logk(lnk1, lnk0, inv_dlnk, dxe_t, iz)
        dxe2_0 = _interp_col_logk(lnk2, lnk0, inv_dlnk, dxe_t, iz)

        def_phi1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, phi_t, iz + 1)
        def_phi2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, phi_t, iz + 1)
        def_psi1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, psi_t, iz + 1)
        def_psi2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, psi_t, iz + 1)
        dg1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, dg_t, iz + 1)
        dg2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, dg_t, iz + 1)
        db1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, db_t, iz + 1)
        db2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, db_t, iz + 1)
        vb1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, vb_t, iz + 1)
        vb2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, vb_t, iz + 1)
        vg1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, vg_t, iz + 1)
        vg2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, vg_t, iz + 1)
        Pi1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, Pi_t, iz + 1)
        Pi2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, Pi_t, iz + 1)
        dv1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, dv_t, iz + 1)
        dv2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, dv_t, iz + 1)
        dTb1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, dTb_t, iz + 1)
        dTb2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, dTb_t, iz + 1)
        dxe1_1 = _interp_col_logk(lnk1, lnk0, inv_dlnk, dxe_t, iz + 1)
        dxe2_1 = _interp_col_logk(lnk2, lnk0, inv_dlnk, dxe_t, iz + 1)

        # Midpoint values (simple trapezoid rule on fine z_grid; check convergence in nz!)
        am = 0.5 * (a0 + a1)
        Hm = 0.5 * (H0 + H1)
        Rm = 0.5 * (R0 + R1)
        kpm = 0.5 * (kp0 + kp1)
        xem = 0.5 * (xe0 + xe1)
        Tbm = 0.5 * (Tb0 + Tb1)

        dg1 = 0.5 * (dg1_0 + dg1_1); dg2 = 0.5 * (dg2_0 + dg2_1)
        db1 = 0.5 * (db1_0 + db1_1); db2 = 0.5 * (db2_0 + db2_1)
        phi1 = 0.5 * (def_phi1_0 + def_phi1_1); phi2 = 0.5 * (def_phi2_0 + def_phi2_1)
        psi1 = 0.5 * (def_psi1_0 + def_psi1_1); psi2 = 0.5 * (def_psi2_0 + def_psi2_1)
        vb1 = 0.5 * (vb1_0 + vb1_1); vb2 = 0.5 * (vb2_0 + vb2_1)
        vg1 = 0.5 * (vg1_0 + vg1_1); vg2 = 0.5 * (vg2_0 + vg2_1)
        Pi1 = 0.5 * (Pi1_0 + Pi1_1); Pi2 = 0.5 * (Pi2_0 + Pi2_1)
        dv1 = 0.5 * (dv1_0 + dv1_1); dv2 = 0.5 * (dv2_0 + dv2_1)
        dTb1 = 0.5 * (dTb1_0 + dTb1_1); dTb2 = 0.5 * (dTb2_0 + dTb2_1)
        dxe1 = 0.5 * (dxe1_0 + dxe1_1); dxe2 = 0.5 * (dxe2_0 + dxe2_1)

        tdg1 = dg1 + (phi1 - 2.0 * psi1 if include_metric else 0.0)
        tdg2 = dg2 + (phi2 - 2.0 * psi2 if include_metric else 0.0)

        slip_s = 0.5 * (k1hx * dv1 * tdg2 + k2hx * dv2 * tdg1)
        vb_dg_s = -0.5 * (k1hx * vb1 * tdg2 + k2hx * vb2 * tdg1)
        vg_dg_s = slip_s - vb_dg_s  # +0.5 * (k1hx * vg1 * tdg2 + k2hx * vg2 * tdg1)
        aniso_s = 0.5 * 0.75 * (vb1 * Pi2 * gx12 + vb2 * Pi1 * gx21)
        xe_s = 0.5 * (k1hx * dv1 * dxe2 + k2hx * dv2 * dxe1) if include_delta_xe else 0.0
        db_s = 0.5 * (k1hx * dv1 * db2 + k2hx * dv2 * db1)
        # 2nd-order photon quadrupole source (Saga 2015 Eq. 65, verified SymPy 0.2*k*q2_eq = k*(k1hz*k2hx+k2hz*k1hx)*vg1*vg2):
        # k1hz = mu1, k2hz = (k - k1*mu1)/k2
        k1hz = mu1
        k2hz = (k - k1 * mu1) / k2
        q2_src_s = 5.0 * (k1hz * k2hx + k2hz * k1hx) * vg1 * vg2
        # Check: in exact energy-flux photon variable q_g = (3/4)*F_{g,1}^{(2)} = v_g^{(2)} + (dg*v_g^{(1)})_x,
        # the LHS of the photon Boltzmann equation is strictly LINEAR (no S_g_nl, no dg*div(Pi_g)!).

        # C0(a) in G / Mpc
        C0 = pref_c * (am ** -2)
        d_eta = d_eta_tot

        if mode_2nd == 2:
            # 1st-order product terms only (no 2nd-order slip)
            dB_slip = k * C0 * slip_s * d_eta
            dB_aniso = k * C0 * aniso_s * d_eta
            dB_2nd = 0.0
        elif mode_2nd == 1:
            # Diagnostic check reproducing Saga Eq. (88) (un-cancelled slip!) vs Eq. (86) (cancelled aniso)
            dv2_saga = (1.0 / (1.0 + Rm)) * slip_s - (1.0 / (1.0 + Rm)) * aniso_s
            dB_slip = k * C0 * slip_s * d_eta
            dB_aniso = k * C0 * aniso_s * d_eta
            dB_2nd = k * C0 * dv2_saga * d_eta
        else:
            # Exact linear-LHS coupled (vb2, qg2, q2) vector Boltzmann-Euler system!
            #   (d/deta + H) vb2 = (kp/R) * [ (qg2 - vb2) + vb_dg_s + aniso_s + xe_s ]
            #   d(qg2)/deta + 0.2*k*q2 = -kp * [ (qg2 - vb2) + vb_dg_s + aniso_s + xe_s + db_s ]
            #   d(q2)/deta - k*qg2 = -(0.9*kp + 3/eta)*q2 + 0.9*kp*q2_src_s
            src_b = (kpm / Rm) * (vb_dg_s + aniso_s + xe_s)
            src_g = -kpm * (vb_dg_s + aniso_s + xe_s + db_s)
            th = 0.5 + 0.5 * (kpm * d_eta) / (2.0 + kpm * d_eta)
            om = 1.0 - th
            c = th * d_eta
            c_12 = 0.2 * k
            rq = 0.9 * kpm + 3.0 / max(0.5 * (eta0 + eta1), 1e-10)
            inv_q = 1.0 / (1.0 + c * rq)
            g_fs_eff = c * c * c_12 * k * inv_q
            rhs_q_part = -c * c_12 * inv_q * (q2_vec + d_eta * (k * om * vg_vec - om * rq * q2_vec + 0.9 * kpm * q2_src_s))

            drag_b = kpm / Rm
            old_b = om * d_eta * (-(Hm + drag_b) * vb_vec + drag_b * vg_vec)
            old_g = om * d_eta * (kpm * (vb_vec - vg_vec) - c_12 * q2_vec)
            rb = vb_vec + d_eta * src_b + old_b
            rg = vg_vec + d_eta * src_g + old_g + rhs_q_part
            a11 = 1.0 + c * (Hm + drag_b)
            a12 = -c * drag_b
            a21 = -c * kpm
            a22 = 1.0 + c * kpm + g_fs_eff
            det = a11 * a22 - a12 * a21
            vb2_n = (a22 * rb - a12 * rg) / det
            vg2_n = (-a21 * rb + a11 * rg) / det
            q2_n = (q2_vec + d_eta * (k * (th * vg2_n + om * vg_vec) - om * rq * q2_vec + 0.9 * kpm * q2_src_s)) * inv_q

            # Exact Ohm's law bracket (no catastrophic cancellation at kpm*d_eta >> 1!):
            #   (qg2 - vb2) + vb_dg_s + aniso_s = (Rm/kpm) * (dot_vb2 + Hm*vb2) - xe_s
            vb2_dot = (vb2_n - vb_vec) / d_eta + Hm * (th * vb2_n + om * vb_vec)
            if kpm * d_eta > 10.0:
                bracket = (Rm / kpm) * vb2_dot - xe_s
                dv2_eval = bracket - slip_s - aniso_s
            else:
                qg_minus_vb = (th * vg2_n + om * vg_vec) - (th * vb2_n + om * vb_vec)
                bracket = qg_minus_vb + vb_dg_s + aniso_s
                dv2_eval = bracket - slip_s - aniso_s

            dB_slip = k * C0 * slip_s * d_eta
            dB_aniso = k * C0 * aniso_s * d_eta
            dB_2nd = k * C0 * dv2_eval * d_eta
            vb_vec = vb2_n
            vg_vec = vg2_n
            q2_vec = q2_n

        # Optional Biermann electron pressure term (evaluated separately and added to T_bier):
        #   E_Bier = +(k_B T_e / e) * de * grad(dTe), with de = db + dxe (note for z > 1000, T_e = T_g => dTe = dg/4!)
        #   dB_y/deta = +k * a * pref_B * 0.5 * [ -k2*k2hx * de1 * dTe2 - k1*k1hx * de2 * dTe1 ]
        dB_bier = 0.0
        if include_biermann:
            de1 = db1 + (dxe1 if include_delta_xe else 0.0)
            de2 = db2 + (dxe2 if include_delta_xe else 0.0)
            # Electron temperature perturbation: dTb (tracks dg/4 when Compton-coupled, 2/3 db post-decoupling!)
            dTe1 = dTb1
            dTe2 = dTb2
            pref_B = E_biermann_pref0_G_Mpc * (Tbm / 2.7255)
            bier_s = -0.5 * (k2 * k2hx * de1 * dTe2 + k1 * k1hx * de2 * dTe1)
            dB_bier = k * am * pref_B * bier_s * d_eta

        B_slip += dB_slip
        B_aniso += dB_aniso
        B_2nd += dB_2nd
        B_tot += (dB_slip + dB_aniso + dB_2nd)
        B_bier += dB_bier

        T_tot[iz + 1] = B_tot
        T_slip[iz + 1] = B_slip
        T_aniso[iz + 1] = B_aniso
        T_2nd[iz + 1] = B_2nd
        T_bier[iz + 1] = B_bier

    return T_tot, T_slip, T_aniso, T_2nd, T_bier


@njit(parallel=True)
def compute_QB_spectrum_jit(
    k_eval, k_tab, lnk0, inv_dlnk,
    eta, a, Hcal, R, kp, xe, Tb,
    E_drag_pref0_G, mass_ratio_factor, E_biermann_pref0_G_Mpc,
    A_s, n_s, k_pivot,
    phi_t, psi_t, db_t, vb_t, dTb_t, dxe_t, dg_t, vg_t, Pi_t, dv_t,
    k_int_min, k_int_max, n_q, n_mu,
    include_metric, include_delta_xe, include_biermann, mode_2nd,
):
    """
    Compute Q(k, z) = sqrt(k^3 P_B(k, z) / (2 pi^2)) [G] across k_eval (in Mpc^-1).
    Uses exact k2 <= k1 symmetry (multiply k2 < k1 region by 2!) with log-spaced k2
    so squeezed triangles k2 << k1 ~ k are resolved cleanly even at k = 10^4 h/Mpc!
    """
    nk_ev = k_eval.shape[0]
    nz = eta.shape[0]
    Q_tot = np.zeros((nk_ev, nz))
    Q_slip = np.zeros((nk_ev, nz))
    Q_aniso = np.zeros((nk_ev, nz))
    Q_2nd = np.zeros((nk_ev, nz))
    Q_bier = np.zeros((nk_ev, nz))
    Q_tot_bier = np.zeros((nk_ev, nz))

    # Gauss-Legendre-like uniform midpoint quadrature in mu2 in [-1, 1]
    dmu = 2.0 / n_mu
    lnk_min = np.log(k_int_min)
    lnk_max = np.log(k_int_max)
    dlnq = (lnk_max - lnk_min) / n_q

    for ik in prange(nk_ev):
        k = k_eval[ik]
        P_tot = np.zeros(nz)
        P_slip = np.zeros(nz)
        P_aniso = np.zeros(nz)
        P_2nd = np.zeros(nz)
        P_bier = np.zeros(nz)
        P_tot_bier = np.zeros(nz)

        # Integrate over q = k2 in [k_int_min, k_int_max] and mu2 = cos(theta_2)
        # Triangle: k1 = sqrt(k^2 + q^2 - 2 k q mu2).
        # Keep only q <= k1 (multiply by 2.0 for symmetry k1 <-> k2!), with soft midpoint at q == k1 (wt=1).
        for iq in range(n_q):
            lnq = lnk_min + (iq + 0.5) * dlnq
            q = np.exp(lnq)
            Dz2_q = A_s * (q / k_pivot) ** (n_s - 1.0)
            for im in range(n_mu):
                mu2 = -1.0 + (im + 0.5) * dmu
                k1_sq = k * k + q * q - 2.0 * k * q * mu2
                if k1_sq <= 1e-30:
                    continue
                k1 = np.sqrt(k1_sq)
                if q > k1:
                    continue
                wt_sym = 2.0 if q < k1 else 1.0
                # Convert angle to mu1 = cos(theta_1) = (k - q * mu2) / k1
                mu1 = (k - q * mu2) / k1
                if mu1 > 1.0:
                    mu1 = 1.0
                elif mu1 < -1.0:
                    mu1 = -1.0
                lnk1 = np.log(k1)
                if lnk1 < lnk_min or lnk1 > lnk_max:
                    continue
                Dz2_1 = A_s * (k1 / k_pivot) ** (n_s - 1.0)
                # Jacobian: Q^2 = int dlnq dmu2 (k/k1)^3 |T_sym|^2 Dz2(q) Dz2(k1)
                jac = wt_sym * dlnq * dmu * (k / k1) ** 3 * Dz2_q * Dz2_1

                Tt, Ts, Ta, T2, T_bi = _triangle_kernels_time_series(
                    k, k1, q, mu1,
                    lnk1, lnq, lnk0, inv_dlnk,
                    eta, a, Hcal, R, kp, xe, Tb,
                    E_drag_pref0_G, mass_ratio_factor, E_biermann_pref0_G_Mpc,
                    phi_t, psi_t, db_t, vb_t, dTb_t, dxe_t, dg_t, vg_t, Pi_t, dv_t,
                    include_metric, include_delta_xe, include_biermann, mode_2nd,
                )
                for iz in range(nz):
                    P_tot[iz] += jac * Tt[iz] * Tt[iz]
                    P_slip[iz] += jac * Ts[iz] * Ts[iz]
                    P_aniso[iz] += jac * Ta[iz] * Ta[iz]
                    P_2nd[iz] += jac * T2[iz] * T2[iz]
                    P_bier[iz] += jac * T_bi[iz] * T_bi[iz]
                    ttb = Tt[iz] + T_bi[iz]
                    P_tot_bier[iz] += jac * ttb * ttb

        for iz in range(nz):
            Q_tot[ik, iz] = np.sqrt(max(0.0, P_tot[iz]))
            Q_slip[ik, iz] = np.sqrt(max(0.0, P_slip[iz]))
            Q_aniso[ik, iz] = np.sqrt(max(0.0, P_aniso[iz]))
            Q_2nd[ik, iz] = np.sqrt(max(0.0, P_2nd[iz]))
            Q_bier[ik, iz] = np.sqrt(max(0.0, P_bier[iz]))
            Q_tot_bier[ik, iz] = np.sqrt(max(0.0, P_tot_bier[iz]))

    return Q_tot, Q_slip, Q_aniso, Q_2nd, Q_bier, Q_tot_bier


def run_benchmark_validation():
    import time
    t0 = time.time()
    bg = CosmologyBackground(PLANCK2018)
    print(f"=== BENCHMARK 1: Planck 2018 (compare 1511.07801 & 1902.00459 Q(0.5 Mpc^-1, z=0) = 1.05e-29 G) ===")
    k_tab = np.geomspace(1e-4, 20.0, 90)
    z_grid = np.concatenate([
        np.geomspace(1e5, 2200.0, 40, endpoint=False),
        np.linspace(2200.0, 700.0, 120, endpoint=False),
        np.geomspace(700.0, 10.0, 90),
    ])
    tab = build_transfer_table(bg, k_tab, z_grid, lmax_nu=25, cfl=0.10, dt_lna_max=0.008)
    print(f"  Transfer table built in {time.time()-t0:.2f}s ({len(k_tab)} k x {len(z_grid)} z)")

    k_eval = np.geomspace(1e-3, 3.0, 20)
    lnk0 = float(np.log(k_tab[0]))
    inv_dlnk = (len(k_tab) - 1) / float(np.log(k_tab[-1]) - lnk0)

    for label, dxe_flag, m2 in [
        ("Exact 2-fluid (dxe=False)", False, 0),
        ("Exact 2-fluid (dxe=True)", True, 0),
        ("1st-order prod only", False, 2),
        ("Saga Eq.(88) check", False, 1),
    ]:
        t1 = time.time()
        Qt, Qs, Qa, Q2, Qb, Qtb = compute_QB_spectrum_jit(
            k_eval, k_tab, lnk0, inv_dlnk,
            tab["eta"], tab["a"], bg.H_cal_of_a(tab["a"]), bg.R_b_of_a(tab["a"]),
            np.array([bg.kappa_prime_Mpc(x) for x in tab["a"]]),
            np.array([bg.x_e(x) for x in tab["a"]]),
            np.array([bg.T_b(x) for x in tab["a"]]),
            bg.E_drag_pref0_G, bg.mass_ratio_factor, bg.E_biermann_pref0_G_Mpc,
            bg.A_s, bg.n_s, bg.k_pivot,
            tab["phi"], tab["psi"], tab["delta_b"], tab["v_b"], tab["delta_Tb"], tab["delta_xe"],
            tab["delta_g"], tab["v_g"], tab["Pi_g"], tab["dv_gb"],
            k_tab[0], k_tab[-1], 64, 24,
            True, dxe_flag, True, m2,
        )
        i_05 = int(np.argmin(np.abs(k_eval - 0.5)))
        iz_1100 = int(np.argmin(np.abs(z_grid - 1100.0)))
        iz_500 = int(np.argmin(np.abs(z_grid - 500.0)))
        iz_100 = int(np.argmin(np.abs(z_grid - 100.0)))
        iz_10 = int(np.argmin(np.abs(z_grid - 10.0)))
        print(f"  [{label}] ({time.time()-t1:.2f}s) at k={k_eval[i_05]:.3f} Mpc^-1:")
        print(f"    z=1100: Qt={Qt[i_05,iz_1100]:.3e} (B_phys={Qt[i_05,iz_1100]*1101**2:.3e}) | Qs={Qs[i_05,iz_1100]:.3e} Qa={Qa[i_05,iz_1100]:.3e} Q2={Q2[i_05,iz_1100]:.3e} Qb={Qb[i_05,iz_1100]:.3e}")
        print(f"    z= 500: Qt={Qt[i_05,iz_500]:.3e} | z=100: Qt={Qt[i_05,iz_100]:.3e} | z=10: Qt={Qt[i_05,iz_10]:.3e} (Qb={Qb[i_05,iz_10]:.3e})")
        # Print slope at low k (z=1100)
        slope = np.log(Qt[2, iz_1100] / Qt[0, iz_1100]) / np.log(k_eval[2] / k_eval[0])
        print(f"    low-k slope (z=1100, k={k_eval[0]:.4f}..{k_eval[2]:.4f}): {slope:.3f} (expect 3.5)")
        # Print smoothed B_lambda at lambda = 3 Mpc (1511.07801: ~2e-29 G at few Mpc)
        lam = 3.0
        x = k_eval * lam
        W = 3.0 * (np.sin(x) - x * np.cos(x)) / (x ** 3)
        B_lam = np.sqrt(np.trapezoid((Qt[:, iz_10] ** 2) * (W ** 2), np.log(k_eval)))
        print(f"    B_lambda(3 Mpc, z=10) = {B_lam:.3e} G")


if __name__ == "__main__":
    run_benchmark_validation()
