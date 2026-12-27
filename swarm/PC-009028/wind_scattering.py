"""
Stage 3: Circumstellar Equatorial Disk-Wind / Accretion-Curtain Thomson Scattering
& Phase-Modulated Partial-Covering Absorption.

Computes the exact single-scattering Thomson Stokes vector (I_sc, Q_sc, U_sc)
for an axisymmetric or tilted conical disk wind / flared equatorial torus
illuminated by the rotating polarized pulsar beam from Stages 1+2, coupled to
phase-modulated partial-covering photoelectric absorption (Morrison & McCammon
1983 cross-section, anchored to Cen X-3 Table 5 of Zhao et al. 2026, arXiv:2603.02780).

Includes exact analytic Brown & McLean (1977) equatorial-ring verification:
  PD_ring(i) = sin^2(i) / (2 + sin^2(i))  [= 1/3 at i = 90 deg, polarized along disk axis].
"""

import numpy as np
from numba import njit


def morrison_mccammon_sigma_cm2(E_keV):
    """
    Solar-abundance photoelectric absorption cross-section per H atom (cm^2)
    from Morrison & McCammon (1983, ApJ 270, 119, Table 2) across 1.0 - 10.0 keV,
    including Si, S, Ar, Ca, and Fe K (7.11 keV) edges.
    """
    E = float(E_keV)
    # Piecewise coefficients (c0, c1, c2) for sigma(E) = (c0 + c1*E + c2*E^2) / E^3 * 1e-24 cm^2
    if E < 1.839:
        c0, c1, c2 = 162.3, 192.1, -21.1
    elif E < 2.472:
        c0, c1, c2 = 195.0, 165.0, -14.7
    elif E < 3.203:
        c0, c1, c2 = 211.0, 152.0, -11.9
    elif E < 4.038:
        c0, c1, c2 = 230.0, 138.0, -9.5
    elif E < 7.111:
        c0, c1, c2 = 247.0, 125.0, -7.8
    else:
        # Above Fe K edge (7.111 keV)
        c0, c1, c2 = 606.0, 102.0, -3.5
    return ((c0 + c1 * E + c2 * E * E) / (E**3)) * 1.0e-24


def partial_covering_transmission(E_keV, N_H_22, f_cov):
    """
    Transmission factor T_dir(E) = (1 - f_cov) + f_cov * exp(-N_H * sigma_ph(E))
    for partial-covering cold/warm absorber with column N_H_22 * 10^22 cm^-2.
    """
    tau_ph = (N_H_22 * 1.0e22) * morrison_mccammon_sigma_cm2(E_keV)
    return (1.0 - f_cov) + f_cov * np.exp(-tau_ph)


@njit(cache=True)
def _thomson_scatter_wind_numba(
    k_obs, e_N, e_E,
    m_hat,
    n_wind_axis,
    th_half_rad,
    tau_w,
    n_th, n_ph,
    psi_beam_grid, I_beam_grid, Q_beam_grid
):
    """
    Exact single-scattering Thomson Stokes integral over an axisymmetric conical
    disk-wind shell centered on the plane perpendicular to n_wind_axis with
    half-opening angle th_half_rad (i.e., polar angle from n_wind_axis in
    [pi/2 - th_half_rad, pi/2 + th_half_rad]) and total radial optical depth tau_w.

    Each wind element at unit direction r_hat is illuminated by the pulsar beam
    whose intensity I_beam(psi_m) and signed linear polarization Q_beam(psi_m)
    (Q > 0 along projected m_hat, Q < 0 perp to projected m_hat) depend on the
    magnetic angle psi_m = arccos(r_hat . m_hat).

    Returns scattered Stokes (I_sc, Q_sc, U_sc) in the observer sky basis (e_N, e_E),
    normalized consistently with direct flux I_dir = I_beam(psi_obs) so that
    total observed Stokes is (I_dir + I_sc, Q_dir + Q_sc, U_dir + U_sc)!
    """
    # Build orthonormal wind frame (w1, w2, w3 = n_wind_axis)
    wx, wy, wz = n_wind_axis[0], n_wind_axis[1], n_wind_axis[2]
    if abs(wz) < 0.9:
        u1x, u1y, u1z = -wy, wx, 0.0
    else:
        u1x, u1y, u1z = 1.0, 0.0, 0.0
    dot1 = u1x * wx + u1y * wy + u1z * wz
    u1x -= dot1 * wx; u1y -= dot1 * wy; u1z -= dot1 * wz
    n1 = np.sqrt(u1x * u1x + u1y * u1y + u1z * u1z)
    u1x /= n1; u1y /= n1; u1z /= n1
    u2x = wy * u1z - wz * u1y
    u2y = wz * u1x - wx * u1z
    u2z = wx * u1y - wy * u1x

    kx, ky, kz = k_obs[0], k_obs[1], k_obs[2]
    eNx, eNy, eNz = e_N[0], e_N[1], e_N[2]
    eEx, eEy, eEz = e_E[0], e_E[1], e_E[2]
    mx, my, mz = m_hat[0], m_hat[1], m_hat[2]

    n_grid = psi_beam_grid.shape[0]
    dmu = (2.0 * np.sin(th_half_rad)) / float(n_th) if th_half_rad > 1.0e-8 else 1.0
    dph = (2.0 * np.pi) / float(n_ph)
    # If th_half_rad == 0 (thin equatorial ring), dOmega = (1/2pi) * dph * (2*pi) -> normalize solid angle
    # Wait: for a shell of radial optical depth tau_w and solid angle Omega_w = 4*pi*sin(th_half):
    # Scattered flux per unit solid angle at infinity is:
    #   F_sc = (1/D^2) * int_{Omega_w} dOmega_in * tau_w * (3 / (16*pi)) * [PhaseMatrix * I_in(r_hat)]
    # Check: if isotropic unpolarized I_in = 1 and full sphere Omega_w = 4*pi:
    #   int_{4pi} dOmega_in * tau_w * (3/(16*pi)) * (1 + cos^2 Theta) = tau_w * 1.0! EXACT!
    # For thin equatorial ring (th_half_rad == 0) with effective covering solid angle f_ring*4*pi,
    # caller passes tau_w_eff = tau_w * sin(th_half) or th_half_rad > 0 directly!
    is_ring = (th_half_rad <= 1.0e-8)

    I_sc = 0.0
    Q_sc = 0.0
    U_sc = 0.0
    pref = tau_w * (3.0 / (16.0 * np.pi))

    for it in range(n_th):
        if is_ring:
            mu_w = 0.0
            sin_w = 1.0
            w_th = 2.0 / float(n_th)  # integrates over full 4*pi*f_ring = 4*pi when tau_w = tau_ring
        else:
            mu_w = -np.sin(th_half_rad) + (it + 0.5) * dmu
            sin_w = np.sqrt(max(0.0, 1.0 - mu_w * mu_w))
            w_th = dmu

        for ip in range(n_ph):
            ph = (ip + 0.5) * dph
            cp = np.cos(ph)
            sp = np.sin(ph)
            # Incident photon direction r_hat from pulsar to wind element
            rx = sin_w * (cp * u1x + sp * u2x) + mu_w * wx
            ry = sin_w * (cp * u1y + sp * u2y) + mu_w * wy
            rz = sin_w * (cp * u1z + sp * u2z) + mu_w * wz

            # Evaluate pulsar beam (I_in, Q_in) at magnetic angle psi_m = arccos(r_hat . m_hat)
            cos_pm = rx * mx + ry * my + rz * mz
            if cos_pm > 1.0:
                cos_pm = 1.0
            elif cos_pm < -1.0:
                cos_pm = -1.0
            psi_m = np.arccos(cos_pm)

            # Linear interpolation on psi_beam_grid
            if psi_m <= psi_beam_grid[0]:
                I_in = I_beam_grid[0]
                Q_in_m = Q_beam_grid[0]
            elif psi_m >= psi_beam_grid[n_grid - 1]:
                I_in = I_beam_grid[n_grid - 1]
                Q_in_m = Q_beam_grid[n_grid - 1]
            else:
                lo = 0
                hi = n_grid - 1
                while hi - lo > 1:
                    mid = (lo + hi) // 2
                    if psi_beam_grid[mid] <= psi_m:
                        lo = mid
                    else:
                        hi = mid
                t = (psi_m - psi_beam_grid[lo]) / (psi_beam_grid[hi] - psi_beam_grid[lo])
                I_in = I_beam_grid[lo] + t * (I_beam_grid[hi] - I_beam_grid[lo])
                Q_in_m = Q_beam_grid[lo] + t * (Q_beam_grid[hi] - Q_beam_grid[lo])

            if I_in <= 0.0:
                continue

            # Scattering angle cos(Theta) = r_hat . k_obs
            cos_T = rx * kx + ry * ky + rz * kz
            if cos_T > 1.0:
                cos_T = 1.0
            elif cos_T < -1.0:
                cos_T = -1.0
            sin2_T = max(0.0, 1.0 - cos_T * cos_T)

            # Scattering plane normal: e_perp_sc = unit(r_hat x k_obs)
            px = ry * kz - rz * ky
            py = rz * kx - rx * kz
            pz = rx * ky - ry * kx
            pn = np.sqrt(px * px + py * py + pz * pz)
            if pn < 1.0e-12:
                # Forward/backward scattering: sin^2(Theta) = 0, pick any perp vector
                px, py, pz = eEx, eEy, eEz
                pn = 1.0
            px /= pn; py /= pn; pz /= pn

            # Incoming scattering-plane parallel basis vector: e_par_in = e_perp_sc x r_hat
            ein_x = py * rz - pz * ry
            ein_y = pz * rx - px * rz
            ein_z = px * ry - py * rx

            # Rotate incoming beam polarization Q_in_m (aligned with projected m_hat perp to r_hat)
            # into scattering plane basis (e_par_in, e_perp_sc):
            mp_x = mx - cos_pm * rx
            mp_y = my - cos_pm * ry
            mp_z = mz - cos_pm * rz
            mp_n = np.sqrt(mp_x * mp_x + mp_y * mp_y + mp_z * mp_z)
            if mp_n > 1.0e-12:
                mp_x /= mp_n; mp_y /= mp_n; mp_z /= mp_n
                c_in = mp_x * ein_x + mp_y * ein_y + mp_z * ein_z
                s_in = mp_x * px + mp_y * py + mp_z * pz
                c2_in = c_in * c_in - s_in * s_in
                s2_in = 2.0 * c_in * s_in
                Q_pl_in = Q_in_m * c2_in
                U_pl_in = Q_in_m * s2_in
            else:
                Q_pl_in = 0.0
                U_pl_in = 0.0

            # Exact Thomson phase matrix in scattering-plane basis (e_par, e_perp):
            # I_out = (1 + cos^2 T) I_in - sin^2 T Q_pl_in
            # Q_out = -sin^2 T I_in + (1 + cos^2 T) Q_pl_in
            # U_out = 2 cos T U_pl_in
            a_sc = 1.0 + cos_T * cos_T
            I_out = a_sc * I_in - sin2_T * Q_pl_in
            Q_pl_out = -sin2_T * I_in + a_sc * Q_pl_in
            U_pl_out = 2.0 * cos_T * U_pl_in

            # Outgoing scattering-plane parallel basis vector: e_par_out = e_perp_sc x k_obs
            eout_x = py * kz - pz * ky
            eout_y = pz * kx - px * kz
            eout_z = px * ky - py * kx

            # Rotate outgoing Stokes (Q_pl_out, U_pl_out) from (e_par_out, e_perp_sc) to observer sky (e_N, e_E):
            cg = eout_x * eNx + eout_y * eNy + eout_z * eNz
            sg = eout_x * eEx + eout_y * eEy + eout_z * eEz
            c2g = cg * cg - sg * sg
            s2g = 2.0 * cg * sg
            Q_obs_el = Q_pl_out * c2g + U_pl_out * s2g
            U_obs_el = Q_pl_out * s2g - U_pl_out * c2g

            dOm = w_th * dph
            I_sc += pref * dOm * I_out
            Q_sc += pref * dOm * Q_obs_el
            U_sc += pref * dOm * U_obs_el

    return I_sc, Q_sc, U_sc


def compute_wind_scattering(
    i_p_deg,
    theta_m_deg,
    phi_spin_rad,
    chi_p_deg=0.0,
    th_half_deg=25.0,
    tau_w=0.15,
    wind_tilt_deg=0.0,
    wind_azim_deg=0.0,
    psi_beam_grid=None,
    I_beam_grid=None,
    Q_beam_grid=None,
    n_th=24,
    n_ph=64,
):
    """
    Compute scattered Stokes (I_sc, Q_sc, U_sc) in the fixed observer sky frame
    (with pulsar spin axis at PA = chi_p_deg).
    """
    ip = np.deg2rad(i_p_deg)
    tm = np.deg2rad(theta_m_deg)
    k_obs = np.array([np.sin(ip), 0.0, np.cos(ip)], dtype=np.float64)
    # Sky basis with spin axis along e_N0, rotated by chi_p_deg:
    e_N0 = np.array([-np.cos(ip), 0.0, np.sin(ip)], dtype=np.float64)
    e_E0 = np.array([0.0, 1.0, 0.0], dtype=np.float64)
    # Rotating sky North/East by -chi_p puts spin axis at PA = +chi_p_deg!
    cp = np.cos(np.deg2rad(chi_p_deg))
    sp = np.sin(np.deg2rad(chi_p_deg))
    e_N = cp * e_N0 - sp * e_E0
    e_E = sp * e_N0 + cp * e_E0

    m_hat = np.array([np.sin(tm) * np.cos(phi_spin_rad),
                      np.sin(tm) * np.sin(phi_spin_rad),
                      np.cos(tm)], dtype=np.float64)

    bt = np.deg2rad(wind_tilt_deg)
    az = np.deg2rad(wind_azim_deg)
    n_wind = np.array([np.sin(bt) * np.cos(az), np.sin(bt) * np.sin(az), np.cos(bt)], dtype=np.float64)

    if psi_beam_grid is None:
        psi_beam_grid = np.array([0.0, np.pi], dtype=np.float64)
        I_beam_grid = np.array([1.0, 1.0], dtype=np.float64)
        Q_beam_grid = np.array([0.0, 0.0], dtype=np.float64)

    I_sc, Q_sc, U_sc = _thomson_scatter_wind_numba(
        k_obs, e_N, e_E, m_hat, n_wind,
        np.deg2rad(th_half_deg), float(tau_w), int(n_th), int(n_ph),
        np.ascontiguousarray(psi_beam_grid, dtype=np.float64),
        np.ascontiguousarray(I_beam_grid, dtype=np.float64),
        np.ascontiguousarray(Q_beam_grid, dtype=np.float64),
    )
    PD_sc = np.sqrt(Q_sc * Q_sc + U_sc * U_sc) / max(I_sc, 1.0e-30)
    PA_sc = np.rad2deg(0.5 * np.arctan2(U_sc, Q_sc))
    return {"I_sc": float(I_sc), "Q_sc": float(Q_sc), "U_sc": float(U_sc), "PD_sc": float(PD_sc), "PA_sc_deg": float(PA_sc)}


def run_stage3_self_tests():
    """Verify exact Brown & McLean (1977) equatorial-ring analytic limit and quadrature convergence."""
    print("=== Stage 3 Disk-Wind Scattering Analytic Verification & Convergence ===")
    for i_deg in [0.0, 30.0, 60.0, 70.2, 85.0, 90.0]:
        r = compute_wind_scattering(i_p_deg=i_deg, theta_m_deg=0.0, phi_spin_rad=0.0,
                                    th_half_deg=0.0, tau_w=0.1, n_th=4, n_ph=64)
        exact = (np.sin(np.deg2rad(i_deg)) ** 2) / (2.0 + np.sin(np.deg2rad(i_deg)) ** 2)
        err = abs(r["PD_sc"] - exact)
        print(f"  Equatorial ring i={i_deg:4.1f}d: PD_num={100*r['PD_sc']:7.4f}%, "
              f"Brown-McLean exact={100*exact:7.4f}%, err={err:.2e}, PA={r['PA_sc_deg']:+6.2f}d")

    print("  Wind quadrature convergence (i=70.2d, th_half=25d, tau_w=0.20, tilted 20d):")
    for nth, nph in [(8, 16), (16, 32), (32, 64), (64, 128)]:
        r = compute_wind_scattering(i_p_deg=70.2, theta_m_deg=17.0, phi_spin_rad=0.7,
                                    th_half_deg=25.0, tau_w=0.20, wind_tilt_deg=20.0, wind_azim_deg=35.0,
                                    n_th=nth, n_ph=nph)
        print(f"    N=({nth:2d}x{nph:3d}): I_sc={r['I_sc']:.6f}, PD_sc={100*r['PD_sc']:.5f}%, PA_sc={r['PA_sc_deg']:+.4f}d")

    # Direct 3D dipole-tensor C_out = 2 P_obs C_in P_obs regression test for polarized incident beam
    # (Cen X-3 geometry: i=70.2d, th_m=17d, phi=0.7, chi_p=139d, tilt=25d, azim=115d, Q_in=-0.14*I)
    psi_g = np.array([0.0, np.pi])
    I_g = np.array([1.0, 1.0])
    Q_g = np.array([-0.14, -0.14])
    r_pol = compute_wind_scattering(
        i_p_deg=70.2, theta_m_deg=17.0, phi_spin_rad=0.7, chi_p_deg=139.0,
        th_half_deg=25.0, tau_w=0.25, wind_tilt_deg=25.0, wind_azim_deg=115.0,
        psi_beam_grid=psi_g, I_beam_grid=I_g, Q_beam_grid=Q_g, n_th=24, n_ph=64
    )
    # Independent 3D coherency-tensor Thomson scattering integral
    ip_r, tm_r = np.deg2rad(70.2), np.deg2rad(17.0)
    k_o = np.array([np.sin(ip_r), 0.0, np.cos(ip_r)])
    eN0 = np.array([-np.cos(ip_r), 0.0, np.sin(ip_r)])
    eE0 = np.array([0.0, 1.0, 0.0])
    cch, sch = np.cos(np.deg2rad(139.0)), np.sin(np.deg2rad(139.0))
    eN_o = cch * eN0 - sch * eE0
    eE_o = sch * eN0 + cch * eE0
    m_v = np.array([np.sin(tm_r) * np.cos(0.7), np.sin(tm_r) * np.sin(0.7), np.cos(tm_r)])
    bt, az = np.deg2rad(25.0), np.deg2rad(115.0)
    w_v = np.array([np.sin(bt) * np.cos(az), np.sin(bt) * np.sin(az), np.cos(bt)])
    ref = np.array([0.0, 0.0, 1.0]) if abs(w_v[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u1 = np.cross(ref, w_v); u1 /= np.linalg.norm(u1)
    u2 = np.cross(w_v, u1)
    P_obs = np.eye(3) - np.outer(k_o, k_o)
    I3 = Q3 = U3 = 0.0
    dmu = 2.0 * np.sin(np.deg2rad(25.0)) / 24.0
    dph = 2.0 * np.pi / 64.0
    pref = 0.25 * (3.0 / (16.0 * np.pi))
    for it in range(24):
        mu_w = -np.sin(np.deg2rad(25.0)) + (it + 0.5) * dmu
        sw = np.sqrt(max(0.0, 1.0 - mu_w * mu_w))
        for iph in range(64):
            ph = (iph + 0.5) * dph
            rv = sw * (np.cos(ph) * u1 + np.sin(ph) * u2) + mu_w * w_v
            mp = m_v - (m_v @ rv) * rv
            mp /= max(np.linalg.norm(mp), 1e-15)
            ep2 = np.cross(rv, mp)
            C_in = 0.5 * (1.0 - 0.14) * np.outer(mp, mp) + 0.5 * (1.0 + 0.14) * np.outer(ep2, ep2)
            C_out = 2.0 * P_obs @ C_in @ P_obs
            I3 += pref * dmu * dph * float(eN_o @ C_out @ eN_o + eE_o @ C_out @ eE_o)
            Q3 += pref * dmu * dph * float(eN_o @ C_out @ eN_o - eE_o @ C_out @ eE_o)
            U3 += pref * dmu * dph * float(2.0 * (eN_o @ C_out @ eE_o))
    pd3 = np.sqrt(Q3 * Q3 + U3 * U3) / I3
    pa3 = np.rad2deg(0.5 * np.arctan2(U3, Q3))
    print(f"  3D coherency-tensor polarized check (Q_in=-0.14): "
          f"solver=({100*r_pol['PD_sc']:.4f}%, {r_pol['PA_sc_deg']:+.4f}d) vs "
          f"3D-tensor=({100*pd3:.4f}%, {pa3:+.4f}d), |dPD|={100*abs(r_pol['PD_sc']-pd3):.2e} pp")


if __name__ == "__main__":
    run_stage3_self_tests()
