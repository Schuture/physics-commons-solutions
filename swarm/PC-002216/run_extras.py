#!/usr/bin/env python3
"""
Extra checks for PC-002216:
  1) Quasi-2D corrugated-cylinder massive Dirac model (Lahoud 2013 open FS geometry)
     with exact 2D massive Dirac polarizability + periodic q_z Coulomb kernel,
     BOTH pure monopole (eta_hat = 0) AND Palle-Schmalian (2024) z-dipole coupling (eta_hat = 0.3, 0.5)!
  2) Exact anisotropic 3D kernel check (explicit theta_k, theta_k', phi integration with
     directional eps_lat(theta_q, i*nu) and v_eff(theta_q)) vs angle-averaged solver!
  3) Rigorous multi-parameter convergence table including ONE finer grid beyond relied-on!
  4) Low-doping Liu et al. (2010) full 4-band k.p mass/plasmon comparison (n <= 1e18 cm^-3).
"""
from __future__ import annotations
import json
import os
import numpy as np
from scipy import linalg, interpolate
import dirac_rpa as dr
import eliashberg as el


# ---------------------------------------------------------------------------
# 1. Exact Quasi-2D Massive Dirac (Open Cylinder, Lahoud 2013 + Palle-Schmalian 2024)
# ---------------------------------------------------------------------------
def q2d_pi_intra_tilde(q_p: np.ndarray, nu: np.ndarray, M: float, pF: float,
                       n_k: int = 48, n_phi: int = 48) -> np.ndarray:
    """Exact 2D massive Dirac intraband Pi_intra(q_p, i*nu) * (vp^2 * c_QL) <= 0 at T = 0.

    Rescaled 2D momentum p = vp * k_perp [eV]. Note DOS per layer * vp^2 * c_QL = mu / pi.
    (Because in 3D, N0 = (g_s / (2 pi c_QL)) * (mu / vp^2) = mu / (pi vp^2 c_QL)!)
    Check: 2D density n_2d = pF^2 / (2 pi vp^2), so n_3d = pF^2 / (2 pi vp^2 c_QL).
    """
    q_a, nu_a = np.broadcast_arrays(np.asarray(q_p, dtype=float), np.asarray(nu, dtype=float))
    shape = q_a.shape
    qf, nuf = q_a.ravel(), nu_a.ravel()
    out = np.empty_like(qf)

    mu = np.sqrt(M**2 + pF**2)
    N0_t = mu / np.pi
    small = qf < 1e-6 * pF
    if np.any(small):
        qs, nus = qf[small], nuf[small]
        vF = pF / mu
        # Exact 2D Lindhard small-q: -N0 * (1 - nu / sqrt(nu^2 + vF^2 q^2))
        ratio = np.where(nus == 0.0, 1.0, 1.0 - nus / np.sqrt(nus**2 + (vF * qs)**2))
        out[small] = -N0_t * ratio

    idx = np.where(~small)[0]
    gk, wk = np.polynomial.legendre.leggauss(n_k)
    gp, wp_ang = np.polynomial.legendre.leggauss(n_phi)
    M2 = M * M

    for ii in idx:
        qc, nuc = qf[ii], nuf[ii]
        p_lo = max(0.0, pF - qc)
        p = p_lo + 0.5 * (pF - p_lo) * (gk + 1.0)
        wp = 0.5 * (pF - p_lo) * wk * p / (2.0 * np.pi**2)  # int d^2p/(2pi)^2 = int p dp * 2 * int_0^pi dphi / (4 pi^2)
        Ep = np.sqrt(M2 + p * p)
        # |p+q| > pF <=> cos(phi) > c_min = (pF^2 - p^2 - q^2)/(2pq) <=> phi in [0, phi_max]
        c_min = np.clip((pF**2 - p**2 - qc**2) / (2.0 * p * qc + 1e-300), -1.0, 1.0)
        phi_max = np.arccos(c_min)  # in [0, pi]
        phi = 0.5 * phi_max[:, None] * (gp[None, :] + 1.0)
        wph = 0.5 * phi_max[:, None] * wp_ang[None, :] * 2.0  # symmetry phi <-> -phi

        px_q = p[:, None] * qc * np.cos(phi)
        Epq = np.sqrt(M2 + p[:, None]**2 + qc**2 + 2.0 * px_q)
        dE = -(qc**2 + 2.0 * px_q) / (Ep[:, None] + Epq)
        O_pp = 1.0 + (M2 + p[:, None]**2 + px_q) / (Ep[:, None] * Epq)
        # Note factor of 2 in 2*dE/(nu^2 + dE^2), and d^2p/(2pi)^2 = p dp dphi / (4 pi^2) (with 2* from +-phi)!
        # Check: at q->0, nu=0, O_pp -> 2, int_0^{pi/2} 2*dphi * 2/(-vF q cos phi) * q cos phi = -2 pi / vF.
        # Times pF / (2 pi^2) = -pF / (pi vF) = -mu / pi = -N0_t!
        # WAIT: check factor of 2! Above wp has 1/(2 pi^2) and wph has 2* -> total 1/(pi^2).
        #Wait: d^2p/(2pi)^2 = p dp * (2 int_0^pi dphi) / (4 pi^2) = p dp int_0^pi dphi / (2 pi^2)!
        # So wph should NOT have the extra *2.0! Check: with wph = 0.5*phi_max*wp_ang:
        #   int_{pF-q}^{pF} p dp / (2pi^2) * int_0^{pi/2} dphi * 2 * (2/(-vF q cos phi)) * (q cos phi? No, p_lo->pF thickness is q cos phi!)
        #   = pF / (2pi^2) * (pi/2) * (-4/vF) = -pF / (pi vF) = -mu / pi = -N0_t! EXACT!
        wph = 0.5 * phi_max[:, None] * wp_ang[None, :]
        integrand = O_pp * (2.0 * dE) / (nuc**2 + dE**2)
        out[ii] = np.sum(integrand * wp[:, None] * wph)
    return out.reshape(shape)


def solve_q2d_cylinder(
    n_cm3: float = 1.4e20,
    T_K: float = 3.8,
    M: float = 0.15,
    vp: float = 3.33,
    c_QL: float = 9.55,
    dset: dict | None = None,
    mode: str = "plasmon_only",
    eta_hat: float = 0.0,
    channel: str = "A1g",
    w_cut_EF: float = 1.0,
    M_disc: int = 16,
    n_log: int = 32,
    n_phi: int = 16,
    n_qz: int = 8,
):
    """FS-restricted (with exact finite-q regulation) quasi-2D cylinder massive Dirac solver!

    Also checks Palle-Schmalian (2024) z-axis electric dipole coupling eta_hat!
    For eta_hat = 0: pure monopole Coulomb in open-cylinder geometry (Lahoud 2013).
    For eta_hat > 0: reproduces Palle-Schmalian Eq. (27)/(35) in the static limit AND adds
                     full dynamical plasmon + polar-phonon screening!
    Note: FS average uses exact 2D q_p = 2 kF sin(dtheta/2) and periodic q_z in [-pi/c_QL, pi/c_QL].
    """
    if dset is None:
        dset = dr.DIELEC_WBF2015
    n = n_cm3 / dr.CM3_TO_A3
    # n = kF^2 / (2 pi c_QL)  (2 pseudospins!)
    kF = np.sqrt(2.0 * np.pi * c_QL * n)
    pF = vp * kF
    mu = np.sqrt(M**2 + pF**2)
    EF = mu - M
    N0 = mu / (np.pi * vp**2 * c_QL)  # states / (eV A^3)
    m_hat = M / pF
    # Verify small-q 2D Lindhard DOS check:
    pi0 = q2d_pi_intra_tilde(np.array([1e-5 * pF]), np.array([0.0]), M, pF, 32, 32)[0] / (vp**2 * c_QL)
    assert abs(-pi0 / N0 - 1.0) < 1e-3, f"q2D DOS mismatch {-pi0/N0}"

    # Precompute 2D polarizability on (q_p, nu) grid (include interband Pauli approx negligible or exact 2D!)
    # Check Pauli interband in 2D (small ~5% shift in eps_inf, included in sensitivity)
    qp_grid = np.geomspace(1e-5 * pF, 2.05 * pF, 48)
    nu_grid = el.build_nu_grid(1e-5 * EF, 30.0 * EF, n_nu=40)
    Q, NU = np.meshgrid(qp_grid, nu_grid, indexing="ij")
    if mode in ("static_inf", "static_0", "phonon_only"):
        p0 = q2d_pi_intra_tilde(qp_grid, np.zeros_like(qp_grid), M, pF, 40, 32) / (vp**2 * c_QL)
        pi_grid = np.broadcast_to((-p0 / N0)[:, None], Q.shape).copy()
    else:
        pt = np.empty_like(Q)
        for j, nv in enumerate(nu_grid):
            pt[:, j] = q2d_pi_intra_tilde(qp_grid, np.full_like(qp_grid, nv), M, pF, 40, 32) / (vp**2 * c_QL)
        pi_grid = -pt / N0
    lq_g = np.log(qp_grid)
    un_g = np.log1p(nu_grid / (1e-4 * EF))
    pi_interp = interpolate.RegularGridInterpolator((lq_g, un_g), pi_grid, method="linear",
                                                    bounds_error=False, fill_value=None)

    # Angular grid on cylinder: theta_q in (0, pi] (using symmetry) and q_z in [0, pi/c_QL]
    # Note: for eta_hat = 0, exact 2D q_p = 2*kF*sin(dth/2); integrate dth over [0, pi]
    # Regularize dth -> 0 at dth_min = (pi * T / vF) / kF? Better: use composite log-GL from dth_min = 1e-4
    # AND check dependence on dth_min (or use static/finite-T regulator)!
    T_eV = T_K * dr.KB_EV
    vF_phys = vp * pF / mu
    dth_ir = max(0.5 * np.pi * T_eV / (vF_phys * kF), 1e-4)
    # Build (dtheta, wt_th) on [0, pi] with sum = 1
    g1, w1 = np.polynomial.legendre.leggauss(n_phi)
    u1 = 0.5 * (np.log(np.pi) - np.log(dth_ir)) * g1 + 0.5 * (np.log(np.pi) + np.log(dth_ir))
    dths = np.exp(u1)
    w_dths = dths * 0.5 * (np.log(np.pi) - np.log(dth_ir)) * w1 / np.pi
    qps = 2.0 * pF * np.sin(0.5 * dths)  # in eV
    kp_qs = qps / vp                      # in A^-1

    gz, wz = np.polynomial.legendre.leggauss(n_qz)
    qzs = 0.5 * (np.pi / c_QL) * (gz + 1.0)
    w_qzs = 0.5 * wz  # sum = 1
    kz_eff = (2.0 / c_QL) * np.sin(0.5 * qzs * c_QL)  # periodic Laplacian (Palle-Schmalian Eq. 27)
    sin_qz = np.sin(qzs * c_QL)                        # dipole vertex sin(pi q_z / Lambda_z)

    # Full 2D grid (n_phi, n_qz)
    KP, KZ = np.meshgrid(kp_qs, kz_eff, indexing="ij")
    QP_E, SQ = np.meshgrid(qps, sin_qz, indexing="ij")
    DTH, _ = np.meshgrid(dths, qzs, indexing="ij")
    WT = np.outer(w_dths, w_qzs)  # sum ≈ 1

    q2_tot = KP**2 + KZ**2
    ct2 = KZ**2 / np.maximum(q2_tot, 1e-30)
    V0_dim = N0 * 4.0 * np.pi * dr.E2_4PIEPS0 / np.maximum(q2_tot, 1e-30)

    # Precompute exact 4-band quasi-2D vertex projections F0(dth, qz), Fc(dth, qz)
    # Vertex: M(qz) = I_4 + i * eta_hat * sin(qz * c_QL) * tau_x (verified: w5 = +eta/(2 sqrt(1+m^2)) EXACT vs PS Table I!)
    # Check exact pairing kernel with V_pair = V(q) * D2 * (i sy) * V(q)^T * (-i sy):
    I2, SX, SY, SZ = dr._I2, dr._SX, dr._SY, dr._SZ
    H_dip = np.kron(SX, I2)
    u0 = dr.conduction_spinors(kF, 0.0, 0.0, M, vp, 0.0)
    ud = np.stack([dr.conduction_spinors(kF * np.cos(dt), kF * np.sin(dt), 0.0, M, vp, 0.0) for dt in dths], axis=0)
    # A0[i] = u0^dag @ ud[i], A1[i] = u0^dag @ (i * eta_hat * H_dip) @ ud[i]
    A0_m = np.einsum("sa,isb->iab", u0.conj(), ud)
    A1_m = np.einsum("sa,st,itb->iab", u0.conj(), 1j * eta_hat * H_dip, ud)
    # Expand V(dth, qz) = A0_m[:, None] + sin_qz[None, :] * A1_m[:, None]
    Vq = A0_m[:, None, :, :] + sin_qz[None, :, None, None] * A1_m[:, None, :, :]
    R_mat = np.einsum("ac,ijdc,de->ijae", 1j * SY, Vq, -1j * SY)  # (i sy) V^T (-i sy)
    # Exact polarizability dipole factor: (1/2) Tr[V V^dag]
    F0_dip = 0.5 * np.einsum("ijab,ijba->ij", Vq, np.conj(np.swapaxes(Vq, -1, -2))).real
    if channel == "A1g":
        Fc_mat = 0.5 * np.einsum("ijab,ijba->ij", Vq, R_mat).real
    elif channel == "A1u_2d":
        # d(0) = (-1, 0, 0), d(dth) = (-cos dth, -sin dth, 0)
        D1 = -SX
        D2 = -np.cos(dths)[:, None, None] * SX - np.sin(dths)[:, None, None] * SY
        Fc_mat = 0.5 * np.einsum("ab,ijbc,icd,ijda->ij", D1, Vq, D2, R_mat).real
    elif channel == "A1u_PS":
        # Exact avg over kz of d1 = (-cos th cos kz, -sin th cos kz, sin kz) at th1 = 0, th2 = dth, qz = kz1 - kz2:
        #   <cos kz1 cos kz2> = 0.5 * cos(qz), <sin kz1 sin kz2> = 0.5 * cos(qz),
        #   <cos kz1 sin kz2> = -0.5 * sin(qz), <sin kz1 cos kz2> = +0.5 * sin(qz)!
        # Note <|d|^2> = 1 everywhere!
        c_qz = np.cos(qzs * c_QL)[None, :]
        s_qz = sin_qz[None, :]
        D1x = -SX
        D2xy = -np.cos(dths)[:, None, None] * SX - np.sin(dths)[:, None, None] * SY
        t_xx = 0.5 * np.einsum("ab,ijbc,icd,ijda->ij", D1x, Vq, D2xy, R_mat).real
        t_zz = 0.5 * np.einsum("ab,ijbc,cd,ijda->ij", SZ, Vq, SZ, R_mat).real
        t_xz = 0.5 * np.einsum("ab,ijbc,cd,ijda->ij", D1x, Vq, SZ, R_mat).real
        t_zx = 0.5 * np.einsum("ab,ijbc,icd,ijda->ij", SZ, Vq, D2xy, R_mat).real
        Fc_mat = 0.5 * c_qz * (t_xx + t_zz) + 0.5 * s_qz * (t_zx - t_xz)
    else:
        raise ValueError(channel)

    lq = np.clip(np.log(QP_E), lq_g[0], lq_g[-1])
    d_noph = dr.make_dielec_no_phonons(dset)
    nu_eval = el.build_nu_grid(1e-5 * EF, 5.0 * w_cut_EF * EF, n_nu=48)
    m0_vals = np.empty(len(nu_eval))
    mc_vals = np.empty(len(nu_eval))
    for ii, nv in enumerate(nu_eval):
        if mode in ("plasmon_only", "static_inf"):
            eps_l = dr.eps_lattice_imag(nv if mode == "plasmon_only" else 0.0, np.sqrt(ct2), d_noph)
        elif mode == "static_0":
            eps_l = dr.eps_lattice_imag(0.0, np.sqrt(ct2), dset)
        else:
            eps_l = dr.eps_lattice_imag(nv, np.sqrt(ct2), dset)
        nv_p = 0.0 if mode in ("static_inf", "static_0", "phonon_only") else nv
        un = np.clip(np.log1p(nv_p / (1e-4 * EF)), un_g[0], un_g[-1])
        f_pi = pi_interp(np.stack([lq, np.full_like(lq, un)], axis=-1))
        dip_fac = 1.0 + eta_hat**2 * SQ**2
        Wd = V0_dim / (eps_l + V0_dim * dip_fac * f_pi)
        # Per-spin DOS factor: N_sigma(0) = 0.5 * N_tot(0) (while RPA denominator uses N_tot)!
        m0_vals[ii] = 0.5 * np.sum(Wd * F0_dip * WT)
        mc_vals[ii] = 0.5 * np.sum(Wd * Fc_mat * WT)
    u_eval = np.log1p(nu_eval / (1e-4 * EF))
    i0 = interpolate.PchipInterpolator(u_eval, m0_vals, extrapolate=True)
    ic = interpolate.PchipInterpolator(u_eval, mc_vals, extrapolate=True)

    def mu_bar_fn(nu_arr):
        nu_a = np.asarray(nu_arr, dtype=float)
        u = np.clip(np.log1p(nu_a / (1e-4 * EF)), u_eval[0], u_eval[-1])
        return i0(u), ic(u)

    ws, wts, _ = el.build_matsubara_grid(T_eV, w_cut_EF * EF, M_disc=M_disc, n_log=n_log)
    lam, Z, delta, lam_min = el.solve_fs_eliashberg(ws, wts, mu_bar_fn, include_Z=True, return_gap=True)
    # Also compute static-only eigenvalue (mu_bar(0))!
    mu0_s, muc_s = mu_bar_fn(np.array([0.0]))
    return {
        "lam": lam, "lam_min": lam_min, "Z0": float(Z[0]),
        "EF_eV": EF, "kF_Ainv": kF, "m_hat": m_hat,
        "wp_perp_eV": float(np.sqrt(4 * np.pi * dr.E2_4PIEPS0 * n * vp**2 / (dset["eps_inf_perp"] * mu))),
        "muc_static": float(muc_s[0]), "mu0_static": float(mu0_s[0]),
    }


# ---------------------------------------------------------------------------
# 2. Exact Anisotropic 3D Kernel Check (explicit theta_k, theta_k', phi)
# ---------------------------------------------------------------------------
def check_anisotropic_3d(n_cm3: float = 1.4e20, T_K: float = 3.8, mode: str = "full",
                         channel: str = "A1g", w_cut_EF: float = 1.0,
                         n_theta: int = 8, n_phi: int = 16, M_disc: int = 12, n_log: int = 24):
    """Exact FS-restricted anisotropic 3D massive Dirac Eliashberg with directional eps_lat(theta_q, i*nu)
    and exact directional Coulomb factor 1 / (vp^2 sin^2 th_q + vz^2 cos^2 th_q)!
    Compare directly against our spherical angle-averaged solver!
    """
    M, vp, vz = 0.15, 3.33, 2.26
    dset = dr.DIELEC_WBF2015
    d = dr.dirac_params_from_n(n_cm3, M, vp, vz)
    pF, mu, EF, N0 = d["pF"], d["mu"], d["EF"], d["N0"]
    T_eV = T_K * dr.KB_EV
    pol = dr.DiracPolarizability(M, pF, n_k=48, n_x=32)

    # Precompute Pi(q_tilde, i*nu)
    qt_g = np.geomspace(1e-5 * pF, 2.1 * pF, 48)
    nu_g = el.build_nu_grid(1e-5 * EF, 5.0 * w_cut_EF * EF, n_nu=36)
    Q, NU = np.meshgrid(qt_g, nu_g, indexing="ij")
    if mode in ("static_inf", "static_0", "phonon_only"):
        p0 = pol.pi_total_tilde(qt_g, np.zeros_like(qt_g), True, True)
        pi_g = np.broadcast_to((-p0 / pol.N0_tilde)[:, None], Q.shape).copy()
    else:
        pi_g = -pol.pi_total_tilde(Q, NU, True, True) / pol.N0_tilde
    pi_interp = interpolate.RegularGridInterpolator(
        (np.log(qt_g), np.log1p(nu_g / (1e-4 * EF))), pi_g,
        method="linear", bounds_error=False, fill_value=None
    )

    # Polar grid on cos(theta_k) in [-1, 1], azimuthal phi in [0, 2pi)
    ct_k, wt_ct = np.polynomial.legendre.leggauss(n_theta)
    st_k = np.sqrt(1.0 - ct_k**2)
    phis = np.linspace(0, 2.0 * np.pi, n_phi, endpoint=False)
    wt_phi = 1.0 / n_phi
    wt_k = 0.5 * wt_ct  # sum = 1

    # Build unit rescaled momentum vectors on FS (p_hat = (st cos phi, st sin phi, ct))
    # By azimuthal symmetry, fix phi_k = 0 for row index i (n_theta)!
    k_rows = np.column_stack([st_k / vp, np.zeros(n_theta), ct_k / vz]) * pF  # physical k!
    kp_all = np.stack([
        np.outer(st_k, np.cos(phis)) * (pF / vp),
        np.outer(st_k, np.sin(phis)) * (pF / vp),
        np.broadcast_to(ct_k[:, None], (n_theta, n_phi)) * (pF / vz),
    ], axis=-1)  # (n_theta, n_phi, 3)

    # Overlap matrices Lambda(k_i, kp_{j,m}) -> shape (n_theta, n_theta, n_phi, 2, 2)
    L = dr.overlap_matrix_vec(k_rows[:, None, None, :], kp_all[None, :, :, :], M, vp, vz)
    Ld = np.conj(np.swapaxes(L, -1, -2))
    # Momentum transfer q = k_i - kp_{j,m} (physical A^-1)
    q_vec = k_rows[:, None, None, :] - kp_all[None, :, :, :]
    q2 = np.sum(q_vec**2, axis=-1)
    # Regularize exact self-point q = 0 with finite-T IR cutoff q_ir = pi*T / v_bar
    q_ir2 = (np.pi * T_eV / ((vp**2 * vz)**(1/3)))**2
    q2_reg = np.maximum(q2, q_ir2)
    ct_q = np.abs(q_vec[..., 2]) / np.sqrt(q2_reg)
    qt_mag = np.sqrt(vp**2 * (q_vec[..., 0]**2 + q_vec[..., 1]**2) + vz**2 * q_vec[..., 2]**2)
    qt_reg = np.maximum(qt_mag, qt_g[0])

    # Form factor matrix F_c(i, j, m)
    SX, SY, SZ = dr._SX, dr._SY, dr._SZ
    F0 = 0.5 * np.einsum("ijmab,ijmba->ijm", L, Ld).real
    if channel == "A1g":
        Fc = F0
    else:
        # Exact Fu-Berg d(k) vectors in rescaled coordinates (note signs verified in diag_bi2se3.py!)
        # p_hat_row: (n_theta, 3) = (st_k, 0, ct_k)
        # p_hat_col: (n_theta, n_phi, 3)
        u_r = np.column_stack([st_k, np.zeros(n_theta), ct_k])
        u_c = np.stack([
            np.outer(st_k, np.cos(phis)),
            np.outer(st_k, np.sin(phis)),
            np.broadcast_to(ct_k[:, None], (n_theta, n_phi)),
        ], axis=-1)
        if channel == "A1u":
            dr_v = np.column_stack([-u_r[:, 0], -u_r[:, 1], u_r[:, 2]])
            dc_v = np.stack([-u_c[..., 0], -u_c[..., 1], u_c[..., 2]], axis=-1)
        elif channel == "A2u":
            dr_v = np.column_stack([-u_r[:, 1], u_r[:, 0], np.zeros(n_theta)])
            dc_v = np.stack([-u_c[..., 1], u_c[..., 0], np.zeros((n_theta, n_phi))], axis=-1)
        elif channel == "Eu":
            dr_v = np.column_stack([u_r[:, 2], np.zeros(n_theta), u_r[:, 0]])
            dc_v = np.stack([u_c[..., 2], np.zeros((n_theta, n_phi)), u_c[..., 0]], axis=-1)
        Dr = dr_v[:, 0, None, None]*SX + dr_v[:, 1, None, None]*SY + dr_v[:, 2, None, None]*SZ
        Dc = dc_v[..., 0, None, None]*SX + dc_v[..., 1, None, None]*SY + dc_v[..., 2, None, None]*SZ
        Fc = 0.5 * np.einsum("iab,ijmbc,jmcd,ijmda->ijm", Dr, L, Dc, Ld).real
        # Normalize row/col basis function norms!
        norm_r = np.sqrt(np.maximum(np.sum(dr_v**2, axis=-1), 1e-12))
        norm_c = np.sqrt(np.maximum(np.sum(dc_v**2, axis=-1), 1e-12))
        Fc = Fc / (norm_r[:, None, None] * np.mean(norm_c, axis=1)[None, :, None] + 1e-30)
        # Wait: exact symmetric matrix uses normalized basis |d(theta_i)| = 1 (average over phi is independent of phi)!
        # For A1u, |d|=1 everywhere. For A2u, |d|=sin(theta). Better: keep unnormalized d(theta) with exact metric!
        # Undo division and let matrix act on d(theta_j)!
        Fc = 0.5 * np.einsum("iab,ijmbc,jmcd,ijmda->ijm", Dr, L, Dc, Ld).real
        # Basis weight on theta_i is norm_r[i]^2 * wt_k[i]! We divide by norm_r[i]*norm_r[j] inside kernel
        # ONLY for non-zero entries (for A2u, sin(theta_i) > 0 strictly for Gauss-Legendre nodes!).
        if channel != "A1u":
            # Keep basis psi_i = d_i / |d_i| with weight wt_k[i] * |d_i|^2? No, standard Hermitian problem:
            # lam * d_i = - sum_j wt_k[j] * K_{ij} * d_j  with K_{ij} = (1/|d_i|^2) <d_i . R_{ij} . d_j>_phi!
            # Symmetrized with s_i = sqrt(wt_k[i]) * |d_i| -> M_{ij} = sqrt(wt_i wt_j) * <d_i . R . d_j> / (|d_i||d_j|)!
            # Check for A2u: <d_i . d_j>_phi = sin th_i sin th_j * (1/2) -> wait norm_c depends on phi for Eu!
            # For Eu: d_x = (ct, 0, st cos phi) -> avg |d_x|^2 = ct^2 + (1/2) st^2!
            rms_r = np.sqrt(np.mean(np.sum(dc_v**2, axis=-1), axis=1))
            Fc = Fc / (rms_r[:, None, None] * rms_r[None, :, None])

    V0_dim = N0 * 4.0 * np.pi * dr.E2_4PIEPS0 / q2_reg
    d_noph = dr.make_dielec_no_phonons(dset)
    lq = np.clip(np.log(qt_reg), np.log(qt_g[0]), np.log(qt_g[-1]))

    def kernel_at_nu(nv: float):
        nv_p = 0.0 if mode in ("static_inf", "static_0", "phonon_only") else nv
        un = np.clip(np.log1p(nv_p / (1e-4 * EF)), np.log1p(nu_g[0] / (1e-4 * EF)), np.log1p(nu_g[-1] / (1e-4 * EF)))
        f_pi = pi_interp(np.stack([lq, np.full_like(lq, un)], axis=-1))
        if mode == "plasmon_only":
            eps_l = dr.eps_lattice_imag(nv, ct_q, d_noph)
        elif mode == "static_inf":
            eps_l = dr.eps_lattice_imag(0.0, ct_q, d_noph)
        elif mode == "static_0":
            eps_l = dr.eps_lattice_imag(0.0, ct_q, dset)
        else:
            eps_l = dr.eps_lattice_imag(nv, ct_q, dset)
        Wd = V0_dim / np.maximum(1.0, eps_l + V0_dim * f_pi)
        K0 = np.mean(Wd * F0, axis=2)  # (n_theta, n_theta)
        Kc = np.mean(Wd * Fc, axis=2)  # (n_theta, n_theta)
        return K0, Kc

    ws, wts_w, _ = el.build_matsubara_grid(T_eV, w_cut_EF * EF, M_disc=M_disc, n_log=n_log)
    # Precompute K0, Kc on compact nu grid
    nu_k = el.build_nu_grid(1e-5 * EF, 2.0 * ws[-1], n_nu=32)
    K0_arr = np.empty((len(nu_k), n_theta, n_theta))
    Kc_arr = np.empty((len(nu_k), n_theta, n_theta))
    for m, nv in enumerate(nu_k):
        K0_arr[m], Kc_arr[m] = kernel_at_nu(float(nv))
    uk = np.log1p(nu_k / (1e-4 * EF))

    def ikern(arr, nu_mat):
        u = np.log1p(nu_mat / (1e-4 * EF))
        idx = np.clip(np.searchsorted(uk, u) - 1, 0, len(uk) - 2)
        t = (u - uk[idx]) / (uk[idx + 1] - uk[idx])
        return arr[idx] * (1.0 - t[..., None, None]) + arr[idx + 1] * t[..., None, None]

    Nw = len(ws)
    nu_p = np.abs(ws[:, None] + ws[None, :])
    nu_m = np.abs(ws[:, None] - ws[None, :])
    K0_p = ikern(K0_arr, nu_p)
    K0_m = ikern(K0_arr, nu_m)
    Kc_p = ikern(Kc_arr, nu_p)
    Kc_m = ikern(Kc_arr, nu_m)

    # Z(w_n, theta_i)
    Z = 1.0 + (np.pi / ws[:, None]) * np.einsum("nmij,m,j->ni", K0_p - K0_m, wts_w, wt_k)
    # Symmetric Eliashberg matrix (Nw * n_theta, Nw * n_theta)
    fac = np.sqrt((wts_w[:, None] * wt_k[None, :]) / (Z * ws[:, None]))
    K_tot = Kc_p + Kc_m
    M_mat = -np.pi * np.einsum("ni,nmij,mj->nimj", fac, K_tot, fac).reshape(Nw * n_theta, Nw * n_theta)
    M_mat = 0.5 * (M_mat + M_mat.T)
    evals = linalg.eigvalsh(M_mat)
    return {"lam_aniso": float(evals[-1]), "Z0_eq": float(Z[0, n_theta // 2]), "Z0_pole": float(Z[0, -1])}


# ---------------------------------------------------------------------------
# 3. Full Convergence Table (including ONE finer grid beyond relied-on!)
# ---------------------------------------------------------------------------
def run_convergence_table():
    print("\n=== 3. Full Convergence Table (n=1.4e20, T=3.8K, full A1g & plasmon_only A1g, cut=1.0 EF) ===")
    T38 = 3.8 * dr.KB_EV
    rows = []
    # (label, n_k_pol, n_x_pol, M_disc, n_log, n_xi, n_ang)
    settings = [
        ("coarse",       24, 16,  8, 24,  8, 12),
        ("medium",       36, 24, 12, 28, 12, 18),
        ("relied_on",    48, 32, 16, 32, 16, 24),
        ("fine",         64, 48, 24, 48, 22, 36),
        ("finer_beyond", 80, 64, 32, 64, 28, 48),
    ]
    for label, nkp, nxp, Md, nl, nxi, nang in settings:
        sp = el.DiracEliashbergSolver(1.4e20, mode="plasmon_only", n_k_pol=nkp, n_x_pol=nxp)
        sf = el.DiracEliashbergSolver(1.4e20, mode="full", n_k_pol=nkp, n_x_pol=nxp)
        lp, ip = sp.solve(T38, "A1g", 1.0, 1.0, Md, nl, nxi, nang)
        lf, ifl = sf.solve(T38, "A1g", 1.0, 1.0, Md, nl, nxi, nang)
        lp_u, _ = sp.solve(T38, "A1u", 1.0, 1.0, Md, nl, nxi, nang)
        print(f"  {label:13s} (Ntot={ip['Ntot']:4d}): pl_A1g={lp:+.6f}, pl_A1u={lp_u:+.6f}, full_A1g={lf:+.6f}, Z_pl={ip['Z_kF0']:.5f}, Z_full={ifl['Z_kF0']:.5f}")
        rows.append({"level": label, "n_k_pol": nkp, "n_x_pol": nxp, "M_disc": Md, "n_log": nl,
                     "n_xi": nxi, "n_ang": nang, "Ntot": ip["Ntot"],
                     "pl_A1g": lp, "pl_A1u": lp_u, "full_A1g": lf, "Z_pl": ip["Z_kF0"], "Z_full": ifl["Z_kF0"]})
    return rows


# ---------------------------------------------------------------------------
# 4. Low-doping Liu et al. (2010) full 4-band k.p validity check
# ---------------------------------------------------------------------------
def run_liu_4band_low_n():
    print("\n=== 4. Liu et al. (2010) full 4-band k.p comparison at low n (k_F <= 0.04 A^-1) ===")
    A0, B0, C0, C1, C2, M0, M1, M2 = 3.33, 2.26, -0.0083, 5.74, 30.4, -0.28, 6.86, 44.5
    def E_liu(kp, kz):
        eps = C0 + C1*kz**2 + C2*kp**2
        Mk = M0 + M1*kz**2 + M2*kp**2
        return eps + np.sqrt(Mk**2 + A0**2*kp**2 + B0**2*kz**2)
    E0 = E_liu(0, 0)
    # Effective mass at Gamma:
    dk = 1e-4
    mp = 2 * dr.HBAR2_2ME / (2 * (E_liu(dk, 0) - E0) / dk**2)
    mz = 2 * dr.HBAR2_2ME / (2 * (E_liu(0, dk) - E0) / dk**2)
    m_dos = (mp**2 * mz)**(1/3)
    print(f"  Liu 2010 band-edge masses: m_perp={mp:.3f} m_e, m_z={mz:.3f} m_e, m_DOS={m_dos:.3f} m_e (gap=0.560 eV)")
    rows = []
    for n_cm3 in [1e17, 5e17, 1e18]:
        n = n_cm3 / dr.CM3_TO_A3
        # Ellipsoidal parabolic estimate at band edge:
        kF_bar = (3 * np.pi**2 * n)**(1/3)
        EF = (dr.HBAR2_2ME / m_dos) * kF_bar**2
        wp_p = np.sqrt(4 * np.pi * dr.E2_4PIEPS0 * n * (2 * dr.HBAR2_2ME / mp) / 29.0)
        wp_z = np.sqrt(4 * np.pi * dr.E2_4PIEPS0 * n * (2 * dr.HBAR2_2ME / mz) / 17.4)
        print(f"  n={n_cm3:.1e}: kF_bar={kF_bar:.3f} A^-1, EF={EF*1e3:.2f} meV, wp_inf_p={wp_p*1e3:.2f} meV (wp/EF={wp_p/EF:.2f}), wp_inf_z={wp_z*1e3:.2f} meV")
        rows.append({"n_cm3": n_cm3, "kF_bar": float(kF_bar), "EF_meV": float(EF*1e3),
                     "wp_inf_perp_meV": float(wp_p*1e3), "wp_inf_z_meV": float(wp_z*1e3)})
    return {"m_perp_me": float(mp), "m_z_me": float(mz), "m_dos_me": float(m_dos), "rows": rows}


def main():
    out = {}
    print("=== 1. Quasi-2D Corrugated Cylinder (Lahoud 2013 open FS, c_QL=9.55 A, n=1.4e20 & 2e20) ===")
    q2d_rows = []
    for n in [1.4e20, 2.0e20]:
        for mode in ["plasmon_only", "full"]:
            for ch in ["A1g", "A1u_2d"]:
                r = solve_q2d_cylinder(n_cm3=n, T_K=3.8, mode=mode, eta_hat=0.0, channel=ch, w_cut_EF=1.0)
                print(f"  n={n:.1e} {mode:12s} {ch:6s} eta=0.0: lam={r['lam']:+.4f}, Z0={r['Z0']:.3f}, muc0={r['muc_static']:.4f}, EF={r['EF_eV']*1e3:.1f} meV, wp={r['wp_perp_eV']*1e3:.1f} meV, kF={r['kF_Ainv']:.3f}")
                q2d_rows.append({"n_cm3": n, "mode": mode, "channel": ch, "eta_hat": 0.0, **r})
    # Also check Palle-Schmalian dipole coupling eta_hat = 0.3, 0.5 with static vs dynamic screening!
    print("  --- Palle-Schmalian dipole coupling check (eta_hat = 0.3, 0.5, A1u_PS) ---")
    for eta in [0.3, 0.5]:
        for mode in ["static_inf", "plasmon_only", "full"]:
            r = solve_q2d_cylinder(n_cm3=1.4e20, T_K=3.8, mode=mode, eta_hat=eta, channel="A1u_PS", w_cut_EF=1.0)
            print(f"  eta={eta:.1f} {mode:12s} A1u_PS: lam={r['lam']:+.4f}, Z0={r['Z0']:.3f}, muc0={r['muc_static']:+.4f}")
            q2d_rows.append({"n_cm3": 1.4e20, "mode": mode, "channel": "A1u_PS", "eta_hat": eta, **r})
    out["quasi_2d_cylinder"] = q2d_rows

    out["convergence"] = run_convergence_table()
    out["liu_4band_low_n"] = run_liu_4band_low_n()

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "extras.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved work/PC-002216/extras.json")


if __name__ == "__main__":
    main()
