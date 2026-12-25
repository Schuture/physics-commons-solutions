#!/usr/bin/env python3
"""Exact CFRMNO/NZ three-jet power correction zeta_tau(tau), color-channel
decomposition, and finite-recoil variants tilde_zeta_{1,2}(tau, |l_perp|/Q).

Implements Eqs. (4.1)-(4.15) and (4.29)-(4.31) of Nason & Zanderighi,
JHEP 06 (2023) 058 [arXiv:2301.03607] (and Caola et al. [arXiv:2204.02247]),
plus Eqs. (3.1)-(3.5) of Nason & Zanderighi, JHEP 06 (2025) 200 [arXiv:2501.18173].
"""
import numpy as np

CF = 4.0 / 3.0
CA = 3.0


def _born_kinematics_from_x(x1, x2, x3):
    """Return CM-frame momenta p1, p2, p3 (shape (..., 4)) with Q=1 and hardest
    parton aligned along +x (thrust axis t0 = (1, 0, 0))."""
    # Choose hardest parton as axis a
    x = np.stack([x1, x2, x3], axis=-1)
    hard = np.argmax(x, axis=-1)
    # Build (xa, xb, xc) for each point
    idx_a = hard
    idx_b = (hard + 1) % 3
    idx_c = (hard + 2) % 3
    arange = np.arange(x1.size)
    xf = x.reshape(-1, 3)
    xa = xf[arange, idx_a.ravel()].reshape(x1.shape)
    xb = xf[arange, idx_b.ravel()].reshape(x1.shape)
    xc = xf[arange, idx_c.ravel()].reshape(x1.shape)

    cos_ab = np.clip(1.0 - 2.0 * (1.0 - xc) / (xa * xb), -1.0, 1.0)
    cos_ac = np.clip(1.0 - 2.0 * (1.0 - xb) / (xa * xc), -1.0, 1.0)
    sin_ab = np.sqrt(np.maximum(0.0, 1.0 - cos_ab**2))
    sin_ac = -np.sqrt(np.maximum(0.0, 1.0 - cos_ac**2))

    pa = np.stack([0.5 * xa, 0.5 * xa, np.zeros_like(xa), np.zeros_like(xa)], axis=-1)
    pb = np.stack([0.5 * xb, 0.5 * xb * cos_ab, 0.5 * xb * sin_ab, np.zeros_like(xb)], axis=-1)
    pc = np.stack([0.5 * xc, 0.5 * xc * cos_ac, 0.5 * xc * sin_ac, np.zeros_like(xc)], axis=-1)

    p = np.empty(x1.shape + (3, 4), dtype=np.float64)
    pf = p.reshape(-1, 3, 4)
    pf[arange, idx_a.ravel(), :] = pa.reshape(-1, 4)
    pf[arange, idx_b.ravel(), :] = pb.reshape(-1, 4)
    pf[arange, idx_c.ravel(), :] = pc.reshape(-1, 4)
    return p


def _minkowski_dot(a, b):
    return a[..., 0] * b[..., 0] - a[..., 1] * b[..., 1] - a[..., 2] * b[..., 2] - a[..., 3] * b[..., 3]


def _dipole_h_tau_integral(pi, pj, eta_nodes, eta_w, phi_nodes, phi_w):
    """Integrate (1/2pi) int dphi int deta h_tau(eta, phi) for dipole (pi, pj)
    with thrust axis t0 = +x-hat. Exact planar Born geometry."""
    s_ij = 2.0 * _minkowski_dot(pi, pj)  # (N,)
    inv_sqrt_s = 1.0 / np.sqrt(np.maximum(s_ij, 1e-300))

    # Transverse basis: e1 = (0,0,0,1), e2 in (t,x,y) plane orthogonal to pi, pj
    e2_t = pi[:, 1] * pj[:, 2] - pi[:, 2] * pj[:, 1]
    e2_x = pi[:, 0] * pj[:, 2] - pi[:, 2] * pj[:, 0]
    e2_y = -(pi[:, 0] * pj[:, 1] - pi[:, 1] * pj[:, 0])
    # Norm squared of e2 is -e2.e2 > 0
    norm2 = -(e2_t**2 - e2_x**2 - e2_y**2)
    e2_x_unit = e2_x / np.sqrt(np.maximum(norm2, 1e-300))

    # Only x-component enters h_tau since t0 = (1,0,0)
    ax = pi[:, 1] * inv_sqrt_s  # (N,)
    bx = pj[:, 1] * inv_sqrt_s  # (N,)

    # Broadcast over (N, N_eta, N_phi)
    exp_p = np.exp(eta_nodes)[None, :, None]
    exp_m = np.exp(-eta_nodes)[None, :, None]
    lp_x = ax[:, None, None] * exp_p
    lm_x = bx[:, None, None] * exp_m
    lperp_x = e2_x_unit[:, None, None] * np.sin(phi_nodes)[None, None, :]

    base = lp_x + lm_x
    abs_sum = np.abs(lp_x) + np.abs(lm_x)
    # Symmetrize phi -> phi + pi to cancel large-eta constant explicitly
    h_sym = 0.5 * ((abs_sum - np.abs(base + lperp_x)) + (abs_sum - np.abs(base - lperp_x)))
    # Integrate over phi in [0, pi] (by symmetry, (1/pi) int_0^pi dphi = (1/2pi) int_0^2pi dphi)
    h_eta = np.tensordot(h_sym, phi_w, axes=([2], [0])) / np.pi
    return np.tensordot(h_eta, eta_w, axes=([1], [0]))  # (N,)


def compute_zeta_tau(tau_grid, nx=64, n_eta=96, eta_max=14.0, n_phi=32):
    """Compute exact CFRMNO/NZ zeta_tau(tau) and its dipole decomposition:
      zeta_tau(tau) = ((CF - CA/2)/CF) * z_qq(tau) + (CA/2 / CF) * (z_qg(tau) + z_qbg(tau))
    where z_qq, z_qg, z_qbg are the unit-weight integrals for each dipole.
    Returns dict with tau, zeta_total, z_qq, z_qg_sum, z_abelian (= z_qq),
    z_nonabelian (= z_qg_sum - z_qq), dA_dtau (Born check).
    """
    xg, xw = np.polynomial.legendre.leggauss(nx)
    # Map [-1, 1] -> [0, 1]
    u = 0.5 * (xg + 1.0)
    wu = 0.5 * xw

    # eta grid: sinh-like or piecewise Gauss-Legendre concentrating near 0
    eg, ew = np.polynomial.legendre.leggauss(n_eta)
    # Split [-eta_max, eta_max] into [-eta_max, -2], [-2, 2], [2, eta_max] via tanh-stretched map
    # Using s in [-1, 1] -> eta = eta_max * (0.25*s + 0.75*s**3) concentrates nodes near 0!
    eta_nodes = eta_max * (0.25 * eg + 0.75 * eg**3)
    eta_w = ew * eta_max * (0.25 + 2.25 * eg**2)

    pg, pw = np.polynomial.legendre.leggauss(n_phi)
    phi_nodes = 0.5 * np.pi * (pg + 1.0)
    phi_w = 0.5 * np.pi * pw

    tau_arr = np.asarray(tau_grid, dtype=np.float64)
    z_qq = np.zeros_like(tau_arr)
    z_qg_sum = np.zeros_like(tau_arr)
    dA_dtau = np.zeros_like(tau_arr)

    for idx, tau in enumerate(tau_arr):
        if tau <= 0.0 or tau >= 1.0 / 3.0:
            if tau == 0.0:
                z_qq[idx] = 2.0
                z_qg_sum[idx] = 2.0
            continue
        # Region 1: x1 = 1 - tau hardest (x2 in [2*tau, 1-tau]), factor 2 for x1 <-> x2
        x_lo, x_hi = 2.0 * tau, 1.0 - tau
        span = x_hi - x_lo
        if span <= 0.0:
            continue
        x2_1 = x_lo + span * u
        x1_1 = np.full_like(x2_1, 1.0 - tau)
        x3_1 = 2.0 - x1_1 - x2_1
        w1 = 2.0 * span * wu * (x1_1**2 + x2_1**2) / ((1.0 - x1_1) * (1.0 - x2_1))

        # Region 2: x3 = 1 - tau hardest (x1 in [2*tau, 1-tau])
        x1_2 = x_lo + span * u
        x3_2 = np.full_like(x1_2, 1.0 - tau)
        x2_2 = 2.0 - x1_2 - x3_2
        w2 = span * wu * (x1_2**2 + x2_2**2) / ((1.0 - x1_2) * (1.0 - x2_2))

        x1 = np.concatenate([x1_1, x1_2])
        x2 = np.concatenate([x2_1, x2_2])
        x3 = np.concatenate([x3_1, x3_2])
        w = np.concatenate([w1, w2])
        norm = np.sum(w)
        dA_dtau[idx] = CF * norm

        p = _born_kinematics_from_x(x1, x2, x3)
        h12 = _dipole_h_tau_integral(p[:, 0], p[:, 1], eta_nodes, eta_w, phi_nodes, phi_w)
        h13 = _dipole_h_tau_integral(p[:, 0], p[:, 2], eta_nodes, eta_w, phi_nodes, phi_w)
        h23 = _dipole_h_tau_integral(p[:, 1], p[:, 2], eta_nodes, eta_w, phi_nodes, phi_w)

        z_qq[idx] = np.sum(w * h12) / norm
        z_qg_sum[idx] = np.sum(w * (h13 + h23)) / norm

    rC = CA / (2.0 * CF)  # 9/8 = 1.125 in QCD
    zeta_total = (1.0 - rC) * z_qq + rC * z_qg_sum
    # Exact analytic LO dA/dtau check (2412.15164 eq 2.11)
    t = tau_arr
    valid = (t > 0) & (t < 1.0 / 3.0)
    dA_exact = np.zeros_like(tau_arr)
    tv = t[valid]
    dA_exact[valid] = (4.0 / (3.0 * tv)) * (
        3.0 * (tv + 1.0) * (3.0 * tv - 1.0) + 2.0 * (3.0 * tv - 2.0 / (1.0 - tv)) * np.log(tv / (1.0 - 2.0 * tv))
    )
    return {
        "tau": tau_arr,
        "zeta_total": zeta_total,
        "z_qq": z_qq,
        "z_qg_sum": z_qg_sum,
        "z_nonabelian": z_qg_sum - z_qq,
        "dA_dtau": dA_dtau,
        "dA_exact": dA_exact,
    }


def zeta_color_family(zdict, rC):
    """Return zeta(tau; rC) = z_qq + rC * (z_qg_sum - z_qq) for arbitrary rC = C_A/(2*C_F).
    rC = 0 -> pure Abelian q qbar gamma; rC = 1 -> large-Nc; rC = 1.125 -> QCD.
    """
    return zdict["z_qq"] + rC * zdict["z_nonabelian"]


def _thrust_4p(p4):
    """Exact thrust T for 4 massless/near-massless particles (shape (N, 4, 4)).
    Uses exact maximum over the 7 non-trivial hemisphere partitions."""
    pvec = p4[:, :, 1:4]  # (N, 4, 3)
    psum = np.sum(np.linalg.norm(pvec, axis=-1), axis=-1)  # (N,)
    best = np.zeros(p4.shape[0], dtype=np.float64)
    # 2^(4-1) - 1 = 7 unique non-empty subsets fixing particle 0 with sign +1
    for mask in range(8):
        signs = np.array([1.0, 1.0 if (mask & 1) else -1.0,
                          1.0 if (mask & 2) else -1.0, 1.0 if (mask & 4) else -1.0])
        v = np.sum(pvec * signs[None, :, None], axis=1)
        mag = np.linalg.norm(v, axis=-1)
        best = np.maximum(best, mag)
    return best / psum


def compute_tilde_zeta_2(tau_grid, eps_lperp=0.01, nx=48, n_eta=64, eta_max=10.0, n_phi=24):
    """Compute recoil-corrected tilde_zeta_2(tau, eps_lperp) from 2501.18173 Eq. (3.4)
    using the exact Nason-Zanderighi dipole recoil mapping (2301.03607 Sec. 4.4):
      P_i = p_i - l^+ - 0.5*l_perp,  P_j = p_j - l^- - 0.5*l_perp
    Wait: check energy positivity (P_i^0 > 0, P_j^0 > 0) for each (eta, phi).
    For exact comparison, also compute the linear limit zeta_lin with same grid.
    """
    xg, xw = np.polynomial.legendre.leggauss(nx)
    u = 0.5 * (xg + 1.0)
    wu = 0.5 * xw
    eg, ew = np.polynomial.legendre.leggauss(n_eta)
    eta_nodes = eta_max * (0.25 * eg + 0.75 * eg**3)
    eta_w = ew * eta_max * (0.25 + 2.25 * eg**2)
    pg, pw = np.polynomial.legendre.leggauss(n_phi)
    phi_nodes = 0.5 * np.pi * (pg + 1.0)
    phi_w = 0.5 * np.pi * pw

    tau_arr = np.asarray(tau_grid, dtype=np.float64)
    tz2 = np.zeros_like(tau_arr)
    zlin = np.zeros_like(tau_arr)
    rC = CA / (2.0 * CF)
    dipoles = [(0, 1, 2, 1.0 - rC), (0, 2, 1, rC), (1, 2, 0, rC)]

    for idx, tau in enumerate(tau_arr):
        if tau <= 0.0 or tau >= 1.0 / 3.0:
            continue
        x_lo, x_hi = 2.0 * tau, 1.0 - tau
        span = x_hi - x_lo
        if span <= 0.0:
            continue
        x2_1 = x_lo + span * u
        x1_1 = np.full_like(x2_1, 1.0 - tau)
        x3_1 = 2.0 - x1_1 - x2_1
        w1 = 2.0 * span * wu * (x1_1**2 + x2_1**2) / ((1.0 - x1_1) * (1.0 - x2_1))
        x1_2 = x_lo + span * u
        x3_2 = np.full_like(x1_2, 1.0 - tau)
        x2_2 = 2.0 - x1_2 - x3_2
        w2 = span * wu * (x1_2**2 + x2_2**2) / ((1.0 - x1_2) * (1.0 - x2_2))

        x1 = np.concatenate([x1_1, x1_2])
        x2 = np.concatenate([x2_1, x2_2])
        x3 = np.concatenate([x3_1, x3_2])
        w = np.concatenate([w1, w2])
        norm = np.sum(w)
        p = _born_kinematics_from_x(x1, x2, x3)  # (N, 3, 4)

        val_tz = np.zeros(len(w))
        val_zl = np.zeros(len(w))
        for i, j, k, c_w in dipoles:
            pi, pj, pk = p[:, i], p[:, j], p[:, k]
            s_ij = 2.0 * _minkowski_dot(pi, pj)
            inv_sqrt_s = 1.0 / np.sqrt(np.maximum(s_ij, 1e-300))
            e2_t = pi[:, 1] * pj[:, 2] - pi[:, 2] * pj[:, 1]
            e2_x = pi[:, 0] * pj[:, 2] - pi[:, 2] * pj[:, 0]
            e2_y = -(pi[:, 0] * pj[:, 1] - pi[:, 1] * pj[:, 0])
            norm2 = np.sqrt(np.maximum(-(e2_t**2 - e2_x**2 - e2_y**2), 1e-300))
            e2 = np.stack([e2_t / norm2, e2_x / norm2, e2_y / norm2, np.zeros_like(e2_t)], axis=-1)
            e1 = np.zeros_like(e2)
            e1[:, 3] = 1.0

            # Vectorized over eta, loop over phi for low memory
            acc_nl = np.zeros(len(w))
            for ip, phi in enumerate(phi_nodes):
                lperp = np.cos(phi) * e1 + np.sin(phi) * e2  # (N, 4)
                # Also average phi + pi via sgn = +1, -1
                for sgn in (1.0, -1.0):
                    lp = (eps_lperp * inv_sqrt_s)[:, None, None] * np.exp(eta_nodes)[None, :, None] * pi[:, None, :]
                    lm = (eps_lperp * inv_sqrt_s)[:, None, None] * np.exp(-eta_nodes)[None, :, None] * pj[:, None, :]
                    lpp = (sgn * eps_lperp) * lperp[:, None, :]
                    l = lp + lm + lpp
                    Pi = pi[:, None, :] - lp - 0.5 * lpp
                    Pj = pj[:, None, :] - lm - 0.5 * lpp
                    # Physical phase space cut: Pi^0 > 0 and Pj^0 > 0
                    valid = (Pi[..., 0] > 0.0) & (Pj[..., 0] > 0.0)
                    # Build (N*N_eta, 4, 4)
                    Pk = np.broadcast_to(pk[:, None, :], Pi.shape)
                    p4 = np.stack([Pi, Pj, Pk, l], axis=2).reshape(-1, 4, 4)
                    T4 = _thrust_4p(p4).reshape(len(w), n_eta)
                    dtau = np.where(valid, (1.0 - T4) - tau, 0.0) / eps_lperp
                    acc_nl += 0.5 * (phi_w[ip] / np.pi) * np.tensordot(dtau, eta_w, axes=([1], [0]))
            val_tz += c_w * acc_nl
            val_zl += c_w * _dipole_h_tau_integral(pi, pj, eta_nodes, eta_w, phi_nodes, phi_w)

        tz2[idx] = np.sum(w * val_tz) / norm
        zlin[idx] = np.sum(w * val_zl) / norm

    c2 = (tz2 - zlin) / (eps_lperp * np.where(np.abs(zlin) > 1e-12, zlin, 1.0))
    return {"tau": tau_arr, "tilde_zeta_2": tz2, "zeta_lin": zlin, "c2": c2}


if __name__ == "__main__":
    tau_test = np.array([0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.066, 0.07, 0.09, 0.11, 0.13, 0.15, 0.20, 0.25, 0.30, 0.33])
    z = compute_zeta_tau(tau_test, nx=64, n_eta=96, eta_max=14.0, n_phi=32)
    print("  tau  |  zeta  |  z_qq  | z_qg+qbg |  dA_num  | dA_exact | rel_err")
    for i, t in enumerate(tau_test):
        re = abs(z["dA_dtau"][i] - z["dA_exact"][i]) / z["dA_exact"][i]
        print(f"{t:6.3f} | {z['zeta_total'][i]:6.4f} | {z['z_qq'][i]:6.4f} | {z['z_qg_sum'][i]:8.4f} | {z['dA_dtau'][i]:8.4f} | {z['dA_exact'][i]:8.4f} | {re:.2e}")
    print("\n--- Convergence check at tau=0.05, 0.11, 0.15 ---")
    for (nx, ne, em, np_) in [(32, 48, 10, 16), (64, 96, 14, 32), (128, 160, 18, 48)]:
        zc = compute_zeta_tau([0.05, 0.11, 0.15], nx=nx, n_eta=ne, eta_max=em, n_phi=np_)
        print(f"nx={nx:3d} ne={ne:3d} em={em:2d} np={np_:2d} -> zeta = {np.round(zc['zeta_total'], 6)}")
    print("\n--- Recoil tilde_zeta_2 check ---")
    for eps in [0.01, 0.005]:
        tz = compute_tilde_zeta_2([0.05, 0.11, 0.15, 0.25], eps_lperp=eps, nx=32, n_eta=64, eta_max=10.0, n_phi=20)
        print(f"eps={eps}: tz2={np.round(tz['tilde_zeta_2'],4)}, c2={np.round(tz['c2'],2)}")
