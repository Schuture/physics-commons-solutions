#!/usr/bin/env python3
"""DFT-anchored two-component dynamical RPA Coulomb kernel models for cubic Fm-3m Mg2IrH6 (0 GPa).

Published DFT inputs (no public raw QE/Yambo wavefunctions; Zenodo 23235290 is 403-gated):
- Structure: Fm-3m, a = 6.66 A => V_prim = a^3/4 = 73.86 A^3 = 498.43 bohr^3 (Dolui et al. 2024).
- Valence electron count per primitive cell: 2*Mg(2) + Ir(9) + 6*H(1) = 19 e-
  * 1 conduction electron in the isolated e_g*-like band [-1.15, +6] eV (n_c = 1/V_prim, r_{s,c} = 4.92 bohr)
  * 18 occupied valence electrons below the ~3.1 eV gap ([-12.2, -4.3] eV; n_v = 18/V_prim)
  * Total valence plasma frequency: wp_tot = sqrt(4*pi*19/V_prim) = 18.83 eV
    (compare published DFT EELS plasmon ~19.3 eV)
  * Unscreened bare intraband plasma frequency: wp_c0 = sqrt(4*pi*1/(m_b * V_prim)) = 4.32/sqrt(m_b) eV
- Static screened Coulomb matrix W_stat(e, e', 0) and DOS N(e): extracted from
  Bozier & Pickard (2026) arXiv:2610.12563 (mu = 0.633 at 0 GPa, W(0,0) = 0.378 eV, N_F = 3.35 st/eV/cell both spins)
  plus sharp-peak DOS cross-check from Sanna et al. (2024) arXiv:2310.06804.
- Phonon spectral function a2F(w): extracted from Sanna et al. (2024) vector PDF
  (harmonic: lam=2.12, wlog=50.8 meV; SSCHA anharmonic: lam=2.08, wlog=51.8 meV).

Implements three distinct dynamical screening models anchored to W_stat(e, e', 0):
  Model A (two_comp_rpa): intraband Lindhard(n_c, m_b) + gapped valence Penn/Lorentz
      polarizability (n_v=18, E_g, eps_inf) satisfying the exact f-sum rule
      wp_ib^2 = wp_tot^2 - wp_c^2 and matching eps_inter(0,0) = eps_inf!
  Model B (eff_ueg): single-component Lindhard(n_c, m_b) in static background eps_inf
      (effective r_s* = r_{s,c} * m_b / eps_inf).
  Model C (two_pole_gpp): two-pole generalized plasmon-pole matching exact static
      eps(q, 0) with carrier weight f_c = 1/eps_ib(q,0) - 1/eps(q,0) and valence
      weight f_v = 1 - 1/eps_ib(q,0) (carrier plasmon w_pc + bulk valence plasmon
      w_pv = 18.83 eV; approximate f-sum, e.g. 16.86 eV at w_pc = 1.5 eV).
Also includes a Kukkonen-Overhauser / static local-field factor G(q) sensitivity test!
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np

HA_TO_EV = 27.211386245988
ANG_TO_BOHR = 1.8897261246257702
A_MG2IRH6_BOHR = 6.66 * ANG_TO_BOHR
V_PRIM_BOHR3 = (A_MG2IRH6_BOHR ** 3) / 4.0  # fcc primitive cell = 498.43 bohr^3
N_COND = 1.0 / V_PRIM_BOHR3
N_VAL_BOUND = 18.0 / V_PRIM_BOHR3
N_TOT = 19.0 / V_PRIM_BOHR3
RS_COND = (3.0 / (4.0 * np.pi * N_COND)) ** (1.0 / 3.0)
KF_COND = (3.0 * np.pi ** 2 * N_COND) ** (1.0 / 3.0)
WP_TOT_HA = np.sqrt(4.0 * np.pi * N_TOT)  # 0.692 Ha = 18.83 eV


def lindhard_pi0_imag(q, nu, kf, m_b=1.0):
    """Non-interacting 3D Lindhard polarizability -Pi_0(q, i*nu) >= 0 for effective mass m_b."""
    # v_F = k_F / m_b; u = nu / (q * v_F) = m_b * nu / (q * k_F)
    q = np.asarray(q, dtype=float)[None, :]
    nu = np.asarray(nu, dtype=float)[:, None]
    x = q / (2.0 * kf)
    vf = kf / m_b
    u = np.where(q > 0, nu / (q * vf), 0.0)
    f = np.empty((nu.shape[0], q.shape[1]), dtype=float)
    small_x = np.broadcast_to(x < 1e-3, f.shape)
    u_f = np.broadcast_to(u, f.shape)
    x_f = np.broadcast_to(x, f.shape)

    xg = x_f[~small_x]
    ug = u_f[~small_x]
    denom = (1.0 - xg) ** 2 + ug ** 2
    log_t = np.where(denom > 0, np.log1p(4.0 * xg / np.maximum(denom, 1e-300)), 0.0)
    term_log = (1.0 - xg ** 2 + ug ** 2) / (8.0 * xg) * log_t
    term_atan = np.where(ug > 0, 0.5 * ug * (np.arctan((1.0 + xg) / np.maximum(ug, 1e-300))
                                             + np.arctan((1.0 - xg) / np.maximum(ug, 1e-300))), 0.0)
    f[~small_x] = 0.5 + term_log - term_atan

    xs = x_f[small_x]
    us = u_f[small_x]
    f0 = np.where(us > 0, 1.0 - us * np.arctan(1.0 / np.maximum(us, 1e-300)), 1.0)
    f[small_x] = f0 - (xs ** 2) / (3.0 * (1.0 + us ** 2) ** 2)

    large_u = np.broadcast_to(u > 100.0, f.shape)
    if np.any(large_u):
        ul = u_f[large_u]
        xl = x_f[large_u]
        z2 = 1.0 / (ul ** 2)
        f[large_u] = z2 * (1.0 / 3.0 - z2 * (0.2 + xl ** 2 / 3.0)
                           + z2 ** 2 * (1.0 / 7.0 + 2.0 * xl ** 2 / 3.0 + xl ** 4 / 3.0))
    # Prefactor: N_tot(0) = m_b * k_F / pi^2
    return (m_b * kf / np.pi ** 2) * f


def eps_two_comp_imag(q, nu, m_b=2.0, eps_inf=5.0, e_gap_eV=3.1,
                      include_local_field=False, model="two_comp_rpa",
                      w_pc_eV=None):
    """Return dielectric function eps(q, i*nu) for Mg2IrH6.
    model:
      - 'two_comp_rpa': intraband Lindhard(n_c, m_b) + Penn-type gapped interband
        eps_ib(q, i*nu) = 1 + wp_ib^2 / (nu^2 + w_g(q)^2)
        where w_g(0) = wp_ib / sqrt(eps_inf - 1) so eps_ib(0, 0) = eps_inf EXACTLY,
        and w_g(q)^2 = w_g(0)^2 + (q^2 / 2)^2 + ... (exact free-electron large-q limit!).
        Wait: enforce wp_c^2 + wp_ib^2 = wp_tot^2 (f-sum rule!).
        Since wp_c^2 = 4*pi*n_c/m_b (only 1/19 ~ 5% of total!), wp_ib^2 ~ (18/19)*wp_tot^2.
      - 'eff_ueg': eps(q, i*nu) = eps_inf + (4*pi/q^2) * (-Pi_intra(q, i*nu))
      - 'two_pole_gpp': two-pole generalized plasmon-pole anchored to static eps(q, 0)
        with carrier plasmon w_pc(q) and valence plasmon w_pv(q).
    """
    q_arr = np.asarray(q, dtype=float)
    nu_arr = np.asarray(nu, dtype=float)
    q2 = q_arr[None, :] ** 2
    nu2 = nu_arr[:, None] ** 2

    neg_pi_c = lindhard_pi0_imag(q_arr, nu_arr, KF_COND, m_b=m_b)
    wp_c2 = 4.0 * np.pi * N_COND / m_b
    wp_ib2 = max(1e-6, WP_TOT_HA ** 2 - wp_c2)

    if model == "eff_ueg":
        eps = eps_inf + (4.0 * np.pi / np.maximum(q2, 1e-300)) * neg_pi_c
    elif model == "two_comp_rpa":
        # Penn/Levine-Louie gapped interband dielectric function:
        #   eps_ib(q, i*nu) = 1 + wp_ib^2 / (nu^2 + w_g0^2 + c*q^2 + q^4/4)
        #   with w_g0^2 = wp_ib^2 / (eps_inf - 1) so eps_ib(0,0) = eps_inf!
        #   And c = E_F_v / (3?) ~ 2*(e_gap) so it transitions smoothly to free-electron q^4/4 at large q.
        #   Check f-sum rule: as nu -> inf, eps_ib -> 1 + wp_ib^2 / nu^2, eps_c -> 1 + wp_c^2/nu^2
        #     => eps(q->0, i*nu) -> 1 + wp_tot^2 / nu^2! EXACT!
        if eps_inf <= 1.0:
            eps_ib = 1.0
        else:
            wg0_2 = wp_ib2 / (eps_inf - 1.0)
            # Standard Bechstedt/Levine-Louie dispersion: wg(q)^2 = wg0^2 * (1 + alpha*q^2) + q^4/4
            # Check coefficient of q^2: Penn model uses ~ (q * vF_v)^2/3 ~ q^2 * (kF_v^2/3)
            # With E_g = 3.1 eV = 0.114 Ha, typical valence E_Fv ~ 0.35 Ha, alpha = 2*E_Fv/(3*wg0^2) or k_TF_ib^-2
            eg_Ha = e_gap_eV / HA_TO_EV
            # Use smooth interpolation c_q * q^2 where c_q = 0.5 * (wp_ib/eg_Ha) / (eps_inf - 1) * ...
            # Simpler standard Levine-Louie (PRB 25, 6310, 1982): 1/ (eps_ib(q,0)-1) = 1/(eps_inf-1) + q^2/q_TF_v^2 + q^4/(4*wp_ib^2)
            # => wg(q)^2 = wg0^2 + (wp_ib^2 / q_TF_v^2) * q^2 + q^4 / 4!
            kf_v = (3.0 * np.pi ** 2 * N_TOT) ** (1.0 / 3.0)
            qtf_v2 = 4.0 * kf_v / np.pi
            wg_q2 = wg0_2 + (wp_ib2 / qtf_v2) * q2 + 0.25 * (q2 ** 2)
            eps_ib = 1.0 + wp_ib2 / (nu2 + wg_q2)
        eps = eps_ib + (4.0 * np.pi / np.maximum(q2, 1e-300)) * neg_pi_c
    elif model == "two_pole_gpp":
        # Two-pole model for eps^-1(q, i*nu):
        #   eps^-1(q, i*nu) = 1 - f_c * w_pc^2/(nu^2 + w_pc^2) - f_v * w_pv^2/(nu^2 + w_pv^2)
        # matching exact static two-component Lindhard eps(q, 0) via f_c + f_v = 1 - eps^-1(q, 0)
        # with carrier share f_c = 1/eps_ib0 - 1/eps0 and valence share f_v = 1 - 1/eps_ib0
        # (approximate f-sum: ~16.86 eV vs exact 18.83 eV at w_pc = 1.5 eV).
        wg0_2 = wp_ib2 / max(eps_inf - 1.0, 1e-6)
        kf_v = (3.0 * np.pi ** 2 * N_TOT) ** (1.0 / 3.0)
        qtf_v2 = 4.0 * kf_v / np.pi
        wg_q2 = wg0_2 + (wp_ib2 / qtf_v2) * q2 + 0.25 * (q2 ** 2)
        eps_ib0 = 1.0 + wp_ib2 / wg_q2
        pi_c0 = lindhard_pi0_imag(q_arr, np.array([0.0]), KF_COND, m_b=m_b)
        eps0 = eps_ib0 + (4.0 * np.pi / np.maximum(q2, 1e-300)) * pi_c0
        s0 = 1.0 - 1.0 / eps0  # (1, Nq)
        # Carrier plasmon energy at q->0: w_pc0 = sqrt(wp_c2 / eps_inf)
        wpc0 = (np.sqrt(wp_c2 / max(eps_inf, 1.0)) if w_pc_eV is None else w_pc_eV / HA_TO_EV)
        # Dispersion: wpc(q)^2 = wpc0^2 + (3/5)*(q*vF)^2 + (q^2/(2*m_b))^2
        vf = KF_COND / m_b
        wpc2 = wpc0 ** 2 + 0.6 * (q2 * vf ** 2) + (0.5 * q2 / m_b) ** 2
        # Valence plasmon dispersion: wpv(q)^2 = wp_tot^2 + (3/5)*(q*kf_v)^2 + (q^2/2)^2
        wpv2 = WP_TOT_HA ** 2 + 0.6 * (q2 * kf_v ** 2) + 0.25 * (q2 ** 2)
        # Weight split: f_c = (1/eps_ib0) * (1 - eps_ib0/eps0) = 1/eps_ib0 - 1/eps0 (exact carrier share at low q!)
        fc = np.clip(1.0 / eps_ib0 - 1.0 / eps0, 0.0, s0)
        fv = s0 - fc
        inv_eps = 1.0 - fc * wpc2 / (nu2 + wpc2) - fv * wpv2 / (nu2 + wpv2)
        return 1.0 / inv_eps
    else:
        raise ValueError(model)

    if include_local_field:
        # Hubbard charge-channel static local-field factor G(q) = 0.5 * q^2 / (q^2 + kF_c^2)
        # Reduces screening safely without spurious poles: eps_eff = 1 + (1 - G_q) * (eps - 1)
        G_q = 0.5 * q2 / (q2 + KF_COND ** 2)
        eps = 1.0 + (1.0 - G_q) * (eps - 1.0)
    return eps


def build_mg2irh6_dyn_kernel(e_grid_eV, W_stat_mat_Ha, nu_arr,
                             m_b=2.0, eps_inf=5.0, e_gap_eV=3.1,
                             model="two_comp_rpa", include_local_field=False,
                             w_pc_eV=None, q_mode="energy_dep", smear_q_eV=0.5):
    """Build dynamical W(e, e', i*nu) anchored strictly to W_stat_mat_Ha(e, e') at nu=0!

    q_mode:
      - 'fs_uniform': single uniform frequency ratio R(i*nu) = W_model_FS(i*nu) / W_model_FS(0)
        (pure frequency modulation, preserves exact Bozier-Pickard static matrix!)
      - 'energy_dep': energy-dependent scattering-wavevector ratio R(e, e', i*nu), where
        typical q-range shifts with (e, e') via parabolic effective conduction mapping!
        For valence states (e < -4 eV), use valence k_v and high-energy screening;
        for conduction states (e > -1.2 eV), use intraband k_c(e) = sqrt(2*m_b*(e - e_bot)).
    Returns (W_dyn [Nw, Ne, Ne] in Ha, V_bare [Ne, Ne] in Ha, diag_info dict).
    """
    Nw = len(nu_arr)
    Ne = len(e_grid_eV)
    # Use smooth q-grid up to 4*k_F_tot (covers valence and conduction!)
    kf_v = (3.0 * np.pi ** 2 * N_TOT) ** (1.0 / 3.0)
    q_max = 6.0 * kf_v
    # Log-linear grid resolving ultra-small q (carrier plasmon!) and large q
    q_lo = np.geomspace(1e-4 * KF_COND, 0.5 * KF_COND, 120)
    q_mid = np.linspace(0.5 * KF_COND, 3.0 * KF_COND, 120)[1:]
    q_hi = np.linspace(3.0 * KF_COND, q_max, 120)[1:]
    qs = np.concatenate([q_lo, q_mid, q_hi])

    # Compute eps(q, i*nu) and eps(q, 0)
    nu_with_0 = np.concatenate([[0.0], nu_arr]) if nu_arr[0] > 0 else nu_arr
    eps_all = eps_two_comp_imag(qs, nu_with_0, m_b=m_b, eps_inf=eps_inf,
                                e_gap_eV=e_gap_eV, include_local_field=include_local_field,
                                model=model, w_pc_eV=w_pc_eV)
    eps0 = eps_all[0]  # (Nq,)
    eps_nu = eps_all[1:] if nu_arr[0] > 0 else eps_all

    # Compute FS-averaged W(i*nu) with small-q lower cutoff q_min (from typical Brillouin-zone/smearing)
    # Note: on FS, q in [q_min, 2*kF_c] with q_min = smear_q / vF!
    vf_c = KF_COND / m_b
    q_min_fs = max(1e-3 * KF_COND, (smear_q_eV / HA_TO_EV) / (2.0 * vf_c))
    # Also compute bare/screened integral over [q_min, 2*kF_c]
    def avg_q(q_a, q_b, eps_mat):
        # 2D FS-like average int_{q_a}^{q_b} q dq (4pi / (q^2 * eps(q, i*nu))) / int q dq
        m = (qs >= q_a) & (qs <= q_b)
        if np.sum(m) < 2:
            # Interpolate at endpoints
            qm = np.linspace(q_a, q_b, 32)
            vals = np.empty((eps_mat.shape[0], len(qm)))
            for iw in range(eps_mat.shape[0]):
                vals[iw] = np.interp(qm, qs, 1.0 / eps_mat[iw])
            num = np.trapezoid((4.0 * np.pi / qm[None, :]) * vals, qm, axis=1)
            den = 0.5 * (q_b ** 2 - q_a ** 2)
            return num / (den * V_PRIM_BOHR3)
        qm = qs[m]
        num = np.trapezoid((4.0 * np.pi / qm[None, :]) / eps_mat[:, m], qm, axis=1)
        den = 0.5 * (q_b ** 2 - q_a ** 2)
        return num / (den * V_PRIM_BOHR3)

    w_fs_0 = avg_q(q_min_fs, 2.0 * KF_COND, eps0[None, :])[0]
    w_fs_nu = avg_q(q_min_fs, 2.0 * KF_COND, eps_nu)
    # Bare (high-frequency) limit: eps_inf for eff_ueg, 1.0 for all other models!
    eps_high = float(eps_inf) if model == "eff_ueg" else 1.0
    v_fs = avg_q(q_min_fs, 2.0 * KF_COND, np.full((1, len(qs)), eps_high))[0]
    ratio_fs = w_fs_nu / w_fs_0
    if q_mode == "fs_uniform":
        W_dyn = ratio_fs[:, None, None] * W_stat_mat_Ha[None, :, :]
        V_bare = (v_fs / w_fs_0) * W_stat_mat_Ha
    elif q_mode == "energy_dep":
        e_bot_c = -1.25 / HA_TO_EV
        e_bot_v = -12.8 / HA_TO_EV
        e_Ha = e_grid_eV / HA_TO_EV
        k_eff = np.where(e_Ha >= -2.5 / HA_TO_EV,
                         np.sqrt(2.0 * m_b * np.maximum(e_Ha - e_bot_c, 0.05 / HA_TO_EV)),
                         np.sqrt(2.0 * np.maximum(e_Ha - e_bot_v, 0.10 / HA_TO_EV)))
        W_dyn = np.empty((Nw, Ne, Ne), dtype=float)
        V_bare = np.empty((Ne, Ne), dtype=float)
        log_q = np.log(qs)
        inv_eps_all = 1.0 / eps_nu
        inv_eps0 = 1.0 / eps0
        dlogq = np.diff(log_q)
        cum0 = np.concatenate([[0.0], np.cumsum(4.0 * np.pi * 0.5 * (inv_eps0[:-1] + inv_eps0[1:]) * dlogq)])
        cumV = (4.0 * np.pi / eps_high) * (log_q - log_q[0])
        cum_nu = np.concatenate([np.zeros((Nw, 1)), np.cumsum(4.0 * np.pi * 0.5 * (inv_eps_all[:, :-1] + inv_eps_all[:, 1:]) * dlogq[None, :], axis=1)], axis=1)

        kk1 = k_eff[:, None]
        kk2 = k_eff[None, :]
        qp = np.clip(kk1 + kk2, qs[1], qs[-1])
        # Smooth C^inf cutoff hypot(|k1-k2|, q_min_fs) avoids derivative kinks at valence-conduction k-matching
        qm = np.clip(np.hypot(kk1 - kk2, q_min_fs), qs[0], qs[-2])
        qm = np.minimum(qm, qp * 0.99)
        Ip = np.interp(qp, qs, cum0)
        Im = np.interp(qm, qs, cum0)
        w0_mat = np.maximum(Ip - Im, 1e-12)
        v_mat = np.maximum(np.interp(qp, qs, cumV) - np.interp(qm, qs, cumV), 1e-12)
        V_bare = W_stat_mat_Ha * (v_mat / w0_mat)
        for iw in range(Nw):
            wi_mat = np.interp(qp, qs, cum_nu[iw]) - np.interp(qm, qs, cum_nu[iw])
            W_dyn[iw] = W_stat_mat_Ha * (wi_mat / w0_mat)
    else:
        raise ValueError(q_mode)

    # Also locate real-frequency carrier plasmon energy estimate: w_pc_eff = sqrt(wp_c^2 / eps_inf)
    wp_c_eV = np.sqrt(4.0 * np.pi * N_COND / m_b) * HA_TO_EV
    w_pc_scr_eV = wp_c_eV / np.sqrt(max(eps_inf, 1.0))
    info = {
        "model": model, "m_b": m_b, "eps_inf": eps_inf, "e_gap_eV": e_gap_eV,
        "include_local_field": include_local_field, "q_mode": q_mode,
        "rs_cond": float(RS_COND), "rs_eff": float(RS_COND * m_b / eps_inf),
        "wp_tot_eV": float(WP_TOT_HA * HA_TO_EV),
        "wp_c_bare_eV": float(wp_c_eV),
        "wp_c_screened_eV": float(w_pc_scr_eV),
        "w_fs_0_eV": float(w_fs_0 * HA_TO_EV),
        "v_fs_eV": float(v_fs * HA_TO_EV),
        "v_over_w0": float(v_fs / w_fs_0),
    }
    return W_dyn, V_bare, info
