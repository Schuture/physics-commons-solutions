"""Complete QCD/HQET/coupled-channel description of B -> D(*) eta l nu beyond D eta S-wave.

Covers:
1. Benchmark reproduction of B+ -> (D0 eta)_S l+ nu and (Ds- K+)_S l+ nu (arXiv:2605.03021).
2. B+ -> (D*0 eta)_S l+ nu and (Ds*- K+)_S l+ nu via HQSS + J^P = 1+ coupled-channel
   D*pi - D*eta - Ds*Kbar UChPT T-matrix (Du et al. 2017 [arXiv:1712.07957]), including
   exact HQSS vs O(1/m_{c,b}) BLR breaking check and cross-check vs Belle 2022 D_1'->D*pi.
3. Consistent, double-counting-free P-wave description of B+ -> (D0 eta)_P, (D*0 eta)_P,
   (Ds- K+)_P, and (Ds*- K+)_P l+ nu for q0_BW in {0.25, 0.35, 0.50} GeV:
   - Parameter-free virtual D*(2007) [J^P = 1-] tail in D0 eta / Ds- K+ / D*0 eta / Ds*- K+
     and virtual D0(1865) [J^P = 0-, orthogonal to 1-] tail in D*0 eta / Ds*- K+, with
     unified coupled-channel off-shell total widths (D pi, D* pi, D eta, D* eta, Ds K, Ds* K)
     and SU(3) + eta-eta' mixing (phi_P = 39.3 +- 3.0 deg).
   - Coherent J^P = 1- refit of virtual D*(2007) + higher vector D_1*(2600/2760) directly
     against the observed B+ -> Ds(*)- K+ l+ nu rates (including S-wave, virtual D/D* tails,
     and D_2*(2460) tail in Ds(*) K to eliminate double counting), profiling over the unknown
     D_1* amplitude and relative phase, helicity alignment, SU(3)-breaking uncertainties, and
     eta-eta' mixing, alongside an incoherent-refit + explicit interference-bound cross-check
     and a correlated 2-channel (rho = -0.69) consistency check.
4. D-wave B+ -> (D0 eta)_D, (D*0 eta)_D, (Ds- K+)_D, and (Ds*- K+)_D l+ nu via the subthreshold
   D_2*(2460) tail, anchored consistently at each q0_BW to B+ -> D_2*0 (-> D- pi+) l+ nu.
"""

import numpy as np
from scipy.integrate import quad
import constants as C
import uchpt
import hqet_formfactors as hqet


def kallen(x, y, z):
    return x * x + y * y + z * z - 2.0 * (x * y + y * z + z * x)


def blaschke_1p(q2):
    """Blaschke product for subthreshold axial-vector B_c(1+) poles (for S-wave form factor)."""
    qp2 = (C.M_BP + 0.045 + C.M_D0) ** 2
    val = 1.0
    for mp in C.M_BC_1P:
        if mp * mp < qp2:
            num = np.sqrt(qp2 - q2) - np.sqrt(qp2 - mp * mp)
            den = np.sqrt(qp2 - q2) + np.sqrt(qp2 - mp * mp)
            val *= num / den
    return val


def z_var(q2, qp2, q02=0.0):
    return (np.sqrt(qp2 - q2) - np.sqrt(qp2 - q02)) / (np.sqrt(qp2 - q2) + np.sqrt(qp2 - q02))


def blatt_weisskopf_sq(p, p0, L):
    """Blatt-Weisskopf ratio |F^(L)(p) / F^(L)(p0)|^2 with standard scale p0."""
    z = (p / p0) ** 2
    z0 = 1.0
    if L == 0:
        return 1.0
    elif L == 1:
        return (1.0 + z0) / (1.0 + z)
    elif L == 2:
        return (9.0 + 3.0 * z0 + z0 * z0) / (9.0 + 3.0 * z + z * z)
    raise ValueError(L)


def blatt_weisskopf_abs(p, q0, L):
    """Blatt-Weisskopf damping factor F^(L)(p, q0) [normalized to 1 at p=0]."""
    z = (p / q0) ** 2
    if L == 0:
        return 1.0
    elif L == 1:
        return 1.0 / np.sqrt(1.0 + z)
    elif L == 2:
        return 3.0 / np.sqrt(9.0 + 3.0 * z + z * z)
    raise ValueError(L)


def eta_octet_to_phys_ratio_sq(phi_P_deg=C.PHI_P_DEG):
    """Ratio |g_{D(*)D(*)eta} / g_{D(*)+ D(*) pi+}|^2 = cos^2(phi_P) / 2 in the quark-flavor basis.

    In exact SU(3) + OZI:
      |g(D(*)0 -> D(*)0 eta) / g(D(*)+ -> D(*)0 pi+)|^2 = cos^2(phi_P) / 2,
      |g(D(*)0 -> D(*)0 eta) / g(D(*)0 -> Ds(*)+ K-)|^2 = cos^2(phi_P) / 2,
    with identical positive amplitude sign +cos(phi_P)/sqrt(2) for any c ubar vector state
    (both D*(2007) and D_1*(2600/2760)).
    Pure octet limit: phi_P = arctan(sqrt(2)) = 54.7356 deg -> 1/6.
    Physical mixing:  phi_P = 39.3 deg -> 0.2994 (1.80x pure octet).
    """
    phi = np.radians(phi_P_deg)
    return 0.5 * (np.cos(phi) ** 2)


def continue_swave_ff(MX, MX0, f0, f0_prime):
    """High-mass continuation Eq. (18) of arXiv:2605.03021:
      f(M) = f(M0) * (M0^2 / (2 M^2)) * (1 + (M0/M)^{2 n}).
    """
    if MX <= MX0:
        return f0
    if abs(f0) < 1e-18:
        n = 0.0
    else:
        logd = MX0 * (f0_prime / f0).real
        n = float(np.clip(-logd - 2.0, 0.0, 12.0))
    ratio = MX0 / MX
    return f0 * 0.5 * (ratio ** 2) * (1.0 + ratio ** (2.0 * n))


def _integrate_2d_swave(rate_func_MX_q2, M_min, M_max, mB, nM=80, nq=24):
    """Deterministic Gauss-Legendre 2D integration over (M_X, q^2), split at thresholds."""
    xq, wq = np.polynomial.legendre.leggauss(nq)
    total = 0.0
    knots = [M_min]
    for thr in [C.M_D_AVG + C.M_ETA, C.M_DS + C.M_K_AVG, C.M_DST_AVG + C.M_ETA, C.M_DSST + C.M_K_AVG, 2.60]:
        if M_min + 1e-4 < thr < M_max - 1e-4:
            knots.append(thr)
    knots.append(M_max)
    knots = sorted(set(knots))
    for a, b in zip(knots[:-1], knots[1:]):
        half = 0.5 * (b - a)
        mid = 0.5 * (a + b)
        n_sub = max(16, int(nM * (b - a) / max(M_max - M_min, 1e-6)))
        x_s, w_s = np.polynomial.legendre.leggauss(n_sub)
        for xi, wi in zip(x_s, w_s):
            MX = mid + half * xi
            q2_max = (mB - MX) ** 2
            if q2_max <= 1e-8:
                continue
            qh = 0.5 * q2_max
            qm = 0.5 * q2_max
            s_q = 0.0
            for xj, wj in zip(xq, wq):
                q2 = qm + qh * xj
                s_q += wj * rate_func_MX_q2(MX, q2)
            total += wi * half * qh * s_q
    return total


def d2Gamma_swave_0p(MX, q2, ch_idx, params=None, a1_over_a0=0.0, MX0=2.60, n_override=None, mB=C.M_BP,
                     use_avg_masses=True, P_norm=1.0):
    """Exact 0+ S-wave d^2 Gamma(B+ -> (D Phi)_S l+ nu) / (dM_X dq^2) (Gustafson 2023 Eq. (4))."""
    channels, _ = uchpt.get_channel_spec("0_1/2", "0+", use_avg_masses=use_avg_masses)
    Mh, ml = channels[ch_idx]
    if MX <= Mh + ml or MX >= mB or q2 <= 0.0 or q2 >= (mB - MX) ** 2:
        return 0.0
    MX2 = MX * MX
    lamB = kallen(mB * mB, MX2, q2)
    lamX = kallen(MX2, Mh * Mh, ml * ml)
    if lamB <= 0.0 or lamX <= 0.0:
        return 0.0
    W = np.sqrt(lamB * lamX) / (4.0 * mB * mB * MX2)

    if MX <= MX0:
        f_val = uchpt.coupled_channel_swave_ff(MX2, spin="0+", params=params, use_avg_masses=use_avg_masses)[ch_idx]
    else:
        f0 = uchpt.coupled_channel_swave_ff(MX0 * MX0, spin="0+", params=params, use_avg_masses=use_avg_masses)[ch_idx]
        if n_override is not None:
            r = MX0 / MX
            f_val = f0 * 0.5 * r * r * (1.0 + r ** (2.0 * n_override))
        else:
            dM = 1e-4
            fp = uchpt.coupled_channel_swave_ff(MX0 * MX0, spin="0+", params=params, use_avg_masses=use_avg_masses)[ch_idx]
            fm = uchpt.coupled_channel_swave_ff((MX0 - dM) ** 2, spin="0+", params=params, use_avg_masses=use_avg_masses)[ch_idx]
            f_val = continue_swave_ff(MX, MX0, f0, (fp - fm) / dM)

    iso = np.sqrt(2.0 / 3.0) if ch_idx == 0 else 1.0
    qp2 = (mB + 0.045 + C.M_D0) ** 2
    zv = z_var(q2, qp2, 0.0)
    Pq = P_norm * (1.0 + a1_over_a0 * zv) / blaschke_1p(q2)
    f_plus = iso * f_val * Pq
    pref = (C.G_F ** 2 * C.V_CB ** 2) / ((4.0 * np.pi) ** 5) * (2.0 * MX)
    return float(pref * (W * lamB / mB) * (4.0 / 3.0) * (abs(f_plus) ** 2))


def d2Gamma_swave_1p(MX, q2, ch_idx, params=None, a1_over_a0=0.0, MX0=2.75, scale_mode="fixed",
                     mB=C.M_BP, use_avg_masses=True, P_norm=1.0, include_1m=False):
    """Exact 1+ S-wave d^2 Gamma(B+ -> (D* Phi)_S l+ nu) / (dM_X dq^2) via HQSS + 1+ UChPT."""
    channels, _ = uchpt.get_channel_spec("0_1/2", "1+", use_avg_masses=use_avg_masses)
    Mh, ml = channels[ch_idx]
    if MX <= Mh + ml or MX >= mB or q2 <= 0.0 or q2 >= (mB - MX) ** 2:
        return 0.0
    MX2 = MX * MX
    lamB = kallen(mB * mB, MX2, q2)
    lamX = kallen(MX2, Mh * Mh, ml * ml)
    if lamB <= 0.0 or lamX <= 0.0:
        return 0.0
    q_cm = np.sqrt(lamX) / (2.0 * MX)

    if MX <= MX0:
        f_val = uchpt.coupled_channel_swave_ff(MX2, spin="1+", params=params, scale_mode=scale_mode,
                                               use_avg_masses=use_avg_masses)[ch_idx]
    else:
        f0 = uchpt.coupled_channel_swave_ff(MX0 * MX0, spin="1+", params=params, scale_mode=scale_mode,
                                            use_avg_masses=use_avg_masses)[ch_idx]
        dM = 1e-4
        fp = uchpt.coupled_channel_swave_ff(MX0 * MX0, spin="1+", params=params, scale_mode=scale_mode,
                                            use_avg_masses=use_avg_masses)[ch_idx]
        fm = uchpt.coupled_channel_swave_ff((MX0 - dM) ** 2, spin="1+", params=params, scale_mode=scale_mode,
                                            use_avg_masses=use_avg_masses)[ch_idx]
        f_val = continue_swave_ff(MX, MX0, f0, (fp - fm) / dM)

    iso = np.sqrt(2.0 / 3.0) if ch_idx == 0 else 1.0
    unit_p = np.array([1.0, 0.0, 0.0]) if not include_1m else np.array([1.0, C.BLR_12_MEAN[1], C.BLR_12_MEAN[2]])
    r_01 = (
        hqet.had_tensor_q2_Mx2(q2, MX2, "D1'", mB=mB, params=unit_p, include_1m=include_1m, include_as=include_1m)
        / max(hqet.had_tensor_q2_Mx2(q2, MX2, "D0*", mB=mB, params=unit_p, include_1m=include_1m, include_as=include_1m), 1e-30)
    )
    d2_0 = (C.G_F ** 2 * C.V_CB ** 2 * (lamB ** 1.5)) / (768.0 * (np.pi ** 5) * (mB ** 3)) * q_cm
    qp2 = (mB + 0.045 + C.M_DST0) ** 2
    zv = z_var(q2, qp2, 0.0)
    Pq = P_norm * (1.0 + a1_over_a0 * zv) / blaschke_1p(q2)
    return float(d2_0 * r_01 * (abs(iso * f_val * Pq) ** 2))


# ---------------------------------------------------------------------------
# Unified virtual D*(2007) [1-], virtual D0(1865) [0-], and D2*(2460) [2+] tails
# ---------------------------------------------------------------------------

def _g1_sq_eff(q0_bw):
    """Coupling squared g_1^2 / |F^(1)(q_pi_os, q0_bw)|^2 anchored to PDG Gamma(D*+ -> D0 pi+)."""
    q_pi_os = np.sqrt(kallen(C.M_DSTP ** 2, C.M_D0 ** 2, C.M_PIP ** 2)) / (2.0 * C.M_DSTP)
    gam_pip_os = C.GAMMA_DSTP * C.BR_DSTP_D0PIP
    g1_sq = gam_pip_os * 6.0 * np.pi * (C.M_DSTP ** 2) / (q_pi_os ** 3)
    bw_pi_os = blatt_weisskopf_abs(q_pi_os, q0_bw, 1) ** 2
    return g1_sq / bw_pi_os


def _pwave_partial_width(MX, Mh, ml, mult, g_sq_eff, q0_bw):
    if MX <= Mh + ml:
        return 0.0
    MX2 = MX * MX
    q = np.sqrt(kallen(MX2, Mh * Mh, ml * ml)) / (2.0 * MX)
    bw = blatt_weisskopf_abs(q, q0_bw, 1) ** 2
    return mult * g_sq_eff * (q ** 3) * bw / (6.0 * np.pi * MX2)


def gamma_Dstar0_total(MX, q0_bw=0.50, phi_P_deg=C.PHI_P_DEG):
    """Unified coupled-channel off-shell total width of virtual D*0(M_X) [J^P = 1-].

    Includes all open P-wave two-body channels:
      D pi (1.5 x 1), D* pi (1.5 x 2), D eta (mix x 1), D* eta (mix x 2),
      Ds K (1 x 1), Ds* K (1 x 2).
    """
    g1_eff = _g1_sq_eff(q0_bw)
    mix = eta_octet_to_phys_ratio_sq(phi_P_deg)
    return (
        _pwave_partial_width(MX, C.M_DP, C.M_PIP, 1.5, g1_eff, q0_bw)
        + _pwave_partial_width(MX, C.M_DSTP, C.M_PIP, 3.0, g1_eff, q0_bw)
        + _pwave_partial_width(MX, C.M_D0, C.M_ETA, mix, g1_eff, q0_bw)
        + _pwave_partial_width(MX, C.M_DST0, C.M_ETA, 2.0 * mix, g1_eff, q0_bw)
        + _pwave_partial_width(MX, C.M_DS, C.M_KP, 1.0, g1_eff, q0_bw)
        + _pwave_partial_width(MX, C.M_DSST, C.M_KP, 2.0, g1_eff, q0_bw)
    )


def gamma_D0_total(MX, q0_bw=0.50, phi_P_deg=C.PHI_P_DEG):
    """Unified coupled-channel off-shell total width of virtual D0(M_X) [J^P = 0-].

    Includes all open P-wave two-body channels:
      D* pi (1.5 x 3), D* eta (mix x 3), Ds* K (1 x 3).
    """
    g1_eff = _g1_sq_eff(q0_bw)
    mix = eta_octet_to_phys_ratio_sq(phi_P_deg)
    return (
        _pwave_partial_width(MX, C.M_DSTP, C.M_PIP, 4.5, g1_eff, q0_bw)
        + _pwave_partial_width(MX, C.M_DST0, C.M_ETA, 3.0 * mix, g1_eff, q0_bw)
        + _pwave_partial_width(MX, C.M_DSST, C.M_KP, 3.0, g1_eff, q0_bw)
    )


def _channel_1m_spec(channel, phi_P_deg=C.PHI_P_DEG):
    mix = eta_octet_to_phys_ratio_sq(phi_P_deg)
    if channel == "Deta":
        return C.M_D0, C.M_ETA, 1.0 * mix
    elif channel == "DsK":
        return C.M_DS, C.M_KP, 1.0
    elif channel == "Dsteta":
        return C.M_DST0, C.M_ETA, 2.0 * mix
    elif channel == "DssK":
        return C.M_DSST, C.M_KP, 2.0
    elif channel == "Dpi":
        return C.M_DP, C.M_PIP, 1.0
    raise ValueError(f"Unknown 1- channel: {channel}")


def d2Gamma_Dstar_tail_channel(MX, q2, channel="Deta", phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.50):
    """Parameter-free J^P = 1- virtual D*0(2007) tail for Deta, DsK, Dsteta, DssK, or Dpi."""
    Mf, ml, mult = _channel_1m_spec(channel, phi_P_deg)
    if MX <= Mf + ml or MX >= mB or q2 <= 0.0 or q2 >= (mB - MX) ** 2:
        return 0.0
    MX2 = MX * MX
    w = (mB * mB + MX2 - q2) / (2.0 * mB * MX)
    if w <= 1.0:
        return 0.0
    g1_eff = _g1_sq_eff(q0_bw)
    gam_f = _pwave_partial_width(MX, Mf, ml, mult, g1_eff, q0_bw)
    gam_tot = gamma_Dstar0_total(MX, q0_bw=q0_bw, phi_P_deg=phi_P_deg)
    dG_dq2 = hqet.dGamma_dw_Dstar_SM(w, mB=mB, mX=MX) / (2.0 * mB * MX)
    spec = (MX * gam_f / np.pi) / ((MX2 - C.M_DST0 ** 2) ** 2 + (C.M_DST0 * gam_tot) ** 2)
    return float((2.0 * MX) * spec * dG_dq2)


def d2Gamma_D0_tail_channel(MX, q2, channel="Dsteta", phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.50):
    """Parameter-free J^P = 0- virtual D0(1865) tail for Dsteta or DssK (orthogonal to J^P = 1-)."""
    mix = eta_octet_to_phys_ratio_sq(phi_P_deg)
    if channel == "Dsteta":
        Mf, ml, mult = C.M_DST0, C.M_ETA, 3.0 * mix
    elif channel == "DssK":
        Mf, ml, mult = C.M_DSST, C.M_KP, 3.0
    else:
        raise ValueError(f"Virtual D0(0-) does not couple to {channel}")
    if MX <= Mf + ml or MX >= mB or q2 <= 0.0 or q2 >= (mB - MX) ** 2:
        return 0.0
    MX2 = MX * MX
    w = (mB * mB + MX2 - q2) / (2.0 * mB * MX)
    if w <= 1.0:
        return 0.0
    g1_eff = _g1_sq_eff(q0_bw)
    gam_f = _pwave_partial_width(MX, Mf, ml, mult, g1_eff, q0_bw)
    gam_tot = gamma_D0_total(MX, q0_bw=q0_bw, phi_P_deg=phi_P_deg)
    dG_dq2 = hqet.dGamma_dw_D_SM(w, mB=mB, mX=MX) / (2.0 * mB * MX)
    spec = (MX * gam_f / np.pi) / ((MX2 - C.M_D0 ** 2) ** 2 + (C.M_D0 * gam_tot) ** 2)
    return float((2.0 * MX) * spec * dG_dq2)


def d2Gamma_Dstar_tail_Deta(MX, q2, phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.50):
    """Wrapper for J^P = 1- virtual D*0(2007) tail in B+ -> (D0 eta)_P l+ nu."""
    return d2Gamma_Dstar_tail_channel(MX, q2, "Deta", phi_P_deg=phi_P_deg, mB=mB, q0_bw=q0_bw)


def d2Gamma_DDstar_tail_Dsteta(MX, q2, phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.50):
    """Sum of orthogonal J^P = 0- virtual D0 and J^P = 1- virtual D*0 tails in (D*0 eta)_P."""
    return (
        d2Gamma_D0_tail_channel(MX, q2, "Dsteta", phi_P_deg=phi_P_deg, mB=mB, q0_bw=q0_bw)
        + d2Gamma_Dstar_tail_channel(MX, q2, "Dsteta", phi_P_deg=phi_P_deg, mB=mB, q0_bw=q0_bw)
    )


def d2_norm_factor(q0_bw=0.50, mB=C.M_BP):
    """Consistent D2*(2460) HQSS Dpi/D*pi split and normalization to arXiv:2605.03021 BF(D2*0->D-pi+) = 1.71e-3."""
    tau_bp = C.TAU_BP / C.HBAR_GEV_S
    M_R = C.M_D2_2460
    q_D = np.sqrt(kallen(M_R ** 2, C.M_DP ** 2, C.M_PIP ** 2)) / (2.0 * M_R)
    q_Ds = np.sqrt(kallen(M_R ** 2, C.M_DSTP ** 2, C.M_PIP ** 2)) / (2.0 * M_R)
    r_DDs = (2.0 / 3.0) * (C.M_DP / C.M_DSTP) * ((q_D / q_Ds) ** 5) * (
        blatt_weisskopf_abs(q_D, q0_bw, 2) / blatt_weisskopf_abs(q_Ds, q0_bw, 2)
    ) ** 2
    br_D2_Dmpip = (2.0 / 3.0) * r_DDs / (1.0 + r_DDs)
    bf_D2_raw = hqet.gamma_Dss("D2*", mB=mB) * tau_bp * br_D2_Dmpip
    norm_D2 = C.EXP["BF_BP_D2_Dpi_2605"][0] / bf_D2_raw
    return float(norm_D2), float(br_D2_Dmpip), float(r_DDs)


def d2Gamma_D2_tail_channel(MX, q2, channel="Deta", phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.50):
    """Parameter-free J^P = 2+ D-wave D2*(2460) tail for Deta, DsK, Dsteta, or DssK (unnormalized)."""
    M_R = C.M_D2_2460
    G_R = C.GAMMA_D2_2460
    mix = eta_octet_to_phys_ratio_sq(phi_P_deg)
    if channel == "Deta":
        Mf, ml, final, coup = C.M_D0, C.M_ETA, "D", mix
    elif channel == "DsK":
        Mf, ml, final, coup = C.M_DS, C.M_KP, "D", 1.0
    elif channel == "Dsteta":
        Mf, ml, final, coup = C.M_DST0, C.M_ETA, "D*", mix
    elif channel == "DssK":
        Mf, ml, final, coup = C.M_DSST, C.M_KP, "D*", 1.0
    else:
        raise ValueError(f"Unknown D2* channel: {channel}")

    if MX <= Mf + ml or MX >= mB or q2 <= 0.0 or q2 >= (mB - MX) ** 2:
        return 0.0
    MX2 = MX * MX
    w = (mB * mB + MX2 - q2) / (2.0 * mB * MX)
    if w <= 1.0:
        return 0.0

    q_pi_D_os = np.sqrt(kallen(M_R ** 2, C.M_DP ** 2, C.M_PIP ** 2)) / (2.0 * M_R)
    q_pi_Ds_os = np.sqrt(kallen(M_R ** 2, C.M_DSTP ** 2, C.M_PIP ** 2)) / (2.0 * M_R)
    bw_D_os = blatt_weisskopf_abs(q_pi_D_os, q0_bw, 2)
    bw_Ds_os = blatt_weisskopf_abs(q_pi_Ds_os, q0_bw, 2)
    r_DDs = (2.0 / 3.0) * (C.M_DP / C.M_DSTP) * ((q_pi_D_os / q_pi_Ds_os) ** 5) * ((bw_D_os / bw_Ds_os) ** 2)
    gam_DmPip_os = G_R * (r_DDs / (1.0 + r_DDs)) * (2.0 / 3.0)
    gam_DsmPip_os = G_R * (1.0 / (1.0 + r_DDs)) * (2.0 / 3.0)

    def _dw(M_h, m_l, is_D, c_mult):
        if MX <= M_h + m_l:
            return 0.0
        q = np.sqrt(kallen(MX2, M_h * M_h, m_l * m_l)) / (2.0 * MX)
        if is_D:
            bw_rat = (blatt_weisskopf_abs(q, q0_bw, 2) / bw_D_os) ** 2
            return gam_DmPip_os * c_mult * (M_h / C.M_DP) * ((q / q_pi_D_os) ** 5) * bw_rat * ((M_R / MX) ** 2)
        else:
            bw_rat = (blatt_weisskopf_abs(q, q0_bw, 2) / bw_Ds_os) ** 2
            return gam_DsmPip_os * c_mult * (M_h / C.M_DSTP) * ((q / q_pi_Ds_os) ** 5) * bw_rat * ((M_R / MX) ** 2)

    gam_f = _dw(Mf, ml, final == "D", coup)
    g_tot = (
        _dw(C.M_DP, C.M_PIP, True, 1.5)
        + _dw(C.M_DSTP, C.M_PIP, False, 1.5)
        + _dw(C.M_D0, C.M_ETA, True, mix)
        + _dw(C.M_DST0, C.M_ETA, False, mix)
        + _dw(C.M_DS, C.M_KP, True, 1.0)
        + _dw(C.M_DSST, C.M_KP, False, 1.0)
    )
    dG_dq2 = hqet.dGamma_dw_Dss(w, "D2*", mB=mB, mX=MX) / (2.0 * mB * MX)
    spec = (MX * gam_f / np.pi) / ((MX2 - M_R ** 2) ** 2 + (M_R * g_tot) ** 2)
    return float((2.0 * MX) * spec * dG_dq2)


def d2Gamma_D2_tail_Deta(MX, q2, final="D", phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.50):
    """Wrapper for J^P = 2+ D2*(2460) tail in (D0 eta)_D or (D*0 eta)_D."""
    return d2Gamma_D2_tail_channel(MX, q2, "Deta" if final == "D" else "Dsteta",
                                   phi_P_deg=phi_P_deg, mB=mB, q0_bw=q0_bw)


# ---------------------------------------------------------------------------
# Coherent J^P = 1- amplitude overlap (virtual D*0 + D_1*(2600/2760))
# ---------------------------------------------------------------------------

def coherent_1m_integrals(channel, M_R, G_R, q0_bw=0.50, phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, nM=64, nq=20):
    """Compute exact (I_D*, I_D1*, I_int) coherent J^P = 1- branching-fraction integrals.

    For a coherent J^P = 1- amplitude A_{1-}(M_X, q^2) = A_{D*}(M_X, q^2) + c e^{i delta} A_{D1*}(M_X, q^2)
    with aligned 1- weak helicity structure (exact for 2^3S_1 in HQSS; scaled by eta_hel in [0, 1] in general):
      BF_{1-}(|c|, delta) = I_D* + |c|^2 I_D1* + 2 |c| eta_hel Re[e^{i delta} I_int].
    Returns (I_ds, I_d1, I_int) where I_ds and I_d1 are real positive and I_int is complex,
    satisfying Cauchy-Schwarz |I_int| <= sqrt(I_ds * I_d1).
    """
    tau_bp = C.TAU_BP / C.HBAR_GEV_S
    Mf, ml, mult = _channel_1m_spec(channel, phi_P_deg)
    g1_eff = _g1_sq_eff(q0_bw)
    M_min = Mf + ml + 1e-4
    M_max = mB - 0.01

    knots = [M_min, M_max]
    for pt in [M_R - G_R, M_R, M_R + G_R]:
        if M_min + 1e-4 < pt < M_max - 1e-4:
            knots.append(pt)
    knots = sorted(set(knots))
    xq, wq = np.polynomial.legendre.leggauss(nq)

    I_ds = 0.0
    I_d1 = 0.0
    I_int = 0.0 + 0.0j
    for a, b in zip(knots[:-1], knots[1:]):
        n_sub = max(16, int(nM * (b - a) / max(M_max - M_min, 1e-6)))
        xs, ws = np.polynomial.legendre.leggauss(n_sub)
        half = 0.5 * (b - a)
        mid = 0.5 * (a + b)
        for xi, wi in zip(xs, ws):
            MX = mid + half * xi
            MX2 = MX * MX
            q2_max = (mB - MX) ** 2
            if q2_max <= 1e-8:
                continue
            gam_f = _pwave_partial_width(MX, Mf, ml, mult, g1_eff, q0_bw)
            gtot_ds = gamma_Dstar0_total(MX, q0_bw=q0_bw, phi_P_deg=phi_P_deg)
            P_ds = 1.0 / (MX2 - C.M_DST0 ** 2 + 1j * C.M_DST0 * gtot_ds)
            P_d1 = 1.0 / (MX2 - M_R ** 2 + 1j * M_R * G_R)

            qh = 0.5 * q2_max
            qm = 0.5 * q2_max
            int_q = 0.0
            for xj, wj in zip(xq, wq):
                q2 = qm + qh * xj
                w = (mB * mB + MX2 - q2) / (2.0 * mB * MX)
                if w > 1.0:
                    int_q += wj * hqet.dGamma_dw_Dstar_SM(w, mB=mB, mX=MX) / (2.0 * mB * MX)
            int_q *= qh

            common = (2.0 * MX) * (MX / np.pi) * gam_f * int_q * tau_bp
            w_m = wi * half
            I_ds += w_m * common * (abs(P_ds) ** 2)
            I_d1 += w_m * common * (abs(P_d1) ** 2)
            I_int += w_m * common * (np.conj(P_ds) * P_d1)

    return float(I_ds), float(I_d1), complex(I_int)


def d1star_eta_over_dsk_ratio(M_R, G_R, final="D", phi_P_deg=C.PHI_P_DEG, q0_bw=0.50, mB=C.M_BP, nM=48, nq=16):
    """Exact semileptonic phase-space + BW ratio BF(B+ -> D1*(-> D(*)0 eta) l+ nu) / BF(B+ -> D1*(-> Ds(*)- K+) l+ nu)."""
    ch_e = "Deta" if final == "D" else "Dsteta"
    ch_k = "DsK" if final == "D" else "DssK"
    _, id1_e, _ = coherent_1m_integrals(ch_e, M_R, G_R, q0_bw=q0_bw, phi_P_deg=phi_P_deg, mB=mB, nM=nM, nq=nq)
    _, id1_k, _ = coherent_1m_integrals(ch_k, M_R, G_R, q0_bw=q0_bw, phi_P_deg=phi_P_deg, mB=mB, nM=nM, nq=nq)
    return float(id1_e / id1_k)


def _profile_1m_refit_single(mode, q0_bw, S_k_m, S_k_s, S_e_m, S_e_s,
                             D0_k, D0_e, D2_k, D2_e, ints_2600, ints_2760,
                             include_D2_in_K=True):
    """Exact profile-likelihood refit of the J^P = 1- (D* + D_1*) amplitude against Ds(*)- K+.

    Profiles over:
      - |c| (standalone B(D1* -> Ds(*) K) in [0, 10e-4], verified unconstrained well before upper edge),
      - unknown relative phase delta in [-pi, pi),
      - helicity-alignment factor eta_hel in {0.0, 0.5, 1.0} (0 = incoherent, 1 = maximal 2S HQSS coherence),
      - SU(3)-breaking amplitude scale xi_K = 1 +- 0.15 (~30% rate) on virtual D/D* tails in Ds(*) K,
      - SU(3)-breaking amplitude scales xi_eta (8.5% for D eta, 11% for D* eta), xi_D1* (15%),
        eta-eta' mixing angle phi_P = 39.3 +- 3.0 deg (4.5% coherent amp), and complex SU(3) phase
        difference Delta_delta = 0 +- 20 deg between Ds(*) K and D(*) eta.
    Returns both the coherent profile-likelihood results and the incoherent-refit + explicit
    interference-bound cross-check.
    """
    if mode == "D":
        obs_m, obs_s = C.EXP["BF_BP_DsK"]
        D2_erel = 0.25
        sig_xie = 0.085   # ~17% rate (covers 15% SU(3) on D*->D eta)
    else:
        obs_m, obs_s = C.EXP["BF_BP_DssK"]
        D2_erel = 0.30
        sig_xie = 0.110   # ~22% rate (covers 20% SU(3)/HQSS on D/D*->D* eta)

    D2_k_eff = D2_k if include_D2_in_K else 0.0
    sig_other = float(np.sqrt(obs_s ** 2 + S_k_s ** 2 + (0.30 * D2_k_eff) ** 2))

    rel_phi_amp = float(np.tan(np.radians(C.PHI_P_DEG)) * np.radians(C.PHI_P_ERR_DEG))
    # Fixed grids (deterministic, zero MC noise, fast vectorized numpy)
    B_d1_grid = np.linspace(0.0, 10.0e-4, 101)
    del_grid = np.linspace(-np.pi, np.pi, 73)[:-1]
    xi_grid = np.linspace(0.55, 1.45, 37)
    dd_grid_deg = np.linspace(-25.0, 25.0, 11)

    res_details = {}
    P_coh_lo_all, P_coh_hi_all = 1e9, -1e9
    P_coh_best_list = []
    P_incoh_lo_all, P_incoh_hi_all = 1e9, -1e9
    P_incoh_best_list = []
    chi2_noD1_val = None
    chi2_min_list = []

    for label, (tup_k, tup_e) in [("D1*(2600)", ints_2600), ("D1*(2760)", ints_2760)]:
        Ids_k, Id1_k, Iin_k = tup_k
        Ids_e, Id1_e, Iin_e = tup_e
        kappa_k = abs(Iin_k) / np.sqrt(Ids_k * Id1_k)
        kappa_e = abs(Iin_e) / np.sqrt(Ids_e * Id1_e)
        phi0_k_deg = float(np.degrees(np.angle(Iin_k)))
        phi0_e_deg = float(np.degrees(np.angle(Iin_e)))
        R_e_k = Id1_e / Id1_k

        # Incoherent residual in Ds(*) K (correlated 30% SU(3) error on virtual D0 + D*0 tails)
        sig_incoh_k = float(np.sqrt(obs_s ** 2 + S_k_s ** 2 + (0.30 * (Ids_k + D0_k)) ** 2 + (0.30 * D2_k_eff) ** 2))
        resid_k = obs_m - (S_k_m + D0_k + Ids_k + D2_k_eff)
        chi2_noD1_incoh = (max(0.0, -resid_k) / sig_incoh_k) ** 2
        bd1_k_best_incoh = max(0.0, resid_k)
        bd1_k_lo_incoh = max(0.0, resid_k - sig_incoh_k * np.sqrt(chi2_noD1_incoh + 1.0))
        bd1_k_hi_incoh = max(0.0, resid_k + sig_incoh_k * np.sqrt(chi2_noD1_incoh + 1.0))
        bd1_e_best_incoh = bd1_k_best_incoh * R_e_k
        bd1_e_hi_incoh = bd1_k_hi_incoh * R_e_k
        # Explicit maximum interference amplitude at the +1 sigma incoherent D1* edge
        max_int_at_hi_incoh = 2.0 * kappa_e * np.sqrt(Ids_e * bd1_e_hi_incoh)

        # Profile likelihood scan over (|c|, delta)
        c_grid = np.sqrt(B_d1_grid / Id1_k)
        C2, D2 = np.meshgrid(c_grid, del_grid, indexing="ij")
        re_k = np.real(np.exp(1j * D2) * Iin_k)

        sub_out = {}
        for eta_hel, etag in [(1.0, "coherent_eta1"), (0.5, "coherent_eta0p5"), (0.0, "incoherent_eta0")]:
            best_chi2 = np.full(C2.shape, 1e9)
            best_xi = np.ones(C2.shape)
            for xi in xi_grid:
                Bk = S_k_m + D2_k_eff + (xi ** 2) * (Ids_k + D0_k) + (C2 ** 2) * Id1_k + 2.0 * eta_hel * xi * C2 * re_k
                c2 = ((Bk - obs_m) / sig_other) ** 2 + ((xi - 1.0) / 0.15) ** 2
                m_up = c2 < best_chi2
                best_chi2[m_up] = c2[m_up]
                best_xi[m_up] = xi

            c2_min = float(np.min(best_chi2))
            c2_0 = float(best_chi2[0, 0])
            dchi2 = best_chi2 - c2_min
            bi, bj = np.unravel_index(np.argmin(best_chi2), best_chi2.shape)
            re_e0 = float(np.real(np.exp(1j * D2[bi, bj]) * Iin_e))
            P_best = float(D0_e + Ids_e + (C2[bi, bj] ** 2) * Id1_e + 2.0 * eta_hel * C2[bi, bj] * re_e0)

            lo_e, hi_e = 1e9, -1e9
            dd_vals = dd_grid_deg if eta_hel > 0.0 else [0.0]
            for dd_deg in dd_vals:
                pen_dd = (dd_deg / 20.0) ** 2
                rem2 = 1.0 - dchi2 - pen_dd
                m2 = rem2 >= 0.0
                if not np.any(m2):
                    continue
                re_e = np.real(np.exp(1j * (D2 + np.radians(dd_deg))) * Iin_e)
                BP_e = D0_e + Ids_e + (C2 ** 2) * Id1_e + 2.0 * eta_hel * C2 * re_e
                dBP_dxie = 2.0 * (D0_e + Ids_e) + 2.0 * eta_hel * C2 * re_e
                dBP_dxid1 = 2.0 * (C2 ** 2) * Id1_e + 2.0 * eta_hel * C2 * re_e
                dBP_dphi = 2.0 * BP_e * rel_phi_amp
                sig_tr = np.sqrt((dBP_dxie * sig_xie) ** 2 + (dBP_dxid1 * 0.15) ** 2 + dBP_dphi ** 2)
                rem = np.sqrt(rem2[m2])
                lo_e = min(lo_e, float(np.min(BP_e[m2] - sig_tr[m2] * rem)))
                hi_e = max(hi_e, float(np.max(BP_e[m2] + sig_tr[m2] * rem)))

            max_Bd1_1sig = float(np.max(B_d1_grid[np.any(dchi2 <= 1.0, axis=1)]))
            sub_out[etag] = {
                "chi2_noD1": c2_0,
                "chi2_min": c2_min,
                "best_B_D1_K": float(B_d1_grid[bi]),
                "best_delta_deg": float(np.degrees(del_grid[bj])),
                "best_xi_K": float(best_xi[bi, bj]),
                "max_B_D1_K_1sig": max_Bd1_1sig,
                "P_eta_best": P_best,
                "P_eta_1sig_lo": lo_e,
                "P_eta_1sig_hi": hi_e,
            }
            if chi2_noD1_val is None:
                chi2_noD1_val = c2_0
            if eta_hel == 1.0:
                P_coh_best_list.append(P_best)
                chi2_min_list.append(c2_min)
            if eta_hel == 0.0:
                P_incoh_best_list.append(P_best)
                P_incoh_lo_all = min(P_incoh_lo_all, lo_e)
                P_incoh_hi_all = max(P_incoh_hi_all, hi_e)
            P_coh_lo_all = min(P_coh_lo_all, lo_e)
            P_coh_hi_all = max(P_coh_hi_all, hi_e)

        res_details[label] = {
            "I_Dstar_K": Ids_k,
            "I_Dstar_eta": Ids_e,
            "I_D1_unit_K": Id1_k,
            "I_D1_unit_eta": Id1_e,
            "ratio_D1_eta_over_K": R_e_k,
            "kappa_K": float(kappa_k),
            "kappa_eta": float(kappa_e),
            "phi0_K_deg": phi0_k_deg,
            "phi0_eta_deg": phi0_e_deg,
            "incoherent_residual_K": float(resid_k),
            "incoherent_sigma_K": sig_incoh_k,
            "incoherent_B_D1_K_best": float(bd1_k_best_incoh),
            "incoherent_B_D1_K_1sig": [float(bd1_k_lo_incoh), float(bd1_k_hi_incoh)],
            "incoherent_B_D1_eta_best": float(bd1_e_best_incoh),
            "incoherent_B_D1_eta_1sig_hi": float(bd1_e_hi_incoh),
            "max_interference_at_incoh_hi": float(max_int_at_hi_incoh),
            "profile": sub_out,
        }

    # Combine envelope over D1*(2600/2760) and eta_hel in [0, 1]
    P_coh_mid = 0.5 * (P_coh_lo_all + P_coh_hi_all)
    P_coh_err = 0.5 * (P_coh_hi_all - P_coh_lo_all)
    P_coh_best = float(np.mean(P_coh_best_list))

    P_incoh_mid = 0.5 * (P_incoh_lo_all + P_incoh_hi_all)
    P_incoh_err = 0.5 * (P_incoh_hi_all - P_incoh_lo_all)

    # S + P + D totals at this q0 (different J^P partial waves are strictly orthogonal after angular integration)
    PD_lo = P_coh_lo_all + D2_e - D2_erel * D2_e
    # Proper quadrature for D2* error + P_coh error:
    err_D2_e = D2_erel * D2_e
    tot_coh_mid = S_e_m + P_coh_mid + D2_e
    tot_coh_err = float(np.sqrt(S_e_s ** 2 + P_coh_err ** 2 + err_D2_e ** 2))
    tot_coh_best = S_e_m + P_coh_best + D2_e
    tot_coh_err_lo = float(np.sqrt(S_e_s ** 2 + (P_coh_best - P_coh_lo_all) ** 2 + err_D2_e ** 2))
    tot_coh_err_hi = float(np.sqrt(S_e_s ** 2 + (P_coh_hi_all - P_coh_best) ** 2 + err_D2_e ** 2))

    tot_incoh_mid = S_e_m + P_incoh_mid + D2_e
    tot_incoh_err = float(np.sqrt(S_e_s ** 2 + P_incoh_err ** 2 + err_D2_e ** 2))

    return {
        "q0_bw": q0_bw,
        "include_D2_in_K": include_D2_in_K,
        "DsK_budget_noD1": {
            "S_wave": float(S_k_m),
            "D0_tail_0m": float(D0_k),
            "Dstar_tail_1m": float(ints_2600[0][0]),
            "D2_tail_2p": float(D2_k_eff),
            "sum_noD1": float(S_k_m + D0_k + ints_2600[0][0] + D2_k_eff),
            "obs": float(obs_m),
            "obs_err": float(obs_s),
            "residual_obs_minus_noD1": float(obs_m - (S_k_m + D0_k + ints_2600[0][0] + D2_k_eff)),
            "chi2_noD1": float(chi2_noD1_val),
            "chi2_min_coherent": float(min(chi2_min_list)),
        },
        "Deta_components": {
            "S_wave": float(S_e_m),
            "S_wave_err": float(S_e_s),
            "D0_tail_0m": float(D0_e),
            "Dstar_tail_1m": float(ints_2600[1][0]),
            "virtual_P_tail_total": float(D0_e + ints_2600[1][0]),
            "D2_tail_2p": float(D2_e),
            "D2_tail_err": float(err_D2_e),
        },
        "P_coherent_total": {
            "best": P_coh_best,
            "1sig_interval": [float(P_coh_lo_all), float(P_coh_hi_all)],
            "mid": float(P_coh_mid),
            "err": float(P_coh_err),
        },
        "P_incoherent_profile": {
            "best": float(np.mean(P_incoh_best_list)),
            "1sig_interval": [float(P_incoh_lo_all), float(P_incoh_hi_all)],
            "mid": float(P_incoh_mid),
            "err": float(P_incoh_err),
        },
        "Total_coherent": {
            "BF_mid": float(tot_coh_mid),
            "err_sym": tot_coh_err,
            "BF_best": float(tot_coh_best),
            "err_lo": tot_coh_err_lo,
            "err_hi": tot_coh_err_hi,
        },
        "Total_incoherent_no_int": {
            "BF_mid": float(tot_incoh_mid),
            "err_sym": tot_incoh_err,
        },
        "resonances": res_details,
    }


def _joint_2ch_check(q0_bw, S_k_vec, S_k_err_vec, D0_k, D0_e, D2_k_vec,
                     ints_2600_D, ints_2600_Ds):
    """Joint 2-channel consistency check for (Ds- K+, Ds*- K+) with experimental rho = -0.69."""
    obs = np.array([C.EXP["BF_BP_DsK"][0], C.EXP["BF_BP_DssK"][0]])
    s_obs = np.array([C.EXP["BF_BP_DsK"][1], C.EXP["BF_BP_DssK"][1]])
    rho = C.EXP["BF_BP_DsK_DssK_corr"]
    cov_obs = np.array([[s_obs[0] ** 2, rho * s_obs[0] * s_obs[1]],
                        [rho * s_obs[0] * s_obs[1], s_obs[1] ** 2]])

    (Ids_dk, Id1_dk, Iin_dk), (Ids_de, Id1_de, Iin_de) = ints_2600_D
    (Ids_sk, Id1_sk, Iin_sk), (Ids_se, Id1_se, Iin_se) = ints_2600_Ds

    # 1. No-D1* joint chi2 (2 dof), with correlated 30% SU(3) breaking on Ds(*)K tails
    pred_noD1 = np.array([S_k_vec[0] + Ids_dk + D2_k_vec[0],
                          S_k_vec[1] + D0_k + Ids_sk + D2_k_vec[1]])
    t_su3 = np.array([0.30 * (Ids_dk + D2_k_vec[0]), 0.30 * (D0_k + Ids_sk + D2_k_vec[1])])
    cov_tot_corr = cov_obs + np.diag(S_k_err_vec ** 2) + np.outer(t_su3, t_su3)
    chi2_noD1_corr = float((pred_noD1 - obs) @ np.linalg.inv(cov_tot_corr) @ (pred_noD1 - obs))

    # ChPT (f_pi / f_K)^2 = 0.701 SU(3)-breaking benchmark (f_pi=130.4 MeV, f_K=155.7 MeV)
    fpi_over_fK_sq = (130.4 / 155.7) ** 2
    pred_noD1_fK = np.array([S_k_vec[0] + fpi_over_fK_sq * (Ids_dk + D2_k_vec[0]),
                             S_k_vec[1] + fpi_over_fK_sq * (D0_k + Ids_sk + D2_k_vec[1])])
    chi2_noD1_fK = float((pred_noD1_fK - obs) @ np.linalg.inv(cov_obs + np.diag(S_k_err_vec ** 2)) @ (pred_noD1_fK - obs))

    # 2. HQSS-linked (c_* = c, delta_* = delta) coherent 2-channel fit
    cov_other = cov_obs + np.diag(S_k_err_vec ** 2 + (0.30 * D2_k_vec) ** 2)
    inv_cov = np.linalg.inv(cov_other)
    B_d1_grid = np.linspace(0.0, 8.0e-4, 81)
    c_grid = np.sqrt(B_d1_grid / Id1_dk)
    del_grid = np.linspace(-np.pi, np.pi, 73)[:-1]
    C2, D2 = np.meshgrid(c_grid, del_grid, indexing="ij")
    rk1 = np.real(np.exp(1j * D2) * Iin_dk)
    rk2 = np.real(np.exp(1j * D2) * Iin_sk)
    re1 = np.real(np.exp(1j * D2) * Iin_de)
    re2 = np.real(np.exp(1j * D2) * Iin_se)

    best_chi2 = np.full(C2.shape, 1e9)
    for xi in np.linspace(0.55, 1.45, 37):
        d1 = S_k_vec[0] + D2_k_vec[0] + (xi ** 2) * Ids_dk + (C2 ** 2) * Id1_dk + 2.0 * xi * C2 * rk1 - obs[0]
        d2 = S_k_vec[1] + D2_k_vec[1] + (xi ** 2) * (Ids_sk + D0_k) + (C2 ** 2) * Id1_sk + 2.0 * xi * C2 * rk2 - obs[1]
        c2 = inv_cov[0, 0] * d1 * d1 + 2.0 * inv_cov[0, 1] * d1 * d2 + inv_cov[1, 1] * d2 * d2 + ((xi - 1.0) / 0.15) ** 2
        best_chi2 = np.minimum(best_chi2, c2)

    c2_min = float(np.min(best_chi2))
    mask = best_chi2 <= c2_min + 1.0
    P1 = Ids_de + (C2 ** 2) * Id1_de + 2.0 * C2 * re1
    P2 = D0_e + Ids_se + (C2 ** 2) * Id1_se + 2.0 * C2 * re2
    Psum = P1 + P2
    bi, bj = np.unravel_index(np.argmin(best_chi2), best_chi2.shape)
    return {
        "obs_sum_DsK_DssK": float(np.sum(obs)),
        "obs_sum_err": float(np.sqrt(np.sum(cov_obs))),
        "pred_noD1_DsK_DssK": pred_noD1.tolist(),
        "pred_noD1_sum": float(np.sum(pred_noD1)),
        "chi2_noD1_2dof_corrSU3": chi2_noD1_corr,
        "fpi_over_fK_sq": float(fpi_over_fK_sq),
        "pred_noD1_fK_DsK_DssK": pred_noD1_fK.tolist(),
        "chi2_noD1_fK_2dof": chi2_noD1_fK,
        "joint_coherent_chi2_noD1": float(best_chi2[0, 0]),
        "joint_coherent_chi2_min": c2_min,
        "joint_P_Deta_best": float(P1[bi, bj]),
        "joint_P_Deta_1sig": [float(np.min(P1[mask])), float(np.max(P1[mask]))],
        "joint_P_Dsteta_best": float(P2[bi, bj]),
        "joint_P_Dsteta_1sig": [float(np.min(P2[mask])), float(np.max(P2[mask]))],
        "joint_P_sum_best": float(Psum[bi, bj]),
        "joint_P_sum_1sig": [float(np.min(Psum[mask])), float(np.max(Psum[mask]))],
    }


def compute_all_d_eta(nM=64, nq=20, n_mc=60):
    """Run complete B+ -> D(*) eta l+ nu and Ds(*) K l+ nu calculation with consistent P-wave refit."""
    tau_bp = C.TAU_BP / C.HBAR_GEV_S
    mB = C.M_BP

    # 1. Anchor P_norm of 0+ S-wave to arXiv:2605.03021 BF(B+ -> (D- pi+)_S l+ nu) = (1.23 +- 0.27)e-3
    M_dpi_min = C.M_D_AVG + C.M_PI_AVG
    M_deta_min = C.M_D_AVG + C.M_ETA
    M_dsk_min = C.M_DS + C.M_K_AVG
    M_dstpi_min = C.M_DST_AVG + C.M_PI_AVG
    M_dsteta_min = C.M_DST_AVG + C.M_ETA
    M_dssk_min = C.M_DSST + C.M_K_AVG

    I_dpi_0 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 0, MX0=2.60, P_norm=1.0),
                                  M_dpi_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_deta_0 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 1, MX0=2.60, P_norm=1.0),
                                   M_deta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dsk_0 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 2, MX0=2.60, P_norm=1.0),
                                  M_dsk_min, mB - 0.01, mB, nM=nM, nq=nq)

    bf_dpi_ref, bf_dpi_err = C.EXP["BF_BP_Dpi_S_2605"]
    P_norm_sq = (bf_dpi_ref / tau_bp) / I_dpi_0
    P_norm = np.sqrt(P_norm_sq)

    bf_deta_S = (I_deta_0 / I_dpi_0) * bf_dpi_ref
    bf_dsk_S = (I_dsk_0 / I_dpi_0) * bf_dpi_ref

    # 2. 1+ S-wave (D*pi, D*eta, Ds*K) via HQSS (+ O(1/m_Q) and scaled-LEC systematics)
    I_dstpi_1_hq = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 0, MX0=2.75, P_norm=P_norm, include_1m=False),
                                       M_dstpi_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dsteta_1_hq = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, include_1m=False),
                                        M_dsteta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dssk_1_hq = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 2, MX0=2.75, P_norm=P_norm, include_1m=False),
                                      M_dssk_min, mB - 0.01, mB, nM=nM, nq=nq)

    bf_dstpi_S_hq = I_dstpi_1_hq * tau_bp
    bf_dsteta_S_hq = I_dsteta_1_hq * tau_bp
    bf_dssk_S_hq = I_dssk_1_hq * tau_bp

    I_dstpi_1_1m = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 0, MX0=2.75, P_norm=P_norm, include_1m=True),
                                       M_dstpi_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dsteta_1_1m = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, include_1m=True),
                                        M_dsteta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dssk_1_1m = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 2, MX0=2.75, P_norm=P_norm, include_1m=True),
                                      M_dssk_min, mB - 0.01, mB, nM=nM, nq=nq)
    bf_dstpi_S_1m = I_dstpi_1_1m * tau_bp
    bf_dsteta_S_1m = I_dsteta_1_1m * tau_bp
    bf_dssk_S_1m = I_dssk_1_1m * tau_bp

    I_dsteta_1_sc = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, scale_mode="hqss"),
                                        M_dsteta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dssk_1_sc = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 2, MX0=2.75, P_norm=P_norm, scale_mode="hqss"),
                                      M_dssk_min, mB - 0.01, mB, nM=nM, nq=nq)
    bf_dsteta_S_sc = I_dsteta_1_sc * tau_bp
    bf_dssk_S_sc = I_dssk_1_sc * tau_bp

    # Propagate Liu2012 parameter uncertainties via MC
    samples = uchpt.sample_liu2012_params(n_samples=n_mc, seed=2026)
    r_deta_mc, r_dsk_mc, r_dsteta_mc, r_dssk_mc = [], [], [], []
    for p in samples:
        id0 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 0, params=p, MX0=2.60, P_norm=1.0),
                                  M_dpi_min, 3.2, mB, nM=24, nq=8)
        id1 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 1, params=p, MX0=2.60, P_norm=1.0),
                                  M_deta_min, 3.2, mB, nM=24, nq=8)
        id2 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 2, params=p, MX0=2.60, P_norm=1.0),
                                  M_dsk_min, 3.2, mB, nM=24, nq=8)
        i11 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, params=p, MX0=2.75, P_norm=1.0),
                                  M_dsteta_min, 3.3, mB, nM=24, nq=8)
        i12 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 2, params=p, MX0=2.75, P_norm=1.0),
                                  M_dssk_min, 3.3, mB, nM=24, nq=8)
        if id0 > 0:
            r_deta_mc.append(id1 / id0)
            r_dsk_mc.append(id2 / id0)
            r_dsteta_mc.append(i11 / id0)
            r_dssk_mc.append(i12 / id0)

    rel_norm = bf_dpi_err / bf_dpi_ref
    def _unc(arr, base_bf, extra_rel=0.0):
        rel_t = float(np.std(arr) / max(np.mean(arr), 1e-30))
        return base_bf * np.sqrt(rel_norm ** 2 + rel_t ** 2 + extra_rel ** 2), rel_t

    I_deta_m27 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 1, MX0=2.70, P_norm=P_norm),
                                     M_deta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dsteta_m26 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.60, P_norm=P_norm),
                                       M_dsteta_min, mB - 0.01, mB, nM=nM, nq=nq)
    err_deta_S, rel_t_deta = _unc(r_deta_mc, bf_deta_S, extra_rel=abs(I_deta_m27 * tau_bp - bf_deta_S) / bf_deta_S)
    err_dsk_S, rel_t_dsk = _unc(r_dsk_mc, bf_dsk_S, extra_rel=0.10)
    err_dsteta_S_rel_hqss = max(abs(bf_dsteta_S_1m - bf_dsteta_S_hq), abs(bf_dsteta_S_sc - bf_dsteta_S_hq)) / bf_dsteta_S_hq
    err_dsteta_S, rel_t_dsteta = _unc(r_dsteta_mc, bf_dsteta_S_hq,
                                      extra_rel=np.hypot(err_dsteta_S_rel_hqss, abs(I_dsteta_m26 * tau_bp - bf_dsteta_S_hq) / bf_dsteta_S_hq))
    err_dssk_S_rel_hqss = max(abs(bf_dssk_S_1m - bf_dssk_S_hq), abs(bf_dssk_S_sc - bf_dssk_S_hq)) / bf_dssk_S_hq
    err_dssk_S, rel_t_dssk = _unc(r_dssk_mc, bf_dssk_S_hq, extra_rel=np.hypot(err_dssk_S_rel_hqss, 0.15))

    # 3. Consistent P-wave (coherent 1- D*+D1* + orthogonal 0- D0) & D-wave (2+ D2*) refit for each q0_bw
    q0_list = [0.25, 0.35, 0.50]
    refit_by_q0 = {}
    refit_noD2_in_K_by_q0 = {}
    joint_2ch_by_q0 = {}
    dpi_P_benchmark_by_q0 = {}
    d2_by_q0 = {}

    for q0 in q0_list:
        qkey = f"q0_{int(round(q0 * 100)):02d}"
        # Benchmark B+ -> (D- pi+)_P [M < 2.5 GeV] vs arXiv:2605.03021 (1.10 +- 0.10)e-3
        bf_dpi_P_lt25 = _integrate_2d_swave(
            lambda M, q2, q0=q0: d2Gamma_Dstar_tail_channel(M, q2, "Dpi", q0_bw=q0),
            C.M_DP + C.M_PIP + 1e-4, 2.50, mB, nM=nM, nq=nq
        ) * tau_bp
        dpi_P_benchmark_by_q0[qkey] = float(bf_dpi_P_lt25)

        # Orthogonal J^P = 0- virtual D0(1865) tails in Dsteta and DssK
        D0_e = _integrate_2d_swave(lambda M, q2, q0=q0: d2Gamma_D0_tail_channel(M, q2, "Dsteta", q0_bw=q0),
                                   C.M_DST0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
        D0_k = _integrate_2d_swave(lambda M, q2, q0=q0: d2Gamma_D0_tail_channel(M, q2, "DssK", q0_bw=q0),
                                   C.M_DSST + C.M_KP + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp

        # Consistent J^P = 2+ D2*(2460) tails in Deta, DsK, Dsteta, DssK
        norm_D2, br_D2, r_DDs = d2_norm_factor(q0_bw=q0, mB=mB)
        D2_de = norm_D2 * _integrate_2d_swave(lambda M, q2, q0=q0: d2Gamma_D2_tail_channel(M, q2, "Deta", q0_bw=q0),
                                              C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
        D2_dk = norm_D2 * _integrate_2d_swave(lambda M, q2, q0=q0: d2Gamma_D2_tail_channel(M, q2, "DsK", q0_bw=q0),
                                              C.M_DS + C.M_KP + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
        D2_dse = norm_D2 * _integrate_2d_swave(lambda M, q2, q0=q0: d2Gamma_D2_tail_channel(M, q2, "Dsteta", q0_bw=q0),
                                               C.M_DST0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
        D2_dsk = norm_D2 * _integrate_2d_swave(lambda M, q2, q0=q0: d2Gamma_D2_tail_channel(M, q2, "DssK", q0_bw=q0),
                                               C.M_DSST + C.M_KP + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
        d2_by_q0[qkey] = {
            "norm_D2": norm_D2, "br_D2_Dmpip": br_D2, "r_Dpi_over_Dstpi": r_DDs,
            "BF_Deta_D": float(D2_de), "BF_DsK_D": float(D2_dk),
            "BF_Dsteta_D": float(D2_dse), "BF_DssK_D": float(D2_dsk),
        }

        # Exact coherent J^P = 1- overlap integrals (I_D*, I_D1*, I_int)
        i26_dk = coherent_1m_integrals("DsK", C.M_D1S_2600, C.GAMMA_D1S_2600, q0_bw=q0, nM=nM, nq=nq)
        i26_de = coherent_1m_integrals("Deta", C.M_D1S_2600, C.GAMMA_D1S_2600, q0_bw=q0, nM=nM, nq=nq)
        i27_dk = coherent_1m_integrals("DsK", C.M_D1S_2760, C.GAMMA_D1S_2760, q0_bw=q0, nM=nM, nq=nq)
        i27_de = coherent_1m_integrals("Deta", C.M_D1S_2760, C.GAMMA_D1S_2760, q0_bw=q0, nM=nM, nq=nq)

        i26_sk = coherent_1m_integrals("DssK", C.M_D1S_2600, C.GAMMA_D1S_2600, q0_bw=q0, nM=nM, nq=nq)
        i26_se = coherent_1m_integrals("Dsteta", C.M_D1S_2600, C.GAMMA_D1S_2600, q0_bw=q0, nM=nM, nq=nq)
        i27_sk = coherent_1m_integrals("DssK", C.M_D1S_2760, C.GAMMA_D1S_2760, q0_bw=q0, nM=nM, nq=nq)
        i27_se = coherent_1m_integrals("Dsteta", C.M_D1S_2760, C.GAMMA_D1S_2760, q0_bw=q0, nM=nM, nq=nq)

        ref_D = _profile_1m_refit_single("D", q0, bf_dsk_S, err_dsk_S, bf_deta_S, err_deta_S,
                                         0.0, 0.0, D2_dk, D2_de, (i26_dk, i26_de), (i27_dk, i27_de),
                                         include_D2_in_K=True)
        ref_Ds = _profile_1m_refit_single("D*", q0, bf_dssk_S_hq, err_dssk_S, bf_dsteta_S_hq, err_dsteta_S,
                                          D0_k, D0_e, D2_dsk, D2_dse, (i26_sk, i26_se), (i27_sk, i27_se),
                                          include_D2_in_K=True)
        refit_by_q0[qkey] = {"Deta": ref_D, "Dsteta": ref_Ds}

        # Sensitivity cross-check: omitting D2* from Ds(*) K
        ref_D_noD2 = _profile_1m_refit_single("D", q0, bf_dsk_S, err_dsk_S, bf_deta_S, err_deta_S,
                                              0.0, 0.0, D2_dk, D2_de, (i26_dk, i26_de), (i27_dk, i27_de),
                                              include_D2_in_K=False)
        ref_Ds_noD2 = _profile_1m_refit_single("D*", q0, bf_dssk_S_hq, err_dssk_S, bf_dsteta_S_hq, err_dsteta_S,
                                               D0_k, D0_e, D2_dsk, D2_dse, (i26_sk, i26_se), (i27_sk, i27_se),
                                               include_D2_in_K=False)
        refit_noD2_in_K_by_q0[qkey] = {
            "Deta_P_1sig": ref_D_noD2["P_coherent_total"]["1sig_interval"],
            "Deta_Total": ref_D_noD2["Total_coherent"],
            "Dsteta_P_1sig": ref_Ds_noD2["P_coherent_total"]["1sig_interval"],
            "Dsteta_Total": ref_Ds_noD2["Total_coherent"],
        }

        # Correlated 2-channel consistency check (rho = -0.69)
        joint_2ch_by_q0[qkey] = _joint_2ch_check(
            q0, np.array([bf_dsk_S, bf_dssk_S_hq]), np.array([err_dsk_S, err_dssk_S]),
            D0_k, D0_e, np.array([D2_dk, D2_dsk]), (i26_dk, i26_de), (i26_sk, i26_se)
        )

    # Pure-octet cross-checks at q0 = 0.50 GeV (retained for reference)
    bf_deta_P_tail_oct = _integrate_2d_swave(
        lambda M, q2: d2Gamma_Dstar_tail_channel(M, q2, "Deta", phi_P_deg=C.PHI_P_OCTET_DEG, q0_bw=0.50),
        C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    bf_dsteta_P_tail_oct = _integrate_2d_swave(
        lambda M, q2: d2Gamma_DDstar_tail_Dsteta(M, q2, phi_P_deg=C.PHI_P_OCTET_DEG, q0_bw=0.50),
        C.M_DST0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    norm_D2_50 = d2_by_q0["q0_50"]["norm_D2"]
    bf_deta_D_tail_oct = norm_D2_50 * _integrate_2d_swave(
        lambda M, q2: d2Gamma_D2_tail_channel(M, q2, "Deta", phi_P_deg=C.PHI_P_OCTET_DEG, q0_bw=0.50),
        C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp

    # 4. Combined headline totals spanning q0 in [0.25, 0.50] GeV (union of coherent 1-sigma P intervals!)
    # Note: Different J^P partial waves (0+, 1-, 2+ in D0 eta; 1+, 0-, 1-, 2+ in D*0 eta) are orthogonal
    # after integrating over hadronic decay angles; within J^P = 1-, virtual D* and D_1* are summed coherently.
    P_Deta_lo = min(refit_by_q0[k]["Deta"]["P_coherent_total"]["1sig_interval"][0] for k in refit_by_q0)
    P_Deta_hi = max(refit_by_q0[k]["Deta"]["P_coherent_total"]["1sig_interval"][1] for k in refit_by_q0)
    P_Deta_mid = 0.5 * (P_Deta_lo + P_Deta_hi)
    P_Deta_err = 0.5 * (P_Deta_hi - P_Deta_lo)
    P_Deta_best_range = [min(refit_by_q0[k]["Deta"]["P_coherent_total"]["best"] for k in refit_by_q0),
                         max(refit_by_q0[k]["Deta"]["P_coherent_total"]["best"] for k in refit_by_q0)]

    P_Dsteta_lo = min(refit_by_q0[k]["Dsteta"]["P_coherent_total"]["1sig_interval"][0] for k in refit_by_q0)
    P_Dsteta_hi = max(refit_by_q0[k]["Dsteta"]["P_coherent_total"]["1sig_interval"][1] for k in refit_by_q0)
    P_Dsteta_mid = 0.5 * (P_Dsteta_lo + P_Dsteta_hi)
    P_Dsteta_err = 0.5 * (P_Dsteta_hi - P_Dsteta_lo)
    P_Dsteta_best_range = [min(refit_by_q0[k]["Dsteta"]["P_coherent_total"]["best"] for k in refit_by_q0),
                           max(refit_by_q0[k]["Dsteta"]["P_coherent_total"]["best"] for k in refit_by_q0)]

    # D-wave central = q0=0.35 GeV (matches PDG r_DDs & 2605.03021 Dpi P-wave), error covers q0=[0.25,0.50] + 25%/30%
    D2_Deta_c = d2_by_q0["q0_35"]["BF_Deta_D"]
    D2_Deta_q0_spread = max(abs(d2_by_q0[k]["BF_Deta_D"] - D2_Deta_c) for k in d2_by_q0)
    D2_Deta_err = float(np.hypot(0.25 * D2_Deta_c, D2_Deta_q0_spread))

    D2_Dsteta_c = d2_by_q0["q0_35"]["BF_Dsteta_D"]
    D2_Dsteta_q0_spread = max(abs(d2_by_q0[k]["BF_Dsteta_D"] - D2_Dsteta_c) for k in d2_by_q0)
    D2_Dsteta_err = float(np.hypot(0.30 * D2_Dsteta_c, D2_Dsteta_q0_spread))

    bf_deta_tot = bf_deta_S + P_Deta_mid + D2_Deta_c
    err_deta_tot = float(np.sqrt(err_deta_S ** 2 + P_Deta_err ** 2 + D2_Deta_err ** 2))
    bf_dsteta_tot = bf_dsteta_S_hq + P_Dsteta_mid + D2_Dsteta_c
    err_dsteta_tot = float(np.sqrt(err_dsteta_S ** 2 + P_Dsteta_err ** 2 + D2_Dsteta_err ** 2))

    # 5. Generate M_X differential spectra (at q0 = 0.35 GeV benchmark, plus q0 = 0.50 virtual tail)
    M_grid_Deta = np.linspace(C.M_D0 + C.M_ETA + 0.002, 3.30, 80)
    M_grid_Dsteta = np.linspace(C.M_DST0 + C.M_ETA + 0.002, 3.45, 80)
    xq, wq = np.polynomial.legendre.leggauss(16)
    def dG_dM(fn, M_arr):
        out = []
        for M in M_arr:
            q2m = (mB - M) ** 2
            if q2m <= 0:
                out.append(0.0); continue
            val = sum(wj * fn(M, 0.5 * q2m * (1.0 + xj)) for xj, wj in zip(xq, wq)) * 0.5 * q2m
            out.append(float(val * tau_bp))
        return out

    # Coherent 1- best-fit spectrum at q0 = 0.35 GeV (using D1*(2600) best-fit (|c|, delta))
    def dG_dM_coherent_1m(channel, q0_bw, B_d1_k, delta_deg, M_R, G_R, M_arr):
        Mf, ml, mult = _channel_1m_spec(channel, C.PHI_P_DEG)
        g1_eff = _g1_sq_eff(q0_bw)
        _, id1_k, _ = coherent_1m_integrals("DsK" if channel == "Deta" else "DssK", M_R, G_R, q0_bw=q0_bw, nM=48, nq=16)
        c_abs = np.sqrt(max(B_d1_k, 0.0) / id1_k)
        c_cmp = c_abs * np.exp(1j * np.radians(delta_deg))
        out = []
        for M in M_arr:
            q2m = (mB - M) ** 2
            if M <= Mf + ml or q2m <= 0:
                out.append(0.0); continue
            M2 = M * M
            gam_f = _pwave_partial_width(M, Mf, ml, mult, g1_eff, q0_bw)
            gtot = gamma_Dstar0_total(M, q0_bw=q0_bw, phi_P_deg=C.PHI_P_DEG)
            P_tot = 1.0 / (M2 - C.M_DST0 ** 2 + 1j * C.M_DST0 * gtot) + c_cmp / (M2 - M_R ** 2 + 1j * M_R * G_R)
            int_q = sum(wj * hqet.dGamma_dw_Dstar_SM((mB * mB + M2 - 0.5 * q2m * (1.0 + xj)) / (2.0 * mB * M),
                                                     mB=mB, mX=M) / (2.0 * mB * M)
                        for xj, wj in zip(xq, wq)
                        if (mB * mB + M2 - 0.5 * q2m * (1.0 + xj)) / (2.0 * mB * M) > 1.0) * 0.5 * q2m
            out.append(float((2.0 * M) * (M / np.pi) * gam_f * (abs(P_tot) ** 2) * int_q * tau_bp))
        return out

    p35_D = refit_by_q0["q0_35"]["Deta"]["resonances"]["D1*(2600)"]["profile"]["coherent_eta1"]
    p35_Ds = refit_by_q0["q0_35"]["Dsteta"]["resonances"]["D1*(2600)"]["profile"]["coherent_eta1"]
    norm_D2_35 = d2_by_q0["q0_35"]["norm_D2"]

    spectra = {
        "M_Deta_GeV": M_grid_Deta.tolist(),
        "dB_dM_Deta_S": dG_dM(lambda M, q2: d2Gamma_swave_0p(M, q2, 1, MX0=2.60, P_norm=P_norm), M_grid_Deta),
        "dB_dM_Deta_P_DstarTail_q035": dG_dM(lambda M, q2: d2Gamma_Dstar_tail_channel(M, q2, "Deta", q0_bw=0.35), M_grid_Deta),
        "dB_dM_Deta_P_DstarTail_q050": dG_dM(lambda M, q2: d2Gamma_Dstar_tail_channel(M, q2, "Deta", q0_bw=0.50), M_grid_Deta),
        "dB_dM_Deta_P_1m_coh_q035": dG_dM_coherent_1m("Deta", 0.35, p35_D["best_B_D1_K"], p35_D["best_delta_deg"], C.M_D1S_2600, C.GAMMA_D1S_2600, M_grid_Deta),
        "dB_dM_Deta_D_D2Tail_q035": dG_dM(lambda M, q2: norm_D2_35 * d2Gamma_D2_tail_channel(M, q2, "Deta", q0_bw=0.35), M_grid_Deta),
        "M_Dsteta_GeV": M_grid_Dsteta.tolist(),
        "dB_dM_Dsteta_S": dG_dM(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, include_1m=False), M_grid_Dsteta),
        "dB_dM_Dsteta_S_1m": dG_dM(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, include_1m=True), M_grid_Dsteta),
        "dB_dM_Dsteta_P_0m_D0Tail_q035": dG_dM(lambda M, q2: d2Gamma_D0_tail_channel(M, q2, "Dsteta", q0_bw=0.35), M_grid_Dsteta),
        "dB_dM_Dsteta_P_1m_DstarTail_q035": dG_dM(lambda M, q2: d2Gamma_Dstar_tail_channel(M, q2, "Dsteta", q0_bw=0.35), M_grid_Dsteta),
        "dB_dM_Dsteta_P_1m_coh_q035": dG_dM_coherent_1m("Dsteta", 0.35, p35_Ds["best_B_D1_K"], p35_Ds["best_delta_deg"], C.M_D1S_2600, C.GAMMA_D1S_2600, M_grid_Dsteta),
        "dB_dM_Dsteta_P_DDstTail_q050": dG_dM(lambda M, q2: d2Gamma_DDstar_tail_Dsteta(M, q2, q0_bw=0.50), M_grid_Dsteta),
        "dB_dM_Dsteta_D_D2Tail_q035": dG_dM(lambda M, q2: norm_D2_35 * d2Gamma_D2_tail_channel(M, q2, "Dsteta", q0_bw=0.35), M_grid_Dsteta),
    }

    return {
        "P_norm": float(P_norm),
        "eta_mix_ratio_sq_phys": float(eta_octet_to_phys_ratio_sq(C.PHI_P_DEG)),
        "eta_mix_ratio_sq_octet": float(eta_octet_to_phys_ratio_sq(C.PHI_P_OCTET_DEG)),
        "S_wave_0p": {
            "BF_Dpi_S_anchor": bf_dpi_ref,
            "BF_Deta_S": float(bf_deta_S), "err_Deta_S": float(err_deta_S),
            "BF_Deta_S_2605": C.EXP["BF_BP_Deta_S_2605"][0], "err_2605": C.EXP["BF_BP_Deta_S_2605"][1],
            "BF_DsK_S": float(bf_dsk_S), "err_DsK_S": float(err_dsk_S),
            "BF_DsK_S_2605": C.EXP["BF_BP_DsK_S_2605"][0],
            "rel_Tmat_err_Deta": rel_t_deta, "rel_Tmat_err_DsK": rel_t_dsk,
        },
        "S_wave_1p_NEW": {
            "BF_Dstpi_S_HQSS": float(bf_dstpi_S_hq),
            "BF_Dstpi_S_1m": float(bf_dstpi_S_1m),
            "BF_Dstpi_D1p_Belle2022": C.EXP["BF_BP_D1p_Dstpi"][0],
            "BF_Dsteta_S_HQSS": float(bf_dsteta_S_hq), "err_Dsteta_S": float(err_dsteta_S),
            "BF_Dsteta_S_1m": float(bf_dsteta_S_1m),
            "BF_Dsteta_S_scaledLEC": float(bf_dsteta_S_sc),
            "BF_DssK_S_HQSS": float(bf_dssk_S_hq), "err_DssK_S": float(err_dssk_S),
            "BF_DssK_S_1m": float(bf_dssk_S_1m),
            "BF_DssK_S_scaledLEC": float(bf_dssk_S_sc),
            "rel_Tmat_err_Dsteta": rel_t_dsteta, "rel_Tmat_err_DssK": rel_t_dssk,
        },
        "Dpi_P_benchmark_lt25_by_q0": {
            "obs_2605": C.EXP["BF_BP_Dpi_P_lt25_2605"][0],
            "obs_2605_err": C.EXP["BF_BP_Dpi_P_lt25_2605"][1],
            "pred": dpi_P_benchmark_by_q0,
        },
        "P_wave_consistent_refit_by_q0": refit_by_q0,
        "P_wave_refit_noD2_in_DsK_check": refit_noD2_in_K_by_q0,
        "joint_2ch_DsK_DssK_check_by_q0": joint_2ch_by_q0,
        "D_wave_by_q0": d2_by_q0,
        "pure_octet_checks_q050": {
            "BF_Deta_P_DstarTail_octet": float(bf_deta_P_tail_oct),
            "BF_Dsteta_P_DDstarTail_octet": float(bf_dsteta_P_tail_oct),
            "BF_Deta_D_D2Tail_octet": float(bf_deta_D_tail_oct),
        },
        "Totals": {
            "q0_range_GeV": [0.25, 0.50],
            "P_Deta_1sig_envelope": [float(P_Deta_lo), float(P_Deta_hi)],
            "P_Deta_mid": float(P_Deta_mid), "P_Deta_err": float(P_Deta_err),
            "P_Deta_best_range": [float(P_Deta_best_range[0]), float(P_Deta_best_range[1])],
            "P_Dsteta_1sig_envelope": [float(P_Dsteta_lo), float(P_Dsteta_hi)],
            "P_Dsteta_mid": float(P_Dsteta_mid), "P_Dsteta_err": float(P_Dsteta_err),
            "P_Dsteta_best_range": [float(P_Dsteta_best_range[0]), float(P_Dsteta_best_range[1])],
            "D_Deta_central": float(D2_Deta_c), "D_Deta_err": float(D2_Deta_err),
            "D_Dsteta_central": float(D2_Dsteta_c), "D_Dsteta_err": float(D2_Dsteta_err),
            "BF_BP_Deta_total": float(bf_deta_tot), "err_BP_Deta_total": float(err_deta_tot),
            "BF_BP_Dsteta_total": float(bf_dsteta_tot), "err_BP_Dsteta_total": float(err_dsteta_tot),
            "BF_B0_Deta_total": float(bf_deta_tot / C.TAU_RATIO_BP_B0),
            "err_B0_Deta_total": float(err_deta_tot / C.TAU_RATIO_BP_B0),
            "BF_B0_Dsteta_total": float(bf_dsteta_tot / C.TAU_RATIO_BP_B0),
            "err_B0_Dsteta_total": float(err_dsteta_tot / C.TAU_RATIO_BP_B0),
            "BF_BP_Deta_plus_Dsteta": float(bf_deta_tot + bf_dsteta_tot),
            "err_sum": float(np.hypot(err_deta_tot, err_dsteta_tot)),
            "BelleII_2512_assumption_each": C.EXP["BF_BP_Deta_BelleII"][0],
            "ratio_to_BelleII_Deta": float(bf_deta_tot / C.EXP["BF_BP_Deta_BelleII"][0]),
            "ratio_to_BelleII_Dsteta": float(bf_dsteta_tot / C.EXP["BF_BP_Dsteta_BelleII"][0]),
            "ratio_to_BelleII_sum": float((bf_deta_tot + bf_dsteta_tot) / (2.0 * C.EXP["BF_BP_Deta_BelleII"][0])),
            "by_q0": {
                k: {
                    "BF_BP_Deta": refit_by_q0[k]["Deta"]["Total_coherent"]["BF_mid"],
                    "err_BP_Deta": refit_by_q0[k]["Deta"]["Total_coherent"]["err_sym"],
                    "BF_BP_Deta_best": refit_by_q0[k]["Deta"]["Total_coherent"]["BF_best"],
                    "BF_BP_Dsteta": refit_by_q0[k]["Dsteta"]["Total_coherent"]["BF_mid"],
                    "err_BP_Dsteta": refit_by_q0[k]["Dsteta"]["Total_coherent"]["err_sym"],
                    "BF_BP_Dsteta_best": refit_by_q0[k]["Dsteta"]["Total_coherent"]["BF_best"],
                }
                for k in refit_by_q0
            },
        },
        "spectra": spectra,
    }


def convergence_table():
    """Verify quadrature convergence for S-wave, virtual D* tail, and coherent 1- overlap integral."""
    tau_bp = C.TAU_BP / C.HBAR_GEV_S
    mB = C.M_BP
    rows = []
    for nM, nq in [(24, 8), (48, 16), (64, 20), (96, 28)]:
        i0 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 0, P_norm=1.0), C.M_D_AVG + C.M_PI_AVG, mB - 0.01, mB, nM, nq)
        i1 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 1, P_norm=1.0), C.M_D_AVG + C.M_ETA, mB - 0.01, mB, nM, nq)
        i1s = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, P_norm=1.0), C.M_DST_AVG + C.M_ETA, mB - 0.01, mB, nM, nq)
        ip = _integrate_2d_swave(lambda M, q2: d2Gamma_Dstar_tail_channel(M, q2, "Deta", q0_bw=0.50), C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM, nq) * tau_bp
        ids, id1, iint = coherent_1m_integrals("Deta", C.M_D1S_2600, C.GAMMA_D1S_2600, q0_bw=0.50, nM=nM, nq=nq)
        rows.append({
            "nM": nM, "nq": nq,
            "Deta_S_over_Dpi_S": float(i1 / i0),
            "Dsteta_S_over_Dpi_S": float(i1s / i0),
            "Deta_P_tail_q050": float(ip),
            "Deta_1m_I_int_abs_q050": float(abs(iint)),
            "Deta_1m_I_int_arg_deg": float(np.degrees(np.angle(iint))),
            "I_Dstar_consistency_rel": float(abs(ids - ip) / ip),
        })
    return rows


if __name__ == "__main__":
    res = compute_all_d_eta(nM=64, nq=20, n_mc=30)
    print("=== B+ -> D(*) eta l+ nu Consistent Coherent Partial-Wave Summary ===")
    print(f"0+ S-wave D0 eta : ({res['S_wave_0p']['BF_Deta_S']*1e4:.3f} +- {res['S_wave_0p']['err_Deta_S']*1e4:.3f}) x 10^-4")
    print(f"1+ S-wave D*0eta : ({res['S_wave_1p_NEW']['BF_Dsteta_S_HQSS']*1e4:.3f} +- {res['S_wave_1p_NEW']['err_Dsteta_S']*1e4:.3f}) x 10^-4")
    for qk in ["q0_25", "q0_35", "q0_50"]:
        rD = res["P_wave_consistent_refit_by_q0"][qk]["Deta"]
        rDs = res["P_wave_consistent_refit_by_q0"][qk]["Dsteta"]
        print(f"\n[{qk}] (D-pi+)_P[<2.5]={res['Dpi_P_benchmark_lt25_by_q0']['pred'][qk]*1e3:.3f}e-3 [obs 1.10+-0.10]")
        print(f"  Ds- K+ no-D1* = {rD['DsK_budget_noD1']['sum_noD1']*1e4:.2f}e-4 (D*={rD['DsK_budget_noD1']['Dstar_tail_1m']*1e4:.2f}, D2={rD['DsK_budget_noD1']['D2_tail_2p']*1e4:.2f}) vs obs 3.05+-1.15")
        print(f"  Ds*-K+ no-D1* = {rDs['DsK_budget_noD1']['sum_noD1']*1e4:.2f}e-4 (D0={rDs['DsK_budget_noD1']['D0_tail_0m']*1e4:.2f}, D*={rDs['DsK_budget_noD1']['Dstar_tail_1m']*1e4:.2f}, D2={rDs['DsK_budget_noD1']['D2_tail_2p']*1e4:.2f}) vs obs 3.01+-1.24")
        print(f"  D0 eta  P_coh = {rD['P_coherent_total']['1sig_interval'][0]*1e4:.2f}..{rD['P_coherent_total']['1sig_interval'][1]*1e4:.2f} (best {rD['P_coherent_total']['best']*1e4:.2f}) -> TOT = ({rD['Total_coherent']['BF_mid']*1e4:.2f} +- {rD['Total_coherent']['err_sym']*1e4:.2f})e-4")
        print(f"  D*0 eta P_coh = {rDs['P_coherent_total']['1sig_interval'][0]*1e4:.2f}..{rDs['P_coherent_total']['1sig_interval'][1]*1e4:.2f} (best {rDs['P_coherent_total']['best']*1e4:.2f}) -> TOT = ({rDs['Total_coherent']['BF_mid']*1e4:.2f} +- {rDs['Total_coherent']['err_sym']*1e4:.2f})e-4")
    T = res["Totals"]
    print(f"\nCOMBINED [q0 in 0.25..0.50 GeV]:")
    print(f"  TOTAL B+ -> D0 eta  : ({T['BF_BP_Deta_total']*1e4:.2f} +- {T['err_BP_Deta_total']*1e4:.2f}) x 10^-4  ({T['ratio_to_BelleII_Deta']*100:.2f}% of Belle II 0.90%)")
    print(f"  TOTAL B+ -> D*0 eta : ({T['BF_BP_Dsteta_total']*1e4:.2f} +- {T['err_BP_Dsteta_total']*1e4:.2f}) x 10^-4  ({T['ratio_to_BelleII_Dsteta']*100:.2f}% of Belle II 0.90%)")
    print("\nConvergence table:")
    for r in convergence_table():
        print(f"  nM={r['nM']:2d}, nq={r['nq']:2d}: Deta_S/Dpi_S={r['Deta_S_over_Dpi_S']:.6f}, Deta_P_tail={r['Deta_P_tail_q050']:.6e}, |I_int|={r['Deta_1m_I_int_abs_q050']:.6e}, I_D*_rel={r['I_Dstar_consistency_rel']:.2e}")
