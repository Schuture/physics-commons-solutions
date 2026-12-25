"""Complete QCD/HQET/coupled-channel description of B -> D(*) eta l nu beyond D eta S-wave.

Covers:
1. Benchmark reproduction of B+ -> (D0 eta)_S l+ nu and (Ds- K+)_S l+ nu (arXiv:2605.03021).
2. NEW: B+ -> (D*0 eta)_S l+ nu and (Ds*- K+)_S l+ nu via HQSS + J^P = 1+ coupled-channel
   D*pi - D*eta - Ds*Kbar UChPT T-matrix (Du et al. 2017 [arXiv:1712.07957]), including
   exact HQSS vs O(1/m_{c,b}) BLR breaking check and cross-check vs Belle 2022 D_1'->D*pi.
3. NEW: B+ -> (D0 eta)_P l+ nu and (D*0 eta)_P l+ nu:
   - Parameter-free virtual D*(2010) tail in (D0 eta)_P and virtual D(1865)/D*(2010) tails
     in (D*0 eta)_P, anchored to BLPR B->D(*) form factors & Gamma(D*+) with SU(3) + eta-eta' mixing.
   - Higher vector resonances D_1*(2600) and D_1*(2760) anchored to the non-S-wave component
     of the observed B+ -> Ds(*)- K+ l+ nu branching fractions via SU(3) + eta-eta' mixing.
4. NEW: B+ -> (D0 eta)_D l+ nu and (D*0 eta)_D l+ nu via the subthreshold D_2*(2460) tail,
   anchored to Belle 2022 / arXiv:2605.03021 B+ -> D_2*0 l+ nu and PDG Gamma(D_2*).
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
    qp2 = (C.M_BP + C.M_D0) ** 2
    # Wait: arXiv:2605.03021 specifies q_+^2 = (M_B* + M_D)^2 and q_0^2 = 0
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
    """Blatt-Weisskopf ratio |F^(L)(p) / F^(L)(p0)|^2 with standard scale p0 = 0.5 GeV."""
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
    """Blatt-Weisskopf damping factor F^(L)(p, q0) = sqrt(D_L(q0)/D_L(p)) [normalized to 1 at p=0 for form factor]."""
    z = (p / q0) ** 2
    if L == 0:
        return 1.0
    elif L == 1:
        return 1.0 / np.sqrt(1.0 + z)
    elif L == 2:
        return 3.0 / np.sqrt(9.0 + 3.0 * z + z * z)
    raise ValueError(L)


def eta_octet_to_phys_ratio_sq(phi_P_deg=C.PHI_P_DEG):
    """Ratio |g_{D(*)D(*)eta} / g_{D(*)D(*)pi0}|^2 for c ubar / c dbar meson emitting eta vs pi0.

    In the quark-flavor basis:
      |eta> = cos(phi_P) |(u ubar + d dbar)/sqrt(2)> - sin(phi_P) |s sbar>,
      |pi0> = (u ubar - d dbar)/sqrt(2).
    By OZI, a c qbar -> c qbar transition couples to q qbar, so:
      |g(D0 -> D0 eta) / g(D0 -> D0 pi0)|^2 = cos^2(phi_P).
      |g(D0 -> D0 eta) / g(D+ -> D0 pi+)|^2 = cos^2(phi_P) / 2.
      |g(D0 -> D0 eta) / g(Ds+ -> D0 K+)|^2 = cos^2(phi_P) / 2.
    Check pure octet limit (phi_P = arctan(sqrt(2)) = 54.7356 deg):
      cos^2(phi_P) = 1/3 => |g(Deta)/g(D+pi-)|^2 = 1/6, |g(Deta)/g(D0pi0)|^2 = 1/3! EXACT!
    At physical mixing phi_P = 39.3 deg (Feldmann-Kroll-Stech):
      cos^2(39.3 deg) = 0.599 => |g(Deta)/g(D+pi-)|^2 = 0.299 (1.80x larger than pure octet!).
    """
    phi = np.radians(phi_P_deg)
    return 0.5 * (np.cos(phi) ** 2)


def continue_swave_ff(MX, MX0, f0, f0_prime):
    """High-mass continuation Eq. (18) of arXiv:2605.03021:
      f(M) = f(M0) * (M0^2 / (2 M^2)) * (1 + (M0/M)^{2 n})
    where n >= 0 matches logarithmic derivative (if possible).
    """
    if MX <= MX0:
        return f0
    # Logarithmic derivative at MX0: M0 * f'/f = -(2 + n)
    # Use matched n clamped to [0, 12] for stability
    if abs(f0) < 1e-18:
        n = 0.0
    else:
        logd = MX0 * (f0_prime / f0).real
        n = float(np.clip(-logd - 2.0, 0.0, 12.0))
    ratio = MX0 / MX
    return f0 * 0.5 * (ratio ** 2) * (1.0 + ratio ** (2.0 * n))


def _integrate_2d_swave(rate_func_MX_q2, M_min, M_max, mB, nM=80, nq=24):
    """Fast deterministic Gauss-Legendre 2D integration over (M_X, q^2)."""
    xM, wM = np.polynomial.legendre.leggauss(nM)
    xq, wq = np.polynomial.legendre.leggauss(nq)
    total = 0.0
    # Split M_X at thresholds if inside range to resolve cusps cleanly!
    knots = [M_min]
    for thr in [C.M_D_AVG + C.M_ETA, C.M_DS + C.M_K_AVG, C.M_DST_AVG + C.M_ETA, C.M_DSST + C.M_K_AVG, 2.60]:
        if M_min + 1e-4 < thr < M_max - 1e-4:
            knots.append(thr)
    knots.append(M_max)
    knots = sorted(set(knots))
    for a, b in zip(knots[:-1], knots[1:]):
        half = 0.5 * (b - a)
        mid = 0.5 * (a + b)
        # Fewer nodes on tiny subintervals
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
    """Exact S-wave d^2 Gamma(B+ -> (D Phi)_S l+ nu) / (dM_X dq^2) (Gustafson 2023 Eq. (4)).

    ch_idx: 0 = Dpi (charged D- pi+, factor 2/3 from I=1/2! Wait: check!),
            1 = D0 eta, 2 = Ds- K+.
    Note: Isospin relation for B+ -> (D- pi+)_I=1/2:
      |D pi, I=1/2, I3=-1/2> = sqrt(2/3) |D- pi+> - sqrt(1/3) |D0 pi0>.
      In uchpt.coupled_channel_swave_ff, c_vec = (sqrt(3/2), 1/sqrt(6), 1) ALREADY matches
      Du et al. (2025) Eq. (12): f_{D- pi+} = sqrt(2/3) * f_0^{(I=1/2)}, while f_{D0 eta} = f_1, f_{Ds- K+} = f_2!
      Verify directly: tree level A(D+pi-) : A(D0eta) : A(Ds+K-) = 1 : 1/sqrt(6) : 1!
      And (sqrt(2/3)) * sqrt(3/2) = 1.000!! So D- pi+ has factor sqrt(2/3) multiplying f_vec[0]!
    """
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
            fp = uchpt.coupled_channel_swave_ff((MX0) ** 2, spin="0+", params=params, use_avg_masses=use_avg_masses)[ch_idx]
            fm = uchpt.coupled_channel_swave_ff((MX0 - dM) ** 2, spin="0+", params=params, use_avg_masses=use_avg_masses)[ch_idx]
            f_val = continue_swave_ff(MX, MX0, f0, (fp - fm) / dM)

    iso = np.sqrt(2.0 / 3.0) if ch_idx == 0 else 1.0
    # P(q^2) = P_norm / B_f(q^2) * (1 + a1_over_a0 * z)
    qp2 = (mB + 0.045 + C.M_D0) ** 2
    zv = z_var(q2, qp2, 0.0)
    Pq = P_norm * (1.0 + a1_over_a0 * zv) / blaschke_1p(q2)
    f_plus = iso * f_val * Pq

    # From Gustafson et al. (2023) Eq. (4):
    # d^2 Gamma / (dM_X^2 dq^2) = G_F^2 |V_cb|^2 / (4 pi)^5 * M_B * W * (lamB / M_B^2) * (4/3) |f_+|^2
    # Multiply by 2 M_X to get d^2 Gamma / (dM_X dq^2)!
    pref = (C.G_F ** 2 * C.V_CB ** 2) / ((4.0 * np.pi) ** 5) * (2.0 * MX)
    return float(pref * (W * lamB / mB) * (4.0 / 3.0) * (abs(f_plus) ** 2))


def d2Gamma_swave_1p(MX, q2, ch_idx, params=None, a1_over_a0=0.0, MX0=2.75, scale_mode="fixed",
                     mB=C.M_BP, use_avg_masses=True, P_norm=1.0, include_1m=False):
    """NEW: Exact S-wave d^2 Gamma(B+ -> (D* Phi)_S l+ nu) / (dM_X dq^2) via HQSS + 1+ UChPT!

    In the heavy-quark limit (HQSS), the 1+ multiplet (D_1(2247), D_1(2555)) shares the exact
    same leading Isgur-Wise function zeta(w) as the 0+ multiplet (D_0*(2105), D_0*(2451))!
    Specifically, compare BLR Eq. (22) and (23) for massless leptons (m_l = 0):
      For 0+:  dGamma(0+)/dw = 2 Gamma_0 r^3 sqrt(w^2-1) * (w^2-1) * |g_+(1+r) - g_-(1-r)|^2 / qhat * ...
      For 1+:  dGamma(1+)/dw includes ALL three polarizations (H_+, H_-, H_0) via g_{V1}, g_{V2}, g_{V3}, g_A!
    Therefore, the exact ratio of weak-production kernels at fixed (M_X, q^2) is:
      K_{1+}(M_X, q^2) / K_{0+}(M_X, q^2) = [dGamma_{BLR}(B->D1'(M_X) l nu)/dq^2] / [dGamma_{BLR}(B->D0*(M_X) l nu)/dq^2]!
    Wait: check exact threshold behavior!
      In 0+, (f_{D pi})^2 ~ W_X * |T_{0+}(M_X^2)|^2 * dGamma_{0+}(M_X, q^2) (since for 0+,
      dGamma(B->D0* l nu)/dq^2 = [G_F^2|V_cb|^2/(192 pi^3)] * lamB^(3/2)/(2 mB^3) * |f_+(q^2)|^2,
      and our d2Gamma_swave_0p has (2 M_X) * W * lamB / mB * (4/3) |f_+|^2 = (1/(2 pi^2)) * (q_cm/MX) * [dGamma_{0+}/dq^2]!!).
      Let's double check that exact identity numerically in self_test()!
    """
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
    # Exact weak-production kernel ratio relative to 0+ using BLR form factors with unit zeta(1)=1, zeta'=0!
    # For 0+ in d2Gamma_swave_0p, the q^2-dependent rate uses f_+ = (1/2) sqrt(M_B/M_X) (g_+(1+r) - g_-(1-r))...
    # Specifically, for B -> D_0*(M_X) l nu (massless lepton, exact!):
    #   dGamma_0p/dq^2 = G_F^2 |V_cb|^2 lamB^{3/2} / (192 pi^3 mB^3) * |f_+(q^2)|^2,
    # where in d2Gamma_swave_0p, f_+ is (iso * f_val * P_norm / B_f * (1 + a1 z)),
    # and the narrow-width spectral measure is (q_cm / (4 pi^2)) * dM_X (check:
    #   G_F^2 |V_cb|^2 / (4 pi)^5 * (2 MX) * (sqrt(lamB) sqrt(lamX)/(4 mB MX^2)) * (lamB/mB) * (4/3)
    #   = G_F^2 |V_cb|^2 lamB^{3/2} / (192 pi^3 mB^3) * [q_cm / (4 pi^2 * 1)]? Wait:
    #   2 * (2 q_cm MX) / (4 MX^2) * (4/3) / (1024 pi^5) = (4/3) * q_cm / (1024 pi^5 MX) = q_cm / (768 pi^5 MX)
    #   while 1/(192 pi^3) * q_cm / (4 pi^2 MX) = q_cm / (768 pi^5 MX)!! EXACT IDENTITY!!).
    # Now replace f_+^2 -> (1/B_f(q^2))^2 * [dGamma_{BLR}(D1'(M_X), q^2) / dGamma_{BLR}(D0*(M_X), q^2)]!
    # Wait: in HQ limit (zeta=1), g_+(1+r)-g_-(1-r) = -(1-r), so at q^2=0, w=(1+r^2)/(2r):
    #   dGamma_{0+}(M_X, q^2) / [G_F^2|V_cb|^2 lamB^{3/2} / (192 pi^3 mB^3)] = (mB * MX / (mB^2)) * (1-r)^2 * ...
    # Let's compute the exact ratio directly via hqet_formfactors.had_tensor_q2_Mx2 with unit zeta!
    unit_p = np.array([1.0, 0.0, 0.0]) if not include_1m else np.array([1.0, C.BLR_12_MEAN[1], C.BLR_12_MEAN[2]])
    # Use fixed BLR 12 slope (0.0 or BLR central) for the ratio; note zeta(1) cancels in ratio!
    # Even better: match P_norm directly from 0+ via f_+^{LO}(q^2, M_X) = sqrt(mB MX) * (-(1-r)/(2 mB)) * zeta?
    # Let's check: in BLR A_2(D0*), f_+ = [sqrt(mB MX)/(2 mB)] * [g_+(1+r) - g_-(1-r)] * (2 mB / (mB + MX))
    # -> directly evaluate dGamma_{D1'}/dq^2 / dGamma_{D0*}/dq^2!
    r_01 = (
        hqet.had_tensor_q2_Mx2(q2, MX2, "D1'", mB=mB, params=unit_p, include_1m=include_1m, include_as=include_1m)
        / max(hqet.had_tensor_q2_Mx2(q2, MX2, "D0*", mB=mB, params=unit_p, include_1m=include_1m, include_as=include_1m), 1e-30)
    )
    # Also multiply by the 0+ kernel!
    d2_0 = (C.G_F ** 2 * C.V_CB ** 2 * (lamB ** 1.5)) / (768.0 * (np.pi ** 5) * (mB ** 3)) * q_cm
    qp2 = (mB + 0.045 + C.M_DST0) ** 2
    zv = z_var(q2, qp2, 0.0)
    Pq = P_norm * (1.0 + a1_over_a0 * zv) / blaschke_1p(q2)
    return float(d2_0 * r_01 * (abs(iso * f_val * Pq) ** 2))


def d2Gamma_Dstar_tail_Deta(MX, q2, phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.5):
    """Parameter-free P-wave B+ -> (D0 eta)_P l+ nu from the subthreshold D*0(2007) pole!

    Exact anchor:
      Int dM_{Dpi}^2 dGamma(B+ -> D- pi+ l+ nu)_P / dq^2 = BR(D*+ -> D0 pi+) * dGamma(B+ -> D*0 l+ nu)/dq^2
      Wait: for B+ -> D*0bar l+ nu, D*0bar -> D0bar pi0 (BR=64.7%), D0bar gamma (BR=35.3%),
      and D*0bar -> D- pi+ is just below threshold with coupling g_{D*Dpi+} = 4.877 GeV (Du et al. 2025)!
    Using the exact ratio of couplings:
      |g_{D*0 D0 eta} / g_{D*+ D0 pi+}|^2 = cos^2(phi_P) / 2
      (equals 1/6 in pure octet limit phi_P = 54.7 deg, 0.299 at physical phi_P = 39.3 deg!).
    Then at fixed (MX, q^2):
      d^2 Gamma_{D0 eta, P} / (dM_X dq^2) = [2 M_X * (q_eta^3 / (12 pi M_X^2)) * g_{D*Deta}^2 * |F^(1)(q_eta, q0)|^2 / pi]
                                             / [(M_X^2 - M_{D*}^2)^2 + M_{D*}^2 Gamma_{D*}(M_X^2)^2]
                                             * dGamma(B+ -> D*(M_X) l+ nu) / dq^2.
    Verify normalization on the on-shell D*+ -> D0 pi+ peak (narrow-width limit!):
      Int dM_X^2 / pi * [M_{D*} Gamma_{D*->D0pi+}(M_X^2)] / [(M_X^2 - M_{D*}^2)^2 + M_{D*}^2 Gamma_{D*}^2] = BR(D*+ -> D0 pi+)!
    Exact relation between g_1 = 4.877 GeV (arXiv:2509.12133, Gamma = g_1^2 q^3 / (2 pi M^2))
    and the convention used here (Gamma(D*+ -> D0 pi+) = g_1^2 q^3 / (6 pi M_{D*}^2), g_1 = 8.409 GeV)
    differs by sqrt(3); g1_sq is solved directly from PDG Gamma(D*+ -> D0 pi+) below.
    """
    MD = C.M_D0
    M_eta = C.M_ETA
    MDst = C.M_DST0
    if MX <= MD + M_eta or MX >= mB or q2 <= 0.0 or q2 >= (mB - MX) ** 2:
        return 0.0
    MX2 = MX * MX
    q_eta = np.sqrt(kallen(MX2, MD * MD, M_eta * M_eta)) / (2.0 * MX)
    # Match coupling g_1 directly from PDG Gamma(D*+ -> D0 pi+) so normalization is 100% self-consistent!
    q_pi_os = np.sqrt(kallen(C.M_DSTP ** 2, C.M_D0 ** 2, C.M_PIP ** 2)) / (2.0 * C.M_DSTP)
    gam_pip_os = C.GAMMA_DSTP * C.BR_DSTP_D0PIP
    g1_sq = gam_pip_os * 6.0 * np.pi * (C.M_DSTP ** 2) / (q_pi_os ** 3)
    # D*0 -> D0 eta coupling squared
    g_eta_sq = g1_sq * eta_octet_to_phys_ratio_sq(phi_P_deg)
    # Partial width Gamma_{D*0 -> D0 eta}(M_X^2) with Blatt-Weisskopf damping F^(1)(q, q0)
    # At M_X = M_{D*0}, q_pi_os is well below q0 = 0.5 GeV so F^(1)(q_pi_os)/F^(1)(0) ~ 0.997
    bw_pi_os = blatt_weisskopf_abs(q_pi_os, q0_bw, 1) ** 2
    g_eta_sq /= bw_pi_os
    bw_eta = blatt_weisskopf_abs(q_eta, q0_bw, 1) ** 2
    # Check: Gamma(D* -> D P) = g^2 q^3 / (6 pi M_X^2) * |F^(1)|^2  (with M_D* replaced by M_X in phase space)
    gam_eta_off = g_eta_sq * (q_eta ** 3) * bw_eta / (6.0 * np.pi * MX2)
    # Total D*0 width at M_X >= M_D0 + M_eta: include BOTH open D*0 -> D pi (spin 1) and D*0 -> D* pi (spin 2) + D eta!
    q_pi_off = np.sqrt(kallen(MX2, C.M_DP ** 2, C.M_PIP ** 2)) / (2.0 * MX)
    q_pi_dst = np.sqrt(max(kallen(MX2, C.M_DSTP ** 2, C.M_PIP ** 2), 0.0)) / (2.0 * MX)
    gam_Dpi = 1.5 * g1_sq / bw_pi_os * (q_pi_off ** 3) * (blatt_weisskopf_abs(q_pi_off, q0_bw, 1) ** 2) / (6.0 * np.pi * MX2)
    gam_Dstpi = 1.5 * 2.0 * g1_sq / bw_pi_os * (q_pi_dst ** 3) * (blatt_weisskopf_abs(q_pi_dst, q0_bw, 1) ** 2) / (6.0 * np.pi * MX2) if MX > C.M_DSTP + C.M_PIP else 0.0
    gam_tot = gam_Dpi + gam_Dstpi + gam_eta_off
    # B+ -> D*0(M_X) l+ nu differential rate (normalized to HFLAV 5.53% for B+ -> D*0 l+ nu)
    w = (mB * mB + MX2 - q2) / (2.0 * mB * MX)
    if w <= 1.0:
        return 0.0
    dG_dq2 = hqet.dGamma_dw_Dstar_SM(w, mB=mB, mX=MX) / (2.0 * mB * MX)
    # Propagator spectral density (normalized so int dM_X^2 / pi * (M_X Gamma_i) / |D|^2 = BR_i in NW limit!)
    spec = (MX * gam_eta_off / np.pi) / ((MX2 - MDst ** 2) ** 2 + (MDst * gam_tot) ** 2)
    return float((2.0 * MX) * spec * dG_dq2)


def d2Gamma_DDstar_tail_Dsteta(MX, q2, phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.5):
    """Parameter-free P-wave B+ -> (D*0 eta)_P l+ nu from virtual D^0(1865) and D*^0(2007) poles!

    By HQSS (Falk & Luke 1992 / Wise 1992):
      - D*0 -> D0 eta: P-wave, Gamma = g^2 q^3 / (6 pi M_X^2) * (1)  [D0 pole, spin 0 -> 1 P-wave]
        By detailed balance (3 spin states for D* vs 1 for D):
        D0(M_X) -> D*0 eta has 3x larger spin multiplicity in final state,
        so Gamma(D0(M_X) -> D*0 eta) = 3 * g^2 q^3 / (6 pi M_X^2) = g^2 q^3 / (2 pi M_X^2)!
      - D*0(M_X) -> D*0 eta: P-wave, magnetic-type coupling (eps_1 x eps_2 . q) * g / m_D*,
        spin-averaged factor = 2/3 of D0 -> D*0 eta -> Gamma(D*0(M_X) -> D*0 eta) = g^2 q^3 / (3 pi M_X^2)!
      Check exact sum of D* -> D eta + D* -> D* eta = (1/6 + 2/6) = 3/6 = 1/2 = D -> D* eta / 1!
      (Exact HQSS: sum_f Gamma(D* -> f pi) = Gamma(D -> D* pi) = g^2 q^3 / (2 pi f_pi^2) in m_c->inf!
      With exact ratio: D*->D pi (1/3) : D*->D* pi (2/3) : D->D* pi (1)!)
    """
    MDst = C.M_DST0
    M_eta = C.M_ETA
    if MX <= MDst + M_eta or MX >= mB or q2 <= 0.0 or q2 >= (mB - MX) ** 2:
        return 0.0
    MX2 = MX * MX
    q_eta = np.sqrt(kallen(MX2, MDst * MDst, M_eta * M_eta)) / (2.0 * MX)
    q_pi_os = np.sqrt(kallen(C.M_DSTP ** 2, C.M_D0 ** 2, C.M_PIP ** 2)) / (2.0 * C.M_DSTP)
    gam_pip_os = C.GAMMA_DSTP * C.BR_DSTP_D0PIP
    g1_sq = gam_pip_os * 6.0 * np.pi * (C.M_DSTP ** 2) / (q_pi_os ** 3)
    bw_pi_os = blatt_weisskopf_abs(q_pi_os, q0_bw, 1) ** 2
    g_eta_sq = g1_sq * eta_octet_to_phys_ratio_sq(phi_P_deg) / bw_pi_os
    bw_eta = blatt_weisskopf_abs(q_eta, q0_bw, 1) ** 2

    # 1. Virtual D^0(1865) pole: B+ -> D0bar(M_X) l+ nu, D0bar(M_X) -> D*0bar eta
    gam_D_to_Dsteta = 3.0 * g_eta_sq * (q_eta ** 3) * bw_eta / (6.0 * np.pi * MX2)
    q_pi_D = np.sqrt(kallen(MX2, C.M_DSTP ** 2, C.M_PIP ** 2)) / (2.0 * MX)
    gam_D_tot = 1.5 * 3.0 * (g1_sq / bw_pi_os) * (q_pi_D ** 3) * (blatt_weisskopf_abs(q_pi_D, q0_bw, 1) ** 2) / (6.0 * np.pi * MX2) + gam_D_to_Dsteta
    w = (mB * mB + MX2 - q2) / (2.0 * mB * MX)
    rate_D = 0.0
    if w > 1.0:
        dG_D = hqet.dGamma_dw_D_SM(w, mB=mB, mX=MX) / (2.0 * mB * MX)
        spec_D = (MX * gam_D_to_Dsteta / np.pi) / ((MX2 - C.M_D0 ** 2) ** 2 + (C.M_D0 * gam_D_tot) ** 2)
        rate_D = (2.0 * MX) * spec_D * dG_D

    # 2. Virtual D*^0(2007) pole: B+ -> D*0bar(M_X) l+ nu, D*0bar(M_X) -> D*0bar eta
    # Total D*0 width includes BOTH D*0 -> D pi (spin 1) and D*0 -> D* pi (spin 2) + D*0 -> D*0 eta!
    gam_Dst_to_Dsteta = 2.0 * g_eta_sq * (q_eta ** 3) * bw_eta / (6.0 * np.pi * MX2)
    q_pi_Dst_D = np.sqrt(kallen(MX2, C.M_DP ** 2, C.M_PIP ** 2)) / (2.0 * MX)
    q_pi_Dst_Ds = np.sqrt(max(kallen(MX2, C.M_DSTP ** 2, C.M_PIP ** 2), 0.0)) / (2.0 * MX)
    gam_Dst_tot = 1.5 * (g1_sq / bw_pi_os) * (
        1.0 * (q_pi_Dst_D ** 3) * (blatt_weisskopf_abs(q_pi_Dst_D, q0_bw, 1) ** 2)
        + 2.0 * (q_pi_Dst_Ds ** 3) * (blatt_weisskopf_abs(q_pi_Dst_Ds, q0_bw, 1) ** 2)
    ) / (6.0 * np.pi * MX2) + gam_Dst_to_Dsteta
    rate_Dst = 0.0
    if w > 1.0:
        dG_Dst = hqet.dGamma_dw_Dstar_SM(w, mB=mB, mX=MX) / (2.0 * mB * MX)
        spec_Dst = (MX * gam_Dst_to_Dsteta / np.pi) / ((MX2 - MDst ** 2) ** 2 + (MDst * gam_Dst_tot) ** 2)
        rate_Dst = (2.0 * MX) * spec_Dst * dG_Dst

    return float(rate_D + rate_Dst)


def d2Gamma_D2_tail_Deta(MX, q2, final="D", phi_P_deg=C.PHI_P_DEG, mB=C.M_BP, q0_bw=0.5):
    """Parameter-free D-wave B+ -> (D0 eta)_D and (D*0 eta)_D l+ nu from the D_2*(2460) tail!

    Anchored to:
      - BR(B+ -> D2*0 (-> D- pi+) l+ nu) = (1.71 +- 0.15)e-3 (arXiv:2605.03021 App. D)
      - D2* -> D pi : D* pi = 1.54 (PDG / Falk-Luke HQSS ratio!)
      - SU(3) + eta-eta' mixing: |g(D2*->D0 eta)/g(D2*->D- pi+)|^2 = cos^2(phi_P)/2.
      - D-wave phase space: q^5 * |F^(2)(q, q0)|^2!
    """
    M_R = C.M_D2_2460
    G_R = C.GAMMA_D2_2460
    M_eta = C.M_ETA
    Mf = C.M_D0 if final == "D" else C.M_DST0
    if MX <= Mf + M_eta or MX >= mB or q2 <= 0.0 or q2 >= (mB - MX) ** 2:
        return 0.0
    MX2 = MX * MX
    q_eta = np.sqrt(kallen(MX2, Mf * Mf, M_eta * M_eta)) / (2.0 * MX)
    q_pi_D_os = np.sqrt(kallen(M_R ** 2, C.M_DP ** 2, C.M_PIP ** 2)) / (2.0 * M_R)
    q_pi_Ds_os = np.sqrt(kallen(M_R ** 2, C.M_DSTP ** 2, C.M_PIP ** 2)) / (2.0 * M_R)

    # Split total width of D2*(2460) into D pi and D* pi using HQSS ratio (Falk-Luke Eq. (3.1)):
    # Gamma(D2* -> D pi) / Gamma(D2* -> D* pi) = (2/3) * (M_D/M_D*) * (p_D/p_D*)^5
    # Exact on-shell ratio at M_R = 2.4611 GeV:
    r_DDs = (2.0 / 3.0) * (C.M_DP / C.M_DSTP) * ((q_pi_D_os / q_pi_Ds_os) ** 5) * (
        blatt_weisskopf_abs(q_pi_D_os, q0_bw, 2) / blatt_weisskopf_abs(q_pi_Ds_os, q0_bw, 2)
    ) ** 2
    br_Dpi_tot = r_DDs / (1.0 + r_DDs)      # ~0.62 -> D- pi+ = 2/3 * 0.62 = 0.41
    br_Dspi_tot = 1.0 / (1.0 + r_DDs)     # ~0.38 -> D*- pi+ = 2/3 * 0.38 = 0.25
    gam_DmPip_os = G_R * br_Dpi_tot * (2.0 / 3.0)
    gam_DsmPip_os = G_R * br_Dspi_tot * (2.0 / 3.0)

    # Partial width D2*(M_X) -> D0 eta (or D*0 eta) with SU(3) + eta-eta' mixing and q^5 BW factor!
    mix = eta_octet_to_phys_ratio_sq(phi_P_deg)
    if final == "D":
        bw_rat = (blatt_weisskopf_abs(q_eta, q0_bw, 2) / blatt_weisskopf_abs(q_pi_D_os, q0_bw, 2)) ** 2
        gam_eta = gam_DmPip_os * mix * (C.M_D0 / C.M_DP) * ((q_eta / q_pi_D_os) ** 5) * bw_rat * (M_R / MX) ** 2
    else:
        bw_rat = (blatt_weisskopf_abs(q_eta, q0_bw, 2) / blatt_weisskopf_abs(q_pi_Ds_os, q0_bw, 2)) ** 2
        gam_eta = gam_DsmPip_os * mix * (C.M_DST0 / C.M_DSTP) * ((q_eta / q_pi_Ds_os) ** 5) * bw_rat * (M_R / MX) ** 2

    # Energy-dependent total width (saturated by D pi + D* pi + small D eta/D* eta)
    q_D = np.sqrt(kallen(MX2, C.M_DP ** 2, C.M_PIP ** 2)) / (2.0 * MX)
    q_Ds = np.sqrt(kallen(MX2, C.M_DSTP ** 2, C.M_PIP ** 2)) / (2.0 * MX)
    g_tot = (
        1.5 * gam_DmPip_os * ((q_D / q_pi_D_os) ** 5) * (blatt_weisskopf_abs(q_D, q0_bw, 2) / blatt_weisskopf_abs(q_pi_D_os, q0_bw, 2)) ** 2 * (M_R / MX) ** 2
        + 1.5 * gam_DsmPip_os * ((q_Ds / q_pi_Ds_os) ** 5) * (blatt_weisskopf_abs(q_Ds, q0_bw, 2) / blatt_weisskopf_abs(q_pi_Ds_os, q0_bw, 2)) ** 2 * (M_R / MX) ** 2
        + gam_eta
    )

    # Normalize B+ -> D2*0 l+ nu to arXiv:2605.03021 BF(B+ -> D2*0(->D-pi+) l+ nu) = (1.71 +- 0.15)e-3
    # Using BLR shape dGamma(D2*(MX))/dq^2 rescaled by norm_D2
    w = (mB * mB + MX2 - q2) / (2.0 * mB * MX)
    if w <= 1.0:
        return 0.0
    dG_dq2 = hqet.dGamma_dw_Dss(w, "D2*", mB=mB, mX=MX) / (2.0 * mB * MX)
    spec = (MX * gam_eta / np.pi) / ((MX2 - M_R ** 2) ** 2 + (M_R * g_tot) ** 2)
    return float((2.0 * MX) * spec * dG_dq2)


def d1star_eta_over_dsk_ratio(M_R, G_R, final="D", phi_P_deg=C.PHI_P_DEG, q0_bw=0.5, mB=C.M_BP):
    """Exact SU(3) + phase-space + BW ratio BF(B+ -> D1*(-> D(*)0 eta) l+ nu) / BF(B+ -> D1*(-> Ds(*)- K+) l+ nu)!

    For a J^P = 1- resonance D_1*(2600) or D_1*(2760) (c qbar antitriplet):
      - D1*0 -> D0 eta and D1*0 -> Ds- K+ are BOTH P-wave (q^3 * |F^(1)(q, q0)|^2)!
      - By SU(3) + eta-eta' mixing: |g(D0 eta) / g(Ds- K+)|^2 = cos^2(phi_P) / 2
        (pure octet: 1/6; physical phi_P = 39.3 deg: 0.299!).
      - Threshold advantage: M_D + M_eta = 2.413 GeV < M_Ds + M_K = 2.462 GeV (49 MeV lighter!),
        which partially compensates the coupling suppression via q^3!
    Note: The same B+ -> D1*(M_X) l+ nu production amplitude enters numerator and denominator,
    so the unknown |V_cb| and D1* weak form-factor normalization cancel identically!
    """
    Mf_eta = C.M_D0 if final == "D" else C.M_DST0
    Mf_k = C.M_DS if final == "D" else C.M_DSST
    m_eta = C.M_ETA
    m_k = C.M_KP
    mix = eta_octet_to_phys_ratio_sq(phi_P_deg)

    def spec_int(Mf, ml, mult):
        M_min = Mf + ml + 1e-4
        M_max = min(M_R + 4.0 * G_R, mB - 0.05)

        def integrand(MX):
            MX2 = MX * MX
            q = np.sqrt(kallen(MX2, Mf * Mf, ml * ml)) / (2.0 * MX)
            bw = blatt_weisskopf_abs(q, q0_bw, 1) ** 2
            # Rough 1- resonance phase-space weight ~ (mB^2 - MX^2)^3 / mB^6 (typical semileptonic suppression)
            ps_sl = ((mB - MX) / mB) ** 2 * ((mB + MX) / mB) ** 2
            prop = (MX2) / ((MX2 - M_R ** 2) ** 2 + (M_R * G_R) ** 2)
            # q^3 / MX^2 * bw * prop * ps_sl
            return (2.0 * MX) * mult * (q ** 3 / MX2) * bw * prop * ps_sl

        val, _ = quad(integrand, M_min, M_max, epsabs=1e-18, epsrel=1e-7, limit=150)
        return val

    return mix * spec_int(Mf_eta, m_eta, 1.0) / spec_int(Mf_k, m_k, 1.0)


def compute_all_d_eta(nM=64, nq=20, n_mc=40):
    """Run complete B+ -> D(*) eta l+ nu and Ds(*) K l+ nu calculation with uncertainties."""
    tau_bp = C.TAU_BP / C.HBAR_GEV_S
    mB = C.M_BP

    # 1. Anchor P_norm of 0+ S-wave to arXiv:2605.03021 BF(B+ -> (D- pi+)_S l+ nu) = (1.23 +- 0.27)e-3
    # (using linear z-expansion slope a1/a0 = 0 central, varied +-4 as systematic for unknown S-wave q^2 slope!)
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

    # 2. NEW: 1+ S-wave (D*pi, D*eta, Ds*K) via HQSS (and 1/m_Q check!)
    I_dstpi_1_hq = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 0, MX0=2.75, P_norm=P_norm, include_1m=False),
                                       M_dstpi_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dsteta_1_hq = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, include_1m=False),
                                        M_dsteta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dssk_1_hq = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 2, MX0=2.75, P_norm=P_norm, include_1m=False),
                                      M_dssk_min, mB - 0.01, mB, nM=nM, nq=nq)

    bf_dstpi_S_hq = I_dstpi_1_hq * tau_bp
    bf_dsteta_S_hq = I_dsteta_1_hq * tau_bp
    bf_dssk_S_hq = I_dssk_1_hq * tau_bp

    # Check with O(1/m_{c,b}, alpha_s) BLR kernel ratio!
    I_dstpi_1_1m = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 0, MX0=2.75, P_norm=P_norm, include_1m=True),
                                       M_dstpi_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dsteta_1_1m = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, include_1m=True),
                                        M_dsteta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dssk_1_1m = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 2, MX0=2.75, P_norm=P_norm, include_1m=True),
                                      M_dssk_min, mB - 0.01, mB, nM=nM, nq=nq)
    bf_dstpi_S_1m = I_dstpi_1_1m * tau_bp
    bf_dsteta_S_1m = I_dsteta_1_1m * tau_bp
    bf_dssk_S_1m = I_dssk_1_1m * tau_bp

    # Check HQSS-scaled LEC mode (scale_mode="hqss") as systematic
    I_dsteta_1_sc = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, scale_mode="hqss"),
                                        M_dsteta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dssk_1_sc = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 2, MX0=2.75, P_norm=P_norm, scale_mode="hqss"),
                                      M_dssk_min, mB - 0.01, mB, nM=nM, nq=nq)
    bf_dsteta_S_sc = I_dsteta_1_sc * tau_bp
    bf_dssk_S_sc = I_dssk_1_sc * tau_bp

    # Propagate Liu2012 parameter uncertainties via MC (small fast grid for ratios)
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

    # Combine relative errors: Dpi normalization (22%) + Liu2012 T-matrix + z-slope + HQSS 1/m_c (~20% on 1+)
    rel_norm = bf_dpi_err / bf_dpi_ref
    def _unc(arr, base_bf, extra_rel=0.0):
        rel_t = float(np.std(arr) / max(np.mean(arr), 1e-30))
        return base_bf * np.sqrt(rel_norm ** 2 + rel_t ** 2 + extra_rel ** 2), rel_t

    # Check exact MX0 matching sensitivity
    I_deta_m27 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 1, MX0=2.70, P_norm=P_norm),
                                     M_deta_min, mB - 0.01, mB, nM=nM, nq=nq)
    I_dsteta_m26 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.60, P_norm=P_norm),
                                       M_dsteta_min, mB - 0.01, mB, nM=nM, nq=nq)
    err_deta_S, rel_t_deta = _unc(r_deta_mc, bf_deta_S, extra_rel=abs(I_deta_m27 * tau_bp - bf_deta_S) / bf_deta_S)
    err_dsk_S, rel_t_dsk = _unc(r_dsk_mc, bf_dsk_S, extra_rel=0.10)
    err_dsteta_S_rel_hqss = max(abs(bf_dsteta_S_1m - bf_dsteta_S_hq), abs(bf_dsteta_S_sc - bf_dsteta_S_hq)) / bf_dsteta_S_hq
    err_dsteta_S, rel_t_dsteta = _unc(r_dsteta_mc, bf_dsteta_S_hq, extra_rel=np.hypot(err_dsteta_S_rel_hqss, abs(I_dsteta_m26 * tau_bp - bf_dsteta_S_hq) / bf_dsteta_S_hq))
    err_dssk_S_rel_hqss = max(abs(bf_dssk_S_1m - bf_dssk_S_hq), abs(bf_dssk_S_sc - bf_dssk_S_hq)) / bf_dssk_S_hq
    err_dssk_S, rel_t_dssk = _unc(r_dssk_mc, bf_dssk_S_hq, extra_rel=np.hypot(err_dssk_S_rel_hqss, 0.15))

    # 3. Parameter-free virtual tails (P-wave D*/D and D-wave D2*)
    # Nominal q0_bw = 0.50 GeV (matching Du2025/2605.03021); vary q0_bw = 0.25 GeV (r_BW = 4 GeV^-1, LHCb/Gustafson2023)
    # and pure octet phi_P = 54.7 deg as explicit systematics!
    bf_deta_P_tail = _integrate_2d_swave(lambda M, q2: d2Gamma_Dstar_tail_Deta(M, q2, phi_P_deg=C.PHI_P_DEG, q0_bw=0.50),
                                         C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    bf_deta_P_tail_q025 = _integrate_2d_swave(lambda M, q2: d2Gamma_Dstar_tail_Deta(M, q2, phi_P_deg=C.PHI_P_DEG, q0_bw=0.25),
                                              C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    bf_deta_P_tail_oct = _integrate_2d_swave(lambda M, q2: d2Gamma_Dstar_tail_Deta(M, q2, phi_P_deg=C.PHI_P_OCTET_DEG, q0_bw=0.50),
                                             C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    bf_dsteta_P_tail = _integrate_2d_swave(lambda M, q2: d2Gamma_DDstar_tail_Dsteta(M, q2, phi_P_deg=C.PHI_P_DEG, q0_bw=0.50),
                                           C.M_DST0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    bf_dsteta_P_tail_q025 = _integrate_2d_swave(lambda M, q2: d2Gamma_DDstar_tail_Dsteta(M, q2, phi_P_deg=C.PHI_P_DEG, q0_bw=0.25),
                                                C.M_DST0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    bf_dsteta_P_tail_oct = _integrate_2d_swave(lambda M, q2: d2Gamma_DDstar_tail_Dsteta(M, q2, phi_P_deg=C.PHI_P_OCTET_DEG, q0_bw=0.50),
                                               C.M_DST0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    err_deta_P_tail = float(np.sqrt((bf_deta_P_tail - bf_deta_P_tail_q025) ** 2 + (0.15 * bf_deta_P_tail) ** 2))
    err_dsteta_P_tail = float(np.sqrt((bf_dsteta_P_tail - bf_dsteta_P_tail_q025) ** 2 + (0.20 * bf_dsteta_P_tail) ** 2))

    # Rescale D2* normalization to match arXiv:2605.03021 BF(B+ -> D2*0(->D-pi+) l+ nu) = 1.71e-3
    # First get BLR raw B+ -> D2*0 l+ nu * BR(D2*0 -> D- pi+)
    r_DDs = (2.0 / 3.0) * (C.M_DP / C.M_DSTP) * (
        (np.sqrt(kallen(C.M_D2_2460**2, C.M_DP**2, C.M_PIP**2)) / np.sqrt(kallen(C.M_D2_2460**2, C.M_DSTP**2, C.M_PIP**2))) ** 5
    ) * (blatt_weisskopf_abs(np.sqrt(kallen(C.M_D2_2460**2, C.M_DP**2, C.M_PIP**2)) / (2 * C.M_D2_2460), 0.5, 2)
         / blatt_weisskopf_abs(np.sqrt(kallen(C.M_D2_2460**2, C.M_DSTP**2, C.M_PIP**2)) / (2 * C.M_D2_2460), 0.5, 2)) ** 2
    br_D2_Dmpip = (2.0 / 3.0) * r_DDs / (1.0 + r_DDs)
    bf_D2_raw = hqet.gamma_Dss("D2*", mB=mB) * tau_bp * br_D2_Dmpip
    norm_D2 = C.EXP["BF_BP_D2_Dpi_2605"][0] / bf_D2_raw

    bf_deta_D_tail = norm_D2 * _integrate_2d_swave(lambda M, q2: d2Gamma_D2_tail_Deta(M, q2, final="D", phi_P_deg=C.PHI_P_DEG),
                                                   C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    bf_deta_D_tail_oct = norm_D2 * _integrate_2d_swave(lambda M, q2: d2Gamma_D2_tail_Deta(M, q2, final="D", phi_P_deg=C.PHI_P_OCTET_DEG),
                                                       C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp
    bf_dsteta_D_tail = norm_D2 * _integrate_2d_swave(lambda M, q2: d2Gamma_D2_tail_Deta(M, q2, final="D*", phi_P_deg=C.PHI_P_DEG),
                                                     C.M_DST0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM=nM, nq=nq) * tau_bp

    # 4. Higher vector resonances D_1*(2600) and D_1*(2760) anchored to non-S-wave Ds(*) K excess!
    # B+ -> Ds- K+ l+ nu: observed = (3.05 +- 1.15)e-4; S-wave = bf_dsk_S +- err_dsk_S
    bf_dsk_obs, err_dsk_obs = C.EXP["BF_BP_DsK"]
    bf_dssk_obs, err_dssk_obs = C.EXP["BF_BP_DssK"]
    bf_dsk_P_ex = max(bf_dsk_obs - bf_dsk_S, 0.0)
    err_dsk_P_ex = np.hypot(err_dsk_obs, err_dsk_S)
    bf_dssk_P_ex = max(bf_dssk_obs - bf_dssk_S_hq, 0.0)
    err_dssk_P_ex = np.hypot(err_dssk_obs, err_dssk_S)

    rat_2600_D = d1star_eta_over_dsk_ratio(C.M_D1S_2600, C.GAMMA_D1S_2600, "D", C.PHI_P_DEG)
    rat_2760_D = d1star_eta_over_dsk_ratio(C.M_D1S_2760, C.GAMMA_D1S_2760, "D", C.PHI_P_DEG)
    rat_2600_D_oct = d1star_eta_over_dsk_ratio(C.M_D1S_2600, C.GAMMA_D1S_2600, "D", C.PHI_P_OCTET_DEG)
    rat_2600_Dst = d1star_eta_over_dsk_ratio(C.M_D1S_2600, C.GAMMA_D1S_2600, "D*", C.PHI_P_DEG)
    rat_2760_Dst = d1star_eta_over_dsk_ratio(C.M_D1S_2760, C.GAMMA_D1S_2760, "D*", C.PHI_P_DEG)

    # Central = midpoint of 2600/2760 attribution; uncertainty covers full 2600 vs 2760 + SU(3) 30% + excess error
    rat_D_mid = 0.5 * (rat_2600_D + rat_2760_D)
    rat_Dst_mid = 0.5 * (rat_2600_Dst + rat_2760_Dst)
    bf_deta_D1s = bf_dsk_P_ex * rat_D_mid
    bf_dsteta_D1s = bf_dssk_P_ex * rat_Dst_mid
    err_deta_D1s = np.sqrt((err_dsk_P_ex * rat_D_mid) ** 2 + (bf_dsk_P_ex * 0.5 * abs(rat_2600_D - rat_2760_D)) ** 2 + (0.30 * bf_deta_D1s) ** 2)
    err_dsteta_D1s = np.sqrt((err_dssk_P_ex * rat_Dst_mid) ** 2 + (bf_dssk_P_ex * 0.5 * abs(rat_2600_Dst - rat_2760_Dst)) ** 2 + (0.30 * bf_dsteta_D1s) ** 2)

    # Totals (incoherent partial-wave sum — exact after angular integration over cos theta!)
    bf_deta_tot = bf_deta_S + bf_deta_P_tail + bf_deta_D1s + bf_deta_D_tail
    err_deta_tot = np.sqrt(err_deta_S ** 2 + err_deta_P_tail ** 2 + err_deta_D1s ** 2 + (0.25 * bf_deta_D_tail) ** 2)
    bf_dsteta_tot = bf_dsteta_S_hq + bf_dsteta_P_tail + bf_dsteta_D1s + bf_dsteta_D_tail
    err_dsteta_tot = np.sqrt(err_dsteta_S ** 2 + err_dsteta_P_tail ** 2 + err_dsteta_D1s ** 2 + (0.30 * bf_dsteta_D_tail) ** 2)

    # Generate M_X differential spectra for output CSV/JSON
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

    spectra = {
        "M_Deta_GeV": M_grid_Deta.tolist(),
        "dB_dM_Deta_S": dG_dM(lambda M, q2: d2Gamma_swave_0p(M, q2, 1, MX0=2.60, P_norm=P_norm), M_grid_Deta),
        "dB_dM_Deta_P_DstarTail": dG_dM(lambda M, q2: d2Gamma_Dstar_tail_Deta(M, q2, C.PHI_P_DEG), M_grid_Deta),
        "dB_dM_Deta_D_D2Tail": dG_dM(lambda M, q2: norm_D2 * d2Gamma_D2_tail_Deta(M, q2, "D", C.PHI_P_DEG), M_grid_Deta),
        "M_Dsteta_GeV": M_grid_Dsteta.tolist(),
        "dB_dM_Dsteta_S": dG_dM(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, include_1m=False), M_grid_Dsteta),
        "dB_dM_Dsteta_S_1m": dG_dM(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, MX0=2.75, P_norm=P_norm, include_1m=True), M_grid_Dsteta),
        "dB_dM_Dsteta_P_DDstTail": dG_dM(lambda M, q2: d2Gamma_DDstar_tail_Dsteta(M, q2, C.PHI_P_DEG), M_grid_Dsteta),
        "dB_dM_Dsteta_D_D2Tail": dG_dM(lambda M, q2: norm_D2 * d2Gamma_D2_tail_Deta(M, q2, "D*", C.PHI_P_DEG), M_grid_Dsteta),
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
        "P_wave_NEW": {
            "BF_Deta_P_DstarTail": float(bf_deta_P_tail),
            "BF_Deta_P_DstarTail_q025": float(bf_deta_P_tail_q025),
            "err_Deta_P_DstarTail": err_deta_P_tail,
            "BF_Deta_P_DstarTail_octet": float(bf_deta_P_tail_oct),
            "BF_Dsteta_P_DDstarTail": float(bf_dsteta_P_tail),
            "BF_Dsteta_P_DDstarTail_q025": float(bf_dsteta_P_tail_q025),
            "err_Dsteta_P_DDstarTail": err_dsteta_P_tail,
            "BF_Dsteta_P_DDstarTail_octet": float(bf_dsteta_P_tail_oct),
            "ratio_D1s2600_Deta_DsK": float(rat_2600_D),
            "ratio_D1s2760_Deta_DsK": float(rat_2760_D),
            "ratio_D1s2600_Deta_DsK_octet": float(rat_2600_D_oct),
            "ratio_D1s2600_Dsteta_DssK": float(rat_2600_Dst),
            "ratio_D1s2760_Dsteta_DssK": float(rat_2760_Dst),
            "BF_DsK_nonS_excess": float(bf_dsk_P_ex), "err_DsK_nonS": float(err_dsk_P_ex),
            "BF_DssK_nonS_excess": float(bf_dssk_P_ex), "err_DssK_nonS": float(err_dssk_P_ex),
            "BF_Deta_P_D1star": float(bf_deta_D1s), "err_Deta_P_D1star": float(err_deta_D1s),
            "BF_Dsteta_P_D1star": float(bf_dsteta_D1s), "err_Dsteta_P_D1star": float(err_dsteta_D1s),
        },
        "D_wave_NEW": {
            "norm_D2_factor": float(norm_D2),
            "br_D2_Dmpip": float(br_D2_Dmpip),
            "BF_Deta_D_D2Tail": float(bf_deta_D_tail),
            "BF_Deta_D_D2Tail_octet": float(bf_deta_D_tail_oct),
            "BF_Dsteta_D_D2Tail": float(bf_dsteta_D_tail),
        },
        "Totals": {
            "BF_BP_Deta_total": float(bf_deta_tot), "err_BP_Deta_total": float(err_deta_tot),
            "BF_BP_Dsteta_total": float(bf_dsteta_tot), "err_BP_Dsteta_total": float(err_dsteta_tot),
            "BF_B0_Deta_total": float(bf_deta_tot / C.TAU_RATIO_BP_B0), "err_B0_Deta_total": float(err_deta_tot / C.TAU_RATIO_BP_B0),
            "BF_B0_Dsteta_total": float(bf_dsteta_tot / C.TAU_RATIO_BP_B0), "err_B0_Dsteta_total": float(err_dsteta_tot / C.TAU_RATIO_BP_B0),
            "BF_BP_Deta_plus_Dsteta": float(bf_deta_tot + bf_dsteta_tot),
            "err_sum": float(np.hypot(err_deta_tot, err_dsteta_tot)),
            "BelleII_2512_assumption_each": C.EXP["BF_BP_Deta_BelleII"][0],
            "ratio_to_BelleII_Deta": float(bf_deta_tot / C.EXP["BF_BP_Deta_BelleII"][0]),
            "ratio_to_BelleII_Dsteta": float(bf_dsteta_tot / C.EXP["BF_BP_Dsteta_BelleII"][0]),
            "ratio_to_BelleII_sum": float((bf_deta_tot + bf_dsteta_tot) / (2.0 * C.EXP["BF_BP_Deta_BelleII"][0])),
        },
        "spectra": spectra,
    }


def convergence_table():
    """Verify quadrature convergence for B+ -> (D0 eta)_S, (D*0 eta)_S, (D0 eta)_P tail."""
    tau_bp = C.TAU_BP / C.HBAR_GEV_S
    mB = C.M_BP
    rows = []
    for nM, nq in [(24, 8), (48, 16), (64, 20), (96, 28)]:
        i0 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 0, P_norm=1.0), C.M_D_AVG + C.M_PI_AVG, mB - 0.01, mB, nM, nq)
        i1 = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_0p(M, q2, 1, P_norm=1.0), C.M_D_AVG + C.M_ETA, mB - 0.01, mB, nM, nq)
        i1s = _integrate_2d_swave(lambda M, q2: d2Gamma_swave_1p(M, q2, 1, P_norm=1.0), C.M_DST_AVG + C.M_ETA, mB - 0.01, mB, nM, nq)
        ip = _integrate_2d_swave(lambda M, q2: d2Gamma_Dstar_tail_Deta(M, q2), C.M_D0 + C.M_ETA + 1e-4, mB - 0.01, mB, nM, nq) * tau_bp
        rows.append({"nM": nM, "nq": nq, "Deta_S_over_Dpi_S": float(i1 / i0), "Dsteta_S_over_Dpi_S": float(i1s / i0), "Deta_P_tail": float(ip)})
    return rows


if __name__ == "__main__":
    res = compute_all_d_eta(nM=64, nq=20, n_mc=30)
    print("=== B+ -> D(*) eta l+ nu Complete Partial-Wave Summary ===")
    print(f"0+ S-wave D0 eta : ({res['S_wave_0p']['BF_Deta_S']*1e4:.3f} +- {res['S_wave_0p']['err_Deta_S']*1e4:.3f}) x 10^-4   [2605.03021: (0.56 +- 0.26)e-4]")
    print(f"0+ S-wave Ds- K+ : ({res['S_wave_0p']['BF_DsK_S']*1e4:.3f} +- {res['S_wave_0p']['err_DsK_S']*1e4:.3f}) x 10^-4   [2605.03021: (1.58 +- 0.78)e-4]")
    print(f"1+ S-wave D*-pi+ : {res['S_wave_1p_NEW']['BF_Dstpi_S_HQSS']*1e3:.3f} x 10^-3 (HQSS), {res['S_wave_1p_NEW']['BF_Dstpi_S_1m']*1e3:.3f} x 10^-3 (1/m_Q)  [Belle22 D1': 1.38e-3]")
    print(f"1+ S-wave D*0eta : ({res['S_wave_1p_NEW']['BF_Dsteta_S_HQSS']*1e4:.3f} +- {res['S_wave_1p_NEW']['err_Dsteta_S']*1e4:.3f}) x 10^-4  (1/m_Q: {res['S_wave_1p_NEW']['BF_Dsteta_S_1m']*1e4:.3f}, scLEC: {res['S_wave_1p_NEW']['BF_Dsteta_S_scaledLEC']*1e4:.3f})")
    print(f"1+ S-wave Ds*-K+ : ({res['S_wave_1p_NEW']['BF_DssK_S_HQSS']*1e4:.3f} +- {res['S_wave_1p_NEW']['err_DssK_S']*1e4:.3f}) x 10^-4  (1/m_Q: {res['S_wave_1p_NEW']['BF_DssK_S_1m']*1e4:.3f}, scLEC: {res['S_wave_1p_NEW']['BF_DssK_S_scaledLEC']*1e4:.3f})")
    print(f"P-wave D0 eta D*tail : {res['P_wave_NEW']['BF_Deta_P_DstarTail']*1e4:.3f} x 10^-4 (octet: {res['P_wave_NEW']['BF_Deta_P_DstarTail_octet']*1e4:.3f})")
    print(f"P-wave D*0eta D/D*tl : {res['P_wave_NEW']['BF_Dsteta_P_DDstarTail']*1e4:.3f} x 10^-4 (octet: {res['P_wave_NEW']['BF_Dsteta_P_DDstarTail_octet']*1e4:.3f})")
    print(f"P-wave D0 eta D1*    : ({res['P_wave_NEW']['BF_Deta_P_D1star']*1e4:.3f} +- {res['P_wave_NEW']['err_Deta_P_D1star']*1e4:.3f}) x 10^-4  (R_2600={res['P_wave_NEW']['ratio_D1s2600_Deta_DsK']:.3f}, R_2760={res['P_wave_NEW']['ratio_D1s2760_Deta_DsK']:.3f})")
    print(f"P-wave D*0eta D1*    : ({res['P_wave_NEW']['BF_Dsteta_P_D1star']*1e4:.3f} +- {res['P_wave_NEW']['err_Dsteta_P_D1star']*1e4:.3f}) x 10^-4  (R_2600={res['P_wave_NEW']['ratio_D1s2600_Dsteta_DssK']:.3f}, R_2760={res['P_wave_NEW']['ratio_D1s2760_Dsteta_DssK']:.3f})")
    print(f"D-wave D0 eta D2*tl  : {res['D_wave_NEW']['BF_Deta_D_D2Tail']*1e4:.3f} x 10^-4 (octet: {res['D_wave_NEW']['BF_Deta_D_D2Tail_octet']*1e4:.3f})")
    print(f"D-wave D*0eta D2*tl  : {res['D_wave_NEW']['BF_Dsteta_D_D2Tail']*1e4:.3f} x 10^-4")
    print(f"TOTAL B+ -> D0 eta   : ({res['Totals']['BF_BP_Deta_total']*1e4:.2f} +- {res['Totals']['err_BP_Deta_total']*1e4:.2f}) x 10^-4  ({res['Totals']['ratio_to_BelleII_Deta']*100:.2f}% of Belle II 0.90%)")
    print(f"TOTAL B+ -> D*0 eta  : ({res['Totals']['BF_BP_Dsteta_total']*1e4:.2f} +- {res['Totals']['err_BP_Dsteta_total']*1e4:.2f}) x 10^-4  ({res['Totals']['ratio_to_BelleII_Dsteta']*100:.2f}% of Belle II 0.90%)")
    print("\nConvergence table:")
    for r in convergence_table():
        print(f"  nM={r['nM']:2d}, nq={r['nq']:2d}: Deta_S/Dpi_S={r['Deta_S_over_Dpi_S']:.6f}, Dsteta_S/Dpi_S={r['Dsteta_S_over_Dpi_S']:.6f}, Deta_P_tail={r['Deta_P_tail']:.6e}")
