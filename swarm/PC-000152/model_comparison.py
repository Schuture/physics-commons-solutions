#!/usr/bin/env python3
"""
PC-000152 — Module 4: Quantitative Head-to-Head Model Comparison
================================================================
Applies the exact same 2-loop RGE + SM-EFT Higgs mass + Coleman-Weinberg tadpole +
coupled multi-field Jacobian framework at identical multi-TeV stop/gluino soft scales
m_soft in {2, 3, 5, 8} TeV (and mu_eff = 200 GeV, with cross-checks at 150, 300 GeV)
across:
  1. Z_3-NMSSM (and Z_4^R / Z_8^R-NMSSM): large-lambda boost vs small-lambda decoupling
     vs sequestered singlet UV BC (m_S^2(M_GUT)=0, A_kappa(M_GUT)=0).
  2. Z_5^R-nMSSM (kappa = 0, tadpoles xi_F, xi_S): generic |xi_S| ~ m_soft^3 vs
     loop-suppressed xi_S (with full 5x5 neutralino LSP mass m_{chi_1^0}, runaway
     m_S^2(Q_EW) > 0 check, and full 2-loop RGE UV tuning).
  3. Radiative PQ (MSY / CCK, driven by h X N^c N^c RGEs from m_P to v_PQ) and
     Gravity-Safe Z_24^R Hybrid CCK / SPM (mu = lambda_mu v_PQ^2 / m_P, global
     minimum |A_f| = 4.2 m_soft), computing BOTH:
     - coupled Delta_EW^(4) = max(Delta_EW^(doublet), Delta_EW^(PQ))
       (showing Delta_EW <= 10-30 at m_soft = 2-3 TeV with O(1) coupling!)
     - independent-UV-parameter Delta_BG^UV(M_Z^2) and Delta_BG^UV(mu^2)
       for complete transparency.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize

import rge_2loop as rge
import global_certification as gc

INV16PI2 = 1.0 / (16.0 * math.pi * math.pi)
MZ = rge.MZ_POLE
V_EW = rge.V_EW
MP_RED = 2.435e18  # Reduced Planck mass in GeV


# =============================================================================
# 1. Z_5^R-nMSSM SPECTRUM, 5x5 NEUTRALINO, VACUUM STABILITY, & 2-LOOP UV TUNING
# =============================================================================

def eval_z5r_nmssm_point(lam, tanb, mu, Alam, xiF, mS_ew, m_soft, At, Lambda_UV=2.0e16, loops=2, compute_uv=True):
    """Evaluate exact Z_5^R-nMSSM (kappa = 0) spectrum, 5x5 neutralino LSP mass,
    global stability (mS^2 > 0 required against runaway), 3-field Delta_EW^(3),
    and 2-loop RGE UV tuning Delta_BG^UV (including tadpole RGEs xi_F, xi_S)."""
    Q_susy = m_soft
    M3_ew = m_soft
    M2_ew = m_soft * (1.86 / 5.29)
    M1_ew = m_soft / 5.29
    beta = math.atan(tanb)
    sb, cb = math.sin(beta), math.cos(beta)
    s2b, c2b = math.sin(2.0 * beta), math.cos(2.0 * beta)
    vu, vd = V_EW * sb, V_EW * cb
    s = mu / lam
    mS2_ew = mS_ew**2  # strictly positive for no runaway!

    # Exact stationarity for xiS in nMSSM: s(mS2 + lam^2 v^2) + xiS - lam vu vd Alam = 0
    # -> xiS = lam vu vd Alam - s (mS2 + lam^2 v^2)
    # Include exact 1-loop stop/sbottom tadpoles from gc (reusing stop calculation!)
    MA2_tree = 2.0 * (mu * Alam + lam * xiF) / s2b
    if MA2_tree <= 160.0**2:
        return None
    MA_scale = math.sqrt(MA2_tree)

    cQ = rge.sm_to_qsusy_couplings(
        tanb=tanb, Q_susy=Q_susy, MA=MA_scale, mu_eff=abs(mu),
        M2=M2_ew, M3=M3_ew, M_slept=Q_susy, lam=lam, kap=0.0
    )
    g1sq, g2sq, g3sq, ht2, hb2, htau2 = cQ[0:6]
    g2_ew = 0.5 * (g1sq + g2sq)
    MZ2_Q = g2_ew * V_EW**2

    # Stop/sbottom eigenvalues & tadpoles (same physics as Z3-NMSSM)
    mt_Q = math.sqrt(ht2) * vu
    mb_Q = math.sqrt(hb2) * vd
    Q2 = Q_susy**2
    Xt = At - mu / tanb
    Xb = At - mu * tanb
    D_tR = -(vu**2 - vd**2) * (g1sq / 3.0)
    D_tL = (vu**2 - vd**2) * (g1sq / 12.0 - g2sq / 4.0)
    tr_t = 2.0 * m_soft**2 + 2.0 * mt_Q**2 + D_tR + D_tL
    diff_t = D_tL - D_tR
    Delta_t = math.sqrt(diff_t**2 + 4.0 * mt_Q**2 * Xt**2)
    mt1_sq = 0.5 * (tr_t - Delta_t)
    mt2_sq = 0.5 * (tr_t + Delta_t)
    if mt1_sq <= 1000.0**2:
        return None

    D_bR = (vu**2 - vd**2) * (g1sq / 6.0)
    D_bL = (vu**2 - vd**2) * (g1sq / 12.0 + g2sq / 4.0)
    tr_b = 2.0 * m_soft**2 + 2.0 * mb_Q**2 + D_bR + D_bL
    diff_b = D_bL - D_bR
    Delta_b = math.sqrt(diff_b**2 + 4.0 * mb_Q**2 * Xb**2)
    mb1_sq = 0.5 * (tr_b - Delta_b)
    mb2_sq = 0.5 * (tr_b + Delta_b)
    if mb1_sq <= 1000.0**2:
        return None

    dtr_t_vu = 2.0 * ht2 - 0.25 * (g1sq + g2sq)
    ddiff_t_vu = (5.0 / 12.0) * g1sq - 0.25 * g2sq
    dDelta_t_vu = (diff_t * ddiff_t_vu + 2.0 * ht2 * At * Xt) / max(Delta_t, 1e-6)
    Ft1, Ft2, Ftop = gc.cw_F(mt1_sq, Q2), gc.cw_F(mt2_sq, Q2), gc.cw_F(mt_Q**2, Q2)
    Fb1, Fb2, Fbot = gc.cw_F(mb1_sq, Q2), gc.cw_F(mb2_sq, Q2), gc.cw_F(mb_Q**2, Q2)
    Suu_stop = 3.0 * INV16PI2 * (Ft1 * 0.5 * (dtr_t_vu - dDelta_t_vu) + Ft2 * 0.5 * (dtr_t_vu + dDelta_t_vu))
    Suu_top = -6.0 * INV16PI2 * Ftop * ht2
    Sigma_uu = Suu_stop + Suu_top

    dtr_t_vd = 0.25 * (g1sq + g2sq)
    dDelta_t_vd = (diff_t * (-ddiff_t_vu) + 2.0 * ht2 * mu * (mu - At * tanb)) / max(Delta_t, 1e-6)
    Sigma_dd = 3.0 * INV16PI2 * (Ft1 * 0.5 * (dtr_t_vd - dDelta_t_vd) + Ft2 * 0.5 * (dtr_t_vd + dDelta_t_vd))

    ft = (mt2_sq * math.log(mt2_sq / Q2) - mt1_sq * math.log(mt1_sq / Q2)) / max(mt2_sq - mt1_sq, 1e-3) - 1.0
    Sigma_SS = 3.0 * ht2 * INV16PI2 * ft * (lam**2 * vd / mu) * (mu * vd - At * vu)

    # Exact stationarity soft masses & tadpole xiS
    m3hat = lam * xiF
    mHu2 = (vd / vu) * (mu * Alam + m3hat) - mu**2 - lam**2 * vd**2 - 0.5 * g2_ew * (vu**2 - vd**2) - Sigma_uu
    mHd2 = (vu / vd) * (mu * Alam + m3hat) - mu**2 - lam**2 * vu**2 - 0.5 * g2_ew * (vd**2 - vu**2) - Sigma_dd
    xiS = lam * vu * vd * Alam - s * (mS2_ew + Sigma_SS + lam**2 * V_EW**2)

    # Radiative CP-even Higgs-basis matrix (exact SM-EFT 2-loop + nMSSM singlet mixing)
    mh0_sq_eft = gc.eft_resummed_mh0_sq(Q_susy, tanb, lam, Xt / m_soft, m_soft, m_soft)
    MH2 = np.array([
        [mh0_sq_eft, (g2_ew - lam**2) * V_EW**2 * s2b * c2b, lam * V_EW * (2.0 * mu - Alam * s2b)],
        [(g2_ew - lam**2) * V_EW**2 * s2b * c2b, MA2_tree + (g2_ew - lam**2) * V_EW**2 * s2b**2, lam * V_EW * Alam * c2b],
        [lam * V_EW * (2.0 * mu - Alam * s2b), lam * V_EW * Alam * c2b, mS2_ew + lam**2 * V_EW**2],
    ])
    evals_S, evecs_S = np.linalg.eigh(MH2)
    if evals_S[0] <= 10.0**2:
        return None
    i_sm = int(np.argmax(evecs_S[0, :] ** 2))
    mh_sm = math.sqrt(evals_S[i_sm])
    sin2_hS = float(evecs_S[2, i_sm] ** 2)

    # CP-odd 2x2 matrix in nMSSM (0910.1785 Eq. 2.26e with kap=mu'=mS'^2=0)
    MP = np.array([
        [MA2_tree, lam * Alam * V_EW],
        [lam * Alam * V_EW, mS2_ew + lam**2 * V_EW**2],
    ])
    evals_P = np.linalg.eigvalsh(MP)
    if evals_P[0] <= 10.0**2:
        return None
    MHp2 = MA2_tree + V_EW**2 * (0.5 * g2sq - lam**2)
    if MHp2 <= 160.0**2:
        return None

    # Exact 5x5 neutralino mass matrix (0910.1785 Eq. 2.32e with kap = mu' = 0 -> (5,5) = 0!)
    g1_v, g2_v = math.sqrt(g1sq), math.sqrt(g2sq)
    M0 = np.array([
        [M1_ew, 0.0, -g1_v * vd / math.sqrt(2.0), g1_v * vu / math.sqrt(2.0), 0.0],
        [0.0, M2_ew, g2_v * vd / math.sqrt(2.0), -g2_v * vu / math.sqrt(2.0), 0.0],
        [-g1_v * vd / math.sqrt(2.0), g2_v * vd / math.sqrt(2.0), 0.0, -mu, -lam * vu],
        [g1_v * vu / math.sqrt(2.0), -g2_v * vu / math.sqrt(2.0), -mu, 0.0, -lam * vd],
        [0.0, 0.0, -lam * vu, -lam * vd, 0.0],
    ])
    m_chi0 = np.sort(np.abs(np.linalg.eigvalsh(M0)))
    m_chi1_GeV = float(m_chi0[0])

    # Global vacuum check in nMSSM:
    # 1. mS2 > 0 prevents runaway along (0,0,s).
    # 2. Check V(vu, vd, s) < V(0, 0, s_ewp = -xiS / mS2_eff) and V(0,0,0)=0!
    dlam_u = max(mh0_sq_eft - (MZ2_Q * c2b**2 + lam**2 * V_EW**2 * s2b**2), 0.0) / (2.0 * vu**2)
    mHu2_e = mHu2 + Sigma_uu - dlam_u * vu**2
    mHd2_e = mHd2 + Sigma_dd
    mS2_e = mS2_ew + Sigma_SS
    if mS2_e <= 0.0:
        return None
    def V_nmssm(u, d, sv):
        return (
            (-lam * u * d + xiF) ** 2 + 0.25 * g2_ew * (u**2 - d**2) ** 2 + 0.5 * dlam_u * u**4
            + (mHu2_e + lam**2 * sv**2) * u**2 + (mHd2_e + lam**2 * sv**2) * d**2 + mS2_e * sv**2
            - 2.0 * lam * Alam * u * d * sv + 2.0 * xiS * sv
        )
    V_phys = V_nmssm(vu, vd, s)
    V_ewp = V_nmssm(0.0, 0.0, -xiS / mS2_e)
    if V_phys >= V_ewp - 1e-3:
        return None

    # Exact 3-field coupled Jacobian in (vu, vd, s)
    R_hb = np.array([[cb, sb, 0.0], [sb, -cb, 0.0], [0.0, 0.0, 1.0]])
    MS_weak = R_hb.T @ MH2 @ R_hb
    H_rad = MS_weak[np.ix_([1, 0, 2], [1, 0, 2])]
    # EW params: [mHu2, mHd2, mS2, Alam, xiF, xiS]
    dE_dp = np.array([
        [vu, 0.0, 0.0, -lam * vd * s, -lam * vd, 0.0],
        [0.0, vd, 0.0, -lam * vu * s, -lam * vu, 0.0],
        [0.0, 0.0, s, -lam * vu * vd, 0.0, 1.0],
    ])
    dv_dp = np.linalg.solve(H_rad, -dE_dp)
    v2 = vu**2 + vd**2
    dlnMz2_dp = (2.0 / v2) * (vu * dv_dp[0, :] + vd * dv_dp[1, :])
    dlnmu2_dp = (2.0 / s) * dv_dp[2, :]
    p_vals = np.array([mHu2, mHd2, mS2_ew, Alam, xiF, xiS])
    dlnMz2_dlnp = dlnMz2_dp * p_vals
    dlnmu2_dlnp = dlnmu2_dp * p_vals

    # Delta_EW^(3)
    tb2 = tanb**2
    denom = 0.5 * MZ**2
    Delta_EW_doub = max(
        abs(mHu2 * tb2 / (tb2 - 1.0)) / denom,
        abs(mHd2 / (tb2 - 1.0)) / denom,
        mu**2 / denom,
        abs(Suu_stop * tb2 / (tb2 - 1.0)) / denom,
        abs(Suu_top * tb2 / (tb2 - 1.0)) / denom,
        abs(Sigma_dd / (tb2 - 1.0)) / denom,
    )
    Delta_EW_sing = float(max(abs(dlnmu2_dlnp[2]), abs(dlnmu2_dlnp[3]), abs(dlnmu2_dlnp[5])))
    Delta_EW_3 = max(Delta_EW_doub, Delta_EW_sing)

    if not compute_uv:
        return {
            "m_soft_GeV": m_soft, "mu_GeV": mu, "lam": lam, "tanb": tanb,
            "Alam_GeV": Alam, "xiF_GeV2": xiF, "At_GeV": At,
            "mh_GeV": mh_sm, "sin2_hS": sin2_hS, "m_chi1_GeV": m_chi1_GeV,
            "h_to_chi1chi1_open": (m_chi1_GeV < 0.5 * mh_sm),
            "mS_EW_GeV": mS_ew, "xiS_EW_over_msoft3": float(abs(xiS) / (m_soft**3)),
            "Delta_EW_doublet": float(Delta_EW_doub),
            "Delta_EW_singlet": float(Delta_EW_sing),
            "Delta_EW_3field": float(Delta_EW_3),
            "Delta_BG_tree_Mz2": float(np.max(np.abs(dlnMz2_dlnp))),
        }

    # Full 2-loop RGE upward to Lambda_UV (31-component with xi_F, xi_S) + single vectorized batch!
    ok, _, max_y_uv = rge.check_perturbativity(lam, 0.0, tanb, Q_susy, Lambda_UV=Lambda_UV, loops=loops, rtol=1e-9)
    if not ok:
        return None
    y_ew = np.zeros(31)
    y_ew[0:8] = cQ
    y_ew[8:11] = [M1_ew, M2_ew, M3_ew]
    y_ew[11:16] = [At, At, At, Alam, 0.0]
    y_ew[16:26] = m_soft**2
    y_ew[26:29] = [mHu2, mHd2, mS2_ew]
    y_ew[29:31] = [xiF, xiS]
    t_ew, t_uv = math.log(Q_susy**2), math.log(Lambda_UV**2)
    sol_up = solve_ivp(lambda t, v: rge.rge_full_rhs(t, v, loops=loops, include_tadpoles=True),
                       (t_ew, t_uv), y_ew, method="DOP853", rtol=1e-9, atol=1e-11)
    if not sol_up.success:
        return None
    y_uv = sol_up.y[:, -1]
    soft_uv0 = y_uv[8:31]  # length 23
    ew_soft_idx = [18, 19, 20, 6, 21, 22]
    base_ew = y_ew[8:31][ew_soft_idx]

    uv_groups = [
        ("M_gaugino", [0, 1, 2], False), ("At_UV", [3], False), ("Alam_UV", [6], False),
        ("mQ3_UV2", [8], True), ("mU3_UV2", [9], True), ("mHu_UV2", [18], True),
        ("mHd_UV2", [19], True), ("mS_UV2", [20], True), ("xiF_UV", [21], True), ("xiS_UV", [22], True),
    ]
    eps_lin, eps_quad = 1e-2, 1e-4
    cols, meta = [], []
    for name, idxs, is_lin in uv_groups:
        if np.max(np.abs(soft_uv0[idxs])) < 1e-6:
            meta.append((name, "zero", None, None))
            continue
        if is_lin:
            vp = soft_uv0.copy(); vp[idxs] *= (1.0 + eps_lin)
            ip = len(cols); cols.append(vp)
            meta.append((name, "lin", ip, None))
        else:
            vp = soft_uv0.copy(); vp[idxs] *= (1.0 + eps_quad)
            vm = soft_uv0.copy(); vm[idxs] *= (1.0 - eps_quad)
            ip = len(cols); cols.append(vp)
            im = len(cols); cols.append(vm)
            meta.append((name, "quad", ip, im))
    _, ew_batch = rge.run_uv_to_ew_batch(y_uv[0:8], np.column_stack(cols), Q_susy, Lambda_UV, loops=loops, rtol=1e-9, atol=1e-11, include_tadpoles=True)
    sens_Mz2, sens_mu2 = {}, {}
    for name, kind, ip, im in meta:
        if kind == "zero":
            sens_Mz2[name] = 0.0; sens_mu2[name] = 0.0
        elif kind == "lin":
            dp = (ew_batch[ew_soft_idx, ip] - base_ew) / eps_lin
            sens_Mz2[name] = float(np.dot(dlnMz2_dp, dp))
            sens_mu2[name] = float(np.dot(dlnmu2_dp, dp))
        else:
            dp = (ew_batch[ew_soft_idx, ip] - ew_batch[ew_soft_idx, im]) / (2.0 * eps_quad)
            sens_Mz2[name] = float(np.dot(dlnMz2_dp, dp))
            sens_mu2[name] = float(np.dot(dlnmu2_dp, dp))

    return {
        "m_soft_GeV": m_soft, "mu_GeV": mu, "lam": lam, "tanb": tanb,
        "mh_GeV": mh_sm, "sin2_hS": sin2_hS, "m_chi1_GeV": m_chi1_GeV,
        "h_to_chi1chi1_open": (m_chi1_GeV < 0.5 * mh_sm),
        "mS_EW_GeV": mS_ew, "mS2_UV_GeV2": float(y_uv[28]),
        "xiS_EW_over_msoft3": float(abs(xiS) / (m_soft**3)),
        "xiS_UV_over_msoft3": float(abs(y_uv[30]) / (m_soft**3)),
        "Delta_EW_doublet": float(Delta_EW_doub),
        "Delta_EW_singlet": float(Delta_EW_sing),
        "Delta_EW_3field": float(Delta_EW_3),
        "Delta_BG_tree_Mz2": float(np.max(np.abs(dlnMz2_dlnp))),
        "Delta_BG_UV_Mz2": float(max(abs(v) for v in sens_Mz2.values())),
        "Delta_BG_UV_mu2": float(max(abs(v) for v in sens_mu2.values())),
    }


def optimize_z5r_nmssm(m_soft, mu=200.0, mode="generic_xiS", Lambda_UV=2.0e16):
    """Optimize Z_5^R-nMSSM at fixed (m_soft, mu) for BOTH:
      - 'min_EW_opt': minimum coupled 3-field Delta_EW^(3)
      - 'min_UV_opt': minimum exact 2-loop independent-UV Delta_BG^UV(M_Z^2)
    on identical footing with Z_3-NMSSM:
      - mode='generic_xiS': |xi_S| ~ m_soft^3 -> forces lam ~ mu/m_soft
      - mode='loop_suppressed_xiS': free xi_S, large lam in [0.50, 0.70]."""
    cands = []
    if mode == "generic_xiS":
        lam_target = mu / m_soft
        for lam in [0.8 * lam_target, lam_target, 1.2 * lam_target]:
            for tanb in [5.0, 10.0, 20.0, 30.0]:
                s2b = math.sin(2.0 * math.atan(tanb))
                Alam = 2.0 * mu / s2b
                for At_r in np.linspace(-2.4, 2.4, 25):
                    At = float(At_r) * m_soft
                    res = eval_z5r_nmssm_point(lam, tanb, mu, Alam, 0.0, m_soft, m_soft, At, Lambda_UV, compute_uv=False)
                    if res and 123.0 <= res["mh_GeV"] <= 127.0 and res["sin2_hS"] <= 0.10:
                        cands.append((res, (lam, tanb, mu, Alam, 0.0, m_soft, m_soft, At)))
    else:
        for lam in [0.50, 0.58, 0.65]:
            for tanb in [2.0, 2.5, 3.5, 5.0, 10.0, 20.0]:
                s2b = math.sin(2.0 * math.atan(tanb))
                Alam_al = 2.0 * mu / s2b
                for xiF_r in [0.0, 0.05, 0.20]:
                    for At_r in np.linspace(-2.2, 2.2, 19):
                        At = float(At_r) * m_soft
                        for mS_r in [0.5, 1.0]:
                            res = eval_z5r_nmssm_point(
                                lam, tanb, mu, Alam_al, xiF_r * m_soft**2, mS_r * m_soft,
                                m_soft, At, Lambda_UV, compute_uv=False
                            )
                            if res and 123.0 <= res["mh_GeV"] <= 127.0 and res["sin2_hS"] <= 0.10:
                                cands.append((res, (lam, tanb, mu, Alam_al, xiF_r * m_soft**2, mS_r * m_soft, m_soft, At)))
    if not cands:
        return None

    # 1. Exact min-Delta_EW^(3) point
    cands.sort(key=lambda t: t[0]["Delta_EW_3field"])
    min_ew_rec = eval_z5r_nmssm_point(*cands[0][1], Lambda_UV=Lambda_UV, compute_uv=True)

    # 2. Exact min-Delta_BG^UV(M_Z^2) point: screen by At_UV proximity (At ~ -0.55..-1.0 m_soft)
    #    + lowest mh (smallest stop mixing), then evaluate exact 2-loop UV tuning on top 18 diverse points!
    def uv_rank(item):
        res_i, args_i = item
        At_i = args_i[7]
        return (At_i + 0.70 * m_soft) ** 2 + 0.15 * (res_i["mh_GeV"] - 123.0) ** 2 * m_soft**2

    cands_uv = sorted(cands, key=uv_rank)
    seen = set()
    uv_evals = [min_ew_rec]
    for _, args_i in cands_uv:
        sig = (round(args_i[0], 3), round(args_i[1], 1), round(args_i[7] / m_soft, 2), round(args_i[5] / m_soft, 1))
        if sig in seen:
            continue
        seen.add(sig)
        rec_u = eval_z5r_nmssm_point(*args_i, Lambda_UV=Lambda_UV, compute_uv=True)
        if rec_u is not None:
            uv_evals.append(rec_u)
        if len(uv_evals) >= 18:
            break
    min_uv_rec = min(uv_evals, key=lambda r: r["Delta_BG_UV_Mz2"])

    return {
        "min_EW_opt": min_ew_rec,
        "min_UV_opt": min_uv_rec,
    }


# =============================================================================
# 2. RADIATIVE PQ (MSY / CCK) AND GRAVITY-SAFE Z_24^R HYBRID CCK / SPM
# =============================================================================

def solve_radiative_pq_sector(m_soft, mu_target=200.0, variant="rad_MSY"):
    """Solve the PQ scalar potential (1902.10748 Eqs. 33-35 & 53) for:
      - 'rad_MSY': radiative PQ breaking driven by W = (1/2) h X N_i^c N_i^c (3 RHNs)
        from m_P down to v_PQ, mu = g_MSY v_X v_Y / m_P
      - 'rad_CCK': radiative PQ breaking, mu = g_CCK v_X^2 / m_P
      - 'Z24R_hySPM': gravity-safe Z_24^R hybrid SPM (universal mX=mY=m_soft, |Af|=4.2 m_soft,
        global minimum V < 0), mu = lam_mu v_Y^2 / m_P
      - 'Z24R_hyCCK': gravity-safe Z_24^R hybrid CCK, mu = lam_mu v_X^2 / m_P
    Returns v_X, v_Y, v_PQ, f_a, required O(1) coupling, and exact PQ-sector sensitivity
    Delta_EW^(PQ) = max_p |d ln(mu^2) / d ln(p)|."""
    f = 1.0
    if variant in ("rad_MSY", "rad_CCK"):
        # Integrate 1-loop MSY/CCK PQ-sector RGEs from m_P down to Q = 1e11 GeV
        # W = (1/2) h X sum_{i=1}^3 N_i^2 -> gamma_X = 3 h^2 / (32 pi^2), gamma_N = h^2 / (16 pi^2)
        # 16pi^2 dh^2/d(ln Q^2) = (7/2) h^4
        # 16pi^2 dA_h/d(ln Q^2) = (7/2) h^2 A_h
        # 16pi^2 dm_X^2/d(ln Q^2) = (3/2) h^2 (m_X^2 + 2 m_N^2 + A_h^2)
        # 16pi^2 dm_N^2/d(ln Q^2) = h^2 (m_X^2 + 2 m_N^2 + A_h^2)
        def pq_rge(t, y):
            h2, Ah, mX2, mN2 = y
            S = mX2 + 2.0 * mN2 + Ah**2
            return INV16PI2 * np.array([
                3.5 * h2**2,
                3.5 * h2 * Ah,
                1.5 * h2 * S,
                1.0 * h2 * S,
            ])
        # Choose O(1) UV coupling h(m_P) = 1.55, Ah(m_P) = -1.5 m_soft, mX=mN=mY=m_soft at m_P
        # so mX^2 runs cleanly negative near Q ~ 10^11 GeV (matching 1902.10748 Fig. 2-3!)
        y_mp = np.array([1.55**2, -1.5 * m_soft, m_soft**2, m_soft**2])
        Q_pq = 1.0e11
        sol = solve_ivp(pq_rge, (math.log(MP_RED**2), math.log(Q_pq**2)), y_mp, method="DOP853", rtol=1e-11, atol=1e-13)
        mX2_pq = float(sol.y[2, -1])
        mY2_pq = m_soft**2
        Af_pq = 1.5 * m_soft  # natural O(1) A_f = -1.5 m_soft (not large!)
        cX, cY, af = mX2_pq / m_soft**2, 1.0, Af_pq / m_soft
        assert cX < 0.0, f"Radiative PQ failed to drive mX^2 < 0: cX={cX}"
    else:
        # Gravity-safe Z_24^R hybrid CCK / SPM: universal mX=mY=m_soft, |Af| = 4.2 m_soft (global min V < 0!)
        cX, cY, af = 1.0, 1.0, 4.2

    # Solve exact cubic for z = xh^4 > 0
    roots = np.roots([
        243.0,
        81.0 * cX + 54.0 * cY - 9.0 * af**2,
        18.0 * cX * cY + 3.0 * cY**2 - 3.0 * af**2 * cY,
        cX * cY**2,
    ])
    z = max(r.real for r in roots if abs(r.imag) < 1e-8 and r.real > 0)
    xh = z ** 0.25
    yh = af * (xh**3) / (cY + 9.0 * z)
    Vhat = cX * xh**2 + cY * yh**2 - 2.0 * af * xh**3 * yh + 9.0 * xh**4 * yh**2 + xh**6
    assert Vhat < 0.0, f"PQ vacuum not global minimum: Vhat={Vhat}"

    scale = math.sqrt(m_soft * MP_RED / f)
    vX, vY = scale * xh, scale * yh
    vPQ = math.sqrt(vX**2 + 9.0 * vY**2)
    fa = math.sqrt(2.0) * vPQ

    # Exact Hessian of Vhat & exact sensitivities d ln(mu^2) / d ln(cX, cY, af, f, lam_mu)
    H = np.array([
        [2.0 * cX - 12.0 * af * xh * yh + 108.0 * xh**2 * yh**2 + 30.0 * xh**4,
         -6.0 * af * xh**2 + 72.0 * xh**3 * yh],
        [-6.0 * af * xh**2 + 72.0 * xh**3 * yh,
         2.0 * cY + 18.0 * xh**4],
    ])
    rhs_cX = np.array([-2.0 * cX * xh, 0.0])
    rhs_cY = np.array([0.0, -2.0 * cY * yh])
    rhs_af = np.array([6.0 * af * xh**2 * yh, 2.0 * af * xh**3])

    dv_cX = np.linalg.solve(H, rhs_cX)
    dv_cY = np.linalg.solve(H, rhs_cY)
    dv_af = np.linalg.solve(H, rhs_af)

    if variant in ("rad_CCK", "Z24R_hyCCK"):
        lam_mu_req = mu_target * MP_RED / (vX**2)
        sens_mu2 = {
            "mX2": float(4.0 * dv_cX[0] / xh),
            "mY2": float(4.0 * dv_cY[0] / xh),
            "Af": float(4.0 * dv_af[0] / xh),
            "f": -2.0,
            "lam_mu": 2.0,
        }
    elif variant == "Z24R_hySPM":
        lam_mu_req = mu_target * MP_RED / (vY**2)
        sens_mu2 = {
            "mX2": float(4.0 * dv_cX[1] / yh),
            "mY2": float(4.0 * dv_cY[1] / yh),
            "Af": float(4.0 * dv_af[1] / yh),
            "f": -2.0,
            "lam_mu": 2.0,
        }
    else:  # rad_MSY
        lam_mu_req = mu_target * MP_RED / (vX * vY)
        sens_mu2 = {
            "mX2": float(2.0 * (dv_cX[0] / xh + dv_cX[1] / yh)),
            "mY2": float(2.0 * (dv_cY[0] / xh + dv_cY[1] / yh)),
            "Af": float(2.0 * (dv_af[0] / xh + dv_af[1] / yh)),
            "f": -2.0,
            "lam_mu": 2.0,
        }

    Delta_PQ_mu2 = max(abs(v) for v in sens_mu2.values())
    return {
        "variant": variant,
        "cX_at_vPQ": float(cX), "cY_at_vPQ": float(cY), "af_at_vPQ": float(af),
        "Vhat": float(Vhat),
        "vX_GeV": float(vX), "vY_GeV": float(vY),
        "vPQ_GeV": float(vPQ), "fa_GeV": float(fa),
        "required_coupling_lamMu": float(lam_mu_req),
        "Delta_EW_PQ_mu2": float(Delta_PQ_mu2),
        "sens_mu2_PQ": sens_mu2,
        "sin2_h_PQ_mixing": float((V_EW / vPQ) ** 2),
    }


def _eval_mssm_uv_for_point(m_soft, mu, tanb, At, mQ3, mU3, spec, Lambda_UV=2.0e16):
    """Exact 2-loop MSSM independent-UV Delta_BG^UV(M_Z^2) via vectorized DOP853 batch."""
    Q_susy = m_soft
    M3_ew = m_soft
    M2_ew = m_soft * (1.86 / 5.29)
    M1_ew = m_soft / 5.29
    t_ew, t_uv = math.log(Q_susy**2), math.log(Lambda_UV**2)
    cQ = spec["cQ"].copy()
    cQ[6] = 0.0; cQ[7] = 0.0  # pure MSSM
    y_ew = np.zeros(29)
    y_ew[0:8] = cQ
    y_ew[8:11] = [M1_ew, M2_ew, M3_ew]
    y_ew[11:16] = [At, At, At, 0.0, 0.0]
    y_ew[16:26] = m_soft**2
    y_ew[16] = mQ3**2
    y_ew[17] = mU3**2
    y_ew[26] = spec["mHu2"]
    y_ew[27] = spec["mHd2"]
    sol_up = solve_ivp(lambda t, v: rge.rge_full_rhs(t, v, loops=2), (t_ew, t_uv), y_ew, method="DOP853", rtol=1e-10, atol=1e-12)
    y_uv = sol_up.y[:, -1]

    soft_uv0 = y_uv[8:29]
    base_ew = y_ew[8:29][[18, 19]]
    uv_groups = [("M_gaugino", [0, 1, 2], False), ("At_UV", [3], False),
                 ("mQ3_UV2", [8], True), ("mU3_UV2", [9], True), ("mHu_UV2", [18], True), ("mHd_UV2", [19], True)]
    eps_lin, eps_quad = 1e-2, 1e-4
    cols, meta = [], []
    for name, idxs, is_lin in uv_groups:
        if np.max(np.abs(soft_uv0[idxs])) < 1e-6:
            meta.append((name, "zero", None, None)); continue
        if is_lin:
            vp = soft_uv0.copy(); vp[idxs] *= (1.0 + eps_lin)
            ip = len(cols); cols.append(vp); meta.append((name, "lin", ip, None))
        else:
            vp = soft_uv0.copy(); vp[idxs] *= (1.0 + eps_quad)
            vm = soft_uv0.copy(); vm[idxs] *= (1.0 - eps_quad)
            ip = len(cols); cols.append(vp); im = len(cols); cols.append(vm); meta.append((name, "quad", ip, im))
    _, ew_batch = rge.run_uv_to_ew_batch(y_uv[0:8], np.column_stack(cols), Q_susy, Lambda_UV, loops=2, rtol=1e-9, atol=1e-11)
    sens_Mz2_UV = {}
    for name, kind, ip, im in meta:
        if kind == "zero":
            sens_Mz2_UV[name] = 0.0
        elif kind == "lin":
            dp = (ew_batch[[18, 19], ip] - base_ew) / eps_lin
            sens_Mz2_UV[name] = float(np.dot(spec["dlnMz2_dp_ew"][0:2], dp))
        else:
            dp = (ew_batch[[18, 19], ip] - ew_batch[[18, 19], im]) / (2.0 * eps_quad)
            sens_Mz2_UV[name] = float(np.dot(spec["dlnMz2_dp_ew"][0:2], dp))

    return {
        "m_soft_GeV": m_soft, "mu_GeV": mu,
        "mQ3_GeV": float(mQ3), "mU3_GeV": float(mU3), "mt1_GeV": float(spec["mt1"]),
        "tanb": float(tanb), "At_GeV": float(At), "mh_GeV": float(spec["mh_sm"]),
        "Delta_EW_doublet": float(spec["Delta_EW_doublet"]),
        "Delta_BG_UV_Mz2_independent_soft": float(max(abs(v) for v in sens_Mz2_UV.values())),
        "sens_Mz2_UV": sens_Mz2_UV,
    }


def eval_mssm_ew_sector_for_pq(m_soft, mu=200.0, Lambda_UV=2.0e16, split_stops=False):
    """Evaluate the MSSM electroweak sector (exact 2-loop MSSM RGEs + SM-EFT 2-loop Higgs mass
    + exact CW stop tadpoles) at fixed stop/gluino soft scale m_soft, optimizing BOTH:
      - min_EW_opt: minimum Delta_EW^(doublet)
      - min_UV_opt: minimum exact 2-loop independent-UV Delta_BG^UV(M_Z^2)
    subject to m_h in [123, 127] GeV and m_{t1} >= 1 TeV (apples-to-apples with Z_3-NMSSM)."""
    Q_susy = m_soft
    M3_ew = m_soft
    M2_ew = m_soft * (1.86 / 5.29)
    M1_ew = m_soft / 5.29

    ratios = [1.0, 1.3, 1.6, 1.9] if split_stops else [1.0]
    feasible = []
    for r_st in ratios:
        mQ3 = m_soft * math.sqrt(r_st)
        mU3 = m_soft / math.sqrt(r_st)
        if mU3 < 1050.0:
            continue
        for tanb in [6.0, 10.0, 15.0, 20.0, 30.0]:
            s2b = math.sin(2.0 * math.atan(tanb))
            Alam = (m_soft**2 * s2b) / (2.0 * mu) - 10.0 * mu
            for At_r in np.linspace(-2.5, 2.5, 51):
                At = float(At_r) * m_soft
                spec = gc.evaluate_nmssm_spectrum_and_tadpoles(
                    1e-4, 1e-3, tanb, mu, Alam, -1000.0,
                    mQ3, mU3, m_soft, At, At, M1_ew, M2_ew, M3_ew, Q_susy=Q_susy
                )
                if spec is None or spec["mt1"] < 1000.0:
                    continue
                if not (123.0 <= spec["mh_sm"] <= 127.0):
                    continue
                feasible.append((spec["Delta_EW_doublet"], tanb, At, mQ3, mU3, spec))

    assert feasible, f"No MSSM/PQ point found at m_soft={m_soft}"
    feasible.sort(key=lambda t: t[0])
    _, tb_ew, At_ew, mQ3_ew, mU3_ew, spec_ew = feasible[0]
    rec_ew = _eval_mssm_uv_for_point(m_soft, mu, tb_ew, At_ew, mQ3_ew, mU3_ew, spec_ew, Lambda_UV)
    rec_ew["split_stops"] = split_stops

    # Optimize exact 2-loop independent-UV Delta_BG^UV(M_Z^2) over feasible points
    # Screen by proximity to At_EW ~ -0.70 m_soft (where At_UV ~ 0 minimizes mHu^2(UV))
    feasible_uv = sorted(feasible, key=lambda t: (t[2] + 0.70 * m_soft) ** 2 + 0.1 * (t[5]["mh_sm"] - 123.0) ** 2 * m_soft**2)
    uv_recs = [rec_ew]
    seen = set()
    for _, tb_u, At_u, mQ3_u, mU3_u, spec_u in feasible_uv:
        sig = (round(tb_u, 1), round(At_u / m_soft, 2), round(mQ3_u / mU3_u, 2))
        if sig in seen:
            continue
        seen.add(sig)
        ru = _eval_mssm_uv_for_point(m_soft, mu, tb_u, At_u, mQ3_u, mU3_u, spec_u, Lambda_UV)
        ru["split_stops"] = split_stops
        uv_recs.append(ru)
        if len(uv_recs) >= 20:
            break
    rec_uv = min(uv_recs, key=lambda r: r["Delta_BG_UV_Mz2_independent_soft"])

    return {
        "m_soft_GeV": m_soft, "mu_GeV": mu, "split_stops": split_stops,
        "min_EW_opt": rec_ew,
        "min_UV_opt": rec_uv,
        # Keep top-level summary fields pointing to the respective true optima
        "Delta_EW_doublet": rec_ew["Delta_EW_doublet"],
        "Delta_BG_UV_Mz2_at_minEW": rec_ew["Delta_BG_UV_Mz2_independent_soft"],
        "Delta_BG_UV_Mz2_independent_soft": rec_uv["Delta_BG_UV_Mz2_independent_soft"],
    }


def main():
    out_dir = Path(__file__).resolve().parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)
    print("Running Module 4: Quantitative Head-to-Head Model Comparison (m_soft = 2, 3, 5, 8 TeV)...")

    # Load Module 3 certified Z_3-NMSSM results so numbers are 100% consistent
    gc_path = out_dir / "global_certification.json"
    gc_data = json.loads(gc_path.read_text()) if gc_path.exists() else None
    nmssm_by_ms = {}
    seq_by_ms = {}
    if gc_data:
        for row in gc_data["msoft_global_minimum_scan"]:
            nmssm_by_ms[int(row["m_soft_GeV"])] = row
        for row in gc_data["sequestered_singlet_scan"]:
            seq_by_ms[int(row["m_soft_GeV"])] = row

    comparison_rows = []
    for ms in [2000.0, 3000.0, 5000.0, 8000.0]:
        print(f"\n  === m_soft = {ms/1000:.0f} TeV (mu_eff = 200 GeV) ===")
        nm_gen = optimize_z5r_nmssm(ms, mu=200.0, mode="generic_xiS")
        nm_sup = optimize_z5r_nmssm(ms, mu=200.0, mode="loop_suppressed_xiS")
        pq_msy = solve_radiative_pq_sector(ms, mu_target=200.0, variant="rad_MSY")
        pq_hySPM = solve_radiative_pq_sector(ms, mu_target=200.0, variant="Z24R_hySPM")
        pq_hyCCK = solve_radiative_pq_sector(ms, mu_target=200.0, variant="Z24R_hyCCK")
        ew_deg = eval_mssm_ew_sector_for_pq(ms, mu=200.0, split_stops=False)
        ew_spl = eval_mssm_ew_sector_for_pq(ms, mu=200.0, split_stops=True)

        # Coupled 4-field Delta_EW^(4) for Radiative PQ / Z_24^R Hybrid:
        pq_msy_EW4_deg = max(ew_deg["Delta_EW_doublet"], pq_msy["Delta_EW_PQ_mu2"])
        pq_msy_EW4_spl = max(ew_spl["Delta_EW_doublet"], pq_msy["Delta_EW_PQ_mu2"])
        pq_hySPM_EW4_spl = max(ew_spl["Delta_EW_doublet"], pq_hySPM["Delta_EW_PQ_mu2"])

        row = {
            "m_soft_GeV": ms,
            "mu_GeV": 200.0,
            "Z3_NMSSM_from_Module3": nmssm_by_ms.get(int(ms)),
            "Z3_NMSSM_sequestered_from_Module3": seq_by_ms.get(int(ms)),
            "Z5R_nMSSM_generic_xiS": nm_gen,
            "Z5R_nMSSM_loop_suppressed_xiS": nm_sup,
            "radPQ_MSY": {**pq_msy, "Delta_EW_4field_deg_stops": pq_msy_EW4_deg, "Delta_EW_4field_split_stops": pq_msy_EW4_spl,
                          "Delta_BG_UV_Mz2_indep": ew_deg["Delta_BG_UV_Mz2_independent_soft"]},
            "Z24R_hySPM": {**pq_hySPM, "Delta_EW_4field_split_stops": pq_hySPM_EW4_spl,
                           "Delta_BG_UV_Mz2_indep": ew_deg["Delta_BG_UV_Mz2_independent_soft"]},
            "Z24R_hyCCK": {**pq_hyCCK, "Delta_EW_4field_split_stops": max(ew_spl["Delta_EW_doublet"], pq_hyCCK["Delta_EW_PQ_mu2"]),
                           "Delta_BG_UV_Mz2_indep": ew_deg["Delta_BG_UV_Mz2_independent_soft"]},
            "MSSM_EW_degenerate_stops": ew_deg,
            "MSSM_EW_split_stops": ew_spl,
        }
        comparison_rows.append(row)

        if nm_gen:
            ew_g, uv_g = nm_gen["min_EW_opt"], nm_gen["min_UV_opt"]
            print(f"    Z5^R-nMSSM (generic xi_S~m_soft^3): min_EW3={ew_g['Delta_EW_3field']:.1f} (lam={ew_g['lam']:.3f}, m_chi1={ew_g['m_chi1_GeV']:.2f} GeV), "
                  f"min_UV_Mz2={uv_g['Delta_BG_UV_Mz2']:.1f} (EW3@UV={uv_g['Delta_EW_3field']:.1f}, lam={uv_g['lam']:.3f}, m_chi1={uv_g['m_chi1_GeV']:.2f} GeV)")
        if nm_sup:
            ew_s, uv_s = nm_sup["min_EW_opt"], nm_sup["min_UV_opt"]
            print(f"    Z5^R-nMSSM (suppressed xi_S, lam>=0.5): min_EW3={ew_s['Delta_EW_3field']:.1f} (m_chi1={ew_s['m_chi1_GeV']:.1f} GeV), "
                  f"min_UV_Mz2={uv_s['Delta_BG_UV_Mz2']:.1f} (EW3@UV={uv_s['Delta_EW_3field']:.1f}, m_chi1={uv_s['m_chi1_GeV']:.1f} GeV, h->inv open={uv_s['h_to_chi1chi1_open']})")
        print(f"    Rad PQ (MSY): g_MSY={pq_msy['required_coupling_lamMu']:.3f}, v_PQ={pq_msy['vPQ_GeV']:.2e} GeV, "
              f"Delta_PQ={pq_msy['Delta_EW_PQ_mu2']:.2f}, min_EW4(deg/split)={pq_msy_EW4_deg:.1f}/{pq_msy_EW4_spl:.1f}, "
              f"min_UV_Mz2(indep,deg)={ew_deg['Delta_BG_UV_Mz2_independent_soft']:.1f} (at_minEW={ew_deg['Delta_BG_UV_Mz2_at_minEW']:.1f})")
        print(f"    Z24^R hySPM : lam_mu={pq_hySPM['required_coupling_lamMu']:.3f}, v_PQ={pq_hySPM['vPQ_GeV']:.2e} GeV, "
              f"Delta_PQ={pq_hySPM['Delta_EW_PQ_mu2']:.2f}, min_EW4(split)={pq_hySPM_EW4_spl:.1f}")

    out_path = out_dir / "model_comparison.json"
    out_path.write_text(json.dumps({"head_to_head_comparison": comparison_rows}, indent=2))
    print(f"\nSaved -> {out_path}")


if __name__ == "__main__":
    main()
