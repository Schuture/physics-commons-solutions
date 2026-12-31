"""Full 2D (k0, k) covariant Landau-gauge HDL-resummed 2PI CJT Eliashberg solver
(complete 6-function particle/antiparticle system: A_+, A_-, xi_+, xi_-, Delta_+, Delta_-)
with O(4)-invariant UV regulation W_Lam(K) = [1 + (K/Lam)^p]^{-1}, exact 2PI stationarity
verification (P_full == P_stat), 3-loop MSbar running alpha_s(Q), and NNLO ungapped baseline.

Note: Keeps 1 CPU core (OMP_NUM_THREADS=1).
Conventions:
  mu = mu_u = -mu_d = mu_I^(NPLQCD) / 2 = mu_I^(RJB).
  P_SB = mu^4 / (2 pi^2) = (mu_I^(NPLQCD))^4 / (32 pi^2).
"""
import numpy as np
from eliashberg_2d import hdl_pi_LT, gapped_pi_factor, solve_1d_hdl


# ---------------------------------------------------------------------------
# 1. Running strong coupling alpha_s(Q) in MSbar (1-loop, 2-loop, 3-loop)
# ---------------------------------------------------------------------------
def alpha_s_msbar(Q, Nf=3, Lambda_MS=0.332, loops=3):
    """Standard PDG MSbar running alpha_s(Q) with Nf active flavors."""
    b0 = (11.0 - 2.0 * Nf / 3.0) / (4.0 * np.pi)
    b1 = (102.0 - 38.0 * Nf / 3.0) / (16.0 * np.pi**2)
    b2 = (2857.0 / 2.0 - 5033.0 * Nf / 18.0 + 325.0 * Nf**2 / 54.0) / (64.0 * np.pi**3)
    Q_s = np.maximum(np.asarray(Q, dtype=float), Lambda_MS * 1.15)
    L = np.log((Q_s / Lambda_MS)**2)
    a = 1.0 / (b0 * L)
    if loops >= 2:
        lL = np.log(L)
        a = a * (1.0 - (b1 / (b0 * b0)) * lL / L)
    if loops >= 3:
        t = b1 / (b0 * b0)
        a = (1.0 / (b0 * L)) * (
            1.0 - t * lL / L + (t * t / (L * L)) * ((lL - 0.5)**2 + (b2 * b0) / (b1 * b1) - 1.25)
        )
    return a


def alpha_s_exact_rg(Q, Nf=3, alpha_ref=0.1180, Q_ref=91.1876, loops=3):
    """Exact RK4 integration of d(alpha_s)/d(ln Q^2) = -b0 a^2 - b1 a^3 - b2 a^4
    down from M_Z (with Nf=5 -> 4 at m_b=4.18 -> 3 at m_c=1.27, continuous matching)."""
    def beta(a, nf):
        b0 = (11.0 - 2.0 * nf / 3.0) / (4.0 * np.pi)
        b1 = (102.0 - 38.0 * nf / 3.0) / (16.0 * np.pi**2)
        b2 = (2857.0 / 2.0 - 5033.0 * nf / 18.0 + 325.0 * nf**2 / 54.0) / (64.0 * np.pi**3)
        res = -b0 * a * a
        if loops >= 2:
            res -= b1 * a**3
        if loops >= 3:
            res -= b2 * a**4
        return res

    def rk4(a0, lnq0, lnq1, nf, nstep=60):
        t0, t1 = 2.0 * lnq0, 2.0 * lnq1
        h = (t1 - t0) / nstep
        a = a0
        for _ in range(nstep):
            if not np.isfinite(a) or abs(a) > 1e3:
                return np.inf
            k1 = beta(a, nf)
            k2 = beta(a + 0.5 * h * k1, nf)
            k3 = beta(a + 0.5 * h * k2, nf)
            k4 = beta(a + h * k3, nf)
            a += h * (k1 + 2.0 * k2 + 2.0 * k3 + k4) / 6.0
        return a

    if Nf == 3:
        a_mb = rk4(alpha_ref, np.log(Q_ref), np.log(4.18), 5)
        a_mc = rk4(a_mb, np.log(4.18), np.log(1.27), 4)
        Q_in = np.asarray(Q, dtype=float)
        out = np.empty_like(Q_in)
        for idx, qv in np.ndenumerate(Q_in):
            if qv >= 4.18:
                out[idx] = rk4(alpha_ref, np.log(Q_ref), np.log(qv), 5)
            elif qv >= 1.27:
                out[idx] = rk4(a_mb, np.log(4.18), np.log(qv), 4)
            else:
                out[idx] = rk4(a_mc, np.log(1.27), np.log(max(qv, 0.45)), 3, nstep=80)
        return out
    else:
        Q_in = np.asarray(Q, dtype=float)
        out = np.empty_like(Q_in)
        for idx, qv in np.ndenumerate(Q_in):
            out[idx] = rk4(0.179, np.log(10.0), np.log(max(qv, 0.45)), 2, nstep=80)
        return out


# ---------------------------------------------------------------------------
# 2. Ungapped pQCD pressure (NNLO massless, Kurkela-Romatschke-Vuorinen 2010)
# ---------------------------------------------------------------------------
def pqcd_ungapped_ratio(mu_GeV, X=1.0, Nf_loop=3, loops=3, alpha_override=None, order='NNLO'):
    """Returns (P_ungapped / P_SB, alpha_s) for 2 massless quark flavors at mu_u = -mu_d = mu_GeV."""
    Nf = 2
    Lam_bar = 2.0 * X * mu_GeV
    if alpha_override is not None:
        a_s = alpha_override
    else:
        a_s = float(alpha_s_exact_rg(Lam_bar, Nf=Nf_loop, loops=loops))
    x = a_s / np.pi
    if order == 'LO':
        return 1.0, a_s
    if order == 'NLO':
        return 1.0 - 2.0 * x, a_s
    beta0 = 11.0 - 2.0 * Nf_loop / 3.0
    c2 = Nf * np.log(Nf * x) + beta0 * np.log(X) + (18.0 - 0.99793 * Nf)
    return 1.0 - 2.0 * x - c2 * x * x, a_s


# ---------------------------------------------------------------------------
# 3. 2D (k0, k) grids and fast vectorized exact angular kernels
# ---------------------------------------------------------------------------
def build_2d_grids(w_min, w_max, Nw, k_max=3.0, Nk_half=10):
    """Builds log-spaced frequency grid w in [w_min, w_max] and momentum grid k in [0, k_max]
    heavily clustered around the Fermi surface k = 1 (xi = k - 1 = 0)."""
    tw = np.linspace(np.log(w_min), np.log(w_max), Nw)
    dtw = tw[1] - tw[0]
    w = np.exp(tw)
    wtw = np.ones(Nw) * dtw
    wtw[0] *= 0.5
    wtw[-1] *= 0.5
    dw = w * wtw

    xi_min = max(min(w_min * 0.5, 1e-4), 1e-35)
    sL = np.linspace(np.log(xi_min), np.log(0.99), Nk_half)
    dsL = sL[1] - sL[0]
    xiL = -np.exp(sL)[::-1]
    wtL = np.ones(Nk_half) * dsL
    wtL[0] *= 0.5
    wtL[-1] *= 0.5
    dxiL = np.exp(sL)[::-1] * wtL[::-1]

    Nk_R = Nk_half + 4
    sR = np.linspace(np.log(xi_min), np.log(max(k_max - 1.0, 0.5)), Nk_R)
    dsR = sR[1] - sR[0]
    xiR = np.exp(sR)
    wtR = np.ones(Nk_R) * dsR
    wtR[0] *= 0.5
    wtR[-1] *= 0.5
    dxiR = xiR * wtR

    k = np.concatenate([1.0 + xiL, 1.0 + xiR])
    dk = np.concatenate([dxiL, dxiR])
    return w, dw, tw, k, dk


def build_K_2d_fast(u_tab, mD2, k, n_u=48, Delta_scr=0.0, running_fn=None, include_PL0i=True):
    """Vectorized exact angular-averaged covariant Landau-gauge HDL kernels
    for both same-energy (er = ek*eq = +1) and opposite-energy (er = -1) channels.
    Verified to machine precision (1e-16) against exact 8x8 Euclidean Dirac-Nambu traces:
      KD(er) = (1/2) int d(ct) [ cL00*DL00 + cLij*DLij + cT*DT ]
      KA(er) = (1/2) int d(ct) [-cL00*DL00 + cLij*DLij + cT*DT ]
      KX(er) = -er * KA(er)
      Kc(er) = (1/2) int d(ct) [ (|P0|*p/P^2)*DL_cov * (er*pk + pq) ]
    with exact symmetries Kc(+1; q, k) = -Kc(+1; k, q), Kc(-1; q, k) = +Kc(-1; k, q).
    """
    nu_u = len(u_tab)
    Nk = len(k)
    KDp = np.zeros((nu_u, Nk, Nk))
    KAp = np.zeros((nu_u, Nk, Nk))
    Kcp = np.zeros((nu_u, Nk, Nk))
    KDm = np.zeros((nu_u, Nk, Nk))
    KAm = np.zeros((nu_u, Nk, Nk))
    Kcm = np.zeros((nu_u, Nk, Nk))
    xs, ws = np.polynomial.legendre.leggauss(n_u)
    w_pos = max(float(np.min(np.abs(u_tab))), 1e-80)
    p_landau = (max(mD2, 1e-12) * w_pos) ** (1.0 / 3.0)
    wb = u_tab[:, None, None]  # (nu_u, 1, 1)

    for ik in range(Nk):
        kv = k[ik]
        qv = k[ik:]
        p_lo = np.abs(kv - qv)
        p_hi = kv + qv
        span = p_hi - p_lo
        is_diag = (p_lo < 1e-14 * p_hi)

        p_start = np.maximum(np.minimum(p_landau * 1e-3, 1e-6 * p_hi), 1e-30 * p_hi)
        span_s = np.maximum(span, 1e-30)
        dp_start = np.minimum(np.maximum(p_landau * 1e-2, 1e-12 * span_s), 1e-2 * span_s)

        lp = 0.5 * (np.log(p_hi[:, None]) - np.log(p_start[:, None])) * xs[None, :] + 0.5 * (
            np.log(p_hi[:, None]) + np.log(p_start[:, None])
        )
        wlp = 0.5 * (np.log(p_hi[:, None]) - np.log(p_start[:, None])) * ws[None, :]
        p_diag = np.exp(lp)
        wp_diag = (p_diag * p_diag / (2.0 * kv * qv[:, None])) * wlp

        ldp = 0.5 * (np.log(span_s[:, None]) - np.log(dp_start[:, None])) * xs[None, :] + 0.5 * (
            np.log(span_s[:, None]) + np.log(dp_start[:, None])
        )
        wdp = 0.5 * (np.log(span_s[:, None]) - np.log(dp_start[:, None])) * ws[None, :]
        dp_g = np.exp(ldp)
        p_off = p_lo[:, None] + dp_g
        wp_off = (p_off * dp_g / (2.0 * kv * qv[:, None])) * wdp

        p = np.where(is_diag[:, None], p_diag, p_off)
        w_p = np.where(is_diag[:, None], wp_diag, wp_off)
        p2 = p * p
        one_m_ct = np.clip((p2 - (kv - qv[:, None])**2) / (2.0 * kv * qv[:, None]), 0.0, 2.0)
        ct = 1.0 - one_m_ct
        pk = (kv - qv[:, None] * ct) / np.maximum(p, 1e-120)
        pq = (kv * ct - qv[:, None]) / np.maximum(p, 1e-120)
        pk_pq = ((kv - qv[:, None])**2 * ct - kv * qv[:, None] * one_m_ct**2) / np.maximum(p2, 1e-240)
        pk_pq = np.where(p2 < 1e-200, 0.0, pk_pq)

        p_3 = p[None, :, :]
        p2_3 = p2[None, :, :]
        piL00, piT = hdl_pi_LT(wb, p_3, mD2)
        if Delta_scr > 0.0:
            fL, fT = gapped_pi_factor(wb, p_3, Delta_scr)
            piL00 = piL00 * fL
            piT = piT * fT
        P2 = wb * wb + p2_3
        P2_s = np.maximum(P2, 1e-240)
        piL_cov_ratio = np.where(p2_3 > 1e-24 * P2_s, piL00 / np.maximum(p2_3, 1e-240), mD2 / (3.0 * P2_s))
        DL_cov = 1.0 / (P2_s * (1.0 + piL_cov_ratio))
        DT = 1.0 / (P2_s + piT)
        DL00 = (p2_3 / P2_s) * DL_cov
        DLij = (wb * wb / P2_s) * DL_cov
        rf = running_fn(np.sqrt(P2_s)) if running_fn is not None else 1.0
        w_rf = w_p[None, :, :] * rf

        for er, d_arr, a_arr, c_arr, sgn_sym in [(+1, KDp, KAp, Kcp, -1.0), (-1, KDm, KAm, Kcm, +1.0)]:
            cL00 = 0.5 * (1.0 + er * ct)[None, :, :]
            cLij = (0.5 * (1.0 - er * ct) + er * pk_pq)[None, :, :]
            cT = (1.0 - er * pk_pq)[None, :, :]
            kd = np.sum(w_rf * (cL00 * DL00 + cLij * DLij + cT * DT), axis=-1)
            ka = np.sum(w_rf * (-cL00 * DL00 + cLij * DLij + cT * DT), axis=-1)
            d_arr[:, ik, ik:] = kd
            d_arr[:, ik:, ik] = kd
            a_arr[:, ik, ik:] = ka
            a_arr[:, ik:, ik] = ka
            if include_PL0i:
                kc = np.sum(w_rf * ((np.abs(wb) * p_3 / P2_s) * DL_cov * (er * pk + pq)[None, :, :]), axis=-1)
                c_arr[:, ik, ik:] = kc
                c_arr[:, ik:, ik] = sgn_sym * kc
                if er == +1:
                    c_arr[:, ik, ik] = 0.0
    return KDp, KAp, Kcp, KDm, KAm, Kcm


def _build_freq_interp_ops(w, dw, lu_tab):
    """Precomputes dense BLAS frequency-interpolation operators W_{D,A,C,CT} of shape (nu_u, Nw, Nw)
    folding value + derivative-patch weights cleanly into a single matmul per apply!"""
    Nw = len(w)
    nu_u = len(lu_tab)
    dlu = lu_tab[1] - lu_tab[0]

    # Finite-difference gradient matrix D_grad matching np.gradient(..., lu_tab, axis=0)
    D_grad = np.zeros((nu_u, nu_u))
    D_grad[0, 0] = -1.0 / dlu
    D_grad[0, 1] = 1.0 / dlu
    D_grad[-1, -2] = -1.0 / dlu
    D_grad[-1, -1] = 1.0 / dlu
    for m in range(1, nu_u - 1):
        D_grad[m, m - 1] = -0.5 / dlu
        D_grad[m, m + 1] = 0.5 / dlu

    Wd = np.maximum(np.abs(w[:, None] - w[None, :]), 0.25 * dw[:, None])
    Ws = w[:, None] + w[None, :]
    Wk = w[:, None]
    Wq = w[None, :]
    mask_kq = (Wk < 1e-3 * Wq)
    mask_qk = (Wq < 1e-3 * Wk)
    sgn_d = np.where(np.abs(w[:, None] - w[None, :]) < 1e-30, 0.0, np.sign(w[:, None] - w[None, :]))

    def iwts(lv):
        pos = np.clip((lv - lu_tab[0]) / (lu_tab[-1] - lu_tab[0]) * (nu_u - 1), 0.0, nu_u - 1.000001)
        idx = pos.astype(int)
        return idx, pos - idx

    im_d, fm_d = iwts(np.log(Wd))
    im_s, fm_s = iwts(np.log(Ws))
    iq_m, fq_m = iwts(np.log(Wq * np.ones_like(Wk)))
    ik_m, fk_m = iwts(np.log(Wk * np.ones_like(Wq)))

    WD = np.zeros((nu_u, Nw, Nw))
    WA = np.zeros((nu_u, Nw, Nw))
    WA_d = np.zeros((nu_u, Nw, Nw))
    WC = np.zeros((nu_u, Nw, Nw))
    WC_d = np.zeros((nu_u, Nw, Nw))
    WCT = np.zeros((nu_u, Nw, Nw))
    WCT_d = np.zeros((nu_u, Nw, Nw))

    jw = np.arange(Nw)
    for iw in range(Nw):
        # D: K(Wd) + K(Ws)
        np.add.at(WD[:, iw, :], (im_d[iw], jw), 1.0 - fm_d[iw])
        np.add.at(WD[:, iw, :], (im_d[iw] + 1, jw), fm_d[iw])
        np.add.at(WD[:, iw, :], (im_s[iw], jw), 1.0 - fm_s[iw])
        np.add.at(WD[:, iw, :], (im_s[iw] + 1, jw), fm_s[iw])

        # A: K(Wd) - K(Ws) with derivative patches
        reg = ~(mask_kq[iw] | mask_qk[iw])
        if np.any(reg):
            jr = jw[reg]
            np.add.at(WA[:, iw, :], (im_d[iw, reg], jr), 1.0 - fm_d[iw, reg])
            np.add.at(WA[:, iw, :], (im_d[iw, reg] + 1, jr), fm_d[iw, reg])
            np.add.at(WA[:, iw, :], (im_s[iw, reg], jr), -(1.0 - fm_s[iw, reg]))
            np.add.at(WA[:, iw, :], (im_s[iw, reg] + 1, jr), -fm_s[iw, reg])
        mk = mask_kq[iw]
        if np.any(mk):
            jm = jw[mk]
            fac = -2.0 * (w[iw] / Wq[0, mk])
            np.add.at(WA_d[:, iw, :], (iq_m[iw, mk], jm), fac * (1.0 - fq_m[iw, mk]))
            np.add.at(WA_d[:, iw, :], (iq_m[iw, mk] + 1, jm), fac * fq_m[iw, mk])
        mq = mask_qk[iw]
        if np.any(mq):
            jm = jw[mq]
            fac = -2.0 * (Wq[0, mq] / w[iw])
            np.add.at(WA_d[:, iw, :], (ik_m[iw, mq], jm), fac * (1.0 - fk_m[iw, mq]))
            np.add.at(WA_d[:, iw, :], (ik_m[iw, mq] + 1, jm), fac * fk_m[iw, mq])

        # C: sgn(w_k - w_q)*K(Wd) + K(Ws)
        regc = ~mask_kq[iw]
        if np.any(regc):
            jr = jw[regc]
            sd = sgn_d[iw, regc]
            np.add.at(WC[:, iw, :], (im_d[iw, regc], jr), sd * (1.0 - fm_d[iw, regc]))
            np.add.at(WC[:, iw, :], (im_d[iw, regc] + 1, jr), sd * fm_d[iw, regc])
            np.add.at(WC[:, iw, :], (im_s[iw, regc], jr), 1.0 - fm_s[iw, regc])
            np.add.at(WC[:, iw, :], (im_s[iw, regc] + 1, jr), fm_s[iw, regc])
        if np.any(mk):
            jm = jw[mk]
            fac = 2.0 * (w[iw] / Wq[0, mk])
            np.add.at(WC_d[:, iw, :], (iq_m[iw, mk], jm), fac * (1.0 - fq_m[iw, mk]))
            np.add.at(WC_d[:, iw, :], (iq_m[iw, mk] + 1, jm), fac * fq_m[iw, mk])

        # CT: sgn(w_k - w_q)*K(Wd) - K(Ws)
        regct = ~mask_qk[iw]
        if np.any(regct):
            jr = jw[regct]
            sd = sgn_d[iw, regct]
            np.add.at(WCT[:, iw, :], (im_d[iw, regct], jr), sd * (1.0 - fm_d[iw, regct]))
            np.add.at(WCT[:, iw, :], (im_d[iw, regct] + 1, jr), sd * fm_d[iw, regct])
            np.add.at(WCT[:, iw, :], (im_s[iw, regct], jr), -(1.0 - fm_s[iw, regct]))
            np.add.at(WCT[:, iw, :], (im_s[iw, regct] + 1, jr), -fm_s[iw, regct])
        if np.any(mq):
            jm = jw[mq]
            fac = -2.0 * (Wq[0, mq] / w[iw])
            np.add.at(WCT_d[:, iw, :], (ik_m[iw, mq], jm), fac * (1.0 - fk_m[iw, mq]))
            np.add.at(WCT_d[:, iw, :], (ik_m[iw, mq] + 1, jm), fac * fk_m[iw, mq])

    # Fold D_grad^T into the derivative-patch operators:
    #   sum_m (D_grad @ K)[m] * G_d[m] = sum_n K[n] * (D_grad^T @ G_d)[n]
    WA_tot = WA + np.einsum('mn,mwj->nwj', D_grad, WA_d)
    WC_tot = WC + np.einsum('mn,mwj->nwj', D_grad, WC_d)
    WCT_tot = WCT + np.einsum('mn,mwj->nwj', D_grad, WCT_d)
    return (
        WD.reshape(nu_u * Nw, Nw),
        WA_tot.reshape(nu_u * Nw, Nw),
        WC_tot.reshape(nu_u * Nw, Nw),
        WCT_tot.reshape(nu_u * Nw, Nw),
    )


# ---------------------------------------------------------------------------
# 4. Complete 6-function O(4)-regulated covariant Landau-gauge 2PI CJT solver
# ---------------------------------------------------------------------------
def solve_2d_hdl(g, Nf=2, Nc=3, Nw=44, Nk_half=14, n_u=48, nu_u=48,
                 Lam=20.0, p_exp=8, reg_mode='smooth_o4', k_max=None, w_max=None,
                 include_Z=True, solve_xi=True, include_antiparticle=True, include_PL0i=True,
                 Delta_scr_mode='none', running_fn=None, vac_subtract=False, tol=1e-8, max_it=250):
    """Solves the complete 6-function (A_+, A_-, xi_+, xi_-, Delta_+, Delta_-) coupled
    covariant Landau-gauge HDL 2PI CJT Eliashberg equations (mu = 1) using:
      - O(4)-invariant UV regulator W_Lam(K) = [1 + (K/Lam)^p_exp]^{-1} (reg_mode='smooth_o4'),
        or sharp 4D ball K <= Lam (reg_mode='sphere'), or rectangular box (reg_mode='box').
      - Exact 8x8-verified particle/antiparticle kernels including off-FS P_L^{0i} and Sigma_v.
      - Cancellation-free difference iteration for (dA_pm, dxi_pm, Delta_pm) around normal state.
      - Direct verification of 2PI CJT stationarity |dP_full - dP_stat|.
    """
    CF = (Nc**2 - 1.0) / (2.0 * Nc)
    mD2 = Nf * g**2 / (2.0 * np.pi**2)
    pref = g**2 * CF / (4.0 * np.pi**3)

    if reg_mode == 'smooth_o4':
        km = 2.5 * Lam if k_max is None else k_max
        wm = 2.5 * Lam if w_max is None else w_max
    elif reg_mode == 'sphere':
        km = Lam if k_max is None else k_max
        wm = Lam if w_max is None else w_max
    else:
        km = (3.0 if k_max is None else k_max)
        wm = (6.0 if w_max is None else w_max)

    r1d = solve_1d_hdl(g, Nf=Nf, Nc=Nc, N=140, n_u=64, include_Z=include_Z,
                       Delta_scr_mode='none', running_fn=running_fn, max_it=500, tol=1e-9)
    D_init = max(float(r1d['D0']), 1e-30)
    w_min = max(D_init * 1e-2, 1e-40)
    w, dw, tw, k, dk = build_2d_grids(w_min, wm, Nw, k_max=km, Nk_half=Nk_half)
    Nk = len(k)
    q2_dq = k * k * dk
    K2 = w[:, None]**2 + k[None, :]**2
    if reg_mode == 'smooth_o4':
        W = 1.0 / (1.0 + (K2 / (Lam * Lam))**(p_exp / 2.0))
    elif reg_mode == 'sphere':
        W = (K2 <= Lam * Lam).astype(float)
    else:
        W = np.ones((Nw, Nk))
    wt2d = dw[:, None] * q2_dq[None, :] * W

    u_lo = max(w_min * 0.1, 1e-42)
    u_hi = 2.0 * wm * 1.05
    lu_tab = np.linspace(np.log(u_lo), np.log(u_hi), nu_u)
    u_tab = np.exp(lu_tab)
    WD_op, WA_op, WC_op, WCT_op = _build_freq_interp_ops(w, dw, lu_tab)
    ops = {'D': WD_op, 'A': WA_op, 'C': WC_op, 'CT': WCT_op}

    def apply(K_tab, F_w_q, kind='D'):
        Fq = F_w_q * wt2d
        G = (ops[kind] @ Fq).reshape(nu_u, Nw, Nk)
        return np.einsum('mkq,mwq->wk', K_tab, G)

    KDp, KAp, Kcp, KDm, KAm, Kcm = build_K_2d_fast(
        u_tab, mD2, k, n_u=n_u, Delta_scr=0.0, running_fn=running_fn, include_PL0i=include_PL0i
    )
    if not include_antiparticle:
        KDm[:] = 0.0; KAm[:] = 0.0; Kcm[:] = 0.0

    # Optional 1-loop vacuum counterterm subtraction (mu=0, m_D=0 on same grid/regulator):
    # removes O(4)-breaking rectangular-box vacuum Z_2 shifts while preserving exact 2PI stationarity.
    if vac_subtract:
        _, KAp_v, Kcp_v, _, KAm_v, Kcm_v = build_K_2d_fast(
            u_tab, 0.0, k, n_u=n_u, Delta_scr=0.0, running_fn=running_fn, include_PL0i=include_PL0i
        )
        den_v = w[:, None]**2 + k[None, :]**2
        sA_v = w[:, None] / den_v
        sX_v = k[None, :] / den_v
        dA_vac = pref * (apply(KAp_v + KAm_v, sA_v, 'A') + apply(Kcp_v + Kcm_v, sX_v, 'C')) / w[:, None] if include_Z else 0.0
        dX_vac = pref * (apply(-KAp_v + KAm_v, sX_v, 'D') + apply(Kcp_v - Kcm_v, sA_v, 'CT')) if solve_xi else 0.0
    else:
        dA_vac = 0.0
        dX_vac = 0.0
    A_bare = 1.0 - dA_vac

    Dp = np.interp(tw, np.log(r1d['w']), r1d['D_arr'])[:, None] * np.ones((1, Nk))
    Dm = Dp.copy() if include_antiparticle else np.zeros((Nw, Nk))
    dAp = np.zeros((Nw, Nk)); dAm = np.zeros((Nw, Nk))
    dXp = np.zeros((Nw, Nk)); dXm = np.zeros((Nw, Nk))

    n_outer = 3 if Delta_scr_mode == 'gapped' else 1
    for outer in range(n_outer):
        if outer > 0:
            D_fs = 0.5 * (Dp[:, Nk_half - 1] + Dp[:, Nk_half])
            A_fs = 0.5 * ((A0p + dAp)[:, Nk_half - 1] + (A0p + dAp)[:, Nk_half])
            diff_log = np.log(np.maximum(A_fs * w, 1e-300)) - np.log(np.maximum(D_fs, 1e-300))
            idx = np.argmin(np.abs(diff_log))
            i0, i1 = (idx - 1, idx) if (diff_log[idx] > 0 and idx > 0) else (idx, min(idx + 1, Nw - 1))
            fr = -diff_log[i0] / (diff_log[i1] - diff_log[i0]) if diff_log[i1] != diff_log[i0] else 0.0
            D_scr = float(np.exp(tw[i0] + fr * (tw[i1] - tw[i0])))
            KDp, KAp, Kcp, KDm, KAm, Kcm = build_K_2d_fast(
                u_tab, mD2, k, n_u=n_u, Delta_scr=D_scr, running_fn=running_fn, include_PL0i=include_PL0i
            )
            if not include_antiparticle:
                KDm[:] = 0.0; KAm[:] = 0.0; Kcm[:] = 0.0

        # Step 1: Normal state (A0p, A0m, X0p, X0m) with mu_bare centered so k_F = 1
        A0p = np.ones((Nw, Nk)); A0m = np.ones((Nw, Nk))
        X0p = np.broadcast_to((k - 1.0)[None, :], (Nw, Nk)).copy()
        X0m = np.broadcast_to((k + 1.0)[None, :], (Nw, Nk)).copy()
        mu_bare = 1.0
        for it0 in range(180):
            dp0 = (A0p * w[:, None])**2 + X0p**2
            dm0 = (A0m * w[:, None])**2 + X0m**2
            sAp = A0p * w[:, None] / dp0
            sAm = (A0m * w[:, None] / dm0) if include_antiparticle else np.zeros((Nw, Nk))
            sXp = X0p / dp0
            sXm = (X0m / dm0) if include_antiparticle else np.zeros((Nw, Nk))
            if include_Z:
                rp = apply(KAp, sAp, 'A') + apply(KAm, sAm, 'A') + apply(Kcp, sXp, 'C') + apply(Kcm, sXm, 'C')
                rm = apply(KAm, sAp, 'A') + apply(KAp, sAm, 'A') + apply(Kcm, sXp, 'C') + apply(Kcp, sXm, 'C')
                n0p = A_bare + pref * rp / w[:, None]
                n0m = (A_bare + pref * rm / w[:, None]) if include_antiparticle else np.ones((Nw, Nk))
            else:
                n0p = np.ones((Nw, Nk)); n0m = np.ones((Nw, Nk))
            if solve_xi:
                rxp = -apply(KAp, sXp, 'D') + apply(KAm, sXm, 'D') + apply(Kcp, sAp, 'CT') + apply(-Kcm, sAm, 'CT')
                rxm = +apply(KAm, sXp, 'D') - apply(KAp, sXm, 'D') + apply(-Kcm, sAp, 'CT') + apply(Kcp, sAm, 'CT')
                sx_p = pref * rxp - dX_vac
                mu_bare = 1.0 + 0.5 * (sx_p[0, Nk_half - 1] + sx_p[0, Nk_half])
                nXp = (k[None, :] - mu_bare) + sx_p
                nXm = ((k[None, :] + mu_bare) + pref * rxm - dX_vac) if include_antiparticle else X0m
            else:
                nXp, nXm = X0p, X0m
            err0 = max(
                np.max(np.abs(n0p - A0p)), np.max(np.abs(n0m - A0m)),
                np.max(np.abs(nXp - X0p)) / (1.0 + km), np.max(np.abs(nXm - X0m)) / (1.0 + km),
            )
            A0p = 0.5 * A0p + 0.5 * n0p; A0m = 0.5 * A0m + 0.5 * n0m
            X0p = 0.5 * X0p + 0.5 * nXp; X0m = 0.5 * X0m + 0.5 * nXm
            if err0 < 1e-11 and it0 > 4:
                break

        xib_p = np.broadcast_to((k - mu_bare)[None, :], (Nw, Nk)) - dX_vac
        xib_m = np.broadcast_to((k + mu_bare)[None, :], (Nw, Nk)) - dX_vac
        # Polish normal state at frozen mu_bare for exact 2PI stationarity
        for it0 in range(120):
            dp0 = (A0p * w[:, None])**2 + X0p**2
            dm0 = (A0m * w[:, None])**2 + X0m**2
            sAp = A0p * w[:, None] / dp0
            sAm = (A0m * w[:, None] / dm0) if include_antiparticle else np.zeros((Nw, Nk))
            sXp = X0p / dp0
            sXm = (X0m / dm0) if include_antiparticle else np.zeros((Nw, Nk))
            if include_Z:
                rp = apply(KAp, sAp, 'A') + apply(KAm, sAm, 'A') + apply(Kcp, sXp, 'C') + apply(Kcm, sXm, 'C')
                rm = apply(KAm, sAp, 'A') + apply(KAp, sAm, 'A') + apply(Kcm, sXp, 'C') + apply(Kcp, sXm, 'C')
                n0p = A_bare + pref * rp / w[:, None]
                n0m = (A_bare + pref * rm / w[:, None]) if include_antiparticle else np.ones((Nw, Nk))
            else:
                n0p = np.ones((Nw, Nk)); n0m = np.ones((Nw, Nk))
            if solve_xi:
                rxp = -apply(KAp, sXp, 'D') + apply(KAm, sXm, 'D') + apply(Kcp, sAp, 'CT') + apply(-Kcm, sAm, 'CT')
                rxm = +apply(KAm, sXp, 'D') - apply(KAp, sXm, 'D') + apply(-Kcm, sAp, 'CT') + apply(Kcp, sAm, 'CT')
                nXp = xib_p + pref * rxp
                nXm = (xib_m + pref * rxm) if include_antiparticle else X0m
            else:
                nXp, nXm = X0p, X0m
            err0 = max(
                np.max(np.abs(n0p - A0p)), np.max(np.abs(n0m - A0m)),
                np.max(np.abs(nXp - X0p)), np.max(np.abs(nXm - X0m)),
            )
            A0p = 0.5 * A0p + 0.5 * n0p; A0m = 0.5 * A0m + 0.5 * n0m
            X0p = 0.5 * X0p + 0.5 * nXp; X0m = 0.5 * X0m + 0.5 * nXm
            if err0 < 1e-12:
                break

        # Step 2: Cancellation-free difference iteration for (dAp, dAm, dXp, dXm, Dp, Dm)
        dp0 = (A0p * w[:, None])**2 + X0p**2
        dm0 = (A0m * w[:, None])**2 + X0m**2
        for it in range(max_it):
            dden_p = (2.0 * A0p * w[:, None] + dAp * w[:, None]) * (dAp * w[:, None]) + (2.0 * X0p + dXp) * dXp + Dp**2
            dden_m = (2.0 * A0m * w[:, None] + dAm * w[:, None]) * (dAm * w[:, None]) + (2.0 * X0m + dXm) * dXm + Dm**2
            dp = dp0 + dden_p
            dm = dm0 + dden_m
            dsAp = (dAp * w[:, None] * dp0 - A0p * w[:, None] * dden_p) / (dp * dp0)
            dsAm = ((dAm * w[:, None] * dm0 - A0m * w[:, None] * dden_m) / (dm * dm0)) if include_antiparticle else np.zeros((Nw, Nk))
            dsXp = (dXp * dp0 - X0p * dden_p) / (dp * dp0)
            dsXm = ((dXm * dm0 - X0m * dden_m) / (dm * dm0)) if include_antiparticle else np.zeros((Nw, Nk))

            sDp = Dp / dp
            sDm = (Dm / dm) if include_antiparticle else np.zeros((Nw, Nk))
            nDp = pref * (apply(KDp, sDp, 'D') + apply(KDm, sDm, 'D'))
            nDm = (pref * (apply(KDm, sDp, 'D') + apply(KDp, sDm, 'D'))) if include_antiparticle else np.zeros((Nw, Nk))
            if include_Z:
                drp = apply(KAp, dsAp, 'A') + apply(KAm, dsAm, 'A') + apply(Kcp, dsXp, 'C') + apply(Kcm, dsXm, 'C')
                drm = apply(KAm, dsAp, 'A') + apply(KAp, dsAm, 'A') + apply(Kcm, dsXp, 'C') + apply(Kcp, dsXm, 'C')
                ndAp = pref * drp / w[:, None]
                ndAm = (pref * drm / w[:, None]) if include_antiparticle else np.zeros((Nw, Nk))
            else:
                ndAp = np.zeros((Nw, Nk)); ndAm = np.zeros((Nw, Nk))
            if solve_xi:
                drxp = -apply(KAp, dsXp, 'D') + apply(KAm, dsXm, 'D') + apply(Kcp, dsAp, 'CT') + apply(-Kcm, dsAm, 'CT')
                drxm = +apply(KAm, dsXp, 'D') - apply(KAp, dsXm, 'D') + apply(-Kcm, dsAp, 'CT') + apply(Kcp, dsAm, 'CT')
                ndXp = pref * drxp
                ndXm = (pref * drxm) if include_antiparticle else np.zeros((Nw, Nk))
            else:
                ndXp = np.zeros((Nw, Nk)); ndXm = np.zeros((Nw, Nk))

            errD = np.max(np.abs(nDp - Dp)) / (np.max(np.abs(nDp)) + 1e-300)
            errA = np.max(np.abs(ndAp - dAp)) / (np.max(np.abs(ndAp)) + 1e-300) if include_Z else 0.0
            errX = np.max(np.abs(ndXp - dXp)) / (np.max(np.abs(ndXp)) + 1e-300) if solve_xi else 0.0
            Dp = 0.5 * Dp + 0.5 * nDp; Dm = 0.5 * Dm + 0.5 * nDm
            dAp = 0.5 * dAp + 0.5 * ndAp; dAm = 0.5 * dAm + 0.5 * ndAm
            dXp = 0.5 * dXp + 0.5 * ndXp; dXm = 0.5 * dXm + 0.5 * ndXm
            if max(errD, errA, errX) < tol and it > 4:
                break

    Ap = A0p + dAp; Am = A0m + dAm
    Xp = X0p + dXp; Xm = X0m + dXm

    # Extract Fermi-surface quantities (using log-log interpolation for pole gap A_fs*w = D_fs)
    D_fs = 0.5 * (Dp[:, Nk_half - 1] + Dp[:, Nk_half])
    A_fs = 0.5 * (Ap[:, Nk_half - 1] + Ap[:, Nk_half])
    v_F = float((X0p[0, Nk_half] - X0p[0, Nk_half - 1]) / (k[Nk_half] - k[Nk_half - 1]))
    D0 = float(D_fs[0])
    diff_log = np.log(np.maximum(A_fs * w, 1e-300)) - np.log(np.maximum(D_fs, 1e-300))
    idx = np.argmin(np.abs(diff_log))
    i0, i1 = (idx - 1, idx) if (diff_log[idx] > 0 and idx > 0) else (idx, min(idx + 1, Nw - 1))
    fr = -diff_log[i0] / (diff_log[i1] - diff_log[i0]) if diff_log[i1] != diff_log[i0] else 0.0
    D_pole = float(np.exp(tw[i0] + fr * (tw[i1] - tw[i0])))
    Z_pole = float(1.0 / np.interp(np.log(D_pole), tw, A_fs))

    # Cancellation-free 2PI condensation pressure (both P_stat and direct P_full!)
    dp0 = (A0p * w[:, None])**2 + X0p**2
    dm0 = (A0m * w[:, None])**2 + X0m**2
    dden_p = (2.0 * A0p * w[:, None] + dAp * w[:, None]) * (dAp * w[:, None]) + (2.0 * X0p + dXp) * dXp + Dp**2
    dden_m = (2.0 * A0m * w[:, None] + dAm * w[:, None]) * (dAm * w[:, None]) + (2.0 * X0m + dXm) * dXm + Dm**2
    dp = dp0 + dden_p
    dm = dm0 + dden_m

    dP_log = 0.0
    dP_tr = 0.0
    sectors = [(A0p, dAp, X0p, dXp, xib_p, Dp, dp0, dden_p, dp)]
    if include_antiparticle:
        sectors.append((A0m, dAm, X0m, dXm, xib_m, Dm, dm0, dden_m, dm))
    abw = A_bare * w[:, None]
    for A0_, dA_, X0_, dX_, xb_, D_, d0_, dd_, dg_ in sectors:
        A0w = A0_ * w[:, None]
        dAw = dA_ * w[:, None]
        tr_diff = (-abw * dAw / dg_ - xb_ * dX_ / dg_ + (abw * A0w + xb_ * X0_) * dd_ / (dg_ * d0_))
        dP_log += (Nc / np.pi**3) * np.sum(np.log1p(dd_ / d0_) * wt2d)
        dP_tr += (Nc / np.pi**3) * np.sum(tr_diff * wt2d)
    dP_stat = float(dP_log - dP_tr)

    # Explicit un-simplified CJT 2PI functional dP_full = dP_log - 2*dP_tr + dPhi_2
    sA0p = A0p * w[:, None] / dp0
    sA0m = (A0m * w[:, None] / dm0) if include_antiparticle else np.zeros((Nw, Nk))
    sX0p = X0p / dp0
    sX0m = (X0m / dm0) if include_antiparticle else np.zeros((Nw, Nk))
    dsAp = (dAp * w[:, None] * dp0 - A0p * w[:, None] * dden_p) / (dp * dp0)
    dsAm = ((dAm * w[:, None] * dm0 - A0m * w[:, None] * dden_m) / (dm * dm0)) if include_antiparticle else np.zeros((Nw, Nk))
    dsXp = (dXp * dp0 - X0p * dden_p) / (dp * dp0)
    dsXm = ((dXm * dm0 - X0m * dden_m) / (dm * dm0)) if include_antiparticle else np.zeros((Nw, Nk))
    sAp, sAm = sA0p + dsAp, sA0m + dsAm
    sXp, sXm = sX0p + dsXp, sX0m + dsXm
    sDp = Dp / dp
    sDm = (Dm / dm) if include_antiparticle else np.zeros((Nw, Nk))

    dPhi_DD = (apply(KDp, sDp, 'D') + apply(KDm, sDm, 'D')) * sDp
    dPhi_AA = (apply(KAp, dsAp, 'A') + apply(KAm, dsAm, 'A')) * (sAp + sA0p)
    dPhi_XX = (-apply(KAp, dsXp, 'D') + apply(KAm, dsXm, 'D')) * (sXp + sX0p)
    dPhi_AX = 2.0 * (
        (apply(Kcp, dsXp, 'C') + apply(Kcm, dsXm, 'C')) * sAp
        + (apply(Kcp, sX0p, 'C') + apply(Kcm, sX0m, 'C')) * dsAp
    )
    if include_antiparticle:
        dPhi_DD += (apply(KDm, sDp, 'D') + apply(KDp, sDm, 'D')) * sDm
        dPhi_AA += (apply(KAm, dsAp, 'A') + apply(KAp, dsAm, 'A')) * (sAm + sA0m)
        dPhi_XX += (apply(KAm, dsXp, 'D') - apply(KAp, dsXm, 'D')) * (sXm + sX0m)
        dPhi_AX += 2.0 * (
            (apply(Kcm, dsXp, 'C') + apply(Kcp, dsXm, 'C')) * sAm
            + (apply(Kcm, sX0p, 'C') + apply(Kcp, sX0m, 'C')) * dsAm
        )
    dPhi_2 = float((Nc / np.pi**3) * pref * np.sum((dPhi_DD + dPhi_AA + dPhi_XX + dPhi_AX) * wt2d))
    dP_full = float(dP_log - 2.0 * dP_tr + dPhi_2)

    dP_bcs_D0 = (Nc / (2.0 * np.pi**2)) * D0**2
    dP_bcs_Dp = (Nc / (2.0 * np.pi**2)) * D_pole**2
    return dict(
        g=float(g), mD=float(np.sqrt(mD2)), D0=D0, D_pole=D_pole, Z_pole=Z_pole,
        v_F=v_F, mu_bare=float(mu_bare),
        D0_1d=float(r1d['D0']), D_pole_1d=float(r1d['D_pole']),
        dP=dP_stat, dP_full=dP_full,
        dP_over_pfree=float(dP_stat * 2.0 * np.pi**2),
        dP_full_over_pfree=float(dP_full * 2.0 * np.pi**2),
        stationarity_diff_over_pfree=float((dP_full - dP_stat) * 2.0 * np.pi**2),
        dP_1d_over_pfree=float(r1d['dP_over_pfree']),
        dP_over_bcs_D0=float(dP_stat / dP_bcs_D0) if dP_bcs_D0 > 0 else np.nan,
        dP_over_bcs_Dp=float(dP_stat / dP_bcs_Dp) if dP_bcs_Dp > 0 else np.nan,
        dP_over_bcs_D0_vF=float(dP_stat * v_F / dP_bcs_D0) if dP_bcs_D0 > 0 else np.nan,
        dP_over_bcs_Dp_vF=float(dP_stat * v_F / dP_bcs_Dp) if dP_bcs_Dp > 0 else np.nan,
        it=it, errD=float(errD), errA=float(errA), errX=float(errX),
        w=w, k=k, D_fs=D_fs, A_fs=A_fs, Dp=Dp, Dm=Dm, Ap=Ap, Am=Am, Xp=Xp, Xm=Xm,
    )


def verify_8x8_cjt_kernels(n_samples=3):
    """Exact 8x8 Euclidean Dirac-Nambu matrix verification of the 6-function
    (A_+, A_-, xi_+, xi_-, Delta_+, Delta_-) covariant Landau-gauge 2PI CJT
    two-loop functional Phi_2[S] and all six coupled Dyson self-energy projections.
    Returns max absolute deviations across n_samples generic (K, Q) kinematics.
    """
    I2 = np.eye(2, dtype=complex)
    Z2 = np.zeros((2, 2), dtype=complex)
    s1 = np.array([[0, 1], [1, 0]], dtype=complex)
    s2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    s3 = np.array([[1, 0], [0, -1]], dtype=complex)
    g0 = np.block([[Z2, I2], [I2, Z2]])
    g1 = np.block([[Z2, -1j * s1], [1j * s1, Z2]])
    g2 = np.block([[Z2, -1j * s2], [1j * s2, Z2]])
    g3 = np.block([[Z2, -1j * s3], [1j * s3, Z2]])
    gam = [g0, g1, g2, g3]
    g5 = g0 @ g1 @ g2 @ g3
    I4 = np.eye(4, dtype=complex)
    Z4 = np.zeros((4, 4), dtype=complex)
    V_mat = [np.block([[1j * g, Z4], [Z4, 1j * g]]) for g in gam]

    def proj_L(e, khat):
        ks = khat[0] * g1 + khat[1] * g2 + khat[2] * g3
        return 0.5 * (I4 - 1j * e * (g0 @ ks))

    def ng_prop(k0, khat, Ap, Am, Xp, Xm, Dp, Dm):
        Lp = proj_L(+1, khat)
        Lm = proj_L(-1, khat)
        S11_inv = g0 @ ((1j * Ap * k0 - Xp) * Lp + (1j * Am * k0 + Xm) * Lm)
        S22_inv = g0 @ ((1j * Am * k0 - Xm) * Lp + (1j * Ap * k0 + Xp) * Lm)
        S12_inv = Dp * (g5 @ Lm) + Dm * (g5 @ Lp)
        S21_inv = -Dp * (g5 @ Lp) - Dm * (g5 @ Lm)
        Sinv = np.block([[S11_inv, S12_inv], [S21_inv, S22_inv]])
        return Sinv, np.linalg.inv(Sinv)

    rng = np.random.default_rng(202508)
    max_phi_err = 0.0
    max_dyson_err = 0.0
    max_det_rel_err = 0.0
    for _ in range(n_samples):
        k0 = float(rng.uniform(0.3, 1.4))
        q0 = float(rng.uniform(-1.2, 1.2))
        kvec = rng.uniform(-1.0, 1.0, size=3)
        qvec = rng.uniform(-1.0, 1.0, size=3)
        khat = kvec / np.linalg.norm(kvec)
        qhat = qvec / np.linalg.norm(qvec)
        Ap, Am, Xp, Xm, Dp, Dm = [float(x) for x in rng.uniform(0.15, 1.8, size=6)]
        Aqp, Aqm, Xqp, Xqm, Dqp, Dqm = [float(x) for x in rng.uniform(0.15, 1.8, size=6)]
        Xp -= 0.7; Xqp -= 0.7

        Sinv_K, S_K = ng_prop(k0, khat, Ap, Am, Xp, Xm, Dp, Dm)
        _, S_Q = ng_prop(q0, qhat, Aqp, Aqm, Xqp, Xqm, Dqp, Dqm)
        det_exact = ((Ap * k0)**2 + Xp**2 + Dp**2)**2 * ((Am * k0)**2 + Xm**2 + Dm**2)**2
        max_det_rel_err = max(max_det_rel_err, abs(np.linalg.det(Sinv_K).real / det_exact - 1.0))

        P0 = k0 - q0
        pvec = kvec - qvec
        p2 = float(np.dot(pvec, pvec))
        p = np.sqrt(p2)
        phat = pvec / p
        P2 = P0**2 + p2
        DL_cov = float(rng.uniform(0.3, 1.5))
        DT = float(rng.uniform(0.3, 1.5))
        Dmat = np.zeros((4, 4))
        Dmat[0, 0] = (p2 / P2) * DL_cov
        for i in range(3):
            Dmat[0, i + 1] = Dmat[i + 1, 0] = -(P0 * pvec[i] / P2) * DL_cov
            for j in range(3):
                Dmat[i + 1, j + 1] = (
                    (P0**2 / P2) * phat[i] * phat[j] * DL_cov
                    + ((1.0 if i == j else 0.0) - phat[i] * phat[j]) * DT
                )

        tr8 = 0.0j
        Sigma8 = np.zeros((8, 8), dtype=complex)
        for m in range(4):
            for n in range(4):
                dmn = Dmat[m, n]
                tr8 += dmn * np.trace(V_mat[m] @ S_K @ V_mat[n] @ S_Q)
                Sigma8 -= dmn * (V_mat[m] @ S_Q @ V_mat[n])

        ct = float(np.dot(khat, qhat))
        pk = float(np.dot(phat, khat))
        pq = float(np.dot(phat, qhat))
        DL00 = (p2 / P2) * DL_cov
        DLij = (P0**2 / P2) * DL_cov

        def sv(w_, A_, X_, D_):
            den = (A_ * w_)**2 + X_**2 + D_**2
            return A_ * w_ / den, X_ / den, D_ / den

        sAk = {+1: sv(k0, Ap, Xp, Dp)[0], -1: sv(k0, Am, Xm, Dm)[0]}
        sXk = {+1: sv(k0, Ap, Xp, Dp)[1], -1: sv(k0, Am, Xm, Dm)[1]}
        sDk = {+1: sv(k0, Ap, Xp, Dp)[2], -1: sv(k0, Am, Xm, Dm)[2]}
        sAq = {+1: sv(q0, Aqp, Xqp, Dqp)[0], -1: sv(q0, Aqm, Xqm, Dqm)[0]}
        sXq = {+1: sv(q0, Aqp, Xqp, Dqp)[1], -1: sv(q0, Aqm, Xqm, Dqm)[1]}
        sDq = {+1: sv(q0, Aqp, Xqp, Dqp)[2], -1: sv(q0, Aqm, Xqm, Dqm)[2]}

        phi_an = 0.0
        for ek in (+1, -1):
            for eq in (+1, -1):
                er = ek * eq
                cL00 = 0.5 * (1.0 + er * ct)
                cLij = 0.5 * (1.0 - er * ct) + er * pk * pq
                cT = 1.0 - er * pk * pq
                kD = cL00 * DL00 + cLij * DLij + cT * DT
                kA = -cL00 * DL00 + cLij * DLij + cT * DT
                kC = (P0 * p / P2) * DL_cov * (er * pk + pq)
                phi_an += (
                    kD * sDk[ek] * sDq[eq]
                    + kA * sAk[ek] * sAq[eq]
                    - er * kA * sXk[ek] * sXq[eq]
                    + kC * sAk[ek] * sXq[eq]
                    + er * kC * sXk[ek] * sAq[eq]
                )
        max_phi_err = max(max_phi_err, abs((-0.25 * tr8) - phi_an))

        Lp = proj_L(+1, khat)
        Lm = proj_L(-1, khat)
        S11_s = Sigma8[:4, :4]
        S12_s = Sigma8[:4, 4:]
        projs = {
            +1: (
                (0.5 * np.trace(Lp @ g0 @ S11_s)).imag,
                -(0.5 * np.trace(Lp @ g0 @ S11_s)).real,
                (0.5 * np.trace(Lm @ g5 @ S12_s)).real,
            ),
            -1: (
                (0.5 * np.trace(Lm @ g0 @ S11_s)).imag,
                +(0.5 * np.trace(Lm @ g0 @ S11_s)).real,
                (0.5 * np.trace(Lp @ g5 @ S12_s)).real,
            ),
        }
        for ek in (+1, -1):
            rhs_A = rhs_X = rhs_D = 0.0
            for eq in (+1, -1):
                er = ek * eq
                cL00 = 0.5 * (1.0 + er * ct)
                cLij = 0.5 * (1.0 - er * ct) + er * pk * pq
                cT = 1.0 - er * pk * pq
                kD = cL00 * DL00 + cLij * DLij + cT * DT
                kA = -cL00 * DL00 + cLij * DLij + cT * DT
                kC = (P0 * p / P2) * DL_cov * (er * pk + pq)
                rhs_D += kD * sDq[eq]
                rhs_A += kA * sAq[eq] + kC * sXq[eq]
                rhs_X += -er * kA * sXq[eq] + er * kC * sAq[eq]
            pA, pX, pD = projs[ek]
            max_dyson_err = max(max_dyson_err, abs(pA - rhs_A), abs(pX - rhs_X), abs(pD - rhs_D))

    return dict(
        n_samples=int(n_samples),
        max_phi2_err=float(max_phi_err),
        max_dyson_6func_err=float(max_dyson_err),
        max_det_rel_err=float(max_det_rel_err),
    )


def verify_vacuum_z2(g=2.0, Nc=3):
    """Checks 1-loop covariant Landau-gauge vacuum wavefunction renormalization
    Z_2(mu=0, m_D=0) = 1 across the O(4)-invariant regulator W_Lam(K) = [1+(K/Lam)^8]^{-1}
    (on both production and refined grids) vs O(4)-breaking rectangular boxes."""
    CF = (Nc**2 - 1.0) / (2.0 * Nc)
    pref = g**2 * CF / (4.0 * np.pi**3)
    rows = []
    configs = [
        ('smooth_o4_Lam20_prod', dict(reg_mode='smooth_o4', Lam=20.0, p_exp=8, km=50.0, wm=50.0, Nw=44, Nk_half=14, n_u=48, nu_u=48)),
        ('smooth_o4_Lam20_fine', dict(reg_mode='smooth_o4', Lam=20.0, p_exp=8, km=50.0, wm=50.0, Nw=68, Nk_half=22, n_u=64, nu_u=64)),
        ('box_k10_w20',          dict(reg_mode='box',       Lam=20.0, p_exp=8, km=10.0, wm=20.0, Nw=44, Nk_half=14, n_u=48, nu_u=48)),
        ('box_k20_w10',          dict(reg_mode='box',       Lam=20.0, p_exp=8, km=20.0, wm=10.0, Nw=44, Nk_half=14, n_u=48, nu_u=48)),
    ]
    for label, c in configs:
        w, dw, tw, k, dk = build_2d_grids(1e-3, c['wm'], c['Nw'], k_max=c['km'], Nk_half=c['Nk_half'])
        q2_dq = k * k * dk
        K2 = w[:, None]**2 + k[None, :]**2
        W = 1.0 / (1.0 + (K2 / (c['Lam']**2))**(c['p_exp'] / 2.0)) if c['reg_mode'] == 'smooth_o4' else np.ones_like(K2)
        wt2d = dw[:, None] * q2_dq[None, :] * W
        lu = np.linspace(np.log(1e-4), np.log(2.0 * c['wm'] * 1.05), c['nu_u'])
        WD, WA, WC, WCT = _build_freq_interp_ops(w, dw, lu)
        ops = {'D': WD, 'A': WA, 'C': WC, 'CT': WCT}
        def ap(K, F, kind):
            G = (ops[kind] @ (F * wt2d)).reshape(len(lu), len(w), len(k))
            return np.einsum('mkq,mwq->wk', K, G)
        _, KAp, Kcp, _, KAm, Kcm = build_K_2d_fast(np.exp(lu), 0.0, k, n_u=c['n_u'], include_PL0i=True)
        den = w[:, None]**2 + k[None, :]**2
        sA = w[:, None] / den
        sX = k[None, :] / den
        A_vac = 1.0 + pref * (ap(KAp + KAm, sA, 'A') + ap(Kcp + Kcm, sX, 'C')) / w[:, None]
        X_vac = k[None, :] + pref * (ap(-KAp + KAm, sX, 'D') + ap(Kcp - Kcm, sA, 'CT'))
        B_vac = X_vac / k[None, :]
        iw = int(np.argmin(np.abs(w - 0.07)))
        ik = int(np.argmin(np.abs(k - 1.0)))
        rows.append(dict(
            label=label, w=float(w[iw]), k=float(k[ik]),
            A_vac=float(A_vac[iw, ik]), B_vac=float(B_vac[iw, ik]),
            Z2_vac=float(1.0 / A_vac[iw, ik]),
        ))
    return rows


if __name__ == "__main__":
    import time
    print("=== 0. Exact 8x8 Euclidean Dirac-Nambu verification of 6-function CJT kernels ===")
    chk8 = verify_8x8_cjt_kernels()
    print(f"  max_phi2_err={chk8['max_phi2_err']:.2e}, max_dyson_6func_err={chk8['max_dyson_6func_err']:.2e}, "
          f"max_det_rel_err={chk8['max_det_rel_err']:.2e}")
    print("\n=== 0b. Vacuum Landau-gauge Z_2 (mu=0, m_D=0) across O(4) vs rectangular box ===")
    for row in verify_vacuum_z2():
        print(f"  {row['label']:22s}: A_vac={row['A_vac']:.5f}, B_vac={row['B_vac']:.5f}, Z2_vac={row['Z2_vac']:.5f}")
    print("\n=== 1. Benchmark & UV-cutoff independence of 6-function O(4) CJT solver at g = 2.0 ===")
    for Lam in [6.0, 10.0, 20.0, 30.0, 60.0]:
        t0 = time.time()
        r = solve_2d_hdl(2.0, Lam=Lam, Nw=44, Nk_half=14, n_u=48, nu_u=48, tol=1e-9)
        print(f"  Lam={Lam:4.1f} ({time.time()-t0:4.2f}s): D0={r['D0']:.5f} Dp={r['D_pole']:.5f} "
              f"Z={r['Z_pole']:.5f} vF={r['v_F']:.4f} dP/pF={r['dP_over_pfree']:+.6f} "
              f"stat_diff={r['stationarity_diff_over_pfree']:+.1e} it={r['it']}")
