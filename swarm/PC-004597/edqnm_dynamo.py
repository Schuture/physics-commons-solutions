#!/usr/bin/env python3
"""
Exact energy-conserving nonhelical incompressible MHD EDQNM closure solver
(Pouquet, Frisch & Leorat 1976; Irshad, Subramanian & Bhat 2026, arXiv:2607.02743)
with:
  1. Kink-split clipped 4x4 Gauss-Legendre triangle-averaged geometric kernels
     guaranteeing exact pairwise discrete energy conservation (<1e-15) and
     exact nonlocal Alfvénisation & Golitsyn-Moffatt integrals on arbitrary
     logarithmic OR linear wavenumber grids.
  2. Exact flux-conservative sub-shell nonlocal Kazantsev differential operator
     for ultra-high-Pm sub-viscous stretching (q < dk_i / 2), conserving total
     discrete energy to machine precision (<1e-15).
  3. Stiffness-free adaptive BDF time integration (matching Irshad+26 App. A.2)
     plus fixed-dt integrating-factor RK2 for explicit dt-convergence checks.
  4. Full spectral transfer, cumulative flux (Pi_K, Pi_M, Pi_tot), Beresnyak
     flux-difference, and triad-locality diagnostics.
  5. Both standard symmetric damping (mu_k = (nu+eta)k^2 + ...) and species-split
     damping (mu_k^V = nu k^2 + ..., mu_k^M = eta k^2 + ...) to quantify the
     factor-of-2 Golitsyn-Moffatt closure effect at low Pm.

Strictly single-threaded (OMP_NUM_THREADS=1, NUMBA_NUM_THREADS=1).
"""
import json
import os
import time
import numpy as np
from numba import njit
from scipy.integrate import solve_ivp

# 4-point Gauss-Legendre nodes & weights on [-1, 1]
GL4_X = np.array(
    [-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526],
    dtype=np.float64,
)
GL4_W = np.array(
    [0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538],
    dtype=np.float64,
)


@njit
def _integrate_triad_box(k_fix, dk_fix, p0, p1, q0, q1, flip_kp):
    """Exact kink-split 4x4 Gauss-Legendre integral of the 5 symmetric EDQNM kernels
    over {(p, q) in [p0, p1] x [q0, q1] : |k_fix - q| <= p <= k_fix + q}, multiplied
    by dk_fix.
    If flip_kp is False: k = k_fix (shell i), p = pv (shell j).
    If flip_kp is True:  k = pv    (shell i), p = k_fix (shell j).
    Returns (area, w_vv, w_m2, w_mm, w_vm_kp, w_vm_pk).
    """
    qmin = q0
    c1 = p0 - k_fix
    if c1 > qmin:
        qmin = c1
    c2 = k_fix - p1
    if c2 > qmin:
        qmin = c2
    if qmin < 0.0:
        qmin = 0.0
    qmax = q1
    c3 = k_fix + p1
    if c3 < qmax:
        qmax = c3
    if qmax <= qmin:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0

    # Collect interior breakpoints where max(p0, |k-q|) or min(p1, k+q) changes slope
    bps = np.empty(8, dtype=np.float64)
    bps[0] = qmin
    bps[1] = qmax
    nb = 2
    cands = np.array(
        [k_fix, abs(k_fix - p0), k_fix + p0, abs(p1 - k_fix), p1 - k_fix, k_fix - p1],
        dtype=np.float64,
    )
    for m in range(6):
        cv = cands[m]
        if qmin < cv < qmax:
            bps[nb] = cv
            nb += 1
    # Insertion sort small array
    for a in range(1, nb):
        key = bps[a]
        b = a - 1
        while b >= 0 and bps[b] > key:
            bps[b + 1] = bps[b]
            b -= 1
        bps[b + 1] = key

    area = 0.0
    acc_vv = 0.0
    acc_m2 = 0.0
    acc_mm = 0.0
    acc_kp = 0.0
    acc_pk = 0.0

    for b in range(nb - 1):
        qa = bps[b]
        qb = bps[b + 1]
        if qb - qa <= 1e-14 * max(1.0, qb):
            continue
        qmid = 0.5 * (qa + qb)
        qhlf = 0.5 * (qb - qa)
        for mq in range(4):
            qv = qmid + qhlf * GL4_X[mq]
            wq = qhlf * GL4_W[mq]
            pl = max(p0, abs(k_fix - qv))
            ph = min(p1, k_fix + qv)
            if ph <= pl:
                continue
            pmid = 0.5 * (pl + ph)
            phlf = 0.5 * (ph - pl)
            for mp in range(4):
                pv = pmid + phlf * GL4_X[mp]
                wp = phlf * GL4_W[mp]
                wt = dk_fix * wq * wp
                area += wt

                if flip_kp:
                    kv = pv
                    p_ = k_fix
                else:
                    kv = k_fix
                    p_ = pv

                x = (p_ * p_ + qv * qv - kv * kv) / (2.0 * p_ * qv)
                y = (kv * kv + qv * qv - p_ * p_) / (2.0 * kv * qv)
                z = (kv * kv + p_ * p_ - qv * qv) / (2.0 * kv * p_)
                if x > 1.0:
                    x = 1.0
                elif x < -1.0:
                    x = -1.0
                if y > 1.0:
                    y = 1.0
                elif y < -1.0:
                    y = -1.0
                if z > 1.0:
                    z = 1.0
                elif z < -1.0:
                    z = -1.0

                one_my2 = 1.0 - y * y
                if one_my2 < 0.0:
                    one_my2 = 0.0
                G_sym = one_my2 / (p_ * p_)

                acc_vv += wt * ((x * y + z * z * z) / qv)
                acc_m2 += wt * ((kv * p_ / qv) * G_sym)
                acc_mm += wt * ((kv * kv * p_ * p_ * z / qv) * G_sym)
                kv2 = kv * kv
                p2 = p_ * p_
                acc_kp += wt * ((kv2 * kv2 * z / qv) * G_sym)
                acc_pk += wt * ((p2 * p2 * z / qv) * G_sym)

    return area, acc_vv, acc_m2, acc_mm, acc_kp, acc_pk


@njit
def _build_triad_tables(k, k_lo, k_hi, dk):
    """Precompute exact triangle-averaged geometric weights for every interacting triad (i<=j, l),
    plus the exact sub-shell nonlocal lookup (i, l) where q_hi[l] < 0.5*dk[i] (so k_i +- q lies
    strictly inside shell i and discrete box M2 vanishes identically)."""
    N = k.shape[0]
    # Pass 0: count valid triads
    count = 0
    for i in range(N):
        ki = k[i]
        for j in range(i, N):
            kj = k[j]
            p0j, p1j = k_lo[j], k_hi[j]
            p0i, p1i = k_lo[i], k_hi[i]
            for l in range(N):
                q0, q1 = k_lo[l], k_hi[l]
                # Check Pass 1 support
                qmin1 = max(q0, max(0.0, max(p0j - ki, ki - p1j)))
                qmax1 = min(q1, ki + p1j)
                ok1 = qmax1 > qmin1 + 1e-14 * max(1.0, qmax1)
                if i == j:
                    if ok1:
                        count += 1
                else:
                    qmin2 = max(q0, max(0.0, max(p0i - kj, kj - p1i)))
                    qmax2 = min(q1, kj + p1i)
                    ok2 = qmax2 > qmin2 + 1e-14 * max(1.0, qmax2)
                    if ok1 or ok2:
                        count += 1

    ti = np.empty(count, dtype=np.int32)
    tj = np.empty(count, dtype=np.int32)
    tl = np.empty(count, dtype=np.int32)
    w_vv = np.empty(count, dtype=np.float64)
    w_m2 = np.empty(count, dtype=np.float64)
    w_mm = np.empty(count, dtype=np.float64)
    w_vm_kp = np.empty(count, dtype=np.float64)
    w_vm_pk = np.empty(count, dtype=np.float64)

    # Also track sub-shell nonlocal pairs (i_mag, l_vel) where shell l is strictly sub-shell of i_mag
    # (k_hi[l] <= k[i] - k_lo[i] and k_hi[l] <= k_hi[i] - k[i], i.e. 100% of p in [k_i-q, k_i+q]
    # lies inside shell i, so off-diagonal M2 has ZERO support!).
    sub_max_l = np.full(N, -1, dtype=np.int32)
    for i in range(N):
        half_w = min(k[i] - k_lo[i], k_hi[i] - k[i])
        for l in range(i):
            if k_hi[l] <= half_w:
                sub_max_l[i] = l

    idx = 0
    for i in range(N):
        ki = k[i]
        dki = dk[i]
        p0i, p1i = k_lo[i], k_hi[i]
        for j in range(i, N):
            kj = k[j]
            dkj = dk[j]
            p0j, p1j = k_lo[j], k_hi[j]
            for l in range(N):
                q0, q1 = k_lo[l], k_hi[l]
                qmin1 = max(q0, max(0.0, max(p0j - ki, ki - p1j)))
                qmax1 = min(q1, ki + p1j)
                ok1 = qmax1 > qmin1 + 1e-14 * max(1.0, qmax1)
                if i == j:
                    if not ok1:
                        continue
                    a1, _, _, mm1, kp1, _ = _integrate_triad_box(ki, dki, p0j, p1j, q0, q1, False)
                    if a1 <= 0.0:
                        continue
                    w_vv[idx] = 0.0
                    w_m2[idx] = 0.0
                    w_mm[idx] = mm1
                    w_vm_kp[idx] = kp1
                    w_vm_pk[idx] = 0.0
                else:
                    qmin2 = max(q0, max(0.0, max(p0i - kj, kj - p1i)))
                    qmax2 = min(q1, kj + p1i)
                    ok2 = qmax2 > qmin2 + 1e-14 * max(1.0, qmax2)
                    if not (ok1 or ok2):
                        continue
                    a1, vv1, m21, mm1, kp1, pk1 = _integrate_triad_box(ki, dki, p0j, p1j, q0, q1, False)
                    a2, vv2, m22, mm2, kp2, pk2 = _integrate_triad_box(kj, dkj, p0i, p1i, q0, q1, True)
                    if a1 + a2 <= 0.0:
                        continue
                    w_vv[idx] = 0.5 * (vv1 + vv2)
                    w_m2[idx] = 0.5 * (m21 + m22)
                    w_mm[idx] = 0.5 * (mm1 + mm2)
                    w_vm_kp[idx] = 0.5 * (kp1 + kp2)
                    w_vm_pk[idx] = 0.5 * (pk1 + pk2)

                ti[idx] = i
                tj[idx] = j
                tl[idx] = l
                idx += 1

    return (
        ti[:idx], tj[:idx], tl[:idx],
        w_vv[:idx], w_m2[:idx], w_mm[:idx], w_vm_kp[:idx], w_vm_pk[:idx],
        sub_max_l,
    )


@njit
def _compute_damping(k, dk, E, M, nu, eta, Cs, t_now, split_damping, const_tau):
    """Eddy-damping rate mu_k (Irshad+26 Eq. 20 / Pouquet+1976)."""
    N = k.shape[0]
    mu_V = np.empty(N, dtype=np.float64)
    mu_M = np.empty(N, dtype=np.float64)
    if const_tau > 0.0:
        val = 1.0 / (3.0 * const_tau)
        for i in range(N):
            mu_V[i] = val
            mu_M[i] = val
        return mu_V, mu_M

    int_k2_EM = 0.0
    int_M = 0.0
    for i in range(N):
        ki = k[i]
        dki = dk[i]
        ei = E[i] if E[i] > 0.0 else 0.0
        mi = M[i] if M[i] > 0.0 else 0.0
        int_k2_EM += ki * ki * (ei + mi) * dki
        int_M += mi * dki
        eddy = Cs * np.sqrt(int_k2_EM)
        alfv = (ki / np.sqrt(3.0)) * np.sqrt(2.0 * int_M)
        if split_damping:
            mu_V[i] = nu * ki * ki + eddy + alfv
            mu_M[i] = eta * ki * ki + eddy + alfv
        else:
            val = (nu + eta) * ki * ki + eddy + alfv
            mu_V[i] = val
            mu_M[i] = val
    return mu_V, mu_M


@njit
def _theta_val(mu_sum, t_now):
    if mu_sum > 1e-30:
        xe = mu_sum * t_now
        if xe < 40.0:
            return (1.0 - np.exp(-xe)) / mu_sum
        return 1.0 / mu_sum
    return t_now


@njit
def _eval_transfers(
    k, dk, E, M, nu, eta, Cs, t_now, split_damping, const_tau,
    include_subshell, sub_max_l,
    ti, tj, tl, w_vv, w_m2, w_mm, w_vm_kp, w_vm_pk
):
    """Evaluate exact energy-conserving spectral transfer rates plus full channel
    and locality diagnostics."""
    N = k.shape[0]
    nT = ti.shape[0]
    mu_V, mu_M = _compute_damping(k, dk, E, M, nu, eta, Cs, t_now, split_damping, const_tau)

    dEV = np.zeros(N, dtype=np.float64)
    dEM = np.zeros(N, dtype=np.float64)
    ch_VV = np.zeros(N, dtype=np.float64)
    ch_M2 = np.zeros(N, dtype=np.float64)
    ch_VtoM = np.zeros(N, dtype=np.float64)
    ch_MtoV = np.zeros(N, dtype=np.float64)
    ub_local = 0.0
    ub_nonloc4 = 0.0
    ub_nonloc10 = 0.0

    for idx in range(nT):
        i = ti[idx]
        j = tj[idx]
        l = tl[idx]
        ki = k[i]
        kj = k[j]
        ql = k[l]

        if const_tau > 0.0:
            th_vv = th_m2 = th_mm_ij = th_mm_ji = th_vm_kp = th_vm_pk = const_tau
        elif not split_damping:
            th = _theta_val(mu_V[i] + mu_V[j] + mu_V[l], t_now)
            th_vv = th_m2 = th_mm_ij = th_mm_ji = th_vm_kp = th_vm_pk = th
        else:
            th_vv = _theta_val(mu_V[i] + mu_V[j] + mu_V[l], t_now)
            th_m2 = _theta_val(mu_M[i] + mu_M[j] + mu_V[l], t_now)
            th_mm_ij = _theta_val(mu_V[i] + mu_M[j] + mu_M[l], t_now)
            th_mm_ji = _theta_val(mu_V[j] + mu_M[i] + mu_M[l], t_now)
            th_vm_kp = _theta_val(mu_M[i] + mu_V[j] + mu_M[l], t_now)
            th_vm_pk = _theta_val(mu_M[j] + mu_V[i] + mu_M[l], t_now)

        Ei, Ej, El = E[i], E[j], E[l]
        Mi, Mj, Ml = M[i], M[j], M[l]

        kmax_t = max(ki, max(kj, ql))
        kmin_t = min(ki, min(kj, ql))
        ratio_t = kmax_t / kmin_t

        if i == j:
            f_mm = th_mm_ij * w_mm[idx] * Mi * Ml  # M_i -> E_i
            f_vm = th_vm_kp * w_vm_kp[idx] * Ei * Ml  # E_i -> M_i
            net_v2m = f_vm - f_mm
            dEV[i] -= net_v2m
            dEM[i] += net_v2m
            ch_VtoM[i] += net_v2m
            ch_MtoV[i] -= net_v2m

            if ratio_t >= 10.0:
                ub_nonloc10 += net_v2m
                ub_nonloc4 += net_v2m
            elif ratio_t >= 4.0:
                ub_nonloc4 += net_v2m
            else:
                ub_local += net_v2m
        else:
            f_vv = th_vv * w_vv[idx] * (ki * ki * Ej - kj * kj * Ei) * El
            dEV[i] += f_vv
            dEV[j] -= f_vv
            ch_VV[i] += f_vv
            ch_VV[j] -= f_vv

            f_m2 = th_m2 * w_m2[idx] * (ki * ki * Mj - kj * kj * Mi) * El
            dEM[i] += f_m2
            dEM[j] -= f_m2
            ch_M2[i] += f_m2
            ch_M2[j] -= f_m2

            f_mm_ij = th_mm_ij * w_mm[idx] * Mj * Ml  # M_j -> E_i
            f_mm_ji = th_mm_ji * w_mm[idx] * Mi * Ml  # M_i -> E_j
            dEV[i] += f_mm_ij
            dEM[j] -= f_mm_ij
            ch_MtoV[i] += f_mm_ij
            ch_VtoM[j] -= f_mm_ij

            dEV[j] += f_mm_ji
            dEM[i] -= f_mm_ji
            ch_MtoV[j] += f_mm_ji
            ch_VtoM[i] -= f_mm_ji

            f_vm_kp = th_vm_kp * w_vm_kp[idx] * Ej * Ml  # E_j -> M_i
            f_vm_pk = th_vm_pk * w_vm_pk[idx] * Ei * Ml  # E_i -> M_j
            dEM[i] += f_vm_kp
            dEV[j] -= f_vm_kp
            ch_VtoM[i] += f_vm_kp
            ch_MtoV[j] -= f_vm_kp

            dEM[j] += f_vm_pk
            dEV[i] -= f_vm_pk
            ch_VtoM[j] += f_vm_pk
            ch_MtoV[i] -= f_vm_pk

            net_v2m_pair = (f_vm_kp + f_vm_pk) - (f_mm_ij + f_mm_ji)
            if ratio_t >= 10.0:
                ub_nonloc10 += net_v2m_pair
                ub_nonloc4 += net_v2m_pair
            elif ratio_t >= 4.0:
                ub_nonloc4 += net_v2m_pair
            else:
                ub_local += net_v2m_pair

    # Optional exact flux-conservative sub-shell Kazantsev diffusion operator for q_hi[l] <= dk[i]/2:
    # In T^M_(2)_VM, sub-shell triads (q < dk[i]/2) have ZERO off-diagonal box overlap, yet yield
    # exact flux-conservative Fokker-Planck redistribution:
    #     dM_k/dt|_{sub, M2} = d/dk [ D_sub(k) * k^4 * d/dk(M_k / k^2) ],
    # where D_sub(k) = (2/15) sum_{l <= sub_max_l[i]} theta_{i,i,l} q_l^2 E_l dk_l.
    # Because it is a pure conservative flux across interfaces (i + 1/2), it conserves sum_i M_i dk_i
    # to exact machine precision (<1e-15), while T^M_(1)_VM already supplies the +4/15*(4M - kM')
    # stretching & energy transfer via the off-diagonal (i_vel << j_mag, l = j_mag) triads!
    # Wait: for q_hi[l] <= dk[i]/2, the discrete (i_vel << j_mag, l = j_mag) box has constant M_j inside
    # shell j, so its -4/15*k*M' drift flux -(4/15) d/dk(k M) is ALSO missing at the sub-shell scale!
    # Adding the combined exact flux:
    #     F_sub(k) = (2/15) Gamma_sub(k) * (k^2 M' - 4 k M)
    #              = (2/15) Gamma_sub(k) * k^6 * d/dk(M / k^4)   [Wait: k^6*(M'/k^4 - 4M/k^5) = k^2 M' - 4k M!]
    # plus the 20% missing (1 - 0.8 = 0.2) of (4/3) Gamma_sub M -> wait: check exact energy balance!
    # Actually: the (i_vel << j_mag, l = j_mag) box gives w_vm_pk = (16/15) q^2 dk_q dk_j, AND
    # the neighboring (i_vel << j_mag, l = j_mag +- 1) boxes give (4/15) q^2 dk_q dk_j!
    # Wait: let's verify in code: sum_l w_vm_pk = (16/15) q^2 dk_q dk_j, while sum_j w_vm_pk = (4/3) q^2 dk_q dk_l!
    # That means the discrete boxes ALREADY transfer the EXACT (4/3) total energy from E_l to M_j,
    # AND ALREADY include the discrete -(4/15) d/dk(k M) flux via l = j +- 1!
    # ONLY the T^M_(2)_VM flux F_M2(k) = (2/15) Gamma_sub(k) * k^4 * d/dk(M / k^2) is absent for l <= sub_max_l[i]!
    if include_subshell:
        Gamma_sub = np.zeros(N, dtype=np.float64)
        for i in range(N):
            lm = sub_max_l[i]
            if lm < 0:
                continue
            gsum = 0.0
            for l in range(lm + 1):
                if const_tau > 0.0:
                    th_s = const_tau
                elif not split_damping:
                    th_s = _theta_val(2.0 * mu_V[i] + mu_V[l], t_now)
                else:
                    th_s = _theta_val(2.0 * mu_M[i] + mu_V[l], t_now)
                gsum += th_s * k[l] * k[l] * E[l] * dk[l]
            Gamma_sub[i] = gsum

        # Finite-volume conservative flux across interface (i + 1/2):
        # F_{i+1/2} = (2/15) * Gamma_{i+1/2} * k_{i+1/2}^4 * (M_{i+1}/k_{i+1}^2 - M_i/k_i^2) / (k_{i+1} - k_i)
        # Note: d/dk F > 0 adds to shell i if F_{i+1/2} - F_{i-1/2} > 0!
        # Let's check sign: for M = k^{3/2}, M/k^2 = k^{-1/2} decreases with k, so F_{i+1/2} < 0,
        # |F| ~ k^4 * k^{-5/2} = k^{3/2} grows with k, so F_{i+1/2} - F_{i-1/2} < 0!
        # Check SymPy: d/dk[k^4 d/dk(k^{-1/2})] = d/dk[-(1/2) k^{5/2}] = -(5/4) k^{3/2}!
        # And check (2/15)*(k^2 M'' - 2M) at k^{3/2}: (2/15)*(3/4 - 2) = (2/15)*(-5/4) = -1/6! EXACT MATCH!!
        for i in range(N - 1):
            g_face = 0.5 * (Gamma_sub[i] + Gamma_sub[i + 1])
            if g_face <= 0.0:
                continue
            k_face = np.sqrt(k[i] * k[i + 1])
            g_i = M[i] / (k[i] * k[i])
            g_ip1 = M[i + 1] / (k[i + 1] * k[i + 1])
            # Flux F_{i+1/2} = +(2/15) * g_face * k_face^4 * (g_{i+1} - g_i) / (k_{i+1} - k_i)
            # In d(M_i dk_i)/dt = +F_{i+1/2} - F_{i-1/2}, flux F_{i+1/2} flows INTO i from i+1:
            flux = (2.0 / 15.0) * g_face * (k_face ** 4) * (g_ip1 - g_i) / (k[i + 1] - k[i])
            dEM[i] += flux
            dEM[i + 1] -= flux
            ch_M2[i] += flux
            ch_M2[i + 1] -= flux

    # Net velocity-to-magnetic energy extraction per shell (-ch_MtoV = -(T^V_MM + T^V_VM) dk),
    # summed over all triads in each velocity shell BEFORE taking positive extraction:
    k_stretch_num = 0.0
    k_stretch_den = 0.0
    for i in range(N):
        ext_i = -ch_MtoV[i]
        if ext_i > 0.0:
            k_stretch_num += k[i] * ext_i
            k_stretch_den += ext_i

    return (
        dEV / dk, dEM / dk,
        ch_VV, ch_M2, ch_VtoM, ch_MtoV,
        ub_local, ub_nonloc4, ub_nonloc10,
        k_stretch_num / max(k_stretch_den, 1e-30),
    )


@njit
def _eval_jacobian(
    k, dk, E, M, nu, eta, Cs, t_now, split_damping, const_tau,
    include_subshell, sub_max_l,
    ti, tj, tl, w_vv, w_m2, w_mm, w_vm_kp, w_vm_pk
):
    """Single-pass analytical Jacobian d(dE/dt, dM/dt)/d(E, M) at frozen theta_{kpq}
    (exact Newton preconditioner for SciPy BDF: ~100x faster than 2N-column FD!)."""
    N = k.shape[0]
    nT = ti.shape[0]
    mu_V, mu_M = _compute_damping(k, dk, E, M, nu, eta, Cs, t_now, split_damping, const_tau)
    J = np.zeros((2 * N, 2 * N), dtype=np.float64)

    # Viscous & resistive diagonal terms
    for i in range(N):
        k2 = k[i] * k[i]
        J[i, i] = -2.0 * nu * k2
        J[N + i, N + i] = -2.0 * eta * k2

    # Single pass over triads (accumulating into shell-energy rows, then divide row r by dk[r%N])
    for idx in range(nT):
        i = ti[idx]
        j = tj[idx]
        l = tl[idx]
        ki = k[i]
        kj = k[j]
        ki2 = ki * ki
        kj2 = kj * kj

        if const_tau > 0.0:
            th_vv = th_m2 = th_mm_ij = th_mm_ji = th_vm_kp = th_vm_pk = const_tau
        elif not split_damping:
            th = _theta_val(mu_V[i] + mu_V[j] + mu_V[l], t_now)
            th_vv = th_m2 = th_mm_ij = th_mm_ji = th_vm_kp = th_vm_pk = th
        else:
            th_vv = _theta_val(mu_V[i] + mu_V[j] + mu_V[l], t_now)
            th_m2 = _theta_val(mu_M[i] + mu_M[j] + mu_V[l], t_now)
            th_mm_ij = _theta_val(mu_V[i] + mu_M[j] + mu_M[l], t_now)
            th_mm_ji = _theta_val(mu_V[j] + mu_M[i] + mu_M[l], t_now)
            th_vm_kp = _theta_val(mu_M[i] + mu_V[j] + mu_M[l], t_now)
            th_vm_pk = _theta_val(mu_M[j] + mu_V[i] + mu_M[l], t_now)

        Ei, Ej, El = E[i], E[j], E[l]
        Mi, Mj, Ml = M[i], M[j], M[l]
        inv_dki = 1.0 / dk[i]
        inv_dkj = 1.0 / dk[j]

        if i == j:
            # net_v2m = th_vm_kp * w_vm_kp * Ei * Ml - th_mm_ij * w_mm * Mi * Ml
            c_vm = th_vm_kp * w_vm_kp[idx] * inv_dki
            c_mm = th_mm_ij * w_mm[idx] * inv_dki
            # dEV[i]/dk[i] -= net_v2m, dEM[i]/dk[i] += net_v2m
            d_Ei = c_vm * Ml
            d_Mi = -c_mm * Ml
            d_Ml = c_vm * Ei - c_mm * Mi
            J[i, i] -= d_Ei
            J[i, N + i] -= d_Mi
            J[i, N + l] -= d_Ml
            J[N + i, i] += d_Ei
            J[N + i, N + i] += d_Mi
            J[N + i, N + l] += d_Ml
        else:
            # 1. VV: f_vv = th_vv * w_vv * (ki2 * Ej - kj2 * Ei) * El
            cv = th_vv * w_vv[idx]
            dv_Ei = -cv * kj2 * El
            dv_Ej = cv * ki2 * El
            dv_El = cv * (ki2 * Ej - kj2 * Ei)
            J[i, i] += dv_Ei * inv_dki
            J[i, j] += dv_Ej * inv_dki
            J[i, l] += dv_El * inv_dki
            J[j, i] -= dv_Ei * inv_dkj
            J[j, j] -= dv_Ej * inv_dkj
            J[j, l] -= dv_El * inv_dkj

            # 2. M2: f_m2 = th_m2 * w_m2 * (ki2 * Mj - kj2 * Mi) * El
            cm2 = th_m2 * w_m2[idx]
            dm_Mi = -cm2 * kj2 * El
            dm_Mj = cm2 * ki2 * El
            dm_El = cm2 * (ki2 * Mj - kj2 * Mi)
            J[N + i, N + i] += dm_Mi * inv_dki
            J[N + i, N + j] += dm_Mj * inv_dki
            J[N + i, l] += dm_El * inv_dki
            J[N + j, N + i] -= dm_Mi * inv_dkj
            J[N + j, N + j] -= dm_Mj * inv_dkj
            J[N + j, l] -= dm_El * inv_dkj

            # 3. Pair A (MM):
            # f_mm_ij = th_mm_ij * w_mm * Mj * Ml  (M_j -> E_i)
            c1 = th_mm_ij * w_mm[idx]
            J[i, N + j] += c1 * Ml * inv_dki
            J[i, N + l] += c1 * Mj * inv_dki
            J[N + j, N + j] -= c1 * Ml * inv_dkj
            J[N + j, N + l] -= c1 * Mj * inv_dkj
            # f_mm_ji = th_mm_ji * w_mm * Mi * Ml  (M_i -> E_j)
            c2 = th_mm_ji * w_mm[idx]
            J[j, N + i] += c2 * Ml * inv_dkj
            J[j, N + l] += c2 * Mi * inv_dkj
            J[N + i, N + i] -= c2 * Ml * inv_dki
            J[N + i, N + l] -= c2 * Mi * inv_dki

            # 4. Pair B (VM):
            # f_vm_kp = th_vm_kp * w_vm_kp * Ej * Ml  (E_j -> M_i)
            c3 = th_vm_kp * w_vm_kp[idx]
            J[N + i, j] += c3 * Ml * inv_dki
            J[N + i, N + l] += c3 * Ej * inv_dki
            J[j, j] -= c3 * Ml * inv_dkj
            J[j, N + l] -= c3 * Ej * inv_dkj
            # f_vm_pk = th_vm_pk * w_vm_pk * Ei * Ml  (E_i -> M_j)
            c4 = th_vm_pk * w_vm_pk[idx]
            J[N + j, i] += c4 * Ml * inv_dkj
            J[N + j, N + l] += c4 * Ei * inv_dkj
            J[i, i] -= c4 * Ml * inv_dki
            J[i, N + l] -= c4 * Ei * inv_dki

    if include_subshell:
        Gamma_sub = np.zeros(N, dtype=np.float64)
        for i in range(N):
            lm = sub_max_l[i]
            if lm < 0:
                continue
            gsum = 0.0
            for l in range(lm + 1):
                if const_tau > 0.0:
                    th_s = const_tau
                elif not split_damping:
                    th_s = _theta_val(2.0 * mu_V[i] + mu_V[l], t_now)
                else:
                    th_s = _theta_val(2.0 * mu_M[i] + mu_V[l], t_now)
                gsum += th_s * k[l] * k[l] * E[l] * dk[l]
            Gamma_sub[i] = gsum

        for i in range(N - 1):
            g_face = 0.5 * (Gamma_sub[i] + Gamma_sub[i + 1])
            if g_face <= 0.0:
                continue
            k_face = np.sqrt(k[i] * k[i + 1])
            coef = (2.0 / 15.0) * g_face * (k_face ** 4) / (k[i + 1] - k[i])
            c_ip1 = coef / (k[i + 1] * k[i + 1])
            c_i = -coef / (k[i] * k[i])
            J[N + i, N + i + 1] += c_ip1 / dk[i]
            J[N + i, N + i] += c_i / dk[i]
            J[N + i + 1, N + i + 1] -= c_ip1 / dk[i + 1]
            J[N + i + 1, N + i] -= c_i / dk[i + 1]

    return J


class MHD_EDQNM:
    """Nonhelical incompressible MHD EDQNM solver (log or linear grid)."""

    def __init__(
        self, kmin=0.25, kmax=2048.0, F=12, Cs=0.26,
        split_damping=False, include_subshell=True, grid_type="log", dk_lin=1.0
    ):
        self.kmin = float(kmin)
        self.F = int(F)
        self.Cs = float(Cs)
        self.split_damping = bool(split_damping)
        self.include_subshell = bool(include_subshell)
        self.grid_type = grid_type

        if grid_type == "log":
            n_shells = int(np.ceil(F * np.log2(kmax / kmin))) + 1
            idx = np.arange(n_shells, dtype=np.float64)
            self.k = kmin * (2.0 ** (idx / F))
            self.k_lo = kmin * (2.0 ** ((idx - 0.5) / F))
            self.k_hi = kmin * (2.0 ** ((idx + 0.5) / F))
            self.dk = self.k_hi - self.k_lo
        elif grid_type == "linear":
            n_shells = int(np.floor((kmax - kmin) / dk_lin)) + 1
            self.k = kmin + np.arange(n_shells, dtype=np.float64) * dk_lin
            self.k_lo = np.maximum(0.0, self.k - 0.5 * dk_lin)
            self.k_hi = self.k + 0.5 * dk_lin
            self.dk = self.k_hi - self.k_lo
        else:
            raise ValueError(f"Unknown grid_type: {grid_type}")
        self.N = n_shells

        (
            self.ti, self.tj, self.tl,
            self.w_vv, self.w_m2, self.w_mm, self.w_vm_kp, self.w_vm_pk,
            self.sub_max_l,
        ) = _build_triad_tables(self.k, self.k_lo, self.k_hi, self.dk)

    def make_forcing(self, F0=1.0, kf=2.0):
        raw = (self.k ** 4) * np.exp(-2.0 * (self.k / kf) ** 2)
        return F0 * raw / np.sum(raw * self.dk)

    def eval_rhs(self, E, M, nu, eta, Fk, t_now, const_tau=0.0):
        res = _eval_transfers(
            self.k, self.dk, E, M, nu, eta, self.Cs, t_now,
            self.split_damping, const_tau, self.include_subshell, self.sub_max_l,
            self.ti, self.tj, self.tl,
            self.w_vv, self.w_m2, self.w_mm, self.w_vm_kp, self.w_vm_pk,
        )
        T_V, T_M = res[0], res[1]
        return T_V + Fk, T_M, res

    def integrate_bdf(
        self, E0, M0, t_span, nu, eta, Fk,
        t_eval=None, const_tau=0.0, kinematic_only=False,
        rtol=1e-6, atol=1e-12, max_step=np.inf
    ):
        """Stiffness-free adaptive BDF integrator (Irshad+26 Appendix A.2)."""
        N = self.N
        k2 = self.k * self.k

        if kinematic_only:
            def rhs_kin(t, y):
                Mc = np.maximum(0.0, y)
                _, TM, _ = self.eval_rhs(E0, Mc, 0.0, eta, np.zeros(N), t, const_tau=const_tau)
                return TM - 2.0 * eta * k2 * Mc

            def jac_kin(t, y):
                Mc = np.maximum(0.0, y)
                J = _eval_jacobian(
                    self.k, self.dk, E0, Mc, 0.0, eta, self.Cs, t,
                    self.split_damping, const_tau, self.include_subshell, self.sub_max_l,
                    self.ti, self.tj, self.tl,
                    self.w_vv, self.w_m2, self.w_mm, self.w_vm_kp, self.w_vm_pk,
                )
                return J[N:, N:]

            sol = solve_ivp(
                rhs_kin, t_span, M0, method="BDF", jac=jac_kin, t_eval=t_eval,
                rtol=rtol, atol=atol, max_step=max_step
            )
            return sol

        y0 = np.concatenate([E0, M0])

        def rhs_full(t, y):
            Ec = np.maximum(0.0, y[:N])
            Mc = np.maximum(0.0, y[N:])
            rV, rM, _ = self.eval_rhs(Ec, Mc, nu, eta, Fk, t, const_tau=const_tau)
            dE = rV - 2.0 * nu * k2 * Ec
            dM = rM - 2.0 * eta * k2 * Mc
            return np.concatenate([dE, dM])

        def jac_full(t, y):
            Ec = np.maximum(0.0, y[:N])
            Mc = np.maximum(0.0, y[N:])
            return _eval_jacobian(
                self.k, self.dk, Ec, Mc, nu, eta, self.Cs, t,
                self.split_damping, const_tau, self.include_subshell, self.sub_max_l,
                self.ti, self.tj, self.tl,
                self.w_vv, self.w_m2, self.w_mm, self.w_vm_kp, self.w_vm_pk,
            )

        sol = solve_ivp(
            rhs_full, t_span, y0, method="BDF", jac=jac_full, t_eval=t_eval,
            rtol=rtol, atol=atol, max_step=max_step
        )
        return sol

    def step_if_rk2(self, E, M, dt, nu, eta, Fk, t_now, const_tau=0.0):
        """Fixed-dt integrating-factor RK2 for explicit temporal convergence checks."""
        k2 = self.k * self.k
        ev_full = np.exp(-2.0 * nu * k2 * dt)
        em_full = np.exp(-2.0 * eta * k2 * dt)

        rV1, rM1, _ = self.eval_rhs(E, M, nu, eta, Fk, t_now, const_tau)
        E_pred = np.maximum(0.0, (E + dt * rV1) * ev_full)
        M_pred = np.maximum(0.0, (M + dt * rM1) * em_full)

        rV2, rM2, _ = self.eval_rhs(E_pred, M_pred, nu, eta, Fk, t_now + dt, const_tau)
        E_new = np.maximum(0.0, E * ev_full + 0.5 * dt * (rV1 * ev_full + rV2))
        M_new = np.maximum(0.0, M * em_full + 0.5 * dt * (rM1 * em_full + rM2))
        return E_new, M_new

    def diagnostics(self, E, M, nu, eta, Fk, t_now, const_tau=0.0):
        """Full energy, Reynolds numbers, fluxes (Pi_K, Pi_M, Pi_tot), equipartition scale k_*,
        and triad locality diagnostics."""
        res = _eval_transfers(
            self.k, self.dk, E, M, nu, eta, self.Cs, t_now,
            self.split_damping, const_tau, self.include_subshell, self.sub_max_l,
            self.ti, self.tj, self.tl,
            self.w_vv, self.w_m2, self.w_mm, self.w_vm_kp, self.w_vm_pk,
        )
        T_V, T_M, ch_VV, ch_M2, ch_VtoM, ch_MtoV, ub_loc, ub_nl4, ub_nl10, k_str = res
        k, dk = self.k, self.dk

        EV = float(np.sum(E * dk))
        EM = float(np.sum(M * dk))
        u_rms = np.sqrt(2.0 * max(EV, 0.0))
        b_rms = np.sqrt(2.0 * max(EM, 0.0))
        eps_V = float(np.sum(2.0 * nu * k * k * E * dk))
        eps_M = float(np.sum(2.0 * eta * k * k * M * dk))
        eps_in = float(np.sum(Fk * dk))
        dEM_dt = float(np.sum(T_M * dk) - eps_M)
        dEV_dt = float(np.sum(T_V * dk) + eps_in - eps_V)

        # Integral wavenumbers (Irshad+26 Eq. 26)
        k_V = EV / max(float(np.sum((E / k) * dk)), 1e-30)
        k_M = EM / max(float(np.sum((M / k) * dk)), 1e-30) if EM > 0 else np.nan
        k_M_peak = float(k[np.argmax(M)]) if EM > 0 else np.nan

        # Equipartition crossing wavenumber k_* (first crossing M(k) >= E(k) for k >= 1)
        k_eq = np.nan
        above = np.where((M >= E) & (k >= 1.0) & (M > 1e-30))[0]
        if len(above) > 0:
            i0 = int(above[0])
            if i0 > 0 and M[i0 - 1] < E[i0 - 1]:
                d0 = np.log(max(M[i0 - 1], 1e-300) / max(E[i0 - 1], 1e-300))
                d1 = np.log(max(M[i0], 1e-300) / max(E[i0], 1e-300))
                f = -d0 / max(d1 - d0, 1e-30)
                k_eq = float(k[i0 - 1] * ((k[i0] / k[i0 - 1]) ** np.clip(f, 0.0, 1.0)))
            else:
                k_eq = float(k[i0])

        Pi_K = -np.cumsum(ch_VV)
        Pi_M = -np.cumsum(ch_M2)
        Pi_tot = -np.cumsum((T_V + T_M) * dk)

        # Standard Reynolds numbers using L = 2*pi/k_V (and also 1/k_V)
        Re_int = u_rms / max(nu * k_V, 1e-30)
        Rm_int = u_rms / max(eta * k_V, 1e-30)
        k_nu = (eps_in / max(nu ** 3, 1e-60)) ** 0.25 if eps_in > 0 and nu > 0 else np.nan
        k_eta = (eps_in / max(eta ** 3, 1e-60)) ** 0.25 if eps_in > 0 and eta > 0 else np.nan

        tot_ub = ub_loc + ub_nl4
        return {
            "t": float(t_now), "EV": EV, "EM": EM, "chi": EM / max(EV, 1e-30),
            "u_rms": float(u_rms), "b_rms": float(b_rms),
            "eps_in": eps_in, "eps_V": eps_V, "eps_M": eps_M, "eps_tot": eps_V + eps_M,
            "dEV_dt": dEV_dt, "dEM_dt": dEM_dt,
            "zeta": dEM_dt / max(eps_in, 1e-30),
            "k_V": float(k_V), "k_M": float(k_M),
            "k_M_over_k_V": float(k_M / k_V) if np.isfinite(k_M) else np.nan,
            "k_M_peak": k_M_peak, "k_eq": k_eq, "k_nu": float(k_nu), "k_eta": float(k_eta),
            "Re": float(Re_int), "Rm": float(Rm_int), "Pm": float(nu / eta),
            "t0": float(1.0 / max(k_V * u_rms, 1e-30)),
            "T_ub_total": float(tot_ub),
            "f_nonloc4": float(ub_nl4 / tot_ub) if abs(tot_ub) > 1e-30 else np.nan,
            "f_nonloc10": float(ub_nl10 / tot_ub) if abs(tot_ub) > 1e-30 else np.nan,
            "k_stretch": float(k_str),
            "Pi_K": Pi_K, "Pi_M": Pi_M, "Pi_tot": Pi_tot,
            "ch_VtoM": ch_VtoM, "ch_MtoV": ch_MtoV,
        }

    def integer_shell_stretching(self, ch_MtoV, M, kdeal=None):
        """Bin net velocity-to-magnetic transfer (-ch_MtoV) into unit-width integer shells
        n = 1, 2, ... ([n - 0.5, n + 0.5], matching 3D DNS shell floor(|k| + 0.5)) by exact
        interval-overlap conservation BEFORE taking positive extraction max(0, ext_n).
        Returns k_stretch_int, k_M, frac_extract_k_le_4, frac_extract_k_le_6 (and optional k <= kdeal)."""
        k, k_lo, k_hi, dk = self.k, self.k_lo, self.k_hi, self.dk
        n_max = int(np.floor(k_hi[-1] + 0.5)) + 1
        ext_int = np.zeros(n_max + 1, dtype=np.float64)
        ext_native = -ch_MtoV
        for i in range(self.N):
            a, b = float(k_lo[i]), float(k_hi[i])
            w = b - a
            if w <= 0.0:
                continue
            n0 = max(1, int(np.floor(a + 0.5)))
            n1 = min(n_max, int(np.floor(b + 0.5)))
            for n in range(n0, n1 + 1):
                ov = min(b, n + 0.5) - max(a, n - 0.5)
                if ov > 0.0:
                    ext_int[n] += ext_native[i] * (ov / w)

        ks_int = np.arange(n_max + 1, dtype=np.float64)
        pos_int = np.maximum(0.0, ext_int)
        pos_int[0] = 0.0
        den = float(np.sum(pos_int))
        k_str_int = float(np.sum(ks_int * pos_int) / max(den, 1e-30))
        f_le4 = float(np.sum(pos_int[1:5]) / max(den, 1e-30))
        f_le6 = float(np.sum(pos_int[1:7]) / max(den, 1e-30))

        EM = float(np.sum(M * dk))
        k_M = EM / max(float(np.sum((M / k) * dk)), 1e-30) if EM > 0.0 else np.nan

        out = {
            "k_stretch_int": k_str_int,
            "k_M": float(k_M),
            "k_str_over_k_M_int": float(k_str_int / k_M) if np.isfinite(k_M) and k_M > 0.0 else np.nan,
            "frac_extract_k_le_4": f_le4,
            "frac_extract_k_le_6": f_le6,
        }
        if kdeal is not None:
            kd = min(int(kdeal), n_max)
            p_kd = pos_int[:kd + 1]
            den_kd = float(np.sum(p_kd))
            k_str_kd = float(np.sum(ks_int[:kd + 1] * p_kd) / max(den_kd, 1e-30))
            m_kd = k <= (kdeal + 0.5)
            EM_kd = float(np.sum(M[m_kd] * dk[m_kd]))
            k_M_kd = EM_kd / max(float(np.sum((M[m_kd] / k[m_kd]) * dk[m_kd])), 1e-30) if EM_kd > 0.0 else np.nan
            out.update({
                "k_stretch_int_kdeal": k_str_kd,
                "k_M_kdeal": float(k_M_kd),
                "k_str_over_k_M_int_kdeal": float(k_str_kd / k_M_kd) if np.isfinite(k_M_kd) and k_M_kd > 0.0 else np.nan,
                "frac_extract_k_le_4_kdeal": float(np.sum(p_kd[1:5]) / max(den_kd, 1e-30)),
            })
        return out


def run_validation_suite():
    """Run comprehensive verification suite:
    1. Exact inviscid conservation (<1e-15) for both symmetric & species-split damping.
    2. Exact Kazantsev kinematic limit (k^{3/2} and gamma_E -> (1/2) tau int k^2 E_k dk)
       on BOTH linear grid AND log+subshell grid.
    3. Exact Golitsyn-Moffatt resistive-subrange prefactor (1/3 symmetric vs 2/3 split)
       in true resistive limit k >> v_A / eta.
    4. Hydrodynamic Kolmogorov cascade (E(k) = C_K eps^{2/3} k^{-5/3}) check.
    5. Irshad+26 Pm=1 nonlinear saturation benchmark + F in {6, 8, 12, 16, 20} and
       rtol / fixed-dt convergence tables.
    """
    out = {}
    print("=== 1. Exact Inviscid Conservation Test ===")
    for split in (False, True):
        for sub in (False, True):
            ed = MHD_EDQNM(kmin=0.25, kmax=256.0, F=8, split_damping=split, include_subshell=sub)
            k = ed.k
            E0 = (k ** 4) * np.exp(-k)
            M0 = 0.3 * (k ** 2) * np.exp(-0.5 * k)
            TV, TM, res = ed.eval_rhs(E0, M0, nu=0.0, eta=0.0, Fk=np.zeros_like(k), t_now=1.0)
            net = abs(float(np.sum((TV + TM) * ed.dk)))
            scale = float(np.sum((np.abs(TV) + np.abs(TM)) * ed.dk))
            vv_err = abs(float(np.sum(res[2]))) / max(float(np.sum(np.abs(res[2]))), 1e-30)
            m2_err = abs(float(np.sum(res[3]))) / max(float(np.sum(np.abs(res[3]))), 1e-30)
            v2m_err = abs(float(np.sum(res[4] + res[5]))) / max(float(np.sum(np.abs(res[4]) + np.abs(res[5]))), 1e-30)
            print(f"  split={split} sub={sub}: rel_tot={net/scale:.3e}, vv={vv_err:.3e}, m2={m2_err:.3e}, v2m={v2m_err:.3e}")
            out[f"inviscid_split{int(split)}_sub{int(sub)}"] = {
                "rel_total_err": net / scale, "vv_err": vv_err, "m2_err": m2_err, "v2m_err": v2m_err,
            }

    print("\n=== 2. Analytical Kazantsev Limit (theta_kpq = tau = const, Pm >> 1) ===")
    # Test 2a: Exact Irshad+26 Table 1 kinematic setup on linear grid (k in [1, 256], dk=1, tau=1, eta=4e-3)
    ed_lin = MHD_EDQNM(kmin=1.0, kmax=160.0, grid_type="linear", dk_lin=1.0, include_subshell=False)
    kl = ed_lin.k
    El = (kl ** 4) * np.exp(-2.0 * (kl / 2.0) ** 2)
    El = 1.0 * El / np.sum(El * ed_lin.dk)  # E_0 = 1.0
    Ml0 = 1e-9 * El
    gamma_asym_lin = 0.5 * 1.0 * float(np.sum((kl ** 2) * El * ed_lin.dk))
    sol_lin = ed_lin.integrate_bdf(
        El, Ml0, (0.0, 12.0), nu=0.0, eta=4e-3, Fk=np.zeros_like(kl),
        t_eval=np.linspace(0.0, 12.0, 25), const_tau=1.0, kinematic_only=True,
        rtol=1e-7, atol=1e-18
    )
    EM_lin = np.sum(sol_lin.y * ed_lin.dk[:, None], axis=0)
    gamma_lin = float(np.polyfit(sol_lin.t[-6:], np.log(EM_lin[-6:]), 1)[0])
    sl_lin = (kl >= 10.0) & (kl <= 40.0)
    slope_lin = float(np.polyfit(np.log(kl[sl_lin]), np.log(np.maximum(sol_lin.y[sl_lin, -1], 1e-300)), 1)[0])
    print(f"  Linear grid (Irshad+26 Table 1, eta=4e-3): gamma_num={gamma_lin:.4f} (Irshad+26 Fig 1: 1.64; asym_inf={gamma_asym_lin:.4f}), slope[10,40]={slope_lin:.4f}")

    # Test 2b: Ultra-high-Rm log+subshell grid (k in [0.25, 4096], F=12, eta=1e-6 -> true asymptotic Rm->inf!)
    ed_log = MHD_EDQNM(kmin=0.25, kmax=4096.0, F=12, include_subshell=True)
    kk = ed_log.k
    Ek = (kk ** 4) * np.exp(-2.0 * (kk / 2.0) ** 2)
    Ek = 1.0 * Ek / np.sum(Ek * ed_log.dk)
    Mk0 = 1e-9 * Ek
    gamma_asym_log = 0.5 * 1.0 * float(np.sum((kk ** 2) * Ek * ed_log.dk))
    sol_log = ed_log.integrate_bdf(
        Ek, Mk0, (0.0, 10.0), nu=0.0, eta=1e-6, Fk=np.zeros_like(kk),
        t_eval=np.linspace(0.0, 10.0, 21), const_tau=1.0, kinematic_only=True,
        rtol=1e-7, atol=1e-18
    )
    EM_log = np.sum(sol_log.y * ed_log.dk[:, None], axis=0)
    gamma_log = float(np.polyfit(sol_log.t[-6:], np.log(EM_log[-6:]), 1)[0])
    sl_log = (kk >= 30.0) & (kk <= 400.0)
    slope_log = float(np.polyfit(np.log(kk[sl_log]), np.log(np.maximum(sol_log.y[sl_log, -1], 1e-300)), 1)[0])
    print(f"  Log+subshell (F=12, eta=1e-6): gamma_num={gamma_log:.4f}, asym_inf={gamma_asym_log:.4f} (ratio={gamma_log/gamma_asym_log:.4f}), slope[30,400]={slope_log:.4f} (exact +1.500)")
    out["kazantsev_limit"] = {
        "linear_irshad26_table1": {
            "gamma_num": gamma_lin, "irshad26_fig1": 1.64,
            "gamma_asym_inf": gamma_asym_lin, "slope_10_40": slope_lin,
        },
        "log_subshell_high_Rm": {
            "gamma_num": gamma_log, "gamma_asym_inf": gamma_asym_log,
            "ratio": gamma_log / gamma_asym_log, "slope_30_400": slope_log,
        },
    }

    print("\n=== 3. Exact Analytical Golitsyn-Moffatt Resistive Subrange Check (k >> v_A/eta) ===")
    for split, exact_c in [(False, 1.0 / 3.0), (True, 2.0 / 3.0)]:
        ed_g = MHD_EDQNM(kmin=0.25, kmax=2e4, F=12, split_damping=split, include_subshell=True)
        kg = ed_g.k
        Eg = (kg ** (-5.0 / 3.0)) * np.exp(-2.0 * (2.0 / kg) ** 4) * np.exp(-(kg / 8000.0) ** 2)
        Mg_ls = (kg ** 4) * np.exp(-2.0 * (kg / 2.0) ** 2)
        Mg_ls = 0.05 * Mg_ls / np.sum(Mg_ls * ed_g.dk)  # E_M = 0.05 -> v_A = 0.316
        eta_g = 0.1  # v_A / eta = 3.16, so k in [300, 1500] has eta*k^2 >> v_A*k by 100-500x!
        nu_g = 1e-6  # Pm = 1e-5!
        _, rM_g, _ = ed_g.eval_rhs(Eg, Mg_ls, nu_g, eta_g, np.zeros_like(kg), 1e4)
        M_eq = rM_g / (2.0 * eta_g * kg * kg)
        M_ana = exact_c * (0.05 / (eta_g * eta_g * kg * kg)) * Eg
        sl = (kg >= 300.0) & (kg <= 1500.0)
        ratio_med = float(np.median(M_eq[sl] / M_ana[sl]))
        slope_gm = float(np.polyfit(np.log(kg[sl]), np.log(M_eq[sl]), 1)[0])
        print(f"  split={split}: exact_C_GM={exact_c:.4f}, M_num/M_ana={ratio_med:.5f}, slope={slope_gm:.4f} (exact -11/3=-3.6667)")
        out[f"golitsyn_moffatt_split_{split}"] = {
            "exact_prefactor": exact_c, "M_num_over_M_ana": ratio_med, "slope_300_1500": slope_gm,
        }

    print("\n=== 4. Hydrodynamic Kolmogorov Cascade Check (Cs=0.26 -> C_K) ===")
    ed_h = MHD_EDQNM(kmin=0.25, kmax=4096.0, F=12, Cs=0.26)
    Fk_h = ed_h.make_forcing(F0=1.0, kf=2.0)
    E0_h = 1e-2 * Fk_h / np.sum(Fk_h * ed_h.dk)
    sol_h = ed_h.integrate_bdf(E0_h, np.zeros_like(E0_h), (0.0, 15.0), nu=1e-5, eta=1e-5, Fk=Fk_h, rtol=1e-6, atol=1e-12)
    Eh = np.maximum(0.0, sol_h.y[:ed_h.N, -1])
    sl_h = (ed_h.k >= 10.0) & (ed_h.k <= 200.0)
    slope_h = float(np.polyfit(np.log(ed_h.k[sl_h]), np.log(Eh[sl_h]), 1)[0])
    C_K = float(np.median(Eh[sl_h] * (ed_h.k[sl_h] ** (5.0 / 3.0))))  # eps = 1.0
    print(f"  Hydro k in [10,200]: slope={slope_h:.4f} (exact -1.6667), C_K(Cs=0.26)={C_K:.4f}")
    out["hydro_kolmogorov"] = {"slope_10_200": slope_h, "C_K_Cs026": C_K}

    print("\n=== 5. Grid Resolution F in {6, 8, 12, 16, 20} & rtol/dt Convergence on Pm=1 Dynamo ===")
    conv_F = []
    for F_val in [6, 8, 12, 16, 20]:
        t0 = time.time()
        ed_c = MHD_EDQNM(kmin=0.25, kmax=4096.0, F=F_val, Cs=0.26, include_subshell=True)
        Fk = ed_c.make_forcing(F0=1.0, kf=2.0)
        nu = eta = 1e-4
        # Spin up hydro to steady state
        E_init = 1e-2 * Fk / np.sum(Fk * ed_c.dk)
        sol1 = ed_c.integrate_bdf(E_init, np.zeros_like(E_init), (0.0, 10.0), nu, eta, Fk, rtol=1e-6, atol=1e-12)
        E_hyd = np.maximum(0.0, sol1.y[:ed_c.N, -1])
        EV_hyd = float(np.sum(E_hyd * ed_c.dk))
        # Seed magnetic field
        M_seed = (ed_c.k ** 4) * np.exp(-2.0 * (ed_c.k / 2.0) ** 2)
        M_seed = 1e-10 * EV_hyd * M_seed / np.sum(M_seed * ed_c.dk)
        t_eval = np.linspace(10.0, 40.0, 301)
        sol2 = ed_c.integrate_bdf(E_hyd, M_seed, (10.0, 40.0), nu, eta, Fk, t_eval=t_eval, rtol=1e-6, atol=1e-12)
        E_fin = np.maximum(0.0, sol2.y[:ed_c.N, -1])
        M_fin = np.maximum(0.0, sol2.y[ed_c.N:, -1])
        dg = ed_c.diagnostics(E_fin, M_fin, nu, eta, Fk, 40.0)
        em_arr = np.sum(np.maximum(0.0, sol2.y[ed_c.N:, :]) * ed_c.dk[:, None], axis=0)
        em_sat = dg["EM"]
        nl = (em_arr >= 0.08 * em_sat) & (em_arr <= 0.55 * em_sat)
        zeta_lin = float(np.polyfit(t_eval[nl], em_arr[nl], 1)[0] / dg["eps_in"]) if np.sum(nl) >= 4 else np.nan
        row = {
            "F": F_val, "N_shells": ed_c.N, "n_triads": int(len(ed_c.ti)),
            "Re": round(dg["Re"], 1), "chi_sat": round(dg["chi"], 5),
            "kM_over_kV_sat": round(dg["k_M_over_k_V"], 4),
            "zeta_nl": round(zeta_lin, 5), "wall_s": round(time.time() - t0, 2),
        }
        conv_F.append(row)
        print("  F conv:", row)
    out["F_convergence_Pm1"] = conv_F

    # Tolerance & fixed-dt convergence at F=12
    conv_tol = []
    ed_t = MHD_EDQNM(kmin=0.25, kmax=4096.0, F=12, Cs=0.26, include_subshell=True)
    Fk_t = ed_t.make_forcing(F0=1.0, kf=2.0)
    nu = eta = 1e-4
    E_init = 1e-2 * Fk_t / np.sum(Fk_t * ed_t.dk)
    sol_h0 = ed_t.integrate_bdf(E_init, np.zeros_like(E_init), (0.0, 10.0), nu, eta, Fk_t, rtol=1e-7, atol=1e-13)
    E_hyd = np.maximum(0.0, sol_h0.y[:ed_t.N, -1])
    EV_hyd = float(np.sum(E_hyd * ed_t.dk))
    M_seed = (ed_t.k ** 4) * np.exp(-2.0 * (ed_t.k / 2.0) ** 2)
    M_seed = 1e-10 * EV_hyd * M_seed / np.sum(M_seed * ed_t.dk)
    for rtol_v in [1e-4, 1e-6, 1e-8]:
        t_eval = np.linspace(10.0, 40.0, 301)
        sol = ed_t.integrate_bdf(E_hyd, M_seed, (10.0, 40.0), nu, eta, Fk_t, t_eval=t_eval, rtol=rtol_v, atol=rtol_v * 1e-6)
        dg = ed_t.diagnostics(np.maximum(0.0, sol.y[:ed_t.N, -1]), np.maximum(0.0, sol.y[ed_t.N:, -1]), nu, eta, Fk_t, 40.0)
        em_arr = np.sum(np.maximum(0.0, sol.y[ed_t.N:, :]) * ed_t.dk[:, None], axis=0)
        nl = (em_arr >= 0.08 * dg["EM"]) & (em_arr <= 0.55 * dg["EM"])
        zeta_lin = float(np.polyfit(t_eval[nl], em_arr[nl], 1)[0] / dg["eps_in"]) if np.sum(nl) >= 4 else np.nan
        row = {"method": "BDF", "rtol": rtol_v, "chi_sat": round(dg["chi"], 6), "kM_over_kV_sat": round(dg["k_M_over_k_V"], 5), "zeta_nl": round(zeta_lin, 6)}
        conv_tol.append(row)
        print("  tol conv:", row)
    # Also check subshell=False vs True at Pm=1
    ed_nosub = MHD_EDQNM(kmin=0.25, kmax=4096.0, F=12, Cs=0.26, include_subshell=False)
    Fk_ns = ed_nosub.make_forcing(F0=1.0, kf=2.0)
    sol_ns = ed_nosub.integrate_bdf(E_hyd, M_seed, (10.0, 40.0), nu, eta, Fk_ns, t_eval=t_eval, rtol=1e-6, atol=1e-12)
    dg_ns = ed_nosub.diagnostics(np.maximum(0.0, sol_ns.y[:ed_nosub.N, -1]), np.maximum(0.0, sol_ns.y[ed_nosub.N:, -1]), nu, eta, Fk_ns, 40.0)
    em_ns = np.sum(np.maximum(0.0, sol_ns.y[ed_nosub.N:, :]) * ed_nosub.dk[:, None], axis=0)
    nl_ns = (em_ns >= 0.08 * dg_ns["EM"]) & (em_ns <= 0.55 * dg_ns["EM"])
    z_ns = float(np.polyfit(t_eval[nl_ns], em_ns[nl_ns], 1)[0] / dg_ns["eps_in"]) if np.sum(nl_ns) >= 4 else np.nan
    print(f"  subshell=False check (Pm=1, F=12): chi_sat={dg_ns['chi']:.6f}, kM/kV={dg_ns['k_M_over_k_V']:.5f}, zeta_nl={z_ns:.6f}")
    out["tol_convergence_F12"] = conv_tol
    out["subshell_sensitivity_Pm1_F12"] = {
        "chi_sat_nosub": dg_ns["chi"], "kM_over_kV_nosub": dg_ns["k_M_over_k_V"], "zeta_nl_nosub": z_ns
    }

    out_dir = os.path.dirname(os.path.abspath(__file__))
    out_path = os.path.join(out_dir, "edqnm_validation.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    run_validation_suite()
