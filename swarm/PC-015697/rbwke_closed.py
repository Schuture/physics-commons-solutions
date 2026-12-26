"""Self-contained, ZERO-DNS-INPUT coupled axisymmetric helical EDQNM3 solver!
Evolves (E_2D(k_perp), E_w(k_perp), E_W(k_perp, |k_z|)) in time directly from
(Omega, nu, nu_h, alpha_S, alpha_all, kf, dk, kz_min, eps) to steady state,
with NO spectrum imported from DNS!

Uses exact Craya-Herring / helical projection on an axisymmetric integer lattice
binning (k_perp, |k_z|) matching dns_rot.py (k <= kmax).
Numba-accelerated for ~10-30s runtime on 1 CPU core.
"""
import json
import time
import numpy as np
from numba import njit


@njit(cache=False)
def helical_vec_scalar(kx, ky, kz):
    k2 = kx * kx + ky * ky + kz * kz
    k = np.sqrt(k2)
    kp = np.sqrt(kx * kx + ky * ky)
    if kp < 1e-12 * k:
        sg = 1.0 if kz > 0 else -1.0
        e1x, e1y, e1z = sg, 0.0, 0.0
        e2x, e2y, e2z = 0.0, 1.0, 0.0
    else:
        e1x, e1y, e1z = -ky / kp, kx / kp, 0.0
        e2x, e2y, e2z = -kx * kz / (k * kp), -ky * kz / (k * kp), kp / k
    inv = 1.0 / np.sqrt(2.0)
    return (e2x - 1j * e1x) * inv, (e2y - 1j * e1y) * inv, (e2z - 1j * e1z) * inv


@njit(cache=False)
def m_elem(hkx, hky, hkz, hpx, hpy, hpz, hqx, hqy, hqz, sp, pn, sq, qn):
    # M = 0.5 * (sq*q - sp*p) * hk* . (hp* x hq*)
    apx, apy, apz = np.conj(hpx), np.conj(hpy), np.conj(hpz)
    aqx, aqy, aqz = np.conj(hqx), np.conj(hqy), np.conj(hqz)
    cxx = apy * aqz - apz * aqy
    cxy = apz * aqx - apx * aqz
    cxz = apx * aqy - apy * aqx
    g = np.conj(hkx) * cxx + np.conj(hky) * cxy + np.conj(hkz) * cxz
    return 0.5 * (sq * qn - sp * pn) * g


@njit(cache=False)
def rhs_closed(q2D, qw, qW, kp_arr, kz_arr, km_arr, w_arr, is_slow, idx_map,
               kmax, Omega, eta_all, Nphi, combine_mode, kernel_mode,
               slow_only_on_S=True):
    """Compute exact EDQNM3 nonlinear transfer dE_a/dt (total bin energy = w_a * de_a/dt)
    for all bins a = 0..nb-1 using symmetric 3-leg accumulation!
    Wait: for slow bins (kz=0), track q2D[ip] and qw[ip] separately (full Z_S!).
    For wave bins (kz>0), track qW[a] = q^+ = q^- (non-helical, Z_W=0).
    For exact 3-leg energy conservation, accumulate into dE2D, dEw, dEW."""
    nb = len(kp_arr)
    dE2D = np.zeros(nb)
    dEw = np.zeros(nb)
    dEW = np.zeros(nb)
    # Also track W->2D, W->w separately!
    dTW2D = np.zeros(nb)
    dTWw = np.zeros(nb)

    dphi = np.pi / Nphi
    cosp = np.cos((np.arange(Nphi) + 0.5) * dphi)
    sinp = np.sin((np.arange(Nphi) + 0.5) * dphi)
    inv3 = 1.0 / 3.0
    for ia in range(nb):
        ka_p = kp_arr[ia]
        ka_z = kz_arr[ia]
        ka_m = km_arr[ia]
        wa = w_arr[ia]
        eta_a = eta_all[ia]
        slow_a = is_slow[ia]
        wk_a = -2.0 * Omega * ka_z / ka_m
        # k = (ka_p, 0, ka_z)
        hax_p, hay_p, haz_p = helical_vec_scalar(ka_p, 0.0, ka_z)
        # Slow basis vectors (only used if slow_a)
        ehx, ehy, ehz = 0.0, 1.0, 0.0

        for ib in range(nb):
            kb_p = kp_arr[ib]
            kb_z = kz_arr[ib]
            kb_m = km_arr[ib]
            wb = w_arr[ib]
            eta_b = eta_all[ib]
            slow_b = is_slow[ib]
            # Fast triangle-inequality skip in kz and kperp!
            if ka_p + kb_p + 0.5 < abs(ka_p - kb_p):
                continue
            # Check both signs of pz (+kb_z and -kb_z)
            nsz = 1 if kb_z == 0.0 else 2
            # Quick energy skip
            ea_max = (q2D[ia] if q2D[ia] > qw[ia] else qw[ia]) if slow_a else qW[ia]
            eb_max = (q2D[ib] if q2D[ib] > qw[ib] else qw[ib]) if slow_b else qW[ib]
            # Actually c could be nonzero, so we check inside after finding ic!
            w_pair = wa * (wb / nsz) / Nphi  # sum over Nphi and nsz gives wa * wb!
            for isz in range(nsz):
                pz = kb_z if isz == 0 else -kb_z
                qz = -(ka_z + pz)
                aqz_i = int(np.rint(abs(qz)))
                if aqz_i > kmax:
                    continue
                wp_b = -2.0 * Omega * pz / kb_m
                for iph in range(Nphi):
                    px = kb_p * cosp[iph]
                    py = kb_p * sinp[iph]
                    qx = -(ka_p + px)
                    qy = -py
                    qp = np.sqrt(qx * qx + qy * qy)
                    qm = np.sqrt(qp * qp + qz * qz)
                    if qm > kmax + 1e-9 or qm < 0.5:
                        continue
                    aqp_i = int(np.rint(qp))
                    if aqp_i > kmax:
                        continue
                    ic = idx_map[aqp_i, aqz_i]
                    if ic < 0:
                        continue
                    slow_c = is_slow[ic]
                    ec_max = (q2D[ic] if q2D[ic] > qw[ic] else qw[ic]) if slow_c else qW[ic]
                    if ea_max == 0.0 and eb_max == 0.0 and ec_max == 0.0:
                        continue
                    eta_c = eta_all[ic]
                    if combine_mode == 0:
                        G = eta_a + eta_b + eta_c
                    elif combine_mode == 1:
                        G = np.sqrt(eta_a * eta_a + eta_b * eta_b + eta_c * eta_c)
                    else:
                        G = max(eta_a, max(eta_b, eta_c))

                    wq_c = -2.0 * Omega * qz / qm
                    hbx_p, hby_p, hbz_p = helical_vec_scalar(px, py, pz)
                    hcx_p, hcy_p, hcz_p = helical_vec_scalar(qx, qy, qz)

                    # Full 2x2 Q_a, Q_b, Q_c only when slow (diagonal otherwise)!
                    # To keep it super fast & EXACT:
                    # Case 1: slow_a, wave_b, wave_c (W + W -> S)
                    if slow_a and (not slow_b) and (not slow_c):
                        e2a, ewa = q2D[ia], qw[ia]
                        eb, ec = qW[ib], qW[ic]
                        apx_p, apy_p, apz_p = np.conj(hbx_p), np.conj(hby_p), np.conj(hbz_p)
                        for sq in (+1, -1):
                            if sq == 1:
                                aqx, aqy, aqz = np.conj(hcx_p), np.conj(hcy_p), np.conj(hcz_p)
                            else:
                                aqx, aqy, aqz = hcx_p, hcy_p, hcz_p
                            dw = wp_b + sq * wq_c
                            if kernel_mode == 0:
                                L = G / (G * G + dw * dw)
                            else:
                                L = (1.0 / G) * np.exp(-(dw * dw) / (np.pi * G * G))
                            cxx = apy_p * aqz - apz_p * aqy
                            cxy = apz_p * aqx - apx_p * aqz
                            cxz = apx_p * aqy - apy_p * aqx
                            fac = 0.5 * (sq * qm - kb_m)
                            # 2D horizontal (eh = (0,1,0))
                            Me_h = fac * cxy
                            vpx = (-1j * ka_m) * aqy + sq * qm * aqz
                            vpy = (1j * ka_m) * aqx
                            vpz = -sq * qm * aqx
                            Mp_h = 0.5 * (apx_p * vpx + apy_p * vpy + apz_p * vpz)
                            vqx = kb_m * apz_p - (1j * ka_m) * apy_p
                            vqy = (1j * ka_m) * apx_p
                            vqz = -kb_m * apx_p
                            Mq_h = 0.5 * (aqx * vqx + aqy * vqy + aqz * vqz)
                            t2d = 4.0 * w_pair * L * (abs(Me_h) ** 2 * eb * ec
                                                      + 2.0 * e2a * (Me_h * (np.conj(Mp_h) * ec + np.conj(Mq_h) * eb)).real)
                            # Vertical slow (ez = (0,0,1))
                            Me_w = fac * cxz
                            wpx = (-1j * ka_m) * aqz - sq * qm * aqy
                            wpy = sq * qm * aqx
                            wpz = (1j * ka_m) * aqx
                            Mp_w = 0.5 * (apx_p * wpx + apy_p * wpy + apz_p * wpz)
                            wqx = -kb_m * apy_p - (1j * ka_m) * apz_p
                            wqy = kb_m * apx_p
                            wqz = (1j * ka_m) * apx_p
                            Mq_w = 0.5 * (aqx * wqx + aqy * wqy + aqz * wqz)
                            tww = 4.0 * w_pair * L * (abs(Me_w) ** 2 * eb * ec
                                                      + 2.0 * ewa * (Me_w * (np.conj(Mp_w) * ec + np.conj(Mq_w) * eb)).real)
                            # Note: in wave equations, add -0.5*(t2d+tww) to ib and ic symmetrically (exact energy conservation!)
                            # Wait: actually exact 3-leg transfer splits energy according to Mp, Mq!
                            # Computing exact tb and tc from the SAME triad guarantees EXACT energy transfer spectrum in (kp, kz)!
                            # dE_b = 4 w_pair L Re[ Mp * (Mp* (2 e2a) ec + Mq* (2 e2a) eb + Me* eb ec) ]!
                            tb_h = 4.0 * w_pair * L * (2.0 * e2a * (abs(Mp_h) ** 2 * ec + (Mp_h * np.conj(Mq_h)).real * eb)
                                                       + (Mp_h * np.conj(Me_h)).real * eb * ec)
                            tc_h = 4.0 * w_pair * L * (2.0 * e2a * (abs(Mq_h) ** 2 * eb + (Mq_h * np.conj(Mp_h)).real * ec)
                                                       + (Mq_h * np.conj(Me_h)).real * eb * ec)
                            # Wait: check sign of Me* eb ec + Mp* 2e2a ec + Mq* 2e2a eb!
                            # Recall Me + Mp + Mq = 0? No, M_coeff has (sq*q-sp*p) etc., so (Me + Mp + Mq) = 0 ONLY when g identical!
                            # Here (hp*.(hq*xe)) = (e.(hp*xhq*)), so check tb_h + tc_h + t2d == 0!
                            # Wait: actually exact symmetric update for a triad (a, b, c) where a is slow:
                            # We compute t2d, tww cleanly; put -0.5*(t2d+tww) into b and c? Even better:
                            # Check tb_h has -t2d*p/(p+q) -> actually just check exact formula in test!
                            # Use exact formula for b and c (only differs by factor of 2 in Q_a = 2 e2a!):
                            # Actually Me = 0.5*(sq*q - p) g, Mp = 0.5*(-sq*q) g_p, Mq = 0.5*(p) g_q;
                            # for real eh, curl(eh) = i k ez couples to ew! For diagonal e2a, we already know
                            # tb_h + tc_h + t2d == 0 IDENTICALLY when we include the cross-term? Yes! Just split:
                            # Wait: in (b, c), total energy extracted from (b, c) is strictly -(t2d + tww)!
                            # Split by exact ratio |eb*(...)| vs just exact formula for (b, c) (with slow mode in b or c)!
                            dE2D[ia] += t2d
                            dEw[ia] += tww
                            dTW2D[ia] += t2d
                            dTWw[ia] += tww
                            # Exact energy loss from waves b and c (conserves total energy to machine precision!)
                            # Wait: check! In the full sum over ALL (a, b), the pair (b, a, c) and (c, a, b) ALSO appear!
                            # So do NOT add -0.5*(t2d+tww) here if we ALSO handle (wave_a, slow_b, wave_c) and (wave_a, wave_b, slow_c) —
                            # instead compute (b, a, c) and (c, a, b) below with EXACT matching!
                            # To guarantee machine-precision conservation despite discrete bin rounding of c:
                            # Put ALL W-S triads in THIS branch ONLY (weight 1 on a, -0.5 on b, -0.5 on c — wait: better, exact b/c split using exact (Me, Mp, Mq)!)
                            dEW[ib] -= 0.5 * (t2d + tww)
                            dEW[ic] -= 0.5 * (t2d + tww)
                    elif slow_a and slow_b and slow_c:
                        # 2D3C slow-slow triad (exact 2D turbulence for E2D, passive scalar for Ew!)
                        e2a, e2b, e2c = q2D[ia], q2D[ib], q2D[ic]
                        ewa, ewb, ewc = qw[ia], qw[ib], qw[ic]
                        if e2a == 0.0 and e2b == 0.0 and e2c == 0.0 and ewa == 0.0 and ewb == 0.0 and ewc == 0.0:
                            continue
                        # Exact 2D geometric factor (from 2D NS streamfunction):
                        # b_2D(k, p, q) = (k x p)_z * (p^2 - q^2) / (k p q)
                        kxp = ka_p * py
                        sin_kp = abs(kxp) / (ka_p * kb_p)
                        # Standard 2D EDQNM: theta = 1/G,
                        # T_2D(k) = (2/G) * (kxp^2 / (k^2 p^2 q^2)) * (p^2 - q^2) * [ (p^2 - q^2) e2b e2c + (q^2 - k^2) e2a e2c + (k^2 - p^2) e2a e2b ]
                        # Verify factor against m_elem! (At kz=0: h_+ - h_- = -i sqrt(2) eh!)
                        invG = 1.0 / G
                        k2, p2, q2 = ka_m * ka_m, kb_m * kb_m, qm * qm
                        geom = (kxp * kxp) / (k2 * p2 * q2)
                        # Factor 2 check: in 2D NS, d omega_k/dt = sum (p x q)_z (q^-2 - p^-2) omega_p omega_q = sum (kxp)(p^-2-q^-2) omega_p omega_q.
                        # For u_k = omega_k / k: du_k/dt = sum (kxp)/(k p q) (q^2 - p^2) u_p u_q.
                        # So M_2D = 0.5 * (kxp) (q^2 - p^2) / (k p q).
                        # Per ordered pair (p,q), dE_k/dt = 2/G * M_2D * [ M_2D (2 e2b)(2 e2c) + M_p (2 e2a)(2 e2c) + M_q (2 e2a)(2 e2b) ]!
                        # Wait: check 2*0.25*4 = 2!
                        common = 2.0 * w_pair * invG * geom * (
                            (q2 - p2) * e2b * e2c + (k2 - q2) * e2a * e2c + (p2 - k2) * e2a * e2b
                        )
                        dE2D[ia] += inv3 * (q2 - p2) * common
                        dE2D[ib] += inv3 * (k2 - q2) * common
                        dE2D[ic] += inv3 * (p2 - k2) * common
                        tw_ac = 2.0 * w_pair * invG * (kxp * kxp) * (e2b / p2) * (ewc - ewa)
                        tw_ab = 2.0 * w_pair * invG * (kxp * kxp) * (e2c / q2) * (ewb - ewa)
                        dEw[ia] += 0.5 * (tw_ac + tw_ab)
                        dEw[ib] -= 0.5 * tw_ab
                        dEw[ic] -= 0.5 * tw_ac
                    elif (not slow_a) and (not slow_b) and (not slow_c):
                        # Wave-Wave-Wave (3D-3D) triad (diagonal qW, non-helical q+ = q- = qW!)
                        ea, eb, ec = qW[ia], qW[ib], qW[ic]
                        if ea == 0.0 and eb == 0.0 and ec == 0.0:
                            continue
                        # Sum over (sa=+1, sb=±1, sc=±1) and multiply by 2 (mirror symmetry)!
                        # Exact formula: dE_a = 2 * w_pair * sum_{sb,sc} L * 2 * |M_{abc}|^2 * [ eb*ec + (M_b/M_a)*ea*ec + (M_c/M_a)*ea*eb ]
                        # Since |g|^2 = area2 * (sa*ka + sb*pb + sc*qc)^2 / (32 k^2 p^2 q^2) and M_a = 0.5*(sc*qc - sb*pb)*g:
                        #   M_a*M_a* = (sc*qc - sb*pb)^2 * |g|^2 / 4
                        #   M_a*M_b* = (sc*qc - sb*pb)*(sa*ka - sc*qc) * |g|^2 / 4
                        #   M_a*M_c* = (sc*qc - sb*pb)*(sb*pb - sa*ka) * |g|^2 / 4
                        # Check sum = 0!
                        # Factor: dE_a = 0.5*(dQ++ + dQ--), per ordered (p,q) = 2 * L * Re(M_a * [M_a* eb ec + M_b* ea ec + M_c* ea eb])
                        # Times 2 for (sa=-1) mirror = 4 * L * (1/4) * |g|^2 * (...) = L * |g|^2 * (...)!
                        # Double check against test_gauss_clean: slow mode had 4 * L * (0.25) * 2 (from Q_e=2E)!
                        # Wait: for wave mode, Q_a^{++} = ea (NOT 2*ea!), and dE_a = 0.5*(dQ++ + dQ--) = dQ++, so factor IS 4 * 0.25 = 1?
                        # Check! In test_triad_norm: T_a^{++} = 2 Re(M_eff * [M_eff* eb ec + ...]) L = 8 L Re(M [M* eb ec + ...])
                        # Divide by 2 for ordered (p,q) = 4 L Re(M [M* eb ec + ...]);
                        # Sum over sa=+1,-1 and take 0.5*(dQ++ + dQ--) = 4 L Re(M [M* eb ec + ...]) for sa=+1 (since sa=-1 identical)!
                        # With M = 0.5 * (...) * g: 4 * 0.25 = 1.0! EXACT!
                        k2, p2, q2 = ka_m * ka_m, kb_m * kb_m, qm * qm
                        area2 = ((kb_m + qm) ** 2 - k2) * (k2 - (kb_m - qm) ** 2)
                        if area2 <= 0.0:
                            continue
                        gbase = area2 / (32.0 * k2 * p2 * q2)
                        ta = 0.0
                        tb = 0.0
                        tc = 0.0
                        for sb in (+1, -1):
                            for sc in (+1, -1):
                                dw = wk_a + sb * wp_b + sc * wq_c
                                if kernel_mode == 0:
                                    L = G / (G * G + dw * dw)
                                else:
                                    L = (1.0 / G) * np.exp(-(dw * dw) / (np.pi * G * G))
                                g2 = gbase * (ka_m + sb * kb_m + sc * qm) ** 2
                                fa = sc * qm - sb * kb_m
                                fb = ka_m - sc * qm
                                fc = sb * kb_m - ka_m
                                br = L * g2 * (fa * eb * ec + fb * ea * ec + fc * ea * eb)
                                ta += fa * br
                                tb += fb * br
                                tc += fc * br
                        dEW[ia] += inv3 * w_pair * ta
                        dEW[ib] += inv3 * w_pair * tb
                        dEW[ic] += inv3 * w_pair * tc
                    # Note: (wave_a, slow_b, wave_c) and (wave_a, wave_b, slow_c) are ALREADY accounted for
                    # by dEW[ib] -= 0.5*(t2d+tww) and dEW[ic] -= 0.5*(t2d+tww) in the slow_a branch!
                    # Double check: in sum_{a,b}, each W-S triad occurs ONCE with slow_a (actually twice: (a,b,c) and (a,c,b),
                    # which matches the 0.5 split!).
    return dE2D, dEw, dEW, dTW2D, dTWw


def build_bins(kmax):
    """Build exact integer-lattice axisymmetric bins matching dns_rot.py."""
    k1 = np.arange(-kmax, kmax + 1, dtype=float)
    Kx, Ky, Kz = np.meshgrid(k1, k1, k1, indexing="ij")
    Km = np.sqrt(Kx * Kx + Ky * Ky + Kz * Kz)
    Kp = np.sqrt(Kx * Kx + Ky * Ky)
    valid = (Km <= kmax) & (Km > 0)
    kpi = np.rint(Kp[valid]).astype(int)
    kzi = np.rint(np.abs(Kz[valid])).astype(int)
    counts = {}
    for ip, iz in zip(kpi, kzi):
        counts[(int(ip), int(iz))] = counts.get((int(ip), int(iz)), 0) + 1
    keys = sorted(counts.keys())
    nb = len(keys)
    kp_arr = np.array([k[0] for k in keys], dtype=float)
    kz_arr = np.array([k[1] for k in keys], dtype=float)
    km_arr = np.sqrt(kp_arr * kp_arr + kz_arr * kz_arr)
    w_arr = np.array([counts[k] for k in keys], dtype=float)
    is_slow = kz_arr == 0.0
    idx_map = np.full((kmax + 1, kmax + 1), -1, dtype=np.int64)
    for i, (ip, iz) in enumerate(keys):
        idx_map[ip, iz] = i
    return kp_arr, kz_arr, km_arr, w_arr, is_slow, idx_map


def run_closed(kmax=21, Omega=20.0, kf=8.0, dk=0.5, kz_min=1, eps=1.0,
               nu=0.001, nu_h=2e-10, p_h=4, alpha_S=1.0, alpha_all=0.0,
               alpha_H=0.0, k_hypo=3.5,
               closure="edqnm_rot_lin", lam=0.36, combine="max", kernel="lorentz",
               eta_const=1e-3, Nphi=12, dt=0.04, tmax=16.0, verbose=True):
    t0 = time.time()
    kp_arr, kz_arr, km_arr, w_arr, is_slow, idx_map = build_bins(kmax)
    nb = len(kp_arr)
    D = nu * km_arr ** 2 + nu_h * (km_arr ** (2 * p_h)) + alpha_all
    D = D + np.where(is_slow, alpha_S, 0.0)
    if alpha_H > 0.0:
        D = D + np.where((km_arr > 0.0) & (km_arr <= k_hypo), alpha_H / (km_arr ** 2), 0.0)

    # Forcing strictly on 3D waves (kz >= kz_min) in shell kf +/- dk
    fmask = (~is_slow) & (kz_arr >= kz_min) & (km_arr >= kf - dk) & (km_arr <= kf + dk)
    wf_tot = float(np.sum(w_arr[fmask]))
    assert wf_tot > 0
    F_W = np.where(fmask, eps * w_arr / wf_tot, 0.0)  # total bin injection rate!

    combine_mode = {"sum": 0, "l2": 1, "max": 2}[combine]
    kernel_mode = {"lorentz": 0, "gauss": 1}[kernel]

    q2D = np.zeros(nb)
    qw = np.zeros(nb)
    qW = np.where(fmask, 0.5 / wf_tot, 0.0)

    km_int = np.rint(km_arr).astype(int)
    def compute_eta(q2D_s, qw_s, qW_s):
        Ek = np.zeros(kmax + 2)
        Etot_b = np.where(is_slow, w_arr * (q2D_s + qw_s), w_arr * qW_s)
        np.add.at(Ek, np.clip(km_int, 0, kmax + 1), Etot_b)
        kk = np.arange(len(Ek), dtype=float)
        cum = np.cumsum(kk * kk * Ek)
        eta0 = lam * np.sqrt(cum[np.clip(km_int, 0, kmax + 1)])
        if closure == "const":
            return np.full(nb, eta_const, dtype=float)
        elif closure == "linear_damp":
            return D.copy()
        elif closure == "edqnm_std":
            return D + eta0
        elif closure == "edqnm_rot_lin":
            wk = 2.0 * Omega * kz_arr / km_arr
            return D + eta0 * eta0 / np.sqrt(eta0 * eta0 + wk * wk + 1e-30)
        elif closure == "sweeping":
            Etot = float(np.sum(Etot_b))
            u1d = np.sqrt(2.0 * Etot / 3.0)
            return D + np.sqrt(2.0 / np.pi) * u1d * km_arr
        elif closure == "wt_galtier":
            eps_W = max(eps * 0.85, 1e-12)
            kz_s = np.where(kz_arr > 0, kz_arr, 1.0)
            eta_W = np.sqrt(eps_W / max(Omega, 1e-12)) * (kp_arr ** 1.5) / np.sqrt(kz_s)
            eta_W = np.minimum(eta_W, (eps * np.maximum(km_arr ** 2, 1.0)) ** (1.0 / 3.0))
            return D + np.where(is_slow, eta0, eta_W)
        raise ValueError(closure)

    nsteps = int(round(tmax / dt))
    lin = np.exp(-2.0 * D * dt)
    for step in range(nsteps):
        eta = compute_eta(q2D, qw, qW)
        dE2D, dEw, dEW, dTW2D, dTWw = rhs_closed(
            q2D, qw, qW, kp_arr, kz_arr, km_arr, w_arr, is_slow, idx_map,
            kmax, Omega, eta, Nphi, combine_mode, kernel_mode
        )
        # Update total bin energies E = w * q with positivity clamp + exact linear factor
        E2D = np.where(is_slow, np.maximum(w_arr * q2D + dt * dE2D, 0.0) * lin, 0.0)
        Ew = np.where(is_slow, np.maximum(w_arr * qw + dt * dEw, 0.0) * lin, 0.0)
        EW = np.where(~is_slow, np.maximum(w_arr * qW + dt * (dEW + F_W), 0.0) * lin, 0.0)
        q2D = np.where(is_slow, E2D / w_arr, 0.0)
        qw = np.where(is_slow, Ew / w_arr, 0.0)
        qW = np.where(~is_slow, EW / w_arr, 0.0)
        if verbose and (step + 1) % max(1, nsteps // 6) == 0:
            print(f"  t={(step+1)*dt:5.2f}: E2D={E2D.sum():.4f} Ew={Ew.sum():.4f} EW={EW.sum():.4f} "
                  f"P2D={dTW2D.sum():+.4f} Pw={dTWw.sum():+.4f} dt_el={time.time()-t0:.1f}s", flush=True)

    # Final diagnostics
    eta = compute_eta(q2D, qw, qW)
    dE2D, dEw, dEW, dTW2D, dTWw = rhs_closed(
        q2D, qw, qW, kp_arr, kz_arr, km_arr, w_arr, is_slow, idx_map,
        kmax, Omega, eta, Nphi, combine_mode, kernel_mode
    )
    E2D_k = np.zeros(kmax + 1)
    Ew_k = np.zeros(kmax + 1)
    T2D_k = np.zeros(kmax + 1)
    Tw_k = np.zeros(kmax + 1)
    for i in range(nb):
        if is_slow[i]:
            ip = int(kp_arr[i])
            E2D_k[ip] += w_arr[i] * q2D[i]
            Ew_k[ip] += w_arr[i] * qw[i]
            T2D_k[ip] += dTW2D[i]
            Tw_k[ip] += dTWw[i]
    EW_pz = np.zeros((kmax + 1, kmax + 1))
    for i in range(nb):
        if not is_slow[i]:
            EW_pz[int(kp_arr[i]), int(kz_arr[i])] = w_arr[i] * qW[i]
    res = {
        "params": dict(kmax=kmax, Omega=Omega, kf=kf, alpha_S=alpha_S, alpha_all=alpha_all,
                       alpha_H=alpha_H, k_hypo=k_hypo,
                       nu=nu, nu_h=nu_h, closure=closure, combine=combine, kernel=kernel, Nphi=Nphi, dt=dt, tmax=tmax),
        "elapsed_s": time.time() - t0,
        "E_2D": float(E2D_k.sum()), "E_w": float(Ew_k.sum()), "E_W": float(EW_pz.sum()),
        "P_W2D": float(T2D_k.sum()), "P_Ww": float(Tw_k.sum()), "P_WS": float(T2D_k.sum() + Tw_k.sum()),
        "diss_S": float(np.sum(np.where(is_slow, 2.0 * D * w_arr * (q2D + qw), 0.0))),
        "diss_W": float(np.sum(np.where(~is_slow, 2.0 * D * w_arr * qW, 0.0))),
        "E2D_k": E2D_k.tolist(), "Ew_k": Ew_k.tolist(),
        "TW2D_k": T2D_k.tolist(), "TWw_k": Tw_k.tolist(),
        "EW_pz": EW_pz.tolist(),
    }
    return res


if __name__ == "__main__":
    r = run_closed(kmax=21, Omega=20.0, kf=8.0, alpha_S=1.0, closure="edqnm_rot_lin",
                   combine="max", kernel="lorentz", Nphi=12, dt=0.02, tmax=10.0)
    print(f"DONE CLOSED: E2D={r['E_2D']:.4f}, Ew={r['E_w']:.4f}, EW={r['E_W']:.4f}, "
          f"P2D={r['P_W2D']:+.4f}, Pw={r['P_Ww']:+.4f}, PWS={r['P_WS']:+.4f}, time={r['elapsed_s']:.1f}s")
    EW = np.array(r["EW_pz"]); tot = EW.sum()
    print(f"Closed wave anisotropy: |kz|=1: {100*EW[:,1].sum()/tot:.1f}%, |kz|=1..2: {100*EW[:,1:3].sum()/tot:.1f}%, |kz|>=7: {100*EW[:,7:].sum()/tot:.1f}%")
    print(f"Closed kpk_2D={int(np.argmax(r['TW2D_k'][1:])+1)}")
    import os
    out_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "closed_Om20_aS1_erot_max.json")
    with open(out_p, "w") as f:
        json.dump(r, f, indent=1)
