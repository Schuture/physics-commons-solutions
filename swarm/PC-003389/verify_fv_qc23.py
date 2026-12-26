#!/usr/bin/env python3
"""Finite-volume checks for PC-003389. These are trial spectra.

[1] A moving two-body sum-minus-integral at five regulator values.
[2] A spin-basis convergence test for a moving Npi level.
[3] A maximal-isospin finite-volume example with HRS-like pair parameters.
[4] A reduced coupled determinant with both channels open, checked against
    the determinant with the three-particle pole factored back in.
[5] The vanishing of the three-sector cutoffs below E_min.
[6] An independent subthreshold check of the PV and angular conventions.
[7] Spinful S/A reprojection with the G and F prescriptions of Sec. 5.
"""
import json
import os
from functools import lru_cache
from math import gamma

import numpy as np
from scipy.integrate import quad
from scipy.linalg import block_diag
from scipy.optimize import brentq
from scipy.special import sph_harm_y, erf, erfi

if __package__:
    from .verify_cutoffs_and_unitarity import J_smooth, sigma_pi_min_mod, spectator_maps, switches
else:
    from verify_cutoffs_and_unitarity import J_smooth, sigma_pi_min_mod, spectator_maps, switches

OUT = {}


@lru_cache(maxsize=8)
def legendre_rule(n):
    return np.polynomial.legendre.leggauss(n)


def q_squared(s, m1, m2):
    return ((s-(m1+m2)**2)*(s-(m1-m2)**2))/(4*s)


def radial_pv(s, m1, m2, l, alpha, nodes=96):
    """Diagonal of the covariant CM integral for the modified PV convention.

    With t=q*^2 and x=k^2, use 1+omega_q/omega_k =
    2-(x-t)/(omega_k*(omega_k+omega_q)). Divide x^(l+1) by x-t
    in the pole term. Only the smooth remainder needs numerical integration.
    The real PV above threshold is analytically continued to t<0.
    """
    e = np.sqrt(s)
    t = q_squared(s, m1, m2)
    if abs(t) < 1.e-14:
        raise ValueError("take the threshold limit away from a free pole")
    om_q = (s + m1*m1 - m2*m2)/(2*e)
    assert om_q > 0
    if t > 0:
        J = -np.pi*erfi(np.sqrt(alpha*t))/(2*np.sqrt(t))
    else:
        J = -np.pi*erf(np.sqrt(-alpha*t))/(2*np.sqrt(-t))
    # Integral of k^(2j) exp[-alpha (k^2-t)], k>=0.
    moments = sum(gamma(j+0.5)/(2*alpha**(j+0.5)*t**j) for j in range(l+1))
    pole = np.exp(alpha*t)*moments + t*J
    u, w = legendre_rule(nodes)
    kmax = np.sqrt(max(0., t)+60/alpha)
    k = (u+1)*kmax/2
    omega = np.sqrt(m1**2+k**2)
    smooth = (k*k)*(k*k/t)**l*np.exp(-alpha*(k*k-t))/(omega*(omega+om_q))
    return (np.dot(w, smooth)*kmax/2 - 2*pole)/(8*np.pi**2*e)


def momentum_cube(E, P, L, mass, t, alpha, tail):
    """A cube enclosing the CM sphere after the inverse boost to the lab."""
    radius = np.sqrt(max(0., t)+tail/alpha)
    # The maximum lab momentum is attained for a parallel boost.
    bound = (E*radius+np.linalg.norm(P)*np.hypot(radius,mass))/np.sqrt(E**2-P@P)
    return int(np.ceil(bound*L/(2*np.pi)))


def zeta_F2(E_tot, P_vec, L, m1, m2, lms, alpha=3.0, tail=40.):
    """Finite-volume two-particle cut in the Y* (row), Y (column) convention.

    Use the on-pole-equivalent covariant denominator and Gaussian regulator
    in both sum and subtraction. Smooth off-pole changes are omitted in the
    sum-integral difference, as discussed in Sec. 9.3. No -i q term at finite L.
    """
    P_vec = np.asarray(P_vec, dtype=float)
    s = E_tot**2 - P_vec@P_vec
    t = q_squared(s, m1, m2)
    q = np.sqrt(complex(t))
    gam = E_tot/np.sqrt(s)
    n_max = momentum_cube(E_tot, P_vec, L, m1, t, alpha, tail)
    ns = np.arange(-n_max, n_max+1)
    k = np.stack(np.meshgrid(ns, ns, ns, indexing="ij"), axis=-1).reshape(-1, 3)*(2*np.pi/L)
    wa = np.sqrt(np.sum(k*k, axis=1)+m1*m1)
    beta = -P_vec/E_tot
    # Boost the on-shell primary into the pair CM.
    boosted = k+(gam**2/(gam+1)*(k@beta) + gam*wa)[:, None]*beta
    r2 = np.sum(boosted**2, axis=1)
    exp_arg = -alpha*(r2-t)
    good = exp_arg > -tail
    r, a, k, wa = np.sqrt(r2[good]), boosted[good], k[good], wa[good]
    b = P_vec-k
    den = 2*wa*((E_tot-wa)**2-np.sum(b*b, axis=1)-m2*m2)
    if np.min(abs(den)) < 1e-14 or abs(t) < 1.e-14:
        raise ValueError("requested evaluation on a free pole or threshold")
    wt = np.exp(exp_arg[good])/(L**3*den)
    theta = np.arccos(np.clip(a[:, 2]/np.maximum(r, 1e-20), -1., 1.))
    phi = np.arctan2(a[:, 1], a[:, 0])
    solid = np.array([np.sqrt(4*np.pi)*(r**l)*sph_harm_y(l, m, theta, phi)
                      for l, m in lms])
    # Only harmonics are conjugated. Continue both q factors on the same sheet.
    qpow = np.array([q**l for l, _ in lms])
    finite = ((solid.conj()*wt[None, :])@solid.T)/np.outer(qpow, qpow)
    sub = {l: radial_pv(s, m1, m2, l, alpha) for l in set(l for l, _ in lms)}
    return finite-np.diag([sub[l] for l, _ in lms])


def test_closed_pair():
    """Check the shift of the integral against direct integration at imaginary q."""
    m1, m2 = 1.1, 0.3
    s = 1.32**2
    kappa = np.sqrt(-q_squared(s, m1, m2))
    shift = kappa/(8*np.pi*np.sqrt(s))
    err = 0.
    for l in range(3):
        for alpha in [1.5, 4.]:
            def direct(k):
                omega = np.sqrt(m1**2+k*k)
                den = 2*omega*(s+m1*m1-m2*m2-2*np.sqrt(s)*omega)
                return k*k*(-k*k/(kappa*kappa))**l*np.exp(-alpha*(k*k+kappa*kappa))/(2*np.pi**2*den)
            ordinary = quad(direct, 0., np.inf, epsabs=1e-13, epsrel=1e-13)[0]
            err = max(err, abs(ordinary-radial_pv(s, m1, m2, l, alpha)-shift))
    L = 6/m2
    P = np.array([0., 0., 2*np.pi/L])
    F = zeta_F2(np.sqrt(s+P@P), P, L, m1, m2, [(0,0), (1,-1), (1,0), (1,1)])
    par = np.diag([1, -1, -1, -1])
    pseudo = np.max(np.abs(F.conj().T - par@F@par))
    assert err < 1e-12 and pseudo < 1e-12
    assert abs(F[0, 2].imag) > 1.e-8
    OUT["test6_closed_pair"] = dict(shift=float(shift), err_integral=float(err),
                                     err_pseudo=float(pseudo), Im_F00_10=float(F[0,2].imag))
    print(f"[6] Closed-pair PV shift {shift:.6e}, residual {err:.2e}, parity {pseudo:.2e}")


def test_F2_convergence():
    print("=== [1] Convergence of F_2^{(Npi)} with UV cutoff alpha and shell n_max ===")
    M_N, M_pi = 1.1, 0.3
    L = 6.0 / M_pi
    E = 1.55
    P = np.array([0.0, 0.0, 2.0 * np.pi / L])
    lms = [(0, 0), (1, -1), (1, 0), (1, 1)]
    rows = []
    # Check the regulator, omitted tail and radial quadrature separately.
    for alpha in [12.0, 6.0, 3.0, 1.5, 0.8]:
        s = E**2 - np.dot(P, P)
        q2 = ((s - (M_N+M_pi)**2)*(s - (M_N-M_pi)**2)) / (4*s)
        n_max = momentum_cube(E,P,L,M_N,q2,alpha,40.)
        F2 = zeta_F2(E, P, L, M_N, M_pi, lms, alpha=alpha)
        larger = zeta_F2(E, P, L, M_N, M_pi, lms, alpha=alpha, tail=52.)
        tail_change = float(np.max(abs(larger-F2)))
        radial_change = max(float(abs(radial_pv(s,M_N,M_pi,l,alpha,96) -
                                      radial_pv(s,M_N,M_pi,l,alpha,160))) for l in (0,1))
        assert max(tail_change, radial_change) < 1e-11
        # Check Hermiticity
        assert np.max(np.abs(F2 - F2.conj().T)) < 1e-13
        rows.append({"alpha_GeV_m2": alpha, "n_max": n_max,
                     "F_00": float(np.real(F2[0, 0])),
                     "F_10": float(np.real(F2[2, 2])),
                     "F_11": float(np.real(F2[3, 3])),
                     "F_00_10": float(np.real(F2[0, 2])),
                     "tail_change": tail_change, "radial_change": radial_change})
        print(f"  alpha={alpha:5.2f}, n_max={n_max:2d}: F_00={rows[-1]['F_00']:+.10f}, "
              f"F_10={rows[-1]['F_10']:+.10f}, F_11={rows[-1]['F_11']:+.10f}, F_00_10={rows[-1]['F_00_10']:+.10f}")
    ref = rows[-1]
    for r in rows:
        r["max_diff_vs_last"] = float(max(abs(r[k] - ref[k]) for k in ("F_00", "F_10", "F_11", "F_00_10")))
    print(f"  diff(alpha=1.5 vs 0.8) = {rows[-2]['max_diff_vs_last']:.3e}")
    assert rows[-2]["max_diff_vs_last"] < 1e-8
    OUT["test1_F2_convergence"] = rows


@lru_cache(maxsize=8)
def angular_rule(lmax):
    x, w = legendre_rule(24)
    phi = np.arange(24)*2*np.pi/24
    x, phi = np.repeat(x, 24), np.tile(phi, 24)
    t, sin = np.arccos(x), np.sqrt(1-x*x)
    unit = np.array([sin*np.cos(phi), sin*np.sin(phi), x]).T
    Y = np.array([sph_harm_y(l, m, t, phi)
                  for l in range(lmax+1) for m in range(-l, l+1)])
    return unit, Y, np.repeat(w, 24)*2*np.pi/24


def build_D_arbitrary(beta_pair, qstar, M_N, l_max):
    """Angular projection of the inverse spin rotation, analytic in qstar."""
    beta_pair = np.asarray(beta_pair)
    if np.linalg.norm(beta_pair) < 1e-15 or abs(qstar) == 0:
        return np.eye(2*(l_max+1)**2, dtype=complex)
    unit, harmonics, weights = angular_rule(l_max)
    gb = 1/np.sqrt(1-beta_pair@beta_pair)
    a = qstar*unit
    ga = np.sqrt(1+(qstar/M_N)**2)
    glab = gb*(ga - (a@beta_pair)/M_N)
    den = np.sqrt(2*(1+gb)*(1+ga)*(1+glab))
    ch = (1+gb+ga+glab)/den
    vx, vy, vz = (gb*np.cross(beta_pair, a)/(M_N*den[:, None])).T
    assert np.max(np.abs(ch**2+vx**2+vy**2+vz**2-1)) < 1e-12
    def project(f):
        return (harmonics.conj()*(weights*f)[None, :]) @ harmonics.T
    sx = np.array([[0, 1], [1, 0]])
    sy = np.array([[0, -1j], [1j, 0]])
    sz = np.diag([1, -1])
    return (np.kron(project(ch), np.eye(2))
            -1j*sum(np.kron(project(v), sigma) for v, sigma in zip([vx, vy, vz], [sx, sy, sz])))


def test_moving_frame_Npi_QC2():
    print("\n=== [2] Moving-frame P=(0,0,1)(2pi/L) Npi QC2: lab-frame spin vs CMF spin ===")
    M_N, M_pi = 1.1, 0.3
    L = 6.0 / M_pi
    P = np.array([0.0, 0.0, 2.0 * np.pi / L])
    # P-wave Delta resonance (j=3/2, l*=1) + S-wave (j=1/2, l*=0)
    g_BW = 14.5
    s_Delta = (4.5 * M_pi)**2
    a0_Npi = 0.332 / M_pi

    def K2_star_mat(E_star, l_max):
        s = E_star**2
        q2 = ((s - (M_N + M_pi)**2) * (s - (M_N - M_pi)**2)) / (4.0 * s)
        q = np.sqrt(q2)
        k_s = 8*np.pi*E_star / (-1.0 / a0_Npi)
        k_p32 = 8*np.pi*(q**2)*E_star / ((6*np.pi*E_star/(g_BW**2)) * (s_Delta - s))
        k_p12 = 8*np.pi*(q**2)*E_star / (-5.0 * M_pi**3)  # weak j=1/2 p-wave background
        lms = [(l, m) for l in range(l_max + 1) for m in range(-l, l + 1)]
        dim = 2 * len(lms)
        K = np.zeros((dim, dim), dtype=complex)
        # (0,0) -> indexes 0,1
        K[0, 0] = K[1, 1] = k_s
        # (1,-1)=2,3; (1,0)=4,5; (1,1)=6,7
        v1 = np.zeros(8); v1[4] = np.sqrt(1/3); v1[7] = -np.sqrt(2/3)
        v2 = np.zeros(8); v2[2] = np.sqrt(2/3); v2[5] = -np.sqrt(1/3)
        P12_1 = np.outer(v1, v1) + np.outer(v2, v2)
        P32_1 = np.eye(8); P32_1[:2, :2] = 0.0; P32_1 -= P12_1
        K[:8, :8] += k_p12 * P12_1 + k_p32 * P32_1
        return K, q

    def scan_root(fn, lo, hi, n=40):
        Es = np.linspace(lo, hi, n)
        vals = [fn(e) for e in Es]
        roots = []
        for i in range(len(Es) - 1):
            if vals[i] * vals[i+1] < 0 and abs(vals[i]) < 1e4 and abs(vals[i+1]) < 1e4:
                # Reject poles of F_2 (where |fn(mid)| jumps larger than endpoints!)
                em = 0.5 * (Es[i] + Es[i+1])
                fm = fn(em)
                if abs(fm) < max(abs(vals[i]), abs(vals[i+1])):
                    roots.append(brentq(fn, Es[i], Es[i+1], xtol=1e-11))
        return roots

    E_thr_lab = np.sqrt((M_N + M_pi)**2 + np.dot(P, P))
    # Find G2 (mu = +3/2 -> pure l=1, m=+1, ms=+1/2) root cleanly:
    def g2_cmf(E_tot):
        E_s = np.sqrt(E_tot**2 - np.dot(P, P))
        F2 = zeta_F2(E_tot, P, L, M_N, M_pi, [(0,0),(1,-1),(1,0),(1,1)], alpha=3.0)
        K, _ = K2_star_mat(E_s, 1)
        return float(np.real(1.0 + F2[3, 3] * K[6, 6]))

    roots_g2 = scan_root(g2_cmf, E_thr_lab + 0.005, E_thr_lab + 0.25, 60)
    E_g2_cmf = roots_g2[0]
    # Now solve det(1 + F_2 * D_2(P) K_2^* Dbar_2(P)) = 0 in the lab-frame spin basis for l_max = 1, 2, 3, 4!
    conv_l = []
    for l_max in [1, 2, 3, 4]:
        lms = [(l, m) for l in range(l_max + 1) for m in range(-l, l + 1)]
        def det_lab(E_tot):
            E_s = np.sqrt(E_tot**2 - np.dot(P, P))
            F2 = zeta_F2(E_tot, P, L, M_N, M_pi, lms, alpha=3.0)
            K_s, q = K2_star_mat(E_s, l_max)
            D = build_D_arbitrary(-P / E_tot, q, M_N, l_max)
            K_lab = D @ K_s @ D.conj().T
            M = np.eye(2*len(lms), dtype=complex) + np.kron(F2, np.eye(2)) @ K_lab
            # Project onto mu = +3/2 subspace (m + ms = +3/2): (1,1,+1/2), (2,1,+1/2), (2,2,-1/2), (3,1,+1/2), ...
            idx_32 = []
            for ii, (l, m) in enumerate(lms):
                if m == 1:
                    idx_32.append(2*ii)      # ms=+1/2
                elif m == 2:
                    idx_32.append(2*ii + 1)  # ms=-1/2
            M_sub = M[np.ix_(idx_32, idx_32)]
            return float(np.real(np.linalg.det(M_sub)))

        E_lab = brentq(det_lab, E_g2_cmf - 0.005, E_g2_cmf + 0.005, xtol=1e-11)
        diff = abs(E_lab - E_g2_cmf)
        conv_l.append({"l_max": l_max, "E_lab_with_lab_spin": float(E_lab), "E_lab_with_CM_spin": float(E_g2_cmf), "abs_diff": float(diff)})
        print(f"  l_max={l_max}: E_lab(Wigner)={E_lab:.10f}, E_ref(CM spin)={E_g2_cmf:.10f}, |diff|={diff:.3e}")

    assert conv_l[-1]["abs_diff"] < 1e-8
    OUT["test2_moving_frame_QC2"] = conv_l


def boost_to_cmf(p4, P4):
    """Boost four-vector p4 to rest frame of timelike P4 (velocity beta = -P/P0)."""
    M = np.sqrt(P4[0]**2 - np.dot(P4[1:], P4[1:]))
    beta = -P4[1:] / P4[0]
    b2 = np.dot(beta, beta)
    if b2 < 1e-30:
        return p4.copy()
    gam = P4[0] / M
    bhat = beta / np.sqrt(b2)
    bp = np.dot(bhat, p4[1:])
    E_new = gam * (p4[0] + np.dot(beta, p4[1:]))
    p_new = p4[1:] + (gam - 1.0) * bp * bhat + gam * beta * p4[0]
    return np.array([E_new, *p_new])


def Y_poly(l, m, vec):
    """Harmonic polynomial Y_{lm}(vec) = sqrt(4pi) |vec|^l Y_{lm}(hat vec)."""
    r2 = float(np.dot(vec, vec))
    if l == 0:
        return 1.0 + 0.0j
    r = np.sqrt(r2)
    if r < 1e-15:
        return 0.0 + 0.0j
    th = np.arccos(np.clip(vec[2] / r, -1.0, 1.0))
    phi = np.arctan2(vec[1], vec[0])
    return np.sqrt(4.0 * np.pi) * (r**l) * sph_harm_y(l, m, th, phi)


def build_G_H_block(E, P_vec, L, ps_N, ps_pi, M_N, M_pi, sig_N_min, sig_pi_min, lms_N, lms_pi, only_np=False):
    """
    Build G^H_{Npi}, G^H_{piN}, G^H_{pipi} with triple cutoff H_X(p) H_Y(r) H_Z(b).
    Note: indices (p, l', m', ms'; r, l, m, ms) with delta_{ms', ms}.
    """
    P4 = np.array([E, *P_vec])
    def H_N(p):
        sig = E**2 - 2*E*np.sqrt(np.dot(p, p) + M_N**2) + M_N**2 - np.dot(P_vec, P_vec) + 2*np.dot(P_vec, p)
        return J_smooth((sig - sig_N_min) / (4*M_pi**2 - sig_N_min))
    def H_pi(p):
        sig = E**2 - 2*E*np.sqrt(np.dot(p, p) + M_pi**2) + M_pi**2 - np.dot(P_vec, P_vec) + 2*np.dot(P_vec, p)
        return J_smooth((sig - sig_pi_min) / ((M_N + M_pi)**2 - sig_pi_min))

    def qstar_of(p, m_spec, m1, m2):
        sig = (E - np.sqrt(np.dot(p, p) + m_spec**2))**2 - np.dot(P_vec - p, P_vec - p)
        lam = (sig - (m1 + m2)**2) * (sig - (m1 - m2)**2)
        return np.sqrt(complex(lam / (4.0 * sig))), sig

    def one_G(ps_L, ps_R, mL, mR, mEx, HL, HR, HEx, lmsL, lmsR, m1L, m2L, m1R, m2R):
        # Each harmonic below uses the opposite spectator. In G_pi_pi
        # this is the secondary particle. The two primary-direction
        # reversals are applied with P_l after this function returns.
        nL = len(ps_L); nR = len(ps_R)
        dL = len(lmsL); dR = len(lmsR)
        mat = np.zeros((nL * dL * 2, nR * dR * 2), dtype=complex)
        for i, p in enumerate(ps_L):
            wp = np.sqrt(np.dot(p, p) + mL**2)
            p4 = np.array([wp, *p])
            hp = HL(p)
            if hp == 0.0:
                continue
            qL, _ = qstar_of(p, mL, m1L, m2L)
            PpairL = P4 - p4
            for j, r in enumerate(ps_R):
                wr = np.sqrt(np.dot(r, r) + mR**2)
                r4 = np.array([wr, *r])
                hr = HR(r)
                if hr == 0.0:
                    continue
                b = P_vec - p - r
                hb = HEx(b)
                if hb == 0.0:
                    continue
                b4 = P4 - p4 - r4
                b2 = b4[0]**2 - np.dot(b4[1:], b4[1:])
                denom = b2 - mEx**2
                qR, _ = qstar_of(r, mR, m1R, m2R)
                PpairR = P4 - r4
                # Boost r4 to L-pair CMF, p4 to R-pair CMF
                r_s = boost_to_cmf(r4, PpairL)[1:]
                p_s = boost_to_cmf(p4, PpairR)[1:]
                val_L = np.array([np.conj(Y_poly(l, m, r_s)) / (qL**l) for l, m in lmsL])
                val_R = np.array([Y_poly(l, m, p_s) / (qR**l) for l, m in lmsR])
                pref = (1.0 / (2*wp*L**3)) * (hp * hr * hb / denom) * (1.0 / (2*wr*L**3))
                blk = np.outer(val_L, val_R) * pref
                mat[i*2*dL:(i+1)*2*dL, j*2*dR:(j+1)*2*dR] = np.kron(blk, np.eye(2))
        return mat

    G_np = one_G(ps_N, ps_pi, M_N, M_pi, M_pi, H_N, H_pi, H_pi, lms_N, lms_pi, M_pi, M_pi, M_N, M_pi)
    if only_np:
        return G_np
    # Build G_pn directly, since a continued q can be imaginary.
    G_pn = one_G(ps_pi, ps_N, M_pi, M_N, M_pi, H_pi, H_N, H_pi, lms_pi, lms_N, M_N, M_pi, M_pi, M_pi)
    G_pp = one_G(ps_pi, ps_pi, M_pi, M_pi, M_N, H_pi, H_pi, H_N, lms_pi, lms_pi, M_N, M_pi, M_N, M_pi)
    # Apply P_l = (-1)^l on both pion-spectator legs of G_pp.
    Pl_one = np.diag([(-1)**l for l, m in lms_pi for _ in range(2)])
    Pl = np.kron(np.eye(len(ps_pi)), Pl_one)
    G_pp = Pl @ G_pp @ Pl
    return G_np, G_pn, G_pp


def mom_shells(E, m_spec, sig_min, L):
    om_max = (E**2 + m_spec**2 - sig_min) / (2.0 * E)
    if om_max <= m_spec:
        return []
    p_max = np.sqrt(om_max**2 - m_spec**2)
    nmax = int(np.floor(p_max * L / (2.0 * np.pi)))
    ps = []
    for nx in range(-nmax, nmax + 1):
        for ny in range(-nmax, nmax + 1):
            for nz in range(-nmax, nmax + 1):
                p = (2.0 * np.pi / L) * np.array([nx, ny, nz], dtype=float)
                if np.dot(p, p) <= p_max**2 + 1e-12:
                    ps.append(p)
    return ps

def test_maximal_isospin():
    """Only a comparison diagnostic. HRS model includes a stable Delta."""
    M_N, M_pi = 1.1, 0.3
    B0, a0_Npi, g_BW = -4.73, 0.332/M_pi, 14.5
    s_Delta = (4.5*M_pi)**2
    sig_pi_min_std = M_N**2+2*M_pi**2
    L5 = 5/M_pi
    def build_F3_system(E, L, alpha=6.):
        sig_N_min, sig_pi_min = 0., sig_pi_min_std
        l_max_np = 1
        P0 = np.zeros(3)
        ps_N = mom_shells(E, M_N, sig_N_min, L)
        ps_pi = mom_shells(E, M_pi, sig_pi_min, L)
        lms_e = [(0, 0)]
        lms_np = [(l, m) for l in range(l_max_np + 1) for m in range(-l, l + 1)]
        nN = len(ps_N); npi = len(ps_pi)

        def build_F_and_K2(spec_type):
            if spec_type == "N_e":
                ps = ps_N; lms = lms_e; ms = M_N; m1 = m2 = M_pi; smin = sig_N_min; sth = 4*M_pi**2
            else:
                ps = ps_pi; lms = lms_np; ms = M_pi; m1 = M_N; m2 = M_pi; smin = sig_pi_min; sth = (M_N+M_pi)**2
            d = 2 * len(lms)
            F = np.zeros((len(ps)*d, len(ps)*d), dtype=complex)
            for i, p in enumerate(ps):
                wp = np.sqrt(np.dot(p, p) + ms**2)
                sig = (E - wp)**2 - np.dot(p, p)
                H = J_smooth((sig - smin) / (sth - smin))
                if H == 0.0:
                    continue
                F2 = zeta_F2(E - wp, -p, L, m1, m2, lms, alpha=alpha)
                F[i*d:(i+1)*d, i*d:(i+1)*d] = (H / (2*wp*L**3)) * np.kron(F2, np.eye(2))
            return F

        def build_K2L_inv(ch_name):
            if ch_name == "pipi2":
                ps = ps_N; lms = lms_e; d = 2
                M = np.zeros((len(ps)*d, len(ps)*d), dtype=complex)
                for i, p in enumerate(ps):
                    wp = np.sqrt(np.dot(p, p) + M_N**2)
                    sig = (E - wp)**2 - np.dot(p, p)
                    H = J_smooth((sig - sig_N_min) / (4*M_pi**2 - sig_N_min))
                    q2 = sig/4.0 - M_pi**2
                    q_abs = np.sqrt(abs(q2))
                    qcot = M_pi * (M_pi * np.sqrt(sig) / (sig - 2*M_pi**2)) * B0
                    # eta = 1/2 absorbed: (1/2 K_{2,L})^{-1} = (1/(2 w_N L^3)) * (1/(8 pi sqrt(sig))) * (qcot + |q|(1-H))
                    inv_k = (1.0 / (2*wp*L**3)) * (qcot + q_abs*(1.0 - H)) / (8*np.pi*np.sqrt(sig))
                    M[i*d:(i+1)*d, i*d:(i+1)*d] = inv_k * np.eye(d)
                return M
            # Npi pair with I=3/2 and Wigner rotations D(p), Dbar(p).
            ps = ps_pi; lms = lms_np; d = 8
            M = np.zeros((len(ps)*d, len(ps)*d), dtype=complex)
            v1 = np.zeros(8); v1[4] = np.sqrt(1/3); v1[7] = -np.sqrt(2/3)
            v2 = np.zeros(8); v2[2] = np.sqrt(2/3); v2[5] = -np.sqrt(1/3)
            P12_0 = np.diag([1, 1, 0, 0, 0, 0, 0, 0]).astype(complex)
            P12_1 = np.outer(v1, v1) + np.outer(v2, v2)
            P32_1 = np.eye(8) - P12_0 - P12_1
            for i, p in enumerate(ps):
                wp = np.sqrt(np.dot(p, p) + M_pi**2)
                sig = (E - wp)**2 - np.dot(p, p)
                H = J_smooth((sig - sig_pi_min) / ((M_N + M_pi)**2 - sig_pi_min))
                q2 = ((sig - (M_N+M_pi)**2)*(sig - (M_N-M_pi)**2)) / (4.0 * sig)
                q_abs = np.sqrt(abs(q2))
                q_c = np.sqrt(complex(q2))
                qcot_s = -1.0 / a0_Npi
                q3cot_p32 = (6*np.pi*np.sqrt(sig)/(g_BW**2)) * (s_Delta - sig)
                q3cot_p12 = -20.0 * M_pi**3  # small P31 background
                ik_s = (1.0/(2*wp*L**3)) * (qcot_s + q_abs*(1.0 - H)) / (8*np.pi*np.sqrt(sig))
                ik_p12 = (1.0/(2*wp*L**3)) * (q3cot_p12 + q_abs*q2*(1.0 - H)) / (8*np.pi*np.sqrt(sig)*(q2 if abs(q2)>1e-12 else 1e-12))
                ik_p32 = (1.0/(2*wp*L**3)) * (q3cot_p32 + q_abs*q2*(1.0 - H)) / (8*np.pi*np.sqrt(sig)*(q2 if abs(q2)>1e-12 else 1e-12))
                inv_star = ik_s * P12_0 + ik_p12 * P12_1 + ik_p32 * P32_1
                Dp = build_D_arbitrary(p / (E-wp), q_c, M_N, 1)
                # Analytic dual below threshold. Invert the projected K,
                # avoiding the assumption that truncated D is unitary.
                dual = Dp.conj().T
                if q2 < 0:
                    parity = np.diag([1., 1.] + [-1.]*6)
                    dual = parity @ dual @ parity
                M[i*d:(i+1)*d, i*d:(i+1)*d] = np.linalg.solve(
                    dual, np.linalg.solve(Dp.T, inv_star.T).T)
            return M
        FN = build_F_and_K2("N_e")
        Fpi = build_F_and_K2("pi")
        F = block_diag(FN, Fpi)
        K2inv = block_diag(build_K2L_inv("pipi2"), build_K2L_inv("Npi32"))
        Gnp, Gpn, Gpp = build_G_H_block(E, P0, L, ps_N, ps_pi, M_N, M_pi,
                                        sig_N_min, sig_pi_min, lms_e, lms_np)
        G = np.block([[np.zeros_like(FN), np.sqrt(2)*Gnp],
                      [np.sqrt(2)*Gpn, Gpp]])
        # Rephase the closed p waves so that the continuation is Hermitian.
        phases = np.ones(len(F), complex)
        for i, p in enumerate(ps_pi):
            s = E*E-2*E*np.sqrt(p@p+M_pi**2)+M_pi**2
            if s < (M_N+M_pi)**2:
                phases[len(FN)+8*i+2:len(FN)+8*(i+1)] = 1j
        center = next(i for i, p in enumerate(ps_N) if p@p == 0)
        J = (F+G+K2inv)*np.outer(phases, phases)
        assert np.max(np.abs(J-J.conj().T)) < 1e-11*np.max(np.abs(J))
        return 1e6*J, 2*center

    def inverse_element(E, alpha):
        # Pole of the projected resolvent overlapping the N(0), pi-pi s-wave
        # state of lab spin +1/2. This avoids minimizing a tiny determinant.
        J, idx = build_F3_system(E, L5, alpha)
        col = np.linalg.solve(J, np.eye(len(J))[:, idx])
        return float((1/col[idx]).real)
    def describe(E, alpha):
        J, idx = build_F3_system(E, L5, alpha)
        eigs, vecs = np.linalg.eigh(J)
        ix = np.argsort(abs(eigs))[:2]
        weights = np.sum(abs(vecs[idx, ix])**2)
        return np.max(abs(eigs[ix]))/np.max(abs(eigs)), weights

    rows = []
    for alpha in (6., 3.):
        e = brentq(inverse_element, 1.722, 1.724, args=(alpha,), xtol=1e-13)
        residual, overlap = describe(e, alpha)
        assert residual < 1e-9 and overlap > 0.1 and e > M_N + 2*M_pi
        rows.append(dict(alpha=alpha, E_GeV=float(e), shift_MeV=float(1e3*(e-M_N-2*M_pi)),
                         relative_eigenvalue=float(residual), overlap=float(overlap)))
    OUT["test3_HRS_like_I52"] = dict(M_pi_L=5., E_Npipi_free_GeV=M_N+2*M_pi,
                                           pole_checks=rows)
    print(f"[3] HRS-like I=5/2, rest-state overlap, pole {rows[0]['E_GeV']:.8f} GeV")


def projected_mixed(k, wk, wN, MN):
    """Independent angular/spin contraction of ubar i gamma_5 u, without flavor.

    At zero spectator momentum the positive-parity pair contribution here
    has l=0. For a pion spectator the nucleon in the pair is moving.
    """
    sx = np.array([[0., 1.], [1., 0.]])
    sy = np.array([[0., -1j], [1j, 0.]])
    sz = np.diag([1., -1.])
    directions, y, dw = angular_rule(1)
    sigma = np.einsum("ia,ajk->ijk", directions, np.array([sx, sy, sz]))
    q = np.sqrt(max(0., wN*wN-MN*MN))
    avg_sigma_q = q*np.einsum("i,ijk->jk", dw/(4*np.pi), sigma)
    spinor = 1j*np.sqrt((wk+MN)*(wN+MN))*(avg_sigma_q/(wN+MN)-k*sigma/(wk+MN))
    angular = np.einsum("li,i,ijk->ljk", y.conj(), dw/np.sqrt(4*np.pi), spinor).reshape(8, 2)
    v = np.zeros((8, 2))
    v[4, 0], v[7, 0] = np.sqrt(1/3), -np.sqrt(2/3)
    v[2, 1], v[5, 1] = np.sqrt(2/3), -np.sqrt(1/3)
    return v.T @ angular


def test_coupled_I12_QC23():
    """Rest-frame positive-parity example above breakup with weak s waves.

    Only spectator momentum zero has support throughout the chosen interval.
    The two spin projections give identical determinants. We solve one of
    them, then check against both using angular integration of the vertex.
    """
    print("\n[4] Reduced I=1/2 coupled determinant, both channels open")
    MN, mp, L = 1.1, 0.3, 5/0.3
    lo, hi = 1.711, 1.729
    assert MN+2*mp < lo < hi < MN+3*mp
    # In the order N-even, pi-(Npi)3/2, pi-(Npi)1/2.
    spec = np.array([MN, mp, mp])
    first = np.array([mp, MN, MN])
    qcot = np.array([-1.15, -0.90, -2.00])
    yS = np.array([1/np.sqrt(2), np.sqrt(2/3), -1/np.sqrt(3)])
    p_step = 2*np.pi/L
    sig_low = np.array([2.5*mp**2, sigma_pi_min_mod(lo, MN, mp)])
    # Lower bound for the first nonzero shell throughout this energy band.
    # The smooth lower boundary increases with E.
    assert sig_low[1] <= sigma_pi_min_mod(hi, MN, mp)
    first_shell = np.sqrt(p_step**2+spec[:2]**2) + np.sqrt(p_step**2+sig_low)
    assert np.min(first_shell) > hi
    origin = np.zeros(3)

    @lru_cache(maxsize=512)
    def matrices(E, alpha):
        sig = (E-spec)**2
        assert np.all(sig > (first+mp)**2)
        # At zero all three spectator factors and H_3 are one.
        fn = zeta_F2(E-MN, origin, L, mp, mp, [(0, 0)], alpha)[0, 0].real
        fp = zeta_F2(E-mp, origin, L, MN, mp, [(0, 0)], alpha)[0, 0].real
        F = np.diag(np.array([fn, fp, fp])/(2*spec*L**3))
        k2inv = np.diag(qcot/(8*np.pi*np.sqrt(sig)*2*spec*L**3))
        gnp = 1/((2*MN*L**3)*(2*mp*L**3)*((E-MN-mp)**2-mp**2))
        gpp = 1/((2*mp*L**3)**2*((E-2*mp)**2-MN**2))
        G = np.array([[0, np.sqrt(4/3)*gnp, -np.sqrt(2/3)*gnp],
                      [np.sqrt(4/3)*gnp, gpp/3, -2*np.sqrt(2)*gpp/3],
                      [-np.sqrt(2/3)*gnp, -2*np.sqrt(2)*gpp/3, -gpp/3]])
        mid = k2inv + F + G
        # In this truncation cubic symmetry makes the l=1 cut a scalar.
        p_cut = zeta_F2(E, origin, L, MN, mp, [(1,-1),(1,0),(1,1)], alpha)
        f2 = p_cut[1,1].real
        assert np.max(abs(p_cut - f2*np.eye(3))) < 1e-12
        k = np.sqrt(q_squared(E*E, MN, mp))
        wk = np.sqrt(k*k+MN*MN)
        wN = (sig+MN**2-mp**2)/(2*np.sqrt(sig))
        wN[0] = MN
        B = -1j*k*np.sqrt((wN+MN)/(wk+MN))*yS[None, :]
        return mid, F, f2, B, (k, wk, wN)

    rows = []
    alpha0 = 5.
    def pole_free(E, coupling, alpha):
        # Restore the pair determinant before locating zeros. The lower
        # three rows are scaled uniformly to avoid tiny dimensionful values.
        J, F, f2, b, _ = matrices(E, alpha)
        B = coupling*b
        a = 1+f2*(kshift+15/(E-MN))-f2*(B@F@B.conj().T)/3
        mat = np.block([[a, f2*B@F], [-1e6*F@B.conj().T, 1e6*J]])
        det = np.linalg.det(mat)
        assert abs(det.imag) < 1e-10*max(1., abs(det.real))
        return float(det.real)

    e3 = brentq(lambda e: np.linalg.det(1e6*matrices(e,alpha0)[0]), lo, hi, xtol=1e-13)
    kshift = -1/matrices(e3, alpha0)[2] - 15/(e3-MN)
    e2 = brentq(lambda e: 1 + matrices(e,alpha0)[2]*(kshift+15/(e-MN)), lo, hi, xtol=1e-13)
    assert abs(e3-e2) < 1e-11
    rows.append(dict(c23_GeV_m2=0., levels_GeV=[e2, e3], splitting_MeV=1000*abs(e3-e2)))
    worst_direct = worst_spin = worst_scale = 0.
    for coupling in (1000., 2000., 4000., 6000.):
        roots = []
        for alpha in (alpha0, 3.):
            pair = [brentq(pole_free, a, b, args=(coupling, alpha), xtol=1e-13)
                    for a, b in ((lo, e3), (e3, hi))]
            assert lo < pair[0] < e3 < pair[1] < hi
            for E in pair:
                J, F, f2, b, (k, wk, wN) = matrices(E, alpha)
                F3 = F/3 - F@np.linalg.solve(J, F)
                Bcheck = np.hstack([f*projected_mixed(k, wk, wn, MN) for f, wn in zip(yS, wN)])
                worst_spin = max(worst_spin, float(np.max(abs(Bcheck - np.kron(b, np.eye(2))))))
                # Both spin rows of the original 1+FK. Track the two smallest
                # singular values *and* the residual on the explicit null vectors.
                Fhat = block_diag(f2*np.eye(2), np.kron(F3, np.eye(2)))
                Khat = np.block([[(kshift+15/(E-MN))*np.eye(2), coupling*Bcheck],
                                 [coupling*Bcheck.conj().T, np.zeros((6,6))]])
                qc = np.eye(8)+Fhat@Khat
                nullvecs = np.vstack([np.eye(2), -qc[2:,:2]])
                sv = np.linalg.svd(qc, compute_uv=False)
                worst_direct = max(worst_direct, float(np.max(abs(qc@nullvecs))), float(sv[-2]))
            roots.append(pair)
        scale_diff = float(np.max(np.abs(np.array(roots[0])-np.array(roots[1]))))
        worst_scale = max(worst_scale, scale_diff)
        split = (roots[0][1]-roots[0][0])*1000
        rows.append(dict(c23_GeV_m2=coupling, levels_GeV=roots[0],
                         splitting_MeV=split, alternate_GeV=roots[1],
                         max_alpha_change_GeV=scale_diff))
        print(f"    c23={coupling:g}: {roots[0][0]:.8f}, {roots[0][1]:.8f} GeV, "
              f"splitting {split:.5f} MeV")
    assert worst_direct < 1e-8 and worst_spin < 1e-13
    assert all(a["splitting_MeV"] < b["splitting_MeV"] for a, b in zip(rows, rows[1:]))
    OUT["test4_I12_avoided_crossing"] = dict(
        M_pi_L=L*mp, E3_dec_GeV=e3, E2_dec_GeV=e2, k_shift=float(kshift),
        E_Npi_free_GeV=float(np.sqrt(p_step**2+MN**2)+np.sqrt(p_step**2+mp**2)),
        E_Npipi_free_GeV=MN+2*mp, first_shell_GeV=first_shell.tolist(),
        q_cot_delta_GeV=qcot.tolist(), angular_error=worst_spin,
        max_QC_residual=worst_direct, max_alpha_change_GeV=worst_scale, scan=rows)

    E = 1.45
    Emin = np.sqrt(MN**2+2*mp**2)+mp
    assert MN+mp < E < Emin
    sigma_max = (E-spec[:2])**2
    low = np.array([2.5*mp**2, sigma_pi_min_mod(E, MN, mp)])
    H = J_smooth((sigma_max-low)/((first[:2]+mp)**2-low))
    # The maximal pair invariant is attained at zero momentum. With H identically
    # zero the active spectator space is empty. No singular matrices are inverted.
    assert np.all(sigma_max < low) and np.max(H) == 0
    OUT["test5_below_Emin_QC2_exact"] = dict(
        E_below=E, E_min=float(Emin), max_H_N=float(H[0]), max_H_pi=float(H[1]),
        squared_mass_margins=(low-sigma_max).tolist())


def test_spinful_switch():
    """Eq. (5.1d) on a mixed 32 leg, for the extensions used in this file.

    Strip the weight 1/(2 M L^3) of the outside N(0) spectator. The right
    N-pi pair has l=0, the pion spectator argument is k. Left pair waves
    are (0,0), (1,0). Use a nontrivial spin matrix in each isospin/wave.
    """
    print("\n[7] Spin-dependent switch with distinct G and F regulators")
    M, m, E = .93892, .13957, 1.32
    w = E-M
    q = np.sqrt(w*w/4-m*m)
    low = sigma_pi_min_mod(E,M,m)
    high = (M+m)**2
    limit = np.sqrt(((E*E+m*m-low)/(2*E))**2-m*m)
    alpha = 45.
    lms = [(0,0),(1,0)]
    rng = np.random.default_rng(338907)
    U = (rng.standard_normal((2,2,2,2))+1j*rng.standard_normal((2,2,2,2)))/2

    def h(k):
        sigma = E*E+m*m-2*E*np.sqrt(k*k+m*m)
        return J_smooth((sigma-low)/(high-low))**2

    def z(k):
        x = (k*k-q*q)/(m*m)
        return 1+.6*x+.15*x*x

    def value(v):
        # [N-pi isospin, momentum sample, lab spin, external spin]
        angular = np.array([np.ones(len(v)),np.sqrt(3)*v[:,2]/q]).T
        return np.einsum("il,alsb,i->aisb",angular,U,z(np.linalg.norm(v,axis=1)))

    # Each complete shell gives <v_0 v_1>=0, <v_1^2>=k^2/q^2.
    # Count the shell multiplicities without storing a large 3D grid.
    def shells(step,kmax):
        n = int(np.ceil(kmax/step))
        u = np.arange(-n,n+1)**2
        count2 = np.bincount((u[:,None]+u).ravel())
        count = np.zeros(3*n*n+1,dtype=int)
        for i in range(n+1):
            count[i*i:i*i+len(count2)] += (1 if i==0 else 2)*count2
        k = step*np.sqrt(np.arange(len(count)))
        keep = (k < kmax) & (count>0)
        return k[keep],count[keep]

    # Covariant version of the ordered integral. Factor out (k-q)^(-1)
    # before using the Cauchy rule, independently of the radial_pv routine.
    def pv(ell):
        def regular(k):
            om = np.sqrt(m*m+k*k)
            residue = -(om+w/2)/(4*w*om*(k+q))
            return k*k/(2*np.pi**2)*residue*(k/q)**(2*ell)*h(k)*z(k)
        return quad(regular,0.,limit,weight="cauchy",wvar=q,
                    epsabs=2.e-14,epsrel=2.e-13,limit=200)[0]
    J = np.array([pv(l) for l in (0,1)])
    sub = np.array([radial_pv(w*w,m,m,l,alpha) for l in (0,1)])
    dirs, _, weights = angular_rule(1)
    angular = np.array([np.ones(len(dirs)),np.sqrt(3)*dirs[:,2]])
    both = np.concatenate([value(q*dirs),value(-q*dirs)],axis=0)
    records = {}
    for iso in ("1/2","3/2"):
        # X contains the two actual pion evaluations. Project the even and
        # odd functions with Y_312 / sqrt(2). The direct cut route instead
        # uses the independent coefficients of (5.5) inside switches().
        maps = spectator_maps(iso,1)[0][::2,4::2]
        proj = np.einsum("xa,aisb,xi,i->xsb",maps,both,angular,weights)/(4*np.pi*np.sqrt(2))
        cut = switches(iso,np.ones(1))[1]
        order = [2,0] if iso=="1/2" else [0,2]
        cg = cut[order,4:8:2]
        coef = np.einsum("xa,axsb->xsb",cg,U)
        assert np.max(abs(coef-proj)) < 1.e-13
        integral = J[:,None,None]*coef
        rows = []
        max_direct = 0.
        for mL in (6,14,20,40,80,160,240):
            L = mL/m
            k,count = shells(2*np.pi/L,np.sqrt(q*q+40/alpha))
            om = np.sqrt(k*k+m*m)
            wt = count/(L**3*2*om*(w*w-2*w*om))
            a2 = np.array([np.ones(len(k)),(k/q)**2])
            gl = a2@(wt*h(k)*z(k))
            fl = a2@(wt*np.exp(-alpha*(k*k-q*q)))-sub
            g = gl[:,None,None]*coef
            f = fl[:,None,None]*proj
            # At the first three volumes also build G and F directly, without
            # any angular averaging or degeneracy grouping in the sums.
            if mL <= 20:
                zero = np.zeros(3)
                ps = mom_shells(E,m,low,L)
                G = build_G_H_block(E,zero,L,[zero],ps,M,m,2.5*m*m,low,
                                    lms,[(0,0)],only_np=True)*(2*M*L**3)
                direct = G@value(np.asarray(ps)).reshape(2,-1,2)
                gd = np.einsum("xa,axsb->xsb",cg,direct.reshape(2,2,2,2))
                F = zeta_F2(w,zero,L,m,m,lms,alpha)
                fd = np.einsum("xy,ysb->xsb",F,proj)
                max_direct = max(max_direct,float(np.max(abs(g-gd))),float(np.max(abs(f-fd))))
                g, f = gd, fd
            err = float(np.max(abs(g-f-integral)))
            rows.append(dict(m_pi_L=mL, absolute_error=err,
                             error_omit_PV=float(np.max(abs(g-f)))))
        assert max_direct < 1.e-12 and rows[-1]["absolute_error"] < 1.e-8
        assert rows[-1]["error_omit_PV"] > 1.e-3
        records[iso] = dict(max_direct_shell_error=max_direct, scan=rows)
        print(f"    I={iso} direct vs shells {max_direct:.3e}, "
              f"largest L residual {rows[-1]['absolute_error']:.3e}")
    OUT["test7_spinful_switch"] = dict(alpha_GeV_m2=alpha, PV=J.tolist(), results=records)


if __name__ == "__main__":
    test_F2_convergence()
    test_moving_frame_Npi_QC2()
    test_maximal_isospin()
    test_coupled_I12_QC23()
    test_closed_pair()
    test_spinful_switch()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_part3_results.json")
    with open(out_path, "w") as f:
        json.dump(OUT, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {out_path}")
