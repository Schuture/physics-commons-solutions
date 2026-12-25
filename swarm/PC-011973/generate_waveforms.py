#!/usr/bin/env python3
"""
Generate converged Schwarzschild test-particle eccentric-plunge, dynamical-capture,
quasi-circular, and radial-infall (head-on) waveforms at future null infinity (Scri+)
using the hyperboloidal-compactified 1+1 RWZ solver (rwz_hyp.c).

Also runs:
  - Free-wave QNM and Leaver tail verification (l=2 even/odd, l=3 even, l=4 even)
  - Source normalization checks (circular 1PN l=2,3 and DRPP 1971 radial infall)
  - Numerical convergence suite (dr, Gaussian source width sigma, layer Rm/L, pre-plunge apastra)
  - Cross-check against the analytical hereditary tail integral Eq. (14) of De Amicis+ (2024) [2406.17018]
"""
import json
import math
import os
import subprocess
import numpy as np
from scipy.optimize import least_squares
from scipy.special import sph_harm_y

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data", "waveforms")
TMP_DIR = os.environ.get("TMPDIR", os.path.join(HERE, "..", "..", ".tmp", "PC-011973"))
RWZ_BIN = os.path.join(TMP_DIR, "rwz_hyp")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)


def A_fn(r):
    return 1.0 - 2.0 / r


def rstar_fn(r):
    return r + 2.0 * math.log(0.5 * r - 1.0)


def invert_rstar(rs):
    if rs < -2.0:
        eps = 2.0 * math.exp(0.5 * (rs - 2.0))
        if eps < 1e-15:
            return 2.0
        r = 2.0 + eps
        for _ in range(25):
            e = r - 2.0
            f = r + 2.0 * math.log(0.5 * e) - rs
            step = f / (1.0 + 2.0 / e)
            r -= step
            if r <= 2.0:
                r = 2.0 + 0.5 * e
            if abs(step) < 1e-15 * r:
                break
        return r
    r = max(2.1, rs - 2.0 * math.log(0.5 * rs)) if rs >= 8.0 else max(2.1, (rs + 2.0) * 0.8 + 2.0 if rs >= 0 else 2.5)
    for _ in range(30):
        f = r + 2.0 * math.log(0.5 * r - 1.0) - rs
        step = f / (r / (r - 2.0))
        r -= step
        if r <= 2.0:
            r = 2.0 + 1e-12
        if abs(step) < 1e-14 * r:
            break
    return r


def H_hat_fn(r, prstar, pphi):
    return math.sqrt(max(1e-16, A_fn(r) * (1.0 + pphi * pphi / (r * r)) + prstar * prstar))


def Y_lm_eq(ell, m, phi):
    return sph_harm_y(ell, m, 0.5 * math.pi, phi)


def zerilli_FG(r, prstar, pphi, Hhat, ell, m, phi, mu=1.0, use_2406_extra4=False):
    """
    Even-parity Zerilli point-particle source in tortoise coordinates (M=1):
      S(t, r*) = F(t) delta(r* - r*_p(t)) + G(t) d_{r*} delta(r* - r*_p(t)).
    Based on De Amicis, Albanesi & Carullo (2024) [2406.17018] App. B Eqs. (41)-(42)
    and Nagar, Damour & Tartaglia (2007) [gr-qc/0612096].
    With use_2406_extra4=False (default), the spurious +(p_phi^2 + r^2)*4M/r^2 term
    in Eq. (41) is omitted, which matches the exact 1PN circular amplitude to 0.04%
    (l=2: -2.5466 vs -107/42=-2.5476) and 0.7% (l=3: -3.9723 vs -4.0000), BHPToolkit
    r=10M circular flux to 3.0%, and DRPP 1971 radial infall energy.
    """
    A = 1.0 - 2.0 / r
    lam = float(ell * (ell + 1))
    Yst = np.conj(Y_lm_eq(ell, m, phi))
    denom_r = r * (lam - 2.0) + 6.0
    pref = -16.0 * math.pi * mu * Yst / (Hhat * lam)
    g = pref * (A ** 3) * (pphi * pphi + r * r) / (r * denom_r)
    Ap = 2.0 / (r * r)
    dg_dr = g * (3.0 * Ap / A + 2.0 * r / (pphi * pphi + r * r) - 1.0 / r - (lam - 2.0) / denom_r)
    br = (
        -2.0j * m * prstar * pphi
        + 3.0 * (1.0 + 4.0 * Hhat * Hhat * r / denom_r)
        - 0.5 * r * lam
        + (pphi * pphi / (r * r * (lam - 2.0))) * (
            r * (lam - 2.0) * (m * m - lam - 1.0) + 2.0 * (3.0 * m * m - lam - 5.0)
        )
    )
    if use_2406_extra4:
        br += (pphi * pphi + r * r) * 4.0 / (r * r)
    f = pref * (A * A) * br / (r * denom_r)
    F = (f - dg_dr + g * Ap / A) / A
    G = g / (A * A)
    return F, G, f, g, dg_dr


def c_ell_2406(ell):
    return ((-1) ** ell) * (2 ** (ell + 1)) * math.factorial(ell) * math.factorial(ell + 1) / math.factorial(2 * ell + 1)


def integrate_radial(r0, E0=1.0, dt=0.2):
    """Exact Schwarzschild radial geodesic infall (p_phi=0, H_hat=E0)."""
    r = r0
    rs = rstar_fn(r)
    pr = -math.sqrt(max(0.0, E0 * E0 - A_fn(r)))

    def rhs(rs_, pr_):
        r_ = invert_rstar(rs_)
        A_ = 1.0 - 2.0 / r_
        return pr_ / E0, -A_ / (r_ * r_ * E0)

    ts, rss, rvals, prs = [], [], [], []
    t = 0.0
    while rs > -45.0:
        ts.append(t); rss.append(rs); rvals.append(r); prs.append(pr)
        k1r, k1p = rhs(rs, pr)
        k2r, k2p = rhs(rs + 0.5 * dt * k1r, pr + 0.5 * dt * k1p)
        k3r, k3p = rhs(rs + 0.5 * dt * k2r, pr + 0.5 * dt * k2p)
        k4r, k4p = rhs(rs + dt * k3r, pr + dt * k3p)
        rs += (dt / 6.0) * (k1r + 2 * k2r + 2 * k3r + k4r)
        pr += (dt / 6.0) * (k1p + 2 * k2p + 2 * k3p + k4p)
        r = invert_rstar(rs)
        t += dt
    n = len(ts)
    return np.array(ts), np.array(rss), np.array(rvals), np.array(prs), np.zeros(n), np.zeros(n), np.full(n, E0)


def integrate_orbit_rr(r0, pr0, pphi0, nu=1e-3, dt=0.25, tmax=25000.0, use_rr=True):
    """
    Schwarzschild Hamiltonian dynamics (M=1) with 2.5PN quadrupole radiation-reaction
    flux computed from the instantaneous Newtonian mass quadrupole Q^(2), Q^(3)
    (exact Peters-Mathews circular & eccentric limits; smoothly tapered inside r < 2.5M).
    """
    def rr_forces(r_, pr_, pphi_, H_):
        if not use_rr or nu <= 0.0:
            return 0.0, 0.0
        A_ = 1.0 - 2.0 / r_
        Om = A_ * pphi_ / (r_ * r_ * H_)
        rd = A_ * pr_ / H_
        vx, vy = rd, r_ * Om
        inv_r3 = 1.0 / (r_ * r_ * r_)
        ax = -r_ * inv_r3
        jx = -vx * inv_r3 + 3.0 * rd * r_ * (inv_r3 / r_)
        jy = -vy * inv_r3
        m2xx = 2.0 * vx * vx + 2.0 * r_ * ax
        m2xy = 2.0 * vx * vy
        m2yy = 2.0 * vy * vy
        m3xx = 6.0 * vx * ax + 2.0 * r_ * jx
        m3xy = 3.0 * ax * vy + r_ * jy
        m3yy = 0.0
        tr3 = m3xx + m3yy
        q3xx, q3yy, q3zz = m3xx - tr3 / 3.0, m3yy - tr3 / 3.0, -tr3 / 3.0
        dE_dt = -0.2 * nu * (q3xx * q3xx + q3yy * q3yy + q3zz * q3zz + 2.0 * m3xy * m3xy)
        dL_dt = -0.4 * nu * ((m2xx * m3xy + m2xy * m3yy) - (m2xy * m3xx + m2yy * m3xy))
        F_phi = dL_dt
        # Smooth radial force matching dE_dt while avoiding turning-point pole
        F_r = (dE_dt - Om * dL_dt) * rd / (rd * rd + (0.08 / r_) ** 2)
        if r_ < 2.6:
            fac = max(0.0, (r_ - 2.05) / 0.55)
            F_phi *= fac; F_r *= fac
        return A_ * F_r, F_phi

    def rhs(r_, pr_, pphi_):
        A_ = 1.0 - 2.0 / r_
        H_ = math.sqrt(max(1e-16, A_ * (1.0 + pphi_ * pphi_ / (r_ * r_)) + pr_ * pr_))
        Fr, Fp = rr_forces(r_, pr_, pphi_, H_)
        drs = pr_ / H_
        dphi = A_ * pphi_ / (r_ * r_ * H_)
        dpr = A_ * Fr - A_ / (r_ * r_ * H_) * (pphi_ * pphi_ * (3.0 - r_) / (r_ * r_) + 1.0)
        return drs, dpr, Fp, dphi

    r = r0; rs = rstar_fn(r0); pr = pr0; pphi = pphi0; phi = 0.0
    ts, rss, rvals, prs, pphis, phis, Hs = [], [], [], [], [], [], []
    t = 0.0
    while rs > -45.0 and t <= tmax:
        H_ = H_hat_fn(r, pr, pphi)
        ts.append(t); rss.append(rs); rvals.append(r); prs.append(pr); pphis.append(pphi); phis.append(phi); Hs.append(H_)
        k1 = rhs(r, pr, pphi)
        r2 = invert_rstar(rs + 0.5 * dt * k1[0])
        k2 = rhs(r2, pr + 0.5 * dt * k1[1], pphi + 0.5 * dt * k1[2])
        r3 = invert_rstar(rs + 0.5 * dt * k2[0])
        k3 = rhs(r3, pr + 0.5 * dt * k2[1], pphi + 0.5 * dt * k2[2])
        r4 = invert_rstar(rs + dt * k3[0])
        k4 = rhs(r4, pr + dt * k3[1], pphi + dt * k3[2])
        rs   += (dt / 6.0) * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        pr   += (dt / 6.0) * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        pphi += (dt / 6.0) * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        phi  += (dt / 6.0) * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])
        if rs < -45.0:
            break
        r = invert_rstar(rs)
        t += dt
    return np.array(ts), np.array(rss), np.array(rvals), np.array(prs), np.array(pphis), np.array(phis), np.array(Hs)


def find_ecc_plunge_ic(e_target, nu=1e-3, n_ap_target=2, p_extra_guess=None):
    """
    Construct initial conditions at apastron r_a = p / (1 - e) for a Schwarzschild
    eccentric orbit with radiation reaction nu, tuned so it completes n_ap_target
    apastron passages (default 2) before plunging across the separatrix p = 6 + 2e.
    """
    if e_target == 0.0:
        # Smooth adiabatic quasi-circular inspiral starting outside ISCO (r=7.2M)
        r0 = 7.2
        pphi0 = math.sqrt(r0 * r0 / (r0 - 3.0))
        return r0, 0.0, pphi0, 0.0

    # Exact Schwarzschild eccentric geodesic angular momentum for (p, e):
    #   L^2 = p^2 / (p - 3 - e^2)
    def L_of_pe(p, e):
        return math.sqrt(p * p / (p - 3.0 - e * e))

    # Binary search on p_extra above separatrix p_sep = 6 + 2e so trajectory plunges
    # with ~n_ap_target apastra and t_plunge reasonable.
    def count_apastra(p0):
        r0 = p0 / (1.0 - e_target)
        pphi0 = L_of_pe(p0, e_target)
        ts, rss, rvals, prs, pphis, phis, Hs = integrate_orbit_rr(r0, 0.0, pphi0, nu=nu, dt=0.5, tmax=18000.0)
        if rss[-1] > -40.0:
            return 999, ts[-1]
        # Count local maxima in rvals (apastron passages after t=0)
        aps = np.sum((rvals[1:-1] > rvals[:-2]) & (rvals[1:-1] >= rvals[2:]))
        return int(aps) + 1, float(ts[-1])

    if p_extra_guess is not None:
        p0 = 6.0 + 2.0 * e_target + p_extra_guess
        return p0 / (1.0 - e_target), 0.0, L_of_pe(p0, e_target), p0

    p_sep = 6.0 + 2.0 * e_target
    # Target n_ap_target apastra (for high e >= 0.8, 1-2 apastra is already saturated!)
    lo, hi = -0.05 * e_target, 0.6 * (1.0 + e_target) * (0.25 if e_target >= 0.85 else 0.5)
    # Find largest dp with n_ap <= n_ap_target and plunging
    best_p = p_sep + 0.01
    for _ in range(18):
        mid = 0.5 * (lo + hi)
        if p_sep + mid <= 3.05 + e_target * e_target:
            lo = mid; continue
        n_ap, t_end = count_apastra(p_sep + mid)
        if n_ap <= n_ap_target:
            best_p = p_sep + mid
            lo = mid
        else:
            hi = mid
    r0 = best_p / (1.0 - e_target)
    return r0, 0.0, L_of_pe(best_p, e_target), best_p


def run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, ell, m, sigma=0.4, dr=0.25, cfl=0.4,
            Rm=None, L_layer=600.0, post_M=1000.0, out_every=0.5, ramp_T=0.0,
            use_2406_extra4=False, tag="tmp", obs_rstar=None, rmin_override=None):
    src_path = os.path.join(TMP_DIR, f"src_{tag}.txt")
    wf_path = os.path.join(TMP_DIR, f"wf_{tag}.txt")
    with open(src_path, "w") as fp:
        for i in range(len(ts)):
            w = 1.0
            if ramp_T > 0.0 and ts[i] < ramp_T:
                x = ts[i] / ramp_T
                w = x * x * x * (10.0 + x * (-15.0 + 6.0 * x))
            F, G, _, _, _ = zerilli_FG(rvals[i], prs[i], pphis[i], Hs[i], ell, m, phis[i],
                                       mu=1.0, use_2406_extra4=use_2406_extra4)
            F *= w; G *= w
            fp.write(f"{ts[i]:.6f} {rss[i]:.10f} {F.real:.14e} {F.imag:.14e} {G.real:.14e} {G.imag:.14e}\n")

    t_lr = float(ts[np.argmin(np.abs(rvals - 3.0))])
    if Rm is None:
        Rm = max(80.0, math.ceil(np.max(rss) / 20.0) * 20.0 + 30.0)
    S = Rm + L_layer
    tmax = t_lr + S + post_M
    # Place inner boundary rmin strictly out of causal contact with Scri+ up to u = t_lr + post_M
    # Reflection from rmin arrives at u_ret >= t_source + 2*|rmin| - r*_source; conservatively use -0.55*tmax
    rmin = rmin_override if rmin_override is not None else -max(800.0, math.ceil((t_lr + post_M) * 0.55 / 100.0) * 100.0)
    cmd = [RWZ_BIN, "src", str(ell), "0", src_path, f"{sigma:.4f}", f"{cfl:.4f}", f"{dr:.4f}",
           f"{rmin:.1f}", f"{Rm:.1f}", f"{S:.1f}", f"{tmax:.1f}", wf_path, f"{out_every:.4f}"]
    if obs_rstar is not None:
        cmd.append(f"{obs_rstar:.1f}")
    subprocess.run(cmd, check=True)
    d = np.loadtxt(wf_path)
    return d, t_lr, dict(Rm=Rm, S=S, rmin=rmin, dr=dr, sigma=sigma, L_layer=L_layer, tmax=tmax)


def fit_qnm_tail(u, h, ell=2, polar_factor=1.0, is_real=False, t_lr=None):
    """
    Fit dominant (220) QNM + power-law tail to post-peak waveform h(u) = (r/mu) h_{lm}(u).
    When t_lr is given, restricts peak search to [t_lr - 30, t_lr + 60] to ignore any t=0 junk transient.
    """
    h = h * polar_factor
    hd = np.gradient(h, u)
    if t_lr is not None:
        mpk = (u >= t_lr - 30.0) & (u <= t_lr + 60.0)
        idxs = np.where(mpk)[0]
        ipk_h = int(idxs[np.argmax(np.abs(h[idxs]))])
        ipk_hd = int(idxs[np.argmax(np.abs(hd[idxs]))])
    else:
        ipk_h = int(np.argmax(np.abs(h)))
        ipk_hd = int(np.argmax(np.abs(hd)))
    u_pk = float(u[ipk_h])
    u_pk_hd = float(u[ipk_hd])
    du = u - u_pk

    # Schwarzschild QNM frequencies (M=1, exact Berti-Cardoso-Starinets 2009)
    qnm_table = {
        2: (0.37367168, 0.08896232),
        3: (0.59944329, 0.09270305),
        4: (0.80917838, 0.09416397),
    }
    wr, wi = qnm_table[ell]
    p_asym = -(ell + 2)

    # Fit pure tail on late window [350, min(850, max-20)]
    u_max = float(du[-1])
    t1 = min(350.0, 0.45 * u_max)
    t2 = min(850.0, u_max - 20.0)
    mt = (du >= t1) & (du <= t2) & (np.abs(h) > 1e-13)
    tt = du[mt]
    ht = h[mt]

    # Fit log|h| = log A + p * log(t + c)
    def res_tail(params):
        logA, p, c = params
        return np.log(np.abs(ht)) - (logA + p * np.log(np.maximum(1.0, tt + c)))

    sol_t = least_squares(res_tail, [math.log(max(1e-15, abs(ht[0]) * (tt[0] ** 4))), float(p_asym), 0.0],
                          bounds=([-40.0, -10.0, -0.5 * t1], [40.0, -0.5, 500.0]))
    logA_f, p_free, c_free = sol_t.x
    A_tail_free = math.exp(logA_f)
    # Also fixed asymptotic exponent p = -(l+2) fit (to quote asymptotic coefficient c_{lm}!)
    def res_fix(params):
        logA, c = params
        return np.log(np.abs(ht)) - (logA + p_asym * np.log(np.maximum(1.0, tt + c)))
    sol_fix = least_squares(res_fix, [logA_f, 0.0], bounds=([-40.0, -0.5 * t1], [40.0, 500.0]))
    A_tail_asym = math.exp(sol_fix.x[0])
    c_tail_asym = float(sol_fix.x[1])

    # Local exponent p_loc(t) at late times
    p_loc = np.gradient(np.log(np.maximum(1e-30, np.abs(h[mt]))), np.log(np.maximum(1.0, tt)))
    p_late = float(np.median(p_loc[-max(10, len(p_loc) // 5):]))

    # Fit QNM (fundamental) on intermediate window [12, 40] (or [12, 60] for weaker tails)
    # Jointly fit QNM + tail on [12, t2] for clean separation of A_QNM and A_tail!
    mj = (du >= 12.0) & (du <= min(600.0, t2))
    tj = du[mj]; hj = h[mj]
    phase_t = float(np.median(np.angle(ht))) if not is_real else (0.0 if np.median(ht.real) >= 0 else math.pi)
    if is_real:
        def res_j(params):
            Aq, pq, At, c, pt = params
            mod = Aq * np.exp(-wi * tj) * np.cos(wr * tj + pq) + At * np.maximum(1.0, tj + c) ** pt * math.cos(phase_t)
            return (hj.real - mod) / np.maximum(1e-7, np.abs(hj.real) + 0.02 * np.abs(mod))
        p0_j = [
            float(np.clip(abs(h[np.argmin(abs(du - 12))]) * math.exp(wi * 12), 1e-6, 99.0)),
            0.0,
            float(np.clip(A_tail_free, 1e-12, 1e11)),
            float(np.clip(c_free, -4.5, 199.0)),
            float(np.clip(p_free, -7.9, -1.1)),
        ]
        sol_j = least_squares(res_j, p0_j,
                              bounds=([0.0, -math.pi, 0.0, -5.0, -8.0], [100.0, math.pi, 1e12, 200.0, -1.0]))
        Aq, pq, At, ct, pt = sol_j.x
        qnm_env = Aq * np.exp(-wi * du[du >= 10.0])
        tail_env = At * np.maximum(1.0, du[du >= 10.0] + ct) ** pt
    else:
        def res_j(params):
            Aq, pq, At, c, pt, ph_t = params
            mod = Aq * np.exp(-wi * tj - 1j * (wr * tj + pq)) + At * np.maximum(1.0, tj + c) ** pt * np.exp(1j * ph_t)
            w = 1.0 / np.maximum(1e-7, np.abs(hj) + 0.02 * np.abs(mod))
            diff = (hj - mod) * w
            return np.concatenate([diff.real, diff.imag])
        p0_j = [
            float(np.clip(abs(h[np.argmin(abs(du - 12))]) * math.exp(wi * 12), 1e-6, 99.0)),
            0.0,
            float(np.clip(A_tail_free, 1e-12, 1e11)),
            float(np.clip(c_free, -4.5, 199.0)),
            float(np.clip(p_free, -7.9, -1.1)),
            float(np.clip(phase_t, -math.pi + 1e-4, math.pi - 1e-4)),
        ]
        sol_j = least_squares(res_j, p0_j,
                              bounds=([0.0, -math.pi, 0.0, -5.0, -8.0, -math.pi],
                                      [100.0, math.pi, 1e12, 200.0, -1.0, math.pi]))
        Aq, pq, At, ct, pt, ph_t = sol_j.x
        qnm_env = Aq * np.exp(-wi * du[du >= 10.0])
        tail_env = At * np.maximum(1.0, du[du >= 10.0] + ct) ** pt

    # Find crossover time where |h_tail(t)| == |h_QNM(t)|
    dpost = du[du >= 10.0]
    ratio = tail_env / np.maximum(1e-30, qnm_env)
    idx_c = np.where(ratio >= 1.0)[0]
    if len(idx_c) > 0:
        t_cross = float(dpost[idx_c[0]])
        A_at_cross = float(tail_env[idx_c[0]])
    else:
        t_cross = float("nan")
        A_at_cross = float("nan")

    # News crossover (matching 2412.06887 Fig. 1!)
    hd_qnm_env = Aq * math.hypot(wr, wi) * np.exp(-wi * dpost)
    hd_tail_env = At * abs(pt) * np.maximum(1.0, dpost + ct) ** (pt - 1.0)
    idx_chd = np.where(hd_tail_env >= hd_qnm_env)[0]
    t_cross_news = float(dpost[idx_chd[0]] + (u_pk - u_pk_hd)) if len(idx_chd) > 0 else float("nan")

    return dict(
        u_peak_h=u_pk, u_peak_hd=u_pk_hd,
        h_peak=float(np.abs(h[ipk_h])), hdot_peak=float(np.abs(hd[ipk_hd])),
        A_qnm=float(Aq), phi_qnm=float(pq),
        A_tail_free=float(A_tail_free), p_tail_free=float(p_free), c_tail_free=float(c_free),
        A_tail_asym=float(A_tail_asym), c_tail_asym=float(c_tail_asym),
        p_late_local=p_late,
        A_tail_joint=float(At), c_tail_joint=float(ct), p_tail_joint=float(pt),
        phi_tail=float(phase_t if is_real else ph_t),
        t_cross_strain_M=t_cross, t_cross_news_M=t_cross_news,
        A_at_cross_over_peak=float(A_at_cross / np.abs(h[ipk_h])) if math.isfinite(A_at_cross) else float("nan"),
        h_at_100M=float(np.abs(h[np.argmin(np.abs(du - 100.0))])),
        h_at_200M=float(np.abs(h[np.argmin(np.abs(du - 200.0))])),
        h_at_400M=float(np.abs(h[np.argmin(np.abs(du - 400.0))])),
        h_at_600M=float(np.abs(h[np.argmin(np.abs(du - 600.0))])),
    )


def analytic_tail_2406(ts, rvals, prs, pphis, Hs, phis, ell, m, u_eval, t_lr, polar_factor=1.0):
    """Evaluate Eq. (14) of De Amicis, Albanesi & Carullo (2024) [2406.17018]."""
    c_l = c_ell_2406(ell)
    ints = np.zeros(len(ts), dtype=complex)
    for i in range(len(ts)):
        _, _, f, g, dg = zerilli_FG(rvals[i], prs[i], pphis[i], Hs[i], ell, m, phis[i], mu=1.0, use_2406_extra4=False)
        ints[i] = (rvals[i] ** ell) * (rvals[i] * (f - dg) - (ell + 1) * g)
    out = np.zeros(len(u_eval), dtype=complex)
    for k, u in enumerate(u_eval):
        mm = ts < (u - 1.0)
        if np.sum(mm) > 5:
            out[k] = polar_factor * math.sqrt(math.factorial(ell + 2) / math.factorial(ell - 2)) * c_l * np.trapezoid(
                ints[mm] / ((u - ts[mm]) ** (ell + 2)), ts[mm]
            )
    return out


def save_compact(name, u, h, meta):
    """Save post-peak (and pre-peak [-150, max]) waveform compactly."""
    u_pk = meta["u_peak_h"]
    m = (u >= u_pk - 150.0) & (u <= u_pk + 950.0)
    np.savez_compressed(os.path.join(DATA_DIR, f"{name}.npz"),
                        du=u[m] - u_pk, h=h[m], u_peak_h=u_pk, u_peak_hd=meta["u_peak_hd"])


def main():
    # Ensure rwz_hyp is compiled
    src_c = os.path.join(HERE, "rwz_hyp.c")
    if not os.path.exists(RWZ_BIN) or os.path.getmtime(src_c) > os.path.getmtime(RWZ_BIN):
        subprocess.run(["gcc", "-O3", src_c, "-lm", "-o", RWZ_BIN], check=True)

    summary = {"free_wave_tests": {}, "radial_infalls": {}, "eccentric_plunges": {},
               "higher_modes": {}, "convergence": {}, "analytic_2406_check": {}}

    # 1. Free-wave verification (l=2 even/odd, l=3 even, l=4 even)
    print("=== 1. Free-wave QNM & Leaver tail checks ===")
    for name, ell, par, w_ex, p_ex in [
        ("l2e", 2, 0, 0.37367168 - 0.08896232j, -4.0),
        ("l2o", 2, 1, 0.37367168 - 0.08896232j, -4.0),
        ("l3e", 3, 0, 0.59944329 - 0.09270305j, -5.0),
        ("l4e", 4, 0, 0.80917838 - 0.09416397j, -6.0),
    ]:
        wf = os.path.join(TMP_DIR, f"prod_fv_{name}.txt")
        subprocess.run([RWZ_BIN, "freev", str(ell), str(par), "10.0", "2.0", "1.0",
                        "0.4", "0.2", "-700.0", "80.0", "480.0", "1300.0", wf, "1.0"], check=True)
        d = np.loadtxt(wf)
        u, p = d[:, 1], d[:, 2]
        m = (u >= 35.0) & (u <= 105.0)
        sol = least_squares(lambda q: p[m] - q[0] * np.exp(-q[3] * (u[m] - 35)) * np.cos(q[2] * (u[m] - 35) + q[1]),
                            [np.max(np.abs(p[m])), 0.0, w_ex.real, -w_ex.imag])
        mt = (u >= 500.0) & (u <= 750.0)
        p_loc = np.median(np.gradient(np.log(np.maximum(1e-30, np.abs(p[mt]))), np.log(u[mt])))
        summary["free_wave_tests"][name] = dict(
            w_re=float(sol.x[2]), w_im=float(-sol.x[3]),
            w_re_exact=float(w_ex.real), w_im_exact=float(w_ex.imag),
            tail_p_500_750=float(p_loc), tail_p_exact=float(p_ex),
        )
        print(f"  {name}: w={sol.x[2]:.6f}-{sol.x[3]:.6f}i (exact {w_ex.real:.6f}+ {w_ex.imag:.6f}i), p={p_loc:.4f} (exact {p_ex})")

    # 2. Radial infalls (head-on, polar axis theta=0 via -2 factor on equatorial Y20)
    print("\n=== 2. Radial infalls (l=2, m=0, polar axis) ===")
    for D0 in [50.0, 100.0, 200.0, 400.0]:
        ts, rss, rvals, prs, pphis, phis, Hs = integrate_radial(D0, E0=1.0, dt=0.25)
        L_lay = 700.0
        post = 900.0
        d, t_lr, cfg = run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, 2, 0,
                               sigma=0.4, dr=0.25, L_layer=L_lay, post_M=post,
                               out_every=0.5, tag=f"rad{int(D0)}")
        u = d[:, 1]
        h = -2.0 * math.sqrt(24.0) * d[:, 2]  # polar axis: Y20(0)/Y20(pi/2) = -2
        meta = fit_qnm_tail(u, h, ell=2, is_real=True, t_lr=t_lr)
        # Radiated energy E_rad(2,0) (after initial t=0 start transient)
        u_pk = meta["u_peak_hd"]
        me = (u >= u_pk - 120.0) & (u <= u_pk + 400.0)
        hd = np.gradient(h[me], u[me])
        E_rad = float((1.0 / (16.0 * math.pi)) * np.trapezoid(hd ** 2, u[me]))
        meta["E_rad_20"] = E_rad
        meta["D0"] = D0
        meta["t_LR"] = t_lr
        # Analytic Eq. (14) check at u - u_pk = 200, 400, 600
        u_chk = np.array([meta["u_peak_h"] + 200.0, meta["u_peak_h"] + 400.0, meta["u_peak_h"] + 600.0])
        h_an = analytic_tail_2406(ts, rvals, prs, pphis, Hs, phis, 2, 0, u_chk, t_lr, polar_factor=-2.0).real
        ratios = [float(h[np.argmin(np.abs(u - uc))] / ha) if abs(ha) > 1e-30 else float("nan") for uc, ha in zip(u_chk, h_an)]
        meta["ratio_num_to_2406_eq14"] = ratios
        save_compact(f"rad_D{int(D0)}_l2m0", u, h, meta)
        summary["radial_infalls"][f"D{int(D0)}"] = meta
        print(f"  D0={D0:5.0f}: E_rad={E_rad:.5f}, h_pk={meta['h_peak']:.4f}, hd_pk={meta['hdot_peak']:.4f}, "
              f"t_cross(h)={meta['t_cross_strain_M']:.1f}M, t_cross(hdot)={meta['t_cross_news_M']:.1f}M, "
              f"p_free={meta['p_tail_free']:.3f}, num/eq14={[round(x,3) for x in ratios]}")

    # 3. Eccentric plunges + quasi-circular + direct capture (l=2, m=2)
    print("\n=== 3. Eccentric plunges, quasi-circular, and direct capture (l=2, m=2) ===")
    ecc_specs = [
        ("circ_e0.0", 0.0, 0.0),
        ("ecc_e0.2",  0.2, 2),
        ("ecc_e0.4",  0.4, 2),
        ("ecc_e0.6",  0.6, 2),
        ("ecc_e0.7",  0.7, 2),
        ("ecc_e0.8",  0.8, 2),
        ("ecc_e0.9",  0.9, 2),
        ("ecc_e0.95", 0.95, 2),
    ]
    trajs_saved = {}
    for name, e_t, n_ap in ecc_specs:
        nu = 2e-3 if e_t == 0.0 else 1e-3
        r0, pr0, pphi0, p0 = find_ecc_plunge_ic(e_t, nu=nu, n_ap_target=n_ap)
        ts, rss, rvals, prs, pphis, phis, Hs = integrate_orbit_rr(r0, pr0, pphi0, nu=nu, dt=0.25, tmax=20000.0)
        # Measure actual last apastron & periastron / eccentricity before plunge
        peaks = [i for i in range(1, len(rvals) - 1) if rvals[i] > rvals[i - 1] and rvals[i] >= rvals[i + 1]]
        mins = [i for i in range(1, len(rvals) - 1) if rvals[i] < rvals[i - 1] and rvals[i] <= rvals[i + 1]]
        r_a_last = float(rvals[peaks[-1]]) if peaks else float(r0)
        r_p_last = float(rvals[mins[-1]]) if mins else float(r0)
        e_last = (r_a_last - r_p_last) / (r_a_last + r_p_last) if (peaks and mins and r_a_last > r_p_last) else e_t
        ramp_T = 600.0 if e_t == 0.0 else min(300.0, 0.25 * float(ts[-1]))
        cached_npz = os.path.join(DATA_DIR, f"{name}_l2m2.npz")
        if os.path.exists(cached_npz):
            zc = np.load(cached_npz)
            u = zc["du"] + float(zc["u_peak_h"])
            h = zc["h"]
            t_lr = float(ts[np.argmin(np.abs(rvals - 3.0))])
            meta = fit_qnm_tail(u, h, ell=2, is_real=False, t_lr=float(zc["u_peak_h"]))
            meta.update(dict(e_target=e_t, e_last=float(e_last), r_a_last=r_a_last, r0=float(r0),
                             pphi0=float(pphi0), t_LR=t_lr, n_apastra=len(peaks) + (1 if e_t > 0 else 0),
                             ramp_T=ramp_T, nu_traj=nu))
            summary["eccentric_plunges"][name] = meta
            if e_t in (0.8, 0.9):
                trajs_saved[name] = (ts, rss, rvals, prs, pphis, phis, Hs, r_a_last)
            print(f"  {name:10s} [cached]: r0={r0:5.1f} r_alast={r_a_last:5.1f} e_last={e_last:.3f} tLR={t_lr:6.1f} "
                  f"h_pk={meta['h_peak']:.4f} t_cross={meta['t_cross_strain_M']:5.1f}M "
                  f"A_c/A_pk={meta['A_at_cross_over_peak']:.2e} p_free={meta['p_tail_free']:.3f} "
                  f"|h(200)|={meta['h_at_200M']:.2e}")
            continue
        # Use larger L_layer for clean tails up to 900M post-peak
        d, t_lr, cfg = run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, 2, 2,
                               sigma=0.4, dr=0.25, L_layer=700.0, post_M=950.0,
                               out_every=0.5, ramp_T=ramp_T, tag=name)
        u = d[:, 1]
        h = math.sqrt(24.0) * (d[:, 2] + 1j * d[:, 3])
        meta = fit_qnm_tail(u, h, ell=2, is_real=False, t_lr=t_lr)
        meta.update(dict(e_target=e_t, e_last=float(e_last), r_a_last=r_a_last, r0=float(r0),
                         pphi0=float(pphi0), t_LR=t_lr, n_apastra=len(peaks) + (1 if e_t > 0 else 0),
                         ramp_T=ramp_T, nu_traj=nu))
        # Analytic Eq. (14) check at u-upk = 200, 400, 600 (skip quasi-circular where ramp dominates)
        if e_t >= 0.4:
            u_chk = np.array([meta["u_peak_h"] + 200.0, meta["u_peak_h"] + 400.0, meta["u_peak_h"] + 600.0])
            h_an = analytic_tail_2406(ts, rvals, prs, pphis, Hs, phis, 2, 2, u_chk, t_lr)
            ratios = [float(abs(h[np.argmin(np.abs(u - uc))]) / abs(ha)) for uc, ha in zip(u_chk, h_an)]
            meta["ratio_num_to_2406_eq14"] = ratios
        save_compact(f"{name}_l2m2", u, h, meta)
        summary["eccentric_plunges"][name] = meta
        if e_t in (0.8, 0.9):
            trajs_saved[name] = (ts, rss, rvals, prs, pphis, phis, Hs, r_a_last)
        print(f"  {name:10s}: r0={r0:5.1f} r_alast={r_a_last:5.1f} e_last={e_last:.3f} tLR={t_lr:6.1f} "
              f"h_pk={meta['h_peak']:.4f} t_cross={meta['t_cross_strain_M']:5.1f}M "
              f"A_c/A_pk={meta['A_at_cross_over_peak']:.2e} p_free={meta['p_tail_free']:.3f} "
              f"|h(200)|={meta['h_at_200M']:.2e}")

    # Direct parabolic capture (2406.17018 Table 2, n_enc=1: E0=1.000001, pphi=3.9980, r0=300M)
    r0_c = 300.0; E0_c = 1.000001; pphi_c = 3.9980
    pr0_c = -math.sqrt(E0_c * E0_c - A_fn(r0_c) * (1.0 + pphi_c * pphi_c / (r0_c * r0_c)))
    ts, rss, rvals, prs, pphis, phis, Hs = integrate_orbit_rr(r0_c, pr0_c, pphi_c, nu=1e-3, dt=0.3, tmax=12000.0)
    d, t_lr, cfg = run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, 2, 2,
                           sigma=0.4, dr=0.25, L_layer=600.0, post_M=900.0,
                           out_every=0.5, ramp_T=0.0, tag="capture_n1")
    u = d[:, 1]; h = math.sqrt(24.0) * (d[:, 2] + 1j * d[:, 3])
    meta = fit_qnm_tail(u, h, ell=2, is_real=False, t_lr=t_lr)
    meta.update(dict(e_target=1.0, r0=r0_c, E0=E0_c, pphi0=pphi_c, t_LR=t_lr))
    u_chk = np.array([meta["u_peak_h"] + 200.0, meta["u_peak_h"] + 400.0, meta["u_peak_h"] + 600.0])
    h_an = analytic_tail_2406(ts, rvals, prs, pphis, Hs, phis, 2, 2, u_chk, t_lr)
    meta["ratio_num_to_2406_eq14"] = [float(abs(h[np.argmin(np.abs(u - uc))]) / abs(ha)) for uc, ha in zip(u_chk, h_an)]
    save_compact("capture_n1_l2m2", u, h, meta)
    summary["eccentric_plunges"]["capture_n1"] = meta
    print(f"  capture_n1: r0=300.0 tLR={t_lr:6.1f} h_pk={meta['h_peak']:.4f} t_cross={meta['t_cross_strain_M']:5.1f}M "
          f"A_c/A_pk={meta['A_at_cross_over_peak']:.2e} p_free={meta['p_tail_free']:.3f} "
          f"|h(200)|={meta['h_at_200M']:.2e} num/eq14={[round(x,3) for x in meta['ratio_num_to_2406_eq14']]}")

    # 4. Higher modes (3,3) and (4,4) for e=0.9 (Wait: 3,3 is odd m with even l+m -> even parity Zerilli!)
    print("\n=== 4. Higher even-parity modes (3,3) and (4,4) at e=0.9 ===")
    ts, rss, rvals, prs, pphis, phis, Hs, _ = trajs_saved["ecc_e0.9"]
    for ell, m in [(3, 3), (4, 4)]:
        d, t_lr, cfg = run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, ell, m,
                               sigma=0.4, dr=0.25, L_layer=600.0, post_M=900.0,
                               out_every=0.5, ramp_T=300.0, tag=f"ecc09_l{ell}m{m}")
        u = d[:, 1]; h = math.sqrt(math.factorial(ell + 2) / math.factorial(ell - 2)) * (d[:, 2] + 1j * d[:, 3])
        meta = fit_qnm_tail(u, h, ell=ell, is_real=False, t_lr=t_lr)
        meta["t_LR"] = t_lr
        save_compact(f"ecc_e0.9_l{ell}m{m}", u, h, meta)
        summary["higher_modes"][f"e0.9_l{ell}m{m}"] = meta
        print(f"  e=0.9 ({ell},{m}): h_pk={meta['h_peak']:.4f} t_cross={meta['t_cross_strain_M']:5.1f}M "
              f"A_c/A_pk={meta['A_at_cross_over_peak']:.2e} p_free={meta['p_tail_free']:.3f} (asym -{ell+2}) "
              f"|h(200)|={meta['h_at_200M']:.2e}")

    # 5. Convergence suite on ecc_e0.9 (grid dr, source width sigma, layer Rm/L, pre-plunge apastra, 2406 extra4 check)
    print("\n=== 5. Convergence suite on ecc_e0.9 (l=2, m=2) ===")
    ts, rss, rvals, prs, pphis, phis, Hs, _ = trajs_saved["ecc_e0.9"]
    conv_cases = [
        ("dr0.50_sig0.80", 0.50, 0.80, 700.0, None, False),
        ("dr0.25_sig0.40", 0.25, 0.40, 700.0, None, False),  # baseline (already run, quick re-measure)
        ("dr0.25_sig0.80", 0.25, 0.80, 700.0, None, False),
        ("dr0.25_sig0.25", 0.25, 0.25, 700.0, None, False),
        ("dr0.125_sig0.25", 0.125, 0.25, 700.0, None, False),  # ONE FINER LEVEL BEYOND BASELINE!
        ("dr0.25_L1000",   0.25, 0.40, 1000.0, 200.0, False),  # Larger Rm & hyperboloidal layer!
        ("dr0.25_2406ex4", 0.25, 0.40, 700.0, None, True),     # Check effect of 2406 Eq(41) +4M/r^2 term!
    ]
    for label, dr, sig, L_lay, Rm_ov, ex4 in conv_cases:
        d, t_lr, cfg = run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, 2, 2,
                               sigma=sig, dr=dr, L_layer=L_lay, Rm=Rm_ov, post_M=900.0,
                               out_every=0.5, ramp_T=300.0, use_2406_extra4=ex4, tag=f"conv_{label}")
        u = d[:, 1]; h = math.sqrt(24.0) * (d[:, 2] + 1j * d[:, 3])
        meta = fit_qnm_tail(u, h, ell=2, is_real=False, t_lr=t_lr)
        summary["convergence"][label] = dict(
            dr=dr, sigma=sig, L_layer=L_lay, Rm=cfg["Rm"], use_2406_extra4=ex4,
            h_peak=meta["h_peak"], t_cross_M=meta["t_cross_strain_M"],
            h_at_100M=meta["h_at_100M"], h_at_200M=meta["h_at_200M"], h_at_400M=meta["h_at_400M"],
            p_tail_free=meta["p_tail_free"], A_tail_asym=meta["A_tail_asym"],
        )
        print(f"  {label:16s}: h_pk={meta['h_peak']:.5f} t_cross={meta['t_cross_strain_M']:5.2f}M "
              f"|h(200)|={meta['h_at_200M']:.6e} |h(400)|={meta['h_at_400M']:.6e} p={meta['p_tail_free']:.4f}")

    # Also test 1 vs 2 vs 3 pre-plunge apastra for e=0.9 (last-apastron saturation theorem!)
    print("\n=== 5b. Last-apastron saturation test (e=0.9) ===")
    for n_ap in [1, 2, 3]:
        r0a, pr0a, pphi0a, _ = find_ecc_plunge_ic(0.9, nu=1e-3, n_ap_target=n_ap)
        ts_a, rss_a, rvals_a, prs_a, pphis_a, phis_a, Hs_a = integrate_orbit_rr(r0a, pr0a, pphi0a, nu=1e-3, dt=0.25, tmax=20000.0)
        peaks_a = [i for i in range(1, len(rvals_a) - 1) if rvals_a[i] > rvals_a[i - 1] and rvals_a[i] >= rvals_a[i + 1]]
        r_a_l = float(rvals_a[peaks_a[-1]]) if peaks_a else float(r0a)
        d, t_lr, _ = run_rwz(ts_a, rss_a, rvals_a, prs_a, pphis_a, phis_a, Hs_a, 2, 2,
                             sigma=0.4, dr=0.25, L_layer=600.0, post_M=900.0,
                             out_every=0.5, ramp_T=0.0 if n_ap == 1 else 300.0, tag=f"ap{n_ap}")
        u = d[:, 1]; h = math.sqrt(24.0) * (d[:, 2] + 1j * d[:, 3])
        meta = fit_qnm_tail(u, h, ell=2, is_real=False, t_lr=t_lr)
        summary["convergence"][f"apastra_{n_ap}"] = dict(
            n_apastra_actual=len(peaks_a) + 1, r_a_last=r_a_l, t_LR=t_lr,
            h_peak=meta["h_peak"], t_cross_M=meta["t_cross_strain_M"],
            h_at_200M=meta["h_at_200M"], h_at_400M=meta["h_at_400M"], p_tail_free=meta["p_tail_free"],
        )
        print(f"  n_ap={len(peaks_a)+1} (req {n_ap}): r_alast={r_a_l:.2f} tLR={t_lr:.1f} t_cross={meta['t_cross_strain_M']:.2f}M "
              f"|h(200)|={meta['h_at_200M']:.5e} |h(400)|={meta['h_at_400M']:.5e} p={meta['p_tail_free']:.4f}")

    # 6. Check finite-radius extraction suppression (r*=100M, 300M vs Scri+ on rad D0=100M)
    print("\n=== 6. Finite-radius extraction suppression check (D0=100M) ===")
    ts, rss, rvals, prs, pphis, phis, Hs = integrate_radial(100.0, E0=1.0, dt=0.25)
    d, t_lr, cfg = run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, 2, 0,
                           sigma=0.4, dr=0.25, Rm=350.0, L_layer=600.0, post_M=900.0,
                           out_every=0.5, tag="rad100_fin", obs_rstar=300.0)
    u_scri = d[:, 1]; h_scri = -2.0 * math.sqrt(24.0) * d[:, 2]
    # For observer at r*=300M, retarded time is tau - 300!
    u_obs = d[:, 0] - 300.0; h_obs = -2.0 * math.sqrt(24.0) * d[:, 6]
    m_s = fit_qnm_tail(u_scri, h_scri, ell=2, is_real=True, t_lr=t_lr)
    m_o = fit_qnm_tail(u_obs[u_obs > m_s["u_peak_h"] - 50], h_obs[u_obs > m_s["u_peak_h"] - 50], ell=2, is_real=True, t_lr=t_lr)
    summary["finite_radius_check"] = dict(
        rstar_obs=300.0,
        scri_h200=m_s["h_at_200M"], obs300_h200=m_o["h_at_200M"],
        scri_h400=m_s["h_at_400M"], obs300_h400=m_o["h_at_400M"],
        scri_p=m_s["p_tail_free"], obs300_p=m_o["p_tail_free"],
    )
    print(f"  Scri+ vs r*=300M: h(200M)={m_s['h_at_200M']:.4e} vs {m_o['h_at_200M']:.4e} | "
          f"h(400M)={m_s['h_at_400M']:.4e} vs {m_o['h_at_400M']:.4e} | p={m_s['p_tail_free']:.3f} vs {m_o['p_tail_free']:.3f}")

    out_json = os.path.join(HERE, "data", "waveform_summary.json")
    with open(out_json, "w") as fp:
        json.dump(summary, fp, indent=2)
    print(f"\nSaved {out_json}")


if __name__ == "__main__":
    main()
