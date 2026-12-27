#!/usr/bin/env python3
"""Generate Schwarzschild test-particle RWZ waveforms and numerical controls.

Input initial conditions in data/orbits.json are frozen at the posted values
to isolate the source change. No output waveform is read back as a cache.
"""
from tail_fit import extract_clean_tail
import json
import math
import os
import subprocess
import numpy as np
from scipy.optimize import least_squares
from scipy.special import sph_harm_y

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data", "waveforms")
TMP_DIR = os.environ.get("TMPDIR", os.path.join(HERE, ".tmp"))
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


def zerilli_FG(r, prstar, pphi, Hhat, ell, m, phi, mu=1.0, source="martel"):
    """Even-parity point source, M=1, equatorial orbit.

    Martel gr-qc/0311017 (1.1), (1.2), (A6), with the code field
    Psi = psi_ZM / 2 and the wave equation solved for +d_t^2 Psi.
    Thus f = -G_M/2 and g = -F_M/2 multiply delta_r and delta'_r.
    Return the two *particle-only* coefficients in r*, then f, g and
    partial_r g (E, L, phi held fixed). 'posted' is for comparisons only.
    """
    A = 1.0 - 2.0 / r
    Ap = 2.0 / (r * r)
    lam = ell * (ell + 1.0)
    n = (lam - 2.0) / 2.0
    La = n + 3.0 / r
    Yst = np.conj(Y_lm_eq(ell, m, phi))
    L, E = pphi, Hhat
    # Same delta_prime coefficient in the two implementations.
    g = -4.0 * math.pi * mu * Yst * A**3 * (1.0 + (L/r)**2) / ((n+1.0)*La*E)
    dg_dr = g * (3.0*Ap/A - 2.0*L**2/(r*(L**2 + r**2)) + 3.0/(r*r*La))
    if source == "martel":
        a = (8*math.pi/(n+1)) * A**2/(r*La**2) * (
            6*E/r - La/E * (n+1 - 3/r + (L/r)**2 * (n+3 - 7/r)))
        b = (16*math.pi/(n+1)) * (L/E) * A**2/(r**2*La) * prstar
        c = (8*math.pi/(n+1)) * (L**2/E) * A**3/(r**3*La)
        d = -32*math.pi/(lam*(lam-2)) * (L**2/E) * A**2/r**3
        # Z_phi* = -im Y*, U_phiphi* = Y*, V_phiphi* = (lam/2 - m^2) Y*
        f = -0.5 * mu * Yst * (a - 1j*m*b + c + (lam/2 - m*m)*d)
    elif source == "posted":
        denom_r = r * (lam - 2.0) + 6.0
        pref = -16.0 * math.pi * mu * Yst / (Hhat * lam)
        br = (-2.0j*m*prstar*pphi + 3.0*(1.0 + 4.0*Hhat*Hhat*r/denom_r)
              - 0.5*r*lam + (pphi*pphi/(r*r*(lam-2.0))) * (
                  r*(lam-2.0)*(m*m-lam-1.0) + 2.0*(3.0*m*m-lam-5.0)))
        f = pref * A**2 * br / (r*denom_r)
    else:
        raise ValueError(source)
    F = (f - dg_dr + g * Ap / A) / A
    G = g / (A * A)
    return F, G, f, g, dg_dr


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
    with radial regularization and a taper from r=2.6M to 2.05M.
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
            source="martel", tag="tmp", obs_rstar=None, rmin_override=None):
    src_path = os.path.join(TMP_DIR, f"src_{tag}.txt")
    wf_path = os.path.join(TMP_DIR, f"wf_{tag}.txt")
    with open(src_path, "w") as fp:
        for i in range(len(ts)):
            w = 1.0
            if ramp_T > 0.0 and ts[i] < ramp_T:
                x = ts[i] / ramp_T
                w = x * x * x * (10.0 + x * (-15.0 + 6.0 * x))
            F, G, _, _, _ = zerilli_FG(rvals[i], prs[i], pphis[i], Hs[i], ell, m, phis[i],
                                       mu=1.0, source=source)
            F *= w; G *= w
            fp.write(f"{ts[i]:.6f} {rss[i]:.10f} {F.real:.14e} {F.imag:.14e} {G.real:.14e} {G.imag:.14e}\n")

    t_lr = float(ts[np.argmin(np.abs(rvals - 3.0))])
    if Rm is None:
        Rm = max(80.0, math.ceil(np.max(rss) / 20.0) * 20.0 + 30.0)
    S = Rm + L_layer
    tmax = t_lr + S + post_M
    # Place inner boundary rmin strictly out of causal contact with Scri+ up to u = t_lr + post_M
    # Allow an inner-boundary round trip longer than the requested retarded time.
    rmin = rmin_override if rmin_override is not None else -max(800.0, math.ceil((t_lr + post_M) * 0.55 / 100.0) * 100.0)
    cmd = [RWZ_BIN, "src", str(ell), "0", src_path, f"{sigma:.4f}", f"{cfl:.4f}", f"{dr:.4f}",
           f"{rmin:.1f}", f"{Rm:.1f}", f"{S:.1f}", f"{tmax:.1f}", wf_path, f"{out_every:.4f}"]
    if obs_rstar is not None:
        cmd.append(f"{obs_rstar:.1f}")
    subprocess.run(cmd, check=True)
    d = np.loadtxt(wf_path)
    os.remove(src_path)
    os.remove(wf_path)
    return d, t_lr, dict(source=source, Rm=Rm, S=S, rmin=rmin, dr=dr, sigma=sigma, L_layer=L_layer, tmax=tmax)


def fit_qnm_tail(u, h, ell=2, is_real=False, t_lr=None):
    """Peak relative to the light-ring crossing, excluding turn-on transients."""
    hd = np.gradient(h,u)
    m = np.flatnonzero((u >= t_lr-30.) & (u <= t_lr+60.))
    i = m[np.argmax(np.abs(h[m]))]
    j = m[np.argmax(np.abs(hd[m]))]
    du = u-u[i]
    tp = extract_clean_tail(du,h,is_real,ell)
    return dict(u_peak_h=float(u[i]), u_peak_hd=float(u[j]), h_peak=float(abs(h[i])),
                hdot_peak=float(abs(hd[j])), t_cross_strain_M=tp['t_cross'],
                t_cross_news_M=tp['t_cross_news_from_hpeak']+float(u[i]-u[j]),
                p_tail_free=tp['p_t'], c_tail_free=tp['c_t'], A200=tp['A200'],
                phi_t=tp['phi_t'], Aq15=tp['Aq15'], pq15=tp['pq15'],
                A_at_cross_over_peak=tp['A_cross_over_peak'],
                **{f'h_at_{t}M':float(abs(h[np.argmin(abs(du-t))])) for t in [100,200,400,600]})


def save_compact(name, u, h, meta):
    """Save post-peak (and pre-peak [-150, max]) waveform compactly."""
    u_pk = meta["u_peak_h"]
    m = (u >= u_pk - 150.0) & (u <= u_pk + 950.0)
    np.savez_compressed(os.path.join(DATA_DIR, f"{name}.npz"),
                        du=u[m] - u_pk, h=h[m], u_peak_h=u_pk, u_peak_hd=meta["u_peak_hd"], source="martel_A6")


def main():
    # Ensure rwz_hyp is compiled
    src_c = os.path.join(HERE, "rwz_hyp.c")
    if not os.path.exists(RWZ_BIN) or os.path.getmtime(src_c) > os.path.getmtime(RWZ_BIN):
        subprocess.run(["gcc", "-O3", "-march=native", "-ffp-contract=off", src_c, "-lm", "-o", RWZ_BIN], check=True)

    summary = {"free_wave_tests": {}, "radial_infalls": {}, "eccentric_plunges": {},
               "higher_modes": {}, "convergence": {"file": "results/source_checks.json"},
               "source": "Martel gr-qc/0311017 Eq. A6"}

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
        os.remove(wf)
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
        meta["configuration"] = cfg
        save_compact(f"rad_D{int(D0)}_l2m0", u, h, meta)
        summary["radial_infalls"][f"D{int(D0)}"] = meta
        print(f"  D0={D0:5.0f}: E_rad={E_rad:.5f}, h_pk={meta['h_peak']:.4f}, hd_pk={meta['hdot_peak']:.4f}, "
              f"t_cross(h)={meta['t_cross_strain_M']:.1f}M, t_cross(hdot)={meta['t_cross_news_M']:.1f}M, "
              f"p_free={meta['p_tail_free']:.3f}")

    # 3. Eccentric plunges + quasi-circular + direct capture (l=2, m=2)
    print("\n=== 3. Eccentric plunges, quasi-circular, and direct capture (l=2, m=2) ===")
    with open(os.path.join(HERE, "data", "orbits.json")) as fp:
        orbits = json.load(fp)
    trajs_saved = {}
    for name, spec in orbits.items():
        nu, e_t = spec["nu_traj"], spec["e_target"]
        r0, pr0, pphi0 = spec["r0"], 0., spec["pphi0"]
        ts, rss, rvals, prs, pphis, phis, Hs = integrate_orbit_rr(r0, pr0, pphi0, nu=nu, dt=0.25, tmax=20000.0)
        # Measure actual last apastron & periastron / eccentricity before plunge
        peaks = [i for i in range(1, len(rvals) - 1) if rvals[i] > rvals[i - 1] and rvals[i] >= rvals[i + 1]]
        mins = [i for i in range(1, len(rvals) - 1) if rvals[i] < rvals[i - 1] and rvals[i] <= rvals[i + 1]]
        r_a_last = float(rvals[peaks[-1]]) if peaks else float(r0)
        r_p_last = float(rvals[mins[-1]]) if mins else float(r0)
        e_last = (r_a_last - r_p_last) / (r_a_last + r_p_last) if (peaks and mins and r_a_last > r_p_last) else e_t
        ramp_T = spec["ramp_T"]
        # Use larger L_layer for clean tails up to 900M post-peak
        d, t_lr, cfg = run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, 2, 2,
                               sigma=0.2, dr=0.2, L_layer=700.0, post_M=950.0,
                               out_every=0.5, ramp_T=ramp_T, tag=name)
        u = d[:, 1]
        h = math.sqrt(24.0) * (d[:, 2] + 1j * d[:, 3])
        meta = fit_qnm_tail(u, h, ell=2, is_real=False, t_lr=t_lr)
        meta.update(dict(e_target=e_t, e_last=float(e_last), r_a_last=r_a_last, r0=float(r0),
                         pphi0=float(pphi0), t_LR=t_lr, n_apastra=len(peaks) + (1 if e_t > 0 else 0),
                         ramp_T=ramp_T, nu_traj=nu))
        meta["configuration"] = cfg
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
                           sigma=0.2, dr=0.2, L_layer=600.0, post_M=900.0,
                           out_every=0.5, ramp_T=0.0, tag="capture_n1")
    u = d[:, 1]; h = math.sqrt(24.0) * (d[:, 2] + 1j * d[:, 3])
    meta = fit_qnm_tail(u, h, ell=2, is_real=False, t_lr=t_lr)
    meta.update(dict(e_target=1.0, r0=r0_c, E0=E0_c, pphi0=pphi_c, t_LR=t_lr))
    meta["configuration"] = cfg
    save_compact("capture_n1_l2m2", u, h, meta)
    summary["eccentric_plunges"]["capture_n1"] = meta
    print(f"  capture_n1: r0=300.0 tLR={t_lr:6.1f} h_pk={meta['h_peak']:.4f} t_cross={meta['t_cross_strain_M']:5.1f}M "
          f"A_c/A_pk={meta['A_at_cross_over_peak']:.2e} p_free={meta['p_tail_free']:.3f} "
          f"|h(200)|={meta['h_at_200M']:.2e}")

    # 4. Both higher modes have even l+m and use the Zerilli equation.
    print("\n=== 4. Higher even-parity modes (3,3) and (4,4) at e=0.9 ===")
    ts, rss, rvals, prs, pphis, phis, Hs, _ = trajs_saved["ecc_e0.9"]
    for ell, m in [(3, 3), (4, 4)]:
        d, t_lr, cfg = run_rwz(ts, rss, rvals, prs, pphis, phis, Hs, ell, m,
                               sigma=0.2, dr=0.2, L_layer=600.0, post_M=900.0,
                               out_every=0.5, ramp_T=300.0, tag=f"ecc09_l{ell}m{m}")
        u = d[:, 1]; h = math.sqrt(math.factorial(ell + 2) / math.factorial(ell - 2)) * (d[:, 2] + 1j * d[:, 3])
        meta = fit_qnm_tail(u, h, ell=ell, is_real=False, t_lr=t_lr)
        meta["t_LR"] = t_lr
        meta["configuration"] = cfg
        save_compact(f"ecc_e0.9_l{ell}m{m}", u, h, meta)
        summary["higher_modes"][f"e0.9_l{ell}m{m}"] = meta
        print(f"  e=0.9 ({ell},{m}): h_pk={meta['h_peak']:.4f} t_cross={meta['t_cross_strain_M']:5.1f}M "
              f"A_c/A_pk={meta['A_at_cross_over_peak']:.2e} p_free={meta['p_tail_free']:.3f} (asym -{ell+2}) "
              f"|h(200)|={meta['h_at_200M']:.2e}")

    out_json = os.path.join(HERE, "data", "waveform_summary.json")
    with open(out_json, "w") as fp:
        json.dump(summary, fp, indent=2, allow_nan=False)
    print(f"Saved {out_json}")


if __name__ == "__main__":
    main()
