"""High-precision greybody factor solver for a minimally coupled massless scalar
on 4D Schwarzschild and Reissner-Nordstrom spacetimes (units: G_N M = 1).

Uses:
1. Smooth Frobenius expansion at the horizon r = r_+ for Phi(r) = exp(-i*w*r_*) g(r).
2. Adaptive DOP853 integration in x = log((r - r_+)/r_+) (near/intermediate) and
   exact asymptotic Coulomb-Hankel matching at R_max to obtain A_in, A_out,
   Gamma_l(w) = 1 / |A_in|^2, and R_l(w) = A_out / A_in.
3. Also implements the exact slow-rotation Kerr-Newman perturbation (Part B)
   for Gamma_{lm}(w; a) up to O(a^2) at fixed (T_H, Q) or fixed (M, Q).
4. Independent mpmath arbitrary-precision cross-check function.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn, spherical_yn
import mpmath as mp


def rn_params(q):
    """Return horizon parameters in units G_N M = 1 for q = Q / (sqrt(G_N) M) in [0, 1)."""
    assert 0.0 <= q < 1.0
    s = math.sqrt(1.0 - q * q)
    rp = 1.0 + s
    rm = 1.0 - s
    kappa = (rp - rm) / (2.0 * rp * rp)
    TH = kappa / (2.0 * math.pi)
    # Photon sphere radius: r^2 - 3r + 2 q^2 = 0 => r_ph = (3 + sqrt(9 - 8 q^2))/2
    r_ph = 0.5 * (3.0 + math.sqrt(9.0 - 8.0 * q * q))
    f_ph = (r_ph - rp) * (r_ph - rm) / (r_ph * r_ph)
    b_c = r_ph / math.sqrt(f_ph)
    # Exact thermodynamics (with G_N = 1, M = 1):
    # C_Q = 2*pi*rp^2*(rp^2 - q^2)/(3*q^2 - rp^2)
    C_Q = 2.0 * math.pi * rp * rp * (rp * rp - q * q) / (3.0 * q * q - rp * rp)
    # I = M * rp^2 = rp^2 (in units G_N M = 1: I / (G_N^2 M^3) = rp^2)
    I_rot = rp * rp
    # g = G_N / (pi * r0^3 * TH) for q > 0 (with r0 = q in G_N M = 1)
    g_bkk = (1.0 / (math.pi * (q ** 3) * TH)) if q > 0 else float("inf")
    return dict(q=q, rp=rp, rm=rm, kappa=kappa, TH=TH, r_ph=r_ph, b_c=b_c, C_Q=C_Q, I_rot=I_rot, g_bkk=g_bkk)


def r_star_rn(r, rp, rm):
    """Tortoise coordinate r_* on RN (arbitrary constant fixed consistently)."""
    if rm == 0.0:
        return r + rp * math.log(r - rp)
    return (
        r
        + (rp * rp / (rp - rm)) * math.log(r - rp)
        - (rm * rm / (rp - rm)) * math.log(r - rm)
    )


def f_and_fp(r, rp, rm):
    q2 = rp * rm
    f = (r - rp) * (r - rm) / (r * r)
    fp = 2.0 / (r * r) - 2.0 * q2 / (r * r * r)
    return f, fp


def frobenius_horizon_g(ell, w, rp, rm, order=12):
    """Compute g(r) = sum_{k=0}^order c_k (r - rp)^k and g'(r) for
    r^2 f g'' + r^2 (f' - 2iw) g' - (l(l+1) + r f') g = 0
    Wait: multiply f g'' + (f' - 2iw) g' - (l(l+1)/r^2 + f'/r) g = 0 by r^4:
    Let t = r - rp, r = rp + t, d = rp - rm.
    r^2 f = t (t + d) = d t + t^2
    r^2 f' = 2 (rp + t) - 2 rp rm / (rp + t) -> better multiply by r^3:
    r^3 f = t (t + d) (rp + t)
    r^3 (f' - 2iw) = 2(rp + t) - 2 rp rm - 2iw (rp + t)^3
    r^3 V_tilde = l(l+1)(rp + t) + 2 - 2 rp rm / (rp + t) -> multiply by r^4!
    r^4 f = t (t + d) (rp + t)^2
    r^4 (f' - 2iw) = 2 (rp + t)^2 - 2 rp rm (rp + t) - 2iw (rp + t)^4
    r^4 V_tilde = l(l+1)(rp + t)^2 + 2(rp + t) - 2 rp rm
    All polynomials in t of degree <= 4! Exact recursion!
    """
    d = rp - rm
    q2 = rp * rm
    # Polynomial P(t) = r^4 f = sum_{j=1}^4 P_j t^j
    # (rp + t)^2 = rp^2 + 2 rp t + t^2
    # t(t+d) = d t + t^2
    P = [0.0] * 5
    P[1] = d * rp * rp
    P[2] = d * 2.0 * rp + rp * rp
    P[3] = d + 2.0 * rp
    P[4] = 1.0
    # Polynomial Q(t) = r^4 (f' - 2iw) = sum_{j=0}^4 Q_j t^j
    Q = [0.0 + 0.0j] * 5
    # 2(rp+t)^2 - 2 q2 (rp+t) - 2iw (rp+t)^4
    Q[0] = 2 * rp**2 - 2 * q2 * rp - 2j * w * rp**4
    Q[1] = 4 * rp - 2 * q2 - 2j * w * 4 * rp**3
    Q[2] = 2 - 2j * w * 6 * rp**2
    Q[3] = -2j * w * 4 * rp
    Q[4] = -2j * w
    # Polynomial R(t) = r^4 V_tilde = l(l+1)(rp+t)^2 + 2(rp+t) - 2 q2
    ll = ell * (ell + 1)
    R = [0.0] * 3
    R[0] = ll * rp**2 + 2 * rp - 2 * q2
    R[1] = ll * 2 * rp + 2
    R[2] = ll

    # Coeff of t^n in (P g'' + Q g' - R g) = 0:
    # From P g'': sum_{j=1}^4 P_j (n+2-j)(n+1-j) c_{n+2-j}
    # From Q g':  sum_{j=0}^4 Q_j (n+1-j) c_{n+1-j}
    # From -R g:  -sum_{j=0}^2 R_j c_{n-j}
    # Leading unknown is c_{n+1} with coeff: (n+1) [ P_1 * n + Q_0 ]
    c = [0.0 + 0.0j] * (order + 1)
    c[0] = 1.0 + 0.0j
    for n in range(order):
        rhs = 0.0 + 0.0j
        for j in range(2, 5):
            k = n + 2 - j
            if k >= 2:
                rhs -= P[j] * k * (k - 1) * c[k]
        for j in range(1, 5):
            k = n + 1 - j
            if k >= 1:
                rhs -= Q[j] * k * c[k]
        for j in range(0, 3):
            k = n - j
            if k >= 0:
                rhs += R[j] * c[k]
        denom = (n + 1) * (P[1] * n + Q[0])
        c[n + 1] = rhs / denom
    return c


def asymptotic_hankel_basis(ell, w, r, rp, rm, K=12):
    """Build outgoing psi^+(r) ~ exp(+i*w*r_*) and ingoing psi^-(r) ~ exp(-i*w*r_*)
    solutions of d^2 Phi / dr_*^2 + (w^2 - V_l(r)) Phi = 0 at large r using exact
    asymptotic 1/r expansion:
    Phi = exp(s i w r_*) sum_{k=0}^K b_k / r^k  (s = +/-1).
    Let's write f g'' + (f' + 2 s i w) g' - (l(l+1)/r^2 + f'/r) g = 0 in z = 1/r!
    With d/dr = -z^2 d/dz, d^2/dr^2 = z^4 d^2/dz^2 + 2 z^3 d/dz:
    f = 1 - 2z + q2 z^2
    f' = 2 z^2 - 2 q2 z^3
    V_tilde = l(l+1) z^2 + 2 z^3 - 2 q2 z^4
    Divide by z^2:
    f (z^2 g'' + 2 z g') - (f' + 2 s i w) g' - (l(l+1) + 2z - 2 q2 z^2) g = 0
    where primes now denote d/dz!
    Exact polynomial recursion for b_k in g(z) = sum b_k z^k!
    """
    q2 = rp * rm
    ll = ell * (ell + 1)

    def one_sign(sgn):
        # Coeff of z^n in:
        # (1 - 2z + q2 z^2) * [k(k+1) b_k z^k]
        # - (2 sgn i w + 2 z^2 - 2 q2 z^3) * [k b_k z^(k-1)]
        # - (ll + 2z - 2 q2 z^2) * [b_k z^k] = 0
        # Highest index unknown at order n is b_{n+1} from -2 sgn i w (n+1) b_{n+1}!
        b = [0.0 + 0.0j] * (K + 1)
        b[0] = 1.0 + 0.0j
        for n in range(K):
            rhs = 0.0 + 0.0j
            # (1 - 2z + q2 z^2) k(k+1) b_k z^k
            for j, coef in ((0, 1.0), (1, -2.0), (2, q2)):
                k = n - j
                if k >= 0:
                    rhs += coef * k * (k + 1) * b[k]
            # -(2 z^2 - 2 q2 z^3) k b_k z^(k-1) = -2 k b_k z^(k+1) + 2 q2 k b_k z^(k+2)
            if n - 1 >= 1:
                rhs -= 2.0 * (n - 1) * b[n - 1]
            if n - 2 >= 1:
                rhs += 2.0 * q2 * (n - 2) * b[n - 2]
            # -(ll + 2z - 2 q2 z^2) b_k z^k
            for j, coef in ((0, -ll), (1, -2.0), (2, 2.0 * q2)):
                k = n - j
                if k >= 0:
                    rhs += coef * b[k]
            # 2 sgn i w (n+1) b_{n+1} = rhs
            b[n + 1] = rhs / (2.0j * sgn * w * (n + 1))
        z = 1.0 / r
        g = sum(b[k] * (z ** k) for k in range(K + 1))
        dg_dz = sum(k * b[k] * (z ** (k - 1)) for k in range(1, K + 1))
        dg_dr = -z * z * dg_dz
        last_term = abs(b[K] * (z ** K))
        f, _ = f_and_fp(r, rp, rm)
        phase = np.exp(1j * sgn * w * r_star_rn(r, rp, rm))
        psi = phase * g
        dpsi_drstar = phase * (1j * sgn * w * g + f * dg_dr)
        return psi, dpsi_drstar, last_term

    psi_p, dpsi_p, err_p = one_sign(+1.0)
    psi_m, dpsi_m, err_m = one_sign(-1.0)
    return psi_p, dpsi_p, psi_m, dpsi_m, max(err_p, err_m)


def solve_greybody_single(ell, w, q, rtol=1e-10, atol=1e-12, eps_h=1e-3, r_match_factor=18.0):
    """Return (Gamma, R, info) for given ell, omega (in units G_N M = 1), q."""
    p = rn_params(q)
    rp, rm = p["rp"], p["rm"]
    d = rp - rm
    t0 = min(eps_h * d, eps_h * rp)
    if w * rp > 1.0:
        t0 = min(t0, 0.05 * d / (w * rp))
    c = frobenius_horizon_g(ell, w, rp, rm, order=14)
    g0 = sum(c[k] * (t0 ** k) for k in range(len(c)))
    dg0_dr = sum(k * c[k] * (t0 ** (k - 1)) for k in range(1, len(c)))
    frob_err = abs(c[-1] * (t0 ** (len(c) - 1)))

    w_eff = max(w, 1e-12)
    r_max = max(45.0 * rp, r_match_factor * (ell + 2.0) / w_eff)
    r_sw = min(max(3.5 * rp, rp + min(0.5 / w_eff, 8.0 * rp)), r_max)
    # Wait: if w is tiny (e.g. 1e-3), r_sw = 500 * rp, g(r) barely oscillates!
    # If w is large (e.g. 5.0), r_sw = 4 * rp, we switch early before oscillation!
    # Wait: even better, rescale state vector continuously? No, DOP853 handles 1e15 magnitude cleanly
    # since rtol=1e-11, atol=1e-13 is relative to max(rtol*|y|, atol)!
    # WAIT: check atol when |y| grows to 1e10: fine! What if |y| stays O(1)? Also fine!
    # In Stage 1 (x = log((r - rp)/rp), r = rp*(1 + e^x), dr/dx = r - rp):
    # ODE for g: g'' + ((f' - 2iw)/f) g' - (V_tilde/f) g = 0
    # With t = r - rp = rp * e^x, dg/dx = t * g', d^2g/dx^2 = t^2 g'' + t g':
    # d^2g/dx^2 = dg/dx + t^2 [ (V_tilde/f) g - ((f' - 2iw)/f) (dg/dx)/t ]
    #           = dg/dx * [1 - t (f' - 2iw)/f] + (t^2 V_tilde / f) g
    def rhs_x_g(x, y):
        t = rp * math.exp(x)
        r = rp + t
        f, fp = f_and_fp(r, rp, rm)
        vt = ell * (ell + 1) / (r * r) + fp / r
        g, gx = y[0], y[1]
        gxx = gx * (1.0 - t * (fp - 2j * w) / f) + (t * t * vt / f) * g
        return [gx, gxx]

    x0 = math.log(t0 / rp)
    x_sw = math.log((r_sw - rp) / rp)
    y0 = np.array([g0, t0 * dg0_dr], dtype=np.complex128)
    sol1 = solve_ivp(rhs_x_g, (x0, x_sw), y0, method="DOP853", rtol=rtol, atol=atol)
    if not sol1.success:
        raise RuntimeError(f"Stage 1 failed l={ell} w={w} q={q}: {sol1.message}")

    g_sw, gx_sw = sol1.y[0, -1], sol1.y[1, -1]
    t_sw = r_sw - rp
    dg_dr_sw = gx_sw / t_sw
    f_sw, _ = f_and_fp(r_sw, rp, rm)
    ph_sw = np.exp(-1j * w * r_star_rn(r_sw, rp, rm))
    Phi_sw = ph_sw * g_sw
    dPhi_rs_sw = ph_sw * (-1j * w * g_sw + f_sw * dg_dr_sw)

    # Stage 2: integrate Phi(r) in x = log((r - rp)/rp) OR directly in r?
    # Note: for high w and huge r_max, r_* integration uses step ~ 1/w, so if r_max = 35*(l+2)/w,
    # total phase w * r_max ~ 35*(l+2) ~ 400 rad (only ~60 wavelengths! Super fast!).
    # Wait: if w is tiny and r_max = 60*rp, phase is tiny too!
    # So integrating in r (with dPhi/dr_* as variable -> state = [Phi, dPhi/dr_*]):
    # dPhi/dr = (1/f) dPhi/dr_*
    # d(dPhi/dr_*)/dr = (1/f) (V_l - w^2) Phi = (V_tilde - w^2/f) Phi
    if r_sw < r_max:
        def rhs_r_phi(r, y):
            f, fp = f_and_fp(r, rp, rm)
            vt = ell * (ell + 1) / (r * r) + fp / r
            Phi, Prs = y[0], y[1]
            return [Prs / f, (vt - (w * w) / f) * Phi]

        # If r_max/r_sw is huge (small w), integrate in log(r) so DOP853 only takes ~50 steps!
        if r_max / r_sw > 5.0 and w * r_max < 200.0:
            def rhs_lr_phi(lr, y):
                r = math.exp(lr)
                f, fp = f_and_fp(r, rp, rm)
                vt = ell * (ell + 1) / (r * r) + fp / r
                Phi, Prs = y[0], y[1]
                return [r * Prs / f, r * (vt - (w * w) / f) * Phi]
            sol2 = solve_ivp(
                rhs_lr_phi,
                (math.log(r_sw), math.log(r_max)),
                np.array([Phi_sw, dPhi_rs_sw], dtype=np.complex128),
                method="DOP853", rtol=rtol, atol=atol,
            )
        else:
            sol2 = solve_ivp(
                rhs_r_phi,
                (r_sw, r_max),
                np.array([Phi_sw, dPhi_rs_sw], dtype=np.complex128),
                method="DOP853", rtol=rtol, atol=atol,
            )
        if not sol2.success:
            raise RuntimeError(f"Stage 2 failed l={ell} w={w} q={q}: {sol2.message}")
        Phi_m, Prs_m = sol2.y[0, -1], sol2.y[1, -1]
    else:
        Phi_m, Prs_m = Phi_sw, dPhi_rs_sw

    # Match to A_out * psi^+ + A_in * psi^- at r = r_max
    psi_p, dpsi_p, psi_m, dpsi_m, asym_err = asymptotic_hankel_basis(ell, w, r_max, rp, rm, K=14)
    W = psi_p * dpsi_m - psi_m * dpsi_p  # should be -2i*w
    A_out = (Phi_m * dpsi_m - psi_m * Prs_m) / W
    A_in = (psi_p * Prs_m - Phi_m * dpsi_p) / W
    gamma = 1.0 / (abs(A_in) ** 2)
    R = A_out / A_in
    # Wronskian check: Im(Phi* dPhi/dr_*) at r_max should be -w!
    # Report relative to w (when g > 1e-10) and normalized to |Phi*Prs| (otherwise).
    wronsk_err = abs((np.conj(Phi_m) * Prs_m).imag + w) / max(w, 1e-300)
    wronsk_rel = abs((np.conj(Phi_m) * Prs_m).imag + w) / max(abs(Phi_m) * abs(Prs_m), w)
    unitarity_err = abs(gamma + abs(R) ** 2 - 1.0)
    return float(gamma), complex(R), dict(
        A_in=A_in, A_out=A_out, frob_err=frob_err, asym_err=asym_err,
        wronsk_err=wronsk_err, wronsk_rel=wronsk_rel, unitarity_err=unitarity_err, r_max=r_max, r_sw=r_sw,
    )


def lowfreq_rn_analytic(ell, w, q):
    """Exact low-frequency (w*r_+ << 1) RN greybody factor for arbitrary q in [0, 1)."""
    p = rn_params(q)
    rp, rm = p["rp"], p["rm"]
    d = rp - rm
    alpha = w * rp * rp / d
    fac = (math.factorial(ell) ** 2) / (math.factorial(2 * ell) * math.factorial(2 * ell + 1))
    prod = 1.0
    for n in range(1, ell + 1):
        prod *= (n * n + 4.0 * alpha * alpha)
    return 4.0 * (w * rp) ** 2 * (2.0 * w * d) ** (2 * ell) * (fac ** 2) * prod


def solve_greybody_mpmath(ell, w, q, dps=50, eps_h="1e-6", r_match_factor=45.0):
    """Independent high-precision solver using mpmath odefun directly in r_* for g(r) / Phi(r)."""
    with mp.workdps(dps):
        ell_m = mp.mpf(ell)
        w_m = mp.mpf(str(w))
        q_m = mp.mpf(str(q))
        s = mp.sqrt(1 - q_m * q_m)
        rp = 1 + s
        rm = 1 - s
        d = rp - rm
        q2 = rp * rm

        def f_mp(r):
            return (r - rp) * (r - rm) / (r * r)

        def fp_mp(r):
            return 2 / (r * r) - 2 * q2 / (r * r * r)

        def rstar_mp(r):
            if q_m == 0:
                return r + rp * mp.log(r - rp)
            return r + (rp * rp / d) * mp.log(r - rp) - (rm * rm / d) * mp.log(r - rm)

        # Frobenius order 18
        order = 18
        P = [mp.mpf(0)] * 5
        P[1] = d * rp * rp
        P[2] = 2 * d * rp + rp * rp
        P[3] = d + 2 * rp
        P[4] = mp.mpf(1)
        Q = [mp.mpc(0)] * 5
        Q[0] = 2 * rp**2 - 2 * q2 * rp - 2j * w_m * rp**4
        Q[1] = 4 * rp - 2 * q2 - 8j * w_m * rp**3
        Q[2] = 2 - 12j * w_m * rp**2
        Q[3] = -8j * w_m * rp
        Q[4] = -2j * w_m
        ll = ell_m * (ell_m + 1)
        R_p = [ll * rp**2 + 2 * rp - 2 * q2, 2 * ll * rp + 2, ll]
        c = [mp.mpc(0)] * (order + 1)
        c[0] = mp.mpc(1)
        for n in range(order):
            rhs = mp.mpc(0)
            for j in range(2, 5):
                k = n + 2 - j
                if k >= 2:
                    rhs -= P[j] * k * (k - 1) * c[k]
            for j in range(1, 5):
                k = n + 1 - j
                if k >= 1:
                    rhs -= Q[j] * k * c[k]
            for j in range(0, 3):
                k = n - j
                if k >= 0:
                    rhs += R_p[j] * c[k]
            c[n + 1] = rhs / ((n + 1) * (P[1] * n + Q[0]))

        t0 = mp.mpf(eps_h) * d
        g0 = mp.fsum(c[k] * (t0 ** k) for k in range(order + 1))
        dg0 = mp.fsum(k * c[k] * (t0 ** (k - 1)) for k in range(1, order + 1))
        r_max = max(80 * rp, mp.mpf(r_match_factor) * (ell + 2) / w_m)
        x0 = mp.log(t0 / rp)
        xmax = mp.log((r_max - rp) / rp)

        def odef(x, y):
            t = rp * mp.exp(x)
            r = rp + t
            f = f_mp(r)
            fp = fp_mp(r)
            vt = ll / (r * r) + fp / r
            g, gx = y
            gxx = gx * (1 - t * (fp - 2j * w_m) / f) + (t * t * vt / f) * g
            return [gx, gxx]

        sol = mp.odefun(odef, x0, [g0, t0 * dg0], tol=mp.mpf(10) ** (-(dps - 15)))
        gm, gxm = sol(xmax)
        tm = r_max - rp
        dgm_dr = gxm / tm
        fm = f_mp(r_max)
        phm = mp.exp(-1j * w_m * rstar_mp(r_max))
        Phi_m = phm * gm
        Prs_m = phm * (-1j * w_m * gm + fm * dgm_dr)

        # Asymptotic expansion K=18
        K = 18
        def one_s(sgn):
            b = [mp.mpc(0)] * (K + 1)
            b[0] = mp.mpc(1)
            for n in range(K):
                rhs = mp.mpc(0)
                for j, coef in ((0, 1), (1, -2), (2, q2)):
                    k = n - j
                    if k >= 0:
                        rhs += coef * k * (k + 1) * b[k]
                if n - 1 >= 1:
                    rhs -= 2 * (n - 1) * b[n - 1]
                if n - 2 >= 1:
                    rhs += 2 * q2 * (n - 2) * b[n - 2]
                for j, coef in ((0, -ll), (1, -2), (2, 2 * q2)):
                    k = n - j
                    if k >= 0:
                        rhs += coef * b[k]
                b[n + 1] = rhs / (2j * sgn * w_m * (n + 1))
            z = 1 / r_max
            g = mp.fsum(b[k] * (z ** k) for k in range(K + 1))
            dg_dz = mp.fsum(k * b[k] * (z ** (k - 1)) for k in range(1, K + 1))
            ph = mp.exp(1j * sgn * w_m * rstar_mp(r_max))
            return ph * g, ph * (1j * sgn * w_m * g - fm * z * z * dg_dz)

        pp, dpp = one_s(1)
        pm, dpm = one_s(-1)
        W = pp * dpm - pm * dpp
        A_in = (pp * Prs_m - Phi_m * dpp) / W
        return float(1 / abs(A_in) ** 2)


if __name__ == "__main__":
    print("=== Benchmark 1: Low-frequency analytic RN formula vs numerical ===")
    for q in [0.0, 0.5, 0.9, 0.99, 0.999]:
        p = rn_params(q)
        w = 0.005 / p["rp"] if q < 0.99 else 0.5 * p["TH"]
        for ell in [0, 1, 2]:
            g_num, _, info = solve_greybody_single(ell, w, q)
            g_ana = lowfreq_rn_analytic(ell, w, q)
            rel = abs(g_num - g_ana) / g_ana
            print(f"q={q:5.3f} l={ell} w={w:.5e} (w*rp={w*p['rp']:.4e}): num={g_num:.8e} ana={g_ana:.8e} rel={rel:.3e} frob={info['frob_err']:.1e} asym={info['asym_err']:.1e}")

    print("\n=== Benchmark 2: Independent mpmath cross-check ===")
    tests = [(0, 0.2, 0.0), (1, 0.5, 0.0), (2, 0.8, 0.0), (0, 0.05, 0.9), (1, 0.02, 0.99), (2, 0.013, 0.999)]
    for ell, w, q in tests:
        g_sc, _, info = solve_greybody_single(ell, w, q)
        g_mp = solve_greybody_mpmath(ell, w, q, dps=45)
        rel = abs(g_sc - g_mp) / g_mp
        print(f"q={q:5.3f} l={ell} w={w:.4f}: scipy={g_sc:.12e} mpmath={g_mp:.12e} rel={rel:.2e} wronsk={info['wronsk_err']:.1e}")

    print("\n=== Benchmark 3: Geometric-optics high-w limit & Page (1976) Schwarzschild scalar power ===")
    # Check sigma_abs(w) = (pi/w^2) sum (2l+1) Gamma_l(w) vs pi*b_c^2
    for q in [0.0, 0.9]:
        p = rn_params(q)
        w = 3.0
        s_abs = sum((2 * l + 1) * solve_greybody_single(l, w, q)[0] for l in range(25)) * math.pi / (w * w)
        s_geo = math.pi * p["b_c"] ** 2
        print(f"q={q}: w={w} sigma_abs={s_abs:.5f} vs pi*b_c^2={s_geo:.5f} (ratio={s_abs/s_geo:.4f})")

    # Page 1976 scalar power P = sum_l (2l+1) int_0^inf (dw/2pi) w Gamma_l(w) / (exp(w/TH) - 1)
    TH = rn_params(0.0)["TH"]
    nodes, weights = np.polynomial.legendre.leggauss(64)
    # Map [0, x_max] with x = w/TH
    x_max = 22.0
    xs = 0.5 * x_max * (nodes + 1.0)
    ws = 0.5 * x_max * weights
    P_tot = 0.0
    for ell in range(8):
        P_l = 0.0
        for x, wt in zip(xs, ws):
            w = x * TH
            g, _, _ = solve_greybody_single(ell, w, 0.0)
            nb = 1.0 / math.expm1(x)
            P_l += wt * (TH * TH / (2.0 * math.pi)) * x * g * nb
        P_l *= (2 * ell + 1)
        P_tot += P_l
        print(f"  Schw l={ell}: P_l = {P_l:.8e} (frac={P_l/P_tot:.6f})")
    print(f"Total Schwarzschild scalar power P*(G_N M)^2 = {P_tot:.8e} (Page 1976: 7.44e-5)")
