"""Model 1: Exact nondispersive (2+1)D draining-bathtub acoustic vortex.

Computes full complex multi-channel scattering amplitudes, 6x6 symplectic
Bogoliubov matrices, output covariance matrices, bipartite/tripartite
logarithmic negativity, Duan/Cauchy-Schwarz witnesses, critical temperatures,
and integrated emission/entanglement fluxes.

Units: c_s = hbar = k_B = 1. Default drain scale A = 1 (all results depend
only on omega*A, beta=B/A, T_env/T_H, eta, m).
"""
import json
import math
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import hankel1, hankel2, h1vp, h2vp, zeta


def omega_H(beta, A=1.0):
    return beta / A


def T_H(A=1.0):
    return 1.0 / (2.0 * math.pi * A)


def horizon_r_star(r, A=1.0):
    return r + 0.5 * A * math.log((r - A) / (r + A))


def horizon_frobenius(x, w, m, beta, n_terms=6):
    """Ingoing horizon Frobenius series u(r) = exp(-i*wtilde*r_*) * sum_{k=0}^n c_k x^k,
    where x = (r - A) / A, with A = 1.
    Uses ODE in x: f^2 u'' + f f' u' + [(w - m*beta/(1+x)^2)^2 - f*((m^2-1/4)/(1+x)^2 + 5/(4*(1+x)^4))] u = 0.
    For g(x) = u(x) * exp(+i*wtilde*r_*(x)), g' = (u' + i*wtilde/f * u) exp(...), so:
    f g'' + (f' - 2i*wtilde) g' + [(w - m*beta/(1+x)^2)^2 - wtilde^2]/f * g - V_pot(x) g = 0.
    Solve power series in x up to x^n_terms by direct polynomial algebra.
    """
    wt = w - m * beta
    # Multiply entire ODE by (1+x)^6 to clear all denominators cleanly:
    # f = x(2+x)/(1+x)^2, f' = 2/(1+x)^3
    # Let Q(x) = [(w*(1+x)^2 - m*beta)^2 - wt^2*(1+x)^4] / (x*(2+x))
    # Numerator N(x): set s = x, p(x) = (1+x)^2 = 1 + 2x + x^2
    # w*(1+x)^2 - m*beta = wt + w*(2x + x^2)
    # Square minus wt^2*(1+x)^4 = wt^2*(1-(1+x)^4) + 2*wt*w*(2x+x^2) + w^2*(2x+x^2)^2
    # Factor out x(2+x) = 2x + x^2:
    # 1 - (1+x)^4 = -x(2+x)(2 + 2x + x^2)  [check: 1 - (1+x)^2 = -x(2+x), 1+(1+x)^2 = 2+2x+x^2]
    # So Q_num = -wt^2*(2+2x+x^2) + 2*wt*w + w^2*(2x+x^2)
    # Q(x) = Q_num(x) / (1+x)^2 !  [wait: check factor of f: [(w-m*beta/(1+x)^2)^2 - wt^2]/f
    #   = [Q_num(x) * x(2+x) / (1+x)^4] / [x(2+x)/(1+x)^2] = Q_num(x)/(1+x)^2. Exact!]
    # Also V_pot(x) = ((m^2 - 1/4)/(1+x)^2 + 5/(4*(1+x)^4)).
    # Multiply ODE by (1+x)^4:
    # x(2+x)(1+x)^2 g'' + [2(1+x) - 2i*wt*(1+x)^4] g' + [(1+x)^2 Q_num(x) - (m^2-1/4)(1+x)^2 - 5/4] g = 0
    deg = n_terms + 6

    def poly_mul(a, b):
        res = np.zeros(deg, dtype=np.complex128)
        for i in range(min(len(a), deg)):
            if a[i] == 0:
                continue
            for j in range(min(len(b), deg - i)):
                res[i + j] += a[i] * b[j]
        return res

    def pad(arr):
        res = np.zeros(deg, dtype=np.complex128)
        n = min(len(arr), deg)
        res[:n] = arr[:n]
        return res

    one_p_x = pad([1.0, 1.0])
    p2 = poly_mul(one_p_x, one_p_x)
    p4 = poly_mul(p2, p2)
    x2px = pad([0.0, 2.0, 1.0])
    A2 = poly_mul(x2px, p2)       # coeff of g''
    A1 = 2.0 * one_p_x - 2.0j * wt * p4  # coeff of g'
    Q_num = -wt * wt * pad([2.0, 2.0, 1.0]) + pad([2.0 * wt * w]) + w * w * x2px
    A0 = poly_mul(p2, Q_num) - (m * m - 0.25) * p2
    A0[0] -= 1.25

    c = np.zeros(n_terms + 1, dtype=np.complex128)
    c[0] = 1.0
    # At order x^k (k = 0..n_terms-1), the coeff of c[k+1] is:
    # A2[1]*(k+1)*k + A1[0]*(k+1) = (k+1)*(2k + 2 - 2i*wt) = 2*(k+1)*(k + 1 - i*wt)
    for k in range(n_terms):
        rhs = 0.0j
        # sum from A2[j] * (k+1-j+1)*(k+1-j) * c[k+2-j] for j >= 2
        for j in range(2, min(k + 3, len(A2))):
            idx = k + 2 - j
            if 0 <= idx <= k:
                rhs -= A2[j] * idx * (idx - 1) * c[idx]
        for j in range(1, min(k + 2, len(A1))):
            idx = k + 1 - j
            if 0 <= idx <= k:
                rhs -= A1[j] * idx * c[idx]
        for j in range(0, min(k + 1, len(A0))):
            idx = k - j
            if 0 <= idx <= k:
                rhs -= A0[j] * c[idx]
        denom = A2[1] * (k + 1) * k + A1[0] * (k + 1)
        c[k + 1] = rhs / denom

    g = 0.0j
    gp = 0.0j
    xk = 1.0
    for k in range(n_terms + 1):
        g += c[k] * xk
        if k >= 1:
            gp += k * c[k] * (x ** (k - 1))
        xk *= x
    # u(r) = exp(-i*wt*r_*) g(x), so du/dr_* = exp(-i*wt*r_*) * (-i*wt*g + f*gp)
    r = 1.0 + x
    f = x * (2.0 + x) / (r * r)
    r_star = horizon_r_star(r, 1.0)
    phase = np.exp(-1.0j * wt * r_star)
    u = phase * g
    du_drstar = phase * (-1.0j * wt * g + f * gp)
    return u, du_drstar


def asympt_hankel_basis(r, w, m, beta, n_corr=3):
    """Build accurate outgoing (+) and ingoing (-) solutions as r -> inf
    for A = 1 using Hankel functions times a 1/r asymptotic series.
    ODE in r: f u'' + f' u' + (1/f)*(w - m*beta/r^2)^2 u - ((m^2-1/4)/r^2 + 5/(4r^4)) u = 0.
    For v = u/sqrt(r): v'' + (1/r)v' + (w^2 - m^2/r^2)v = O(r^-2 v) + O(r^-3 v').
    Exact factor in tortoise phase: u_pm = sqrt(r)*H_m^{(1,2)}(w*r) * exp(pm i*w*(r_*-r)) * S_pm(r).
    Equivalently expand u_pm(r) = exp(pm i*w*r_*) * sum_{k=0}^{K} a_k / r^k.
    """
    # Direct asymptotic expansion u_pm(r) = exp(pm i*w*r_*) * sum_{k=0}^K a_k / r^k
    # Substitute into u''(r_*) + U(r) u = 0 where d/dr_* = (1 - 1/r^2) d/dr:
    # Let p(r) = sum a_k r^{-k}, p' = sum (-k) a_k r^{-k-1},
    # (d^2/dr_*^2 + U)(e^{s i w r_*} p) = e^{s i w r_*} [f^2 p'' + (f f' + 2 s i w f) p' + (U - w^2) p] = 0
    # Multiply by r^6? No, just work in powers of y = 1/r!
    # d/dr = -y^2 d/dy, d^2/dr^2 = y^4 d^2/dy^2 + 2 y^3 d/dy
    # f = 1 - y^2, f' = 2 y^3
    # U - w^2 = -2 w m beta y^2 + m^2 beta^2 y^4 - (1 - y^2)((m^2-1/4)y^2 + 5/4 y^4)
    #         = -(2 w m beta + m^2 - 1/4) y^2 + (m^2 beta^2 + m^2 - 3/2) y^4 - 5/4 y^6
    def build_series(sgn):
        a = np.zeros(n_corr + 1, dtype=np.complex128)
        a[0] = 1.0
        # f^2 (y^4 p_yy + 2 y^3 p_y) + (2 y^3 (1-y^2) + 2 sgn i w (1-y^2))(-y^2 p_y) + (U-w^2) p = 0
        # Simplify coeff of y^{k+1}:
        # For a term a_j y^j:
        #   p_y -> j y^{j-1},  p_yy -> j(j-1) y^{j-2}
        #   y^4 p_yy + 2 y^3 p_y -> j(j+1) y^{j+2}
        #   f^2 = 1 - 2 y^2 + y^4 -> j(j+1) (y^{j+2} - 2 y^{j+4} + y^{j+6})
        #   -2 y^5 (1-y^2) p_y -> -2 j (y^{j+4} - y^{j+6})
        #   -2 sgn i w y^2 (1-y^2) p_y -> -2 sgn i w j (y^{j+2} - y^{j+4})
        #   (U-w^2) p -> c2 y^{j+2} + c4 y^{j+4} + c6 y^{j+6}
        c2 = -(2.0 * w * m * beta + m * m - 0.25)
        c4 = m * m * beta * beta + m * m - 1.5
        c6 = -1.25
        # Total coeff of y^{k+2} (for k = 0..n_corr-1) solves for a[k+1]:
        # From y^{j+2} with j = k+1? Wait: for j=k+1, y^{j+2} = y^{k+3}!
        # So solve equation at order y^{k+2}:
        #   j = k+1 term comes ONLY from -2 sgn i w (k+1) y^{k+2}!
        #   Check! j=k -> j+2=k+2: term [k(k+1) + c2] a[k]
        #   Wait: j=k+1 -> -2 sgn i w (k+1) y^{k+2}? No: -2 sgn i w j y^{j+1}!!
        #   Let's recheck: y^2 * p_y = y^2 * j y^{j-1} = j y^{j+1}! YES!
        #   So j=k+1 gives -2 sgn i w (k+1) a[k+1] y^{k+2}!
        for k in range(n_corr):
            # Gather all terms producing y^{k+2}:
            coeff_y = 0.0j
            # j = k: j(j+1) + c2
            j = k
            coeff_y += (j * (j + 1) + c2) * a[j]
            # j = k - 1: +2 sgn i w j (from +y^4 p_y)
            j = k - 1
            if j >= 0:
                coeff_y += (2.0j * sgn * w * j) * a[j]
            # j = k - 2: -2 j(j+1) - 2 j + c4 = -2 j(j+2) + c4
            j = k - 2
            if j >= 0:
                coeff_y += (-2.0 * j * (j + 2) + c4) * a[j]
            # j = k - 4: j(j+1) + 2 j + c6 = j(j+3) + c6
            j = k - 4
            if j >= 0:
                coeff_y += (j * (j + 3) + c6) * a[j]
            a[k + 1] = coeff_y / (2.0j * sgn * w * (k + 1))
        return a

    y = 1.0 / r
    f = 1.0 - y * y
    r_star = horizon_r_star(r, 1.0)
    out = []
    for sgn in (+1.0, -1.0):
        a = build_series(sgn)
        p = 0.0j
        dp_dr = 0.0j
        yk = 1.0
        for k in range(n_corr + 1):
            p += a[k] * yk
            if k >= 1:
                dp_dr -= k * a[k] * (y ** (k + 1))
            yk *= y
        phase = np.exp(1.0j * sgn * w * r_star)
        u = phase * p
        du_drstar = phase * (1.0j * sgn * w * p + f * dp_dr)
        out.append((u, du_drstar))
    return out[0], out[1]  # (u_out, du_out), (u_in, du_in)


def wkb_barrier_action(w, m, beta):
    """Estimate WKB tunneling action int dr_* sqrt(max(0, V_m(r) - (w - m*beta/r^2)^2))
    over r in [1, r_turn]. Used purely to short-circuit modes with |T|^2 < 1e-30
    (preventing float64 overflow in centrifugal barrier)."""
    if m == 0 and w > 0:
        return 0.0
    # Upper bound on outer turning point: V_m ~ m^2/r^2 = w^2 => r_turn ~ |m|/w
    r_hi = max(2.0, 1.5 * abs(m) / max(w, 1e-8) + 2.0)
    # Log-spaced grid in x = r - 1 from 1e-4 to r_hi - 1
    xs = np.geomspace(1e-4, r_hi - 1.0, 256)
    rs = 1.0 + xs
    inv_r2 = 1.0 / (rs * rs)
    f = xs * (2.0 + xs) * inv_r2
    U = (w - m * beta * inv_r2) ** 2 - f * ((m * m - 0.25) * inv_r2 + 1.25 * inv_r2 * inv_r2)
    q2 = np.maximum(0.0, -U)
    # integrand wrt ln(x): sqrt(q2) * (1/f) * x
    integrand = np.sqrt(q2) * (rs * rs / (2.0 + xs))
    lnx = np.log(xs)
    _trapz = getattr(np, "trapezoid", None) or np.trapz
    return float(_trapz(integrand, lnx))


def hankel_basis(r, w, m):
    """Exact cylindrical basis sqrt(r) H_m^{(1,2)}(w*r) with tortoise phase shift,
    valid for ALL w*r > 0 (including w*r << m where asymptotic 1/(w*r) diverges)."""
    z = w * r
    sr = math.sqrt(r)
    h1 = hankel1(m, z)
    dh1 = w * h1vp(m, z)
    h2 = hankel2(m, z)
    dh2 = w * h2vp(m, z)
    # Normalize so sqrt(r)*H_m^{(1,2)}(w*r) * norm ~ exp(+-i(w*r - m*pi/2 - pi/4))
    # (exact unit plane-wave amplitude! |H_m^(1)(z)| ~ sqrt(2/(pi*z)) => norm = sqrt(pi*w/2)).
    norm = math.sqrt(0.5 * math.pi * w)
    const_ph = 0.5 * m * math.pi + 0.25 * math.pi
    f = 1.0 - 1.0 / (r * r)
    shift = norm * np.exp(1.0j * (w * (horizon_r_star(r, 1.0) - r) + const_ph))
    shift_m = norm * np.exp(-1.0j * (w * (horizon_r_star(r, 1.0) - r) + const_ph))
    up = sr * h1 * shift
    dup_dr = (0.5 / sr) * h1 + sr * dh1
    dup = (f * dup_dr + 1.0j * w * (1.0 - f) * sr * h1) * shift
    um = sr * h2 * shift_m
    dum_dr = (0.5 / sr) * h2 + sr * dh2
    dum = (f * dum_dr - 1.0j * w * (1.0 - f) * sr * h2) * shift_m
    return (up, dup), (um, dum)


def solve_mode(w, m, beta, x_in=1e-6, r_max=None, rtol=1e-11, atol=1e-13,
               n_frob=8, n_asymp=8, wkb_cutoff=35.0):
    """Integrate radial ODE (A=1) from horizon outward to r_max and extract
    exact complex scattering coefficients (R, T, t, Rtilde, Ttilde, Gamma).

    Uses exact Hankel matching when w*r_max < 2.5*(m^2+1), asymptotic 1/r series
    otherwise, and short-circuits deeply tunneling modes (S_WKB > wkb_cutoff,
    |T|^2 < e^{-2*wkb_cutoff}) to avoid float64 overflow.
    """
    wt = w - m * beta
    if wkb_cutoff is not None and abs(m) >= 2:
        swkb = wkb_barrier_action(w, m, beta)
        if swkb > wkb_cutoff:
            return {
                "w": float(w), "m": int(m), "beta": float(beta), "wt": float(wt),
                "R": 1.0 + 0.0j, "T_raw": 0.0j, "Ttilde_raw": 0.0j,
                "Rtilde": -1.0 + 0.0j, "t": 0.0j, "T": 0.0j,
                "Gamma": 0.0, "Gamma_flux": 0.0, "wronsk_err": 0.0,
                "r_max": 0.0, "method": "wkb_cut",
            }
    if r_max is None:
        r_max = max(80.0, 35.0 / max(w, 1e-4), 12.0 * (abs(m) + 1.0) / max(w, 1e-4))
    s_in = math.log(x_in)
    s_mid = 0.0  # r = 2
    u0, v0 = horizon_frobenius(x_in, w, m, beta, n_terms=n_frob)

    def rhs_s(s, y):
        x = math.exp(s)
        r = 1.0 + x
        r2 = r * r
        inv_r2 = 1.0 / r2
        f = x * (2.0 + x) * inv_r2
        U = (w - m * beta * inv_r2) ** 2 - f * ((m * m - 0.25) * inv_r2 + 1.25 * inv_r2 * inv_r2)
        fac = r2 / (2.0 + x)  # = (1/f) * dr/ds
        return [fac * y[1], -fac * U * y[0]]

    def rhs_r(r, y):
        inv_r2 = 1.0 / (r * r)
        f = 1.0 - inv_r2
        U = (w - m * beta * inv_r2) ** 2 - f * ((m * m - 0.25) * inv_r2 + 1.25 * inv_r2 * inv_r2)
        inv_f = 1.0 / f
        return [inv_f * y[1], -inv_f * U * y[0]]

    sol1 = solve_ivp(rhs_s, (s_in, s_mid), np.array([u0, v0], dtype=np.complex128),
                     method='DOP853', rtol=rtol, atol=atol)
    if not sol1.success:
        raise RuntimeError(f"sol1 failed for w={w}, m={m}, beta={beta}: {sol1.message}")
    sol2 = solve_ivp(rhs_r, (2.0, r_max), sol1.y[:, -1],
                     method='DOP853', rtol=rtol, atol=atol)
    if not sol2.success:
        raise RuntimeError(f"sol2 failed for w={w}, m={m}, beta={beta}: {sol2.message}")

    u_end, du_end = sol2.y[0, -1], sol2.y[1, -1]
    use_asymp = (w * r_max >= max(25.0, 2.5 * (m * m + 1.0)))
    if use_asymp:
        (up, dup), (um, dum) = asympt_hankel_basis(r_max, w, m, beta, n_corr=n_asymp)
        method = "asymp"
    else:
        (up, dup), (um, dum) = hankel_basis(r_max, w, m)
        method = "hankel"
    det = um * dup - dum * up
    A_in = (u_end * dup - du_end * up) / det
    A_out = (um * du_end - dum * u_end) / det

    R = A_out / A_in
    T_raw = 1.0 / A_in
    Gamma_diff = 1.0 - abs(R) ** 2
    Gamma_flux = (wt / w) * (abs(T_raw) ** 2)
    wronsk_err = abs(Gamma_diff - Gamma_flux)

    # Use cancellation-safe Gamma_flux as primary Gamma
    Gamma = Gamma_flux
    # Flux-normalized amplitudes (for B matrix)
    scale = math.sqrt(abs(wt) / w) if w > 0 else 0.0
    t_amp = scale * T_raw
    sgn = 1.0 if wt >= 0 else -1.0
    T_amp = sgn * t_amp
    if abs(T_raw) > 0:
        Rtilde = -(T_raw / np.conj(T_raw)) * np.conj(R)
    else:
        Rtilde = -np.conj(R)
    Ttilde_raw = (wt / w) * T_raw

    return {
        "w": float(w), "m": int(m), "beta": float(beta), "wt": float(wt),
        "R": complex(R), "T_raw": complex(T_raw), "Ttilde_raw": complex(Ttilde_raw),
        "Rtilde": complex(Rtilde), "t": complex(t_amp), "T": complex(T_amp),
        "Gamma": float(Gamma), "Gamma_diff": float(Gamma_diff),
        "Gamma_flux": float(Gamma_flux), "wronsk_err": float(wronsk_err),
        "r_max": float(r_max), "method": method,
    }


def solve_mode_robust(w, m, beta, x_in=1e-6, r_max=None, rtol=1e-11, atol=1e-13,
                      n_frob=8, n_asymp=8, wkb_cutoff=35.0):
    """Choose r_max large enough for high-precision Hankel or asymptotic matching."""
    if r_max is None:
        r_max = max(80.0, min(2000.0, 20.0 / max(w, 1e-4)))
        if w * r_max < 2.5 * (m * m + 1.0) and abs(m) > 0:
            r_need = min(600.0, max(r_max, 2.5 * (m * m + 1.0) / max(w, 1e-4)))
            r_max = r_need
    return solve_mode(w, m, beta, x_in=x_in, r_max=r_max, rtol=rtol, atol=atol,
                      n_frob=n_frob, n_asymp=n_asymp, wkb_cutoff=wkb_cutoff)


if __name__ == "__main__":
    t0 = time.time()
    # Quick sanity + convergence tests
    print("=== Asymptotic checks ===")
    # 1. Low frequency absorption: sigma_abs -> 2*pi*A = 6.2831853
    for w in [0.05, 0.02, 0.01, 0.005]:
        s = sum(solve_mode_robust(w, m, 0.0)["Gamma"] / w for m in range(-2, 3))
        print(f"beta=0, w={w:.3f}: sigma_abs={s:.8f}, 2pi={2*math.pi:.8f}, rel_err={(s-2*math.pi)/(2*math.pi):+.2e}")
    for beta in [0.5, 1.0]:
        for w in [0.01, 0.005]:
            s = sum(solve_mode_robust(w, m, beta)["Gamma"] / w for m in range(-2, 3))
            print(f"beta={beta}, w={w:.3f}: sigma_abs={s:.8f}, rel_err={(s-2*math.pi)/(2*math.pi):+.2e}")

    # 2. High frequency geometric optics: sigma_abs -> 4*sqrt(1+beta^2)
    for beta in [0.0, 0.5, 1.0]:
        w = 4.0
        sig = 0.0
        m_hi = int(math.ceil(w * (2.0 * beta + 2.0 * math.sqrt(1.0 + beta * beta)) + 15))
        m_lo = -int(math.ceil(w * (-2.0 * beta + 2.0 * math.sqrt(1.0 + beta * beta)) + 15))
        max_wr = 0.0
        for m in range(m_lo, m_hi + 1):
            res = solve_mode_robust(w, m, beta)
            sig += res["Gamma"] / w
            max_wr = max(max_wr, res["wronsk_err"])
        db = 4.0 * math.sqrt(1.0 + beta * beta)
        print(f"HF beta={beta}, w={w}: sigma_abs={sig:.6f}, Delta_b={db:.6f}, rel_err={(sig-db)/db:+.3e}, max_wr={max_wr:.2e}")

    # 3. Representative mode convergence & SR sign check
    print("\n=== Representative SR mode w=0.8, m=1, beta=1.0 ===")
    for x_in, r_mult, tol in [(1e-5, 1.0, 1e-8), (1e-6, 1.0, 1e-10), (1e-7, 1.5, 1e-12)]:
        res = solve_mode_robust(0.8, 1, 1.0, x_in=x_in, r_max=80.0 * r_mult, rtol=tol, atol=tol * 1e-2)
        print(f"x_in={x_in:.0e} r_max={res['r_max']:.0f} tol={tol:.0e}: Gamma={res['Gamma']:.12f} |R|^2={abs(res['R'])**2:.12f} arg(R)={np.angle(res['R']):.10f} arg(T)={np.angle(res['T_raw']):.10f} wr={res['wronsk_err']:.2e}")

    # 4. Near-threshold continuity wt -> 0+/-
    print("\n=== Near superradiant threshold w -> m*beta = 1.0 (m=1, beta=1.0) ===")
    for dw in [-1e-3, -1e-5, 1e-5, 1e-3]:
        w = 1.0 + dw
        res = solve_mode_robust(w, 1, 1.0)
        zH_sq = 1.0 / (math.expm1(2.0 * math.pi * abs(res["wt"])))
        n_out = res["Gamma"] / math.expm1(2.0 * math.pi * res["wt"])
        print(f"dw={dw:+.0e}: Gamma={res['Gamma']:+.6e}, |T_raw|^2={abs(res['T_raw'])**2:.10f}, n_out={n_out:.10f}, wr={res['wronsk_err']:.2e}")
    print(f"\nElapsed: {time.time() - t0:.2f}s")
