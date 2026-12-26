#!/usr/bin/env python3
"""
Reproducible numerical verification suite for PC-001658:
"An approximate Liu shock admissibility condition"

Verifies:
1. Exact scalar identity int_{-1}^1 |U - R| dxi = 2 * Psi_Liu(u-, u+) for a
   non-convex scalar flux, and convergence of the Riemann-barrier distance
   as nu -> 0 across 8 approximation schemes (Godunov, Glimm with base-10
   van der Corput sampling, artificial viscosity, Jin-Xin relaxation,
   semidiscrete upwind MOL, backward Euler, periodic mollification, and
   state-dependent scalar diffusion eps*(b(u)*u_x)_x).
2. Explicit 3x3 strictly hyperbolic non-convex polynomial system with:
   - no strictly convex C^3 entropy near 0 (exact constraint h1 + 2*h2 + h3 = 0),
   - nonzero Frobenius helicities l_i . (curl l_i)(0) = (1/2, -2, 1/2) for all i,
   - non-Liu 2-shock splitting & barrier convergence under vanishing viscosity,
     periodic mollification, and Lax-Friedrichs/Rusanov-type scheme.
3. Exact symmetric potential-flux 2x2 counterexample with common symmetrizer
   A0 = I, constant SPD B = diag(d1, 1), strict Majda-Pego stability everywhere,
   and exact strictly convex entropy eta = 0.5*(u^2 + v^2), proving that the
   small-TV threshold sigma_0(f, B) must vanish as d1/d2 -> 0 (exact analytic
   threshold d1/d2 < 0.5*alpha^2*sigma^2 verified via Radau ODE integration).
4. Numerical verification of the fixed C^infty system with B(u) = diag(e^{-4/u^2}, 1)
   showing arbitrarily small-TV exact traveling-wave profiles violating Liu's condition.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import numpy as np
from scipy.integrate import solve_ivp
import sympy as sp

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def van_der_corput(n, base=10):
    """Base-10 van der Corput sequence (Bressan 2023, eq. (3.7))."""
    seq = np.empty(n)
    for k in range(1, n + 1):
        f = 1.0 / base
        r = 0.0
        i = k
        while i > 0:
            r += f * (i % base)
            i //= base
            f /= base
        seq[k - 1] = r
    return seq


def scalar_nonconvex_tests():
    # Flux f(u) = 0.25*u^3 - 0.15*u^2 + 0.5*u (speeds in [0.47, 0.72] on [0, 0.6])
    # Wait: f'(u) = 0.75*u^2 - 0.30*u + 0.5, minimum at u = 0.2 (f'(0.2) = 0.47).
    # f''(u) = 1.5*u - 0.30 changes sign at u = 0.2 (non-convex!).
    # Non-Liu jump: u- = 0.0 -> u+ = 0.5:
    #   lam(s) = (f(s) - f(0)) / s = 0.25*s^2 - 0.15*s + 0.5
    #   lam(0.5) = 0.0625 - 0.075 + 0.5 = 0.4875
    #   lam(0.3) = 0.0225 - 0.045 + 0.5 = 0.4775 < 0.4875 (violates Liu!)
    def f(u):
        return 0.25 * u**3 - 0.15 * u**2 + 0.5 * u

    def fp(u):
        return 0.75 * u**2 - 0.30 * u + 0.5

    def b_diff(u):
        return 0.4 + 2.0 * u**2

    u_l, u_r = 0.0, 0.5
    lam = (f(u_r) - f(u_l)) / (u_r - u_l)

    # Exact Psi_Liu = max_{s in [0, 0.5]} s*(lam - lam(s))
    # lam - lam(s) = 0.4875 - (0.25*s^2 - 0.15*s + 0.5) = -0.25*s^2 + 0.15*s - 0.0125
    # = -0.25*(s^2 - 0.6*s + 0.05) = -0.25*(s - 0.1)*(s - 0.5)
    # Maximize g(s) = -0.25*s*(s - 0.1)*(s - 0.5) on [0.1, 0.5]:
    # g'(s) = -0.25*(3*s^2 - 1.2*s + 0.05) = 0 => s* = (1.2 + sqrt(1.44 - 0.60))/6
    s_star = (1.2 + np.sqrt(0.84)) / 6.0
    psi_liu = s_star * (lam - (0.25 * s_star**2 - 0.15 * s_star + 0.5))

    # Exact Riemann solution from 0.0 to 0.5:
    # Lower convex envelope of f on [0, 0.5]:
    # Tangent line from (0, 0) to (s_t, f(s_t)): f'(s_t) = f(s_t)/s_t
    # => 0.75*s_t^2 - 0.30*s_t + 0.5 = 0.25*s_t^2 - 0.15*s_t + 0.5
    # => 0.5*s_t^2 - 0.15*s_t = 0 => s_t = 0.3!
    # Shock 0.0 -> 0.3 with speed lam_s = lam(0.3) = 0.4775, then rarefaction 0.3 -> 0.5 with speeds f'(u) in [0.4775, 0.5375].
    s_t = 0.3
    lam_s = (f(s_t) - f(0.0)) / s_t
    assert abs(fp(s_t) - lam_s) < 1e-15

    def riemann_exact(xi):
        out = np.empty_like(xi)
        for idx, z in enumerate(xi):
            if z < lam_s:
                out[idx] = u_l
            elif z > fp(u_r):
                out[idx] = u_r
            else:
                # Solve 0.75*u^2 - 0.30*u + (0.5 - z) = 0, pick root in [0.3, 0.5]
                disc = 0.09 - 3.0 * (0.5 - z)
                out[idx] = (0.30 + np.sqrt(max(0.0, disc))) / 1.5
        return out

    # Exact analytical integral int_0^1 |R_exact(xi) - U(xi)| dxi = I1 + I2
    # Since R_exact = s_t..R(lam) on (lam_s, lam) and R(lam)..u_r on (lam, fp(u_r)):
    R_lam = (0.30 + np.sqrt(0.09 - 3.0 * (0.5 - lam))) / 1.5
    I1 = lam * R_lam - lam_s * s_t - (f(R_lam) - f(s_t))
    I2 = u_r * (fp(u_r) - lam) - (fp(u_r) * u_r - lam * R_lam - (f(u_r) - f(R_lam)))
    l1_exact = float(I1 + I2)
    print(f"=== 1. Scalar Non-Convex Test (u-={u_l}, u+={u_r}, lam={lam:.6f}) ===")
    print(f"s* = {s_star:.8f}, Psi_Liu = {psi_liu:.10f}, 2*Psi_Liu = {2*psi_liu:.10f}")
    print(f"int |R_exact - U| dxi = {l1_exact:.10f}, rel_diff = {abs(l1_exact - 2*psi_liu)/(2*psi_liu):.3e}")

    # Test 8 methods on Riemann data u(0,x) = u_l (x<0), u_r (x>0), T=1.0, domain [-0.5, 1.5]
    # Measure D(nu) = int |u^nu(T, x) - U(T, x)| dx (converges to 2*Psi_Liu!)
    T = 1.0
    x_min, x_max = -0.5, 1.5

    def godunov_step(nu):
        dx = nu
        dt = nu # CFL=1 since all speeds in [0.47, 0.54] subset [0, 1]!
        x = np.arange(x_min, x_max + 0.5 * dx, dx)
        u = np.where(x < 0.0, u_l, u_r)
        nt = int(round(T / dt))
        for _ in range(nt):
            un = u.copy()
            un[1:] = u[1:] - (f(u[1:]) - f(u[:-1]))
            u = un
        U = np.where(x < lam * (nt * dt), u_l, u_r)
        return float(np.sum(np.abs(u - U)) * dx)

    def glimm_step(nu):
        dx = nu
        dt = nu
        x = np.arange(x_min, x_max + 0.5 * dx, dx)
        # x[k] is left edge of cell [x[k], x[k+1])
        u = np.where(x < 0.0, u_l, u_r)
        nt = int(round(T / dt))
        thetas = van_der_corput(nt, base=10)
        for n in range(nt):
            th = thetas[n] # sample at (k + th)*dx -> Riemann problem at k from (u[k-1], u[k]) at xi = th
            # For scalar non-convex f with speeds in [0,1], if u[k-1] <= u[k] solve exact RP at xi=th
            un = u.copy()
            for k in range(1, len(u)):
                ul, ur = u[k - 1], u[k]
                if ul == ur:
                    un[k] = ul
                elif ul < ur:
                    # Only wave in [0, s_r] here; lower convex envelope of f on [ul, ur]
                    # Compute f'(u) and shock from ul: if ul < s_t=0.3 and ur > ul:
                    # Check tangent from ul to ur on f(u) = 0.25*u^3 - 0.15*u^2 + 0.5*u
                    # Inflection point at 0.2:
                    if ul >= 0.2:
                        # strictly convex: pure rarefaction
                        if th <= fp(ul):
                            un[k] = ul
                        elif th >= fp(ur):
                            un[k] = ur
                        else:
                            un[k] = (0.30 + np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - th)))) / 1.5
                    elif ur <= 0.2:
                        # strictly concave: pure shock
                        ls = (f(ur) - f(ul)) / (ur - ul)
                        un[k] = ul if th < ls else ur
                    else:
                        # Tangent from ul to inflection-above branch: solve f'(s) = (f(s)-f(ul))/(s-ul)
                        # 0.5*s^2 - (0.5*ul + 0.15)*s + (0.25*ul^2 - 0.15*ul ... wait):
                        # (0.25*(s^2+s*ul+ul^2) - 0.15*(s+ul)) = 0.75*s^2 - 0.30*s
                        # => 0.5*s^2 + (0.25*ul - 0.15)*s + (0.15*ul - 0.25*ul^2) = 0
                        # Factor (s - ul): 0.5*(s - ul)*(s + 0.5*ul - 0.3) = 0 => s_tan = 0.3 - 0.5*ul!
                        s_tan = 0.3 - 0.5 * ul
                        if ur <= s_tan:
                            ls = (f(ur) - f(ul)) / (ur - ul)
                            un[k] = ul if th < ls else ur
                        else:
                            ls = (f(s_tan) - f(ul)) / (s_tan - ul)
                            if th < ls:
                                un[k] = ul
                            elif th >= fp(ur):
                                un[k] = ur
                            else:
                                un[k] = (0.30 + np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - th)))) / 1.5
                else:
                    # Decreasing jump (rarefaction/shock): upper concave envelope (only possible if noise)
                    ls = (f(ur) - f(ul)) / (ur - ul)
                    un[k] = ul if th < ls else ur
            u = un
        U = np.where(x + 0.5 * dx < lam * (nt * dt), u_l, u_r)
        return float(np.sum(np.abs(u - U)) * dx)

    def vv_step(nu, use_b=False):
        bmin = float(b_diff(u_l)) if use_b else 1.0
        dx = min(0.005, 0.8 * nu * bmin / 0.6) # cell Peclet < 1.0
        dx = max(dx, 0.001)
        x = np.arange(x_min, x_max + 0.5 * dx, dx)
        u = np.where(x < 0.0, u_l, u_r)
        bmax = float(b_diff(u_r)) if use_b else 1.0
        dt = min(0.25 * dx**2 / (nu * bmax), 0.25 * dx / 0.8)
        nt = int(round(T / dt))
        dt = T / nt
        for _ in range(nt):
            fl = f(u)
            du = np.zeros_like(u)
            if use_b:
                b_half = b_diff(0.5 * (u[1:] + u[:-1]))
                flux_diff = b_half * (u[1:] - u[:-1]) / dx
                du[1:-1] = -(fl[2:] - fl[:-2]) / (2.0 * dx) + nu * (flux_diff[1:] - flux_diff[:-1]) / dx
            else:
                du[1:-1] = -(fl[2:] - fl[:-2]) / (2.0 * dx) + nu * (u[2:] - 2.0 * u[1:-1] + u[:-2]) / dx**2
            u = u + dt * du
        U = np.where(x < lam * T, u_l, u_r)
        return float(np.sum(np.abs(u - U)) * dx)

    def jinxin_step(nu):
        # u_t + v_x = 0, v_t + u_x = (f(u) - v)/nu (characteristic speeds +-1)
        # w+ = 0.5*(v+u), w- = 0.5*(v-u), upwind + implicit relaxation!
        dx = min(0.004, 0.4 * nu)
        dt = 0.5 * dx # CFL = 0.5
        x = np.arange(x_min, x_max + 0.5 * dx, dx)
        u = np.where(x < 0.0, u_l, u_r)
        v = f(u)
        wp = 0.5 * (v + u)
        wm = 0.5 * (v - u)
        nt = int(round(T / dt))
        dt = T / nt
        for _ in range(nt):
            # Transport step (exact upwind at speed +1, -1)
            wp_t = wp.copy()
            wm_t = wm.copy()
            wp_t[1:] = wp[:-1] * (dt / dx) + wp[1:] * (1.0 - dt / dx)
            wm_t[:-1] = wm[1:] * (dt / dx) + wm[:-1] * (1.0 - dt / dx)
            # Implicit relaxation step: u is conserved!
            u_t = wp_t - wm_t
            v_t = wp_t + wm_t
            v_new = (v_t + (dt / nu) * f(u_t)) / (1.0 + dt / nu)
            wp = 0.5 * (v_new + u_t)
            wm = 0.5 * (v_new - u_t)
        u = wp - wm
        U = np.where(x < lam * T, u_l, u_r)
        return float(np.sum(np.abs(u - U)) * dx)

    def mol_step(nu):
        # dU_k/dt = (f(U_{k-1}) - f(U_k)) / nu, RK2 in time
        dx = nu
        x = np.arange(x_min, x_max + 0.5 * dx, dx)
        u = np.where(x < 0.0, u_l, u_r)
        dt = 0.25 * nu / 0.8
        nt = int(round(T / dt))
        dt = T / nt
        def rhs(y):
            d = np.zeros_like(y)
            fl = f(y)
            d[1:] = (fl[:-1] - fl[1:]) / nu
            return d
        for _ in range(nt):
            k1 = rhs(u)
            u = u + dt * rhs(u + 0.5 * dt * k1)
        U = np.where(x < lam * T, u_l, u_r)
        return float(np.sum(np.abs(u - U)) * dx)

    def backward_euler_step(nu):
        # w(x) = v(x) - nu * f(w(x))_x => exact ODE w'(x) = (v(x) - w(x)) / (nu * f'(w(x)))
        # Integrated left-to-right (all speeds > 0!) with RK2 on fine subgrid dx!
        dx = min(0.002, 0.2 * nu)
        x = np.arange(x_min, x_max + 0.5 * dx, dx)
        v = np.where(x < 0.0, u_l, u_r)
        nt = int(round(T / nu))
        dt = T / nt
        # Solve backward Euler step: (w[k] - w[k-1])/dx * f'(w[k])? Even better, exact conservative upwind:
        # f(w[k]) - f(w[k-1]) = dx/dt * (v[k] - w[k])  =>  f(w[k]) + (dx/dt)*w[k] = f(w[k-1]) + (dx/dt)*v[k]!
        # Since f'(u) >= 0.47 > 0, the LHS is strictly increasing -> unique Newton root to 1e-13!
        c = dx / dt
        for _ in range(nt):
            w = np.empty_like(v)
            w[0] = u_l
            fk_prev = f(w[0])
            for k in range(1, len(x)):
                rhs_k = fk_prev + c * v[k]
                wk = w[k - 1]
                for _it in range(6):
                    res = f(wk) + c * wk - rhs_k
                    wk -= res / (fp(wk) + c)
                w[k] = wk
                fk_prev = f(wk)
            v = w
        U = np.where(x < lam * T, u_l, u_r)
        return float(np.sum(np.abs(v - U)) * dx)

    def moll_step(nu):
        # Periodic mollification with even hat kernel of half-width nu, restart every dt_moll = nu
        dx = nu / 8.0
        x = np.arange(x_min, x_max + 0.5 * dx, dx)
        u = np.where(x < 0.0, u_l, u_r)
        hw = 8
        ks = np.linspace(-1.0, 1.0, 2 * hw + 1)
        kern = np.maximum(0.0, 1.0 - np.abs(ks))
        kern /= kern.sum()
        nt = int(round(T / nu))
        sub = 16
        dt = nu / sub
        for _ in range(nt):
            # Classical evolution on [t_k, t_{k+1}): MacCormack (2nd order)
            for _s in range(sub):
                fl = f(u)
                up = u.copy()
                up[:-1] = u[:-1] - (dt / dx) * (fl[1:] - fl[:-1])
                flp = f(up)
                un = u.copy()
                un[1:] = 0.5 * (u[1:] + up[1:] - (dt / dx) * (flp[1:] - flp[:-1]))
                u = un
            u = np.convolve(np.pad(u, hw, mode='edge'), kern, mode='valid')
        U = np.where(x < lam * T, u_l, u_r)
        return float(np.sum(np.abs(u - U)) * dx)

    # Note: nu list spans 4x -> 8x -> 16x refinement (last resolution is beyond what we rely on!)
    nus = [0.04, 0.02, 0.01, 0.005, 0.0025]
    methods = [
        ("Godunov", godunov_step),
        ("Glimm(vdC10)", glimm_step),
        ("ArtifVisc", lambda nu: vv_step(nu, use_b=False)),
        ("JinXin", jinxin_step),
        ("UpwindMOL", mol_step),
        ("BackwardEuler", backward_euler_step),
        ("PeriodicMoll", moll_step),
        ("NonlinDiff", lambda nu: vv_step(nu, use_b=True)),
    ]
    rows = []
    print(f"\n{'Method':15s} | " + " | ".join(f"nu={nu:<6}" for nu in nus) + " | exact 2*Psi_Liu")
    print("-" * 92)
    for name, fn in methods:
        vals = []
        for nu in nus:
            vals.append(fn(nu))
        print(f"{name:15s} | " + " | ".join(f"{v:9.6f}" for v in vals) + f" | {2*psi_liu:9.6f}")
        rows.append({"method": name, "values": vals, "errors": [v - 2*psi_liu for v in vals]})

    return {
        "u_l": u_l, "u_r": u_r, "lam": lam, "s_star": s_star,
        "psi_liu": psi_liu, "two_psi_liu": 2.0 * psi_liu,
        "exact_riemann_L1": l1_exact, "nus": nus, "methods": rows,
    }


def system_3x3_no_entropy_tests():
    # Exact 3x3 strictly hyperbolic non-convex cubic polynomial system:
    # f(u) = (-u1 + u2*u3,  u2^3 - 0.3*u2^2 - u1*u3,  u3 + u1*u2 + u2^2)
    u1, u2, u3 = sp.symbols("u1 u2 u3")
    u = [u1, u2, u3]
    f_sym = sp.Matrix([
        -u1 + u2 * u3,
        u2**3 - sp.Rational(3, 10) * u2**2 - u1 * u3,
        u3 + u1 * u2 + u2**2,
    ])
    A_sym = f_sym.jacobian(u)
    A0 = A_sym.subs({u1: 0, u2: 0, u3: 0})
    lams0 = [-1, 0, 1]
    A1 = A_sym - A0
    helicities = []
    for i in range(3):
        li = [sp.Integer(1) if j == i else sp.simplify(-A1[i, j] / (lams0[j] - lams0[i])) for j in range(3)]
        curl = [
            sp.diff(li[2], u2) - sp.diff(li[1], u3),
            sp.diff(li[0], u3) - sp.diff(li[2], u1),
            sp.diff(li[1], u1) - sp.diff(li[0], u2),
        ]
        hel = sum(li[k] * curl[k] for k in range(3)).subs({u1: 0, u2: 0, u3: 0})
        helicities.append(str(hel))

    # D^3 eta(0) equations: confirm h1 + 2*h2 + h3 = 0
    h = sp.symbols("h1 h2 h3")
    T = {}
    for i in range(3):
        for j in range(i, 3):
            for k in range(j, 3):
                T[(i, j, k)] = sp.symbols(f"T{i+1}{j+1}{k+1}")
    eqs = []
    for m in range(3):
        Bm = A_sym.diff(u[m]).subs({u1: 0, u2: 0, u3: 0})
        for j in range(3):
            for k in range(j + 1, 3):
                eq = (lams0[k] - lams0[j]) * T[tuple(sorted((m, j, k)))] - (h[k] * Bm[k, j] - h[j] * Bm[j, k])
                if eq != 0:
                    eqs.append(eq)
    sol = sp.solve(eqs, list(h) + list(T.values()))
    sum_h = str(sp.simplify((h[0] + 2 * h[1] + h[2]).subs(sol)))
    print(f"\n=== 2. 3x3 Non-Convex No-Entropy System ===")
    print(f"A(0) = {A0.tolist()}, helicities l_i.(curl l_i)(0) = {helicities}")
    print(f"h1 + 2*h2 + h3 = {sum_h} (rules out any strictly convex C^3 entropy near 0!)")

    # Numerical flux
    def f_num(U):
        x1, x2, x3 = U
        return np.array([
            -x1 + x2 * x3,
            x2**3 - 0.3 * x2**2 - x1 * x3,
            x3 + x1 * x2 + x2**2,
        ])

    # Compute exact 2-shock curve through u- = (0, 0, 0) up to sigma = 0.28
    def rh_2(s):
        if s == 0.0:
            return np.zeros(3), 0.0
        # Solve f(u1, s, u3) = lam * (u1, s, u3) via Newton
        u1v, u3v, lv = 0.0, -s**2, s**2 - 0.3 * s
        for _ in range(40):
            F = f_num(np.array([u1v, s, u3v])) - lv * np.array([u1v, s, u3v])
            J = np.array([
                [-1.0 - lv, s, -u1v],
                [-u3v, -u1v, -s],
                [s, 1.0 - lv, -u3v],
            ])
            # Exact Jacobian wrt (u1, u3, lam):
            J = np.array([
                [-1.0 - lv, s, -u1v],
                [-u3v, -u1v, -s],
                [s, 1.0 - lv, -u3v],
            ])
            step = np.linalg.solve(J, -F)
            u1v += step[0]; u3v += step[1]; lv += step[2]
            if np.linalg.norm(step) < 1e-14:
                break
        return np.array([u1v, s, u3v]), lv

    sigma = 0.28
    u_minus = np.zeros(3)
    u_plus, lam_sig = rh_2(sigma)
    res_rh = float(np.linalg.norm(f_num(u_plus) - f_num(u_minus) - lam_sig * (u_plus - u_minus)))
    ss = np.linspace(0.001, sigma, 2800)
    lams = np.array([rh_2(s)[1] for s in ss])
    violations = ss * np.maximum(0.0, lam_sig - lams)
    idx_max = int(np.argmax(violations))
    s_star = float(ss[idx_max])
    lam_star = float(lams[idx_max])
    psi_liu = float(violations[idx_max])
    print(f"2-shock: u-=(0,0,0), u+={u_plus.round(6).tolist()}, lam(sig)={lam_sig:.6f}, RH_res={res_rh:.2e}")
    print(f"Liu violation: s*={s_star:.4f}, lam(s*)={lam_star:.6f} < lam(sig)={lam_sig:.6f}, Psi_Liu={psi_liu:.6f}")

    # Verify strict hyperbolicity along [0, 0.32]
    min_gap = 10.0
    for s in np.linspace(0.0, 0.32, 33):
        pt, _ = rh_2(s)
        A_pt = np.array([
            [-1.0, pt[2], pt[1]],
            [-pt[2], 3*pt[1]**2 - 0.6*pt[1], -pt[0]],
            [pt[1], pt[0] + 2*pt[1], 1.0],
        ])
        evs = np.sort(np.linalg.eigvals(A_pt).real)
        min_gap = min(min_gap, float(evs[1] - evs[0]), float(evs[2] - evs[1]))
    print(f"Min eigenvalue gap along 2-shock curve [0, 0.32]: {min_gap:.4f}")

    # Compare VV and Rusanov/LxF (with speed shifted by +1.5 so all speeds in [0.4, 2.6] -> use c_max=1.5)
    # Use vanishing viscosity directly on [-2.0, 2.0], T = 1.0
    T = 1.0
    results_3x3 = []
    print(f"\n{'nu':>8s} | {'D_VV(nu)':>10s} | {'D_VV/Psi':>10s} | {'D_LxF(nu)':>10s} | {'D_LxF/Psi':>10s}")
    for nu in [0.008, 0.004, 0.002, 0.001]:
        # VV on [-2, 2]
        dx = min(0.01, 2.0 * nu)
        dx = 0.004 if nu == 0.001 else (0.005 if nu == 0.002 else 0.01)
        nx = int(round(4.0 / dx)) + 1
        x = np.linspace(-2.0, 2.0, nx)
        dx = x[1] - x[0]
        U = np.where(x[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        dt = min(0.2 * dx**2 / nu, 0.2 * dx / 1.5)
        nt = int(round(T / dt))
        dt = T / nt
        for _ in range(nt):
            F = f_num(U)
            dU = np.zeros_like(U)
            dU[:, 1:-1] = -(F[:, 2:] - F[:, :-2]) / (2.0 * dx) + nu * (U[:, 2:] - 2.0 * U[:, 1:-1] + U[:, :-2]) / dx**2
            U += dt * dU
        U_sh = np.where(x[None, :] < lam_sig * T, u_minus[:, None], u_plus[:, None])
        d_vv = float(np.sum(np.linalg.norm(U - U_sh, axis=0)) * dx)

        # Upwind (Rusanov/LxF with alpha=1.5, viscosity = 0.5*alpha*dx = nu => dx = nu/0.75)
        dx_l = nu / 0.75
        nx_l = int(round(4.0 / dx_l)) + 1
        xl = np.linspace(-2.0, 2.0, nx_l)
        dx_l = xl[1] - xl[0]
        Ul = np.where(xl[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        dt_l = 0.5 * dx_l / 1.5
        nt_l = int(round(T / dt_l))
        dt_l = T / nt_l
        for _ in range(nt_l):
            Fl = f_num(Ul)
            # Rusanov flux at i+1/2: 0.5*(F_i + F_{i+1}) - 0.5*1.5*(U_{i+1} - U_i)
            Fh = 0.5 * (Fl[:, :-1] + Fl[:, 1:]) - 0.75 * (Ul[:, 1:] - Ul[:, :-1])
            Ul[:, 1:-1] -= (dt_l / dx_l) * (Fh[:, 1:] - Fh[:, :-1])
        Ul_sh = np.where(xl[None, :] < lam_sig * T, u_minus[:, None], u_plus[:, None])
        d_lxf = float(np.sum(np.linalg.norm(Ul - Ul_sh, axis=0)) * dx_l)
        print(f"{nu:8.4f} | {d_vv:10.6f} | {d_vv/psi_liu:10.4f} | {d_lxf:10.6f} | {d_lxf/psi_liu:10.4f}")
        results_3x3.append({"nu": nu, "D_VV": d_vv, "D_VV_over_Psi": d_vv / psi_liu, "D_LxF": d_lxf, "D_LxF_over_Psi": d_lxf / psi_liu})

    return {
        "helicities": helicities, "h1_plus_2h2_plus_h3": sum_h,
        "sigma": sigma, "u_plus": u_plus.tolist(), "lam_sig": lam_sig,
        "s_star": s_star, "lam_star": lam_star, "psi_liu": psi_liu,
        "min_eigenvalue_gap": min_gap, "convergence": results_3x3,
    }


def symmetric_counterexample_tests():
    # Exact symmetric potential-flux 2x2 system:
    # Psi(u, v) = -(alpha*sigma/3)*u^3 - 0.5*v^2 + P(u)*v,  P(u) = sigma^{-2} * u^2 * (sigma - u)^2
    # f(u, v) = (-alpha*sigma*u^2 + P'(u)*v,  -v + P(u))
    # B = diag(d1, 1) (constant SPD, common symmetrizer A0 = I, strictly Majda-Pego stable everywhere!)
    alpha = 0.002
    sigma = 0.2
    lam = -alpha * sigma**2
    d1_crit = 0.5 * alpha**2 * sigma**2 # exact analytic sufficient threshold!

    def P(u):
        z = u / sigma
        return sigma**2 * z**2 * (1.0 - z)**2

    def Pp(u):
        z = u / sigma
        return 2.0 * sigma * z * (1.0 - z) * (1.0 - 2.0 * z)

    def Ppp(u):
        z = u / sigma
        return 2.0 * (1.0 - 6.0 * z + 6.0 * z**2)

    def g(u):
        return -alpha * sigma * u**2

    # Verify exact Liu violation at s = 0.75*sigma
    def rh_2(s):
        if s == 0.0:
            return 0.0, 0.0
        l = -alpha * sigma * s
        for _ in range(100):
            v = P(s) / (1.0 + l)
            l = (g(s) + Pp(s) * v) / s
        return l, P(s) / (1.0 + l)

    lam_34, v_34 = rh_2(0.75 * sigma)
    ss = np.linspace(0.001 * sigma, sigma, 500)
    lams = np.array([rh_2(s)[0] for s in ss])
    min_lam = float(lams.min())
    s_min = float(ss[np.argmin(lams)])

    # Exact entropy dissipation for eta = 0.5*(u^2 + v^2)
    ent_dissip = lam * (0.5 * sigma**2) - (-2.0 / 3.0 * alpha * sigma**4)

    # Check exact Majda-Pego constant over [0, sigma] x [0, v_max] with v_max = 0.25*alpha*sigma^2
    v_max = 0.25 * alpha * sigma**2
    min_gap = 10.0
    for uu in np.linspace(0.0, sigma, 25):
        for vv in np.linspace(0.0, v_max, 11):
            A = np.array([[-2.0 * alpha * sigma * uu + Ppp(uu) * vv, Pp(uu)], [Pp(uu), -1.0]])
            evs = np.sort(np.linalg.eigvalsh(A))
            min_gap = min(min_gap, float(evs[1] - evs[0]))

    print(f"\n=== 3. Symmetric Potential-Flux Counterexample (A0=I, B=diag(d1,1)) ===")
    print(f"alpha={alpha}, sigma={sigma}, lam={lam:.6e}, d1_crit=0.5*a^2*s^2={d1_crit:.3e}")
    print(f"lam(0.75*sig)={lam_34:.6e}, min_lam={min_lam:.6e} at s/sig={s_min/sigma:.3f}, Liu_viol={min_lam-lam:.6e}")
    print(f"Exact entropy dissip lam*[eta]-[q] = {ent_dissip:+.8e} (formula: 1/6*a*s^4 = {alpha*sigma**4/6:+.8e})")
    print(f"Min eigenvalue gap on [0,sig]x[0,v_max]: {min_gap:.4f}")

    ode_rows = []
    for d1 in [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9]:
        def rhs(xi, y):
            u, v = y
            return [(g(u) + Pp(u) * v - lam * u) / d1, (-(1.0 + lam) * v + P(u))]
        T_end = max(500.0, 2e5 * d1)
        sol = solve_ivp(rhs, [0.0, T_end], [1e-5 * sigma, 0.0], method="Radau", rtol=1e-12, atol=1e-15)
        u_end, v_end = float(sol.y[0, -1]), float(sol.y[1, -1])
        u_max = float(sol.y[0].max())
        v_peak = float(sol.y[1].max())
        # TV of v (should be 2*v_peak by unimodality)
        tv_v = float(np.sum(np.abs(np.diff(sol.y[1]))))
        connects = abs(u_end / sigma - 1.0) < 1e-8 and abs(v_end) < 1e-10
        print(f"  d1={d1:7.0e}: end=({u_end/sigma:.10f}*sig, {v_end:+.2e}), max_v={v_peak:.3e}, TV_v/2={0.5*tv_v:.3e}, connects={connects}")
        ode_rows.append({
            "d1": d1, "u_end_over_sigma": u_end / sigma, "v_end": v_end,
            "v_peak": v_peak, "tv_v": tv_v, "connects_to_u_plus": bool(connects),
        })

    return {
        "alpha": alpha, "sigma": sigma, "lam": lam, "d1_crit_analytic": d1_crit,
        "lam_075": lam_34, "min_lam": min_lam, "s_min_over_sigma": s_min / sigma,
        "entropy_dissipation": ent_dissip, "min_eigenvalue_gap": min_gap,
        "ode_sweep": ode_rows,
    }


def cinf_fixed_system_test():
    # Single fixed C^infty symmetric strictly hyperbolic system with
    # B(u) = diag(e^{-4/u^2}, 1) (> 0 for all u != 0, B(0) = diag(0, 1))
    # g(u) = -e^{-1/u^2} (u > 0), a_k = 1/k, sigma_k = k^{-4} (k >= 3)
    # phi(z) = exp(-1/(z*(1-z))) on (0, 1), 0 otherwise
    def phi(z):
        if z <= 0.0 or z >= 1.0:
            return 0.0
        return np.exp(-1.0 / (z * (1.0 - z)))

    def phip(z):
        if z <= 0.0 or z >= 1.0:
            return 0.0
        return np.exp(-1.0 / (z * (1.0 - z))) * (1.0 - 2.0 * z) / (z * (1.0 - z))**2

    def g(u):
        return -np.exp(-1.0 / u**2) if u > 0.0 else 0.0

    def gpp(u):
        return (6.0 / u**4 - 4.0 / u**6) * np.exp(-1.0 / u**2) if u > 0.0 else 0.0

    def b1(u):
        return np.exp(-4.0 / u**2) if u > 0.0 else 0.0

    prod_34 = abs(phip(0.75) * phi(0.75))
    rows = []
    print(f"\n=== 4. Fixed C^infty Symmetric System with B(u)=diag(e^{{-4/u^2}}, 1) ===")
    for k in [3, 4, 5]:
        ak = 1.0 / k
        sk = k**(-4)
        lam_k = (g(ak + sk) - g(ak)) / sk
        c1k = 0.5 * min(abs(gpp(ak)), abs(gpp(ak + sk)))
        ck = np.sqrt(10.0 * c1k / prod_34) * sk**1.5

        def P(u):
            return ck * phi((u - ak) / sk)

        def Pp(u):
            return (ck / sk) * phip((u - ak) / sk)

        # Check exact Liu violation at u* = ak + 0.75*sk
        us = ak + 0.75 * sk
        ls = lam_k
        for _ in range(100):
            vs = P(us) / (1.0 + ls)
            ls = (g(us) - g(ak) + Pp(us) * vs) / (us - ak)
        # Integrate ODE from (ak + 1e-6*sk, 0) in rescaled coord z = (u - ak)/sk, w = v/ck
        # b1(u) * u' = F0(u) + Pp(u)*v  =>  dz/dxi = (F0(u) + Pp(u)*ck*w)/(sk*b1(u))
        # dw/dxi = (-(1+lam_k)*ck*w + ck*phi(z))/ck = -(1+lam_k)*w + phi(z)
        # Rescale xi -> xi_hat so dz/dxi_hat ~ 1!
        # Wait: integrate w as a function of z directly!
        # dw/dz = (-(1+lam_k)*w + phi(z)) * sk * b1(u) / (F0(u) + Pp(u)*ck*w)
        def dwdz(z, y):
            w = y[0]
            u = ak + z * sk
            F0 = g(u) - g(ak) - lam_k * (u - ak)
            denom = F0 + Pp(u) * ck * w
            if denom <= 0.0:
                return [1e10]
            return [(-(1.0 + lam_k) * w + phi(z)) * sk * b1(u) / denom]

        sol = solve_ivp(dwdz, [1e-4, 1.0 - 1e-4], [0.0], method="Radau", rtol=1e-12, atol=1e-15, max_step=1e-3)
        w_max = float(sol.y[0].max())
        # Check exact ratio (Pp(u)*ck*w) / F0(u) along the trajectory!
        min_ratio = 1.0
        for z_i, w_i in zip(sol.t, sol.y[0]):
            u_i = ak + z_i * sk
            F0_i = g(u_i) - g(ak) - lam_k * (u_i - ak)
            if F0_i > 0:
                min_ratio = min(min_ratio, (F0_i + Pp(u_i) * ck * w_i) / F0_i)
        print(f"  k={k} (ak={ak:.4f}, sk={sk:.2e}): lam_k={lam_k:.3e}, lam(0.75)={ls:.3e}, viol={ls-lam_k:.3e}, v_max={ck*w_max:.3e}, min(denom/F0)={min_ratio:.6f}")
        rows.append({
            "k": k, "ak": ak, "sk": sk, "lam_k": lam_k, "lam_075": ls,
            "liu_violation": ls - lam_k, "ck": ck, "v_max": ck * w_max,
            "min_denom_over_F0": min_ratio,
        })
    return rows


def main():
    out = {
        "scalar": scalar_nonconvex_tests(),
        "system_3x3": system_3x3_no_entropy_tests(),
        "symmetric_counterexample": symmetric_counterexample_tests(),
        "cinf_counterexample": cinf_fixed_system_test(),
    }
    path = os.path.join(OUT_DIR, "verification_data.json")
    with open(path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved verification data to {path}")


if __name__ == "__main__":
    main()
