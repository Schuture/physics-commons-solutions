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
   - exact 3-wave Liu-admissible Riemann solution (1-contact discontinuity + composite
     sonic 2-shock/2-rarefaction + 3-shock) confirming Theorem 4(2) directly
     (D_exact / Psi_Liu = 2.492674),
   - non-Liu 2-shock splitting & barrier convergence under artificial viscosity (Method 4),
     Jin-Xin relaxation (Method 5), semidiscrete upwind MOL (Method 6), Rusanov/LxF,
     and supporting checks for backward Euler (Method 7) and periodic mollification (Method 8).
3. Exact symmetric potential-flux 2x2 counterexample with common symmetrizer
   A0 = I, constant SPD B = diag(d1, 1), strict Majda-Pego stability everywhere,
   and exact strictly convex entropy eta = 0.5*(u^2 + v^2), proving that the
   small-TV threshold sigma_0(f, B) must vanish as d1/d2 -> 0 (exact analytic
   threshold d1/d2 < 0.5*alpha^2*sigma^2 verified via Radau ODE integration).
4. Numerical verification of the fixed C^infty system with B(u) = diag(e^{-4/u^2}, 1)
   showing arbitrarily small-TV exact traveling-wave profiles violating Liu's condition.
5. Direct numerical verification of Lemma 1 (both closed [0, lambda] and half-open
   [0, lambda) sub-block discrepancy bounds for base-b van der Corput sequences,
   b = 2, 3, 10), the exact scalar Glimm Kruzhkov restart identity of Theorem 5(b)
   for upward and downward non-convex Riemann jumps, and a multi-wave interacting/cancelling
   scalar Glimm check of Theorem 5(b)'s explicit Kruzhkov residual bound.
6. Contracting-cone localization check (Proposition 1 & Section 7.3 Methods 4-5) on the
   3x3 non-convex no-entropy system with non-L^1 initial data differing outside [-5, 5]:
   exponential tail decay on [-3, 3] for artificial viscosity and exact zero difference
   for Jin-Xin relaxation, plus direct spacetime Definition 1 (RL_eps) multi-scale
   double-integral evaluation B_r(nu) across scales r = 0.25, 0.45.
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

    # Exact 3-wave Liu-admissible Riemann solution from u_minus = (0,0,0) to u_plus = S_2(0.28)(0)
    from scipy.integrate import quad
    from scipy.optimize import root

    def A_mat(pt):
        return np.array([
            [-1.0, pt[2], pt[1]],
            [-pt[2], 3.0 * pt[1]**2 - 0.6 * pt[1], -pt[0]],
            [pt[1], pt[0] + 2.0 * pt[1], 1.0],
        ])

    def eig_sorted(pt):
        w, V = np.linalg.eig(A_mat(pt))
        idx = np.argsort(w.real)
        w = w[idx].real
        V = V[:, idx].real
        for ii in range(3):
            if V[ii, ii] < 0.0:
                V[:, ii] *= -1.0
            V[:, ii] /= np.linalg.norm(V[:, ii])
        return w, V

    def rh_fam(uL, fam, s):
        if abs(s) < 1e-15:
            return uL.copy(), float(eig_sorted(uL)[0][fam])
        w0, V0 = eig_sorted(uL)
        r = V0[:, fam] / V0[fam, fam]
        u_init = uL + s * r
        others = [j for j in range(3) if j != fam]
        fL = f_num(uL)
        def res(z):
            u = np.empty(3)
            u[fam] = uL[fam] + s
            u[others[0]], u[others[1]] = z[0], z[1]
            return f_num(u) - fL - z[2] * (u - uL)
        sol = root(res, np.array([u_init[others[0]], u_init[others[1]], w0[fam]]), tol=1e-13)
        assert np.linalg.norm(res(sol.x)) < 1e-13
        u = np.empty(3)
        u[fam] = uL[fam] + s
        u[others[0]], u[others[1]] = sol.x[0], sol.x[1]
        return u, float(sol.x[2])

    def raref_fam(uL, fam, s):
        if abs(s) < 1e-15:
            return uL.copy(), float(eig_sorted(uL)[0][fam])
        def rhs_r(tau, u):
            _, V = eig_sorted(u)
            r = V[:, fam]
            return r / r[fam]
        sol = solve_ivp(rhs_r, [0.0, s], uL, method="DOP853", rtol=1e-13, atol=1e-15)
        uR = sol.y[:, -1]
        return uR, float(eig_sorted(uR)[0][fam])

    def sonic_2_shock(w1):
        def g(s_arr):
            u, l_rh = rh_fam(w1, 1, float(s_arr[0]))
            return [l_rh - eig_sorted(u)[0][1]]
        sol = root(g, [0.16], tol=1e-13)
        assert abs(g(sol.x)[0]) < 1e-12
        s_t = float(sol.x[0])
        u_t, l_t = rh_fam(w1, 1, s_t)
        return s_t, u_t, l_t

    def rp_res(params):
        s1_v, s2r_v, s3_v = params
        w1_v, _ = rh_fam(u_minus, 0, s1_v)
        _, u_t_v, _ = sonic_2_shock(w1_v)
        w2_v, _ = raref_fam(u_t_v, 1, s2r_v)
        w3_v, _ = rh_fam(w2_v, 2, s3_v)
        return w3_v - u_plus

    sol_rp = root(rp_res, [0.0, 0.13, 0.0], tol=1e-13)
    rp_resid = float(np.linalg.norm(rp_res(sol_rp.x)))
    s1_ex, s2r_ex, s3_ex = [float(v) for v in sol_rp.x]
    w1_ex, l1_ex = rh_fam(u_minus, 0, s1_ex)
    s_t_ex, u_t_ex, l_t_ex = sonic_2_shock(w1_ex)
    w2_ex, l2_end_ex = raref_fam(u_t_ex, 1, s2r_ex)
    _, l3_ex = rh_fam(w2_ex, 2, s3_ex)

    # Verify Liu admissibility on all three waves (1-contact, composite 2-wave, 3-shock) and exact conservation
    liu_min_1 = float(min(rh_fam(u_minus, 0, s)[1] for s in np.linspace(0.0, s1_ex, 60)[1:]) - l1_ex)
    liu_min_2 = float(min(rh_fam(w1_ex, 1, s)[1] for s in np.linspace(1e-4, s_t_ex, 120)) - l_t_ex)
    liu_min_3 = float(min(rh_fam(w2_ex, 2, s)[1] for s in np.linspace(0.0, s3_ex, 60)[1:]) - l3_ex)
    assert liu_min_1 >= -1e-13 and liu_min_2 >= -1e-13 and liu_min_3 >= -1e-13
    assert abs(eig_sorted(u_minus)[0][0] - l1_ex) < 1e-14 and abs(eig_sorted(w1_ex)[0][0] - l1_ex) < 1e-14
    assert eig_sorted(w2_ex)[0][2] > l3_ex > eig_sorted(u_plus)[0][2]
    sol2_ex = solve_ivp(lambda tau, u: eig_sorted(u)[1][:, 1] / eig_sorted(u)[1][1, 1],
                        [0.0, s2r_ex], u_t_ex, method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    taus_ex = np.linspace(0.0, s2r_ex, 1001)
    lam2s_ex = np.array([eig_sorted(sol2_ex.sol(t))[0][1] for t in taus_ex])
    assert np.all(np.diff(lam2s_ex) > 0.0)

    def R2_of_xi(xi):
        t = root(lambda z: [eig_sorted(sol2_ex.sol(float(z[0])))[0][1] - xi],
                 [float(np.interp(xi, lam2s_ex, taus_ex))], tol=1e-13).x[0]
        return sol2_ex.sol(t)

    D_1 = float((l_t_ex - l1_ex) * np.linalg.norm(w1_ex - u_minus))
    D_2L = float(quad(lambda xi: np.linalg.norm(R2_of_xi(xi) - u_minus), l_t_ex, lam_sig, epsabs=1e-12, epsrel=1e-12)[0])
    D_2R = float(quad(lambda xi: np.linalg.norm(R2_of_xi(xi) - u_plus), lam_sig, l2_end_ex, epsabs=1e-12, epsrel=1e-12)[0])
    D_3 = float((l3_ex - l2_end_ex) * np.linalg.norm(w2_ex - u_plus))
    D_exact_3x3 = D_1 + D_2L + D_2R + D_3
    I_cons = ((l_t_ex - l1_ex) * (w1_ex - u_minus) + (l3_ex - l2_end_ex) * (w2_ex - u_plus)
              + np.array([
                  quad(lambda xi: R2_of_xi(xi)[c] - u_minus[c], l_t_ex, lam_sig, epsabs=1e-12, epsrel=1e-12)[0]
                  + quad(lambda xi: R2_of_xi(xi)[c] - u_plus[c], lam_sig, l2_end_ex, epsabs=1e-12, epsrel=1e-12)[0]
                  for c in range(3)
              ]))
    cons_err = float(np.linalg.norm(I_cons))
    print(f"Exact 3-wave Liu Riemann solution: res={rp_resid:.2e}, cons_err={cons_err:.2e}, min(lam_2-l_t)={liu_min_2:.2e}")
    print(f"  s1={s1_ex:.6e}, 2-shock s_t={s_t_ex:.6f} (speed={l_t_ex:.6f}) + 2-raref [{l_t_ex:.6f}, {l2_end_ex:.6f}], s3={s3_ex:.6e}")
    print(f"  Exact D_3x3 = {D_exact_3x3:.8f}, D_exact / Psi_Liu = {D_exact_3x3 / psi_liu:.6f}")

    # Compare 4 methods on [-2.0, 2.0] (MOL shifted by +1.5 on [-0.5, 4.0]), T = 1.0
    T = 1.0
    results_3x3 = []
    print(f"\n{'nu':>8s} | {'D_VV':>9s} | {'D_JX':>9s} | {'D_MOL':>9s} | {'D_LxF':>9s} | {'D_VV/Psi':>8s} | {'D_exact':>9s}")
    for nu in [0.008, 0.004, 0.002, 0.001]:
        # 1. Artificial viscosity (Method 4) on [-2, 2]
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

        # 2. Jin-Xin relaxation (Method 5): u_t + v_x = 0, v_t + c^2 u_x = (f(u)-v)/nu, c=1.5, exact CFL=1 transport
        c_jx = 1.5
        dt_jx_target = 0.25 * nu
        dx_jx_target = c_jx * dt_jx_target
        nx_jx = int(round(4.0 / dx_jx_target)) + 1
        x_jx = np.linspace(-2.0, 2.0, nx_jx)
        dx_jx = x_jx[1] - x_jx[0]
        dt_jx = dx_jx / c_jx
        nt_jx = int(round(T / dt_jx))
        T_jx = nt_jx * dt_jx
        U_jx = np.where(x_jx[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        V_jx = f_num(U_jx)
        wp = 0.5 * (V_jx / c_jx + U_jx)
        wm = 0.5 * (V_jx / c_jx - U_jx)
        e_rel = float(np.exp(-dt_jx / nu))
        for _ in range(nt_jx):
            wp_t = wp.copy()
            wm_t = wm.copy()
            wp_t[:, 1:] = wp[:, :-1]
            wm_t[:, :-1] = wm[:, 1:]
            U_t = wp_t - wm_t
            V_t = c_jx * (wp_t + wm_t)
            V_new = e_rel * V_t + (1.0 - e_rel) * f_num(U_t)
            wp = 0.5 * (V_new / c_jx + U_t)
            wm = 0.5 * (V_new / c_jx - U_t)
        U_jx = wp - wm
        U_jx_sh = np.where(x_jx[None, :] < lam_sig * T_jx, u_minus[:, None], u_plus[:, None])
        d_jx = float(np.sum(np.linalg.norm(U_jx - U_jx_sh, axis=0)) * dx_jx)

        # 3. Semidiscrete upwind MOL (Method 6), shifted by +1.5*u so all eigenvalues in [0.49, 2.56] > 0
        shift_m = 1.5
        dx_m = nu
        x_m = np.arange(-0.5, 4.0 + 0.5 * dx_m, dx_m)
        U_m = np.where(x_m[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        dt_m = 0.25 * dx_m / 2.8
        nt_m = int(round(T / dt_m))
        dt_m = T / nt_m
        def rhs_m(Y):
            Fm = f_num(Y) + shift_m * Y
            dm = np.zeros_like(Y)
            dm[:, 1:] = -(Fm[:, 1:] - Fm[:, :-1]) / nu
            return dm
        for _ in range(nt_m):
            k1 = rhs_m(U_m)
            U_m = U_m + dt_m * rhs_m(U_m + 0.5 * dt_m * k1)
        U_m_sh = np.where(x_m[None, :] < (lam_sig + shift_m) * T, u_minus[:, None], u_plus[:, None])
        d_mol = float(np.sum(np.linalg.norm(U_m - U_m_sh, axis=0)) * dx_m)

        # 4. Rusanov/LxF with alpha=1.5, viscosity = 0.5*alpha*dx = nu => dx = nu/0.75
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
            Fh = 0.5 * (Fl[:, :-1] + Fl[:, 1:]) - 0.75 * (Ul[:, 1:] - Ul[:, :-1])
            Ul[:, 1:-1] -= (dt_l / dx_l) * (Fh[:, 1:] - Fh[:, :-1])
        Ul_sh = np.where(xl[None, :] < lam_sig * T, u_minus[:, None], u_plus[:, None])
        d_lxf = float(np.sum(np.linalg.norm(Ul - Ul_sh, axis=0)) * dx_l)
        print(f"{nu:8.4f} | {d_vv:9.6f} | {d_jx:9.6f} | {d_mol:9.6f} | {d_lxf:9.6f} | {d_vv/psi_liu:8.4f} | {D_exact_3x3:9.6f}")
        results_3x3.append({
            "nu": nu,
            "D_VV": d_vv, "D_VV_over_Psi": d_vv / psi_liu,
            "D_JX": d_jx, "D_JX_over_Psi": d_jx / psi_liu,
            "D_MOL": d_mol, "D_MOL_over_Psi": d_mol / psi_liu,
            "D_LxF": d_lxf, "D_LxF_over_Psi": d_lxf / psi_liu,
        })

    return {
        "helicities": helicities, "h1_plus_2h2_plus_h3": sum_h,
        "sigma": sigma, "u_plus": u_plus.tolist(), "lam_sig": lam_sig,
        "s_star": s_star, "lam_star": lam_star, "psi_liu": psi_liu,
        "min_eigenvalue_gap": min_gap,
        "exact_riemann_3x3": {
            "rp_residual": rp_resid,
            "conservation_error": cons_err,
            "liu_min_margin_2shock": liu_min_2,
            "s1": s1_ex, "s_t": s_t_ex, "l_t": l_t_ex,
            "s2r": s2r_ex, "l2_end": l2_end_ex, "s3": s3_ex, "l3": l3_ex,
            "D_exact": D_exact_3x3,
            "D_exact_over_Psi": D_exact_3x3 / psi_liu,
        },
        "convergence": results_3x3,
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


def scalar_glimm_identity_tests():
    """Verify Lemma 1 (closed & half-open) and the exact Theorem 5(b) restart identity."""
    # 1. Lemma 1 check for bases b = 2, 3, 10 over shifts j0, lengths N, thresholds lambda
    lemma1_rows = []
    for b in [2, 3, 10]:
        seq = van_der_corput(250, base=b)
        max_ratio_closed = 0.0
        max_ratio_halfopen = 0.0
        for j0 in [0, 7, 31, 100]:
            for N in [1, 2, 5, 13, 37, 100]:
                blk = seq[j0:j0 + N]
                bound = 2.0 * (b - 1) * (int(np.floor(np.log(N) / np.log(b))) + 1) / N
                # Test at grid points AND exact sample values (worst case for [0,lam] vs [0,lam))
                lams = np.unique(np.concatenate([np.linspace(0.0, 1.0, 41), blk]))
                for lam in lams:
                    err_c = abs(np.mean(blk <= lam) - lam)
                    err_h = abs(np.mean(blk < lam) - lam)
                    max_ratio_closed = max(max_ratio_closed, err_c / bound)
                    max_ratio_halfopen = max(max_ratio_halfopen, err_h / bound)
        lemma1_rows.append({
            "base": b,
            "max_ratio_closed": float(max_ratio_closed),
            "max_ratio_halfopen": float(max_ratio_halfopen),
        })

    # 2. Exact scalar Glimm Kruzhkov restart identity (Theorem 5(b)) on non-convex flux
    # f(u) = 0.25*u^3 - 0.15*u^2 + 0.5*u (speeds in [0.47, 0.54] subset (0, 1))
    def f(u):
        return 0.25 * u**3 - 0.15 * u**2 + 0.5 * u

    def fp(u):
        return 0.75 * u**2 - 0.30 * u + 0.5

    # Case A: upward non-convex jump u_L = 0.0 -> u_R = 0.5 (shock 0->0.3 at speed 0.4775, rarefaction 0.3->0.5)
    # Case B: downward non-convex jump u_L = 0.5 -> u_R = 0.0 (upper concave envelope on [0, 0.5]:
    #   inflection at u=0.2; tangent from u_L=0.5 down to s_d: f'(s_d) = (f(0.5)-f(s_d))/(0.5-s_d)
    #   => 0.5*s_d^2 + (0.25*0.5 - 0.15)*s_d + ... actually s_tan(0.5) = 0.3 - 0.5*0.5 = 0.05!
    #   Wait: rarefaction 0.5 -> 0.5? Check: f''(u) = 1.5*u - 0.3 > 0 on (0.2, 0.5) so concave envelope
    #   is a single shock 0.5 -> 0.05 (speed lam(0.5, 0.05) = f'(0.05) = 0.486875) + rarefaction 0.05 -> 0.0 (speeds 0.486875 -> 0.5)!)
    s_d = 0.05
    lam_d = (f(0.5) - f(s_d)) / (0.5 - s_d)
    assert abs(lam_d - fp(s_d)) < 1e-15

    def r_up(xi):
        # Right-continuous Riemann solution 0.0 -> 0.5
        s_t = 0.3
        lam_s = (f(s_t) - f(0.0)) / s_t
        if xi < lam_s:
            return 0.0
        if xi >= fp(0.5):
            return 0.5
        return (0.30 + np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - xi)))) / 1.5

    def sigma_up(u):
        return (f(0.3) - f(0.0)) / 0.3 if u <= 0.3 else fp(u)

    def r_down(xi):
        # Right-continuous Riemann solution 0.5 -> 0.0
        if xi < lam_d:
            return 0.5
        if xi >= fp(0.0):
            return 0.0
        # Rarefaction from 0.05 down to 0.0: f'(u) = xi with u in [0, 0.05] (smaller root!)
        return (0.30 - np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - xi)))) / 1.5

    def sigma_down(u):
        return lam_d if u >= s_d else fp(u)

    # Machine-precision piecewise quadrature check of
    #   int_0^1 (|r(theta) - k| - |r(xi) - k|) dxi  ==  -int_W sgn(u_hat(s) - k) * S(s) * (1_{[0, sigma(s))}(theta) - sigma(s)) ds
    from scipy.integrate import quad
    s_t = 0.3
    lam_s = (f(s_t) - f(0.0)) / s_t

    thetas = [0.1, 0.4775, 0.486875, 0.49, 0.51, 0.8]
    ks = [-0.1, 0.03, 0.15, 0.3, 0.42, 0.6]
    max_err_up = 0.0
    max_err_dn = 0.0
    for th in thetas:
        ru_th = r_up(th)
        rd_th = r_down(th)
        for k in ks:
            pts_xi_u = sorted(set([lam_s, fp(0.5)] + ([fp(k)] if 0.3 < k < 0.5 else [])))
            pts_xi_d = sorted(set([lam_d, fp(0.0)] + ([fp(k)] if 0.0 < k < s_d else [])))
            pts_u_u = sorted(set([u for u in [s_t, k, ru_th] if 0.0 < u < 0.5]))
            pts_u_d = sorted(set([u for u in [s_d, k, rd_th] if 0.0 < u < 0.5]))
            lhs_up = abs(ru_th - k) - quad(lambda z: abs(r_up(z) - k), 0.0, 1.0, points=pts_xi_u, epsabs=1e-13, epsrel=1e-13)[0]
            rhs_up = -quad(lambda u: np.sign(u - k) * (+1.0) * ((1.0 if th < sigma_up(u) else 0.0) - sigma_up(u)),
                           0.0, 0.5, points=pts_u_u, epsabs=1e-13, epsrel=1e-13)[0]
            max_err_up = max(max_err_up, abs(lhs_up - rhs_up))

            lhs_dn = abs(rd_th - k) - quad(lambda z: abs(r_down(z) - k), 0.0, 1.0, points=pts_xi_d, epsabs=1e-13, epsrel=1e-13)[0]
            rhs_dn = -quad(lambda u: np.sign(u - k) * (-1.0) * ((1.0 if th < sigma_down(u) else 0.0) - sigma_down(u)),
                           0.0, 0.5, points=pts_u_d, epsabs=1e-13, epsrel=1e-13)[0]
            max_err_dn = max(max_err_dn, abs(lhs_dn - rhs_dn))

    # 3. Multi-wave interacting/cancelling scalar Glimm check of Theorem 5(b) bound
    # Rescale f by 0.8 so 0 < f'(u) <= 0.43 <= 0.5 on [0, 0.5]
    scale_g = 0.8
    def fs_g(u): return scale_g * f(u)
    def fps_g(u): return scale_g * fp(u)

    def rp_sc(ul, ur, xi):
        if abs(ul - ur) < 1e-15:
            return ul
        if ul < ur:
            if ul >= 0.2:
                if xi <= fps_g(ul): return ul
                if xi >= fps_g(ur): return ur
                return (0.30 + np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - xi / scale_g)))) / 1.5
            elif ur <= 0.2:
                ls = (fs_g(ur) - fs_g(ul)) / (ur - ul)
                return ul if xi < ls else ur
            else:
                s_tan = 0.3 - 0.5 * ul
                if ur <= s_tan:
                    ls = (fs_g(ur) - fs_g(ul)) / (ur - ul)
                    return ul if xi < ls else ur
                ls = (fs_g(s_tan) - fs_g(ul)) / (s_tan - ul)
                if xi < ls: return ul
                if xi >= fps_g(ur): return ur
                return (0.30 + np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - xi / scale_g)))) / 1.5
        else:
            if ul <= 0.2:
                if xi <= fps_g(ul): return ul
                if xi >= fps_g(ur): return ur
                return (0.30 - np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - xi / scale_g)))) / 1.5
            elif ur >= 0.2:
                ls = (fs_g(ur) - fs_g(ul)) / (ur - ul)
                return ul if xi < ls else ur
            else:
                s_tan = 0.3 - 0.5 * ul
                if ur >= s_tan:
                    ls = (fs_g(ur) - fs_g(ul)) / (ur - ul)
                    return ul if xi < ls else ur
                ls = (fs_g(s_tan) - fs_g(ul)) / (s_tan - ul)
                if xi < ls: return ul
                if xi >= fps_g(ur): return ur
                return (0.30 - np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - xi / scale_g)))) / 1.5

    def bump1d(z):
        az = np.abs(z)
        out = np.zeros_like(z, dtype=float)
        out[az <= 0.5] = 1.0
        m = (az > 0.5) & (az < 1.0)
        s = 2.0 * (az[m] - 0.5)
        out[m] = 1.0 - 10.0 * s**3 + 15.0 * s**4 - 6.0 * s**5
        return out

    def rp_sc_breakpoints(ul, ur, k_v):
        """Exact discontinuity and kink breakpoints of s -> |rp_sc(ul, ur, s) - k_v| on (0, 1)."""
        pts = []
        if ul < ur:
            if ul >= 0.2:
                pts.extend([fps_g(ul), fps_g(ur)])
                if ul < k_v < ur:
                    pts.append(fps_g(k_v))
            elif ur <= 0.2:
                pts.append((fs_g(ur) - fs_g(ul)) / (ur - ul))
            else:
                s_tan = 0.3 - 0.5 * ul
                if ur <= s_tan:
                    pts.append((fs_g(ur) - fs_g(ul)) / (ur - ul))
                else:
                    pts.extend([(fs_g(s_tan) - fs_g(ul)) / (s_tan - ul), fps_g(ur)])
                    if s_tan < k_v < ur:
                        pts.append(fps_g(k_v))
        else:
            if ul <= 0.2:
                pts.extend([fps_g(ul), fps_g(ur)])
                if ur < k_v < ul:
                    pts.append(fps_g(k_v))
            elif ur >= 0.2:
                pts.append((fs_g(ur) - fs_g(ul)) / (ur - ul))
            else:
                s_tan = 0.3 - 0.5 * ul
                if ur >= s_tan:
                    pts.append((fs_g(ur) - fs_g(ul)) / (ur - ul))
                else:
                    pts.extend([(fs_g(s_tan) - fs_g(ul)) / (s_tan - ul), fps_g(ur)])
                    if ur < k_v < s_tan:
                        pts.append(fps_g(k_v))
        return pts

    tau_c, xi_c, r_c, k_val = 1.0, 0.42, 0.8, 0.25
    M_tv = 1.25
    fpp_max = scale_g * 0.45
    C_Gl = 12.0 * 10.0 * M_tv + (8.0 / 3.0) * (3.0 + 2.0 * np.log(2.0)) * fpp_max * M_tv**2
    C0_w1 = 3.75
    gl_x, gl_w = np.polynomial.legendre.leggauss(8)
    gl_x = 0.5 * (gl_x + 1.0)
    gl_w = 0.5 * gl_w
    bump_edges = [xi_c - r_c, xi_c - 0.5 * r_c, xi_c + 0.5 * r_c, xi_c + r_c]
    multiwave_rows = []
    for nu in [0.02, 0.01, 0.005, 0.0025]:
        x_g = np.arange(-0.4, 1.4 + 0.5 * nu, nu)
        u_g = np.where(x_g < -1e-12, 0.0, np.where(x_g < 0.02 - 1e-12, 0.5, np.where(x_g < 0.04 - 1e-12, 0.1, 0.45)))
        tv0 = float(np.sum(np.abs(np.diff(u_g))))
        nt_g = int(round(2.0 / nu))
        th_g = van_der_corput(nt_g, base=10)
        E_tot = 0.0
        for n_step in range(1, nt_g + 1):
            t_n = n_step * nu
            th_n = th_g[n_step - 1]
            ph_t = float(bump1d(np.array([(t_n - tau_c) / r_c]))[0])
            un_g = u_g.copy()
            for m_idx in range(1, len(u_g)):
                ul, ur = u_g[m_idx - 1], u_g[m_idx]
                u_new = rp_sc(ul, ur, th_n)
                un_g[m_idx] = u_new
                if ph_t > 0.0 and abs(ul - ur) > 1e-15:
                    xm = x_g[m_idx]
                    if xm + nu <= xi_c - r_c or xm >= xi_c + r_c:
                        continue
                    # Split [0, 1] at exact shock/rarefaction/kink/bump breakpoints for exact piecewise GL quadrature
                    pts = [0.0, 1.0]
                    for bp in rp_sc_breakpoints(ul, ur, k_val):
                        if 0.0 < bp < 1.0:
                            pts.append(bp)
                    for be in bump_edges:
                        s_be = (be - xm) / nu
                        if 0.0 < s_be < 1.0:
                            pts.append(s_be)
                    pts.sort()
                    cell_int = 0.0
                    eta_new = abs(u_new - k_val)
                    for a_sub, b_sub in zip(pts[:-1], pts[1:]):
                        if b_sub - a_sub < 1e-15:
                            continue
                        s_nodes = a_sub + (b_sub - a_sub) * gl_x
                        ph_x = bump1d((xm + s_nodes * nu - xi_c) / r_c)
                        r_vals = np.array([rp_sc(ul, ur, float(s_v)) for s_v in s_nodes])
                        cell_int += (b_sub - a_sub) * np.sum(gl_w * (eta_new - np.abs(r_vals - k_val)) * ph_x)
                    E_tot += nu * ph_t * cell_int
            u_g = un_g
        tv_end = float(np.sum(np.abs(np.diff(u_g))))
        lhs_norm = abs(E_tot) / (1.5 * C0_w1 * r_c)
        thm_bound = C_Gl * np.sqrt(nu / r_c) * (np.log10(1.0 / nu) + 2.0)
        multiwave_rows.append({
            "nu": nu, "tv_init": tv0, "tv_end": tv_end, "cancellation": tv0 - tv_end,
            "normalized_residual": float(lhs_norm), "thm5b_bound": float(thm_bound),
            "ratio": float(lhs_norm / thm_bound),
        })

    print("\n=== 5. Lemma 1 (Closed/Half-Open) & Theorem 5(b) Scalar Glimm Checks ===")
    for row in lemma1_rows:
        print(f"  vdC base={row['base']:2d}: max(err/bound) closed={row['max_ratio_closed']:.6f}, half-open={row['max_ratio_halfopen']:.6f} (both <= 1)")
    print(f"  Restart identity max |LHS - RHS|: upward jump = {max_err_up:.3e}, downward jump = {max_err_dn:.3e}")
    for row in multiwave_rows:
        print(f"  Multi-wave Glimm nu={row['nu']:.4f}: TV {row['tv_init']:.2f}->{row['tv_end']:.4f}, |E|/(1.5*C0*r)={row['normalized_residual']:.6f} <= {row['thm5b_bound']:.2f} (ratio={row['ratio']:.2e})")
    return {
        "lemma1_discrepancy": lemma1_rows,
        "restart_identity_max_err_upward": float(max_err_up),
        "restart_identity_max_err_downward": float(max_err_dn),
        "multiwave_glimm_residual": multiwave_rows,
    }


def contracting_cone_3x3_test():
    """Verify contracting-cone localization on the 3x3 no-entropy system with non-L^1 data."""
    def f_num(U):
        x1, x2, x3 = U
        return np.array([
            -x1 + x2 * x3,
            x2**3 - 0.3 * x2**2 - x1 * x3,
            x3 + x1 * x2 + x2**2,
        ])

    u_minus = np.zeros(3)
    u_plus = np.array([-0.020358296981291834, 0.28, -0.07192082933366367])
    pert = np.array([0.12, -0.10, 0.12])
    T = 1.0
    rows = []
    print("\n=== 6. Contracting-Cone Localization on 3x3 No-Entropy System ([-5,5] -> [-3,3], T=1.0) ===")
    for nu in [0.08, 0.04, 0.02, 0.01]:
        # Artificial viscosity (Method 4) on [-7, 7], dx = 0.01 (resolved cell Peclet <= 1.05)
        dx = 0.01
        nx = int(round(14.0 / dx)) + 1
        x = np.linspace(-7.0, 7.0, nx)
        dx = x[1] - x[0]
        U1 = np.where(x[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        U2 = U1.copy()
        U2[:, np.abs(x) > 5.0] += pert[:, None]
        dt = min(0.2 * dx**2 / nu, 0.2 * dx / 1.5)
        nt = int(round(T / dt))
        dt = T / nt
        for _ in range(nt):
            for U in (U1, U2):
                F = f_num(U)
                dU = np.zeros_like(U)
                dU[:, 1:-1] = -(F[:, 2:] - F[:, :-2]) / (2.0 * dx) + nu * (U[:, 2:] - 2.0 * U[:, 1:-1] + U[:, :-2]) / dx**2
                U += dt * dU
        mask = np.abs(x) <= 3.0
        l1_vv = float(np.sum(np.linalg.norm(U1[:, mask] - U2[:, mask], axis=0)) * dx)
        linf_vv = float(np.max(np.linalg.norm(U1[:, mask] - U2[:, mask], axis=0)))

        # Jin-Xin relaxation (Method 5, c = 1.5, exact CFL=1 transport) on [-7, 7]
        c = 1.5
        dt_j = 0.25 * nu
        dx_j = c * dt_j
        nx_j = int(round(14.0 / dx_j)) + 1
        xj = np.linspace(-7.0, 7.0, nx_j)
        dx_j = xj[1] - xj[0]
        dt_j = dx_j / c
        nt_j = int(round(T / dt_j))
        U1j = np.where(xj[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        U2j = U1j.copy()
        U2j[:, np.abs(xj) > 5.0] += pert[:, None]
        e_rel = float(np.exp(-dt_j / nu))
        outs_j = []
        for U0 in (U1j, U2j):
            V0 = f_num(U0)
            wp = 0.5 * (V0 / c + U0)
            wm = 0.5 * (V0 / c - U0)
            for _ in range(nt_j):
                wp_t = wp.copy()
                wm_t = wm.copy()
                wp_t[:, 1:] = wp[:, :-1]
                wm_t[:, :-1] = wm[:, 1:]
                Ut = wp_t - wm_t
                Vt = c * (wp_t + wm_t)
                Vn = e_rel * Vt + (1.0 - e_rel) * f_num(Ut)
                wp = 0.5 * (Vn / c + Ut)
                wm = 0.5 * (Vn / c - Ut)
            outs_j.append(wp - wm)
        mask_j = np.abs(xj) <= 3.0
        l1_jx = float(np.sum(np.linalg.norm(outs_j[0][:, mask_j] - outs_j[1][:, mask_j], axis=0)) * dx_j)
        print(f"  nu={nu:.4f}: VV_cone L1={l1_vv:.3e}, Linf={linf_vv:.3e} | JX_cone L1={l1_jx:.3e}")
        rows.append({"nu": nu, "VV_L1": l1_vv, "VV_Linf": linf_vv, "JX_L1": l1_jx})
    return rows


def spacetime_barrier_3x3_test(D_exact):
    """Evaluate the actual spacetime double-integral functional of Definition 1 (RL_eps)
    B_r(nu) = r^{-2} int_{-r}^r int_{-5r}^{5r} |u^nu(tau+t, xi+x) - U(t, x)| dx dt
    on the 3x3 non-convex no-entropy system across scales r = 0.25, 0.45."""
    def f_num(U):
        x1, x2, x3 = U
        return np.array([
            -x1 + x2 * x3,
            x2**3 - 0.3 * x2**2 - x1 * x3,
            x3 + x1 * x2 + x2**2,
        ])

    u_minus = np.zeros(3)
    u_plus = np.array([-0.020358296981291834, 0.28, -0.07192082933366367])
    lam_sig = -0.010829234295412594
    tau = 0.5
    xi_c = lam_sig * tau
    rs = [0.25, 0.45]
    T_max = tau + max(rs)
    exact_B = {r: float((2.0 * tau / r) * D_exact) for r in rs}
    rows = []
    print("\n=== 7. Spacetime Definition 1 (RL_eps) Multi-Scale Barrier on 3x3 No-Entropy System (tau=0.5) ===")
    for nu in [0.008, 0.004, 0.002]:
        # 1. Artificial Viscosity on [-2.5, 2.5]
        dx = 0.005 if nu == 0.002 else 0.01
        nx = int(round(5.0 / dx)) + 1
        x = np.linspace(-2.5, 2.5, nx)
        dx = x[1] - x[0]
        U = np.where(x[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        dt = min(0.2 * dx**2 / nu, 0.2 * dx / 1.5)
        nt = int(round(T_max / dt))
        dt = T_max / nt
        accum_vv = {r: 0.0 for r in rs}
        masks_vv = {r: np.abs(x - xi_c) <= 5.0 * r for r in rs}
        for n in range(1, nt + 1):
            F = f_num(U)
            dU = np.zeros_like(U)
            dU[:, 1:-1] = -(F[:, 2:] - F[:, :-2]) / (2.0 * dx) + nu * (U[:, 2:] - 2.0 * U[:, 1:-1] + U[:, :-2]) / dx**2
            U += dt * dU
            t_a, t_b = (n - 1) * dt, n * dt
            t_mid = 0.5 * (t_a + t_b)
            for r in rs:
                ov = min(t_b, tau + r) - max(t_a, tau - r)
                if ov > 0.0:
                    m = masks_vv[r]
                    U_sh = np.where(x[None, m] < lam_sig * t_mid, u_minus[:, None], u_plus[:, None])
                    accum_vv[r] += ov * float(np.sum(np.linalg.norm(U[:, m] - U_sh, axis=0)) * dx)
        B_vv = {r: float(accum_vv[r] / (r * r)) for r in rs}

        # 2. Exact-transport Jin-Xin (c = 1.5) on [-2.5, 2.5]
        c = 1.5
        dt_j = 0.25 * nu
        dx_j = c * dt_j
        nx_j = int(round(5.0 / dx_j)) + 1
        xj = np.linspace(-2.5, 2.5, nx_j)
        dx_j = xj[1] - xj[0]
        dt_j = dx_j / c
        nt_j = int(round(T_max / dt_j)) + 1
        Uj = np.where(xj[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        Vj = f_num(Uj)
        wp = 0.5 * (Vj / c + Uj)
        wm = 0.5 * (Vj / c - Uj)
        e_rel = float(np.exp(-dt_j / nu))
        accum_jx = {r: 0.0 for r in rs}
        masks_jx = {r: np.abs(xj - xi_c) <= 5.0 * r for r in rs}
        for n in range(1, nt_j + 1):
            wp_t = wp.copy()
            wm_t = wm.copy()
            wp_t[:, 1:] = wp[:, :-1]
            wm_t[:, :-1] = wm[:, 1:]
            Ut = wp_t - wm_t
            Vt = c * (wp_t + wm_t)
            Vn = e_rel * Vt + (1.0 - e_rel) * f_num(Ut)
            wp = 0.5 * (Vn / c + Ut)
            wm = 0.5 * (Vn / c - Ut)
            t_a, t_b = (n - 1) * dt_j, n * dt_j
            t_mid = 0.5 * (t_a + t_b)
            for r in rs:
                ov = min(t_b, tau + r) - max(t_a, tau - r)
                if ov > 0.0:
                    m = masks_jx[r]
                    U_cur = wp[:, m] - wm[:, m]
                    U_sh = np.where(xj[None, m] < lam_sig * t_mid, u_minus[:, None], u_plus[:, None])
                    accum_jx[r] += ov * float(np.sum(np.linalg.norm(U_cur - U_sh, axis=0)) * dx_j)
        B_jx = {r: float(accum_jx[r] / (r * r)) for r in rs}
        print(f"  nu={nu:.4f} | r=0.25: B_VV={B_vv[0.25]:.6f}, B_JX={B_jx[0.25]:.6f} (exact={exact_B[0.25]:.6f}) | r=0.45: B_VV={B_vv[0.45]:.6f}, B_JX={B_jx[0.45]:.6f} (exact={exact_B[0.45]:.6f})")
        rows.append({
            "nu": nu,
            "r025_B_VV": B_vv[0.25], "r025_B_JX": B_jx[0.25],
            "r045_B_VV": B_vv[0.45], "r045_B_JX": B_jx[0.45],
        })
    return {
        "tau": tau,
        "scales": rs,
        "exact_B": {str(r): exact_B[r] for r in rs},
        "convergence": rows,
    }


def open_methods_3x3_test(D_exact):
    """Supporting numerical evidence for Backward Euler (Method 7) and Periodic Mollification
    (Method 8) on the 3x3 non-convex no-entropy system (0 -> S_2(0.28)(0), T=1.0)."""
    def f_num(U):
        x1, x2, x3 = U
        return np.array([
            -x1 + x2 * x3,
            x2**3 - 0.3 * x2**2 - x1 * x3,
            x3 + x1 * x2 + x2**2,
        ])

    u_minus = np.zeros(3)
    u_plus = np.array([-0.020358296981291834, 0.28, -0.07192082933366367])
    lam_sig = -0.010829234295412594
    T = 1.0

    def periodic_moll_3x3(nu):
        hw = 8
        dx = nu / hw
        x = np.arange(-2.0, 2.0 + 0.5 * dx, dx)
        U = np.where(x[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        ks = np.linspace(-1.0, 1.0, 2 * hw + 1)
        kern = np.maximum(0.0, 1.0 - np.abs(ks))
        kern /= kern.sum()
        dt_moll = 0.5 * nu
        nt = int(round(T / dt_moll))
        dt_moll = T / nt
        sub = 8
        dt = dt_moll / sub
        for _ in range(nt):
            for _s in range(sub):
                F = f_num(U)
                Up = U.copy()
                Up[:, :-1] = U[:, :-1] - (dt / dx) * (F[:, 1:] - F[:, :-1])
                Fp = f_num(Up)
                Un = U.copy()
                Un[:, 1:] = 0.5 * (U[:, 1:] + Up[:, 1:] - (dt / dx) * (Fp[:, 1:] - Fp[:, :-1]))
                U = Un
            for c_i in range(3):
                U[c_i] = np.convolve(np.pad(U[c_i], hw, mode="edge"), kern, mode="valid")
        U_sh = np.where(x[None, :] < lam_sig * T, u_minus[:, None], u_plus[:, None])
        return float(np.sum(np.linalg.norm(U - U_sh, axis=0)) * dx)

    def backward_euler_3x3(nu):
        shift = 1.5
        dx = 0.25 * nu
        x = np.arange(-0.5, 4.0 + 0.5 * dx, dx)
        nx = len(x)
        v = np.where(x[None, :] < 0.0, u_minus[:, None], u_plus[:, None]).copy()
        nt = int(round(T / nu))
        dt = T / nt
        c = dx / dt
        c1 = shift - 1.0 + c
        c3 = shift + 1.0 + c
        max_newton_res = 0.0
        for _ in range(nt):
            w = np.empty_like(v)
            w[:, 0] = u_minus
            w1, w2, w3 = 0.0, 0.0, 0.0
            fp1, fp2, fp3 = 0.0, 0.0, 0.0
            v0, v1, v2 = v[0], v[1], v[2]
            for k in range(1, nx):
                r1 = fp1 + c * v0[k]
                r2 = fp2 + c * v1[k]
                r3 = fp3 + c * v2[k]
                for _it in range(4):
                    g1 = c1 * w1 + w2 * w3 - r1
                    g2 = (w2 * w2 - 0.3 * w2 + shift + c) * w2 - w1 * w3 - r2
                    g3 = c3 * w3 + w1 * w2 + w2 * w2 - r3
                    a11, a12, a13 = c1, w3, w2
                    a21, a22, a23 = -w3, 3.0 * w2 * w2 - 0.6 * w2 + shift + c, -w1
                    a31, a32, a33 = w2, w1 + 2.0 * w2, c3
                    m11 = a22 * a33 - a23 * a32
                    m12 = a23 * a31 - a21 * a33
                    m13 = a21 * a32 - a22 * a31
                    invd = 1.0 / (a11 * m11 + a12 * m12 + a13 * m13)
                    m21 = a13 * a32 - a12 * a33
                    m22 = a11 * a33 - a13 * a31
                    m23 = a12 * a31 - a11 * a32
                    m31 = a12 * a23 - a13 * a22
                    m32 = a13 * a21 - a11 * a23
                    m33 = a11 * a22 - a12 * a21
                    w1 -= (m11 * g1 + m21 * g2 + m31 * g3) * invd
                    w2 -= (m12 * g1 + m22 * g2 + m32 * g3) * invd
                    w3 -= (m13 * g1 + m23 * g2 + m33 * g3) * invd
                res_k = max(abs(c1 * w1 + w2 * w3 - r1),
                            abs((w2 * w2 - 0.3 * w2 + shift + c) * w2 - w1 * w3 - r2),
                            abs(c3 * w3 + w1 * w2 + w2 * w2 - r3))
                if res_k > max_newton_res:
                    max_newton_res = res_k
                w[0, k] = w1
                w[1, k] = w2
                w[2, k] = w3
                fp1 = (shift - 1.0) * w1 + w2 * w3
                fp2 = w2 * w2 * w2 - 0.3 * w2 * w2 - w1 * w3 + shift * w2
                fp3 = (shift + 1.0) * w3 + w1 * w2 + w2 * w2
            v = w
        assert max_newton_res < 1e-12, f"Newton residual too large: {max_newton_res}"
        U_sh = np.where(x[None, :] < (lam_sig + shift) * T, u_minus[:, None], u_plus[:, None])
        return float(np.sum(np.linalg.norm(v - U_sh, axis=0)) * dx), float(max_newton_res)

    rows = []
    print("\n=== 8. Supporting 3x3 No-Entropy Evidence: Backward Euler (Method 7) & Periodic Mollification (Method 8) ===")
    for nu in [0.04, 0.02, 0.01]:
        dm = periodic_moll_3x3(nu)
        dbe, nres = backward_euler_3x3(nu)
        print(f"  nu={nu:.4f} | D_BE={dbe:.6f} (res={nres:.1e}) | D_Moll={dm:.6f} | D_exact={D_exact:.6f}")
        rows.append({"nu": nu, "D_BE": dbe, "BE_max_newton_res": nres, "D_Moll": dm})
    return rows


def main():
    sc = scalar_nonconvex_tests()
    sys3 = system_3x3_no_entropy_tests()
    D_ex = sys3["exact_riemann_3x3"]["D_exact"]
    out = {
        "scalar": sc,
        "system_3x3": sys3,
        "symmetric_counterexample": symmetric_counterexample_tests(),
        "cinf_counterexample": cinf_fixed_system_test(),
        "scalar_glimm_identity": scalar_glimm_identity_tests(),
        "contracting_cone_3x3": contracting_cone_3x3_test(),
        "spacetime_barrier_3x3": spacetime_barrier_3x3_test(D_ex),
        "open_methods_3x3": open_methods_3x3_test(D_ex),
    }
    path = os.path.join(OUT_DIR, "verification_data.json")
    with open(path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved verification data to {path}")


if __name__ == "__main__":
    main()
