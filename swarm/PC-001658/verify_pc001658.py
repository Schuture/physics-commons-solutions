#!/usr/bin/env python3
"""
Reproducible numerical verification suite for PC-001658:
"An approximate Liu shock admissibility condition"

Verifies:
1. Exact scalar identity int_{-1}^1 |U - R| dxi = 2 * Psi_Liu(u-, u+) for a
   non-convex scalar flux, and convergence of the Riemann-barrier distance
   as nu -> 0 across all 9 approximation schemes (Godunov, Glimm with base-10
   van der Corput sampling, front tracking, artificial viscosity, Jin-Xin
   relaxation, semidiscrete upwind MOL, backward Euler, periodic mollification,
   and state-dependent scalar diffusion eps*(b(u)*u_x)_x).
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
7. Direct numerical verification of Lemma 2 (even-mollifier C^1-pairing bound with a
   merely C^1 test function), Lemma 3 (time-continuity for degenerate scalar diffusion
   b(u) = u^2 >= 0), and continuous-time non-mesh strip (AL_eps) and (P_eps) residuals
   (both long and short strips) across scalar methods (Godunov, Glimm vdC10, Front Tracking,
   Backward Euler Conv. A & B, Periodic Mollification, degenerate Nonlinear Diffusion, and
   non-well-prepared Jin-Xin initial layer) and all 5 Theorem 6 3x3 no-entropy system
   methods (Glimm exact Lagrangian restart identity, Front Tracking physical-front
   mass-conservation identity and defect bound, Artificial Viscosity, Jin-Xin relaxation,
   semidiscrete Upwind MOL, plus black-box literal Definition 1 quadrature cross-checks).
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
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

    # Test all 9 methods on Riemann data u(0,x) = u_l (x<0), u_r (x>0), T=1.0, domain [-0.5, 1.5]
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

    def front_tracking_step(nu):
        # Exact sonic shock 0 -> s_t (speed lam_s) + rarefaction fronts of jump <= nu
        # connecting s_t to u_r with left speed f'(u_left)
        n_raref = int(np.ceil((u_r - s_t) / nu - 1e-12))
        states = [u_l] + list(np.linspace(s_t, u_r, n_raref + 1))
        speeds = [lam_s] + [float(fp(states[j])) for j in range(1, len(states) - 1)]
        D_ft = 0.0
        for j in range(len(speeds)):
            a = speeds[j] * T
            b = (speeds[j + 1] if j + 1 < len(speeds) else 1.0) * T
            u_val = states[j + 1]
            x_sh = lam * T
            if b <= x_sh:
                D_ft += (b - a) * abs(u_val - u_l)
            elif a >= x_sh:
                D_ft += (b - a) * abs(u_val - u_r)
            else:
                D_ft += (x_sh - a) * abs(u_val - u_l) + (b - x_sh) * abs(u_val - u_r)
        return float(D_ft)

    # Note: nu list spans 4x -> 8x -> 16x refinement (last resolution is beyond what we rely on!)
    nus = [0.04, 0.02, 0.01, 0.005, 0.0025]
    methods = [
        ("Godunov", godunov_step),
        ("Glimm(vdC10)", glimm_step),
        ("FrontTracking", front_tracking_step),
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
        "rh_residual": res_rh,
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

    # Locate sharp numerical heteroclinic transition d1* in [1e-7, 1e-6] via bisection
    lo_d1, hi_d1 = 1e-7, 1e-6
    for _ in range(18):
        mid_d1 = 0.5 * (lo_d1 + hi_d1)
        def rhs_b(xi, y, d1v=mid_d1):
            u, v = y
            return [(g(u) + Pp(u) * v - lam * u) / d1v, (-(1.0 + lam) * v + P(u))]
        sol_b = solve_ivp(rhs_b, [0.0, 500.0], [1e-5 * sigma, 0.0], method="Radau", rtol=1e-10, atol=1e-13)
        if abs(float(sol_b.y[0, -1]) / sigma - 1.0) < 1e-6:
            lo_d1 = mid_d1
        else:
            hi_d1 = mid_d1
    d1_trans = 0.5 * (lo_d1 + hi_d1)
    print(f"  Sharp numerical transition d1* = {d1_trans:.4e} (bracket [{lo_d1:.4e}, {hi_d1:.4e}])")

    return {
        "alpha": alpha, "sigma": sigma, "lam": lam, "d1_crit_analytic": d1_crit,
        "d1_transition_numeric": d1_trans,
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


def al_p_strip_checks():
    """Verify Lemma 2 (even-mollifier C^1-pairing), Lemma 3 (degenerate nonlinear diffusion
    time-continuity), and continuous-time non-mesh strip (AL_eps) and (P_eps) bounds across
    scalar methods and 3x3 no-entropy system methods."""
    from scipy.integrate import quad

    # --- A. Lemma 2: Even C^infty_c mollifier with merely C^1 test function ---
    def J_raw(y):
        return np.exp(-1.0 / (1.0 - y * y)) if abs(y) < 1.0 else 0.0

    Z_J = quad(J_raw, -1.0, 1.0, epsabs=1e-14, epsrel=1e-14)[0]
    kappa2 = quad(lambda y: y * y * J_raw(y) / Z_J, -1.0, 1.0, epsabs=1e-14, epsrel=1e-14)[0]
    gl24_x, gl24_w = np.polynomial.legendre.leggauss(24)

    def F_J(u):
        """CDF int_{-1}^u J(y) dy on [-1, 1] via 24-pt Gauss-Legendre."""
        if u <= -1.0:
            return 0.0
        if u >= 1.0:
            return 1.0
        mid = 0.5 * (u - 1.0)
        half = 0.5 * (u + 1.0)
        pts = mid + half * gl24_x
        vals = np.exp(-1.0 / (1.0 - pts * pts)) / Z_J
        return float(half * np.sum(gl24_w * vals))

    def phi_c1(x):
        if abs(x) >= 1.0:
            return 0.0
        chi = (1.0 - x * x) ** 3
        return (1.0 + 0.25 * x * abs(x)) * chi

    def phip_c1(x):
        if abs(x) >= 1.0:
            return 0.0
        chi = (1.0 - x * x) ** 3
        chip = -6.0 * x * (1.0 - x * x) ** 2
        return (0.5 * abs(x)) * chi + (1.0 + 0.25 * x * abs(x)) * chip

    xs_chk = np.linspace(-1.0, 1.0, 20001)
    phip_max = float(max(abs(phip_c1(float(xv))) for xv in xs_chk))
    jumps_w = [(0.0, 1.0), (0.3, -0.6)]
    tv_w = sum(abs(h) for _, h in jumps_w)
    lemma2_rows = []
    for nu in [0.08, 0.04, 0.02, 0.01]:
        val = 0.0
        for xj, hj in jumps_w:
            # Integrate hj * (F_J((x - xj)/nu) - 1_{x > xj}) * phi_c1(x) on [xj - nu, xj] and [xj, xj + nu]
            for a_s, b_s, ind in [(xj - nu, xj, 0.0), (xj, xj + nu, 1.0)]:
                mid = 0.5 * (a_s + b_s)
                half = 0.5 * (b_s - a_s)
                pts = mid + half * gl24_x
                integrand = np.array([hj * (F_J((float(xv) - xj) / nu) - ind) * phi_c1(float(xv)) for xv in pts])
                val += float(half * np.sum(gl24_w * integrand))
        bound = 0.5 * kappa2 * nu * nu * phip_max * tv_w
        lemma2_rows.append({
            "nu": nu, "abs_integral": abs(val), "lemma2_bound": bound,
            "ratio": abs(val) / bound,
        })

    # --- Shared scalar flux and smooth compactly supported test function for strips ---
    def f_sc(u):
        return 0.25 * u**3 - 0.15 * u**2 + 0.5 * u

    def fp_sc(u):
        return 0.75 * u**2 - 0.30 * u + 0.5

    def phi_strip(t, x):
        z = (x - 0.35) / 0.95
        m = np.abs(z) < 1.0
        chi = np.where(m, (1.0 - np.minimum(z * z, 1.0)) ** 3, 0.0)
        return np.cos(1.3 * t + 0.7 * x) * chi

    def phi_strip_dt(t, x):
        z = (x - 0.35) / 0.95
        m = np.abs(z) < 1.0
        chi = np.where(m, (1.0 - np.minimum(z * z, 1.0)) ** 3, 0.0)
        return -1.3 * np.sin(1.3 * t + 0.7 * x) * chi

    def phi_strip_dx(t, x):
        z = (x - 0.35) / 0.95
        m = np.abs(z) < 1.0
        zc = np.where(m, z, 0.0)
        chi = np.where(m, (1.0 - zc * zc) ** 3, 0.0)
        chip = np.where(m, -6.0 * zc * (1.0 - zc * zc) ** 2 / 0.95, 0.0)
        return -0.7 * np.sin(1.3 * t + 0.7 * x) * chi + np.cos(1.3 * t + 0.7 * x) * chip

    tg_n = np.linspace(0.0, 1.0, 401)[:, None]
    xg_n = np.linspace(-0.65, 1.35, 801)[None, :]
    phi_w1 = float(max(
        np.max(np.abs(phi_strip(tg_n, xg_n))),
        np.max(np.abs(phi_strip_dt(tg_n, xg_n))),
        np.max(np.abs(phi_strip_dx(tg_n, xg_n))),
    ))

    # --- B. Lemma 3: Degenerate scalar nonlinear diffusion b(u) = u^2 >= 0 ---
    M_sc = 0.5
    Lf_sc = float(fp_sc(0.5))
    b_max_deg = 0.25
    lemma3_rows = []
    for nu in [0.04, 0.02, 0.01]:
        dx = 0.004
        x = np.arange(-0.65, 1.35 + 0.5 * dx, dx)
        u = np.where(x < 0.0, 0.0, 0.5).copy()
        T_end = 0.55
        dt = min(0.22 * dx * dx / (nu * b_max_deg), 0.25 * dx / 0.7)
        nt = int(round(T_end / dt))
        dt = T_end / nt
        snaps = {}
        t_targets = [0.13, 0.20, 0.21, 0.53]
        p_res_acc = 0.0
        for step in range(1, nt + 1):
            t_a = (step - 1) * dt
            t_b = step * dt
            t_mid = 0.5 * (t_a + t_b)
            # Conservative upwind advection + conservative face-centered degenerate diffusion b(u)=u^2
            fl = f_sc(u)
            u_mid = 0.5 * (u[1:] + u[:-1])
            b_face = u_mid * u_mid
            diff_flux = b_face * (u[1:] - u[:-1]) / dx
            du = np.zeros_like(u)
            du[1:-1] = -(fl[1:-1] - fl[:-2]) / dx + nu * (diff_flux[1:] - diff_flux[:-1]) / dx
            ov = min(t_b, 0.53) - max(t_a, 0.13)
            if ov > 0.0:
                ph_x_face = phi_strip_dx(t_mid, 0.5 * (x[1:] + x[:-1]))
                p_res_acc += ov * nu * float(np.sum(diff_flux * ph_x_face) * dx)
            u = u + dt * du
            for tt in t_targets:
                if t_a < tt <= t_b + 1e-15 and tt not in snaps:
                    snaps[tt] = u.copy()
        al_short = float(np.sum(np.abs(snaps[0.21] - snaps[0.20])) * dx)
        al_long = float(np.sum(np.abs(snaps[0.53] - snaps[0.13])) * dx)
        h_s, h_l = 0.01, 0.40
        bnd_short_sharp = Lf_sc * M_sc * h_s + 4.0 * M_sc * np.sqrt(b_max_deg * nu * h_s)
        bnd_short_lin = (Lf_sc + 1.0) * M_sc * h_s + 4.0 * b_max_deg * M_sc * nu
        bnd_long_lin = (Lf_sc + 1.0) * M_sc * h_l + 4.0 * b_max_deg * M_sc * nu
        p_norm = abs(p_res_acc) / phi_w1
        p_bnd = b_max_deg * M_sc * nu * h_l
        lemma3_rows.append({
            "nu": nu,
            "AL_short": al_short, "AL_short_sharp_bound": bnd_short_sharp,
            "AL_short_lin_bound": bnd_short_lin,
            "AL_long": al_long, "AL_long_lin_bound": bnd_long_lin,
            "P_long_norm": p_norm, "P_long_bound": p_bnd, "P_ratio": p_norm / p_bnd,
        })

    # --- C. Scalar Backward Euler (Convention 1: u^nu(t) = U_m on (t_{m-1}, t_m]) ---
    gl8_x, gl8_w = np.polynomial.legendre.leggauss(8)
    gl8_x = 0.5 * (gl8_x + 1.0)
    gl8_w = 0.5 * gl8_w

    def eval_be_strip_residual(U_hist, x_grid, dx_v, nu_v, tau, taup):
        """Exact conservation residual R(tau, taup; phi) for piecewise-constant u^nu(t)=U_m on ((m-1)nu, m*nu]."""
        m_tau = int(np.ceil(tau / nu_v - 1e-12))
        m_taup = int(np.ceil(taup / nu_v - 1e-12))
        u_tau = U_hist[m_tau]
        u_taup = U_hist[m_taup]
        bdry = float(np.sum(u_tau * phi_strip(tau, x_grid) - u_taup * phi_strip(taup, x_grid)) * dx_v)
        vol = 0.0
        m_start = max(1, int(np.floor(tau / nu_v + 1e-12)) + 1)
        m_end = int(np.ceil(taup / nu_v - 1e-12))
        for m in range(m_start, m_end + 1):
            a_t = max(tau, (m - 1) * nu_v)
            b_t = min(taup, m * nu_v)
            if b_t <= a_t + 1e-15:
                continue
            Um = U_hist[m]
            fUm = f_sc(Um)
            ts = a_t + (b_t - a_t) * gl8_x
            for t_q, w_q in zip(ts, gl8_w):
                vol += (b_t - a_t) * w_q * float(np.sum(Um * phi_strip_dt(float(t_q), x_grid) + fUm * phi_strip_dx(float(t_q), x_grid)) * dx_v)
        return abs(bdry + vol)

    def eval_be_convB_residual(U_hist, x_grid, dx_v, nu_v, tau, taup):
        """Exact conservation residual R(tau, taup; phi) for right-continuous u^nu(t)=U_m on [m*nu, (m+1)*nu)."""
        m_tau = int(np.floor(tau / nu_v + 1e-12))
        m_taup = int(np.floor(taup / nu_v + 1e-12))
        u_tau = U_hist[m_tau]
        u_taup = U_hist[m_taup]
        bdry = float(np.sum(u_tau * phi_strip(tau, x_grid) - u_taup * phi_strip(taup, x_grid)) * dx_v)
        vol = 0.0
        m_start = int(np.floor(tau / nu_v + 1e-12))
        m_end = int(np.ceil(taup / nu_v - 1e-12)) - 1
        for m in range(m_start, m_end + 1):
            a_t = max(tau, m * nu_v)
            b_t = min(taup, (m + 1) * nu_v)
            if b_t <= a_t + 1e-15:
                continue
            Um = U_hist[m]
            fUm = f_sc(Um)
            ts = a_t + (b_t - a_t) * gl8_x
            for t_q, w_q in zip(ts, gl8_w):
                vol += (b_t - a_t) * w_q * float(np.sum(Um * phi_strip_dt(float(t_q), x_grid) + fUm * phi_strip_dx(float(t_q), x_grid)) * dx_v)
        return abs(bdry + vol)

    be_strip_rows = []
    for nu in [0.04, 0.02, 0.01]:
        dx = 0.002
        x = np.arange(-0.65, 1.35 + 0.5 * dx, dx)
        nt = int(round(1.0 / nu))
        U_hist = [np.where(x < 0.0, 0.0, 0.5).copy()]
        c = dx / nu
        v = U_hist[0].copy()
        for _ in range(nt):
            w = np.empty_like(v)
            w[0] = 0.0
            fk_prev = f_sc(w[0])
            for k in range(1, len(x)):
                rhs_k = fk_prev + c * v[k]
                wk = w[k - 1]
                for _it in range(6):
                    wk -= (f_sc(wk) + c * wk - rhs_k) / (fp_sc(wk) + c)
                w[k] = wk
                fk_prev = f_sc(wk)
            v = w
            U_hist.append(v.copy())
        eps_P_be = max(0.5 * Lf_sc * M_sc * nu, np.sqrt(3.0 * Lf_sc * M_sc * nu))
        eps_P_beB = max(0.5 * Lf_sc * M_sc * nu, np.sqrt(5.0 * Lf_sc * M_sc * nu))
        r_mesh_step = eval_be_strip_residual(U_hist, x, dx, nu, 0.40, 0.40 + nu) / phi_w1
        r_nonmesh_short = eval_be_strip_residual(U_hist, x, dx, nu, 0.40 + 0.1 * nu, 0.40 + 0.6 * nu) / phi_w1
        r_nonmesh_long = eval_be_strip_residual(U_hist, x, dx, nu, 0.13, 0.87) / phi_w1
        rB_mesh = eval_be_convB_residual(U_hist, x, dx, nu, 0.40, 0.40 + nu) / phi_w1
        rB_short = eval_be_convB_residual(U_hist, x, dx, nu, 0.40 + 0.1 * nu, 0.40 + 0.6 * nu) / phi_w1
        rB_long = eval_be_convB_residual(U_hist, x, dx, nu, 0.13, 0.87) / phi_w1
        bnd_short = eps_P_be * (0.5 * nu + eps_P_be)
        bnd_long = eps_P_be * (0.74 + eps_P_be)
        bndB_short = eps_P_beB * (0.5 * nu + eps_P_beB)
        bndB_long = eps_P_beB * (0.74 + eps_P_beB)
        m1_al = int(np.ceil(0.13 / nu - 1e-12))
        m2_al = int(np.ceil(0.87 / nu - 1e-12))
        al_be = float(np.sum(np.abs(U_hist[m2_al] - U_hist[m1_al])) * dx)
        be_strip_rows.append({
            "nu": nu,
            "P_mesh_1step": r_mesh_step,
            "P_nonmesh_short": r_nonmesh_short, "P_short_bound": bnd_short,
            "P_short_ratio": r_nonmesh_short / bnd_short,
            "P_nonmesh_long": r_nonmesh_long, "P_long_bound": bnd_long,
            "P_long_ratio": r_nonmesh_long / bnd_long,
            "P_convB_mesh_1step": rB_mesh,
            "P_convB_short": rB_short, "P_convB_short_ratio": rB_short / bndB_short,
            "P_convB_long": rB_long, "P_convB_long_ratio": rB_long / bndB_long,
            "AL_long": al_be, "AL_long_bound": Lf_sc * M_sc * (0.74 + nu),
        })

    # --- D. Scalar Godunov non-mesh strips [0.13, 0.87] and [0.397, 0.403] (straddling t=0.40) ---
    def rp_sc_full(ul, ur, xi):
        if abs(ul - ur) < 1e-15:
            return ul
        if ul < ur:
            if ul >= 0.2:
                if xi <= fp_sc(ul): return ul
                if xi >= fp_sc(ur): return ur
                return (0.30 + np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - xi)))) / 1.5
            elif ur <= 0.2:
                ls = (f_sc(ur) - f_sc(ul)) / (ur - ul)
                return ul if xi < ls else ur
            else:
                s_tan = 0.3 - 0.5 * ul
                if ur <= s_tan:
                    ls = (f_sc(ur) - f_sc(ul)) / (ur - ul)
                    return ul if xi < ls else ur
                ls = (f_sc(s_tan) - f_sc(ul)) / (s_tan - ul)
                if xi < ls: return ul
                if xi >= fp_sc(ur): return ur
                return (0.30 + np.sqrt(max(0.0, 0.09 - 3.0 * (0.5 - xi)))) / 1.5
        else:
            ls = (f_sc(ur) - f_sc(ul)) / (ur - ul)
            return ul if xi < ls else ur

    def rp_sc_full_bps(ul, ur):
        if ul >= ur - 1e-15:
            return []
        if ul >= 0.2:
            return [fp_sc(ul), fp_sc(ur)]
        if ur <= 0.2:
            return [(f_sc(ur) - f_sc(ul)) / (ur - ul)]
        s_tan = 0.3 - 0.5 * ul
        if ur <= s_tan:
            return [(f_sc(ur) - f_sc(ul)) / (ur - ul)]
        return [(f_sc(s_tan) - f_sc(ul)) / (s_tan - ul), fp_sc(ur)]

    godunov_strip_rows = []
    for nu in [0.04, 0.02, 0.01]:
        x = np.arange(-0.65, 1.35 + 0.5 * nu, nu)
        u = np.where(x < 0.0, 0.0, 0.5).copy()
        nt = int(round(1.0 / nu))
        res_long = 0.0
        res_short = 0.0
        for m_step in range(1, nt + 1):
            t_m = m_step * nu
            un = u.copy()
            un[1:] = u[1:] - (f_sc(u[1:]) - f_sc(u[:-1]))
            in_long = 0.13 < t_m <= 0.87
            in_short = 0.397 < t_m <= 0.403
            if in_long or in_short:
                step_int = 0.0
                for j in range(1, len(u)):
                    ul, ur = float(u[j - 1]), float(u[j])
                    if abs(ul - ur) < 1e-15:
                        continue
                    xj = float(x[j])
                    if xj + nu <= -0.65 or xj >= 1.35:
                        continue
                    pts = sorted([0.0, 1.0] + [bp for bp in rp_sc_full_bps(ul, ur) if 0.0 < bp < 1.0])
                    u_avg = float(un[j])
                    for a_s, b_s in zip(pts[:-1], pts[1:]):
                        if b_s - a_s < 1e-15:
                            continue
                        sn = a_s + (b_s - a_s) * gl8_x
                        r_vals = np.array([rp_sc_full(ul, ur, float(sv)) for sv in sn])
                        ph_vals = phi_strip(t_m, xj + sn * nu)
                        step_int += nu * (b_s - a_s) * float(np.sum(gl8_w * (r_vals - u_avg) * ph_vals))
                if in_long:
                    res_long += step_int
                if in_short:
                    res_short += step_int
            u = un
        p_long = abs(res_long) / phi_w1
        p_short = abs(res_short) / phi_w1
        bnd_long = M_sc * nu * (0.74 + nu)
        bnd_short = M_sc * nu * (0.006 + nu)
        godunov_strip_rows.append({
            "nu": nu,
            "P_long": p_long, "P_long_bound": bnd_long, "P_long_ratio": p_long / bnd_long,
            "P_short": p_short, "P_short_bound": bnd_short, "P_short_ratio": p_short / bnd_short,
        })

    # --- E. Scalar Glimm (vdC base-10, rescaled 0.8*f, multi-wave cancelling datum) on non-mesh strips ---
    scale_g = 0.8
    def fs_g(u): return scale_g * f_sc(u)
    def fps_g(u): return scale_g * fp_sc(u)

    def rp_g(ul, ur, xi):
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

    def rp_g_bps(ul, ur):
        if ul < ur:
            if ul >= 0.2: return [fps_g(ul), fps_g(ur)]
            if ur <= 0.2: return [(fs_g(ur) - fs_g(ul)) / (ur - ul)]
            s_tan = 0.3 - 0.5 * ul
            if ur <= s_tan: return [(fs_g(ur) - fs_g(ul)) / (ur - ul)]
            return [(fs_g(s_tan) - fs_g(ul)) / (s_tan - ul), fps_g(ur)]
        else:
            if ul <= 0.2: return [fps_g(ul), fps_g(ur)]
            if ur >= 0.2: return [(fs_g(ur) - fs_g(ul)) / (ur - ul)]
            s_tan = 0.3 - 0.5 * ul
            if ur >= s_tan: return [(fs_g(ur) - fs_g(ul)) / (ur - ul)]
            return [(fs_g(s_tan) - fs_g(ul)) / (s_tan - ul), fps_g(ur)]

    M_gl = 1.25
    fpp_g = scale_g * 0.45
    C_Gl_val = 12.0 * 10.0 * M_gl + (8.0 / 3.0) * (3.0 + 2.0 * np.log(2.0)) * fpp_g * M_gl**2
    glimm_strip_rows = []
    for nu in [0.02, 0.01, 0.005]:
        x = np.arange(-0.65, 1.35 + 0.5 * nu, nu)
        u = np.where(x < -1e-12, 0.0, np.where(x < 0.02 - 1e-12, 0.5, np.where(x < 0.04 - 1e-12, 0.1, 0.45)))
        nt = int(round(1.0 / nu))
        thetas = van_der_corput(nt, base=10)
        res_long = 0.0
        res_short = 0.0
        for m_step in range(1, nt + 1):
            t_m = m_step * nu
            th_m = float(thetas[m_step - 1])
            un = u.copy()
            in_long = 0.13 < t_m <= 0.87
            in_short = 0.397 < t_m <= 0.403
            step_int = 0.0
            for j in range(1, len(u)):
                ul, ur = float(u[j - 1]), float(u[j])
                u_new = rp_g(ul, ur, th_m)
                un[j] = u_new
                if (in_long or in_short) and abs(ul - ur) > 1e-15:
                    xj = float(x[j])
                    if xj + nu <= -0.65 or xj >= 1.35:
                        continue
                    pts = sorted([0.0, 1.0] + [bp for bp in rp_g_bps(ul, ur) if 0.0 < bp < 1.0])
                    for a_s, b_s in zip(pts[:-1], pts[1:]):
                        if b_s - a_s < 1e-15:
                            continue
                        sn = a_s + (b_s - a_s) * gl8_x
                        r_vals = np.array([rp_g(ul, ur, float(sv)) for sv in sn])
                        ph_vals = phi_strip(t_m, xj + sn * nu)
                        step_int += nu * (b_s - a_s) * float(np.sum(gl8_w * (r_vals - u_new) * ph_vals))
            if in_long:
                res_long += step_int
            if in_short:
                res_short += step_int
            u = un
        eps_gl = max(C_Gl_val, 1.0) * (nu ** (1.0 / 3.0)) * (np.log10(1.0 / nu) + 2.0)
        p_long = abs(res_long) / phi_w1
        p_short = abs(res_short) / phi_w1
        glimm_strip_rows.append({
            "nu": nu,
            "P_long": p_long, "P_long_bound": eps_gl * (0.74 + eps_gl),
            "P_long_ratio": p_long / (eps_gl * (0.74 + eps_gl)),
            "P_short": p_short, "P_short_bound": eps_gl * (0.006 + eps_gl),
            "P_short_ratio": p_short / (eps_gl * (0.006 + eps_gl)),
        })

    # --- F. Scalar Periodic Mollification (even C^infty bump J, dt = 0.5*nu) on non-mesh strip [0.13, 0.87] ---
    moll_strip_rows = []
    c_m = 0.5
    for nu in [0.04, 0.02, 0.01]:
        hw = 16
        dx = nu / hw
        x = np.arange(-0.65, 1.35 + 0.5 * dx, dx)
        ks = np.linspace(-1.0, 1.0, 2 * hw + 1)
        kern = np.array([J_raw(float(kv)) for kv in ks])
        kern /= np.sum(kern)
        u = np.where(x < 0.0, 0.0, 0.5).copy()
        u = np.convolve(np.pad(u, hw, mode="edge"), kern, mode="valid")
        dt_m = c_m * nu
        nt = int(round(1.0 / dt_m))
        sub = 8
        dt = dt_m / sub
        res_long = 0.0
        for m_step in range(1, nt + 1):
            t_m = m_step * dt_m
            for _s in range(sub):
                fl = f_sc(u)
                up = u.copy()
                up[:-1] = u[:-1] - (dt / dx) * (fl[1:] - fl[:-1])
                flp = f_sc(up)
                un = u.copy()
                un[1:] = 0.5 * (u[1:] + up[1:] - (dt / dx) * (flp[1:] - flp[:-1]))
                u = un
            u_moll = np.convolve(np.pad(u, hw, mode="edge"), kern, mode="valid")
            if 0.13 < t_m <= 0.87:
                res_long += float(np.sum((u - u_moll) * phi_strip(t_m, x)) * dx)
            u = u_moll
        p_long = abs(res_long) / phi_w1
        bnd_long = (kappa2 / (2.0 * c_m)) * M_sc * nu * (0.74 + c_m * nu)
        moll_strip_rows.append({
            "nu": nu, "P_long": p_long, "P_long_bound": bnd_long, "P_long_ratio": p_long / bnd_long,
        })

    # --- G. 3x3 Non-Convex No-Entropy System (Methods 4, 5, 6) on non-mesh strip [0.13, 0.87] ---
    def f3(U):
        x1, x2, x3 = U
        return np.array([
            -x1 + x2 * x3,
            x2**3 - 0.3 * x2**2 - x1 * x3,
            x3 + x1 * x2 + x2**2,
        ])

    u_m3 = np.zeros(3)
    u_p3 = np.array([-0.020358296981291834, 0.28, -0.07192082933366367])
    M3 = float(np.linalg.norm(u_p3 - u_m3))  # ~0.2898

    def phi3(t, x, shift_x=0.0):
        z = (x - shift_x) / 1.8
        m = np.abs(z) < 1.0
        chi = np.where(m, (1.0 - np.minimum(z * z, 1.0)) ** 3, 0.0)
        return np.cos(1.1 * t + 0.6 * (x - shift_x)) * chi

    def phi3_dx(t, x, shift_x=0.0):
        z = (x - shift_x) / 1.8
        m = np.abs(z) < 1.0
        zc = np.where(m, z, 0.0)
        chi = np.where(m, (1.0 - zc * zc) ** 3, 0.0)
        chip = np.where(m, -6.0 * zc * (1.0 - zc * zc) ** 2 / 1.8, 0.0)
        return -0.6 * np.sin(1.1 * t + 0.6 * (x - shift_x)) * chi + np.cos(1.1 * t + 0.6 * (x - shift_x)) * chip

    def phi3_dt(t, x, shift_x=0.0):
        z = (x - shift_x) / 1.8
        m = np.abs(z) < 1.0
        chi = np.where(m, (1.0 - np.minimum(z * z, 1.0)) ** 3, 0.0)
        return -1.1 * np.sin(1.1 * t + 0.6 * (x - shift_x)) * chi

    t3g = np.linspace(0.0, 1.0, 301)[:, None]
    x3g = np.linspace(-1.8, 1.8, 721)[None, :]
    phi3_w1 = float(max(
        np.max(np.abs(phi3(t3g, x3g))),
        np.max(np.abs(phi3_dt(t3g, x3g))),
        np.max(np.abs(phi3_dx(t3g, x3g))),
    ))

    sys3_strip_rows = []
    tau_a, tau_b = 0.13, 0.87
    dt_strip = tau_b - tau_a
    for nu in [0.008, 0.004, 0.002]:
        # 1. Artificial Viscosity (Method 4)
        dx = 0.005 if nu == 0.002 else 0.01
        nx = int(round(4.0 / dx)) + 1
        x = np.linspace(-2.0, 2.0, nx)
        dx = x[1] - x[0]
        U = np.where(x[None, :] < 0.0, u_m3[:, None], u_p3[:, None]).copy()
        dt = min(0.2 * dx * dx / nu, 0.2 * dx / 1.5)
        nt = int(round(0.9 / dt))
        dt = 0.9 / nt
        Ua_vv = None
        Ub_vv = None
        R_vv = np.zeros(3)
        for n_s in range(1, nt + 1):
            t_0, t_1 = (n_s - 1) * dt, n_s * dt
            t_m = 0.5 * (t_0 + t_1)
            ov = min(t_1, tau_b) - max(t_0, tau_a)
            if ov > 0.0:
                ux_face = (U[:, 1:] - U[:, :-1]) / dx
                phx = phi3_dx(t_m, 0.5 * (x[1:] + x[:-1]))
                R_vv += ov * nu * np.sum(ux_face * phx[None, :], axis=1) * dx
            F = f3(U)
            dU = np.zeros_like(U)
            dU[:, 1:-1] = -(F[:, 2:] - F[:, :-2]) / (2.0 * dx) + nu * (U[:, 2:] - 2.0 * U[:, 1:-1] + U[:, :-2]) / (dx * dx)
            U += dt * dU
            if t_0 < tau_a <= t_1 + 1e-15 and Ua_vv is None:
                Ua_vv = U.copy()
            if t_0 < tau_b <= t_1 + 1e-15 and Ub_vv is None:
                Ub_vv = U.copy()
        al_vv = float(np.sum(np.linalg.norm(Ub_vv - Ua_vv, axis=0)) * dx)
        p_vv = float(np.linalg.norm(R_vv)) / phi3_w1

        # 2. Jin-Xin relaxation (Method 5, equilibrium data v(0) = f(u(0)), c = 1.5)
        c_jx = 1.5
        dt_j = 0.25 * nu
        dx_j = c_jx * dt_j
        nx_j = int(round(4.0 / dx_j)) + 1
        xj = np.linspace(-2.0, 2.0, nx_j)
        dx_j = xj[1] - xj[0]
        dt_j = dx_j / c_jx
        nt_j = int(round(0.9 / dt_j)) + 1
        Uj = np.where(xj[None, :] < 0.0, u_m3[:, None], u_p3[:, None]).copy()
        Vj = f3(Uj)
        wp = 0.5 * (Vj / c_jx + Uj)
        wm = 0.5 * (Vj / c_jx - Uj)
        e_rel = float(np.exp(-dt_j / nu))
        Ua_jx = None
        Ub_jx = None
        R_jx = np.zeros(3)
        for n_s in range(1, nt_j + 1):
            t_0, t_1 = (n_s - 1) * dt_j, n_s * dt_j
            t_m = 0.5 * (t_0 + t_1)
            wp_t = wp.copy()
            wm_t = wm.copy()
            wp_t[:, 1:] = wp[:, :-1]
            wm_t[:, :-1] = wm[:, 1:]
            Ut = wp_t - wm_t
            Vt = c_jx * (wp_t + wm_t)
            Vn = e_rel * Vt + (1.0 - e_rel) * f3(Ut)
            wp = 0.5 * (Vn / c_jx + Ut)
            wm = 0.5 * (Vn / c_jx - Ut)
            ov = min(t_1, tau_b) - max(t_0, tau_a)
            if ov > 0.0:
                z_cur = 0.5 * (Vt + Vn) - f3(Ut)
                phx = phi3_dx(t_m, xj)
                R_jx += ov * np.sum(-z_cur * phx[None, :], axis=1) * dx_j
            if t_0 < tau_a <= t_1 + 1e-15 and Ua_jx is None:
                Ua_jx = Ut.copy()
            if t_0 < tau_b <= t_1 + 1e-15 and Ub_jx is None:
                Ub_jx = Ut.copy()
        al_jx = float(np.sum(np.linalg.norm(Ub_jx - Ua_jx, axis=0)) * dx_j)
        p_jx = float(np.linalg.norm(R_jx)) / phi3_w1

        # 3. Semidiscrete upwind MOL (Method 6, shifted +1.5*u)
        shift_m = 1.5
        dx_m = nu
        xm = np.arange(-0.5, 4.0 + 0.5 * dx_m, dx_m)
        Um = np.where(xm[None, :] < 0.0, u_m3[:, None], u_p3[:, None]).copy()
        dt_m = 0.25 * dx_m / 2.8
        nt_m = int(round(0.9 / dt_m))
        dt_m = 0.9 / nt_m
        def rhs_m3(Y):
            Fm = f3(Y) + shift_m * Y
            dm = np.zeros_like(Y)
            dm[:, 1:] = -(Fm[:, 1:] - Fm[:, :-1]) / nu
            return dm
        Ua_mol = None
        Ub_mol = None
        R_mol = np.zeros(3)
        for n_s in range(1, nt_m + 1):
            t_0, t_1 = (n_s - 1) * dt_m, n_s * dt_m
            t_m = 0.5 * (t_0 + t_1)
            ov = min(t_1, tau_b) - max(t_0, tau_a)
            if ov > 0.0:
                Fm = f3(Um) + shift_m * Um
                dF = Fm[:, 1:] - Fm[:, :-1]
                # Exact cell average bar_phi_m - phi(x_m) via 8-pt GL on [x_m, x_m + nu]
                ph_left = phi3(t_m, xm[1:], shift_x=1.5)
                ph_avg = np.zeros_like(ph_left)
                for qx, qw in zip(gl8_x, gl8_w):
                    ph_avg += qw * phi3(t_m, xm[1:] + qx * dx_m, shift_x=1.5)
                R_mol += ov * np.sum(dF * (ph_avg - ph_left)[None, :], axis=1)
            k1 = rhs_m3(Um)
            Um = Um + dt_m * rhs_m3(Um + 0.5 * dt_m * k1)
            if t_0 < tau_a <= t_1 + 1e-15 and Ua_mol is None:
                Ua_mol = Um.copy()
            if t_0 < tau_b <= t_1 + 1e-15 and Ub_mol is None:
                Ub_mol = Um.copy()
        al_mol = float(np.sum(np.linalg.norm(Ub_mol - Ua_mol, axis=0)) * dx_m)
        p_mol = float(np.linalg.norm(R_mol)) / phi3_w1
        sys3_strip_rows.append({
            "nu": nu,
            "VV_AL": al_vv, "VV_P": p_vv, "VV_P_bound": M3 * nu * dt_strip,
            "JX_AL": al_jx, "JX_P": p_jx, "JX_P_bound": (c_jx * c_jx) * M3 * nu * dt_strip,
            "MOL_AL": al_mol, "MOL_P": p_mol, "MOL_P_bound": 0.5 * 2.6 * M3 * nu * dt_strip,
        })

    # --- H. 3x3 No-Entropy Glimm Lagrangian Restart Identity (Method 2), 3x3 Front Tracking Defect (Method 3),
    #        and Scalar Non-Well-Prepared Jin-Xin Initial Layer (Method 5 Remark) ---
    def A3_mat(pt):
        x1, x2, x3 = pt
        return np.array([
            [-1.0, x3, x2],
            [-x3, 3.0 * x2**2 - 0.6 * x2, -x1],
            [x2, x1 + 2.0 * x2, 1.0],
        ])

    def eig3_sorted(pt):
        vals, vecs = np.linalg.eig(A3_mat(pt))
        vals = np.real(vals)
        vecs = np.real(vecs)
        idx = np.argsort(vals)
        vals = vals[idx]
        vecs = vecs[:, idx]
        for k in range(3):
            if vecs[k, k] < 0:
                vecs[:, k] *= -1.0
        return vals, vecs

    def rh3_fam(uL, fam, s):
        others = [k for k in range(3) if k != fam]
        lam0 = eig3_sorted(uL)[0][fam]
        def res_fn(z):
            u = uL.copy()
            u[fam] = uL[fam] + s
            u[others[0]], u[others[1]] = z[0], z[1]
            return f3(u) - f3(uL) - z[2] * (u - uL)
        sol = root(res_fn, [uL[others[0]], uL[others[1]], lam0], tol=1e-14)
        u = uL.copy()
        u[fam] = uL[fam] + s
        u[others[0]], u[others[1]] = sol.x[0], sol.x[1]
        return u, float(sol.x[2])

    def raref3_fam(uL, fam, s):
        if abs(s) < 1e-15:
            return uL.copy(), float(eig3_sorted(uL)[0][fam])
        sol = solve_ivp(lambda tau, u: eig3_sorted(u)[1][:, fam] / eig3_sorted(u)[1][fam, fam],
                        [0.0, s], uL, method="DOP853", rtol=1e-13, atol=1e-15)
        return sol.y[:, -1], float(eig3_sorted(sol.y[:, -1])[0][fam])

    def sonic3_2(w1):
        sol = root(lambda sa: [rh3_fam(w1, 1, float(sa[0]))[1] - eig3_sorted(rh3_fam(w1, 1, float(sa[0]))[0])[0][1]],
                   [0.16], tol=1e-13)
        s_t = float(sol.x[0])
        u_t, l_t = rh3_fam(w1, 1, s_t)
        return s_t, u_t, l_t

    def rp3_res(p):
        w1_v, _ = rh3_fam(u_m3, 0, p[0])
        _, u_t_v, _ = sonic3_2(w1_v)
        w2_v, _ = raref3_fam(u_t_v, 1, p[1])
        w3_v, _ = rh3_fam(w2_v, 2, p[2])
        return w3_v - u_p3

    sol_rp3 = root(rp3_res, [0.0, 0.13, 0.0], tol=1e-13)
    s1_3, s2r_3, s3_3 = [float(v) for v in sol_rp3.x]
    w1_3, l1_3 = rh3_fam(u_m3, 0, s1_3)
    _, u_t3, l_t3 = sonic3_2(w1_3)
    w2_3, l2e_3 = raref3_fam(u_t3, 1, s2r_3)
    _, l3_3 = rh3_fam(w2_3, 2, s3_3)
    sol2_3 = solve_ivp(lambda tau, u: eig3_sorted(u)[1][:, 1] / eig3_sorted(u)[1][1, 1],
                       [0.0, s2r_3], u_t3, method="DOP853", rtol=1e-13, atol=1e-15, dense_output=True)
    taus3 = np.linspace(0.0, s2r_3, 1001)
    lam2s3 = np.array([eig3_sorted(sol2_3.sol(t))[0][1] for t in taus3])

    def R2_3(xi):
        t_v = root(lambda z: [eig3_sorted(sol2_3.sol(float(z[0])))[0][1] - xi],
                   [float(np.interp(xi, lam2s3, taus3))], tol=1e-13).x[0]
        return sol2_3.sol(t_v)

    # H1: Shifted & rescaled 3x3 Glimm Lagrangian restart identity: tilde_f = alpha*(f3 + 1.5*u), alpha=0.18
    alpha_g3 = 0.18
    shift_g3 = 1.5
    sl1 = alpha_g3 * (l1_3 + shift_g3)
    slt = alpha_g3 * (l_t3 + shift_g3)
    sl2e = alpha_g3 * (l2e_3 + shift_g3)
    sl3 = alpha_g3 * (l3_3 + shift_g3)
    assert 0.0 < sl1 < slt < sl2e < sl3 < 0.5

    def r3_scaled(xi):
        if xi < sl1:
            return u_m3
        if xi < slt:
            return w1_3
        if xi < sl2e:
            return R2_3(xi / alpha_g3 - shift_g3)
        if xi < sl3:
            return w2_3
        return u_p3

    # Exact cell average \int_0^1 r(xi) dxi using piecewise GL quadrature
    gl16_x, gl16_w = np.polynomial.legendre.leggauss(16)
    gl16_x = 0.5 * (gl16_x + 1.0)
    gl16_w = 0.5 * gl16_w
    int_r3 = (sl1 * u_m3 + (slt - sl1) * w1_3 + (sl3 - sl2e) * w2_3 + (1.0 - sl3) * u_p3).copy()
    for qx, qw in zip(gl16_x, gl16_w):
        xi_q = slt + (sl2e - slt) * float(qx)
        int_r3 += (sl2e - slt) * float(qw) * R2_3(xi_q / alpha_g3 - shift_g3)

    # Rarefaction integral \int_0^{s2r} u'(tau) * sigma(tau) dtau via GL16
    int_raref_sig = np.zeros(3)
    for qx, qw in zip(gl16_x, gl16_w):
        tau_q = s2r_3 * float(qx)
        u_q = sol2_3.sol(tau_q)
        vals_q, vecs_q = eig3_sorted(u_q)
        r_q = vecs_q[:, 1] / vecs_q[1, 1]
        sig_q = alpha_g3 * (vals_q[1] + shift_g3)
        int_raref_sig += s2r_3 * float(qw) * r_q * sig_q

    thetas_3x3 = [0.05, sl1, 0.18, slt, 0.5 * (slt + sl2e), 0.25 * slt + 0.75 * sl2e, 0.35, sl3, 0.75]
    max_err_glimm_3x3 = 0.0
    for th in thetas_3x3:
        lhs_v = r3_scaled(th) - int_r3
        # -\sum_k \int \vec{r}_k (1_{[0, \hat{\sigma}_k)}(\theta) - \hat{\sigma}_k) dw
        rhs_v = -(w1_3 - u_m3) * ((1.0 if th < sl1 else 0.0) - sl1)
        rhs_v -= (u_t3 - w1_3) * ((1.0 if th < slt else 0.0) - slt)
        rhs_v -= (u_p3 - w2_3) * ((1.0 if th < sl3 else 0.0) - sl3)
        # Rarefaction part: -\int_0^{s2r} u'(tau) (1_{th < sig(tau)} - sig(tau)) dtau
        if th <= slt:
            int_ind = w2_3 - u_t3
        elif th >= sl2e:
            int_ind = np.zeros(3)
        else:
            u_th = R2_3(th / alpha_g3 - shift_g3)
            int_ind = w2_3 - u_th
        rhs_v -= (int_ind - int_raref_sig)
        err_v = float(np.linalg.norm(lhs_v - rhs_v))
        max_err_glimm_3x3 = max(max_err_glimm_3x3, err_v)
    assert max_err_glimm_3x3 < 1e-13

    # H2: 3x3 Front Tracking physical-front defect identity & bound along the 2-rarefaction curve
    ft_3x3_rows = []
    for n_ft in [4, 8, 16]:
        edges = np.linspace(0.0, s2r_3, n_ft + 1)
        max_id_err = 0.0
        sum_defect = 0.0
        sum_tv = 0.0
        max_nu_ft = 0.0
        for j in range(n_ft):
            tL, tR = float(edges[j]), float(edges[j + 1])
            uL_a = sol2_3.sol(tL)
            uR_a = sol2_3.sol(tR)
            lamL_a = float(eig3_sorted(uL_a)[0][1])
            lamR_a = float(eig3_sorted(uR_a)[0][1])
            xdot_a = 0.5 * (lamL_a + lamR_a)
            nu_a = 0.25 * (lamR_a - lamL_a)  # 2*nu_a = half-width
            max_nu_ft = max(max_nu_ft, nu_a)
            defect_vec = xdot_a * (uR_a - uL_a) - (f3(uR_a) - f3(uL_a))
            # Exact integral \int_{lamL_a}^{lamR_a} (R_a(1, xi) - U_a(1, xi)) dxi
            int_diff = np.zeros(3)
            for a_i, b_i, u_ref in [(lamL_a, xdot_a, uL_a), (xdot_a, lamR_a, uR_a)]:
                for qx, qw in zip(gl16_x, gl16_w):
                    xi_q = a_i + (b_i - a_i) * float(qx)
                    int_diff += (b_i - a_i) * float(qw) * (R2_3(xi_q) - u_ref)
            max_id_err = max(max_id_err, float(np.linalg.norm(defect_vec - int_diff)))
            sum_defect += float(np.linalg.norm(defect_vec))
            # Exact TV of rarefaction sub-arc \int_{tL}^{tR} ||u'(tau)||_2 dtau
            tv_a = 0.0
            for qx, qw in zip(gl16_x, gl16_w):
                tau_q = tL + (tR - tL) * float(qx)
                vecs_q = eig3_sorted(sol2_3.sol(tau_q))[1]
                r_q = vecs_q[:, 1] / vecs_q[1, 1]
                tv_a += (tR - tL) * float(qw) * float(np.linalg.norm(r_q))
            sum_tv += tv_a
        bnd_ft = 4.0 * max_nu_ft * sum_tv
        assert max_id_err < 1e-13 and sum_defect <= bnd_ft
        ft_3x3_rows.append({
            "n_fronts": n_ft, "nu_eff": max_nu_ft, "max_identity_err": max_id_err,
            "sum_defect": sum_defect, "bound_4nu_TV": bnd_ft, "ratio": sum_defect / bnd_ft,
        })

    # H3: Scalar non-well-prepared Jin-Xin initial layer (v^nu(0) = 0 != f(u_bar)) on [0, 0.5] and [0, 0.05]
    jx_nwp_rows = []
    C_jx_nwp = 0.8 * float(f_sc(0.5))  # ||0 - f(u_bar)||_{L^1} for pulse 0.5 on [-0.4, 0.4]
    M_nwp = 1.0
    for nu in [0.04, 0.02, 0.01]:
        dt_j = 0.1 * nu
        dx_j = dt_j  # c = 1
        xj = np.arange(-1.0, 1.4 + 0.5 * dx_j, dx_j)
        Uj = np.where((xj >= -0.4) & (xj <= 0.4), 0.5, 0.0)
        Vj = np.zeros_like(Uj)  # non-well-prepared: v(0) = 0 != f(u(0))
        wp = 0.5 * (Vj + Uj)
        wm = 0.5 * (Vj - Uj)
        e_rel = float(np.exp(-dt_j / nu))
        nt_j = int(round(0.5 / dt_j))
        R_0_005 = 0.0
        R_0_050 = 0.0
        for n_s in range(1, nt_j + 1):
            t_0, t_1 = (n_s - 1) * dt_j, n_s * dt_j
            t_m = 0.5 * (t_0 + t_1)
            wp_t = wp.copy()
            wm_t = wm.copy()
            wp_t[1:] = wp[:-1]
            wm_t[:-1] = wm[1:]
            Ut = wp_t - wm_t
            Vt = wp_t + wm_t
            Vn = e_rel * Vt + (1.0 - e_rel) * f_sc(Ut)
            wp = 0.5 * (Vn + Ut)
            wm = 0.5 * (Vn - Ut)
            z_mid = 0.5 * (Vt + Vn) - f_sc(Ut)
            R_0_050 += dt_j * float(np.sum(-z_mid * phi_strip_dx(t_m, xj)) * dx_j)
            ov_005 = min(t_1, 0.05) - max(t_0, 0.0)
            if ov_005 > 0.0:
                t_m005 = 0.5 * (max(t_0, 0.0) + min(t_1, 0.05))
                R_0_005 += ov_005 * float(np.sum(-z_mid * phi_strip_dx(t_m005, xj)) * dx_j)
        p_005 = abs(R_0_005) / phi_w1
        p_050 = abs(R_0_050) / phi_w1
        eps_p_nwp = max(M_nwp * nu, np.sqrt(C_jx_nwp * nu))
        bnd_005 = eps_p_nwp * (0.05 + eps_p_nwp)
        bnd_050 = eps_p_nwp * (0.50 + eps_p_nwp)
        assert p_005 <= bnd_005 and p_050 <= bnd_050
        jx_nwp_rows.append({
            "nu": nu, "C_JX": C_jx_nwp, "eps_P": eps_p_nwp,
            "P_0_005": p_005, "bnd_0_005": bnd_005, "ratio_0_005": p_005 / bnd_005,
            "P_0_050": p_050, "bnd_0_050": bnd_050, "ratio_0_050": p_050 / bnd_050,
        })

    # H4: Scalar Front Tracking (Method 3) exact (AL_0) and literal Definition 1 vs IBP strip residual on [0.13, 0.87]
    s_tan_ft = 0.3
    lam_s_ft = (f_sc(s_tan_ft) - f_sc(0.0)) / s_tan_ft
    fpp_max_ft = 0.45
    ft_scalar_rows = []
    for nu in [0.04, 0.02, 0.01, 0.005, 0.0025]:
        n_raref = int(np.ceil((0.5 - s_tan_ft) / nu - 1e-12))
        states = [0.0] + list(np.linspace(s_tan_ft, 0.5, n_raref + 1))
        speeds = [lam_s_ft] + [float(fp_sc(states[j])) for j in range(1, len(states) - 1)]
        al_ft = sum(abs(states[j + 1] - states[j]) * speeds[j] * (tau_b - tau_a) for j in range(len(speeds)))
        R_ibp_ft = 0.0
        for j in range(len(speeds)):
            du = states[j + 1] - states[j]
            df = f_sc(states[j + 1]) - f_sc(states[j])
            defect = speeds[j] * du - df
            ts = tau_a + (tau_b - tau_a) * gl16_x
            R_ibp_ft += (tau_b - tau_a) * float(np.sum(gl16_w * defect * phi_strip(ts, speeds[j] * ts)))
        def eval_ft_slice(t_val, fn):
            xs_bp = [-0.60] + [sp * t_val for sp in speeds] + [1.30]
            tot = 0.0
            for idx in range(len(states)):
                xa, xb = xs_bp[idx], xs_bp[idx + 1]
                u_c = states[idx]
                xqs = xa + (xb - xa) * gl16_x
                tot += (xb - xa) * float(np.sum(gl16_w * fn(t_val, xqs, u_c)))
            return tot
        bdry_ft = (eval_ft_slice(tau_a, lambda t, x, u: u * phi_strip(t, x))
                   - eval_ft_slice(tau_b, lambda t, x, u: u * phi_strip(t, x)))
        vol_ft = 0.0
        ts = tau_a + (tau_b - tau_a) * gl16_x
        for t_q, w_q in zip(ts, gl16_w):
            vol_ft += (tau_b - tau_a) * float(w_q) * eval_ft_slice(
                float(t_q), lambda t, x, u: u * phi_strip_dt(t, x) + f_sc(u) * phi_strip_dx(t, x)
            )
        R_lit_ft = bdry_ft + vol_ft
        id_err_ft = abs(R_lit_ft - R_ibp_ft)
        p_lit_ft = abs(R_lit_ft) / phi_w1
        bnd_ft_sc = fpp_max_ft * M_sc * nu * (tau_b - tau_a)
        assert id_err_ft < 1e-14 and p_lit_ft <= bnd_ft_sc and al_ft <= Lf_sc * M_sc * (tau_b - tau_a)
        ft_scalar_rows.append({
            "nu": nu, "AL_long": al_ft, "AL_bound": Lf_sc * M_sc * (tau_b - tau_a),
            "P_lit": p_lit_ft, "P_bound": bnd_ft_sc, "P_ratio": p_lit_ft / bnd_ft_sc,
            "lit_vs_ibp_err": id_err_ft,
        })

    # H5: Independent black-box literal Definition 1 double-integral vs IBP cross-check on 3x3 (nu=0.008)
    nu_bb = 0.008
    # VV black-box
    dx_b = 0.01
    xb = np.linspace(-2.0, 2.0, int(round(4.0 / dx_b)) + 1)
    dx_b = xb[1] - xb[0]
    Ub = np.where(xb[None, :] < 0.0, u_m3[:, None], u_p3[:, None]).copy()
    dt_b = min(0.2 * dx_b * dx_b / nu_bb, 0.2 * dx_b / 1.5)
    nt_b = int(round(0.9 / dt_b))
    dt_b = 0.9 / nt_b
    Ua_b, Ub_b = None, None
    Ribp_vv_b, Rlit_vv_vol = np.zeros(3), np.zeros(3)
    for n_s in range(1, nt_b + 1):
        t_0, t_1 = (n_s - 1) * dt_b, n_s * dt_b
        Fb = f3(Ub)
        dUb = np.zeros_like(Ub)
        dUb[:, 1:-1] = -(Fb[:, 2:] - Fb[:, :-2]) / (2.0 * dx_b) + nu_bb * (Ub[:, 2:] - 2.0 * Ub[:, 1:-1] + Ub[:, :-2]) / (dx_b * dx_b)
        Un = Ub + dt_b * dUb
        if t_0 <= tau_a < t_1 and Ua_b is None:
            w = (tau_a - t_0) / dt_b
            Ua_b = (1.0 - w) * Ub + w * Un
        if t_0 <= tau_b < t_1 and Ub_b is None:
            w = (tau_b - t_0) / dt_b
            Ub_b = (1.0 - w) * Ub + w * Un
        ov_a, ov_b = max(t_0, tau_a), min(t_1, tau_b)
        if ov_b > ov_a:
            ov = ov_b - ov_a
            t_ov = 0.5 * (ov_a + ov_b)
            w = (t_ov - t_0) / dt_b
            Um_b = (1.0 - w) * Ub + w * Un
            ux_f = (Um_b[:, 1:] - Um_b[:, :-1]) / dx_b
            Ribp_vv_b += ov * nu_bb * np.sum(ux_f * phi3_dx(t_ov, 0.5 * (xb[1:] + xb[:-1]))[None, :], axis=1) * dx_b
            Rlit_vv_vol += ov * np.sum(Um_b * phi3_dt(t_ov, xb)[None, :] + f3(Um_b) * phi3_dx(t_ov, xb)[None, :], axis=1) * dx_b
        Ub = Un
    Rlit_vv_b = np.sum(Ua_b * phi3(tau_a, xb)[None, :] - Ub_b * phi3(tau_b, xb)[None, :], axis=1) * dx_b + Rlit_vv_vol
    # Jin-Xin black-box
    c_jx_b = 1.5
    dt_jb = 0.25 * nu_bb
    nx_jb = int(round(4.0 / (c_jx_b * dt_jb))) + 1
    xjb = np.linspace(-2.0, 2.0, nx_jb)
    dx_jb = xjb[1] - xjb[0]
    dt_jb = dx_jb / c_jx_b
    nt_jb = int(round(0.9 / dt_jb)) + 1
    Ujb = np.where(xjb[None, :] < 0.0, u_m3[:, None], u_p3[:, None]).copy()
    Vjb = f3(Ujb)
    wpb = 0.5 * (Vjb / c_jx_b + Ujb)
    wmb = 0.5 * (Vjb / c_jx_b - Ujb)
    e_rb = float(np.exp(-dt_jb / nu_bb))
    Ua_jb, Ub_jb = None, None
    Ribp_jx_b, Rlit_jx_vol = np.zeros(3), np.zeros(3)
    Up_jb = Ujb.copy()
    for n_s in range(1, nt_jb + 1):
        t_0, t_1 = (n_s - 1) * dt_jb, n_s * dt_jb
        wpt, wmt = wpb.copy(), wmb.copy()
        wpt[:, 1:] = wpb[:, :-1]
        wmt[:, :-1] = wmb[:, 1:]
        Utb = wpt - wmt
        Vtb = c_jx_b * (wpt + wmt)
        Vnb = e_rb * Vtb + (1.0 - e_rb) * f3(Utb)
        wpb = 0.5 * (Vnb / c_jx_b + Utb)
        wmb = 0.5 * (Vnb / c_jx_b - Utb)
        if t_0 <= tau_a < t_1 and Ua_jb is None:
            w = (tau_a - t_0) / dt_jb
            Ua_jb = (1.0 - w) * Up_jb + w * Utb
        if t_0 <= tau_b < t_1 and Ub_jb is None:
            w = (tau_b - t_0) / dt_jb
            Ub_jb = (1.0 - w) * Up_jb + w * Utb
        ov_a, ov_b = max(t_0, tau_a), min(t_1, tau_b)
        if ov_b > ov_a:
            ov = ov_b - ov_a
            t_ov = 0.5 * (ov_a + ov_b)
            w = (t_ov - t_0) / dt_jb
            Um_jb = (1.0 - w) * Up_jb + w * Utb
            zc = 0.5 * (Vtb + Vnb) - f3(Utb)
            Ribp_jx_b += ov * np.sum(-zc * phi3_dx(t_ov, xjb)[None, :], axis=1) * dx_jb
            Rlit_jx_vol += ov * np.sum(Um_jb * phi3_dt(t_ov, xjb)[None, :] + f3(Um_jb) * phi3_dx(t_ov, xjb)[None, :], axis=1) * dx_jb
        Up_jb = Utb
    Rlit_jx_b = np.sum(Ua_jb * phi3(tau_a, xjb)[None, :] - Ub_jb * phi3(tau_b, xjb)[None, :], axis=1) * dx_jb + Rlit_jx_vol
    # Upwind MOL black-box
    shift_mb = 1.5
    dx_mb = nu_bb
    xmb = np.arange(-0.5, 4.0 + 0.5 * dx_mb, dx_mb)
    Umb = np.where(xmb[None, :] < 0.0, u_m3[:, None], u_p3[:, None]).copy()
    dt_mb = 0.25 * dx_mb / 2.8
    nt_mb = int(round(0.9 / dt_mb))
    dt_mb = 0.9 / nt_mb
    gl4_x, gl4_w = np.polynomial.legendre.leggauss(4)
    gl4_x = 0.5 * (gl4_x + 1.0)
    gl4_w = 0.5 * gl4_w
    def rhs_mb(Y):
        Fm = f3(Y) + shift_mb * Y
        dm = np.zeros_like(Y)
        dm[:, 1:] = -(Fm[:, 1:] - Fm[:, :-1]) / nu_bb
        return dm
    def cell_avg_mb(fn, t_v):
        out_c = np.zeros(len(xmb))
        for qx, qw in zip(gl4_x, gl4_w):
            out_c += qw * fn(t_v, xmb + qx * dx_mb, shift_x=1.5)
        return out_c
    Ua_mb, Ub_mb = None, None
    Ribp_mol_b, Rlit_mol_vol = np.zeros(3), np.zeros(3)
    for n_s in range(1, nt_mb + 1):
        t_0, t_1 = (n_s - 1) * dt_mb, n_s * dt_mb
        k1 = rhs_mb(Umb)
        Unm = Umb + dt_mb * rhs_mb(Umb + 0.5 * dt_mb * k1)
        if t_0 <= tau_a < t_1 and Ua_mb is None:
            w = (tau_a - t_0) / dt_mb
            Ua_mb = (1.0 - w) * Umb + w * Unm
        if t_0 <= tau_b < t_1 and Ub_mb is None:
            w = (tau_b - t_0) / dt_mb
            Ub_mb = (1.0 - w) * Umb + w * Unm
        ov_a, ov_b = max(t_0, tau_a), min(t_1, tau_b)
        if ov_b > ov_a:
            ov = ov_b - ov_a
            t_ov = 0.5 * (ov_a + ov_b)
            w = (t_ov - t_0) / dt_mb
            Um_c = (1.0 - w) * Umb + w * Unm
            Fm = f3(Um_c) + shift_mb * Um_c
            dF = Fm[:, 1:] - Fm[:, :-1]
            ph_av = cell_avg_mb(phi3, t_ov)
            ph_l = phi3(t_ov, xmb, shift_x=1.5)
            Ribp_mol_b += ov * np.sum(dF * (ph_av[1:] - ph_l[1:])[None, :], axis=1)
            ph_dt_av = cell_avg_mb(phi3_dt, t_ov)
            ph_dx_i = phi3(t_ov, xmb + dx_mb, shift_x=1.5) - phi3(t_ov, xmb, shift_x=1.5)
            Rlit_mol_vol += ov * (np.sum(Um_c * ph_dt_av[None, :], axis=1) * dx_mb + np.sum(Fm * ph_dx_i[None, :], axis=1))
        Umb = Unm
    Rlit_mol_b = (np.sum(Ua_mb * cell_avg_mb(phi3, tau_a)[None, :], axis=1)
                  - np.sum(Ub_mb * cell_avg_mb(phi3, tau_b)[None, :], axis=1)) * dx_mb + Rlit_mol_vol
    blackbox_3x3 = {
        "nu": nu_bb,
        "VV_lit": float(np.linalg.norm(Rlit_vv_b)) / phi3_w1,
        "VV_ibp": float(np.linalg.norm(Ribp_vv_b)) / phi3_w1,
        "VV_rel_diff": float(np.linalg.norm(Rlit_vv_b - Ribp_vv_b) / np.linalg.norm(Ribp_vv_b)),
        "JX_lit": float(np.linalg.norm(Rlit_jx_b)) / phi3_w1,
        "JX_ibp": float(np.linalg.norm(Ribp_jx_b)) / phi3_w1,
        "JX_rel_diff": float(np.linalg.norm(Rlit_jx_b - Ribp_jx_b) / np.linalg.norm(Ribp_jx_b)),
        "MOL_lit": float(np.linalg.norm(Rlit_mol_b)) / phi3_w1,
        "MOL_ibp": float(np.linalg.norm(Ribp_mol_b)) / phi3_w1,
        "MOL_rel_diff": float(np.linalg.norm(Rlit_mol_b - Ribp_mol_b) / np.linalg.norm(Ribp_mol_b)),
    }
    assert blackbox_3x3["VV_rel_diff"] < 1e-2 and blackbox_3x3["JX_rel_diff"] < 1e-3 and blackbox_3x3["MOL_rel_diff"] < 1e-3

    print("\n=== 9. Lemma 2, Lemma 3, and Continuous-Time Non-Mesh Strip (AL_eps) & (P_eps) Checks ===")
    print(f"  Lemma 2 (even C^infty bump, kappa2={kappa2:.6f}, merely C^1 phi, ||phi'||={phip_max:.4f}, TV(w)={tv_w}):")
    for r in lemma2_rows:
        print(f"    nu={r['nu']:.4f}: |int|={r['abs_integral']:.3e} <= {r['lemma2_bound']:.3e} (ratio={r['ratio']:.4f})")
    print("  Lemma 3 (degenerate scalar diffusion b(u)=u^2 >= 0, h_short=0.01, h_long=0.40):")
    for r in lemma3_rows:
        print(f"    nu={r['nu']:.4f}: AL_s={r['AL_short']:.5f}<={r['AL_short_lin_bound']:.5f}, AL_l={r['AL_long']:.5f}<={r['AL_long_lin_bound']:.5f}, P_l={r['P_long_norm']:.3e}<={r['P_long_bound']:.3e}")
    print("  Backward Euler non-mesh strips (Conv A (t_{m-1},t_m] & Conv B [t_m,t_{m+1})):")
    for r in be_strip_rows:
        print(f"    nu={r['nu']:.4f}: A[1step={r['P_mesh_1step']:.3e}, short={r['P_nonmesh_short']:.3e} ({r['P_short_ratio']:.4f}), long={r['P_nonmesh_long']:.3e} ({r['P_long_ratio']:.4f})] | B[short={r['P_convB_short']:.3e} ({r['P_convB_short_ratio']:.4f}), long={r['P_convB_long']:.3e} ({r['P_convB_long_ratio']:.4f})] | AL={r['AL_long']:.4f}<={r['AL_long_bound']:.4f}")
    print("  Scalar Front Tracking (Method 3) exact (AL_0) & literal Definition 1 vs IBP on [0.13,0.87]:")
    for r in ft_scalar_rows:
        print(f"    nu={r['nu']:.4f}: AL={r['AL_long']:.4f}<={r['AL_bound']:.4f}, P_lit={r['P_lit']:.3e}<={r['P_bound']:.3e} (ratio={r['P_ratio']:.4f}, |lit-ibp|={r['lit_vs_ibp_err']:.2e})")
    print("  Scalar Godunov non-mesh strips ([0.13,0.87] and [0.397,0.403] straddling t=0.40):")
    for r in godunov_strip_rows:
        print(f"    nu={r['nu']:.4f}: long={r['P_long']:.3e}<={r['P_long_bound']:.3e} (ratio={r['P_long_ratio']:.4f}), short={r['P_short']:.3e}<={r['P_short_bound']:.3e} (ratio={r['P_short_ratio']:.4f})")
    print("  Scalar Glimm (vdC10, multi-wave cancelling) non-mesh strips ([0.13,0.87] and [0.397,0.403]):")
    for r in glimm_strip_rows:
        print(f"    nu={r['nu']:.4f}: long={r['P_long']:.3e} (ratio={r['P_long_ratio']:.2e}), short={r['P_short']:.3e} (ratio={r['P_short_ratio']:.2e})")
    print("  Scalar Periodic Mollification (even C^infty bump, dt=0.5*nu) non-mesh strip [0.13,0.87]:")
    for r in moll_strip_rows:
        print(f"    nu={r['nu']:.4f}: long={r['P_long']:.3e}<={r['P_long_bound']:.3e} (ratio={r['P_long_ratio']:.4f})")
    print("  3x3 No-Entropy System non-mesh strip [0.13,0.87] (VV, Jin-Xin eq., shifted MOL):")
    for r in sys3_strip_rows:
        print(f"    nu={r['nu']:.4f}: VV P={r['VV_P']:.3e}<={r['VV_P_bound']:.3e} (AL={r['VV_AL']:.4f}) | JX P={r['JX_P']:.3e}<={r['JX_P_bound']:.3e} (AL={r['JX_AL']:.4f}) | MOL P={r['MOL_P']:.3e}<={r['MOL_P_bound']:.3e} (AL={r['MOL_AL']:.4f})")
    print(f"  Black-box literal Definition 1 vs IBP cross-check on 3x3 (nu=0.008): VV rel={blackbox_3x3['VV_rel_diff']:.2e}, JX rel={blackbox_3x3['JX_rel_diff']:.2e}, MOL rel={blackbox_3x3['MOL_rel_diff']:.2e}")
    print(f"  3x3 No-Entropy Glimm exact Lagrangian restart identity (9 theta values, all waves): max_err={max_err_glimm_3x3:.3e}")
    print("  3x3 No-Entropy Front Tracking physical-front mass-conservation identity & defect bound:")
    for r in ft_3x3_rows:
        print(f"    N={r['n_fronts']:2d}, nu_eff={r['nu_eff']:.5f}: id_err={r['max_identity_err']:.2e}, sum_def={r['sum_defect']:.3e} <= {r['bound_4nu_TV']:.3e} (ratio={r['ratio']:.4f})")
    print("  Scalar non-well-prepared Jin-Xin initial layer (v(0)=0, C_JX=0.1950) on [0,0.05] & [0,0.50]:")
    for r in jx_nwp_rows:
        print(f"    nu={r['nu']:.4f}: P[0,0.05]={r['P_0_005']:.3e}<={r['bnd_0_005']:.3e} (ratio={r['ratio_0_005']:.4f}) | P[0,0.50]={r['P_0_050']:.3e}<={r['bnd_0_050']:.3e} (ratio={r['ratio_0_050']:.4f})")

    return {
        "kappa2_cinf_bump": float(kappa2),
        "phi_c1_lip": phip_max,
        "phi_strip_w1inf": phi_w1,
        "phi3_strip_w1inf": phi3_w1,
        "lemma2_mollifier": lemma2_rows,
        "lemma3_degenerate_diff": lemma3_rows,
        "backward_euler_strips": be_strip_rows,
        "ft_scalar_strips": ft_scalar_rows,
        "godunov_strips": godunov_strip_rows,
        "glimm_strips": glimm_strip_rows,
        "mollification_strips": moll_strip_rows,
        "system_3x3_strips": sys3_strip_rows,
        "blackbox_3x3_nu008": blackbox_3x3,
        "glimm_3x3_restart_max_err": max_err_glimm_3x3,
        "ft_3x3_defect": ft_3x3_rows,
        "jx_nonwellprepared_strips": jx_nwp_rows,
    }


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
        "al_p_strip_checks": al_p_strip_checks(),
    }
    path = os.path.join(OUT_DIR, "verification_data.json")
    with open(path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved verification data to {path}")


if __name__ == "__main__":
    main()
