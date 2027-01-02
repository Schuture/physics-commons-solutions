#!/usr/bin/env python3
"""
sympy_rg_check.py
Exact symbolic derivation for PC-004613:
  1. Exact coupled linear elimination of the baroclinic shear modes (du1, v1, w1, p1)
     and 2D incompressible barotropic large-scale flow (u0, w0, p0, psi0, omega0)
     from the wall-normal-projected planar Waleffe equations (Benavides & Barkley
     2025/2026, arXiv:2309.12879v3 Eqs. 20a-20f), including the linearized
     baroclinic advection terms +d_x u0 and +d_x w0 from (u1 d_x + w1 d_z)(u0, w0)
     about the laminar base state u1 = 1.
  2. Exact barotropic operator L0(k, om) = -i*om + a0 + k^2/Re + kx^2/(2*g1),
     anisotropic shear dispersion D_x = 1/Re + Re/[2*(a1*Re + beta^2)] vs D_z = 1/Re,
     dispersion relation, anisotropic screening crossover k_*(theta), exact real-space
     anisotropic Green's function at alpha_0 = 0, and linear-response benchmark at
     Re = 74, L = 80, k = (0.0785, 0.0785).
  3. Gaussian MSRJD/RG canonical scaling dimensions at d = 2 for an assumed
     stochastic activity equation with alpha_0 > 0 vs alpha_0 = 0.
"""
import json
import math
import os
import numpy as np
import sympy as sp


def verify_galerkin_linear_operator(Re_v: float, a1_v: float):
    """Independently verify exact SymPy roots of L0(k, om) = 0 against the
    8-point-quadrature, Helmholtz-projected 2-mode linearized Galerkin matrix
    matching waleffe4_sim.c."""
    beta_v = 0.5 * math.pi
    NQ = 8
    y = np.array([-1.0 + 2.0 * (j + 0.5) / NQ for j in range(NQ)])
    PHI = np.array([np.ones(NQ), np.sin(beta_v * y)])
    PSI = np.array([np.zeros(NQ), np.cos(beta_v * y)])
    WMOD = np.array([1.0, 0.5])
    SM = np.array([0.0, 1.0])
    U_lam = np.sin(beta_v * y)
    dU_dy = beta_v * np.cos(beta_v * y)

    def eval_max_err(kx_v: float, kz_v: float, a0_v: float) -> float:
        NM = 2
        n = 3 * NM - 1  # u0, u1, v1, w0, w1
        M = np.zeros((n, n), dtype=np.complex128)
        k2_v = kx_v * kx_v + kz_v * kz_v
        for col in range(n):
            vec = np.zeros(n, dtype=np.complex128)
            vec[col] = 1.0
            u = vec[0:NM]
            v = np.array([0.0 + 0.0j, vec[NM]])
            w = vec[NM + 1 : 2 * NM + 1]
            uy = u @ PHI
            vy = v @ PSI
            wy = w @ PHI
            au = -(U_lam * (1j * kx_v * uy) + vy * dU_dy)
            av = -(U_lam * (1j * kx_v * vy))
            aw = -(U_lam * (1j * kx_v * wy))
            nu = np.array([np.sum(au * PHI[m]) / (NQ * WMOD[m]) for m in range(NM)])
            nw = np.array([np.sum(aw * PHI[m]) / (NQ * WMOD[m]) for m in range(NM)])
            nv = np.array([0.0 + 0.0j, np.sum(av * PSI[1]) / (NQ * WMOD[1])])
            for m in range(NM):
                ky = m * beta_v
                alp = a0_v if m == 0 else a1_v
                visc = (k2_v + ky * ky) / Re_v
                nu[m] -= (visc + alp) * u[m]
                nw[m] -= (visc + alp) * w[m]
                if m > 0:
                    nv[m] -= visc * v[m]
                K2 = k2_v + ky * ky
                div = 1j * kx_v * nu[m] - SM[m] * ky * nv[m] + 1j * kz_v * nw[m]
                nu[m] += (1j * kx_v * div) / K2
                nw[m] += (1j * kz_v * div) / K2
                if m > 0:
                    nv[m] += (SM[m] * ky * div) / K2
            M[:, col] = np.concatenate([nu, nv[1:], nw])
        C = np.array(
            [
                [1j * kx_v, 0.0, 0.0, 1j * kz_v, 0.0],
                [0.0, 1j * kx_v, -beta_v, 0.0, 1j * kz_v],
            ],
            dtype=np.complex128,
        )
        _, svals, Vh = np.linalg.svd(C)
        Q = Vh[len(svals) :].conj().T
        evals = np.linalg.eigvals(Q.conj().T @ M @ Q)
        b_c = a0_v + a1_v + (2.0 * k2_v + beta_v**2) / Re_v
        c_c = (a0_v + k2_v / Re_v) * (a1_v + (k2_v + beta_v**2) / Re_v) + 0.5 * kx_v**2
        disc = b_c**2 - 4.0 * c_c
        s1 = 0.5 * (-b_c + np.sqrt(disc + 0.0j))
        s2 = 0.5 * (-b_c - np.sqrt(disc + 0.0j))
        return max(
            float(min(abs(e - s1) for e in evals)),
            float(min(abs(e - s2) for e in evals)),
        )

    dk = 2.0 * math.pi / 80.0
    cases = [
        ("diffusive_a0_0", 0.015, 0.015, 0.0),
        ("diffusive_a0_001", 0.015, 0.015, 0.01),
        ("diag_k11_a0_0", dk, dk, 0.0),
        ("diag_k11_a0_001", dk, dk, 0.01),
        ("kx0_k01_a0_0", 0.0, dk, 0.0),
        ("kx0_k01_a0_001", 0.0, dk, 0.01),
    ]
    errs = {name: eval_max_err(kxv, kzv, a0v) for name, kxv, kzv, a0v in cases}
    max_err = max(errs.values())
    assert max_err < 1e-14, f"Galerkin matrix dispersion mismatch: {max_err}"
    return {"max_eigenvalue_err": max_err, "case_errs": errs}


def main():
    kx, kz, om, beta, Re, a0, a1, Ahat = sp.symbols(
        "kx kz om beta Re a0 a1 Ahat", real=True
    )
    g0_s, g1_s, gv_s = sp.symbols("g0 g1 gv")
    I = sp.I
    k2 = kx**2 + kz**2

    # Exact linearized barotropic-baroclinic system about laminar u1 = 1,
    # u0 = w0 = v1 = w1 = 0 (Benavides & Barkley arXiv:2309.12879v3, Eqs. 20a-20e):
    #
    # Barotropic (m = 0):
    #   g0 * u0 + i*kx*p0 + 1/2 * (i*kx*du1 + beta*v1) = 0
    #   g0 * w0 + i*kz*p0 + 1/2 * (i*kx*w1)            = 0
    #   i*kx*u0 + i*kz*w0                              = 0
    #
    # Baroclinic (m = 1), including +i*kx*u0 and +i*kx*w0 from (u1 d_x + w1 d_z)(u0, w0):
    #   g1 * du1 + i*kx*u0 + i*kx*p1 = -beta * Ahat
    #   gv * v1  + beta*p1           =  i*kx * Ahat
    #   g1 * w1  + i*kx*w0 + i*kz*p1 = 0
    #   i*kx*du1 - beta*v1 + i*kz*w1 = 0
    #
    # where:
    #   g0 = -i*om + k^2/Re + a0,
    #   g1 = -i*om + (k^2 + beta^2)/Re + a1,
    #   gv = -i*om + (k^2 + beta^2)/Re.
    u0, w0, p0, du1, v1, w1, p1 = sp.symbols("u0 w0 p0 du1 v1 w1 p1")

    eq_u0 = g0_s * u0 + I * kx * p0 + sp.Rational(1, 2) * (I * kx * du1 + beta * v1)
    eq_w0 = g0_s * w0 + I * kz * p0 + sp.Rational(1, 2) * (I * kx * w1)
    eq_d0 = I * kx * u0 + I * kz * w0

    eq_u1 = g1_s * du1 + I * kx * u0 + I * kx * p1 + beta * Ahat
    eq_v1 = gv_s * v1 + beta * p1 - I * kx * Ahat
    eq_w1 = g1_s * w1 + I * kx * w0 + I * kz * p1
    eq_d1 = I * kx * du1 - beta * v1 + I * kz * w1

    sol = sp.solve(
        [eq_u0, eq_w0, eq_d0, eq_u1, eq_v1, eq_w1, eq_d1],
        [u0, w0, p0, du1, v1, w1, p1],
        dict=True,
    )[0]

    u0_g = sp.factor(sol[u0])
    w0_g = sp.factor(sol[w0])
    du1_g = sp.factor(sol[du1])
    v1_g = sp.factor(sol[v1])
    w1_g = sp.factor(sol[w1])

    # Verify exact incompressibility residuals for both barotropic and baroclinic modes
    div0_res = sp.cancel(I * kx * u0_g + I * kz * w0_g)
    div1_res = sp.cancel(I * kx * du1_g - beta * v1_g + I * kz * w1_g)
    assert div0_res == 0
    assert div1_res == 0

    # Sign-consistent streamfunction and vorticity:
    #   u0 = d_z psi0 (i*kz*psi0),  w0 = -d_x psi0 (-i*kx*psi0)
    #   omega0 = d_x w0 - d_z u0 = -lap psi0 (k^2 * psi0)
    psi0_from_u0 = sp.factor(u0_g / (I * kz))
    psi0_from_w0 = sp.factor(w0_g / (-I * kx))
    assert sp.cancel(psi0_from_u0 - psi0_from_w0) == 0
    psi0_g = psi0_from_u0
    om0_g = sp.factor(I * kx * w0_g - I * kz * u0_g)
    assert sp.cancel(om0_g - k2 * psi0_g) == 0

    # Verify exact decomposition L0(k, om) * om0 = G_om_A(k, om):
    # Because (i*kx*u0, i*kx*w0) is horizontally divergence-free, v1 and p1 are unaffected
    # by (u0, w0), while (du1, w1) shift by -i*kx*(u0, w0)/g1, adding +kx^2/(2*g1) to g0.
    L0_g = g0_s + kx**2 / (2 * g1_s)
    G_om_A_g = sp.factor(sp.cancel(L0_g * om0_g))

    # Also verify directly from the Ahat-driven baroclinic solution (setting u0=w0=0 in 20b, 20e):
    sol_A = sp.solve(
        [eq_u1.subs(u0, 0), eq_v1, eq_w1.subs(w0, 0), eq_d1],
        [du1, v1, w1, p1],
        dict=True,
    )[0]
    Fx_A = -sp.Rational(1, 2) * (I * kx * sol_A[du1] + beta * sol_A[v1])
    Fz_A = -sp.Rational(1, 2) * (I * kx * sol_A[w1])
    # Curl matching omega0 = d_x w0 - d_z u0 = -lap psi0:
    G_om_A_curl = sp.factor(sp.cancel(I * kx * Fz_A - I * kz * Fx_A))
    assert sp.cancel(G_om_A_g - G_om_A_curl) == 0

    # Substitute physical g0, g1, gv
    g0_expr = -I * om + k2 / Re + a0
    g1_expr = -I * om + (k2 + beta**2) / Re + a1
    gv_expr = -I * om + (k2 + beta**2) / Re
    subs_g = {g0_s: g0_expr, g1_s: g1_expr, gv_s: gv_expr}

    L0_expr = L0_g.subs(subs_g)
    G_om_expr = G_om_A_g.subs(subs_g)
    psi0_expr = psi0_g.subs(subs_g)

    # Small-k, diffusive-frequency scaling: kx -> eps*kx, kz -> eps*kz, om -> eps^2*om
    eps = sp.Symbol("eps", positive=True)
    subs_k = {kx: eps * kx, kz: eps * kz, om: eps**2 * om}

    # Leading static barotropic operator L0(k, 0) up to O(k^2):
    L0_static_lead = sp.collect(
        sp.expand(sp.series(L0_expr.subs({om: 0, kx: eps * kx, kz: eps * kz}), eps, 0, 4).removeO()),
        eps,
    )
    D_shear = Re / (2 * (a1 * Re + beta**2))
    Dx_expr = 1 / Re + D_shear
    Dz_expr = 1 / Re
    L0_static_expected = a0 + eps**2 * (Dx_expr * kx**2 + Dz_expr * kz**2)
    assert sp.simplify(L0_static_lead - L0_static_expected) == 0

    # Leading dynamic barotropic operator L0(k, om) under diffusive scaling (om ~ eps^2):
    L0_dyn_lead = sp.collect(
        sp.expand(sp.series(L0_expr.subs(subs_k), eps, 0, 4).removeO()),
        eps,
    )
    L0_dyn_expected = a0 + eps**2 * (-I * om + Dx_expr * kx**2 + Dz_expr * kz**2)
    assert sp.simplify(L0_dyn_lead - L0_dyn_expected) == 0

    # Leading quadrupolar vorticity source G_om(k, om):
    G_om_lead = sp.factor(sp.series(G_om_expr.subs(subs_k), eps, 0, 4).removeO())
    G_om_e2 = sp.simplify(sp.expand(G_om_lead).coeff(eps, 2) / (kx * kz * Ahat))
    G_om_e2_expected = beta * Re / (a1 * Re + beta**2)
    assert sp.simplify(G_om_e2 - G_om_e2_expected) == 0
    G_om_e2_a1zero = sp.simplify(G_om_e2.subs(a1, 0))

    # Local shear depletion at k=0, om=0 (exact homogeneous mode and k->0 limit for a0 > 0):
    du1_k0 = sp.simplify(
        sp.series(du1_g.subs(subs_g).subs(subs_k), eps, 0, 1).removeO()
    )
    assert sp.simplify(du1_k0 + beta * Ahat / (a1 + beta**2 / Re)) == 0
    # Verify exact k=0 homogeneous system directly (u0=w0=0 identically):
    du1_homog = sp.simplify(sol_A[du1].subs(subs_g).subs({kx: 0, kz: 0, om: 0}))
    assert sp.simplify(du1_homog - du1_k0) == 0
    # Note: for a0 = 0 and om = 0, i*kx*u0 ~ O(k^0) adds a nonlocal O(k^0) angular piece to du1(k, 0):
    du1_a0zero_k_lead = sp.factor(
        sp.series(
            du1_g.subs(subs_g).subs({a0: 0, om: 0, kx: eps * kx, kz: eps * kz}),
            eps,
            0,
            1,
        ).removeO()
    )
    du1_a0zero_expected = (
        -(beta * Re / (a1 * Re + beta**2))
        * (1 - 2 * D_shear * kx**2 * kz**2 / (k2 * (Dx_expr * kx**2 + Dz_expr * kz**2)))
        * Ahat
    )
    assert sp.simplify(du1_a0zero_k_lead - du1_a0zero_expected) == 0

    # Leading streamfunction for a0 > 0 (survives at k -> 0):
    psi0_a0pos = sp.factor(sp.series(psi0_expr.subs(subs_k), eps, 0, 1).removeO())
    psi0_a0pos_expected = (beta * Re / (a0 * (a1 * Re + beta**2))) * (kx * kz / k2) * Ahat
    assert sp.simplify(psi0_a0pos - psi0_a0pos_expected) == 0

    # Leading static streamfunction for a0 = 0 (anisotropic O(k^-2) -> u0 ~ O(k^-1)):
    psi0_a0zero_static = sp.factor(
        sp.series(
            eps**2 * psi0_expr.subs({a0: 0, om: 0, kx: eps * kx, kz: eps * kz}),
            eps,
            0,
            1,
        ).removeO()
    )
    psi0_a0zero_expected = (
        (beta * Re / (a1 * Re + beta**2))
        * (kx * kz / (k2 * (Dx_expr * kx**2 + Dz_expr * kz**2)))
        * Ahat
    )
    assert sp.simplify(psi0_a0zero_static - psi0_a0zero_expected) == 0

    # Exact dispersion relation L0(k, om) = 0 -> quadratic in s = -i*om:
    #   (s + a0 + k^2/Re)*(s + a1 + (k^2 + beta^2)/Re) + kx^2/2 = 0
    # Discriminant Delta = (a1 + beta^2/Re - a0)^2 - 2*kx^2 (independent of kz and k^2/Re!).
    s = sp.Symbol("s")
    disp_poly = sp.expand(
        (s + a0 + k2 / Re) * (s + a1 + (k2 + beta**2) / Re) + kx**2 / 2
    )
    disc_disp = sp.factor(
        (a0 + a1 + (2 * k2 + beta**2) / Re) ** 2
        - 4 * ((a0 + k2 / Re) * (a1 + (k2 + beta**2) / Re) + kx**2 / 2)
    )
    assert sp.simplify(disc_disp - ((a1 + beta**2 / Re - a0) ** 2 - 2 * kx**2)) == 0

    # Verify small-k slow branch at a0 = 0: om = -i*(Dx*kx^2 + Dz*kz^2) + O(k^4)
    # Using positive symbols and factored discriminant for clean sqrt simplification:
    Re_p, a1_p, b_p = sp.symbols("Re_p a1_p b_p", positive=True)
    g1_0p = a1_p + b_p**2 / Re_p
    half_sum = -(g1_0p + 2 * eps**2 * k2 / Re_p) / 2
    half_disc = sp.sqrt(g1_0p**2 - 2 * eps**2 * kx**2) / 2
    # Check both roots satisfy disp_a0zero == 0 identically:
    disp_a0zero = (s + eps**2 * k2 / Re_p) * (
        s + a1_p + (eps**2 * k2 + b_p**2) / Re_p
    ) + eps**2 * kx**2 / 2
    slow_root_exact = half_sum + half_disc
    fast_root_exact = half_sum - half_disc
    assert sp.simplify(disp_a0zero.subs(s, slow_root_exact)) == 0
    assert sp.simplify(disp_a0zero.subs(s, fast_root_exact)) == 0
    slow_root_a0zero = sp.simplify(sp.series(slow_root_exact, eps, 0, 4).removeO())
    fast_root_a0zero = sp.simplify(sp.series(fast_root_exact, eps, 0, 2).removeO())
    assert slow_root_a0zero.subs(eps, 0) == 0
    assert sp.simplify(fast_root_a0zero + g1_0p) == 0
    expected_slow_s = -eps**2 * (
        k2 / Re_p + kx**2 * Re_p / (2 * (a1_p * Re_p + b_p**2))
    )
    assert sp.simplify(slow_root_a0zero - expected_slow_s) == 0

    # Exact closed-form real-space anisotropic Green's function at a0 = 0:
    #   IFT[ kx*kz / (k^2 * (Dx*kx^2 + Dz*kz^2)) ] = G_psi(x, z)
    Dx_p, Dz_p, x_p, z_p = sp.symbols("Dx Dz x z", positive=True)
    # Partial-fraction identities for velocity components:
    assert sp.simplify(
        kz**2 / (k2 * (Dx_p * kx**2 + Dz_p * kz**2))
        - (Dx_p / (Dx_p * kx**2 + Dz_p * kz**2) - 1 / k2) / (Dx_p - Dz_p)
    ) == 0
    assert sp.simplify(
        kx**2 / (k2 * (Dx_p * kx**2 + Dz_p * kz**2))
        - (1 / k2 - Dz_p / (Dx_p * kx**2 + Dz_p * kz**2)) / (Dx_p - Dz_p)
    ) == 0
    G_psi_real = (sp.atan(z_p / x_p) - sp.atan(sp.sqrt(Dx_p / Dz_p) * z_p / x_p)) / (
        2 * sp.pi * (Dx_p - Dz_p)
    )
    G_u0_real = sp.diff(G_psi_real, z_p)
    G_w0_real = -sp.diff(G_psi_real, x_p)
    radial_pref = (sp.sqrt(Dx_p) * z_p**2 - sp.sqrt(Dz_p) * x_p**2) / (
        2 * sp.pi * (sp.sqrt(Dx_p) + sp.sqrt(Dz_p)) * (x_p**2 + z_p**2) * (Dz_p * x_p**2 + Dx_p * z_p**2)
    )
    assert sp.simplify(G_u0_real - radial_pref * x_p) == 0
    assert sp.simplify(G_w0_real - radial_pref * z_p) == 0
    assert sp.simplify(sp.diff(G_u0_real, x_p) + sp.diff(G_w0_real, z_p)) == 0

    # Gaussian MSRJD / RG canonical scaling dimensions at d = 2 (upper critical dim d_c = 4, z = 2):
    # [x] = [z] = -1, [t] = -z = -2, [q] = [q_tilde] = d/2 = 1.
    # For a0 > 0: L0 ~ a0 => psi0_hat ~ O(k^0) Ahat => u0_hat ~ O(k^1) Ahat => [g_adv] = (2 - d/2) - 2 = -d/2 (-1 at d=2).
    # For a0 = 0 (static): L0 ~ Dx*kx^2 + Dz*kz^2 > 0 (homogeneous deg 2 in k) => psi0_hat ~ O(k^-2) Ahat
    #   => u0_hat ~ O(k^-1) Ahat => [g_adv] = (2 - d/2) - 0 = 2 - d/2 (+1 at d=2).
    # For a0 = 0 (dynamic 2-field MSRJD): propagator (-i*om + Dx*kx^2 + Dz*kz^2)^-1 still has z = 2
    #   with [Dx] = [Dz] = 0, [omega0] = [omega0_tilde] = d/2, [u0] = d/2 - 1:
    #   source c_flow * omega0_tilde * d_x d_z q => [c_flow] = 0 (marginal);
    #   advection g_dyn * q_tilde * (u0 . grad q) => [g_dyn] = 2 - d/2 (+1 at d=2).
    d = sp.Symbol("d")
    dim_u_dp = 2 - d / 2
    dim_Gamma1_dp = 2 - d / 2
    dim_Gamma2_mult = 2 - d
    dim_adv_a0pos = (2 - d / 2) - 2
    dim_adv_a0zero = 2 - d / 2
    dim_cflow_dyn_a0zero = (d + 2) - d / 2 - 2 - d / 2
    dim_gadv_dyn_a0zero = (d + 2) - d / 2 - (d / 2 - 1) - 1 - d / 2
    assert sp.simplify(dim_cflow_dyn_a0zero) == 0
    assert sp.simplify(dim_gadv_dyn_a0zero - dim_adv_a0zero) == 0

    # Quantitative linear-response evaluation at Re = 74, alpha_0 = alpha_1 = 0.01, beta = pi/2, L = 80
    Re_v, a0_v, a1_v, b_v, L_v = 74.0, 0.01, 0.01, 0.5 * math.pi, 80.0
    Dz_v = 1.0 / Re_v
    D_shear_v = Re_v / (2.0 * (a1_v * Re_v + b_v**2))
    Dx_v = Dz_v + D_shear_v
    k_star_0 = math.sqrt(a0_v / Dx_v)
    k_star_45 = math.sqrt(2.0 * a0_v / (Dx_v + Dz_v))
    k_star_90 = math.sqrt(a0_v / Dz_v)

    dk = 2.0 * math.pi / L_v  # 0.0785398...
    k2_11 = 2.0 * dk**2
    g1_11 = a1_v + (k2_11 + b_v**2) / Re_v
    L0_11_a0pos_exact = a0_v + k2_11 / Re_v + dk**2 / (2.0 * g1_11)
    L0_11_a0zer_exact = k2_11 / Re_v + dk**2 / (2.0 * g1_11)
    L0_11_a0pos_lead = a0_v + (Dx_v + Dz_v) * dk**2
    L0_11_a0zer_lead = (Dx_v + Dz_v) * dk**2
    E_ratio_11_exact = (L0_11_a0pos_exact / L0_11_a0zer_exact) ** 2
    E_ratio_11_lead = (L0_11_a0pos_lead / L0_11_a0zer_lead) ** 2
    kx_osc_a0pos = (a1_v + b_v**2 / Re_v - a0_v) / math.sqrt(2.0)
    kx_osc_a0zer = (a1_v + b_v**2 / Re_v) / math.sqrt(2.0)
    # Equal-|k|, equal-|kx*kz| linear anisotropy prediction: mode (1,2) vs mode (2,1)
    k2_12 = 5.0 * dk**2
    g1_12 = a1_v + (k2_12 + b_v**2) / Re_v
    L0_12_a0pos = a0_v + k2_12 / Re_v + (dk**2) / (2.0 * g1_12)
    L0_21_a0pos = a0_v + k2_12 / Re_v + ((2.0 * dk) ** 2) / (2.0 * g1_12)
    L0_12_a0zer = k2_12 / Re_v + (dk**2) / (2.0 * g1_12)
    L0_21_a0zer = k2_12 / Re_v + ((2.0 * dk) ** 2) / (2.0 * g1_12)
    aniso_12_over_21_a0pos = (L0_21_a0pos / L0_12_a0pos) ** 2
    aniso_12_over_21_a0zer = (L0_21_a0zer / L0_12_a0zer) ** 2
    galerkin_check = verify_galerkin_linear_operator(Re_v, a1_v)

    res = {
        "div0_residual": str(div0_res),
        "div1_residual": str(div1_res),
        "du1_k0_om0": str(du1_k0),
        "du1_lead_a0_eq_0_static": str(du1_a0zero_k_lead),
        "L0_exact": str(L0_expr),
        "L0_static_lead": "a0 + kx**2/Re + kz**2/Re + Re*kx**2/(2*(Re*a1 + beta**2))",
        "L0_dyn_lead": "-I*om + a0 + kx**2/Re + kz**2/Re + Re*kx**2/(2*(Re*a1 + beta**2))",
        "Dx_eff": str(Dx_expr),
        "Dz_eff": str(Dz_expr),
        "D_shear": str(D_shear),
        "dispersion_a0_eq_0_slow_om": "-I*(kx**2/Re + kz**2/Re + Re*kx**2/(2*(Re*a1 + beta**2)))",
        "dispersion_discriminant": str(disc_disp),
        "G_om_coeff_of_kx_kz_Ahat": str(G_om_e2),
        "G_om_coeff_at_a1_0": str(G_om_e2_a1zero),
        "psi0_lead_a0_gt_0": str(psi0_a0pos),
        "psi0_lead_a0_eq_0_static": str(psi0_a0zero_static),
        "realspace_G_psi_a0_eq_0": str(G_psi_real),
        "realspace_u0_radial_prefactor_a0_eq_0": str(radial_pref),
        "Re74_benchmark": {
            "Re": Re_v,
            "alpha0": a0_v,
            "alpha1": a1_v,
            "L": L_v,
            "dk": dk,
            "Dz_viscous": Dz_v,
            "D_shear": D_shear_v,
            "Dx_eff": Dx_v,
            "anisotropy_Dx_over_Dz": Dx_v / Dz_v,
            "nodal_angle_deg_a0_eq_0": math.degrees(math.atan((Dz_v / Dx_v) ** 0.25)),
            "k_star_theta0_streamwise": k_star_0,
            "k_star_theta45_diagonal": k_star_45,
            "k_star_theta90_spanwise_kx0": k_star_90,
            "wavelength_star_theta0": 2.0 * math.pi / k_star_0,
            "wavelength_star_theta45": 2.0 * math.pi / k_star_45,
            "wavelength_star_theta90": 2.0 * math.pi / k_star_90,
            "L_star_square_box_mode11": 2.0 * math.pi * math.sqrt((Dx_v + Dz_v) / a0_v),
            "ell_x_screening": math.sqrt(Dx_v / a0_v),
            "ell_z_screening": math.sqrt(Dz_v / a0_v),
            "kx_shear_wave_threshold_a0_001": kx_osc_a0pos,
            "kx_shear_wave_threshold_a0_0": kx_osc_a0zer,
            "mode_k11": [dk, dk],
            "L0_k11_a0_001_exact": L0_11_a0pos_exact,
            "L0_k11_a0_0_exact": L0_11_a0zer_exact,
            "L0_k11_a0_001_lead": L0_11_a0pos_lead,
            "L0_k11_a0_0_lead": L0_11_a0zer_lead,
            "linear_energy_ratio_k11_exact": E_ratio_11_exact,
            "linear_energy_ratio_k11_lead": E_ratio_11_lead,
            "linear_anisotropy_12_over_21_a0_001": aniso_12_over_21_a0pos,
            "linear_anisotropy_12_over_21_a0_0": aniso_12_over_21_a0zer,
        },
        "galerkin_matrix_dispersion_check": galerkin_check,
        "rg_dims_d2": {
            "u_DP_and_Gamma1_DP": float(dim_u_dp.subs(d, 2)),
            "Gamma2_multiplicative_q2": float(dim_Gamma2_mult.subs(d, 2)),
            "g_adv_a0_gt_0": float(dim_adv_a0pos.subs(d, 2)),
            "g_adv_a0_eq_0_static": float(dim_adv_a0zero.subs(d, 2)),
            "c_flow_a0_eq_0_dynamic": float(dim_cflow_dyn_a0zero.subs(d, 2)),
            "g_adv_a0_eq_0_dynamic": float(dim_gadv_dyn_a0zero.subs(d, 2)),
        },
        "rg_dims_symbolic": {
            "u_DP_and_Gamma1_DP": str(dim_u_dp),
            "Gamma2_multiplicative_q2": str(dim_Gamma2_mult),
            "g_adv_a0_gt_0": str(dim_adv_a0pos),
            "g_adv_a0_eq_0_static": str(dim_adv_a0zero),
            "c_flow_a0_eq_0_dynamic": str(dim_cflow_dyn_a0zero),
            "g_adv_a0_eq_0_dynamic": str(dim_gadv_dyn_a0zero),
        },
    }
    print(json.dumps(res, indent=2))
    outp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "rg_derivation.json")
    with open(outp, "w") as f:
        json.dump(res, f, indent=2)


if __name__ == "__main__":
    main()
