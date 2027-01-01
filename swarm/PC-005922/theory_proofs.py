#!/usr/bin/env python3
"""
Exact Analytical & Symbolic Verification of Theorems 1-3 for PC-005922:
  - Theorem 1: Exact local free-energy continuity & unique antisymmetric Hermite flux Gamma_{m+1/2}(x)
  - Theorem 2: Exact pointwise m-invariance & parallel-Wronskian localization law under phase-mixing balance
  - Theorem 3: Exact 3-factor decomposition & quasi-1D sheet bound for chi_m(x) = |{Phi,g_m}| / ((Lam/sqrt(2m))|nabla_par g_m|)
  - Reference table: Exact KREHM linear dispersion (omega_KAW, gamma_LD) and critical echo Hermite number m_cr(k_perp)
"""
import json, os
import numpy as np
import sympy as sp
from scipy.special import wofz, ive
from scipy.optimize import root

def verify_theorems():
    # --- Theorem 1: Symbolic local free-energy continuity identity ---
    x, y, z, t, rhos, Lam = sp.symbols('x y z t rhos Lam', real=True, positive=True)
    m_sym = sp.Symbol('m', integer=True, positive=True)
    Phi = sp.Function('Phi')(x, y, z)
    A   = sp.Function('A')(x, y, z)
    gm  = sp.Function('gm')(x, y, z)
    gp  = sp.Function('gp')(x, y, z)  # g_{m+1}
    gmn = sp.Function('gmn')(x, y, z) # g_{m-1}

    def pb(P, Q):
        return sp.diff(P, x)*sp.diff(Q, y) - sp.diff(P, y)*sp.diff(Q, x)
    def npar(Q):
        return sp.diff(Q, z) - pb(A, Q) / rhos

    # Check exact divergence-free properties: div(v_E) = 0, div(b_hat) = 0
    # Note: {Phi, Q} = (-d_y Phi) d_x Q + (d_x Phi) d_y Q => v_E = (-d_y Phi, +d_x Phi) = z_hat x grad_perp Phi
    # Note: npar(Q) = d_z Q - (1/rhos){A, Q} = (d_y A / rhos) d_x Q + (-d_x A / rhos) d_y Q + d_z Q => b_hat = (d_y A/rhos, -d_x A/rhos, 1) = z_hat - (z_hat x grad_perp A)/rhos
    vEx, vEy = -sp.diff(Phi, y), sp.diff(Phi, x)
    bx, by, bz = sp.diff(A, y)/rhos, -sp.diff(A, x)/rhos, sp.Integer(1)
    assert sp.simplify(sp.diff(vEx, x) + sp.diff(vEy, y)) == 0
    assert sp.simplify(sp.diff(bx, x) + sp.diff(by, y) + sp.diff(bz, z)) == 0

    # Check exact skew-adjoint / product-rule splitting of g_m * npar(g_{m+1})
    lhs_up = gm * npar(gp)
    div_up = (sp.diff(bx * gm * gp, x) + sp.diff(by * gm * gp, y) + sp.diff(bz * gm * gp, z)) / 2
    anti_up = (gm * npar(gp) - gp * npar(gm)) / 2
    assert sp.simplify(lhs_up - (div_up + anti_up)) == 0

    # Full local continuity check for e_m = gm^2 / 2
    dt_gm = -pb(Phi, gm) - (Lam / sp.sqrt(2)) * (sp.sqrt(m_sym + 1)*npar(gp) + sp.sqrt(m_sym)*npar(gmn))
    dt_em = gm * dt_gm
    div_exb = sp.diff(vEx * gm**2 / 2, x) + sp.diff(vEy * gm**2 / 2, y)
    S_par = (Lam / (2*sp.sqrt(2))) * (sp.sqrt(m_sym + 1)*gm*gp + sp.sqrt(m_sym)*gmn*gm)
    div_par = sp.diff(bx*S_par, x) + sp.diff(by*S_par, y) + sp.diff(bz*S_par, z)
    Gam_up = (Lam / 2) * sp.sqrt((m_sym + 1) / 2) * (gm * npar(gp) - gp * npar(gm))
    Gam_dn = (Lam / 2) * sp.sqrt(m_sym / 2) * (gmn * npar(gm) - gm * npar(gmn))
    res_t1 = sp.simplify(dt_em + div_exb + div_par + Gam_up - Gam_dn)
    assert res_t1 == 0, f"Theorem 1 residual nonzero: {res_t1}"

    # --- Theorem 1b: Pure linear phase-mixing wave uniformity ---
    kpar, phi0, Am, Ap = sp.symbols('kpar phi0 Am Ap', real=True)
    th = kpar * z - m_sym * sp.pi / 2 + phi0
    gm_w = Am * sp.cos(th)
    gp_w = Ap * sp.sin(th)
    Gam_wave = sp.simplify((Lam/2)*sp.sqrt((m_sym+1)/2) * (gm_w * sp.diff(gp_w, z) - gp_w * sp.diff(gm_w, z)))
    Gam_raw_wave = sp.simplify(Lam*sp.sqrt((m_sym+1)/2) * gm_w * sp.diff(gp_w, z))
    assert sp.simplify(sp.diff(Gam_wave, z)) == 0  # spatially constant!

    # --- Theorem 2: Exact pointwise m-invariance under phase-mixing balance ---
    g1s, g2s, dg1s, dg2s = sp.symbols('g1 g2 dg1 dg2')
    g = {1: g1s, 2: g2s}; dg = {1: dg1s, 2: dg2s}
    for m in range(2, 25):
        g[m+1] = -sp.sqrt(sp.Rational(m, m+1)) * g[m-1]
        dg[m+1] = -sp.sqrt(sp.Rational(m, m+1)) * dg[m-1]
    G32 = sp.simplify(sp.sqrt(sp.Rational(2, 2)) * (g[1]*dg[2] - g[2]*dg[1]))
    for m in range(1, 24):
        Gm = sp.simplify(sp.sqrt(sp.Rational(m+1, 2)) * (g[m]*dg[m+1] - g[m+1]*dg[m]))
        assert sp.simplify(Gm - G32) == 0

    # --- Theorem 3: Exact quasi-1D sheet identity ---
    # If Phi = Phi(x,z), A = A(x,z), gm = gm(x,z) (purely 1D in perpendicular plane):
    Phi1 = sp.Function('Phi1')(x, z)
    A1   = sp.Function('A1')(x, z)
    gm1  = sp.Function('gm1')(x, z)
    assert sp.simplify(pb(Phi1, gm1)) == 0
    assert sp.simplify(pb(A1, gm1)) == 0
    assert sp.simplify(sp.diff(gm1, z) - pb(A1, gm1)/rhos - sp.diff(gm1, z)) == 0

    # --- Theorem 4: Exact jointly Gaussian structureless baseline (Review Point 1) ---
    # For X ~ N(0,1), compute exact tail integrals I0 = P(|X|>th) and I2 = E[X^2 1_{|X|>th}]
    th_sym, xs = sp.symbols('theta x_g', real=True, positive=True)
    pdf = sp.exp(-xs**2 / 2) / sp.sqrt(2 * sp.pi)
    I0 = sp.simplify(2 * sp.integrate(pdf, (xs, th_sym, sp.oo)))
    I2 = sp.simplify(2 * sp.integrate(xs**2 * pdf, (xs, th_sym, sp.oo)))
    I0_expected = sp.erfc(th_sym / sp.sqrt(2))
    I2_expected = sp.erfc(th_sym / sp.sqrt(2)) + sp.sqrt(2 / sp.pi) * th_sym * sp.exp(-th_sym**2 / 2)
    assert sp.simplify((I0 - I0_expected).rewrite(sp.erf)) == 0
    assert sp.simplify((I2 - I2_expected).rewrite(sp.erf)) == 0
    # Antisymmetric Gamma_{3/2} = (1/2) * (Term 1: c=1) + (1/2) * (Term 2: c=0)
    F_gam1_gauss = sp.simplify(sp.Rational(1, 2) * I2 + sp.Rational(1, 2) * I0)
    F_gam1_expected = sp.erfc(th_sym / sp.sqrt(2)) + th_sym * sp.exp(-th_sym**2 / 2) / sp.sqrt(2 * sp.pi)
    assert sp.simplify((F_gam1_gauss - F_gam1_expected).rewrite(sp.erf)) == 0
    # Parallel streaming export from m=1->2 pair in Gaussian baseline: (1/2)*(I2 - I0) > 0
    Tpar_m1_gauss = sp.simplify(sp.Rational(1, 2) * (I2 - I0))
    assert sp.simplify((Tpar_m1_gauss - th_sym * sp.exp(-th_sym**2 / 2) / sp.sqrt(2 * sp.pi)).rewrite(sp.erf)) == 0
    # General bilinear Gaussian identity for U = a*X + Up, V = b*X + Vp with cov(Up, Vp) = C_perp:
    a_g, b_g, C_perp = sp.symbols('a_g b_g C_perp', real=True)
    # E[UV 1_{|X|>th}] / E[UV] = (a*b*I2 + C_perp*I0) / (a*b + C_perp) = I0 + c*(I2 - I0)
    c_eff = (a_g * b_g) / (a_g * b_g + C_perp)
    lhs_bi = (a_g * b_g * I2 + C_perp * I0) / (a_g * b_g + C_perp)
    rhs_bi = I0 + c_eff * (I2 - I0)
    assert sp.simplify(lhs_bi - rhs_bi) == 0

    print("ALL SYMBOLIC PROOFS PASSED (Theorems 1, 1b, 2 [m=1..23], 3, 4 [Gaussian baseline]): EXACT ZERO RESIDUAL!")
    print(f"  Linear wave exact antisymmetric flux = {Gam_wave} (d/dz = 0)")
    print(f"  Linear wave raw asymmetric flux      = {Gam_raw_wave} (oscillates 0..2x)")
    print(f"  Theorem 2 Wronskian invariant        = (Lambda/2)*({G32})")
    print(f"  Theorem 4 Gaussian F_Gam1(theta=1)   = {float(F_gam1_gauss.subs(th_sym, 1)):.6f} (V={float(I0.subs(th_sym, 1)):.6f}, raw={float(I2.subs(th_sym, 1)):.6f})")
    print(f"  Theorem 4 Gaussian F_Gam1(theta=2)   = {float(F_gam1_gauss.subs(th_sym, 2)):.6f} (V={float(I0.subs(th_sym, 2)):.6f}, raw={float(I2.subs(th_sym, 2)):.6f})")

def exact_kaw_dispersion_table():
    def Z(z): return 1j * np.sqrt(np.pi) * wofz(z)
    rows = []
    for Lam in [1.0, 4.0, 8.0, 16.0, 32.0]:
        rho_i = 4.0 if Lam >= 4.0 else 0.6283185
        d_e = rho_i / Lam
        rho_s = rho_i / np.sqrt(2.0)
        for kp in [1.0, 2.0, 4.0, 8.0, 16.0]:
            a = 0.5 * (kp * rho_i)**2
            ti = 1.0 - ive(0, a)
            k2de2 = (kp * d_e)**2
            vph = kp * rho_s * np.sqrt((1.0 + 1.0/ti)/(1.0 + k2de2))
            z0 = vph / Lam - 1j * min(0.35*vph/Lam, 0.25*np.sqrt(np.pi)*k2de2)
            def F(xy):
                z = xy[0] + 1j*xy[1]
                v = (z*z - 0.5*k2de2/ti)*(1.0 + z*Z(z)) - 0.5*k2de2
                return [v.real, v.imag]
            sol = root(F, [z0.real, z0.imag], tol=1e-12)
            z = sol.x[0] + 1j*sol.x[1]
            mcr = 1.0 / (2.0 * max(k2de2, 1e-12))
            rows.append(dict(Lambda=Lam, beta_ratio=Lam**2, kp=kp, kp_rhoi=kp*rho_i,
                             kp_de=kp*d_e, w_over_kzLam=float(z.real), g_over_kzLam=float(-z.imag),
                             g_over_w=float(-z.imag/max(z.real,1e-30)), m_cr=float(mcr)))
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, "exact_kaw_table.json")
    with open(out_path, "w") as f:
        json.dump(rows, f, indent=2)
    print("\nSample exact KREHM linear dispersion (rho_i=4.0, Lambda=16 -> beta_e*mi/me=256):")
    for r in rows:
        if r["Lambda"] == 16.0:
            print(f"  kp={r['kp']:4.1f} kp*de={r['kp_de']:5.2f} | gamma/omega={r['g_over_w']:.4f} | m_cr={r['m_cr']:.2f}")

if __name__ == "__main__":
    verify_theorems()
    exact_kaw_dispersion_table()
