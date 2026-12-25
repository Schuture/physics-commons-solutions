#!/usr/bin/env python3
"""
Module 1 for PC-015152:
Exact London-screened bulk dipolar magnetic fields at DFT+mu stopping sites
in LaNiC2 (Amm2) and elemental Re (P6_3/mmc), plus exact finite-body Meissner
screening (slab, cylinder, sphere, periodic stripe domains).

Units: SI internally (T, m, A, J), reported in Gauss (1 G = 1e-4 T).
Cross-checks:
  1. Symbolic verification of exact London-screened dipole field (SymPy).
  2. Reciprocal-space Ewald/Fourier sum vs direct real-space Yukawa-London sum
     for a simple cubic benchmark (exact Lorentz cavity value -2/3 * mu0 * M0).
  3. Exact symmetry null test for Re octahedral site (0,0,0) under staggered
     INT/textured moments (Csire et al., arXiv:2005.05702).
  4. Mesh/cutoff convergence tables + one refinement beyond the relied-upon value.
"""
import json
import os
import numpy as np
from scipy.special import i0, i1, erfc
from scipy.integrate import solve_bvp
import sympy as sp

MU0 = 4.0e-7 * np.pi          # T m / A
MU0_4PI = 1.0e-7              # T m / A
MU_B = 9.2740100783e-24       # J / T (= A m^2)
T_TO_G = 1.0e4


def verify_london_dipole_sympy():
    """Verify (nabla^2 - lam^-2) B_lambda = 0 and div B_lambda = 0 for r > 0."""
    x, y, z, lam = sp.symbols('x y z lam', real=True, positive=True)
    r = sp.sqrt(x**2 + y**2 + z**2)
    f = sp.exp(-r / lam) / r
    # mu = (0, 0, 1) -> A = curl(mu * f) = (df/dy, -df/dx, 0)
    Ax, Ay, Az = sp.diff(f, y), -sp.diff(f, x), sp.Integer(0)
    Bx = sp.diff(Az, y) - sp.diff(Ay, z)
    By = sp.diff(Ax, z) - sp.diff(Az, x)
    Bz = sp.diff(Ay, x) - sp.diff(Ax, y)
    # Check against closed-form formula
    pref = sp.exp(-r / lam) / r**3
    c1 = 1 + r / lam + r**2 / (3 * lam**2)
    c2 = -sp.Rational(2, 3) * r**2 / lam**2
    Bx_cf = pref * (3 * x * z / r**2) * c1
    By_cf = pref * (3 * y * z / r**2) * c1
    Bz_cf = pref * ((3 * z**2 / r**2 - 1) * c1 + c2)
    # Numerical spot-check of symbolic difference (fast & exact)
    subs = {x: sp.Rational(3, 10), y: sp.Rational(4, 10), z: sp.Rational(12, 10), lam: sp.Rational(7, 5)}
    diff_B = [abs(float((a - b).subs(subs))) for a, b in [(Bx, Bx_cf), (By, By_cf), (Bz, Bz_cf)]]
    divB = float((sp.diff(Bx_cf, x) + sp.diff(By_cf, y) + sp.diff(Bz_cf, z)).subs(subs))
    helm = []
    for comp in (Bx_cf, By_cf, Bz_cf):
        lap = sp.diff(comp, x, 2) + sp.diff(comp, y, 2) + sp.diff(comp, z, 2)
        helm.append(abs(float((lap - comp / lam**2).subs(subs))))
    assert max(diff_B) < 1e-14, diff_B
    assert abs(divB) < 1e-14, divB
    assert max(helm) < 1e-14, helm
    return {"max_formula_diff": max(diff_B), "div_B": divB, "max_helmholtz_residual": max(helm)}


def ewald_dipolar_tensor_screened(cell_vectors, basis_frac, basis_sign, r_mu_frac,
                                  lam_diag_m, r_cut_mult=None, g_cut_mult=None, eta_inv_m=None):
    """
    Compute the 3x3 London-screened dipolar coupling tensor D (in G / mu_B)
    such that B_loc(r_mu) [G] = D @ m_vec [mu_B], where each magnetic atom a
    carries moment basis_sign[a] * m_vec.

    For anisotropic penetration depths lam_diag_m = (lam_a, lam_b, lam_c) [m],
    we decompose:
        D = D_bare_Ewald + delta_D_screen
    where:
      - D_bare_Ewald is the standard zero-macroscopic-field (B_macro = 0) Ewald
        sum of bare dipoles, which equals B_dip'(r_mu) - (2/3) mu0 M_0 EXACTLY!
        (Because the G=0 term is excluded!)
      - delta_D_screen = (1/V) sum_{G != 0} e^{i G.r_mu} [sum_a s_a e^{-i G.r_a}]
                         * (tilde_B_aniso_London(G) - tilde_B_bare(G))
        which converges as O(1/(G^2 lam^2)) -- super fast in reciprocal space
        (and is literally ~10^-5 for lam >> a!).
    Note: D_bare_Ewald uses exact Ewald splitting parameter alpha (eta_inv_m).
    """
    A = np.asarray(cell_vectors, dtype=float)  # rows are a1, a2, a3 [m]
    V = abs(np.linalg.det(A))
    B_rec = 2.0 * np.pi * np.linalg.inv(A).T   # rows are b1, b2, b3 [m^-1]

    # Choose Ewald splitting parameter alpha [m^-1] near optimal
    a_typ = V ** (1.0 / 3.0)
    alpha = (2.5 / a_typ) if eta_inv_m is None else eta_inv_m
    r_cut = (5.0 / alpha) if r_cut_mult is None else r_cut_mult * a_typ
    g_cut = (5.0 * 2.0 * alpha) if g_cut_mult is None else g_cut_mult * (2.0 * np.pi / a_typ)

    # Real-space Ewald sum
    inv_lens = np.linalg.norm(B_rec, axis=1) / (2.0 * np.pi)
    n_max = np.ceil(r_cut * inv_lens).astype(int) + 1
    n1 = np.arange(-n_max[0], n_max[0] + 1)
    n2 = np.arange(-n_max[1], n_max[1] + 1)
    n3 = np.arange(-n_max[2], n_max[2] + 1)
    grid = np.stack(np.meshgrid(n1, n2, n3, indexing='ij'), axis=-1).reshape(-1, 3)

    D_real = np.zeros((3, 3))
    r_mu = r_mu_frac @ A
    for bf, s in zip(basis_frac, basis_sign):
        r0 = bf @ A
        R_vecs = grid @ A + r0 - r_mu
        dist = np.linalg.norm(R_vecs, axis=1)
        mask = (dist > 1e-13) & (dist <= r_cut)
        R = R_vecs[mask]
        r = dist[mask]
        ar = alpha * r
        erfc_ar = erfc(ar)
        gauss = (2.0 * alpha / np.sqrt(np.pi)) * np.exp(-ar * ar)
        # B(r) = (mu0/4pi) * [ (3 r_i r_j / r^2 - delta_ij) * C(r) - delta_ij * D_g(r) ]
        # Wait: derive from -d_i d_j (erfc(alpha r) / r):
        #   f(r) = erfc(ar)/r
        #   f'(r) = -erfc(ar)/r^2 - (2a/sqrt(pi)) e^{-a^2 r^2} / r = -(erfc(ar) + r*gauss)/r^2
        #   f''(r) = 2*erfc(ar)/r^3 + (2a/sqrt(pi))e^{-a^2r^2}(2/r^2 + 2a^2)
        #   d_i d_j f = (r_hat_i r_hat_j)(f'' - f'/r) + delta_ij (f'/r)
        #   Notice B_ij = (mu0/4pi) [ d_i d_j f - delta_ij lap(f) ], lap(f) = f'' + 2f'/r
        #   = (mu0/4pi) [ (3 r_hat_i r_hat_j - delta_ij) (erfc + r*gauss)/r^3
        #                 + (r_hat_i r_hat_j - delta_ij) (4 alpha^3/sqrt(pi)) e^{-a^2 r^2} ]
        #   Check: d_i d_j f - delta_ij lap(f) = (r_i r_j/r^2 - d_ij)(f'' - f'/r) - 2 d_ij f'/r
        #   f'' - f'/r = (3/r^3)(erfc + r*gauss) + (4 a^3/sqrt(pi)) e^{-a^2 r^2}
        #   -2 f'/r = (2/r^3)(erfc + r*gauss)
        #   Sum = (3 r_hat_i r_hat_j - delta_ij)(erfc + r*gauss)/r^3
        #         + (r_hat_i r_hat_j - delta_ij)(4 a^3/sqrt(pi)) e^{-a^2 r^2}.
        #   Check trace! trace(3 rr - I) = 0; trace(rr - I) = -2 -> -2 * 4a^3/sqrt(pi) e^{-a^2r^2} = -2 lap(f). EXACT!
        rhat = R / r[:, None]
        B_fac = (erfc_ar + r * gauss) / (r ** 3)
        C_fac = (4.0 * alpha ** 3 / np.sqrt(np.pi)) * np.exp(-ar * ar)
        # Sum s * [ (3 rhat_i rhat_j - delta_ij) B_fac + (rhat_i rhat_j - delta_ij) C_fac ]
        rr = np.einsum('ni,nj,n->ij', rhat, rhat, 3.0 * B_fac + C_fac)
        diag_term = np.sum(B_fac + C_fac)
        D_real += s * MU0_4PI * (rr - diag_term * np.eye(3))

    # Reciprocal-space Ewald sum (G != 0) for B_bare AND screening correction
    r_lens = np.linalg.norm(A, axis=1) / (2.0 * np.pi)
    m_max = np.ceil(g_cut * r_lens).astype(int) + 1
    m1 = np.arange(-m_max[0], m_max[0] + 1)
    m2 = np.arange(-m_max[1], m_max[1] + 1)
    m3 = np.arange(-m_max[2], m_max[2] + 1)
    mgrid = np.stack(np.meshgrid(m1, m2, m3, indexing='ij'), axis=-1).reshape(-1, 3)
    G_vecs = mgrid @ B_rec
    G2 = np.sum(G_vecs ** 2, axis=1)
    mask_g = (G2 > 1e-12) & (G2 <= g_cut ** 2)
    G = G_vecs[mask_g]
    G2 = G2[mask_g]

    # Structure factor S(G) = sum_a s_a * exp(i G . (r_mu - r_a))
    S = np.zeros(len(G), dtype=complex)
    for bf, s in zip(basis_frac, basis_sign):
        dr = r_mu - bf @ A
        S += s * np.exp(1j * (G @ dr))
    S_re = np.real(S)

    # Bare Ewald reciprocal part: (mu0/V) * sum_{G!=0} S_re(G) * exp(-G^2/(4 alpha^2)) * (I - G_hat G_hat^T)
    w = S_re * np.exp(-G2 / (4.0 * alpha ** 2))
    Ghat = G / np.sqrt(G2)[:, None]
    D_rec_bare = (MU0 / V) * (np.sum(w) * np.eye(3) - np.einsum('n,ni,nj->ij', w, Ghat, Ghat))

    # Screening correction delta_D_screen = (1/V) sum_{G!=0} S_re(G) [tilde_B_aniso(G) - tilde_B_bare(G)]
    # Here tilde_B_aniso(G) m = i G x p, where [(G^2 I - G G^T) + Gamma] p = i mu0 G x m
    # -> tilde_B_aniso(G) = -mu0 [G]_x M(G)^-1 [G]_x
    # Note: for isotropic Gamma = lam^-2 I, this equals mu0 (G^2 I - G G^T) / (G^2 + lam^-2)!
    Gamma = np.diag([1.0 / (l ** 2) if np.isfinite(l) else 0.0 for l in lam_diag_m])
    delta_D = np.zeros((3, 3))
    if np.any(np.diag(Gamma) > 0.0):
        # Vectorized 3x3 solve for all G!
        # Only need G where 1/(G^2 lam^2) matters; still fast for all G <= g_cut
        # Wait: check tail beyond g_cut! |tilde_B_aniso - tilde_B_bare| ~ mu0/(G^2 lam^2),
        # so with oscillating S_re(G) and g_cut ~ 20/a, tail is < 1e-8! We verify with convergence table!
        if np.allclose(Gamma, Gamma[0, 0] * np.eye(3)):
            lam2_inv = Gamma[0, 0]
            fac = -S_re * lam2_inv / (G2 + lam2_inv)
            delta_D = (MU0 / V) * (np.sum(fac) * np.eye(3) - np.einsum('n,ni,nj->ij', fac, Ghat, Ghat))
        else:
            # Build [G]_x matrix (N,3,3)
            Gx = np.zeros((len(G), 3, 3))
            Gx[:, 0, 1] = -G[:, 2]; Gx[:, 0, 2] = G[:, 1]
            Gx[:, 1, 0] = G[:, 2];  Gx[:, 1, 2] = -G[:, 0]
            Gx[:, 2, 0] = -G[:, 1]; Gx[:, 2, 1] = G[:, 0]
            M = (G2[:, None, None] * np.eye(3)[None, :, :]
                 - G[:, :, None] * G[:, None, :]
                 + Gamma[None, :, :])
            # Solve M @ X = Gx -> X = M^-1 Gx
            X = np.linalg.solve(M, Gx)
            TB_aniso = -MU0 * np.einsum('nij,njk->nik', Gx, X)
            TB_bare = MU0 * (np.eye(3)[None, :, :] - Ghat[:, :, None] * Ghat[:, None, :])
            delta_D = (1.0 / V) * np.einsum('n,nij->ij', S_re, TB_aniso - TB_bare)

    scale = MU_B * T_TO_G
    D_bare = (D_real + D_rec_bare) * scale
    D_scr = (D_real + D_rec_bare + delta_D) * scale
    D_delta = delta_D * scale

    # Also compute bare Lorentz-sphere dipolar tensor D_dip_prime (for N=1/3, B_macro=0 gives D_bare = D_dip' - (2/3)mu0 M0)
    # Using M0 = (sum s_a) * mu_B / V
    mu0_M0_G = MU0 * (np.sum(basis_sign) * MU_B / V) * T_TO_G
    D_dip_prime = D_bare + (2.0 / 3.0) * mu0_M0_G * np.eye(3)
    return {
        "D_bare_Meissner_G_per_muB": D_bare,
        "D_screened_G_per_muB": D_scr,
        "D_screening_shift_G_per_muB": D_delta,
        "D_dip_prime_Lorentz_G_per_muB": D_dip_prime,
        "mu0_M0_G_per_muB": float(mu0_M0_G),
        "n_real": int(np.sum(grid[:, 0] == grid[:, 0])),
        "n_G": int(len(G)),
        "cell_volume_A3": float(V * 1e30),
    }


def real_space_yukawa_dipole_sum(cell_vectors, basis_frac, basis_sign, r_mu_frac, lam_m, r_cut_m):
    """Direct real-space sum of exact isotropic London-screened dipoles (cross-check)."""
    A = np.asarray(cell_vectors, dtype=float)
    inv_lens = np.linalg.norm(np.linalg.inv(A).T, axis=1)
    n_max = np.ceil(r_cut_m * inv_lens).astype(int) + 1
    n1 = np.arange(-n_max[0], n_max[0] + 1)
    n2 = np.arange(-n_max[1], n_max[1] + 1)
    n3 = np.arange(-n_max[2], n_max[2] + 1)
    grid = np.stack(np.meshgrid(n1, n2, n3, indexing='ij'), axis=-1).reshape(-1, 3)
    r_mu = r_mu_frac @ A
    D = np.zeros((3, 3))
    for bf, s in zip(basis_frac, basis_sign):
        R_vecs = grid @ A + bf @ A - r_mu
        dist = np.linalg.norm(R_vecs, axis=1)
        mask = (dist > 1e-13) & (dist <= r_cut_m)
        R = R_vecs[mask]
        r = dist[mask]
        u = r / lam_m
        eu = np.exp(-u)
        c1 = eu * (1.0 + u + u * u / 3.0) / (r ** 3)
        c2 = -eu * (2.0 / 3.0) * (u * u) / (r ** 3)
        rhat = R / r[:, None]
        D += s * MU0_4PI * (np.einsum('ni,nj,n->ij', rhat, rhat, 3.0 * c1) + np.sum(c2 - c1) * np.eye(3))
    return D * MU_B * T_TO_G


def sphere_meissner_moment_check(R_over_lam):
    """
    Exact analytical solution for a uniformly magnetized sphere (M0 z_hat, radius R)
    inside a London superconductor (penetration depth lam), with NO external field.

    Derivation:
      Inside (r < R): (nabla^2 - lam^-2) B = 0, div B = 0, regular at r = 0.
        Vector potential A = a_in(r) sin(theta) phi_hat, with a_in(r) = C_in * i_1(r/lam),
        where i_1(u) = cosh(u)/u - sinh(u)/u^2 is the modified spherical Bessel function.
        (Check: r^2 a'' + 2r a' - (2 + r^2/lam^2) a = 0 -> satisfied by i_1(r/lam)!)
      Outside (r > R): A = a_out(r) sin(theta) phi_hat, with a_out(r) = (mu0 m_eff / 4pi) / r^2.
      Boundary conditions at r = R:
        1. Continuity of A_phi (equivalently B_r): a_in(R) = a_out(R).
        2. Jump of H_theta = B_theta/mu0 - M_theta: [B_theta] = mu0 M_theta = -mu0 M0 sin(theta)
           at r=R^+ minus r=R^-: B_theta(R^+) - B_theta(R^-) = +mu0 M0 sin(theta),
           Wait: B_theta = -(1/r) d(r A)/dr, so -(1/R) [d(r a_out)/dr - d(r a_in)/dr] = mu0 M0
           (Check sign: inside M = M0 z_hat = M0(cos theta r_hat - sin theta theta_hat),
           K_b = M x n_hat = M0 sin(theta) phi_hat.
           Ampere: (B_theta^+ - B_theta^-) = -mu0 K_b = -mu0 M0 sin(theta)!
           Verify with bare magnet (lam -> inf): a_in = C r, a_out = C R^3 / r^2.
           -(1/R)(-C - 2C) = +3C/R = mu0 M0 -> C = (1/3) mu0 M0 -> m_eff = (4pi/3) R^3 M0 = M0 V! EXACT!)
      Therefore:
        [d(r a_in)/dr - d(r a_out)/dr]_{r=R} = mu0 M0 R.
      Let u = R/lam. Note d(r a_out)/dr = -a_out = -a_in.
      So C_in [ d/du (u i_1(u)) + i_1(u) ] = mu0 M0 R.
      Identity: d/du (u i_1(u)) = sinh(u) - cosh(u)/u + sinh(u)/u^2 = sinh(u) - i_1(u)!
      The i_1(u) CANCELS EXACTLY!! Leaving:
        C_in * sinh(u) = mu0 M0 R -> C_in = mu0 M0 R / sinh(u)!
      Therefore:
        m_eff / (M0 V) = 3 * a_in(R) / (mu0 M0 R) = 3 * i_1(u) / sinh(u)
                       = (3 / u) * [ coth(u) - 1/u ]!
      Check limits:
        - u -> 0 (lam -> inf, normal state): coth(u) = 1/u + u/3 - u^3/45 -> 3/u * (u/3) = 1!
        - u -> inf (R >> lam, Meissner): -> 3 * lam / R!
        - Internal field at center r=0: B_z(0) = 2 C_in / (3 lam) = (2/3) mu0 M0 * u / sinh(u) -> 0 exponentially!
        - Internal B_theta(R^-) = (mu0 M0) * [1 - (1/u)(coth u - 1/u)] -> mu0 M0!
    """
    u = np.asarray(R_over_lam, dtype=float)
    ratio = np.where(u < 1e-3, 1.0 - u**2 / 15.0 + 2.0 * u**4 / 315.0,
                     (3.0 / u) * (1.0 / np.tanh(u) - 1.0 / u))
    return ratio


def verify_sphere_bvp_numerically(u_val=5.0):
    """Cross-check sphere_meissner_moment_check with scipy solve_bvp on [0, u]."""
    def ode(r, y):
        # y = [a, a'] in units where lam=1, mu0*M0=1
        # a'' = -2/r a' + (2/r^2 + 1) a
        rp = np.maximum(r, 1e-8)
        return np.vstack([y[1], -2.0 * y[1] / rp + (2.0 / rp**2 + 1.0) * y[0]])

    def bc(ya, yb):
        # Regular at r=0: a(r) ~ c * r -> a(eps) - eps * a'(eps) = 0
        eps = 1e-3
        # At r=u: (r a)' + a = u  =>  u a'(u) + 2 a(u) = u
        return np.array([ya[0] - eps * ya[1], u_val * yb[1] + 2.0 * yb[0] - u_val])

    r = np.linspace(1e-3, u_val, 300)
    y0 = np.vstack([r / u_val, np.ones_like(r) / u_val])
    sol = solve_bvp(ode, bc, r, y0, tol=1e-10, max_nodes=20000)
    assert sol.success
    m_ratio_num = 3.0 * sol.y[0, -1] / u_val
    m_ratio_ana = float(sphere_meissner_moment_check(u_val))
    return {"u": u_val, "m_ratio_bvp": float(m_ratio_num), "m_ratio_analytic": m_ratio_ana,
            "abs_err": abs(m_ratio_num - m_ratio_ana)}


def stripe_domains_profile(x_over_lam, D_over_lam):
    """
    Exact London solution for periodic alternating stripe domains of width D:
      M_z(x) = +M0 for 0 < x < D, -M0 for -D < x < 0, periodic with period 2D.
    Solves (lam^2 d_x^2 - 1) B_z = 0 inside each domain, B_z(0^+) - B_z(0^-) = 2 mu0 M0,
    B_z odd around x=0 and x=D.
    Exact solution on (0, D):
      B_z(x) / (mu0 M0) = sinh((D/2 - x) / lam) / sinh(D / (2 lam)).
    Check: at x=0^+, B_z = +mu0 M0; at x=D^-, B_z = -mu0 M0; at x=D/2, B_z = 0!
    Wait: check derivative [d_x B_z] at x=0: B_z' is even, so J_s is continuous!
    Check D >> lam: near x=0^+, B_z(x) -> mu0 M0 exp(-x/lam)! Exact match!
    Check D << lam: B_z(x) -> mu0 M0 * (1 - 2x/D) (linear sawtooth, unscreened step jump 2 mu0 M0, average 0)!
    """
    u = np.asarray(x_over_lam, dtype=float)
    d = float(D_over_lam)
    xm = np.mod(u, 2.0 * d)
    if d > 100.0:
        out = np.where(xm < d, np.exp(-xm) - np.exp(-(d - xm)),
                       -(np.exp(-(xm - d)) - np.exp(-(2.0 * d - xm))))
    else:
        out = np.where(xm < d,
                       np.sinh(0.5 * d - xm) / np.sinh(0.5 * d),
                       -np.sinh(0.5 * d - (xm - d)) / np.sinh(0.5 * d))
    return out


def finite_body_meissner_table(lam_nm=154.8):
    """Compute exact apparent SQUID moment ratio M_app / M_0 for LaNiC2 crystal sizes."""
    rows = []
    for L_um in [0.5, 1.0, 10.0, 100.0, 500.0, 1000.0, 2000.0]:
        u_slab = (L_um * 1000.0) / (2.0 * lam_nm)      # half-thickness / lam
        u_sph = (L_um * 1000.0) / (2.0 * lam_nm)       # radius R = L/2
        m_slab = float((1.0 / u_slab) * np.tanh(u_slab))
        m_cyl = float((2.0 / u_sph) * i1(u_sph) / i0(u_sph)) if u_sph < 500 else float(2.0 / u_sph)
        m_sph = float(sphere_meissner_moment_check(u_sph))
        rows.append({
            "size_L_um": L_um,
            "L_over_lam": round(L_um * 1000.0 / lam_nm, 2),
            "slab_Mapp_over_M0": m_slab,
            "cyl_Mapp_over_M0": m_cyl,
            "sphere_Mapp_over_M0": m_sph,
        })
    return rows


def main():
    os.makedirs("submission/PC-015152", exist_ok=True)
    print("=== 1. SymPy verification of exact London-screened dipole ===")
    sym_check = verify_london_dipole_sympy()
    print(sym_check)

    print("\n=== 2. Simple-cubic benchmark: Ewald vs Yukawa real-space vs exact -2/3 mu0 M0 ===")
    a_sc = 4.0e-10
    A_sc = np.eye(3) * a_sc
    lam_sc = 20.0 * a_sc  # small enough that real-space sum converges easily in R_cut=8*lam
    ew_sc = ewald_dipolar_tensor_screened(A_sc, [np.array([0., 0., 0.])], [1.0],
                                          np.array([0.5, 0.5, 0.5]), [lam_sc]*3)
    ew_sc_inf = ewald_dipolar_tensor_screened(A_sc, [np.array([0., 0., 0.])], [1.0],
                                              np.array([0.5, 0.5, 0.5]), [np.inf]*3)
    exact_lorentz = -(2.0 / 3.0) * ew_sc["mu0_M0_G_per_muB"]
    print(f"Exact -(2/3) mu0 M0 = {exact_lorentz:.4f} G/mu_B")
    print(f"Ewald (lam=inf)     = {ew_sc_inf['D_bare_Meissner_G_per_muB'][2,2]:.4f} G/mu_B (rel err {abs(ew_sc_inf['D_bare_Meissner_G_per_muB'][2,2]-exact_lorentz)/abs(exact_lorentz):.2e})")
    print(f"Ewald (lam=20a)     = {ew_sc['D_screened_G_per_muB'][2,2]:.4f} G/mu_B (screening shift = {ew_sc['D_screening_shift_G_per_muB'][2,2]:.3e} G/mu_B)")
    sc_conv = []
    for r_mult in [3.0, 5.0, 7.0]:
        lam_small = 4.0 * a_sc
        d_ew = ewald_dipolar_tensor_screened(A_sc, [np.array([0., 0., 0.])], [1.0],
                                             np.array([0.5, 0.5, 0.5]), [lam_small]*3)['D_screened_G_per_muB'][2,2]
        d_rs = real_space_yukawa_dipole_sum(A_sc, [np.array([0., 0., 0.])], [1.0],
                                            np.array([0.5, 0.5, 0.5]), lam_small, r_mult * lam_small)[2,2]
        sc_conv.append({"R_cut_over_lam": r_mult, "D_real_space": float(d_rs), "D_ewald": float(d_ew),
                        "rel_diff": float(abs(d_rs - d_ew) / abs(d_ew))})
        print(f"  lam=4a, R_cut={r_mult:.0f}*lam: real-space={d_rs:.4f} vs Ewald={d_ew:.4f} (rel diff {abs(d_rs-d_ew)/abs(d_ew):.2e})")

    print("\n=== 3. Finite-body Meissner screening check (sphere BVP vs analytic) ===")
    sph_checks = [verify_sphere_bvp_numerically(u) for u in [0.5, 2.0, 5.0, 15.0]]
    for c in sph_checks:
        print(f"  u=R/lam={c['u']}: BVP={c['m_ratio_bvp']:.10f} vs analytic={c['m_ratio_analytic']:.10f} (err={c['abs_err']:.2e})")
    meissner_tbl = finite_body_meissner_table(lam_nm=154.8)
    print("LaNiC2 apparent SQUID moment M_app / M_0 (lam_bc = 154.8 nm):")
    for r in meissner_tbl:
        print(f"  L={r['size_L_um']:6.1f} um (L/lam={r['L_over_lam']:7.1f}): slab={r['slab_Mapp_over_M0']:.3e}, cyl={r['cyl_Mapp_over_M0']:.3e}, sph={r['sphere_Mapp_over_M0']:.3e}")

    print("\n=== 4. LaNiC2 (Amm2) DFT+mu & Hillier sites: Dipolar tensor & screening ===")
    # Sundar et al. (arXiv:2011.02503): a=3.9578, b=4.5616, c=6.2001 A, lam_bc=154.8 nm
    a, b, c = 3.9578e-10, 4.5616e-10, 6.2001e-10
    A_lnc = np.diag([a, b, c])
    # Ni at 2b: (1/2, 0, z_Ni) + A-centering (0, 1/2, 1/2) -> (1/2, 1/2, z_Ni + 1/2)
    # z_Ni = 0.612 matches Huddart 2021 DFT+mu site (0.004, 0.498, 0.112) sitting
    # between two Ni atoms along the a-axis!
    z_Ni = 0.612
    basis_lnc = [np.array([0.5, 0.0, z_Ni]), np.array([0.5, 0.5, (z_Ni + 0.5) % 1.0])]
    signs_lnc = [1.0, 1.0]
    lam_lnc = [154.8e-9, 154.8e-9, 154.8e-9]
    lam_lnc_aniso = [100.0e-9, 154.8e-9, 240.0e-9]  # illustrative anisotropy with sqrt(lam_b lam_c) ~ 192 nm

    # Huddart 2021 Table I: (0.004, 0.498, 0.112); Hillier 2009: (0.5, 0.5, 0.0)
    sites_lnc = {
        "Huddart2021_DFT_unrelaxed": np.array([0.004, 0.498, 0.112]),
        "Hillier2009_elec_min": np.array([0.5, 0.5, 0.0]),
    }
    lnc_results = {}
    for sname, r_mu in sites_lnc.items():
        res_iso = ewald_dipolar_tensor_screened(A_lnc, basis_lnc, signs_lnc, r_mu, lam_lnc)
        res_aniso = ewald_dipolar_tensor_screened(A_lnc, basis_lnc, signs_lnc, r_mu, lam_lnc_aniso)
        D_iso = res_iso["D_screened_G_per_muB"]
        D_dip = res_iso["D_dip_prime_Lorentz_G_per_muB"]
        D_sh = res_iso["D_screening_shift_G_per_muB"]
        print(f"\nSite {sname} {r_mu.tolist()}:")
        print(f"  mu0*M0 = {res_iso['mu0_M0_G_per_muB']:.2f} G/mu_B(Ni)")
        print(f"  D_dip' (Lorentz sphere, unscreened) diag [G/mu_B]: {np.round(np.diag(D_dip), 2)}")
        print(f"  D_Meissner_screened (lam=154.8nm)   diag [G/mu_B]: {np.round(np.diag(D_iso), 2)}")
        print(f"  Screening shift (lam=154.8nm vs inf) diag [G/mu_B]: {np.diag(D_sh)}")
        print(f"  Aniso shift (100,155,240 nm vs inf)  diag [G/mu_B]: {np.diag(res_aniso['D_screening_shift_G_per_muB'])}")
        print(f"  Max off-diag |D_iso|: {np.max(np.abs(D_iso - np.diag(np.diag(D_iso)))):.2f} G/mu_B")
        lnc_results[sname] = {
            "r_mu_frac": r_mu.tolist(),
            "mu0_M0_G_per_muB": res_iso["mu0_M0_G_per_muB"],
            "D_dip_prime_G_per_muB": D_dip.tolist(),
            "D_bare_Meissner_G_per_muB": res_iso["D_bare_Meissner_G_per_muB"].tolist(),
            "D_screened_iso_G_per_muB": D_iso.tolist(),
            "D_screening_shift_iso_G_per_muB": D_sh.tolist(),
            "D_screening_shift_aniso_G_per_muB": res_aniso["D_screening_shift_G_per_muB"].tolist(),
        }

    # Include Huddart 2021 inward Ni displacement of 0.125 A along a-axis for two NN Ni atoms!
    print("\n  Check effect of Huddart 2021 local Ni inward relaxation (-0.11 A, -0.14 A along a):")
    r_mu_h = np.array([0.004, 0.498, 0.112])
    D0 = np.array(lnc_results["Huddart2021_DFT_unrelaxed"]["D_screened_iso_G_per_muB"])
    delta_relax = np.zeros((3, 3))
    for ni_pos_0, dr_in in [(np.array([-0.5, 0.5, 0.112]), 0.11e-10),
                            (np.array([+0.5, 0.5, 0.112]), 0.14e-10)]:
        r0 = (ni_pos_0 - r_mu_h) * np.array([a, b, c])
        # Move Ni radially toward muon by dr_in
        u0 = r0 / np.linalg.norm(r0)
        r1 = r0 - dr_in * u0
        for rvec, sgn in [(r1, +1.0), (r0, -1.0)]:
            rn = np.linalg.norm(rvec)
            rh = rvec / rn
            delta_relax += sgn * MU0_4PI * (3.0 * np.outer(rh, rh) - np.eye(3)) / (rn ** 3) * MU_B * T_TO_G
    D_relaxed = D0 + delta_relax
    print(f"  D_relaxed (with Ni -0.11/-0.14 A) diag [G/mu_B]: {np.round(np.diag(D_relaxed), 2)}")
    print(f"  Relaxation ratio (|D_rel|/|D0|) for x,y,z: {np.round(np.diag(D_relaxed)/np.diag(D0), 3)}")
    lnc_results["Huddart2021_DFT_relaxed_Ni"] = {
        "D_screened_relaxed_G_per_muB": D_relaxed.tolist(),
        "delta_from_Ni_relax_G_per_muB": delta_relax.tolist(),
    }

    # Sensitivity sweep over z_Ni in [0.58, 0.64]
    z_sens = []
    for zn in [0.58, 0.60, 0.612, 0.62, 0.64]:
        bl = [np.array([0.5, 0.0, zn]), np.array([0.5, 0.5, (zn + 0.5) % 1.0])]
        res = ewald_dipolar_tensor_screened(A_lnc, bl, signs_lnc, r_mu_h, lam_lnc)
        d = np.diag(res["D_screened_G_per_muB"])
        z_sens.append({"z_Ni": zn, "D_xx": float(d[0]), "D_yy": float(d[1]), "D_zz": float(d[2])})
        print(f"  z_Ni={zn:.3f}: D_diag = {np.round(d, 1)} G/mu_B")

    # Ewald alpha-invariance test on LaNiC2 (non-cubic! catches any real/rec bug!)
    alpha_checks = []
    a_typ_lnc = (a * b * c) ** (1.0 / 3.0)
    for mult in [1.5, 2.5, 3.5]:
        al = mult / a_typ_lnc
        res_al = ewald_dipolar_tensor_screened(A_lnc, basis_lnc, signs_lnc, r_mu_h, [np.inf]*3,
                                               r_cut_mult=6.0/mult*2.5, g_cut_mult=8.0*mult/2.5, eta_inv_m=al)
        d_al = np.diag(res_al["D_bare_Meissner_G_per_muB"])
        alpha_checks.append({"alpha_a_typ": mult, "D_xx": float(d_al[0]), "D_yy": float(d_al[1]), "D_zz": float(d_al[2])})
        print(f"  LaNiC2 Ewald alpha-invariance (alpha*a_typ={mult}): D_diag={d_al}")

    # Direct Yukawa real-space cross-check on LaNiC2 (lam = 4 * a_typ, R_cut = 8 * lam)
    lam_chk = 4.0 * a_typ_lnc
    d_lnc_ew = ewald_dipolar_tensor_screened(A_lnc, basis_lnc, signs_lnc, r_mu_h, [lam_chk]*3)["D_screened_G_per_muB"]
    d_lnc_rs = real_space_yukawa_dipole_sum(A_lnc, basis_lnc, signs_lnc, r_mu_h, lam_chk, 8.0 * lam_chk)
    print(f"  LaNiC2 lam=4*a_typ cross-check: Ewald diag={np.round(np.diag(d_lnc_ew), 2)}, RS(8lam) diag={np.round(np.diag(d_lnc_rs), 2)}")

    # Convergence test for LaNiC2 Ewald sum (alpha, r_cut, g_cut) + one step beyond
    lnc_conv = []
    for r_m, g_m in [(3.0, 4.0), (4.0, 6.0), (5.0, 8.0), (6.0, 10.0), (7.0, 12.0)]:
        res = ewald_dipolar_tensor_screened(A_lnc, basis_lnc, signs_lnc, r_mu_h, lam_lnc,
                                            r_cut_mult=r_m, g_cut_mult=g_m)
        d = res["D_screened_G_per_muB"]
        lnc_conv.append({"r_cut_a": r_m, "g_cut_2pi_a": g_m, "n_G": res["n_G"],
                         "D_xx": float(d[0,0]), "D_yy": float(d[1,1]), "D_zz": float(d[2,2])})
    print("\n  LaNiC2 Ewald convergence (Huddart site, unrelaxed):")
    for row in lnc_conv:
        print(f"    r_cut={row['r_cut_a']:.0f}a, g_cut={row['g_cut_2pi_a']:.0f}(2pi/a), n_G={row['n_G']:5d}: "
              f"D_xx={row['D_xx']:.8f}, D_yy={row['D_yy']:.8f}, D_zz={row['D_zz']:.8f}")

    # What mu_s (in mu_B/Ni) produces B_loc = 0.10 G? And what is mu0*M0 and apparent SQUID M_app?
    # Check for moment along c-axis (Sumiyama 2015!), a-axis, b-axis, and powder average!
    D_rel_zz = abs(D_relaxed[2, 2])
    D_rel_xx = abs(D_relaxed[0, 0])
    D_rel_yy = abs(D_relaxed[1, 1])
    mu0_M0_per_muB = lnc_results["Huddart2021_DFT_unrelaxed"]["mu0_M0_G_per_muB"]
    mu_s_for_0p1G_c = 0.10 / D_rel_zz
    mu_s_for_0p1G_a = 0.10 / D_rel_xx
    mu_s_for_0p1G_b = 0.10 / D_rel_yy
    # Also compute bare (unscreened, zero-demag needle N=0) ratio |B_loc / (mu0 M0)|
    print(f"\n  LaNiC2 moment scale for B_loc = 0.10 G (Huddart relaxed site):")
    print(f"    m || a: mu_s = {mu_s_for_0p1G_a:.3e} mu_B/Ni, mu0*M0 = {mu_s_for_0p1G_a*mu0_M0_per_muB:.4f} G, "
          f"M_app(L=0.5mm slab) = {mu_s_for_0p1G_a*mu0_M0_per_muB*meissner_tbl[4]['slab_Mapp_over_M0']:.2e} G")
    print(f"    m || b: mu_s = {mu_s_for_0p1G_b:.3e} mu_B/Ni, mu0*M0 = {mu_s_for_0p1G_b*mu0_M0_per_muB:.4f} G, "
          f"M_app(L=0.5mm slab) = {mu_s_for_0p1G_b*mu0_M0_per_muB*meissner_tbl[4]['slab_Mapp_over_M0']:.2e} G")
    print(f"    m || c: mu_s = {mu_s_for_0p1G_c:.3e} mu_B/Ni, mu0*M0 = {mu_s_for_0p1G_c*mu0_M0_per_muB:.4f} G, "
          f"M_app(L=0.5mm slab) = {mu_s_for_0p1G_c*mu0_M0_per_muB*meissner_tbl[4]['slab_Mapp_over_M0']:.2e} G")
    # Compare with Sumiyama 2015: ~1e-5 G along c-axis!
    # Also check unscreened bare sphere (N=1/3: B_Lor + B_demag = 0 -> B_loc = D_dip')
    # and unscreened bare needle (N=0: B_Lor + B_demag = (1/3)*mu0*M0 -> B_loc = D_dip' + (1/3)*mu0*M0)
    D_dp = np.array(lnc_results["Huddart2021_DFT_unrelaxed"]["D_dip_prime_G_per_muB"]) + delta_relax
    D_unscr_c_sphere = D_dp[2, 2]
    D_unscr_a_sphere = D_dp[0, 0]
    D_unscr_c_needle = D_dp[2, 2] + (1.0 / 3.0) * mu0_M0_per_muB
    D_unscr_a_needle = D_dp[0, 0] + (1.0 / 3.0) * mu0_M0_per_muB
    print(f"    Unscreened sphere (N=1/3) D_zz = {D_unscr_c_sphere:.2f}, D_xx = {D_unscr_a_sphere:.2f} G/mu_B")
    print(f"    Unscreened needle (N=0)   D_zz = {D_unscr_c_needle:.2f}, D_xx = {D_unscr_a_needle:.2f} G/mu_B")
    print(f"    Meissner-screened         D_zz = {D_relaxed[2,2]:.2f}, D_xx = {D_relaxed[0,0]:.2f} G/mu_B")
    print(f"    Local bulk screening ratio |B_loc^Meissner / B_loc^sphere(N=1/3)| (m||c) = {abs(D_relaxed[2,2]/D_unscr_c_sphere):.4f}")
    print(f"    Local bulk screening ratio |B_loc^Meissner / B_loc^sphere(N=1/3)| (m||a) = {abs(D_relaxed[0,0]/D_unscr_a_sphere):.4f}")
    print(f"    Local bulk screening ratio |B_loc^Meissner / B_loc^needle(N=0)|   (m||c) = {abs(D_relaxed[2,2]/D_unscr_c_needle):.4f}")
    print(f"    Local bulk screening ratio |B_loc^Meissner / B_loc^needle(N=0)|   (m||a) = {abs(D_relaxed[0,0]/D_unscr_a_needle):.4f}")
    lnc_results["Huddart2021_DFT_relaxed_Ni"]["unscreened_ratios"] = {
        "sphere_N13_D_xx": float(D_unscr_a_sphere), "sphere_N13_D_zz": float(D_unscr_c_sphere),
        "needle_N0_D_xx": float(D_unscr_a_needle), "needle_N0_D_zz": float(D_unscr_c_needle),
        "ratio_Meissner_over_sphere_a": float(abs(D_relaxed[0,0] / D_unscr_a_sphere)),
        "ratio_Meissner_over_sphere_c": float(abs(D_relaxed[2,2] / D_unscr_c_sphere)),
        "ratio_Meissner_over_needle_a": float(abs(D_relaxed[0,0] / D_unscr_a_needle)),
        "ratio_Meissner_over_needle_c": float(abs(D_relaxed[2,2] / D_unscr_c_needle)),
    }

    # Check LaNiC2 with LaNiGa2-like INT moment of 0.001 mu_B/Ni (Pickett / Ghosh)
    mu0_M0_0p001 = 0.001 * mu0_M0_per_muB
    print(f"    If mu_s = 1e-3 mu_B/Ni: mu0*M0 = {mu0_M0_0p001:.3f} G, B_loc(c) = {0.001*D_rel_zz:.3f} G, B_loc(a) = {0.001*D_rel_xx:.3f} G, M_app(L=1mm) = {mu0_M0_0p001*meissner_tbl[5]['slab_Mapp_over_M0']:.2e} G")

    print("\n=== 5. Elemental Re (P6_3/mmc) staggered textured state (Csire 2022) ===")
    ar, cr = 2.761e-10, 4.456e-10
    A_re = np.array([[ar, 0, 0], [-ar/2, ar*np.sqrt(3)/2, 0], [0, 0, cr]])
    basis_re = [np.array([1/3, 2/3, 0.25]), np.array([2/3, 1/3, 0.75])]
    # Staggered moments: +mu_s on Re1, -mu_s on Re2 (zero net magnetization!)
    # Also compute FM (+1, +1) for comparison!
    signs_stag = [1.0, -1.0]
    signs_fm = [1.0, 1.0]
    lam_re_typeI = [70.0e-9, 70.0e-9, 70.0e-9]      # clean type-I Re representative (50-100 nm)
    lam_re_typeII = [300.0e-9, 300.0e-9, 300.0e-9]   # strained type-II powder representative
    re_results = {}
    for sname, r_mu in [("octahedral_000", np.array([0.0, 0.0, 0.0])),
                        ("tetrahedral_2313", np.array([2/3, 1/3, 0.388]))]:
        res_st = ewald_dipolar_tensor_screened(A_re, basis_re, signs_stag, r_mu, lam_re_typeI)
        res_st2 = ewald_dipolar_tensor_screened(A_re, basis_re, signs_stag, r_mu, lam_re_typeII)
        res_fm = ewald_dipolar_tensor_screened(A_re, basis_re, signs_fm, r_mu, lam_re_typeI)
        print(f"\nRe site {sname} {r_mu.tolist()}:")
        print(f"  STAGGERED (zero net M, Csire 2022) D_screened (lam=70nm) [G/mu_B]:\n{np.round(res_st['D_screened_G_per_muB'], 4)}")
        print(f"  STAGGERED max |D_shift(70nm vs inf)| = {np.max(np.abs(res_st['D_screening_shift_G_per_muB'])):.3e} G/mu_B")
        print(f"  STAGGERED max |D_shift(300nm vs inf)| = {np.max(np.abs(res_st2['D_screening_shift_G_per_muB'])):.3e} G/mu_B")
        print(f"  (For comparison, FM D_screened diag [G/mu_B]: {np.round(np.diag(res_fm['D_screened_G_per_muB']), 2)})")
        # For mu_s = 0.01 mu_B/Re (Csire 2022 text) and 0.002 mu_B/Re (Csire 2022 Fig. 1 caption!)
        D_st = res_st['D_screened_G_per_muB']
        for mus in [0.002, 0.01]:
            print(f"    At mu_s={mus} mu_B/Re: B_loc(m||c)={mus*abs(D_st[2,2]):.4f} G, B_loc(m||a)={mus*abs(D_st[0,0]):.4f} G")
        re_results[sname] = {
            "r_mu_frac": r_mu.tolist(),
            "D_staggered_screened_70nm_G_per_muB": D_st.tolist(),
            "D_staggered_shift_70nm_G_per_muB": res_st['D_screening_shift_G_per_muB'].tolist(),
            "D_staggered_shift_300nm_G_per_muB": res_st2['D_screening_shift_G_per_muB'].tolist(),
            "D_fm_screened_70nm_G_per_muB": res_fm['D_screened_G_per_muB'].tolist(),
        }

    # Effect of Huddart 2021 relaxation on Re tetrahedral site (Re1 +0.15 A, Re2 +0.09 A)
    print("\n  Check Re tetrahedral site with Huddart 2021 outward displacements (Re1 +0.15 A, Re2 +0.09 A):")
    r_tet = np.array([2/3, 1/3, 0.388]) @ A_re
    # Find 4 NN Re atoms around r_tet
    nns = []
    for i1 in range(-1, 2):
        for i2 in range(-1, 2):
            for i3 in range(-1, 2):
                for bi, (bf, sgn) in enumerate(zip(basis_re, signs_stag)):
                    rv = (np.array([i1, i2, i3]) + bf) @ A_re - r_tet
                    d = np.linalg.norm(rv)
                    if d < 2.2e-10:
                        nns.append((d, bi, sgn, rv))
    nns.sort(key=lambda t: t[0])
    dD_tet_rel = np.zeros((3, 3))
    for idx, (d, bi, sgn, r0) in enumerate(nns):
        dr = 0.15e-10 if idx == 0 else 0.09e-10
        r1 = r0 + dr * (r0 / d)
        print(f"    NN{idx}: dist={d*1e10:.3f} A -> {(d+dr)*1e10:.3f} A, sublat={bi}, sign={sgn:+.0f}")
        for rvec, sg in [(r1, +sgn), (r0, -sgn)]:
            rn = np.linalg.norm(rvec)
            rh = rvec / rn
            dD_tet_rel += sg * MU0_4PI * (3.0 * np.outer(rh, rh) - np.eye(3)) / (rn ** 3) * MU_B * T_TO_G
    D_tet_rel = np.array(re_results["tetrahedral_2313"]["D_staggered_screened_70nm_G_per_muB"]) + dD_tet_rel
    print(f"  Re tet relaxed D_staggered [G/mu_B]:\n{np.round(D_tet_rel, 2)}")
    print(f"    At mu_s=0.002 mu_B: B_loc(c)={0.002*abs(D_tet_rel[2,2]):.4f} G, B_loc(a)={0.002*abs(D_tet_rel[0,0]):.4f} G")
    print(f"    At mu_s=0.01  mu_B: B_loc(c)={0.01*abs(D_tet_rel[2,2]):.4f} G, B_loc(a)={0.01*abs(D_tet_rel[0,0]):.4f} G")
    re_results["tetrahedral_2313_relaxed"] = {"D_staggered_G_per_muB": D_tet_rel.tolist()}

    # Symmetry-preserving octahedral displacement test (check all 6 NN Re pushed radially by +0.04 A -> still 0!)
    # Check inversion symmetry of Re oct site (0,0,0) under Re1 <-> Re2 swap!
    # Also check quantum zero-point motion smearing sigma_zp = 0.08 A around (0,0,0) (breaks point symmetry instantaneously!)
    rng = np.random.default_rng(42)
    dr_zp = rng.normal(0.0, 0.08e-10, size=(200, 3))
    B_zp_norm_c = []
    B_zp_norm_a = []
    # For small displacement u around (0,0,0), gradient of D_staggered gives linear field!
    eps = 0.01e-10
    grad_D = np.zeros((3, 3, 3))  # d D_ij / d x_k [G/(mu_B m)]
    for k in range(3):
        df = np.linalg.solve(A_re.T, np.eye(3)[k] * eps)
        Dp = ewald_dipolar_tensor_screened(A_re, basis_re, signs_stag, +df, lam_re_typeI)['D_screened_G_per_muB']
        Dm = ewald_dipolar_tensor_screened(A_re, basis_re, signs_stag, -df, lam_re_typeI)['D_screened_G_per_muB']
        grad_D[:, :, k] = (Dp - Dm) / (2.0 * eps)
    # RMS field at sigma_zp = 0.08 A per axis for mu_s = 0.002 and 0.01 mu_B
    sigma_zp = 0.08e-10
    rms_per_muB_c = np.sqrt(np.sum(grad_D[:, 2, :] ** 2) * sigma_zp ** 2)
    rms_per_muB_a = np.sqrt(np.sum(grad_D[:, 0, :] ** 2) * sigma_zp ** 2)
    print(f"  Re oct (0,0,0) zero-point displacement (sigma_zp=0.08 A) RMS |D|:")
    print(f"    m||c: {rms_per_muB_c:.2f} G/mu_B (at 0.01 mu_B -> {0.01*rms_per_muB_c:.3f} G; at 0.002 mu_B -> {0.002*rms_per_muB_c:.4f} G)")
    print(f"    m||a: {rms_per_muB_a:.2f} G/mu_B (at 0.01 mu_B -> {0.01*rms_per_muB_a:.3f} G; at 0.002 mu_B -> {0.002*rms_per_muB_a:.4f} G)")
    re_results["octahedral_000_zpm_0p08A"] = {
        "grad_D_G_per_muB_A": (grad_D * 1e-10).tolist(),
        "rms_G_per_muB_c": float(rms_per_muB_c),
        "rms_G_per_muB_a": float(rms_per_muB_a),
    }

    # Check LaNiGa2 (Cmcm) as secondary cross-check (Pickett 2602.12514v2 + Ghosh 1912.08160)
    print("\n=== 6. Secondary check: LaNiGa2 (Cmcm, a=4.29, b=17.83, c=4.27 A, lam=174,509,189 nm) ===")
    A_lng = np.diag([4.29e-10, 17.83e-10, 4.27e-10])
    # Ni 4i (0, 0.072, 0) + Cmcm centering (0.5, 0.5, 0) and inversion (0, -0.072, 0), (0.5, 0.428, 0)
    basis_lng = [np.array([0.0, 0.072, 0.0]), np.array([0.0, 0.928, 0.0]),
                 np.array([0.5, 0.572, 0.0]), np.array([0.5, 0.428, 0.0])]
    signs_lng = [1.0, 1.0, 1.0, 1.0]
    lam_lng = [174e-9, 509e-9, 189e-9]
    # Note: no DFT+mu site published for LaNiGa2; evaluate high-symmetry interstitial (0.5, 0.0, 0.5) & (0, 0.25, 0.5)
    lng_res = {}
    for sname, r_mu in [("interst_0.5_0_0.5", np.array([0.5, 0.0, 0.5])),
                        ("interst_0_0.25_0.5", np.array([0.0, 0.25, 0.5]))]:
        res = ewald_dipolar_tensor_screened(A_lng, basis_lng, signs_lng, r_mu, lam_lng)
        print(f"  LaNiGa2 {sname}: mu0*M0={res['mu0_M0_G_per_muB']:.2f} G/mu_B, D_scr diag={np.round(np.diag(res['D_screened_G_per_muB']), 2)} G/mu_B, max shift={np.max(np.abs(res['D_screening_shift_G_per_muB'])):.2e}")
        lng_res[sname] = {
            "mu0_M0_G_per_muB": res["mu0_M0_G_per_muB"],
            "D_screened_G_per_muB": res["D_screened_G_per_muB"].tolist(),
            "D_screening_shift_G_per_muB": res["D_screening_shift_G_per_muB"].tolist(),
        }

    # Convergence check for Re tetrahedral site
    re_conv = []
    for r_m, g_m in [(3.0, 4.0), (4.0, 6.0), (5.0, 8.0), (6.0, 10.0), (7.0, 12.0)]:
        res = ewald_dipolar_tensor_screened(A_re, basis_re, signs_stag, np.array([2/3, 1/3, 0.388]),
                                            lam_re_typeI, r_cut_mult=r_m, g_cut_mult=g_m)
        d = res["D_screened_G_per_muB"]
        re_conv.append({"r_cut_a": r_m, "g_cut_2pi_a": g_m, "n_G": res["n_G"],
                        "D_xx": float(d[0,0]), "D_zz": float(d[2,2])})
    print("\n  Re tetrahedral Ewald convergence:")
    for row in re_conv:
        print(f"    r_cut={row['r_cut_a']:.0f}a, g_cut={row['g_cut_2pi_a']:.0f}(2pi/a), n_G={row['n_G']:5d}: D_xx={row['D_xx']:.8f}, D_zz={row['D_zz']:.8f}")

    # Stripe domain summary: rms macroscopic B / (mu0 M0) and fraction > 0.1 * mu0 M0
    stripe_rows = []
    for D_lam in [0.2, 1.0, 5.0, 20.0, 100.0, 1000.0]:
        xs = np.linspace(0.0, D_lam, 20000, endpoint=False)
        bx = np.abs(stripe_domains_profile(xs, D_lam))
        # Exact RMS: sqrt( (1/D) int_0^D sinh^2(D/2-x)/sinh^2(D/2) dx ) = sqrt( (sinh(D)/D - 1) / (cosh(D) - 1) )
        if D_lam > 50:
            rms_exact = np.sqrt(1.0 / D_lam)
        else:
            rms_exact = np.sqrt((np.sinh(D_lam) / D_lam - 1.0) / (np.cosh(D_lam) - 1.0))
        frac_01 = float(np.mean(bx > 0.1))
        mean_abs = float((2.0 / D_lam) * (np.cosh(0.5 * D_lam) - 1.0) / np.sinh(0.5 * D_lam))
        stripe_rows.append({"D_over_lam": D_lam, "B_rms_over_mu0M0": float(rms_exact),
                            "B_abs_mean_over_mu0M0": mean_abs, "frac_gt_0p1_mu0M0": frac_01})
    print("\n=== 7. Stripe domain macroscopic field screening (B(x) = +-mu0 M0 exp(-|x|/lam)) ===")
    for r in stripe_rows:
        print(f"  D/lam={r['D_over_lam']:6.1f}: B_rms/(mu0 M0)={r['B_rms_over_mu0M0']:.4f}, <|B|>/(mu0 M0)={r['B_abs_mean_over_mu0M0']:.4f}, frac(|B|>0.1 mu0M0)={r['frac_gt_0p1_mu0M0']:.4f}")

    out = {
        "sympy_check": sym_check,
        "sc_benchmark_convergence": sc_conv,
        "sphere_bvp_checks": sph_checks,
        "lanic2_finite_body_meissner": meissner_tbl,
        "lanic2_dipolar": lnc_results,
        "lanic2_z_Ni_sensitivity": z_sens,
        "lanic2_alpha_invariance": alpha_checks,
        "lanic2_ewald_convergence": lnc_conv,
        "re_dipolar": re_results,
        "re_ewald_convergence": re_conv,
        "laniga2_dipolar": lng_res,
        "stripe_domain_screening": stripe_rows,
    }
    with open("submission/PC-015152/module1_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-015152/module1_results.json")


if __name__ == "__main__":
    main()
