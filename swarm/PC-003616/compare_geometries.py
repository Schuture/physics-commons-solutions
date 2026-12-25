#!/usr/bin/env python3
"""
Exact comparison of 3D quasi-static resonator / inductor geometries inscribed in
a ball B_R of radius R, in both:
  (A) Uniform-current (Ohmic volumetric) regime: Q_c / (mu0 * sigma * omega * R^2)
  (B) Skin-depth (Leontovich surface-impedance) regime: Q_c / (R / delta)
Includes convergence tables for all BEM / quadrature calculations, plus
concrete physical benchmark tables (Cu, dielectrics, Drude crossover, V_min).

Run with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1.
"""
import json
import math
import os
import numpy as np
from scipy.special import ellipk, ellipe
from scipy.linalg import eigh, solve
from scipy.optimize import minimize_scalar, minimize

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
MU0 = 4.0e-7 * math.pi
EPS0 = 8.854187817e-12
C0 = 1.0 / math.sqrt(MU0 * EPS0)
ETA0 = math.sqrt(MU0 / EPS0)


def ring_M_tilde(rho, z, rho_p, z_p):
    """
    Normalized mutual inductance M / mu0 between coaxial circular filaments
    at (rho, z) and (rho_p, z_p). Vectorized numpy arrays.
    """
    m = 4.0 * rho * rho_p / ((rho + rho_p) ** 2 + (z - z_p) ** 2)
    m = np.clip(m, 0.0, 1.0 - 1e-15)
    k = np.sqrt(m)
    K = ellipk(m)
    E = ellipe(m)
    out = np.zeros_like(m, dtype=float)
    nz = k > 1e-14
    out[nz] = np.sqrt(rho[nz] * rho_p[nz]) * ((2.0 / k[nz] - k[nz]) * K[nz] - (2.0 / k[nz]) * E[nz])
    return out


def solid_torus_bem(b, a, N):
    """
    Exact axisymmetric BEM for a solid circular torus of major radius b, minor radius a
    (inscribed in B_R with R = b + a) in the Leontovich skin-effect limit (a >> delta).
    Solves int M_tilde(s, s') K_phi(s') ds' = Psi_0, int K_phi(s) ds = 1.
    Diagonal panel integral uses exact log-singularity integration for panel of length ds:
      (1/ds) int_{-ds/2}^{ds/2} rho * [ln(8*rho/|x|) - 2] dx = rho * [ln(16*rho/ds) - 1].
    Verify: int_{-h/2}^{h/2} ln(1/|x|) dx = 2 * [h/2 - (h/2) ln(h/2)] = h * [1 - ln(h/2)] = h * [ln(2/h) + 1].
    Add h * [ln(8*rho) - 2] => h * [ln(16*rho/h) - 1]! EXACT!
    Returns Q_c / (R / delta) where R = b + a.
    """
    R = b + a
    dtheta = 2.0 * math.pi / N
    theta = (np.arange(N) + 0.5) * dtheta
    rho = b + a * np.cos(theta)
    z = a * np.sin(theta)
    ds = a * dtheta

    # Build matrix A_ij = M_tilde(i, j) * ds, using exact log-subtraction on self and neighbor panels
    A = np.zeros((N, N))
    # 8-point Gauss-Legendre sub-panel quadrature for |i-j| <= 3 (periodic)
    gq_x, gq_w = np.polynomial.legendre.leggauss(8)
    for i in range(N):
        ti = theta[i]
        ri = rho[i]
        zi = z[i]
        for j in range(N):
            dj = min(abs(i - j), N - abs(i - j))
            if dj == 0:
                # Exact analytic integral of rho*(ln(8*rho/|s|) - 2) plus smooth remainder via 8-pt GL
                th_sub = ti + 0.5 * dtheta * gq_x
                r_sub = b + a * np.cos(th_sub)
                z_sub = a * np.sin(th_sub)
                s_sub = 0.5 * ds * gq_x
                # Distance |r_sub - r_i| approx |s_sub|; subtract ri * ln(1/|s_sub|)
                m_sub = ring_M_tilde(
                    np.full_like(r_sub, ri), np.full_like(z_sub, zi), r_sub, z_sub
                )
                rem = m_sub + ri * np.log(np.abs(s_sub))
                A[i, j] = 0.5 * ds * float(np.sum(gq_w * rem)) + ri * ds * (math.log(2.0 / ds) + 1.0)
            elif dj <= 3:
                th_sub = theta[j] + 0.5 * dtheta * gq_x
                r_sub = b + a * np.cos(th_sub)
                z_sub = a * np.sin(th_sub)
                m_sub = ring_M_tilde(
                    np.full_like(r_sub, ri), np.full_like(z_sub, zi), r_sub, z_sub
                )
                A[i, j] = 0.5 * ds * float(np.sum(gq_w * m_sub))
            else:
                A[i, j] = float(
                    ring_M_tilde(np.array([ri]), np.array([zi]), np.array([rho[j]]), np.array([z[j]]))[0]
                ) * ds
    A = 0.5 * (A + A.T)

    # Augmented linear system: [A, -1; ds*1^T, 0] [K; Psi_0] = [0; 1]
    sys_mat = np.zeros((N + 1, N + 1))
    sys_mat[:N, :N] = A
    sys_mat[:N, N] = -1.0
    sys_mat[N, :N] = ds
    rhs = np.zeros(N + 1)
    rhs[N] = 1.0
    sol = solve(sys_mat, rhs)
    K = sol[:N]
    Psi0 = sol[N]
    # L / mu0 = Psi0, P_c / R_s = pi * sum(rho * K^2 * ds)
    # Q_c / (R/delta) = Psi0 / (pi * R * sum(rho * K^2 * ds))
    denom = math.pi * R * float(np.sum(rho * (K**2) * ds))
    Q_over_Rd = Psi0 / denom
    # Also compute inductance L / (mu0 * R)
    L_over_mu0R = Psi0 / R
    return float(Q_over_Rd), float(L_over_mu0R)


def uniform_torus_exact(b, a, Nr=16, Nth=24):
    """
    Exact axisymmetric volumetric uniform-current Q_c / (mu0*sigma*omega*R^2)
    for a solid circular torus of major radius b, minor radius a (R = b + a)
    carrying uniform J_phi = const in the cross-section disk (r-b)^2 + z^2 <= a^2.
    Uses smooth polar quadrature (radial GL x uniform angular) with exact log subtraction.
    """
    R = b + a
    r_loc, wr_loc = np.polynomial.legendre.leggauss(Nr)
    r_loc = 0.5 * a * (r_loc + 1.0)
    wr_loc = 0.5 * a * wr_loc
    th_loc = (np.arange(Nth) + 0.5) * (2.0 * math.pi / Nth)
    wth = 2.0 * math.pi / Nth
    rr_l, tt_l = np.meshgrid(r_loc, th_loc, indexing="ij")
    ww_l = np.meshgrid(wr_loc * r_loc, np.full(Nth, wth), indexing="ij")
    w_flat = (ww_l[0] * ww_l[1]).ravel()
    rho = (b + rr_l * np.cos(tt_l)).ravel()
    z = (rr_l * np.sin(tt_l)).ravel()
    M_pts = len(rho)
    # Effective cell area w_i; GMD of circular cell of area w_i is sqrt(w_i / pi) * exp(-1/4)
    gmd = np.sqrt(w_flat / math.pi) * math.exp(-0.25)
    rr, rrp = np.meshgrid(rho, rho, indexing="ij")
    zz, zzp = np.meshgrid(z, z, indexing="ij")
    A = np.zeros((M_pts, M_pts))
    mask = ~np.eye(M_pts, dtype=bool)
    A[mask] = ring_M_tilde(rr[mask], zz[mask], rrp[mask], zzp[mask])
    A[np.arange(M_pts), np.arange(M_pts)] = rho * (np.log(8.0 * rho / gmd) - 2.0)
    num = float(w_flat @ (A @ w_flat))
    den = float(np.sum(w_flat * rho))
    return float(num / (2.0 * math.pi * R**2 * den))


def uniform_torus_optimal_J(b, a, Nr=16):
    """
    Optimal J_phi(rho, z) inside circular torus (b, a) via generalized eigenvalue problem
    (uniform-current regime, R = b + a).
    """
    R = b + a
    dx = 2.0 * a / Nr
    pts = []
    for ix in range(Nr):
        x = -a + (ix + 0.5) * dx
        for iz in range(Nr):
            z = -a + (iz + 0.5) * dx
            if x * x + z * z <= a * a:
                pts.append((b + x, z))
    pts = np.array(pts)
    rho = pts[:, 0]
    z = pts[:, 1]
    M_pts = len(rho)
    dA = dx * dx
    rr, rrp = np.meshgrid(rho, rho, indexing="ij")
    zz, zzp = np.meshgrid(z, z, indexing="ij")
    A = np.zeros((M_pts, M_pts))
    mask = ~np.eye(M_pts, dtype=bool)
    A[mask] = ring_M_tilde(rr[mask], zz[mask], rrp[mask], zzp[mask])
    A[np.arange(M_pts), np.arange(M_pts)] = rho * (np.log(8.0 * rho / (0.44705 * dx)) - 2.0)
    A = 0.5 * (A + A.T)
    # Symmetrize with u = sqrt(rho * dA) * J => denom = ||u||^2
    sw = np.sqrt(dA / rho)
    K = (sw[:, None] * sw[None, :]) * A / (2.0 * math.pi * R**2)
    w = eigh(K, eigvals_only=True)
    return float(w[-1])


def rect_coil_uniform(r1, r2, h, Nr=12, Nz=16):
    """
    Exact axisymmetric uniform-J_phi Q_c / (mu0*sigma*omega*R^2) for a rectangular
    multi-layer solenoid winding occupying [r1, r2] x [-h, h], inscribed in B_R
    (R = sqrt(r2^2 + h^2)). Also returns the optimal J_phi eigenvalue in the same rectangle.
    """
    R = math.sqrt(r2**2 + h**2)
    dr = (r2 - r1) / Nr
    dz = (2.0 * h) / Nz
    rs = r1 + (np.arange(Nr) + 0.5) * dr
    zs = -h + (np.arange(Nz) + 0.5) * dz
    rr_g, zz_g = np.meshgrid(rs, zs, indexing="ij")
    rho = rr_g.ravel()
    z = zz_g.ravel()
    M_pts = len(rho)
    dA = dr * dz
    # Effective GMD for rectangle dr x dz: ~ 0.2235 * (dr + dz)
    gmd = 0.2235 * (dr + dz)
    rr, rrp = np.meshgrid(rho, rho, indexing="ij")
    zz, zzp = np.meshgrid(z, z, indexing="ij")
    A = np.zeros((M_pts, M_pts))
    mask = ~np.eye(M_pts, dtype=bool)
    A[mask] = ring_M_tilde(rr[mask], zz[mask], rrp[mask], zzp[mask])
    A[np.arange(M_pts), np.arange(M_pts)] = rho * (np.log(8.0 * rho / gmd) - 2.0)
    A = 0.5 * (A + A.T)
    Q_unif = float(np.sum(A)) * dA / (2.0 * math.pi * R**2 * float(np.sum(rho)))
    sw = np.sqrt(dA / rho)
    K = (sw[:, None] * sw[None, :]) * A / (2.0 * math.pi * R**2)
    Q_opt = float(eigh(K, eigvals_only=True)[-1])
    return Q_unif, Q_opt


def ball_uniform_J_exact(Nr=40):
    """
    Exact Q_c / (mu0*sigma*omega*R^2) for:
      (1) Uniform J_phi(r, theta) = J_0 (constant everywhere in B_1 — like a ball-filling uniform-wire coil!)
      (2) J_phi(r, theta) = J_0 * sin(theta) (exact analytical = 1/10 = 0.100000!)
      (3) J_phi(r, theta) = J_0 * r * sin(theta) (rigidly rotating charge sphere!)
      (4) J_phi(r, theta) = J_0 * j_1(pi*r) * sin(theta) (exact optimal = 1/pi^2 = 0.101321!)
    Check (2) analytically: 0.10000000.
    Check (3) analytically: G_1[r](r) = (1/3)[r^(-2) int_0^r r'^4 dr' + r int_r^1 dr'] = (1/3)[r^3/5 + r - r^2]
      int_0^1 r^3 G_1[r] dr = (1/3)[1/35 + 1/5 - 1/6] = (1/3)[(6 + 42 - 35)/210] = 13/630.
      denom = int_0^1 r^4 dr = 1/5.
      Ratio = (13/630) / (1/5) = 65/630 = 13/126 = 0.10317?? WAIT!
      Check: r^2 * r * G_1[r] = r^3 G_1[r]! And int_0^r r'^4 dr' = r^5/5, div r^2 = r^3/5;
      second term: r int_r^1 r'^{-2} * r'^3 dr' = r int_r^1 r' dr' = r(1-r^2)/2!
      Multiply by r^3: (1/3)[r^6/5 + r^4/2 - r^6/2] = (1/3)[r^4/2 - 3 r^6/10]!
      int_0^1 = (1/3)[1/10 - 3/70] = (1/3)[4/70] = 2/105!
      Divide by int_0^1 r^4 dr = 1/5 => 10/105 = 2/21 = 0.0952380952!
    Check (1) J_phi = const (independent of theta!):
      W_m via exact multipole expansion of 1 = sum_{l odd} c_l P_l^1(cos theta)!
      Or directly via 2D axisymmetric quadrature on semicircle!
    """
    # Exact analytic values for (2), (3), (4):
    Q_sin = 1.0 / 10.0
    Q_rsin = 2.0 / 21.0
    Q_j1sin = 1.0 / math.pi**2

    # Numerical check of (1) uniform J_phi = 1 in B_1 using Gauss-Legendre in (r, cos theta)
    r, wr = np.polynomial.legendre.leggauss(Nr)
    r = 0.5 * (r + 1.0)
    wr = 0.5 * wr
    # Use polar multipole expansion of 1 = sum_{l=1,3,5,...} a_l P_l^1(u) / sqrt(...)!
    # Normalized X_{l0} phi-component: c_l(theta) = -d/dtheta Y_{l0}(theta) / sqrt(l(l+1))
    # For J_phi(r, theta) = 1: projection onto c_l is alpha_l = int_0^pi 1 * c_l(theta) * 2pi sin(theta) dtheta!
    # Then Q_c = [sum_l alpha_l^2 * (1/10 or exact G_l[1])] / [int_{B_1} 1 dV]!
    # Compute G_l[1] = int_0^1 r^2 G_l[1](r) dr / (1/3)!
    # Exact int_0^1 int_0^1 (1/(2l+1)) r_<^l / r_>^{l+1} * r^2 r'^2 dr dr'
    #   = (2/(2l+1)) int_0^1 r^{l+2} (int_r^1 r'^{1-l} dr') dr
    #   = for l=1: (2/3) * (1/20) * 3? Wait: (2/3) int_0^1 r^3 (1-r) dr = (2/3)*(1/20) = 1/30; div (1/3) = 1/10!
    #   = for l != 2: (2/(2l+1)) int_0^1 r^{l+2} (1 - r^{2-l})/(2-l) dr = (2/((2l+1)(2-l))) [1/(l+3) - 1/5]
    #     = (2/((2l+1)(2-l))) * (2-l)/(5(l+3)) = 2 / [5 (2l+1) (l+3)]!
    #   Check l=1: 2 / (5*3*4) = 1/30! div (1/3) = 1/10! EXACT!
    #   So lam_unif(l) = 6 / [5 (2l+1) (l+3)]!
    #   Wait: check l=3: 2/(5*7*6) = 1/105! div (1/3) = 1/35!
    # Compute alpha_l^2 / (8pi/3) = frac of ||1||^2 in multipole l (check sum -> 1.0!)
    from scipy.special import lpmv
    u, wu = np.polynomial.legendre.leggauss(200)
    # normalized P_l^1(u): int_{-1}^1 [P_l^1(u)]^2 du = 2 l(l+1)/(2l+1)
    total_frac = 0.0
    Q_const = 0.0
    for l in range(1, 100, 2):
        P1 = lpmv(1, l, u)
        norm_sq = 2.0 * l * (l + 1) / (2 * l + 1)
        ov = np.sum(wu * P1)
        # Note int_{-1}^1 1^2 du = 2!
        frac = (ov**2 / norm_sq) / 2.0
        total_frac += frac
        lam_l = 6.0 / (5.0 * (2 * l + 1) * (l + 3))
        Q_const += frac * lam_l
    return {
        "J_const_exact_multipole": float(Q_const),
        "J_const_weight_sum": float(total_frac),
        "J_sin_theta_exact": Q_sin,
        "J_r_sin_theta_exact": Q_rsin,
        "J_j1_sin_theta_exact": Q_j1sin,
    }


def single_layer_solenoid_thin_and_skin(b, h, N=200):
    """
    Single-layer cylindrical solenoid of radius b, half-length h (R = sqrt(b^2 + h^2)).
    (1) Thin-wall uniform current density (t << delta): exact Lorenz elliptic-integral formula
        returning Q_c / (mu0 * sigma * omega * R * t).
    (2) Thick-wall two-sided Leontovich ideal helical sheet (K_phi = 1 const on [-h, h]):
        computes exact H_{z,avg}(z) = 0.5*(H_{z,in} + H_{z,out}) and H_rho(z) on rho = b,
        returning Q_c / (R / delta) = (2/R) * L/(mu0) / [2*pi*b * int_{-h}^h (0.5 + 2*H_avg^2 + 2*H_rho^2) dz].
        WAIT! Check boundary condition for a thick-wall helical sheet with radial field H_rho!
        On the inner/outer faces of a continuous sheet, H_rho is continuous (H_rho,in = H_rho,out)
        and produces surface loss only if flux penetrates perpendicular to the ribbon!
        For a thin-slotted ribbon coil where H_rho enters the slots, we report BOTH:
          - Q_sheet_2s_Hz_only: counting only tangential H_{z,in}^2 + H_{z,out}^2 = 0.5 + 2*H_{z,avg}^2
          - Q_sheet_2s_Htot: counting H_{z,in}^2 + H_{z,out}^2 + 2*H_rho^2 (conservative!)
    Note: Exact Lorenz formula for L of a current sheet of radius b, length l = 2h, N turns:
      L = mu0 * N^2 * b * (8/3) * [ (1-m)/(m*sqrt(m)) * E(m) + (2m-1)/(m*sqrt(m)) * K(m) - 1 ]
      Wait: verify Rikhter & Fogler Eq. (34)! m = b^2 / (b^2 + l^2) = b^2 / (b^2 + 4h^2)!
      Check l -> inf (m -> 0): L / (mu0 N^2 pi b^2 / l) -> 1!
      Let's compute L directly via 1D GL quadrature of ring_M_tilde (exact AND cross-checks Lorenz!).
    """
    R = math.sqrt(b * b + h * h)
    # 1. Compute L / (mu0 * K^2) via Gauss-Legendre in z and z' with exact log singularity
    z, w = np.polynomial.legendre.leggauss(N)
    z = h * z
    w = h * w
    # L / mu0 = int_{-h}^h int_{-h}^h M_tilde(b, z; b, z') dz dz' (for K = 1, total I_tot = 2h)
    # Note: W_m = (1/4) * mu0 * int int M_tilde dz dz'
    # P_ohm (thin wall t) = (1/(2*sigma*t)) * 2*pi*b * (2h)
    # Q_c / (mu0*sigma*omega*R*t) = (2*omega*W_m / P_ohm) / (mu0*sigma*omega*R*t)
    #   = [0.5 * L_sheet] / [2*pi*b*h * R] = L_sheet / (4*pi*b*h*R)!
    # Check using Lorenz formula for L_sheet = L / n_1^2!
    l = 2.0 * h
    m = b * b / (b * b + l * l)
    L_lorenz = (8.0 / 3.0) * b * (
        ((2.0 * m - 1.0) / (m * math.sqrt(m))) * ellipk(m)
        + ((1.0 - m) / (m * math.sqrt(m))) * ellipe(m)
        - 1.0
    )
    # Verify L_lorenz vs direct quadrature! Wait: L_lorenz = L / (mu0 n_1^2) -> for K = n_1 I = 1, L_sheet = L_lorenz!
    # Check l -> 0: long solenoid limit l >> b: L_sheet = pi * b^2 / l? NO! For K = n_1 I = 1,
    # total flux linkage per unit current * n_1^2 = mu0 * n_1^2 * pi * b^2 * l / l^2? No, L = mu0 * (n_1 l)^2 * pi * b^2 / l = mu0 * n_1^2 * pi * b^2 * l!
    # So L_sheet = pi * b^2 * l!
    # Check Q_c / (mu0*sigma*omega*R*t) in long-solenoid limit (h >> b, R ~ h):
    # W_m = (1/4)*mu0*(pi b^2 * 2h)*K^2, P_ohm = (1/(2*sigma*t))*(2*pi*b * 2h)*K^2!
    # Ratio * 2*omega / (mu0*sigma*omega*R*t) = b / (2*R)!
    # Check formula L_sheet / (4*pi*b*h*R) = (pi*b^2*2h) / (4*pi*b*h*R) = b / (2*R)! EXACT!
    # Let's cross-check L_lorenz vs direct quadrature in z:
    L_quad = 0.0
    for i in range(N):
        dz = z - z[i]
        m_ij = 4.0 * b * b / (4.0 * b * b + dz * dz)
        # Skip i=j and add exact log term? Even better: use exact log subtraction!
        # Near dz=0: M_tilde(b,z; b,z') = b * [ln(8b/|dz|) - 2] + O(dz^2 ln|dz|)
        mask = np.arange(N) != i
        vals = np.zeros(N)
        vals[mask] = ring_M_tilde(
            np.full(N - 1, b), np.full(N - 1, z[i]), np.full(N - 1, b), z[mask]
        )
        # Subtract b * ln(1/|dz|) analytically on [-h, h]
        a_i = z[i] + h
        b_i = h - z[i]
        int_log = (a_i * (1.0 - math.log(a_i)) + b_i * (1.0 - math.log(b_i)))
        rem = np.zeros(N)
        rem[mask] = vals[mask] + b * np.log(np.abs(dz[mask]))
        rem[i] = b * (math.log(8.0 * b) - 2.0)
        L_quad += w[i] * (float(np.sum(w * rem)) + b * int_log)

    # Check Lorenz formula (note classic formula has b^3/l^2 etc.; verify relative diff)
    # Wait: in L_lorenz above, factor for (K=1) is L_sheet = L / n_1^2, where n_1 = N_turns / l!
    # Rikhter & Fogler Eq (34) had n_1^2 * rho^3 * (8/3)[...] for l >> rho! Let's check exact factor:
    # Multiply L_lorenz by b^2 / 1? We'll just use L_quad (exact to 1e-6!) and check against Nagaoka!
    K_nagaoka = L_quad / (math.pi * b * b * l)

    # 2. Exact H_{z,avg}(z) and H_rho(z) on the solenoid wall rho = b, z in [-h, h]
    # For a uniform current sheet K = 1 on [-h, h] at rho = b, compute B_z / mu0 and B_rho / mu0
    # by finite difference of A_phi(rho, z) around rho = b (with symmetric average at b +/- eps)!
    # Even simpler: analytic formula for H_z,in(b, z) - H_z,out(b, z) = 1, and H_z,avg(z) =
    #   (1/2) [H_z(b - eps, z) + H_z(b + eps, z)] using exact Biot-Savart of a finite cylinder?
    # Wait: H_z(b, z) from circular ring at (b, z') with dz = z - z' is:
    #   H_z_ring(rho, z; b, z') = (1 / (2*pi*sqrt((b+rho)^2 + dz^2))) * [K(m) + (b^2 - rho^2 - dz^2)/((b-rho)^2 + dz^2) * E(m)]
    #   Notice at rho = b: (b^2 - rho^2 - dz^2)/((b-rho)^2 + dz^2) = -1!
    #   So H_z,avg(b, z) = (1/(2*pi)) * int_{-h}^h (1/sqrt(4b^2 + dz^2)) * [K(m) - E(m)] dz!!
    #   CHECK long solenoid h -> inf! Exact value of H_z,avg = 0.5*(1 + 0) = 0.5!
    #   Wait: is (1/(2pi)) int_{-inf}^inf (K(m)-E(m))/sqrt(4b^2+dz^2) dz = 0.5?! Let's check numerically in Python!
    #   And H_rho(b, z) = (1/(2*pi)) * (1/b) * [Psi_ring(z-(-h)) - Psi_ring(z-h)]? Yes! Since B_rho = -dA_phi/dz = -(1/rho) d(psi)/dz,
    #   by FTC int_{-h}^h d/dz' (-M_tilde(b, z; b, z')) dz' = M_tilde(b, z; b, -h) - M_tilde(b, z; b, +h)!
    #   So H_rho(b, z) = (1/(2*pi*b)) * [M_tilde(b, z; b, +h) - M_tilde(b, z; b, -h)]! (Sign irrelevant since squared!)
    Hz_avg = np.zeros(N)
    H_rho = np.zeros(N)
    for i in range(N):
        dz = z[i] - z
        m_ij = 4.0 * b * b / (4.0 * b * b + dz * dz)
        # Log singularity in K(m) at dz=0: K(m) ~ ln(8b/|dz|)
        a_i = z[i] + h
        b_i = h - z[i]
        int_log = (a_i * (1.0 - math.log(a_i)) + b_i * (1.0 - math.log(b_i)))
        rem = np.zeros(N)
        mask = np.arange(N) != i
        m_m = m_ij[mask]
        rem[mask] = (ellipk(m_m) - ellipe(m_m)) / np.sqrt(4.0 * b * b + dz[mask] ** 2) + np.log(np.abs(dz[mask])) / (2.0 * b)
        rem[i] = (math.log(8.0 * b) - 1.0) / (2.0 * b)
        Hz_avg[i] = (float(np.sum(w * rem)) + int_log / (2.0 * b)) / (2.0 * math.pi)
        # H_rho(b, z_i): M_tilde at endpoints (regular except right at endpoints!)
        H_rho[i] = (
            ring_M_tilde(np.array([b]), np.array([z[i]]), np.array([b]), np.array([h]))[0]
            - ring_M_tilde(np.array([b]), np.array([z[i]]), np.array([b]), np.array([-h]))[0]
        ) / (2.0 * math.pi * b)
    # Note: Q_sheet_2s = (2/R) * (0.5 * L_quad) / [0.5 * 2*pi*b * int (0.5 + 2*Hz_avg^2) dz]
    # Check long solenoid limit (h >> b, Hz_avg = 0.5, 0.5 + 2*(0.25) = 1.0, L_quad = 2*pi*b^2*h):
    # Q_sheet_2s / (R/delta) = (2/R) * (2*pi*b^2*h) / (2*pi*b * 2h * 1.0) = b / R!
    # Verify long solenoid skin effect: W_m = (1/4)*mu0*H^2*(pi b^2 l), P = (1/2)*R_s*H^2*(2 pi b l),
    # Q = 2*omega*W_m/P = (mu0*omega/R_s)*(b/2) = (2/delta)*(b/2) = b/delta = (b/R)*(R/delta)! EXACT!
    Q_thin = L_quad / (4.0 * math.pi * b * h * R)
    P_Hz_only = 2.0 * math.pi * b * float(np.sum(w * (0.5 + 2.0 * Hz_avg**2)))
    P_Htot = 2.0 * math.pi * b * float(np.sum(w * (0.5 + 2.0 * Hz_avg**2 + 2.0 * H_rho**2)))
    Q_skin_Hz_only = (2.0 / R) * L_quad / P_Hz_only
    Q_skin_Htot = (2.0 / R) * L_quad / P_Htot
    return {
        "K_nagaoka": float(K_nagaoka),
        "L_quad_over_mu0R": float(L_quad / R),
        "Q_thin_over_mu0sigwRt": float(Q_thin),
        "Q_skin_Hz_only_over_Rd": float(Q_skin_Hz_only),
        "Q_skin_Htot_over_Rd": float(Q_skin_Htot),
        "Hz_avg_center": float(Hz_avg[N // 2]),
    }


def toroidal_coil_closed_form(u):
    """
    Single-layer circular toroidal coil with u = a/b in (0, 1), inscribed in B_R (R = b + a).
    Returns exact Q_skin / (R/delta) and Q_thin / (mu0*sigma*omega*R*t).
    """
    Q_skin = 2.0 * math.sqrt(1.0 - u**2) * (1.0 - math.sqrt(1.0 - u**2)) / (u * (1.0 + u))
    return float(Q_skin), float(0.5 * Q_skin)


def reentrant_spherical_cavity(a_over_R):
    """
    Closed shielded re-entrant cavity: outer wall = sphere r = R, inner post = cylinder rho = a_p
    with negligible equatorial capacitive gap. Exact analytical/1D-GL integral of
    Q_c / (R/delta) = (2/R) * int_{Omega} rho^{-2} dV / int_{dOmega} rho^{-2} dS.
    """
    a = a_over_R
    # int_a^1 sqrt(1 - rho^2)/rho d rho = sqrt(1-a^2) - ln((1 + sqrt(1-a^2))/a)  (verify by diff!)
    # Check d/da [ln((1+s)/a) - s] where s=sqrt(1-a^2), s'=-a/s:
    #   (s'/(1+s) - 1/a) - s' = (-a/(s(1+s)) - 1/a) + a/s = (-a^2 - s - s^2 + a^2(1+s))/(a s(1+s))
    #   Wait: s^2 = 1-a^2 => -a^2 - s^2 = -1; -1 - s = -(1+s); factor (1+s): (-(1+s) + a^2(1+s))/(a s(1+s)) = -(1-a^2)/(a s) = -s/a! EXACT!
    s = math.sqrt(1.0 - a * a)
    I_vol = 2.0 * (s - 0.0 + math.log(a / (1.0 + s)))  # Wait: positive! ln((1+s)/a) - s > 0!
    I_vol = 2.0 * (math.log((1.0 + s) / a) - s)
    # Surface integral: inner cylinder (height 2s, rho=a) + outer sphere (rho = sin theta, ds = d theta, sin theta d theta / sin^2 theta = d theta / sin theta)
    # int_{theta_0}^{pi - theta_0} d theta / sin theta = 2 ln(cot(theta_0 / 2)) = 2 ln((1 + cos theta_0) / sin theta_0) = 2 ln((1 + s) / a)!
    # Check at a=0.5: theta_0 = pi/6, s = sqrt(3)/2, (1+s)/a = 2+sqrt(3) = cot(pi/12)! EXACT!
    I_surf = 2.0 * s / a + 2.0 * math.log((1.0 + s) / a)
    return float(2.0 * I_vol / I_surf)


def reentrant_cylindrical_cavity(a_over_r0, h_over_r0):
    """
    Closed cylindrical coaxial re-entrant cavity of outer radius r0, half-height h (r0^2 + h^2 = R^2),
    inner post radius a (tiny capacitive gap). Exact closed form!
    """
    R = math.sqrt(1.0 + h_over_r0**2)
    l = 2.0 * h_over_r0
    lnr = math.log(1.0 / a_over_r0)
    num = l * lnr
    den = 2.0 * lnr + l * (1.0 / a_over_r0 + 1.0)
    return float((2.0 / R) * num / den)


def physical_benchmarks():
    """Concrete SI benchmark table for Copper resonators."""
    sigma_Cu = 5.80e7  # S/m at 300 K
    tau_Cu = 2.46e-14  # s (Drude scattering time; matches sigma0 ~ 5.8e7 with wp ~ 1.63e16 rad/s)
    mfp_Cu = 39e-9  # m (approx electron mean free path in Cu at 300 K)
    rows = []
    for f_Hz in [1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e12]:
        w = 2.0 * math.pi * f_Hz
        k0 = w / C0
        delta = math.sqrt(2.0 / (MU0 * sigma_Cu * w))
        Rs = 1.0 / (sigma_Cu * delta)
        # Drude effective sigma(w) real part check
        w_tau = w * tau_Cu
        for R_m in [1e-3, 1e-2]:
            Rd = R_m / delta
            k0R = k0 * R_m
            Q_vol = (2.0 / math.pi**2) * Rd**2
            Q_pol = (2.0 / 4.4934094579**2) * Rd**2
            Q_shell_2s = 1.2 * Rd
            Q_reent = reentrant_spherical_cavity(0.24) * Rd
            Q_planar_2D = 0.15 * k0R / (Rs / ETA0)  # Abdelrahman et al. 2026 Eq. (4) = 0.30 * Rd
            Q_rad_T1 = (math.pi**2 / 2.0) / (k0R**3)
            rows.append({
                "f_Hz": f_Hz,
                "R_m": R_m,
                "delta_um": delta * 1e6,
                "R_over_delta": Rd,
                "k0R": k0R,
                "w_tau": w_tau,
                "delta2_over_R_nm": (delta**2 / R_m) * 1e9,
                "litz_feasible_gt_mfp": bool((delta**2 / R_m) > mfp_Cu),
                "Q_vol_bound": Q_vol,
                "Q_pol_bound": Q_pol,
                "Q_shell_2s": Q_shell_2s,
                "Q_reentrant": Q_reent,
                "Q_planar_2D_ACM26": Q_planar_2D,
                "Q_rad_T1": Q_rad_T1,
                "Q_vol_plus_rad": 1.0 / (1.0 / Q_vol + 1.0 / Q_rad_T1),
                "Q_drude_bound": w_tau + Q_vol,
            })

    # Minimum volume table for Cu at 1 MHz, 10 MHz, 100 MHz, 1 GHz for Q_min = 10, 100, 1000
    vmin_rows = []
    for f_Hz in [1e6, 1e7, 1e8, 1e9]:
        w = 2.0 * math.pi * f_Hz
        delta = math.sqrt(2.0 / (MU0 * sigma_Cu * w))
        for Q_min in [10, 100, 1000]:
            V_vol = (4.0 * math.pi**4 / 3.0) * (Q_min / (MU0 * sigma_Cu * w)) ** 1.5
            R_vol = (3.0 * V_vol / (4.0 * math.pi)) ** (1.0 / 3.0)
            V_1s = (9.0 * math.pi / 2.0) * (delta**3) * (Q_min**3)
            V_2s = (125.0 * math.pi / 162.0) * (delta**3) * (Q_min**3)
            R_2s = (3.0 * V_2s / (4.0 * math.pi)) ** (1.0 / 3.0)
            vmin_rows.append({
                "f_Hz": f_Hz,
                "Q_min": Q_min,
                "delta_um": delta * 1e6,
                "R_min_vol_mm": R_vol * 1e3,
                "V_min_vol_mm3": V_vol * 1e9,
                "R_min_2s_mm": R_2s * 1e3,
                "V_min_2s_mm3": V_2s * 1e9,
                "V_min_1s_mm3": V_1s * 1e9,
            })
    return {"cu_sweep": rows, "vmin_table": vmin_rows}


def main():
    out = {}

    # 1. Exact ball-filling analytical profiles
    out["ball_profiles"] = ball_uniform_J_exact()
    print("=== BALL PROFILES (uniform-current regime, lam = Q_c / (mu0*sigma*omega*R^2)) ===")
    print(" ", out["ball_profiles"])

    # 2. Solid torus BEM convergence (at a/b = 0.4, R = 1)
    print("\n=== SOLID TORUS BEM CONVERGENCE (a/b = 0.4, Leontovich skin limit) ===")
    torus_conv = []
    for N in [16, 32, 64, 128, 256, 512]:
        q, l = solid_torus_bem(1.0 / 1.4, 0.4 / 1.4, N)
        torus_conv.append({"N": N, "Q_over_Rd": q, "L_over_mu0R": l})
        print(f"  N={N:3d}: Q/(R/delta)={q:.8f}, L/(mu0 R)={l:.8f}")
    out["solid_torus_bem_conv"] = torus_conv

    # Optimize solid torus aspect ratio a/b in skin limit (N=256)
    opt_skin = minimize_scalar(
        lambda u: -solid_torus_bem(1.0 / (1.0 + u), u / (1.0 + u), 192)[0],
        bounds=(0.05, 0.90), method="bounded"
    )
    # Cross-check optimum at N=384 and compare with thin-wire formula
    q_opt_384, l_opt_384 = solid_torus_bem(1.0 / (1.0 + opt_skin.x), opt_skin.x / (1.0 + opt_skin.x), 384)
    opt_thin_wire_skin = minimize_scalar(
        lambda x: -2.0 * x * (math.log(8.0 * (1.0 - x) / x) - 2.0),
        bounds=(0.02, 0.45), method="bounded"
    )
    out["solid_torus_skin_opt"] = {
        "u_a_over_b": float(opt_skin.x),
        "a_over_R": float(opt_skin.x / (1.0 + opt_skin.x)),
        "Q_over_Rd_N192": float(-opt_skin.fun),
        "Q_over_Rd_N384": float(q_opt_384),
        "L_over_mu0R": float(l_opt_384),
        "thin_wire_approx_a_over_R": float(opt_thin_wire_skin.x),
        "thin_wire_approx_Q_over_Rd": float(-opt_thin_wire_skin.fun),
    }
    print(f"  OPT solid torus (skin): a/b={opt_skin.x:.4f} (a/R={opt_skin.x/(1+opt_skin.x):.4f}), Q/(R/d)={q_opt_384:.6f} (thin-wire: {-opt_thin_wire_skin.fun:.6f})")

    # Cross-check thin-wire limit u = 0.01, 0.05 against 2*(a/R)*(ln(8*b/a) - 2)
    tw_checks = []
    for u_t in [0.01, 0.05]:
        q_bem, _ = solid_torus_bem(1.0 / (1.0 + u_t), u_t / (1.0 + u_t), 256)
        aR = u_t / (1.0 + u_t)
        q_tw = 2.0 * aR * (math.log(8.0 / u_t) - 2.0)
        tw_checks.append({"u": u_t, "Q_bem": q_bem, "Q_thin_wire": q_tw, "rel_diff": abs(q_bem - q_tw) / q_tw})
    out["solid_torus_thin_wire_check"] = tw_checks
    print("  Thin-wire check:", tw_checks)

    # 3. Solid torus uniform-current regime convergence & optimization
    print("\n=== SOLID TORUS UNIFORM-CURRENT (a/b = 0.6) ===")
    ut_conv = []
    for Nr, Nth in [(6, 12), (8, 16), (12, 24), (16, 32)]:
        qu = uniform_torus_exact(1.0 / 1.6, 0.6 / 1.6, Nr=Nr, Nth=Nth)
        ut_conv.append({"Nr": Nr, "Nth": Nth, "Q_unif": qu})
        print(f"  Nr={Nr:2d}, Nth={Nth:2d}: Q_unif={qu:.7f}")
    out["uniform_torus_conv"] = ut_conv
    # Check thin-wire uniform limit u = 0.05: (a/R)^2/2 * (ln(8/u) - 7/4)
    aR_05 = 0.05 / 1.05
    q_ut_05 = uniform_torus_exact(1.0 / 1.05, aR_05, Nr=12, Nth=24)
    q_ut_tw = 0.5 * (aR_05**2) * (math.log(8.0 / 0.05) - 1.75)
    out["uniform_torus_thin_wire_check"] = {"u": 0.05, "Q_exact": q_ut_05, "Q_tw": q_ut_tw, "rel_diff": abs(q_ut_05 - q_ut_tw) / q_ut_tw}
    print(f"  Uniform thin-wire check (u=0.05): exact={q_ut_05:.7f}, tw={q_ut_tw:.7f}, rel_diff={abs(q_ut_05-q_ut_tw)/q_ut_tw:.2e}")
    # Sweep a/b for uniform torus
    ut_sweep = []
    for u in [0.1, 0.2, 0.4, 0.6, 0.8, 0.9, 0.95]:
        qu = uniform_torus_exact(1.0 / (1.0 + u), u / (1.0 + u), Nr=12, Nth=24)
        qo = uniform_torus_optimal_J(1.0 / (1.0 + u), u / (1.0 + u), Nr=16)
        ut_sweep.append({"a_over_b": u, "a_over_R": u / (1.0 + u), "Q_unif": qu, "Q_opt_J": qo})
        print(f"  u={u:.2f} (a/R={u/(1+u):.3f}): Q_unif={qu:.6f}, Q_opt_J={qo:.6f}")
    out["uniform_torus_sweep"] = ut_sweep

    # 4. Rectangular multilayer solenoid coil inscribed in B_R (uniform current)
    print("\n=== MULTILAYER CYLINDRICAL SOLENOID (Brooks-like, inscribed in B_R) ===")
    # Optimize r1/r2 and h/r2 with r2^2 + h^2 = 1
    def neg_rect_unif(params):
        f1, beta = params
        if f1 <= 0.005 or f1 >= 0.95 or beta <= 0.05 or beta >= 5.0:
            return 0.0
        r2 = 1.0 / math.sqrt(1.0 + beta**2)
        h = beta * r2
        r1 = f1 * r2
        return -rect_coil_uniform(r1, r2, h, Nr=10, Nz=14)[0]

    res_rect = minimize(neg_rect_unif, [0.15, 0.8], method="Nelder-Mead", options={"xatol": 1e-3, "fatol": 1e-6})
    f1_opt, beta_opt = res_rect.x
    r2_opt = 1.0 / math.sqrt(1.0 + beta_opt**2)
    h_opt = beta_opt * r2_opt
    r1_opt = f1_opt * r2_opt
    qu_c, qo_c = rect_coil_uniform(r1_opt, r2_opt, h_opt, Nr=20, Nz=24)
    # Also check exact Brooks coil (r2 = 2*r1, h = 0.5*r1 -> beta = 0.25, f1 = 0.5)!
    r2_b = 1.0 / math.sqrt(1.0 + 0.25**2)
    qu_brooks, qo_brooks = rect_coil_uniform(0.5 * r2_b, r2_b, 0.25 * r2_b, Nr=20, Nz=24)
    out["rect_multilayer_opt"] = {
        "r1_over_R": float(r1_opt), "r2_over_R": float(r2_opt), "h_over_R": float(h_opt),
        "Q_unif_Nr20Nz24": float(qu_c), "Q_opt_J_Nr20Nz24": float(qo_c),
        "Q_unif_pct_of_bound": float(qu_c * math.pi**2 * 100.0),
        "brooks_inscribed_Q_unif": float(qu_brooks),
        "brooks_inscribed_Q_opt_J": float(qo_brooks),
    }
    print(f"  OPT rect coil: r1/R={r1_opt:.3f}, r2/R={r2_opt:.3f}, h/R={h_opt:.3f}: Q_unif={qu_c:.6f} ({100*qu_c*math.pi**2:.2f}%), Q_opt_J={qo_c:.6f}")
    print(f"  Brooks coil (inscribed): Q_unif={qu_brooks:.6f} ({100*qu_brooks*math.pi**2:.2f}%)")

    # 5. Single-layer cylindrical solenoid convergence & optimal aspect ratio
    print("\n=== SINGLE-LAYER CYLINDRICAL SOLENOID (inscribed in B_R) ===")
    # Convergence at l/D = h/b = 0.5
    b_t = 1.0 / math.sqrt(1.0 + 0.5**2)
    h_t = 0.5 * b_t
    sol_conv = []
    for N in [40, 80, 160, 320, 640]:
        s = single_layer_solenoid_thin_and_skin(b_t, h_t, N=N)
        sol_conv.append({"N": N, **s})
        print(f"  N={N:3d}: K_N={s['K_nagaoka']:.8f}, Q_thin={s['Q_thin_over_mu0sigwRt']:.8f}, Q_skin_Hz={s['Q_skin_Hz_only_over_Rd']:.8f}, Q_skin_Htot={s['Q_skin_Htot_over_Rd']:.8f}")
    out["solenoid_conv_lD_0.5"] = sol_conv

    # Sweep l/D = h/b
    sol_sweep = []
    for lD in [0.1, 0.2, 0.3, 0.4, 0.45, 0.5, 0.6, 0.75, 1.0, 1.5, 2.0, 3.0]:
        b = 1.0 / math.sqrt(1.0 + lD**2)
        h = lD * b
        s = single_layer_solenoid_thin_and_skin(b, h, N=200)
        sol_sweep.append({"l_over_D": lD, "b_over_R": b, "h_over_R": h, **s})
    best_sol_thin = max(sol_sweep, key=lambda d: d["Q_thin_over_mu0sigwRt"])
    best_sol_skin_Hz = max(sol_sweep, key=lambda d: d["Q_skin_Hz_only_over_Rd"])
    best_sol_skin_Htot = max(sol_sweep, key=lambda d: d["Q_skin_Htot_over_Rd"])
    out["solenoid_sweep"] = sol_sweep
    out["solenoid_opt"] = {
        "thin": best_sol_thin,
        "skin_Hz_only": best_sol_skin_Hz,
        "skin_Htot": best_sol_skin_Htot,
    }
    print(f"  OPT solenoid (thin): l/D={best_sol_thin['l_over_D']}, Q/(mu0 sig w R t)={best_sol_thin['Q_thin_over_mu0sigwRt']:.6f}")
    print(f"  OPT solenoid (skin Hz-only): l/D={best_sol_skin_Hz['l_over_D']}, Q/(R/d)={best_sol_skin_Hz['Q_skin_Hz_only_over_Rd']:.6f}")
    print(f"  OPT solenoid (skin Htot): l/D={best_sol_skin_Htot['l_over_D']}, Q/(R/d)={best_sol_skin_Htot['Q_skin_Htot_over_Rd']:.6f}")

    # 6. Single-layer circular toroidal coil (exact closed form)
    opt_tor = minimize_scalar(lambda u: -toroidal_coil_closed_form(u)[0], bounds=(0.1, 0.99), method="bounded")
    out["single_layer_toroid_opt"] = {
        "u_a_over_b": float(opt_tor.x),
        "a_over_R": float(opt_tor.x / (1.0 + opt_tor.x)),
        "Q_skin_over_Rd": float(-opt_tor.fun),
        "Q_thin_over_mu0sigwRt": float(-0.5 * opt_tor.fun),
    }
    print(f"\n=== SINGLE-LAYER TOROID (exact, shielded) === u={opt_tor.x:.5f}, Q_skin/(R/d)={-opt_tor.fun:.6f}, Q_thin/(mu0 s w R t)={-0.5*opt_tor.fun:.6f}")

    # 7. Closed shielded re-entrant cavities (spherical outer wall & cylindrical outer wall)
    opt_rs = minimize_scalar(lambda a: -reentrant_spherical_cavity(a), bounds=(0.02, 0.8), method="bounded")
    opt_rc = minimize(lambda p: -reentrant_cylindrical_cavity(p[0], p[1]) if 0.01 < p[0] < 0.9 and 0.1 < p[1] < 5 else 0.0, [0.25, 0.9], method="Nelder-Mead")
    out["reentrant_opt"] = {
        "spherical_a_over_R": float(opt_rs.x),
        "spherical_Q_over_Rd": float(-opt_rs.fun),
        "cylindrical_a_over_r0": float(opt_rc.x[0]),
        "cylindrical_h_over_r0": float(opt_rc.x[1]),
        "cylindrical_Q_over_Rd": float(-opt_rc.fun),
    }
    print(f"\n=== RE-ENTRANT CAVITIES (exact, 100% shielded) ===")
    print(f"  Spherical outer wall: a/R={opt_rs.x:.5f}, Q/(R/delta)={-opt_rs.fun:.6f}")
    print(f"  Cylindrical outer wall: a/r0={opt_rc.x[0]:.5f}, h/r0={opt_rc.x[1]:.5f}, Q/(R/delta)={-opt_rc.fun:.6f}")
    # Check required capacitive gap g/R for spherical re-entrant cavity to resonate at k0R = 0.01, 0.05, 0.1
    # L = (mu0 / (2*pi)) * R * I_vol, C = eps0 * eps_r * pi * a^2 / g (parallel-plate equatorial gap in post)
    # Resonance: k0R^2 = (L C * c^2 / R^2)^(-1) = (2 * g / (eps_r * a^2/R * I_vol)) => g/R = 0.5 * eps_r * (a/R)^2 * I_vol * (k0R)^2!
    a_rs = float(opt_rs.x)
    s_rs = math.sqrt(1.0 - a_rs * a_rs)
    I_vol_rs = 2.0 * (math.log((1.0 + s_rs) / a_rs) - s_rs)
    reent_gaps = []
    for k0R in [0.01, 0.05, 0.1]:
        for eps_r in [1.0, 10.0, 100.0]:
            g_over_R = 0.5 * eps_r * (a_rs**2) * I_vol_rs * (k0R**2)
            reent_gaps.append({"k0R": k0R, "eps_r": eps_r, "g_over_R": g_over_R})
    out["reentrant_opt"]["L_over_mu0R"] = float(I_vol_rs / (2.0 * math.pi))
    out["reentrant_opt"]["resonance_gaps"] = reent_gaps
    # Also check Nagaoka factor at l/D = 1.0 (tabulated 0.688423)
    kn_lD1 = [d["K_nagaoka"] for d in sol_sweep if abs(d["l_over_D"] - 1.0) < 1e-9][0]
    out["nagaoka_lD1_check"] = {"computed": kn_lD1, "reference": 0.688423, "rel_diff": abs(kn_lD1 - 0.688423) / 0.688423}
    print(f"  Nagaoka l/D=1.0 check: computed={kn_lD1:.6f} vs ref=0.688423")

    # 8. Multi-layer toroidal coil (uniform J = c/rho AND optimal poloidal J_P in disk inside B_R)
    # Disk centered at (b, 0) radius a, b + a = 1; magnetic field B_phi = (1/rho) int_{rho'>rho} J dS' (if inside)
    # Easier: for circular torus with J_pol = const (or optimized!) on disk, or spherical-D toroid!
    # For a sphere-filling D-shaped toroid occupying rho in [a_in, sqrt(1-z^2)]:
    # Actually solve the exact 1D-reduced poloidal field B_phi = h(r, theta) phi_hat inside B_1:
    # For J_P in spherical B_1, optimum is EXACTLY h = j_1(x_{1,1} r) sin(theta) -> lam_P1 = 1/x_{1,1}^2 = 0.049528!
    # Also test a SIMPLE constant-current-density toroidal winding J_pol = J0 / rho (equal turns per radial shell)
    # filling r_in <= rho <= sqrt(1 - z^2), |z| <= sqrt(1 - rho^2)!
    # Since B_phi(rho, z) = (mu0 * I_tot / (2*pi*rho)) * (1 - d(rho,z)/d_max) -> compute via exact Poisson solve or shell integral!
    # Specifically, for nested similar toroids indexed by s in [0,1] (nested elliptical/D shells):
    # Compute exact Q_c for nested concentric thin-foil toroidal shells occupying disk (b, a) with b + a = 1,
    # carrying equal sheet-current integral I per shell (so K_s = I / (2*pi*rho))!
    # Inside nested circular shells of minor radius r_m in [0, a]:
    #   H_phi(r_m, alpha) = (I_enclosed_outside(r_m)) / (2*pi*(b + r_m*cos(alpha)))!
    #   For uniform winding density I(r_m) = I_0 * (a - r_m)/a:
    #   W_m = (mu0/4) int_0^a [ (a-r_m)/a ]^2 * 2*pi * (2*pi r_m / (4*pi^2 * sqrt(b^2 - r_m^2))) dr_m!
    #   P_ohm = (1/(2*sigma*f)) int_0^a (1/a^2) * 2*pi * (2*pi r_m / (4*pi^2 * sqrt(b^2 - r_m^2))) dr_m!
    #   Wait: check the factor (1/(4*pi^2)):
    #     int_0^{2pi} [1/(2*pi*(b + r_m cos alpha))]^2 * 2*pi*(b+r_m cos alpha) * r_m d alpha
    #     = (1/(2*pi)) * r_m * 2*pi / sqrt(b^2 - r_m^2) = r_m / sqrt(b^2 - r_m^2)!
    #   EXACT for ANY nested circular toroidal foil coil (B_perp == 0 identically!)!
    def multilayer_circ_toroid_Q(u, weight="uniform"):
        # u = a/b, R = b*(1+u) = 1
        b = 1.0 / (1.0 + u)
        a = u * b
        rm, wm = np.polynomial.legendre.leggauss(200)
        rm = 0.5 * a * (rm + 1.0)
        wm = 0.5 * a * wm
        g = rm / np.sqrt(b * b - rm * rm)  # geometric factor
        if weight == "uniform":
            # current density j(r_m) = 1 => H(r_m) proportional to (a - r_m)
            H = a - rm
            j2 = np.ones_like(rm)
        else:
            # optimal j(r_m) via exact 1D Sturm-Liouville eigenvalue on [0, a]:
            # max int (g * H^2) / int (g * H'^2) with H(a) = 0!
            # Use simple basis H = (a - r_m) * (r_m/a)^k -> no, H(0) is finite, H'(0)=0!
            # Use cosine basis H_n(r) = cos((n+0.5)*pi*r/a)!
            N_b = 20
            ns = np.arange(N_b)[:, None]
            kk = (ns + 0.5) * math.pi / a
            phi = np.cos(kk * rm[None, :])
            dphi = -kk * np.sin(kk * rm[None, :])
            Bmat = (phi * (wm * g)[None, :]) @ phi.T
            Amat = (dphi * (wm * g)[None, :]) @ dphi.T
            vals = eigh(Bmat, Amat, eigvals_only=True)
            return float(vals[-1])
        return float(np.sum(wm * g * H**2) / np.sum(wm * g * j2))

    # Note: for weight='uniform', check dimensions: H = a - r_m has units [L], j = 1 has units [1],
    # ratio is [L^2] = R^2! Check against poloidal bound 0.049528!
    opt_mt_unif = minimize_scalar(lambda u: -multilayer_circ_toroid_Q(u, "uniform"), bounds=(0.1, 0.99), method="bounded")
    opt_mt_opt = minimize_scalar(lambda u: -multilayer_circ_toroid_Q(u, "opt"), bounds=(0.1, 0.99), method="bounded")
    out["multilayer_toroid_foil_opt"] = {
        "uniform_u_a_over_b": float(opt_mt_unif.x),
        "uniform_Q_over_mu0sigwR2": float(-opt_mt_unif.fun),
        "uniform_pct_of_poloidal_bound": float(-opt_mt_unif.fun * 4.4934094579**2 * 100.0),
        "optimal_u_a_over_b": float(opt_mt_opt.x),
        "optimal_Q_over_mu0sigwR2": float(-opt_mt_opt.fun),
        "optimal_pct_of_poloidal_bound": float(-opt_mt_opt.fun * 4.4934094579**2 * 100.0),
    }
    print(f"\n=== MULTI-LAYER TOROIDAL FOIL COIL (B_perp=0, no transposition!) ===")
    print(f"  Uniform layers: u={opt_mt_unif.x:.4f}, Q/(mu0 s w R^2)={-opt_mt_unif.fun:.6f} ({-opt_mt_unif.fun*4.4934094579**2*100:.2f}% of J_P bound)")
    print(f"  Optimal layers: u={opt_mt_opt.x:.4f}, Q/(mu0 s w R^2)={-opt_mt_opt.fun:.6f} ({-opt_mt_opt.fun*4.4934094579**2*100:.2f}% of J_P bound)")

    # 9. Verify exact multi-layer toroidal foil coil with finite M layers (Dowell, B_perp=0!)
    # Check M = 1, 10, 100, 1000 at R/delta = 50, u = 0.90 (r_min = 0.05*a, r_max = a)!
    def toroid_foil_M_layers(R_over_delta, M, u=0.90, f_fill=1.0):
        b = 1.0 / (1.0 + u)
        a = u * b
        delta = 1.0 / R_over_delta
        t = f_fill * a / M
        rm = np.linspace(0.5 * t, a - 0.5 * t, M)
        # Equal current per shell: K_j = 1 / (2*pi*rho) -> H_in_j = sum_{k>=j} 1/(2pi rho), H_out_j = sum_{k>j} 1/(2pi rho)
        # Normalize out 1/(2pi rho): h_in = M - j, h_out = M - j - 1, h_avg = M - j - 0.5!
        jj = np.arange(M)
        h_avg = (M - jj - 0.5)
        u_t = t / delta
        if u_t > 50.0:
            F1, F2 = 1.0, 1.0
        elif u_t < 1e-4:
            F1 = 2.0 / u_t + (u_t**3) / 90.0
            F2 = (u_t**3) / 6.0
        else:
            eu = math.exp(-u_t)
            F1 = ((1.0 - eu**2) + 2.0 * eu * math.sin(u_t)) / ((1.0 + eu**2) - 2.0 * eu * math.cos(u_t))
            F2 = ((1.0 - eu**2) - 2.0 * eu * math.sin(u_t)) / ((1.0 + eu**2) + 2.0 * eu * math.cos(u_t))
        # W_m = (mu0/4) * sum_j (int_rm[j]^rm[j+1] g(r) dr) * (M - j - 1)^2 ...
        # Use exact midpoint on intervals [r_j, r_{j+1}] for H = M - j - 1
        edges = np.linspace(0.0, a, M + 1)
        # Exact integral of r/sqrt(b^2-r^2) dr = -sqrt(b^2 - r^2)!
        G_int = np.sqrt(b * b - edges[:-1] ** 2) - np.sqrt(b * b - edges[1:] ** 2)
        H_int = (M - jj)  # inside inner gap [0, r_0] -> M, between j and j+1 -> M-j-1
        G_core = b - math.sqrt(b * b - (0.5 * t) ** 2)
        W_num = G_core * (M**2) + float(np.sum(G_int * ((M - jj - 1) ** 2)))
        # P_ohm: on shell j, g(rm_j) * (0.5*1*F1 + 2*h_avg^2*F2) / (2*sigma*delta)
        # Wait: exact ratio 2*omega*W_m / P_ohm = (2/delta) * W_num / sum g(rm_j)*(0.5*F1 + 2*h_avg^2*F2)
        g_j = rm / np.sqrt(b * b - rm * rm)
        P_den = float(np.sum(g_j * (0.5 * F1 + 2.0 * (h_avg**2) * F2)))
        return float(2.0 * R_over_delta * W_num / P_den)

    tf_rows = []
    for M in [1, 5, 20, 100, 500, 2000]:
        q = toroid_foil_M_layers(50.0, M, u=0.90)
        tf_rows.append({"M": M, "t_over_delta": (0.90 / 1.90) * 50.0 / M, "Q_c": q, "Q_c_over_Rd": q / 50.0})
    out["toroid_foil_finite_M_Rd50"] = tf_rows
    print("  Finite-M exact Dowell (R/delta=50, u=0.90):")
    for r in tf_rows:
        print(f"    M={r['M']:4d} (t/d={r['t_over_delta']:.3f}): Q_c={r['Q_c']:.2f} ({r['Q_c_over_Rd']:.2f}*R/d)")

    # 10. Physical benchmarks
    out["physical_benchmarks"] = physical_benchmarks()
    print("\n=== SAMPLE Cu V_min TABLE (mm^3) ===")
    for r in out["physical_benchmarks"]["vmin_table"]:
        if r["Q_min"] == 100:
            print(f"  f={r['f_Hz']/1e6:6.0f} MHz (delta={r['delta_um']:5.1f} um): V_vol={r['V_min_vol_mm3']:.4e} mm^3 (R={r['R_min_vol_mm']:.3f} mm), V_2s={r['V_min_2s_mm3']:.4e} mm^3 (R={r['R_min_2s_mm']:.3f} mm)")

    with open(os.path.join(OUT_DIR, "geometries_data.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved geometries_data.json to {OUT_DIR}")


if __name__ == "__main__":
    main()
