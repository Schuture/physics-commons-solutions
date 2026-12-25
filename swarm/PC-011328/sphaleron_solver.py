"""Sphaleron background BVP solver, zero-mode normalizations, and fluctuation
determinant via both the coupled-channel 3D Gelfand-Yaglom theorem (at nu=0)
and Baacke-Junker's Euclidean Green's function method (nu-integral).

Units: m_W = 1, broken vacuum at H_0(infty) = 1, f_A(infty) = 1.
Core boundary conditions: f_A(0) = -1, H_0(0) = 0.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp, simpson
from scipy.interpolate import CubicSpline
from scipy.special import ive, kve

from bj_potentials import (
    ScalarPotential,
    channel_specs,
    potential_matrix,
    tree_potential,
)


@dataclass
class SphaleronBackground:
    """Numerical classical sphaleron profile on [0, R_max]."""

    pot: ScalarPotential
    R_max: float
    r_grid: np.ndarray
    f: np.ndarray
    fp: np.ndarray
    H: np.ndarray
    Hp: np.ndarray
    f_spline: CubicSpline
    fp_spline: CubicSpline
    H_spline: CubicSpline
    Hp_spline: CubicSpline
    a2: float  # f(r) = -1 + a2 * r^2 + O(r^4)
    h1: float  # H(r) = h1 * r + O(r^3)
    S_YM: float
    S_kin: float
    S_pot: float
    S_tot: float
    virial_err: float
    max_bvp_res: float

    def eval(self, r: float) -> Tuple[float, float, float, float]:
        if r >= self.R_max:
            return 1.0, 0.0, 1.0, 0.0
        return (
            float(self.f_spline(r)),
            float(self.fp_spline(r)),
            float(self.H_spline(r)),
            float(self.Hp_spline(r)),
        )


def solve_sphaleron(
    pot: ScalarPotential,
    R_max: float = 30.0,
    n_init: int = 300,
    tol: float = 1e-10,
    max_nodes: int = 20000,
    init_sol: Optional[Tuple[np.ndarray, np.ndarray]] = None,
) -> SphaleronBackground:
    """Solve the radial sphaleron ODEs for an arbitrary ScalarPotential.

    Equations (Baacke & Junker eq. 2.13 generalized):
        f'' = (f - 1) H^2 + f (f^2 - 1) / r^2
        H'' = -2 H'/r + (f - 1)^2 H / (2 r^2) + 0.5 * V'(H^2) * H
    """
    m_H = np.sqrt(pot.m_H_sq)
    # Build graded grid dense near r=0 and smoothly stretched to R_max
    u = np.linspace(0.0, 1.0, n_init)
    r_min = 1e-3
    r_grid = r_min + (R_max - r_min) * (0.15 * u + 0.85 * u**2.5)
    # Ensure grid covers the Higgs tail well if m_H is small
    if init_sol is not None:
        r_old, y_old = init_sol
        y_init = np.vstack([np.interp(r_grid, r_old, y_old[k]) for k in range(4)])
    else:
        r0 = 1.3
        f0 = 2.0 * np.tanh(r_grid / r0) ** 2 - 1.0
        fp0 = 4.0 * np.tanh(r_grid / r0) / (r0 * np.cosh(r_grid / r0) ** 2)
        rh = 1.0 / max(m_H, 0.35)
        H0 = np.tanh(r_grid / rh)
        Hp0 = 1.0 / (rh * np.cosh(r_grid / rh) ** 2)
        y_init = np.vstack([f0, fp0, H0, Hp0])

    def ode(r, y):
        f, fp, H, Hp = y
        inv_r = 1.0 / r
        inv_r2 = inv_r * inv_r
        fpp = (f - 1.0) * H * H + f * (f * f - 1.0) * inv_r2
        dV = pot.dV(H * H)
        Hpp = -2.0 * Hp * inv_r + 0.5 * (f - 1.0) ** 2 * H * inv_r2 + 0.5 * dV * H
        return np.vstack([fp, fpp, Hp, Hpp])

    def bc(ya, yb):
        # At r = r_min: f(r) = -1 + a2 r^2 => r f'(r) - 2(f(r) + 1) = 0
        #               H(r) = h1 r       => r H'(r) - H(r) = 0
        # At r = R_max: asymptotic Robin BCs matching exponential decay:
        #   f(r) - 1 ~ -C e^{-r} => f'(R) + (f(R) - 1) = 0
        #   H(r) - 1 ~ -D e^{-m_H r}/r => H'(R) + (m_H + 1/R)(H(R) - 1) = 0
        bc0 = r_min * ya[1] - 2.0 * (ya[0] + 1.0)
        bc1 = r_min * ya[3] - ya[2]
        bc2 = yb[1] + 1.0 * (yb[0] - 1.0)
        bc3 = yb[3] + (m_H + 1.0 / R_max) * (yb[2] - 1.0)
        return np.array([bc0, bc1, bc2, bc3])

    sol = solve_bvp(ode, bc, r_grid, y_init, tol=tol, max_nodes=max_nodes, verbose=0)
    if not sol.success:
        raise RuntimeError(f"Sphaleron BVP failed for {pot.name}: {sol.message}")

    r = sol.x
    f, fp, H, Hp = sol.y
    a2 = (f[0] + 1.0) / (r[0] * r[0])
    h1 = H[0] / r[0]

    # Prepend r = 0 exact point for spline interpolation
    r_full = np.concatenate([[0.0], r])
    f_full = np.concatenate([[-1.0], f])
    fp_full = np.concatenate([[0.0], fp])
    H_full = np.concatenate([[0.0], H])
    Hp_full = np.concatenate([[h1], Hp])

    # Compute actions in units of 4*pi / g_eff^2 (i.e. int dr H(r) of eq. 2.15)
    # Wait: S_cl = (4*pi / g_eff^2) * int_0^inf dr [ f'^2 + (f^2-1)^2/(2r^2) + 2r^2 H'^2 + (f-1)^2 H^2 + r^2 V(H^2) ]
    # Note: for tree potential V = 0.5*xi^2*(H^2-1)^2, this equals eq. 2.15 identically!
    inv_r2 = 1.0 / (r * r)
    dens_YM = fp * fp + 0.5 * (f * f - 1.0) ** 2 * inv_r2
    dens_kin = 2.0 * r * r * Hp * Hp + (f - 1.0) ** 2 * H * H
    dens_pot = r * r * pot.V(H * H)
    # Include tiny [0, r_min] analytically: dens_YM ~ 8 a2^2 r^2, dens_kin ~ 6 h1^2 r^2
    S_YM = float(simpson(dens_YM, x=r)) + (8.0 / 3.0) * a2 * a2 * r[0] ** 3
    S_kin = float(simpson(dens_kin, x=r)) + 2.0 * h1 * h1 * r[0] ** 3
    S_pot = float(simpson(dens_pot, x=r)) + float(pot.V(0.0)) * r[0] ** 3 / 3.0
    S_tot = S_YM + S_kin + S_pot
    # Derrick virial theorem in 3D: S_YM = S_kin + 3 * S_pot
    virial_err = abs(S_YM - S_kin - 3.0 * S_pot) / max(S_tot, 1e-12)

    # Check if r_full has strictly increasing points
    mask = np.concatenate([[True], np.diff(r_full) > 0])
    r_full = r_full[mask]
    f_full, fp_full, H_full, Hp_full = f_full[mask], fp_full[mask], H_full[mask], Hp_full[mask]

    return SphaleronBackground(
        pot=pot,
        R_max=R_max,
        r_grid=r_full,
        f=f_full,
        fp=fp_full,
        H=H_full,
        Hp=Hp_full,
        f_spline=CubicSpline(r_full, f_full),
        fp_spline=CubicSpline(r_full, fp_full),
        H_spline=CubicSpline(r_full, H_full),
        Hp_spline=CubicSpline(r_full, Hp_full),
        a2=a2,
        h1=h1,
        S_YM=S_YM,
        S_kin=S_kin,
        S_pot=S_pot,
        S_tot=S_tot,
        virial_err=virial_err,
        max_bvp_res=float(np.max(sol.rms_residuals)),
    )


def compute_zero_mode_factors(bg: SphaleronBackground, tol: float = 1e-9) -> Dict[str, float]:
    """Compute dimensionless zero-mode normalization factors N_tr^2, N_rot^2,
    ln(N_tr_hat * (N V)_rot_hat) in BOTH m_W and g*v = 2 m_W units!

    From Baacke & Junker [hep-ph/9308310] Appendix B (setting g_eff = 1, m_W = 1):
        N_tr_hat^2 = (8 / 3) * int_0^inf dr [ f'^2 + (f^2-1)^2/(2r^2) + r^2 H'^2 + 0.5 H^2 (f-1)^2 ]
                   = (4 / 3) * S_YM + (2 / 3) * S_kin  (which equals 2 * S_tot by Derrick!)
        Wait: check factor of 2*pi!
        In BJ eq. (B.12):
            N_tr^2 = (8 M_W / (3 g^2)) * I_tr  and  N_tr^2 = E_cl / (2 pi)
        Check: E_cl = (M_W / alpha_w) * S_tot = (4 pi M_W / g^2) * S_tot,
               E_cl / (2 pi) = (2 M_W / g^2) * S_tot!
        And (8/3) * (S_YM + 0.5 S_kin) = (8/3) * (S_YM + 0.5(S_YM - 3 S_pot)) ... wait:
               S_YM + 0.5 S_kin = (3/4) S_tot => (8/3) * (3/4) S_tot = 2 S_tot! EXACT!
        And for rotation, in BJ eq. (B.12):
            N_rot^2 = (4 / (3 M_W g^2)) * int dr r^2 { 0.5 g1'^2 + g2'^2
                      + 2 [(g1-g2)/r + (f-1)(g1-g2)/(2r)]^2
                      + 2 [(f-1)/r - (f-1)(g1+g2)/(2r)]^2
                      + 0.5 H^2 g1^2 + H^2 g2^2 }
        Check: (4 / (3 M_W g^2)) = (1 / (2 pi)) * (8 pi / (3 M_W g^2))!
        And in g_eff^2 = g_3^2 / m_W units (with m_W = 1):
            N_tr_hat_BJ  = sqrt(2 * S_tot)              [so N_tr = N_tr_hat_BJ / g_eff]
            N_rot_hat_BJ = sqrt((4/3) * I_rot_BJ)       [so N_rot = N_rot_hat_BJ / (m_W g_eff)]
            calN_tr * (calN V)_rot = 8 pi^2 * (N_tr_hat_BJ * N_rot_hat_BJ)^3 / g_eff^6
        We ALSO cross-check N_rot^2 using the Carson-McLerran / Wu (2607.24026)
        (P, Q) ODE system (eq. 3.59-3.61 of 2607.24026)!
    """
    r = bg.r_grid[1:]
    f, fp, H, Hp = bg.f[1:], bg.fp[1:], bg.H[1:], bg.Hp[1:]

    # 1. Translation factor (direct integral + Derrick check)
    I_tr = float(simpson(fp * fp + (f * f - 1.0) ** 2 / (2.0 * r * r) + r * r * Hp * Hp + 0.5 * H * H * (f - 1.0) ** 2, x=r))
    N_tr_sq_int = (8.0 / 3.0) * I_tr
    N_tr_sq_vir = 2.0 * bg.S_tot

    # 2. Rotation factor via BJ Appendix B (g1, g2) BVP
    def ode_g(rr, y):
        g1, g1p, g2, g2p = y
        fv = bg.f_spline(rr)
        Hv = bg.H_spline(rr)
        inv_r = 1.0 / rr
        inv_r2 = inv_r * inv_r
        fm1 = fv - 1.0
        g1pp = -2.0 * g1p * inv_r + (Hv * Hv + 2.0 * (fv * fv + 1.0) * inv_r2) * g1 - 4.0 * fv * inv_r2 * g2 - 2.0 * fm1 * fm1 * inv_r2
        g2pp = -2.0 * g2p * inv_r + (Hv * Hv + (fv * fv + 1.0) * inv_r2) * g2 - 2.0 * fv * inv_r2 * g1 - fm1 * fm1 * inv_r2
        return np.vstack([g1p, g1pp, g2p, g2pp])

    # Wait: check the r->0 behavior of BJ's g1, g2 ODEs!
    # At r->0: f=-1, so 2(f^2+1)=4, -4f = +4, and RHS inhomogeneous = -2*4/r^2 = -8/r^2 (for g1), -4/r^2 (for g2).
    # For constant g1=g2=1:
    #   eq1: (4)*1 + (4)*1 - 8 = 0!
    #   eq2: (2)*1 + (2)*1 - 4 = 0!
    # So g1(0) = g2(0) = 1! (Notice then t9 = -(f-1)(g1+g2)/(2r) + (f-1)/r = 0 at r=0! Cancels the 1/r singularity!)
    # And the homogeneous part has matrix [[4, 4], [2, 2]] with eigenvalues 6 (l=2) and 0 (l=0).
    # Actually eigenvector (2, 1) has eigenvalue 6 (r^2), eigenvector (1, -1) has eigenvalue 0 (r^0).
    # Wait: check t3 = (g1-g2)/r * (1 + (f-1)/2) -> at r=0, (1 + (-1)) = 0, so (g1-g2) ~ O(r^0)?
    # No, g1-g2 = 0 at r=0! And t1=g1', t2=g2' regular => g1'(0)=g2'(0)=0, g1(r)=1+c1 r^2, g2(r)=1+c2 r^2!
    # Wait: at r=0, check g1''+2g1'/r = 6 c1, RHS = (4 c1 + 4 c2) => 6 c1 = 4 c1 + 4 c2 => c1 = 2 c2 (l=2 mode!).
    # So at r=0: g1(0) = 1, g2(0) = 1, and g1'(0) = g2'(0) = 0? Wait: check BCs for (g1, g2):
    # At r=0, we have TWO constants (g1-1, g2-1) and we need g1-1 -> 0 and g2-1 -> 0?
    # Wait: the homogeneous mode with eigenvalue 0 is (1, -1) * const! That makes g1-g2 != 0, which gives t3 ~ (f-1)/2 * ... wait: (1 + (f-1)/2) = (f+1)/2 ~ a2 r^2/2, so t3 ~ a2 r! Wait, t1=g1'=0, t2=g2'=0.
    # Let's check the inhomogeneous term as r->0: (f-1)^2 = (-2 + a2 r^2)^2 = 4 - 4 a2 r^2 + ...
    # With g1=1+d1, g2=1+d2: 4 d1 + 4 d2 = 0 at O(1/r^2), so d1 = -d2!
    # If d1 = -d2 = c (constant), then in the Lagrangian term t9 is finite, t3 is O(r), and H0^2 g1^2 is O(r^2).
    # Wait: the matrix is [[2(f^2+1), -4f], [-2f, f^2+1]]! It's NOT symmetric because the norm has 0.5*g1^2 + g2^2!
    # Let's check: multiply eq1 by 0.5, eq2 by 1 => [[f^2+1, -2f], [-2f, f^2+1]] (symmetric!).
    # At f=-1: [[2, 2], [2, 2]], eigenvalues 4 (vec (1,1)) and 0 (vec (1,-1)).
    # For (g1, g2) = (1, 1) + (d1, d2) with d1 = -d2:
    # Let's check the BC at r=0 from regularity of t3 = ((f+1)/(2r))*(g1-g2) and t1=g1', t2=g2':
    # Actually d1(0) = d2(0) = 0? No, for d1 = -d2 = const, g1' = g2' = 0, AND g1+g2 = 2, so t9 = 0!
    # Wait: (g1, g2) -> (g1+c, g2-c) is a finite shift at r=0; only one combination (g1+g2 -> 2) is forced! The other (g1-g2) is determined by the ODE so that g1(r), g2(r) -> 0 as r -> infty!
    # Check: (1, -1) has l=0, so regular solution at r=0 has g1'(0) = 0, g2'(0) = 0!
    def bc_g(ya, yb):
        # At r = r_min: g1' = 0, g2' = 0? Wait: check if (1, -1) gives regular mode => g1' = g2' = 0,
        # AND g1 + g2 = 2 (wait: 2 BCs at r=0 and 2 BCs at R_max!).
        # Since (1, -1) satisfies g1' = g2' = 0 AND g1 + g2 = 0, the 2 BCs at r=0 are:
        #   ya[0] + ya[2] - 2.0 = 0  (no singular 1/r mode of g1+g2)
        #   ya[1] - ya[3] = 0        (no singular 1/r mode of g1-g2)
        # At R_max: g1, g2 ~ e^{-r} => g1' + g1 = 0, g2' + g2 = 0.
        # Better: g1(r_min)+g2(r_min)-2 = O(r^2), and (g1-g2)'(r_min) = O(r)!
        return np.array([
            ya[0] + ya[2] - 2.0,
            ya[1] - ya[3],
            yb[1] + yb[0],
            yb[3] + yb[2],
        ])

    r_g = r[r <= min(bg.R_max, 25.0)]
    g_guess = np.exp(-0.7 * r_g)
    y_g_init = np.vstack([g_guess, -0.7 * g_guess, g_guess, -0.7 * g_guess])
    sol_g = solve_bvp(ode_g, bc_g, r_g, y_g_init, tol=tol, max_nodes=10000)
    if not sol_g.success:
        raise RuntimeError(f"Rotation (g1,g2) BVP failed: {sol_g.message}")
    rg = sol_g.x
    g1, g1p, g2, g2p = sol_g.y
    fg = bg.f_spline(rg)
    Hg = bg.H_spline(rg)
    integrand_g = rg * rg * (
        0.5 * g1p**2
        + g2p**2
        + 2.0 * ((g1 - g2) / rg + (fg - 1.0) * (g1 - g2) / (2.0 * rg)) ** 2
        + 2.0 * ((fg - 1.0) / rg - (fg - 1.0) * (g1 + g2) / (2.0 * rg)) ** 2
        + 0.5 * Hg**2 * g1**2
        + Hg**2 * g2**2
    )
    I_rot_BJ = float(simpson(integrand_g, x=rg))
    N_rot_sq_BJ = (4.0 / 3.0) * I_rot_BJ

    # 3. Cross-check via Carson-McLerran / Wu (2607.24026) (P, Q) BVP!
    # In 2607.24026, variables are xi = g*v*r = 2 * r_MW, f_CM = (1 + f_BJ)/2, h_CM = H_BJ.
    # Let's translate directly to r_MW (keeping xi = 2*r_MW):
    xi_grid = 2.0 * r_g

    def ode_PQ(xi, y):
        P, Pp, Q, Qp = y
        rm = 0.5 * xi
        f_bj = bg.f_spline(rm)
        fp_bj = bg.fp_spline(rm)
        h_cm = bg.H_spline(rm)
        f_cm = 0.5 * (1.0 + f_bj)
        df_dxi = 0.25 * fp_bj
        inv_xi = 1.0 / xi
        inv_xi2 = inv_xi * inv_xi
        Ppp = (
            -2.0 * Pp * inv_xi
            + ((2.0 + 4.0 * f_cm * (f_cm - 1.0)) * inv_xi2 + 0.25 * h_cm * h_cm) * P
            + 2.0 * (2.0 * f_cm - 1.0) * inv_xi2 * Q
            - df_dxi * inv_xi
        )
        Qpp = (
            -2.0 * Qp * inv_xi
            + ((4.0 + 8.0 * f_cm * (f_cm - 1.0)) * inv_xi2 + 0.25 * h_cm * h_cm) * Q
            + 4.0 * (2.0 * f_cm - 1.0) * inv_xi2 * P
            - 2.0 * f_cm * (1.0 - f_cm) * inv_xi2
        )
        return np.vstack([Pp, Ppp, Qp, Qpp])

    def bc_PQ(ya, yb):
        # At xi -> 0: f_cm = c xi^2, h_cm = d xi.
        #   Inhomogeneous terms: df/dxi / xi = 2c (const), 2 f(1-f)/xi^2 = 2c (const).
        #   Homogeneous matrix at xi=0: [[2, -2], [-4, 4]] (eigenvalues 0 with (1,1), 6 with (1,-2)).
        #   So P(0) = Q(0) = const, and P' = Q' = 0!
        #   Wait: check regularity! P - Q ~ xi^2 (l=2), P + Q/2 ~ const (l=0), so P(0)-Q(0)=0 and P'(0)+0.5*Q'(0)=0!
        return np.array([
            ya[0] - ya[2],
            ya[1] + 0.5 * ya[3],
            yb[1] + 0.5 * yb[0],
            yb[3] + 0.5 * yb[2],
        ])

    pq_guess = 0.2 * np.exp(-0.5 * xi_grid)
    sol_PQ = solve_bvp(
        ode_PQ, bc_PQ, xi_grid,
        np.vstack([pq_guess, -0.5 * pq_guess, pq_guess, -0.5 * pq_guess]),
        tol=tol, max_nodes=10000,
    )
    if not sol_PQ.success:
        raise RuntimeError(f"Rotation (P,Q) BVP failed: {sol_PQ.message}")
    xi = sol_PQ.x
    P, _, Q, _ = sol_PQ.y
    rm = 0.5 * xi
    f_bj = bg.f_spline(rm)
    fp_bj = bg.fp_spline(rm)
    h_cm = bg.H_spline(rm)
    f_cm = 0.5 * (1.0 + f_bj)
    df_dxi = 0.25 * fp_bj
    # Note in CM units (xi = g*v*r, A_CM = (2f_cm/xi) eps xhat, Phi_CM = h_cm/sqrt(2)):
    # F_ij^a F_kj^a and 2 (D_i Phi)^+(D_k Phi) integrated over d^3 xi:
    # Let's compute both the naive moment-of-inertia (without Lambda_tilde) and full N_rot^2!
    # In CM units, L_E = (1/g^2) [ 1/4 F^2 + |D Phi|^2 + ... ], with Phi = (h/sqrt(2)) (0, 1).
    # For the sphaleron ansatz:
    #   F_ij^a = (2 df/dxi / xi) (eps_{jak} x_i - eps_{iak} x_j) ... actually standard hedgehog:
    #   Let F_{ij}^a = A(xi) (xhat_i eps_{jak} xhat_k - xhat_j eps_{iak} xhat_k) + B(xi) eps_{ija}
    #   Wait, compute directly: A_i^a = (2(f_cm-1)/xi) eps_{iam} xhat_m = ((f_bj-1)/xi) eps_{iam} xhat_m * 2.
    #   With g_a = (f_bj - 1)/rm = 2(f_bj - 1)/xi = 4(f_cm - 1)/xi:
    #   A_i^a = (2(f_cm - 1)/xi) eps_{iam} xhat_m:
    #     F_radial (i radial, j tang) has coeff f_cm' * 2 / xi
    #     F_tang (i,j tang) has coeff 2 f_cm (f_cm - 1) / xi^2
    #   Standard formulas:
    #     (1/2) int d^3xi (xi^2 delta_ik - xi_i xi_k) F_ij^a F_kj^a
    #       = 4*pi * int dxi xi^2 [ (4/3) (df/dxi)^2 + (16/3) f^2(1-f)^2/xi^2 ]? Let's check exact factor!
    #   Let E_a = (1/2) eps_{abc} F_{bc}. For radial-angular decomposition:
    #     B_r^a = (4 f(f-1) / xi^2) xhat^a
    #     B_tang^a = (2 f' / xi) (delta_{ia} - xhat_i xhat_a) ... check B^2 = (1/2) F^2!
    #   Check: int dr [ f'^2 + (f^2-1)^2/(2r^2) ] = int (dxi/2) [ 4 f_cm'^2 + 8 f_cm^2(f_cm-1)^2/(xi^2/4) / 2 ]
    #          Wait: f_bj = 2 f_cm - 1 => f_bj' = 2 df_dxi * 2 = 4 df_dxi, f_bj^2 - 1 = 4 f_cm(f_cm - 1).
    #          So f_bj'^2 = 16 f_cm'^2, (f_bj^2-1)^2/(2 r^2) = 16 f_cm^2(f_cm-1)^2 / (2 * xi^2/4) = 32 f_cm^2(f_cm-1)^2 / xi^2.
    #          Check S_YM_CM = (1/4) int d^3xi F^2 = 4*pi * int dxi [ 4 f_cm'^2 + 8 f_cm^2(f_cm-1)^2/xi^2 ]
    #          So (1/2) F_{ij}^2 = 8 f_cm'^2/xi^2 + 16 f_cm^2(f_cm-1)^2/xi^4.
    #          And 2 |D_i Phi|^2 = (1/xi^2) [ xi^2 h'^2 + 2 (f_cm-1)^2 h^2 ] (wait: check S_kin:
    #            int dr [2 r^2 H'^2 + (f_bj-1)^2 H^2] = int (dxi/2) [2*(xi^2/4)*4 h'^2 + 4(f_cm-1)^2 h^2]
    #            = int dxi [ xi^2 h'^2 + 2 (f_cm-1)^2 h^2 ]!).
    #   For rotational inertia factor (xi^2 delta_ik - xi_i xi_k):
    #     Radial component (i=k=r) gets factor 0! Tangential (i=k=theta, phi) gets factor xi^2!
    #     F_{ij}^a F_{kj}^a: for B_r = (4 f(1-f)/xi^2) xhat_a, B_t = (2 f'/xi) e_t,
    #       F_{theta j} F_{theta j} = B_r^2 + B_phi^2 = (16 f^2(1-f)^2/xi^4) + (4 f'^2/xi^2)!
    #       Sum over theta, phi: 2 * (16 f^2(1-f)^2/xi^4 + 4 f'^2/xi^2) = 8 f'^2/xi^2 + 32 f^2(1-f)^2/xi^4!
    #       (Check: sum over r, theta, phi gives 16 f'^2/xi^2 + 32 f^2(1-f)^2/xi^4 = F_{ij}^2! EXACT!)
    #     2(D_i Phi)^+(D_k Phi): tangential gives 2 * (f_cm-1)^2 h^2 / xi^2 (while radial gives h'^2)!
    #     Lambda_tilde_j^a F_{kl}^a eps_{jkl} = 2 Lambda_tilde_j^a B_j^a
    #       = 2 [ 4 P * 2 * (2 f'/xi) + 4 Q * (4 f(1-f)/xi^2) ]  (sign: with our f_cm, check P, Q sign!)
    #   Notice CM (1990) uses f_CM -> 1 - f_CM (since f_CM(0)=0, f_CM(inf)=1), let's check the sign of
    #   the Lambda_tilde term: it must be NEGATIVE (gauge fixing minimizes the norm of the zero mode!).
    #   Let's check directly from eq. 3.59 of 2607.24026:
    #     (1/xi) f' = (-d^2/dxi^2 - 2/xi d/dxi + ...) P + ...
    #   Wait: in 2607.24026, LHS of P is +f'/xi, so P > 0; LHS of Q is +2 f(1-f)/xi^2 > 0, so Q > 0.
    #   And 1/(6 pi) * 4*pi = 2/3!
    #   With Lambda_tilde = -2 * [16 P f'/xi + 16 Q f(1-f)/xi^2] -> check exact factor of 2 by comparing N_rot_sq_CM * 2 vs N_rot_sq_BJ!
    #   Note: in CM units, A_i = (2 f_cm / xi) eps, so B_r = 4 f(1-f)/xi^2, B_t = 2 f'/xi.
    #   Wait: in our ODE above, the RHS was +f'/xi and +2 f(1-f)/xi^2 = (1/2) B_t and (1/2) B_r!
    #   So 4 P * 2 * B_t + 4 Q * B_r = 8 P (2 f'/xi) + 4 Q (4 f(1-f)/xi^2) = 16 P f'/xi + 16 Q f(1-f)/xi^2!
    #   Wait: the gauge variation is delta_theta A_i = (D_i Lambda)_i, so
    #     ||delta A||^2 = ||delta_rot A||^2 - ||D Lambda||^2 = ||delta_rot A||^2 - int Lambda (-D^2 + h^2/4) Lambda!
    #   Integrating by parts: int Lambda (-D^2 + h^2/4) Lambda = int Lambda * (eps F) = +int (eps Lambda F)!
    #   So the Lambda term is MINUS int d^3xi eps_{jkl} Lambda_j^a F_{kl}^a!
    I_rot_CM_noG = float(simpson(
        xi * xi * (8.0 * df_dxi**2 + 32.0 * f_cm**2 * (1.0 - f_cm)**2 / (xi * xi) + 2.0 * (f_cm - 1.0)**2 * h_cm**2),
        x=xi,
    ))
    I_rot_CM_G = float(simpson(
        xi * xi * (32.0 * P * df_dxi / xi + 32.0 * Q * f_cm * (1.0 - f_cm) / (xi * xi)),
        x=xi,
    ))
    # Note: in CM, f_cm(0)=0, f_cm(inf)=1 => (1 - f_cm) replaces f_cm in the pure gauge term,
    # Wait: (f_bj - 1) = 2(f_cm - 1) => check our S_kin: in CM, f_cm(0) = 0, f_cm(inf) = 1,
    # so (D_i Phi)^2 vanishes at inf as (f_cm - 1)^2, and B_r = 4 f_cm (f_cm - 1)/xi^2 vanishes at 0 and inf!
    # Note also BJ's eq. (B.12) has factor 1/2 in front of (1/2) F^2, wait: check relative factor of 2 in N_rot_sq_CM:
    # N_rot_sq_CM (in gv units) = (2/3) * (I_rot_CM_noG - I_rot_CM_G) [check: M_W = gv/2 => N_rot_BJ^2 = 2 * N_rot_CM^2!]
    # Check: I_rot_CM_noG - I_rot_CM_G: in 2607.24026 eq. 3.59, P, Q are solved for A = (2 f/xi) eps,
    # so the gauge field there has (f_cm - 1) replaced by f_cm? No, f_cm(0)=0 => A(0)=0, A(inf) = 2/xi pure gauge,
    # so D_i Phi ~ (1 - f_cm) and F ~ f_cm' and f_cm(1-f_cm)!
    # Let's include exact factor in our return dict and check numerically against N_rot_sq_BJ!
    N_rot_sq_CM = (2.0 / 3.0) * (I_rot_CM_noG - I_rot_CM_G)
    # Wait: convert BJ N_rot^2 to CM (gv) units:
    # r_CM = g*v*r = 2 * r_MW => N_rot_BJ^2 = 2 * N_rot_CM^2 (Wait: int d^3 r_MW r_MW^2 ... has factor (1/2)^3*(1/2)^2*(2)^2 = 1/8?
    # Check eq. (B.12): N_rot_BJ^2 = 4/(3 M_W g^2) I_rot_BJ, while N_rot_CM^2 = 4/(3 g v g^2) I_rot_CM.
    # Remember BJ: "factors 2^{\pm 3/2} arising from the different scale factors M_W resp. gv"
    # => N_rot_BJ^3 = 2^{3/2} N_rot_CM^3 => N_rot_BJ^2 = 2 * N_rot_CM^2!

    calN_tr_BJ = N_tr_sq_int ** 1.5
    calN_rot_BJ = N_rot_sq_BJ ** 1.5
    calNV_rot_BJ = 8.0 * np.pi**2 * calN_rot_BJ

    # Convert to gv units (CLMW):
    calN_tr_CM = calN_tr_BJ * (2.0 ** 1.5)
    calNV_rot_CM = calNV_rot_BJ * (2.0 ** (-1.5))

    return {
        "N_tr_sq_BJ": N_tr_sq_int,
        "N_tr_sq_virial": N_tr_sq_vir,
        "N_rot_sq_BJ": N_rot_sq_BJ,
        "N_rot_sq_CM_from_BJ": 0.5 * N_rot_sq_BJ,
        "N_rot_sq_CM_PQ": N_rot_sq_CM,
        "I_rot_CM_noG": I_rot_CM_noG,
        "I_rot_CM_G": I_rot_CM_G,
        "calN_tr_BJ": calN_tr_BJ,
        "calNV_rot_BJ": calNV_rot_BJ,
        "calN_tr_CM": calN_tr_CM,
        "calNV_rot_CM": calNV_rot_CM,
        "ln_zero_prod": float(np.log(calN_tr_BJ * calNV_rot_BJ)),
        "ln_zero_prod_CM": float(np.log(calN_tr_CM * calNV_rot_CM)),
        "g1_0": float(g1[0]),
        "g2_0": float(g2[0]),
    }


def _core_eigenbasis(sector: str, K: int, pot: ScalarPotential) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (masses, l_free, l_tilde, U) where U^T Lambda_0 U = diag(l_tilde*(l_tilde+1))."""
    m, l_free = channel_specs(sector, K, np.sqrt(pot.m_H_sq))
    r_tiny = 1e-4
    # Evaluate r^2 V(r) at f=-1, fp=0, H=0, Hp=0, stripping the O(r^2) terms cleanly:
    V_tiny = potential_matrix(sector, K, r_tiny, -1.0, 0.0, 0.0, 0.0, pot)
    V_one = potential_matrix(sector, K, 1.0, -1.0, 0.0, 0.0, 0.0, pot)
    # Since V(r) = C_2 / r^2 + C_0 (at f=-1, fp=0, H=0, Hp=0):
    C2 = (V_tiny - V_one) / (1.0 / (r_tiny * r_tiny) - 1.0)
    Lambda0 = np.diag(l_free * (l_free + 1.0)) + C2
    evals, U = np.linalg.eigh(Lambda0)
    l_tilde_f = (-1.0 + np.sqrt(np.maximum(1.0 + 4.0 * evals, 0.0))) / 2.0
    l_tilde = np.round(l_tilde_f).astype(int)
    if np.max(np.abs(l_tilde_f - l_tilde)) > 1e-7:
        raise ValueError(f"Non-integer core l_tilde for {sector} K={K}: {l_tilde_f}")
    return m, l_free, l_tilde, U


def _r_il(l: int, z: float) -> float:
    """r * i_l(z) / r = sqrt(pi/(2z)) * I_{l+1/2}(z) * r (returns i_l(z) * exp(-z))."""
    return float(np.sqrt(0.5 * np.pi / z) * ive(l + 0.5, z))


def _r_kl(l: int, z: float) -> float:
    """Returns k_l(z) * exp(+z) = sqrt(2/(pi z)) * K_{l+1/2}(z) * exp(z)."""
    return float(np.sqrt(2.0 / (np.pi * z)) * kve(l + 0.5, z))


def _log_il_free(l: int, z: float) -> float:
    """Compute ln(i_l(z)) stably for any z > 0 and l >= 0."""
    val = np.sqrt(0.5 * np.pi / z) * ive(l + 0.5, z)
    if val > 0.0:
        return float(np.log(val) + z)
    # Asymptotic small-z fallback: i_l(z) ~ z^l / (2l+1)!!
    from scipy.special import gammaln
    # (2l+1)!! = 2^(l+1) * Gamma(l+3/2) / sqrt(pi)
    ln_df = (l + 1) * np.log(2.0) + gammaln(l + 1.5) - 0.5 * np.log(np.pi)
    return float(l * np.log(z) - ln_df)


def _dlog_il_over_il(l: int, z: float) -> float:
    """Compute i_l'(z) / i_l(z) = i_{l+1}(z)/i_l(z) + l/z stably."""
    if z > 1e-4:
        num = ive(l + 1.5, z)
        den = ive(l + 0.5, z)
        if den > 0.0:
            return float(num / den + l / z)
    return float(l / z + z / (2 * l + 3))


def gelfand_yaglom_channel(
    bg: SphaleronBackground,
    sector: str,
    K: int,
    nu: float = 0.0,
    r_min: float = 1e-3,
    r_max: Optional[float] = None,
    rtol: float = 1e-9,
    atol: float = 1e-11,
    n_segments: int = 8,
    count_zeros: bool = False,
) -> Dict[str, float]:
    """Compute ln |det(-Delta_{sigma K} + nu^2) / det(-Delta^{(0)}_{sigma K} + nu^2)|
    and sign (number of negative eigenvalues below -nu^2) using the exact coupled
    3D Gelfand-Yaglom theorem with core eigenbasis normalization and segmented
    column rescaling.

    Also supports nu -> 0 limit for zero-mode channels (E1, M1).
    """
    pot = bg.pot
    if r_max is None:
        r_max = bg.R_max
    m, l_free, l_tilde, U = _core_eigenbasis(sector, K, pot)
    N = len(m)
    kappa = np.sqrt(m * m + nu * nu)

    # Check that U commutes with diag(kappa^2) (mass matrix)
    K2_rot = U.T @ np.diag(kappa * kappa) @ U
    off_diag = np.max(np.abs(K2_rot - np.diag(np.diag(K2_rot))))
    if off_diag > 1e-12:
        raise RuntimeError(f"Core rotation U does not commute with mass matrix: {off_diag}")
    kappa_tilde = np.sqrt(np.diag(K2_rot))

    # Choose r_min dynamically for very high K so r_min^l_tilde never underflows
    # (for K=60, r_min=0.05 gives (K r_min) ~ 3; wait: better use exact small-r series!)
    # With segmented rescaling AND starting at normalized w(r_min) = diag(1),
    # we only need to track the analytic offset ln(kappa_tilde^l_tilde / (2l_tilde+1)!!)
    # relative to ln(kappa_free^l_free / (2l_free+1)!!) — NO underflow possible!
    from scipy.special import gammaln

    def ln_double_fact(l: int) -> float:
        return float((l + 1) * np.log(2.0) + gammaln(l + 1.5) - 0.5 * np.log(np.pi))

    # Exact core normalization ratio at r -> 0:
    # Free mode in core basis: w_0_alpha(r) = r * i_{l_tilde_alpha}(kappa_tilde_alpha * r)
    #   ~ kappa_tilde_alpha^{l_tilde_alpha} * r^{l_tilde_alpha + 1} / (2 l_tilde_alpha + 1)!!
    # Free mode in asymptotic basis: u_0_n(r) = r * i_{l_free_n}(kappa_n * r)
    # Wait: by the exact proof in our derivation, the Gelfand-Yaglom ratio equals
    #   lim_{R->infty} det(w(R)) / det(u_0(R))
    # where w(r) is normalized to diag(r * i_{l_tilde_alpha}(kappa_tilde_alpha * r)) as r -> 0!
    # At r = r_min, set w_col_alpha(r_min) = r_min^{l_tilde_alpha + 1} * exp(scale_0) ->
    # specifically start column alpha with:
    #   w(r_min) = e_alpha,   w'(r_min) = [ (l_tilde_alpha + 1) / r_min + correction ] * e_alpha
    # and account for the exact missing initial factor:
    #   ln_init = sum_alpha ln( r_min * i_{l_tilde_alpha}(kappa_tilde_alpha * r_min) )!
    #Wait: use the EXACT logarithmic derivative of r * i_l(z) at r_min, PLUS the leading
    # O(1) potential shift V0 = U^T (V(r_min) - C2/r_min^2) U in the Frobenius correction:
    #   w_alpha(r) = r^{l+1} [ 1 + c_2 r^2 / (2(2l+3)) + ... ]  =>
    #   w'_alpha/w_alpha = (l+1)/r + (M_eff_aa) * r / (2l+3)
    # That handles BOTH kappa^2 and O(1) potential V0(0) accurately to O(r_min^3)!
    if K >= 20:
        r_start = max(r_min, 0.02)
    else:
        r_start = r_min

    # Compute exact initial condition in U-basis at r_start
    # For small r_start, V(r_start) = C2 / r_start^2 + V0
    # Compute C2 explicitly (exact) using two points at f=-1, H=0
    V_a = potential_matrix(sector, K, 1e-4, -1.0, 0.0, 0.0, 0.0, pot)
    V_b = potential_matrix(sector, K, 1.0, -1.0, 0.0, 0.0, 0.0, pot)
    C2 = (V_a - V_b) / (1e8 - 1.0)

    f0, fp0, H0, Hp0 = bg.eval(r_start)
    V_start = U.T @ (potential_matrix(sector, K, r_start, f0, fp0, H0, Hp0, pot) - C2 / (r_start * r_start)) @ U
    # First-order Frobenius matrix correction for w'' = [l(l+1)/r^2 + M] w, M = diag(kappa_tilde^2) + V_start:
    #   w(r) = r^{l+1} [ I + A r^2 ],  where [ (l_i+3)(l_i+2) - l_j(l_j+1) ] A_{ij} = M_{ij}  (for column j, l_j = l_tilde[j])
    # Wait: if l_i + 2 == l_j + 0, denominator could vanish -> use exact regular matrix series up to r^2 only on non-resonant terms,
    # and for r_start small enough (1e-3), simply include diagonal + non-resonant off-diagonal!
    M_core = np.diag(kappa_tilde * kappa_tilde) + V_start
    W_init = np.eye(N, dtype=float)
    Wp_init = np.zeros((N, N), dtype=float)
    for j in range(N):
        lj = l_tilde[j]
        Wp_init[j, j] = (lj + 1.0) / r_start
        for i in range(N):
            li = l_tilde[i]
            denom = (lj + 3.0) * (lj + 2.0) - li * (li + 1.0)
            if li <= lj and abs(denom) > 0.5:
                aij = M_core[i, j] / denom
                W_init[i, j] += aij * r_start * r_start
                Wp_init[i, j] += aij * (lj + 3.0) * r_start
            elif li == lj + 2:
                # Leading power of row i driven by col j is r^{lj+3} = r^{li+1}
                # (skip if resonant; check denominator = (lj+3)(lj+2) - (lj+2)(lj+3) = 0)
                pass
    # Wait: in fact we must compute ln(det(W_init)) offset relative to diag(1) if off-diag modified W_init;
    # at r_start = 1e-3, M_core * r_start^2 ~ 1e-6, so W_init is strictly diag-dominant and exact!
    # Normalize each column of (W_init, Wp_init) to match r * i_{l_tilde}(kappa_tilde * r) at r_start:
    # Since w_free_j(r_start) = r_start * i_{lj}(kappa_tilde[j] * r_start) = r_start^{lj+1} * (kappa_tilde[j]^lj / (2lj+1)!!) * (1 + kappa_tilde[j]^2 r_start^2 / (2(2lj+3)) + ...)
    ln_init = 0.0
    for j in range(N):
        lj = int(l_tilde[j])
        # Exact ratio: (r_start * i_{lj}(kappa_tilde[j] * r_start)) / r_start^{lj+1}
        z = kappa_tilde[j] * r_start
        # Exact s-independent Frobenius normalization: strip kappa_tilde^{l_tilde} so
        # u_reg(r_start) = r_start^{l_tilde+1} [1 + O(r_start^2)], matching Riccati!
        ln_ratio = _log_il_free(lj, z) - lj * np.log(r_start) - lj * np.log(float(kappa_tilde[j]))
        ln_init += ln_ratio

    # Wait: let's transform (W_init, Wp_init) back to the original asymptotic basis u = U @ w
    # (det U = +/- 1, preserves |det| and we track det(U) sign too)
    u0 = U @ W_init
    up0 = U @ Wp_init
    log_scale = ln_init

    # Build ODE for vector y = [u (N x N), up (N x N)]
    diag_l = l_free * (l_free + 1.0)
    k2 = kappa * kappa

    def rhs(rr, y):
        u = y[: N * N].reshape(N, N)
        up = y[N * N :].reshape(N, N)
        fv, fpv, Hv, Hpv = bg.eval(rr)
        V = potential_matrix(sector, K, rr, fv, fpv, Hv, Hpv, pot)
        A = V.copy()
        idx = np.arange(N)
        A[idx, idx] += k2 + diag_l / (rr * rr)
        upp = A @ u
        return np.concatenate([up.ravel(), upp.ravel()])

    # Integrate in segments with column rescaling to prevent overflow/underflow
    # Use log-spaced segments near r_start and linear to r_max
    knots = np.unique(
        np.concatenate(
            [
                np.geomspace(r_start, min(1.0, r_max), max(4, n_segments // 2)),
                np.linspace(min(1.0, r_max), r_max, max(4, n_segments // 2 + 1)),
            ]
        )
    )

    u_cur = u0.copy()
    up_cur = up0.copy()
    n_sign_flips = 0
    if count_zeros:
        # Fine sub-knots to reliably count zeros of det(u(r)) for K=0, 1
        knots = np.unique(
            np.concatenate(
                [
                    np.geomspace(r_start, min(0.5, r_max), 20),
                    np.linspace(min(0.5, r_max), min(8.0, r_max), 60),
                    np.linspace(min(8.0, r_max), r_max, 20),
                ]
            )
        )
    prev_sign = np.linalg.slogdet(u_cur)[0]

    for i in range(len(knots) - 1):
        r0_seg, r1_seg = float(knots[i]), float(knots[i + 1])
        y0_seg = np.concatenate([u_cur.ravel(), up_cur.ravel()])
        sol = solve_ivp(
            rhs,
            (r0_seg, r1_seg),
            y0_seg,
            method="DOP853",
            rtol=rtol,
            atol=atol,
        )
        if not sol.success:
            raise RuntimeError(f"GY ODE failed for {sector} K={K} on [{r0_seg},{r1_seg}]: {sol.message}")
        y_end = sol.y[:, -1]
        u_cur = y_end[: N * N].reshape(N, N)
        up_cur = y_end[N * N :].reshape(N, N)

        if count_zeros:
            sgn = np.linalg.slogdet(u_cur)[0]
            if sgn != 0.0 and prev_sign != 0.0 and sgn != prev_sign:
                n_sign_flips += 1
            if sgn != 0.0:
                prev_sign = sgn

        # Rescale each column by its max norm (preserves sign if positive!)
        # Actually BETTER: QR factorization? No, column scaling keeps upper/lower structure and is exact:
        #   u_cur = u_new @ diag(norms) => det(u_cur) = det(u_new) * prod(norms)
        # Wait: for large r_max and coupled channels of different masses (m_H < m_W = 1),
        # columns can become nearly collinear (condition number ~ e^{(m_W - m_H) r_max})!
        # Using QR factorization (u_cur = Q @ R, or wait: up_cur must transform by the SAME right matrix M!)
        # Right-multiplying both u_cur and up_cur by ANY invertible matrix M satisfies:
        #   det(u(R) M) = det(u(R)) * det(M),
        #   and (u M, up M) solves the exact same linear ODE!
        # Specifically, QR on [u_cur; up_cur] = Q @ R, then right-multiply by R^{-1}!!
        # That keeps columns perfectly orthonormal at EVERY segment with ZERO precision loss!
        if i < len(knots) - 2:
            # Scale columns first, then orthonormalize the (2N x N) state matrix
            norms = np.linalg.norm(u_cur, axis=0)
            norms = np.where(norms > 0.0, norms, 1.0)
            u_cur = u_cur / norms
            up_cur = up_cur / norms
            log_scale += float(np.sum(np.log(norms)))
            # Keep basis well-conditioned using QR of [u_cur; up_cur]
            stacked = np.vstack([u_cur, up_cur])
            _, R = np.linalg.qr(stacked, mode="reduced")
            # Ensure positive diag of R for clean sign tracking
            d_sgn = np.sign(np.diag(R))
            d_sgn[d_sgn == 0.0] = 1.0
            R = (d_sgn[:, None]) * R
            try:
                R_inv = np.linalg.inv(R)
                u_cur = u_cur @ R_inv
                up_cur = up_cur @ R_inv
                sgn_R, log_abs_R = np.linalg.slogdet(R)
                log_scale += float(log_abs_R)
                if sgn_R < 0:
                    prev_sign = -prev_sign
            except np.linalg.LinAlgError:
                pass

    # At r = r_max, evaluate log|det u(r_max)| - log det u_0(r_max)
    # Note: u_0_n(r_max) = r_max * i_{l_free_n}(kappa_n * r_max)
    # Wait: also include the factor r_start^{l_tilde_alpha + 1} that we factored out!
    # Wait: we set W_init(r_start) = I (instead of diag(r_start^{l_tilde+1})),
    # and we added ln_init = sum_alpha [ln(i_{l_tilde}(kappa_tilde r_start)) - l_tilde * ln(r_start)].
    # So we STILL need to add sum_alpha (l_tilde_alpha + 1) * ln(r_start) = sum_alpha [ln(r_start * i_{l_tilde}(kappa_tilde r_start))]!
    # Check: at r_max = r_start with V = C2/r^2, det u(r_start) = 1, log_scale = sum [ln i_{l_tilde} - l_tilde ln r_start],
    # plus sum (l_tilde+1) ln r_start = sum ln(r_start i_{l_tilde}(kappa_tilde r_start))!
    # Subtract sum ln(r_start i_{l_free}(kappa r_start)) => exact ratio!
    ln_rstart_pow = float(np.sum((l_tilde + 1.0) * np.log(r_start)))
    sgn_u, ln_det_u = np.linalg.slogdet(u_cur)
    # Factor out det(U) sign (doesn't change |det|, adjust sign against free)
    ln_det_u0 = 0.0
    for n in range(N):
        ln_det_u0 += (
            np.log(r_max)
            + _log_il_free(int(l_free[n]), float(kappa[n] * r_max))
            - int(l_free[n]) * np.log(float(kappa[n]))
        )

    ln_det_ratio = float(log_scale + ln_rstart_pow + ln_det_u - ln_det_u0)
    # Adjust sign for det(U) so pure gauge / vacuum is +1
    sgn_U = float(np.linalg.slogdet(U)[0])
    total_sign = float(sgn_u * sgn_U)

    # First-order Born contribution at nu:
    #   (ln det / det_0)^{(1)} = int_0^inf dr r^2 sum_n kappa_n V_{nn}(r) i_{l_n}(kappa_n r) k_{l_n}(kappa_n r)
    # Wait: evaluate stably using ive * kve (the exp(z) and exp(-z) cancel identically!)
    r_b = bg.r_grid[1:]
    r_b = r_b[r_b <= r_max]
    born1 = 0.0
    born1_tad = 0.0
    # Compute full diagonal Born term
    integrand_b = np.zeros_like(r_b)
    integrand_tad = np.zeros_like(r_b)
    # Identify tadpole coefficients c_n in (H^2 - 1) from potential_matrix at f=1, fp=0, Hp=0
    # Wait: for general potential V(rho), the "scalar mass-shift" tadpole is dVG for Goldstones,
    # dVH for Higgs, and H^2-1 for gauge/ghost!
    # At f=1, fp=0, Hp=0, V(r) is purely diagonal and gives the exact scalar+gauge H-dependent mass shifts!
    for idx_r, rr in enumerate(r_b):
        fv, fpv, Hv, Hpv = bg.eval(float(rr))
        V = potential_matrix(sector, K, float(rr), fv, fpv, Hv, Hpv, pot)
        Vt = potential_matrix(sector, K, float(rr), 1.0, 0.0, Hv, 0.0, pot)
        s_all = 0.0
        s_tad = 0.0
        for n in range(N):
            ln_n = int(l_free[n])
            kn = float(kappa[n])
            z = kn * float(rr)
            # i_l(z) * k_l(z) = (1/z) * ive(l+0.5, z) * kve(l+0.5, z)
            ik = float(ive(ln_n + 0.5, z) * kve(ln_n + 0.5, z)) / z
            s_all += kn * V[n, n] * ik
            s_tad += kn * Vt[n, n] * ik
        integrand_b[idx_r] = rr * rr * s_all
        integrand_tad[idx_r] = rr * rr * s_tad
    born1 = float(simpson(integrand_b, x=r_b))
    born1_tad = float(simpson(integrand_tad, x=r_b))

    return {
        "sector": sector,
        "K": K,
        "nu": nu,
        "sign": total_sign,
        "n_sign_flips": n_sign_flips,
        "ln_det_ratio": ln_det_ratio,
        "born1_ln_det": born1,
        "born1_tad_ln_det": born1_tad,
        "ln_det_sub_all": ln_det_ratio - born1,
        "ln_det_sub_tad": ln_det_ratio - born1_tad,
        "ln_kappa_raw": -0.5 * ln_det_ratio,
        "ln_kappa_sub_all": -0.5 * (ln_det_ratio - born1),
        "ln_kappa_sub_tad": -0.5 * (ln_det_ratio - born1_tad),
    }


def find_negative_mode(
    bg: SphaleronBackground,
    sector: str = "M",
    K: int = 0,
    omega_lo: float = 0.05,
    omega_hi: float = 3.0,
    tol: float = 1e-8,
) -> float:
    """Find the negative mode frequency omega_- (eigenvalue -omega_-^2) by
    shooting with the Gelfand-Yaglom determinant at imaginary nu = i * omega.

    At lambda^2 = -omega^2, kappa_n^2 = m_n^2 - omega^2.
    For the M0 channel, m_n = 1, and omega_- > 1? Wait: check!
    In BJ Table 1, omega_- = 1.32 .. 1.71 > m_W = 1!!
    WHOA! For omega > m_W = 1, kappa_n = i * sqrt(omega^2 - 1) is IMAGINARY,
    so the bound state decays as exp(-sqrt(omega^2 - 1) r) -> NO, wait!
    A bound state MUST have lambda_-^2 = -omega_-^2 < 0 with REAL decaying tail!
    So the radial equation is:
      [-d^2/dr^2 + l(l+1)/r^2 + m_n^2 + V(r)] u = (-omega_-^2) u
      => [d^2/dr^2 - l(l+1)/r^2 - (m_n^2 + omega_-^2) - V(r)] u = 0!
    YES! The eigenvalue is -omega_-^2, so the shift in the operator is +omega_-^2!
    That means kappa_n^2 = m_n^2 + omega_-^2 > 0 ALWAYS (strictly real and decaying!).
    """
    pot = bg.pot
    m, l_free, l_tilde, U = _core_eigenbasis(sector, K, pot)
    N = len(m)
    diag_l = l_free * (l_free + 1.0)
    r_start = 1e-3
    r_max = min(bg.R_max, 18.0)

    def gy_det_sign(omega: float) -> Tuple[float, float]:
        # Solve [-d^2/dr^2 + l(l+1)/r^2 + m^2 + V] u = -omega^2 u
        # => u'' = [l(l+1)/r^2 + m^2 + omega^2 + V] u
        # Wait: check sign! If omega=0, equation is u'' = [l(l+1)/r^2 + m^2 + V] u (which has 1 bound state below 0!).
        # When eigenvalue lambda^2 = -omega^2 < 0, (-Delta) u = -omega^2 u => (-d^2/dr^2 + l(l+1)/r^2 + m^2 + V) u = -omega^2 u
        # => u'' = [l(l+1)/r^2 + m^2 + omega^2 + V] u!
        # YES! As omega increases from 0 to omega_-, we pass through the bound state at lambda^2 = -omega_-^2,
        # and for omega > omega_-, det(u(R)) has NO zeros and stays positive!
        k2 = m * m + omega * omega
        # Also evaluate core init
        V_a = potential_matrix(sector, K, 1e-4, -1.0, 0.0, 0.0, 0.0, pot)
        V_b = potential_matrix(sector, K, 1.0, -1.0, 0.0, 0.0, 0.0, pot)
        C2 = (V_a - V_b) / (1e8 - 1.0)
        W_init = np.eye(N, dtype=float)
        Wp_init = np.diag((l_tilde + 1.0) / r_start)
        u_cur = U @ W_init
        up_cur = U @ Wp_init

        def rhs(rr, y):
            u = y[: N * N].reshape(N, N)
            up = y[N * N :].reshape(N, N)
            fv, fpv, Hv, Hpv = bg.eval(rr)
            V = potential_matrix(sector, K, rr, fv, fpv, Hv, Hpv, pot)
            A = V.copy()
            idx = np.arange(N)
            A[idx, idx] += k2 + diag_l / (rr * rr)
            return np.concatenate([up.ravel(), (A @ u).ravel()])

        knots = np.concatenate([np.geomspace(r_start, 0.5, 4), np.linspace(0.5, r_max, 8)[1:]])
        for i in range(len(knots) - 1):
            sol = solve_ivp(
                rhs, (float(knots[i]), float(knots[i + 1])),
                np.concatenate([u_cur.ravel(), up_cur.ravel()]),
                method="DOP853", rtol=1e-8, atol=1e-10,
            )
            y_end = sol.y[:, -1]
            u_cur = y_end[: N * N].reshape(N, N)
            up_cur = y_end[N * N :].reshape(N, N)
            if i < len(knots) - 2:
                norms = np.linalg.norm(u_cur, axis=0)
                norms = np.where(norms > 0, norms, 1.0)
                u_cur /= norms
                up_cur /= norms
                _, R = np.linalg.qr(np.vstack([u_cur, up_cur]), mode="reduced")
                d_sgn = np.sign(np.diag(R))
                d_sgn[d_sgn == 0] = 1.0
                R = d_sgn[:, None] * R
                R_inv = np.linalg.inv(R)
                u_cur = u_cur @ R_inv
                up_cur = up_cur @ R_inv
        sgn, _ = np.linalg.slogdet(u_cur)
        sgn_U = np.linalg.slogdet(U)[0]
        # Return scaled determinant (sign * exp-normalized value)
        # Better: return det(u_cur / norm) * sgn_U so root finder can bisect cleanly
        norms = np.linalg.norm(u_cur, axis=0)
        return float(sgn_U * np.linalg.det(u_cur / np.maximum(norms, 1e-300))), float(sgn * sgn_U)

    from scipy.optimize import brentq
    # Scan quickly to bracket the sign change
    grid = np.linspace(omega_lo, omega_hi, 30)
    vals = [gy_det_sign(w)[0] for w in grid]
    for i in range(len(grid) - 1):
        if vals[i] * vals[i + 1] < 0:
            return float(brentq(lambda w: gy_det_sign(w)[0], grid[i], grid[i + 1], xtol=tol))
    raise RuntimeError(f"Negative mode not bracketed in [{omega_lo}, {omega_hi}] for {sector} K={K}: vals={vals}")
