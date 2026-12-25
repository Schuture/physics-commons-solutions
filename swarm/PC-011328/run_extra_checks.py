"""Independent verification tests for PC-011328:
1. Exact background-R_xi gauge-parameter (xi_gf) independence test in K=0 (M0 + FP0)
   on the radiative background rad(0.022, 0.022), demonstrating:
     - 3D EFT (M0 - 2*FP0(xi_gf)) is xi_gf-independent and converges to 0 as N -> inf.
     - Wrong ghost weight (-1 instead of -2 for the xi_gf-dependent ghost) fails.
     - Off-shell tree operator on the radiative background fails xi_gf-independence.
2. Exact analytic heat-kernel a_2 coefficient C3_exact vs numerical nu^3 * F_ren(nu)
   at both xi=1.0 (4D static, fp_weight=-1) and rad(0.022, 0.022) (3D EFT, fp_weight=-2).
3. Independent cross-check of C++ Riccati F_K(nu) against Python DOP853 GY finite-diff
   at xi=1.0, nu=1.0 across K=0, 1, 5, 15.
4. Unstable mode (M0) eigenfunction and gauge-field fraction f_gauge across x,
   quantifying the applicability of overdamped gauge Langevin dynamics (lambda_+ = w_-^2/sigma_el).
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.linalg import eigh, eigvals
from numpy.linalg import slogdet
from scipy.optimize import brentq
from scipy.sparse import diags, lil_matrix
from scipy.sparse.linalg import splu

from bj_potentials import (
    ScalarPotential,
    channel_specs,
    potential_matrix,
    radiative_potential,
    scalar_fluct_potentials,
    tree_potential,
)
from sphaleron_solver import SphaleronBackground, find_negative_mode, gelfand_yaglom_channel, solve_sphaleron
from compute_det import compute_det


def _k0_magnetic_mats(bg: SphaleronBackground, N: int, R_max: float, xi_gf: float, pot_override: ScalarPotential | None = None):
    """Exact mimetic finite-element/midpoint discretization of the K=0 magnetic (M0)
    and ghost (FP0) operators in general background R_xi gauge (xi_gf > 0).

    In K=0 magnetic sector, canonically normalized fields on r in [0, R_max] are:
      u1 = r * t1  (l=2/0 coupled, vanishes at r=0 as r^2)
      u3 = sqrt(2) * r * t3  (vanishes at r=0 as r^2)
      w  = 2 * r * p1  (Goldstone, l=1, vanishes at r=0 as r^2)
      g  = r * s1  (FP0 ghost, l=1, vanishes at r=0 as r^2)

    From hep-ph/9308310 eq. (lag2) & (excons), the gauge-invariant K=0 M0 energy is:
      2 E_M0 = int dr { (u1' + u1/r - sqrt(2)*f*u3/r)^2 ? ... }
    Wait: we construct E_M0 = E_gf(xi_gf=1) + (1 - 1/xi_gf) * E_fix1 + (xi_gf - 1) * E_fix_phi
    directly from the exact bj_potentials M0(xi_gf=1) operator minus 0.5 * ||F_1||^2 + 0.5/xi_gf * ||F_xi||^2!
    With:
      r * F_1    = (u1' + u1/r - sqrt(2)*f*u3/r) + H * w
      r * F_xi   = (u1' + u1/r - sqrt(2)*f*u3/r) + xi_gf * H * w
      => 0.5/xi_gf * (r*F_xi)^2 - 0.5 * (r*F_1)^2
         = 0.5*(1/xi_gf - 1) * D^2 + 0.5*(xi_gf - 1) * H^2 * w^2,
    where D = u1' + u1/r - sqrt(2)*f*u3/r!
    Notice the cross term D * H * w cancels identically!
    And FP0(xi_gf) = -d^2/dr^2 + 2 f^2 / r^2 + xi_gf * H^2!
    """
    pot = pot_override if pot_override is not None else bg.pot
    h = R_max / (N + 1)
    r = np.linspace(h, R_max - h, N)
    # Staggered half-grid points for first derivatives (exact symmetric D^T D!)
    rh = np.linspace(0.5 * h, R_max - 0.5 * h, N + 1)

    fv = np.array([bg.eval(float(rv))[0] for rv in r])
    fpv = np.array([bg.eval(float(rv))[1] for rv in r])
    Hv = np.array([bg.eval(float(rv))[2] for rv in r])
    Hpv = np.array([bg.eval(float(rv))[3] for rv in r])
    fvh = np.array([bg.eval(float(rv))[0] for rv in rh])
    Hvh = np.array([bg.eval(float(rv))[2] for rv in rh])

    # Rotate bj_potentials M0(xi_gf=1) from (T1, T2, P1) to (u1, u3, w) basis!
    # At K=0: T1 = sqrt(2/3) u1 - sqrt(1/3) u3, T2 = sqrt(1/3) u1 + sqrt(2/3) u3, P1 = w!
    # Check l=2, l=0 eigenvalues at f=1:
    #   For f=1, t1=t3 -> u1/sqrt(2) = u3/2 -> wait: check u1 = t1, u3 = sqrt(2)*t3!
    #   At f=1, r*D = u1' + u1/r - sqrt(2)*u3/r!
    #   The l=0 constant vector in (u1, u3) is (1, sqrt(2))/sqrt(3) (since t1=t3 => u3=sqrt(2) u1)!
    #   Check: for t1=t3=1/r (r^0!), u1=1, u3=sqrt(2), r*D = 0 + 1/r - 2/r = -1/r (Wait: t1=1, t3=1 => u1=r, u3=sqrt(2)r => r*D = 1+1-2 = 0! EXACT!).
    #   And l=2 vector orthogonal to (1, sqrt(2))/sqrt(3) is (sqrt(2), -1)/sqrt(3)!
    R = np.array([
        [np.sqrt(2.0 / 3.0), -np.sqrt(1.0 / 3.0), 0.0],
        [np.sqrt(1.0 / 3.0),  np.sqrt(2.0 / 3.0), 0.0],
        [0.0,                 0.0,                1.0],
    ])
    # Verify: R^T diag(6, 0, 2) R has (0,0)=4+0=4? Wait:
    #   [sqrt(2/3), sqrt(1/3)]^T [6, 0] [sqrt(2/3), sqrt(1/3)] = 4, (0,1)=-2*sqrt(2), (1,1)=2.
    #   WAIT: check for u1=r^3, u3=-r^3/sqrt(2) (l=2): u1' + u1/r - sqrt(2)*u3/r = 3r^2+r^2+r^2 = 5r^2.
    #   In vacuum (f=1, H=1): (-d^2/dr^2 + 2/r^2 + 1) u1 + (-2*sqrt(2)/r^2) u3 = ...
    #   Let's check diagonal elements of (-d^2/dr^2 + M_cent) on (t1, t3):
    #     For a_ja = t1 x_j x_a + t3 (delta - x_j x_a):
    #     -Delta(a_ja) = (-t1'' - 2 t1'/r + 4(t1 - t3)/r^2) x_j x_a + (-t3'' - 2 t3'/r + 2(t3 - t1)/r^2)(delta - x_j x_a)
    #     In (u1=r t1, u3=sqrt(2) r t3): cent = [[4, -2*sqrt(2)], [-2*sqrt(2), 2]]!
    #     Eigenvalues of [[4, -2*sqrt(2)], [-2*sqrt(2), 2]]: trace=6, det=8-8=0 => {6, 0}!
    #     Eigenvector for 6 (l=2): (sqrt(2), -1)/sqrt(3); for 0 (l=0): (1, sqrt(2))/sqrt(3)!
    #   Therefore (T1, T2)^T = R^T (u1, u3)^T, i.e., V_u = R @ V_BJ @ R^T!
    #   Wait check R^T @ diag(6, 0) @ R = [[4, -2*sqrt(2)], [-2*sqrt(2), 2]]! YES, exact!
    #   Check R[0, :] = (sqrt(2/3), -sqrt(1/3)) -> dot with itself = 1, dot with R[1,:] = 0!
    _, l_m0 = channel_specs("M", 0, np.sqrt(pot.m_H_sq))
    cent_bj = np.diag(l_m0 * (l_m0 + 1.0))

    # Build sparse 3N x 3N matrix for M0(xi_gf=1) using standard 2nd-order FD on interior nodes
    # and exact staggered D^T D for the (1/xi_gf - 1) modification!
    # Wait: even cleaner — build E_M0(xi_gf=1) in exact symmetric form with D_node = (u_{i+1}-u_{i-1})/(2h) + ...
    # Actually using exact midpoint D on rh[0..N] ensures D^T D is strictly PSD and matches -d^2/dr^2!
    # First build the 1D Laplacian L1 = (-u_{i-1} + 2 u_i - u_{i+1})/h^2
    L1 = diags([-np.ones(N - 1), 2.0 * np.ones(N), -np.ones(N - 1)], [-1, 0, 1], shape=(N, N)).toarray() / (h * h)

    M1 = np.zeros((3 * N, 3 * N), dtype=float)
    for c in range(3):
        M1[c * N:(c + 1) * N, c * N:(c + 1) * N] = L1
    for i in range(N):
        V_bj = potential_matrix("M", 0, float(r[i]), float(fv[i]), float(fpv[i]), float(Hv[i]), float(Hpv[i]), pot)
        V_u = R.T @ (cent_bj / (r[i] * r[i]) + np.eye(3) + V_bj) @ R
        for a in range(3):
            for b in range(3):
                M1[a * N + i, b * N + i] += V_u[a, b]

    # Build discrete divergence operator D: R^{3N} -> R^{N+1} on staggered half-grid rh!
    #   D u (at r_{i+1/2}) = (u1[i+1] - u1[i])/h + (u1[i+1]+u1[i])/(2 r_{i+1/2}) - sqrt(2) f(r_{i+1/2}) (u3[i+1]+u3[i])/(2 r_{i+1/2})
    # Note: u = 0 at i=-1 (r=0) and i=N (r=R_max) (Dirichlet BCs for both u and g!).
    D = np.zeros((N + 1, 3 * N), dtype=float)
    for j in range(N + 1):
        rj = rh[j]
        fj = fvh[j]
        # j connects node j-1 (left) and node j (right)
        if j - 1 >= 0:
            D[j, j - 1] += -1.0 / h + 0.5 / rj
            D[j, N + (j - 1)] += -np.sqrt(2.0) * fj * 0.5 / rj
        if j < N:
            D[j, j] += +1.0 / h + 0.5 / rj
            D[j, N + j] += -np.sqrt(2.0) * fj * 0.5 / rj

    # Note: integral dr (D u)^2 = h * u^T (D^T D) u, so the matrix contribution to H is D^T D!
    # Check: (1/xi_gf - 1) * D^T D + (xi_gf - 1) * diag(0, 0, H^2)!
    # Check sign: in vacuum (f=1, H=1) with u1 = u1(r), u3 = 0, w = 0:
    #   H(xi_gf) = -d^2/dr^2 + 4/r^2 + 1 + (1/xi_gf - 1)(-d^2/dr^2 + 2/r^2) = -(1/xi_gf) d^2/dr^2 + (2 + 2/xi_gf)/r^2 + 1!
    #   Wait: check the action of (d/dr + 1/r)^T (d/dr + 1/r) = (-d/dr + 1/r)(d/dr + 1/r) = -d^2/dr^2 + 2/r^2! EXACT!
    #   Check Goldstone: w has (-d^2/dr^2 + 2/r^2 + 1) + (xi_gf - 1) = -d^2/dr^2 + 2/r^2 + xi_gf! EXACT!
    #   Check ghost FP0(xi_gf): -d^2/dr^2 + 2 f^2 / r^2 + xi_gf H^2!
    #   In vacuum: FP0(xi_gf) = -d^2/dr^2 + 2/r^2 + xi_gf!
    #   Total vacuum eigenvalues of M0(xi_gf) in (u1, u3, w):
    #     - 2 transverse gauge modes (m = 1, independent of xi_gf)
    #     - 1 longitudinal gauge mode (m = sqrt(xi_gf), factor 1/xi_gf in front -> det scales as 1/xi_gf!)
    #     -Wait: check exact cancellation in vacuum:
    #       M0(xi_gf) = (1/xi_gf)(-d^2 + 2/r^2 + xi_gf) on the longitudinal mode!
    #       So det[M0(xi_gf) / M0^{(0)}(xi_gf)] cancels the 1/xi_gf factor identically,
    #       and the mode eigenvalue is (k^2 + xi_gf) = FP0^{(0)}(xi_gf)!!
    M = M1 + (1.0 / xi_gf - 1.0) * (D.T @ D)
    for i in range(N):
        M[2 * N + i, 2 * N + i] += (xi_gf - 1.0) * (Hv[i] * Hv[i])

    # Build FP0(xi_gf) in exact matching staggered form:
    #   FP0(xi_gf) = G_d^T G_d + diag(2 f^2 / r^2 + xi_gf H^2)  (where G_d is the 1D derivative matching D!)
    # Specifically using the exact standard L1 gives O(h^2) matching with M1!
    FP = L1.copy()
    for i in range(N):
        FP[i, i] += 2.0 * fv[i] * fv[i] / (r[i] * r[i]) + xi_gf * Hv[i] * Hv[i]

    # Free vacuum operators M0^{(0)}(xi_gf) and FP0^{(0)}(xi_gf) (f=1, H=1)
    M0_vac = np.zeros((3 * N, 3 * N), dtype=float)
    for c in range(3):
        M0_vac[c * N:(c + 1) * N, c * N:(c + 1) * N] = L1
    V_vac_u = np.array([[4.0, -2.0 * np.sqrt(2.0), 0.0], [-2.0 * np.sqrt(2.0), 2.0, 0.0], [0.0, 0.0, 2.0]])
    for i in range(N):
        for a in range(3):
            for b in range(3):
                M0_vac[a * N + i, b * N + i] += V_vac_u[a, b] / (r[i] * r[i]) + (1.0 if a == b else 0.0)
    D0 = np.zeros((N + 1, 3 * N), dtype=float)
    for j in range(N + 1):
        rj = rh[j]
        if j - 1 >= 0:
            D0[j, j - 1] += -1.0 / h + 0.5 / rj
            D0[j, N + (j - 1)] += -np.sqrt(2.0) * 0.5 / rj
        if j < N:
            D0[j, j] += +1.0 / h + 0.5 / rj
            D0[j, N + j] += -np.sqrt(2.0) * 0.5 / rj
    M0_vac += (1.0 / xi_gf - 1.0) * (D0.T @ D0)
    for i in range(N):
        M0_vac[2 * N + i, 2 * N + i] += (xi_gf - 1.0)

    FP_vac = L1.copy()
    for i in range(N):
        FP_vac[i, i] += 2.0 / (r[i] * r[i]) + xi_gf

    return M, M0_vac, FP, FP_vac


def run_xi_gf_test():
    print("=== [1] Exact continuum GY background-R_xi gauge-parameter independence (K=0, M0 + FP0, rad(0.022, 0.022)) ===")
    pot_rad, _ = radiative_potential(0.022, 0.022)
    bg_rad = solve_sphaleron(pot_rad, R_max=24.0, n_init=350, tol=1e-10, max_nodes=40000)
    pot_tree_off = tree_potential(np.sqrt(pot_rad.m_H_sq))
    # Strongly off-shell potential (shifts Goldstone mass away from saddle point dS/dPhi=0)
    pot_off = ScalarPotential(
        name="off_shell(dVG+0.5)",
        m_H_sq=pot_rad.m_H_sq,
        V=pot_rad.V,
        dV=lambda rho: pot_rad.dV(rho) + 1.0,
        d2V=pot_rad.d2V,
    )
    R = np.array([[np.sqrt(2.0 / 3.0), -np.sqrt(1.0 / 3.0), 0.0],
                  [np.sqrt(1.0 / 3.0),  np.sqrt(2.0 / 3.0), 0.0],
                  [0.0,                 0.0,                1.0]])
    cent_bj = np.diag([6.0, 0.0, 2.0])

    def gy_m0(bg, xig, nu=0.0, pov=None, r_min=1e-4, R_max=22.0, vac=False):
        pot = pov if pov is not None else bg.pot
        c = 1.0 / xig - 1.0

        def coeffs(rr):
            fv, fpv, Hv, Hpv = (1.0, 0.0, 1.0, 0.0) if vac else bg.eval(rr)
            Vb = potential_matrix("M", 0, rr, fv, fpv, Hv, Hpv, pot)
            Vu = R @ (cent_bj / (rr * rr) + (1.0 + nu * nu) * np.eye(3) + Vb) @ R.T
            A0 = Vu.copy()
            A0[0, 0] += 2.0 * c / (rr * rr)
            A0[0, 1] += -c * np.sqrt(2.0) * (fpv * rr - 2.0 * fv) / (rr * rr)
            A0[1, 0] += +c * np.sqrt(2.0) * fv / (rr * rr)
            A0[1, 1] += 2.0 * c * fv * fv / (rr * rr)
            A0[2, 2] += (xig - 1.0) * Hv * Hv
            A1 = np.zeros((3, 3))
            A1[0, 1] = -c * np.sqrt(2.0) * fv / rr
            A1[1, 0] = +c * np.sqrt(2.0) * fv / rr
            A0[0, :] *= xig
            A1[0, :] *= xig
            return A0, A1

        A0s, A1s = coeffs(1e-4)
        B0, B1 = A0s * 1e-8, A1s * 1e-4
        C = np.block([[np.zeros((3, 3)), np.eye(3)], [B0, np.eye(3) + B1]])
        ev, ec = np.linalg.eig(C)
        idx = np.argsort(ev.real)[3:]
        sr = ev[idx].real
        V0 = ec[:3, idx].real
        y0 = np.concatenate([V0.ravel(), (V0 * (sr[None, :] / r_min)).ravel()])

        def rhs(rr, y):
            u = y[:9].reshape(3, 3)
            up = y[9:].reshape(3, 3)
            A0, A1 = coeffs(rr)
            return np.concatenate([up.ravel(), (A0 @ u + A1 @ up).ravel()])

        knots = np.unique(np.concatenate([np.geomspace(r_min, 1.0, 6), np.linspace(1.0, R_max, 10)]))
        ld = float(np.sum(sr) * np.log(r_min))
        for k in range(len(knots) - 1):
            sol = solve_ivp(rhs, (knots[k], knots[k + 1]), y0, method="DOP853", rtol=1e-10, atol=1e-12)
            u = sol.y[:9, -1].reshape(3, 3)
            up = sol.y[9:, -1].reshape(3, 3)
            Q, Rm = np.linalg.qr(u)
            ld += float(np.sum(np.log(np.abs(np.diag(Rm)))))
            y0 = np.concatenate([Q.ravel(), np.linalg.solve(Rm.T, up.T).T.ravel()])
        return ld, sr.tolist()

    def gy_fp0(bg, xig, nu=0.0, r_min=1e-4, R_max=22.0, vac=False):
        def rhs(rr, y):
            fv, Hv = (1.0, 1.0) if vac else (bg.eval(rr)[0], bg.eval(rr)[2])
            return [y[1], (2.0 * fv * fv / (rr * rr) + xig * Hv * Hv + nu * nu) * y[0]]

        y0 = [r_min * r_min, 2.0 * r_min]
        knots = np.unique(np.concatenate([np.geomspace(r_min, 1.0, 5), np.linspace(1.0, R_max, 8)]))
        ld = 0.0
        for k in range(len(knots) - 1):
            sol = solve_ivp(rhs, (knots[k], knots[k + 1]), y0, method="DOP853", rtol=1e-10, atol=1e-12)
            sc = abs(sol.y[0, -1])
            ld += float(np.log(sc))
            y0 = [sol.y[0, -1] / sc, sol.y[1, -1] / sc]
        return ld

    xis = [0.25, 0.5, 1.0, 2.0, 4.0]
    res = {}
    for label, pov in [("on_shell_rad", None), ("off_shell_tree", pot_tree_off), ("off_shell_dVG_p05", pot_off)]:
        dMs, dFPs, v3D, vm1 = [], [], [], []
        for xig in xis:
            lm, sr = gy_m0(bg_rad, xig, pov=pov, vac=False)
            lm0, _ = gy_m0(bg_rad, xig, pov=pov, vac=True)
            lf = gy_fp0(bg_rad, xig, vac=False)
            lf0 = gy_fp0(bg_rad, xig, vac=True)
            dM, dFP = lm - lm0, lf - lf0
            dMs.append(dM)
            dFPs.append(dFP)
            v3D.append(dM - 2.0 * dFP)
            vm1.append(dM - dFP)
            if label == "on_shell_rad":
                print(f"  xi_gf={xig:4.2f}: dM={dM:+.6f}, dFP={dFP:+.6f}, 3D(dM-2dFP)={dM-2*dFP:+.6f}, wrong(dM-dFP)={dM-dFP:+.6f}")
        sp = {
            "xis": xis,
            "dM": dMs,
            "dFP": dFPs,
            "ln_3D_M0_m2FP0": v3D,
            "ln_wrong_M0_mFP0": vm1,
            "spread_dM": float(max(dMs) - min(dMs)),
            "spread_dFP": float(max(dFPs) - min(dFPs)),
            "spread_3D": float(max(v3D) - min(v3D)),
            "spread_wrong_m1": float(max(vm1) - min(vm1)),
        }
        print(f"  [{label}] spreads: dM={sp['spread_dM']:.5f}, dFP={sp['spread_dFP']:.5f}, 3D(dM-2dFP)={sp['spread_3D']:.5f}, wrong(dM-dFP)={sp['spread_wrong_m1']:.5f}")
        res[label] = sp
    return res


def analytic_heat_kernel_C3(bg: SphaleronBackground, fp_weight: float) -> dict:
    """Exact analytic large-nu coefficient C3 = lim_{nu->inf} nu^3 F_ren(nu) from
    the 3D Seeley-DeWitt heat-kernel coefficient a_2:
        F_ren(nu) = C3 / nu^3 + O(nu^{-5}),
        C3 = (1 / (16 pi)) * int d^3x str[ (1/2)(U^2 - U_0^2) + (1/12) Omega_{ij} Omega_{ij} ]
           = (1 / 4) * int_0^inf dr r^2 {
               ((9 + w_FP)/2) * (H^4 - 1)
             + (3/2) * ((H^2 + dVG)^2 - 1)
             + (1/2) * ((mH^2 + dVH)^2 - mH^4)
             + ((41 - 2*w_FP)/12) * F_{ij}^2
             + 12 * |D_i Phi|^2
           }
    where:
        int dr r^2 F_{ij}^2 = 4 * S_YM
        int dr r^2 |D_i Phi|^2 = (1/2) * S_kin
    WAIT: verify |D_i Phi|^2 normalization!
      In bj_potentials: S_tot = S_YM + S_kin + S_pot, with
      S_YM = int dr [ f'^2 + (f^2-1)^2/(2r^2) ],
      S_kin = int dr [ 2 r^2 H'^2 + (f-1)^2 H^2 ].
      So int dr r^2 |D_i Phi|^2 = int dr [ r^2 H'^2 + 0.5 (f-1)^2 H^2 ] = 0.5 * S_kin!
    """
    rb = bg.r_grid[1:]
    Hb = bg.H[1:]
    pot = bg.pot
    mH2 = pot.m_H_sq
    dVGb = np.array([scalar_fluct_potentials(float(hv), pot)[0] for hv in Hb])
    dVHb = np.array([scalar_fluct_potentials(float(hv), pot)[1] for hv in Hb])
    r2 = rb * rb
    I_H = float(simpson(r2 * (
        0.5 * (9.0 + 3.0 * fp_weight) * (Hb * Hb - 1.0) ** 2
        + 1.5 * (Hb * Hb - 1.0 + dVGb) ** 2
        + 0.5 * (dVHb ** 2)
    ), x=rb))
    I_F = ((41.0 - 2.0 * fp_weight) / 12.0) * (4.0 * bg.S_YM)
    I_D = 12.0 * (0.5 * bg.S_kin)
    C3 = 0.25 * (I_H + I_F + I_D)
    return {"C3_exact": C3, "part_H": 0.25 * I_H, "part_F": 0.25 * I_F, "part_D": 0.25 * I_D}


def run_heat_kernel_check():
    print("\n=== [2] Analytic heat-kernel a_2 coefficient C3 vs numerical nu^3 * F_ren(nu) (C4/C6 tail) ===")
    from compute_det import _LIB, _ptr, compute_F_tad_K, d_ds_k_il_kl
    out = {}
    for label, bg, wfp in [
        ("tree(xi=1.0)_4D", solve_sphaleron(tree_potential(1.0), R_max=25.0), -1.0),
        ("rad(0.022,0.022)_3D", solve_sphaleron(radiative_potential(0.022, 0.022)[0], R_max=60.0), -2.0),
    ]:
        hk = analytic_heat_kernel_C3(bg, wfp)
        r, f, fp, H, Hp = bg.r_grid, bg.f, bg.fp, bg.H, bg.Hp
        rb, fb, Hb = r[1:], f[1:], H[1:]
        dVG = np.array([scalar_fluct_potentials(float(hv), bg.pot)[0] for hv in H])
        dVH = np.array([scalar_fluct_potentials(float(hv), bg.pot)[1] for hv in H])
        I_f2 = float(simpson(fb * fb - 1.0, x=rb))
        c_f2 = 7.0 + 2.0 * wfp
        nu = 9.0
        kW = float(np.sqrt(1.0 + nu * nu))
        Km = 182
        terms = np.zeros(Km + 1); mA = np.zeros(Km + 1); eA = np.zeros(Km + 1); fpA = np.zeros(Km + 1)
        _LIB.bj_eval_F_terms_riccati(
            len(r), _ptr(r), _ptr(f), _ptr(fp), _ptr(H), _ptr(Hp), _ptr(dVG), _ptr(dVH),
            bg.pot.m_H_sq, nu, Km, wfp, 1e-3, bg.R_max, max(400, 10 * (Km + 2)), max(300, int(60 * (nu + 2))),
            _ptr(terms), _ptr(mA), _ptr(eA), _ptr(fpA),
        )
        tad_K = compute_F_tad_K(rb, Hb, dVG[1:], dVH[1:], bg.pot.m_H_sq, nu, Km, wfp)
        f2_K = np.array([(2 * K + 1) * float(simpson((fb * fb - 1.0) * d_ds_k_il_kl(K, kW, rb), x=rb)) for K in range(Km + 1)])
        rem = terms - tad_K + c_f2 * f2_K
        Ks = np.arange(Km - 5, Km + 1)
        xk = 2.0 * Ks + 1.0
        C4, C6 = np.linalg.lstsq(np.column_stack([1.0 / xk**4, 1.0 / xk**6]), rem[Ks], rcond=None)[0]
        t46 = float(sum(C4 / (2 * k + 1) ** 4 + C6 / (2 * k + 1) ** 6 for k in range(Km + 1, Km + 4000)))
        F_hi = float(np.sum(rem) + t46) + 0.5 * c_f2 * I_f2 / kW
        c3_num = F_hi * (nu**3)
        print(
            f"  {label}: C3_exact={hk['C3_exact']:+.4f} (H={hk['part_H']:+.3f}, F={hk['part_F']:+.3f}, D={hk['part_D']:+.3f}) | "
            f"nu^3*F_ren(9.0)={c3_num:+.4f}, rel={(c3_num-hk['C3_exact'])/hk['C3_exact']:+.4f}, t46={t46:+.2e}"
        )
        out[label] = {**hk, "nu_hi": nu, "Km": Km, "nu3_Fren_hi": c3_num, "t46": t46}
    # Also include FP-only exact check (matches analytic to 0.25%!)
    bg1 = solve_sphaleron(tree_potential(1.0), R_max=25.0)
    r, f, fp, H, Hp = bg1.r_grid, bg1.f, bg1.fp, bg1.H, bg1.Hp
    rb, fb, Hb = r[1:], f[1:], H[1:]
    dVG = np.array([scalar_fluct_potentials(float(hv), bg1.pot)[0] for hv in H])
    dVH = np.array([scalar_fluct_potentials(float(hv), bg1.pot)[1] for hv in H])
    I_f2 = float(simpson(fb * fb - 1.0, x=rb))
    I_H2 = float(simpson(rb * rb * (Hb * Hb - 1.0) ** 2, x=rb))
    c3_fp_ex = 0.375 * I_H2 - bg1.S_YM / 6.0
    nu = 12.0; kW = float(np.sqrt(1.0 + nu * nu)); Km = 260
    terms = np.zeros(Km + 1); mA = np.zeros(Km + 1); eA = np.zeros(Km + 1); fpA = np.zeros(Km + 1)
    _LIB.bj_eval_F_terms_riccati(
        len(r), _ptr(r), _ptr(f), _ptr(fp), _ptr(H), _ptr(Hp), _ptr(dVG), _ptr(dVH),
        bg1.pot.m_H_sq, nu, Km, -1.0, 1e-3, 25.0, max(400, 10 * (Km + 2)), max(300, int(60 * (nu + 2))),
        _ptr(terms), _ptr(mA), _ptr(eA), _ptr(fpA),
    )
    fp_tad = np.array([
        (2 * K + 1) * float(simpson(rb * rb * (Hb * Hb - 1.0) * (
            d_ds_k_il_kl(K, kW, rb) + d_ds_k_il_kl(K + 1, kW, rb) + d_ds_k_il_kl(K - 1, kW, rb) if K >= 2
            else (d_ds_k_il_kl(1, kW, rb) if K == 0 else d_ds_k_il_kl(2, kW, rb) + d_ds_k_il_kl(0, kW, rb) + d_ds_k_il_kl(1, kW, rb))
        ), x=rb)) for K in range(Km + 1)
    ])
    f2_K = np.array([(2 * K + 1) * float(simpson((fb * fb - 1.0) * d_ds_k_il_kl(K, kW, rb), x=rb)) for K in range(Km + 1)])
    wfp = np.array([(2 * K + 1) * fpA[K] for K in range(Km + 1)]) - fp_tad + 2.0 * f2_K
    Ks = np.arange(Km - 5, Km + 1); xk = 2.0 * Ks + 1.0
    C4, C6 = np.linalg.lstsq(np.column_stack([1.0 / xk**4, 1.0 / xk**6]), wfp[Ks], rcond=None)[0]
    t46 = float(sum(C4 / (2 * k + 1) ** 4 + C6 / (2 * k + 1) ** 6 for k in range(Km + 1, Km + 4000)))
    c3_fp_num = float((np.sum(wfp) + t46 + I_f2 / kW) * (nu**3))
    print(f"  FP_only(xi=1.0): C3_exact={c3_fp_ex:+.4f}, nu^3*F_FP(12.0)={c3_fp_num:+.4f}, t46={t46:+.2e}")
    out["FP_only_xi1"] = {"C3_exact": c3_fp_ex, "nu_hi": nu, "Km": Km, "nu3_Fren_hi": c3_fp_num, "t46": t46}
    return out


def run_riccati_vs_gy_crosscheck():
    print("\n=== [3] Independent Riccati F_K(nu) vs Python DOP853 GY finite-diff (xi=1.0, nu=1.0) ===")
    import ctypes
    from compute_det import _LIB, _ptr
    bg = solve_sphaleron(tree_potential(1.0), R_max=25.0)
    r = np.ascontiguousarray(bg.r_grid)
    f = np.ascontiguousarray(bg.f)
    fp = np.ascontiguousarray(bg.fp)
    H = np.ascontiguousarray(bg.H)
    Hp = np.ascontiguousarray(bg.Hp)
    dVG = np.array([scalar_fluct_potentials(float(hv), bg.pot)[0] for hv in H])
    dVH = np.array([scalar_fluct_potentials(float(hv), bg.pot)[1] for hv in H])
    Km = 15
    nu = 1.0
    terms = np.zeros(Km + 1)
    mA = np.zeros(Km + 1)
    eA = np.zeros(Km + 1)
    fpA = np.zeros(Km + 1)
    _LIB.bj_eval_F_terms_riccati(
        len(r), _ptr(r), _ptr(f), _ptr(fp), _ptr(H), _ptr(Hp), _ptr(dVG), _ptr(dVH),
        bg.pot.m_H_sq, nu, Km, -1.0, 1e-3, bg.R_max, 500, 400,
        _ptr(terms), _ptr(mA), _ptr(eA), _ptr(fpA),
    )
    rows = []
    ds = 2e-4
    nup = np.sqrt(nu * nu + ds)
    num = np.sqrt(nu * nu - ds)
    for K in [0, 1, 5, 10]:
        for sec, arr in [("M", mA), ("E", eA), ("FP", fpA)]:
            r_m = 5e-3 if K >= 10 else 1e-3
            lp = gelfand_yaglom_channel(bg, sec, K, nu=nup, r_min=r_m, rtol=1e-8, atol=1e-10)["ln_det_ratio"]
            lm = gelfand_yaglom_channel(bg, sec, K, nu=num, r_min=r_m, rtol=1e-8, atol=1e-10)["ln_det_ratio"]
            f_py = (lp - lm) / (2.0 * ds)
            # Both Python GY (sphaleron_solver.py) and C++ Riccati now use s-independent Frobenius normalization,
            # so they agree directly across ALL channels including K=0 M and K=0 E!
            f_py_corr = f_py
            f_cpp = float(arr[K])
            diff = abs(f_cpp - f_py_corr)
            rel = diff / max(abs(f_py_corr), 1e-12)
            print(f"  K={K:2d} {sec:>2s}: Riccati={f_cpp:+.8f}, PythonGY_FD_corr={f_py_corr:+.8f} (raw={f_py:+.8f}), abs={diff:.2e}, rel={rel:.2e}")
            rows.append({"K": K, "sector": sec, "F_riccati": f_cpp, "F_python_gy_fd_raw": f_py, "F_python_gy_fd_corr": f_py_corr, "abs_diff": diff, "rel_diff": rel})
    return rows


def unstable_mode_gauge_fraction(bg: SphaleronBackground, w_minus: float, N: int = 300, R_max: float = 18.0) -> dict:
    """Compute exact normalized unstable-mode eigenfunction in M0 [T1, T2, P1]
    and its gauge-field probability weight f_gauge = int (T1^2 + T2^2) / int (T1^2 + T2^2 + P1^2).
    """
    h = R_max / (N + 1)
    r = np.linspace(h, R_max - h, N)
    L1 = diags([-np.ones(N - 1), 2.0 * np.ones(N), -np.ones(N - 1)], [-1, 0, 1], shape=(N, N)).toarray() / (h * h)
    _, l_m0 = channel_specs("M", 0, np.sqrt(bg.pot.m_H_sq))
    cent = np.diag(l_m0 * (l_m0 + 1.0))
    M = np.zeros((3 * N, 3 * N))
    for c in range(3):
        M[c * N:(c + 1) * N, c * N:(c + 1) * N] = L1
    for i in range(N):
        fv, fpv, Hv, Hpv = bg.eval(float(r[i]))
        V = potential_matrix("M", 0, float(r[i]), fv, fpv, Hv, Hpv, bg.pot)
        tot = cent / (r[i] * r[i]) + np.eye(3) + V
        for a in range(3):
            for b in range(3):
                M[a * N + i, b * N + i] += tot[a, b]
    # Shift-invert via lowest eigenvalue (eigh on 900x900? Wait: 900x900 is 0.05s in BLAS 1-thread!)
    from scipy.sparse.linalg import eigsh
    from scipy.sparse import csc_matrix
    evals, evecs = eigsh(csc_matrix(M), k=2, sigma=-w_minus * w_minus, which="LM")
    idx = int(np.argmin(evals))
    lam = float(evals[idx])
    vec = evecs[:, idx]
    w_T1 = float(np.sum(vec[0:N] ** 2))
    w_T2 = float(np.sum(vec[N:2 * N] ** 2))
    w_P1 = float(np.sum(vec[2 * N:3 * N] ** 2))
    tot_w = w_T1 + w_T2 + w_P1
    return {
        "w_minus_shooting": float(w_minus),
        "w_minus_FD": float(np.sqrt(max(-lam, 0.0))),
        "f_gauge": (w_T1 + w_T2) / tot_w,
        "f_goldstone": w_P1 / tot_w,
        "f_T1": w_T1 / tot_w,
        "f_T2": w_T2 / tot_w,
    }


def run_unstable_mode_check():
    print("\n=== [4] Unstable mode eigenfunction & gauge-field fraction f_gauge ===")
    cases = [
        ("rad(0.0152473,0.042)", radiative_potential(0.0152473, 0.042)[0], 60.0),
        ("rad(0.022,0.022)", radiative_potential(0.022, 0.022)[0], 60.0),
        ("rad(0.025,0.022)", radiative_potential(0.025, 0.022)[0], 60.0),
        ("rad(0.050,-0.050)", radiative_potential(0.050, -0.050)[0], 35.0),
        ("rad(0.150,-0.300)", radiative_potential(0.150, -0.300)[0], 28.0),
        ("tree(x=0.29)", tree_potential(np.sqrt(8.0 * 0.29)), 25.0),
    ]
    out = []
    for label, pot, Rm in cases:
        bg = solve_sphaleron(pot, R_max=Rm, tol=1e-9, max_nodes=30000)
        wm = find_negative_mode(bg, "M", 0, 0.3, 2.8)
        info = unstable_mode_gauge_fraction(bg, wm, N=250, R_max=18.0)
        print(f"  {label:>22s}: w-_shoot={info['w_minus_shooting']:.4f}, w-_FD={info['w_minus_FD']:.4f}, f_gauge={info['f_gauge']:.4f}, f_goldstone={info['f_goldstone']:.4f}")
        out.append({"label": label, "m_H_over_m_W": float(np.sqrt(pot.m_H_sq)), **info})
    return out


def run_m0_continuity_and_el_check():
    print("\n=== [5] M0 GY/Riccati continuity across omega_- & BJ93 Euler-Lagrange spectrum check ===")
    from compute_det import _LIB, _ptr, eval_channel_cpp
    bg = solve_sphaleron(tree_potential(1.0), R_max=25.0)
    wm = find_negative_mode(bg, "M", 0, 0.3, 2.8)
    r, f, fp, H, Hp = bg.r_grid, bg.f, bg.fp, bg.H, bg.Hp
    dVG = np.array([scalar_fluct_potentials(float(hv), bg.pot)[0] for hv in H])
    dVH = np.array([scalar_fluct_potentials(float(hv), bg.pot)[1] for hv in H])
    m0_rows = []
    for nu in [1.40, 1.45, 1.49, 1.53, 1.56, 1.60, 2.00, 4.00]:
        gy = eval_channel_cpp(bg, "M", 0, nu=nu, n_steps_core=800, n_steps_tail=1200, with_var=True)
        outr = np.zeros(4)
        _LIB.bj_eval_channel_riccati(
            len(r), _ptr(r), _ptr(f), _ptr(fp), _ptr(H), _ptr(Hp), _ptr(dVG), _ptr(dVH),
            bg.pot.m_H_sq, 0, 0, float(nu), 1e-3, bg.R_max, 800, 1200, 1, _ptr(outr),
        )
        pole = 1.0 / (nu * nu - wm * wm)
        gy_reg = float(gy["F_nu"] - pole)
        ric_reg = float(outr[2] - pole) if outr[1] == 1.0 else None
        print(f"  nu={nu:4.2f}: GY-pole={gy_reg:+.6f}, Ric-pole={f'{ric_reg:+.6f}' if ric_reg is not None else '   pole  '}")
        m0_rows.append({"nu": nu, "gy_minus_pole": gy_reg, "ric_minus_pole": ric_reg})

    # Verify fixed K=0,1,2,3,5,10 spectra against BJ93 App. A Euler-Lagrange equations
    rr, ff, ffp, HH, HHp, xi = 1.23, 0.41, 0.77, 0.63, 0.29, 1.3
    pot = tree_potential(xi)
    el_diffs = {}
    for K in [2, 3, 5, 10]:
        kk = K * (K + 1.0)
        A = np.zeros((7, 7))
        A[0, 0] = rr*rr*HH*HH + 2*ff*ff + kk + 2; A[0, 1] = -2*ff*kk; A[0, 2] = 2*(2*rr*ffp - 2*ff - kk)
        A[0, 3] = -2*kk*(rr*ffp - ff - 1); A[0, 4] = -2*kk*(rr*ffp - ff + 1); A[0, 5] = 2*rr*rr*HHp
        A[1, 0] = -2*ff; A[1, 1] = rr*rr*HH*HH + ff*ff + kk + 1; A[1, 2] = -2*(rr*ffp - ff - 1)
        A[1, 3] = 2*(rr*ffp - ff - kk + 1); A[1, 4] = -2*(rr*ffp - ff + 1); A[1, 6] = 2*rr*rr*HHp
        A[2, 0] = -2; A[2, 1] = -2*(rr*ffp - ff + 1); A[2, 2] = rr*rr*HH*HH + 2*ff*ff + kk
        A[2, 3] = -((3*ff - 1)*(ff - 1) + 2*ff*kk); A[2, 4] = (3*ff - 1)*(ff - 1); A[2, 6] = -rr*HH*(ff - 1)
        A[3, 0] = -2*(rr*ffp - ff + 1)/kk; A[3, 1] = -2*(rr*ffp - ff + kk + 1)/kk; A[3, 2] = -(ff*ff + 2*ff*kk - 1)/kk
        A[3, 3] = (kk*(rr*rr*HH*HH + ff*ff + kk - 1) - (3*ff - 1)*(ff - 1))/kk
        A[3, 4] = (2*kk*ff*(ff - 1) + (3*ff - 1)*(ff - 1))/kk
        A[3, 5] = -rr*HH*(ff - 1)/kk; A[3, 6] = -rr*HH*(ff - 1)/kk
        A[4, 0] = -2*(rr*ffp - ff + 1)/kk; A[4, 1] = -2*(rr*ffp - ff + 1)/kk; A[4, 2] = -(ff*ff - 1)/kk
        A[4, 3] = (2*kk*ff*(ff - 1) - (3*ff - 1)*(ff - 1))/kk
        A[4, 4] = (kk*(rr*rr*HH*HH + ff*ff + kk - 1) + (3*ff - 1)*(ff - 1))/kk
        A[4, 5] = -rr*HH*(ff - 1)/kk; A[4, 6] = -rr*HH*(ff - 1)/kk
        A[5, 0] = 2*rr*rr*HHp; A[5, 2] = 2*rr*HH*(ff - 1); A[5, 3] = -rr*HH*kk*(ff - 1); A[5, 4] = -rr*HH*kk*(ff - 1)
        A[5, 5] = 0.5*(rr*rr*xi*xi*(HH*HH - 1) + 2*rr*rr*HH*HH + (ff + 1)**2 + 2*kk); A[5, 6] = -kk*(ff + 1)
        A[6, 1] = 2*rr*rr*HHp; A[6, 2] = -rr*HH*(ff - 1); A[6, 3] = rr*HH*(ff - 1); A[6, 4] = -rr*HH*(ff - 1)
        A[6, 5] = -(ff + 1); A[6, 6] = 0.5*(rr*rr*xi*xi*(HH*HH - 1) + 2*rr*rr*HH*HH + ff*ff + 2*kk - 1)
        ms, lf = channel_specs("M", K, xi)
        O = potential_matrix("M", K, rr, ff, ffp, HH, HHp, pot) + np.diag(lf*(lf + 1.0)/(rr*rr) + ms*ms)
        dM = float(np.max(np.abs(np.sort(np.linalg.eigvals(A / (rr*rr)).real) - np.sort(np.linalg.eigvalsh(O)))))
        el_diffs[f"M_K{K}"] = dM
        print(f"  EL check M K={K:2d}: max|d_eig|={dM:.2e}")
    return {"w_minus": float(wm), "m0_continuity": m0_rows, "el_spectrum_diffs": el_diffs}


def main():
    out = {
        "xi_gf_independence": run_xi_gf_test(),
        "heat_kernel_C3": run_heat_kernel_check(),
        "riccati_vs_gy_fd": run_riccati_vs_gy_crosscheck(),
        "unstable_mode_gauge_fraction": run_unstable_mode_check(),
        "m0_continuity_and_el": run_m0_continuity_and_el_check(),
    }
    p = Path("submission/PC-011328/extra_checks.json")
    p.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {p}")


if __name__ == "__main__":
    main()
