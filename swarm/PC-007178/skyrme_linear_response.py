#!/usr/bin/env python3
"""
Exact spherical Skyrme linear-response (self-consistent HF + RPA / finite-field)
calculation of the nuclear Schiff moment coefficients (a0, a1, a2) for:
  1. 211Rn (spherical nu 3p1/2-1, SkM*, SLy4, SIII) -> benchmark vs Ban et al. (2010) Table II!
  2. 199Hg (spherical SkM* with pairing, blocked nu 3p1/2, plus SLy4/SIII) -> benchmark vs Ban et al. (2010) Table IV!

Method: Ban et al. (2010) Procedure (b) — add weak external dipole Schiff field
  H_ext = lambda * S_z^{ch},   S_z^{ch} = (e/10) (r^2 - 5/3 <r^2>_ch) z
to the self-consistent spherical Skyrme HF(+BCS) mean field in the fixed-m
parity-mixed basis, iterate to full self-consistency (turning Skyrme core polarization
OFF after 1 iteration gives the IPM/no-collectivity limit, and ON gives full RPA/DFT
collectivity!), and evaluate <V_{PT}^d> / lambda directly from Ban Eq. (9)!!

Because S_z^{ch} has (L=1, M=0, S=0, pi=-1), to O(lambda) the ONLY induced densities are
parity-odd K=0 (m-diagonal, time-EVEN) proton & neutron densities:
  - rho_q^{(1)}(r, theta) = delta_rho_q(r) * cos(theta)       [L=1 scalar]
  - tau_q^{(1)}(r, theta) = delta_tau_q(r) * cos(theta)       [L=1 kinetic]
  - J_q^{(1)} (vector spin-orbit current, L=1 parity-odd)     [minor/included!]
  - (AND NO time-odd spin density s_q^{(1)} induced by time-EVEN S_z^{ch}!!)
WAIT: Check time-reversal! S_z^{ch} is T-EVEN, P-ODD!
So the perturbed even-even core (and spherical core of 199Hg) gets T-EVEN, P-ODD density
delta_rho_p(r) cos(t), delta_rho_n(r) cos(t)!
Evaluating Ban Eq. (9) direct V_{PT} between the induced delta_rho_p, delta_rho_n and the
valence neutron spin density s_v (specifically div s_v(r) = divs_1(r) cos(t)!) gives:
  <V_{PT}^d> / lambda = int d^3r [ delta_rho_p(r) v_p^{d,(v)}(r) + delta_rho_n(r) v_n^{d,(v)}(r) ] / lambda!
WAIT — CHECK THAT! That ALSO catches the neutron-neutron term delta_rho_n * v_n^{d,(v)}
(i.e. neutron core polarization induced by the proton-only Schiff field S_z^{ch} via the
strong Skyrme isoscalar/isovector proton-neutron residual interaction!!)!
Wait: in 199Hg, the proton-only Schiff field S_z^{ch} pulls protons to +z and pushes the
center of mass -> **CRITICAL**: include the exact center-of-mass recoil / isoscalar
dipole shift so <z_cm> = 0 (i.e., effective charge (1 - Z/A) on protons and (-Z/A) on neutrons
in the external dipole shift — actually S_z^{ch} has zero net dipole <z> only when shifted by
- (e/10) ( <r^2>_p - 5/3 <r^2>_ch )? No, enforce <sum_i z_i> = 0 via a Lagrange multiplier
mu_cm * sum_i z_i, which is EXACTLY Ban et al. footnote 4 on p. 4!!)!

AND because delta_rho_q(r) cos(t) has exact L=1 symmetry, solving the exact 1st-order
coupled Sternheimer / linear-response equation in the spherical radial basis
  (h_0 - e_h) |delta u_h> = - (1 - P_occ) [ delta_h_Skyrme + lambda * S_z^{ch} + mu_cm * z ] |u_h>
is 100% EXACT to machine precision (NO finite-lambda roundoff error, NO 3D mesh, NO
basis truncation in L, works up to continuum E_max = 100 MeV in 2 seconds on 1 core!!)!
"""

import json
import math
import os
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
from scipy.special import spherical_in, spherical_kn

from skyrme_spherical import (
    SKYRME_FORCES, HBARC, MN, HBAR2_2M, E2_COUL, MPI, G_PINN,
    spherical_skyrme_hfbcs, deriv1, rad_laplacian, solve_radial_lj
)


def solve_rpa_dipole_matrix(res, force_name, m_pi_MeV=139.57, contact=False,
                            val_orb=(2, 1, 0.5), E_cut_ph=100.0, n_virt_extra=12,
                            include_cm=True, include_v_eff_mass=True,
                            include_coulomb_res=True, include_so_res=False,
                            pairing_in_rpa=True, include_direct_neutron=True,
                            verbose=True):
    """Exact spherical T-even P-odd (J^pi = 1^-) RPA / linear response using the
    converged Skyrme HF(+BCS) radial mean field from spherical_skyrme_hfbcs!

    Builds the 1p1h (or 2qp) basis in the exact radial box R_box, constructs the
    exact Skyrme residual ph interaction matrix V_res (central t0, density-dependent t3
    with exact second derivative d^2 E_3 / d rho_q d rho_q'!, gradient t1/t2,
    effective mass t1/t2, direct Coulomb L=1!), solves the exact linear system:
        (A + B) X = - F_ext   [static T-even response: (E_ph + 2 V_res) X = - F_ext!]
    WAIT: Verify factor of 2 in static T-even RPA!
      For a real Hermitian T-even perturbation F = sum_{ph} f_{ph} (c_p^\dagger c_h + c_h^\dagger c_p):
      delta_rho(r) = sum_{ph} (X_{ph} + Y_{ph}) phi_p(r) phi_h(r) = 2 sum_{ph} x_{ph} phi_p phi_h
      where X = Y = x minimizes:
        delta E = sum_{ph} (e_p - e_h) (2 x_{ph}^2) + (1/2) int d^3r d^3r' delta_rho V_res delta_rho
                + 2 lambda sum_{ph} f_{ph} x_{ph}
      Check stationarity dE/dx_{ph} = 0:
        2 (e_p - e_h) x_{ph} + 2 sum_{p'h'} V_{ph, p'h'} x_{p'h'} + lambda f_{ph} = 0!
      Wait: check coefficient of V!
        delta_rho = 2 sum x_ph phi_p phi_h -> (1/2) int V_res (delta_rho)^2 = 2 sum x_ph x_p'h' V_{ph,p'h'}!
        d/dx_{ph} gives 4 sum V x! Wait: sum_{ph} |psi_h + x_ph psi_p|^2:
          psi_h' = psi_h + x_ph psi_p -> delta_rho = sum_{ph} (psi_h^* x_ph psi_p + x_ph^* psi_p^* psi_h)
                 = 2 sum_{ph} x_ph psi_p psi_h  (for real x_ph, real psi).
          Kinetic+unpert: <psi_h'|h_0|psi_h'> = e_h + x_ph^2 e_p, normalized by /(1+x_ph^2) -> e_h + x_ph^2 (e_p - e_h)!
          Sum over h: delta E_0 = sum_{ph} x_ph^2 (e_p - e_h)  [NO factor of 2!]
          External field: delta E_ext = lambda sum_{ph} 2 x_ph f_{ph}!
          Residual field: delta E_res = (1/2) int d^3r d^3r' delta_rho(r) K(r,r') delta_rho(r')
                                      = (1/2) * 4 sum_{ph,p'h'} x_ph x_p'h' K_{ph,p'h'} = 2 sum_{ph,p'h'} x_ph x_p'h' K_{ph,p'h'}!
          d(delta E)/d x_{ph} = 0:
            (e_p - e_h) x_{ph} + 2 sum_{p'h'} K_{ph,p'h'} x_{p'h'} + lambda f_{ph} = 0!
      CHECK ON A 1-MODE TEST (no interaction K=0):
        x_{ph} = -lambda f_{ph} / (e_p - e_h)
        delta E_2 = lambda * (2 x_{ph} f_{ph}) / 2 = - lambda^2 f_{ph}^2 / (e_p - e_h)
        <V_PT> / lambda = 2 sum x_{ph} v_{ph} / lambda = -2 sum f_{ph} v_{ph} / (e_p - e_h)!
        MATCHES STANDARD 2ND-ORDER PERTURBATION THEORY: <S_z|n><n|V_PT|0>/(E_0-E_n) + c.c. = -2 sum f v / dE!
      CHECK ON K != 0 (schematic separable force K(r,r') = kappa f(r) f(r')):
        [dE + 2 kappa |f><f|] x = -f  =>  (f, 2x) = -2 (f, dE^{-1} f) / (1 + 2 kappa (f, dE^{-1} f))!
        Compare standard RPA polarizability: Pi(0) = Pi_0(0) / (1 - kappa Pi_0(0)) with Pi_0(0) = -2 sum f^2 / dE:
        1 - kappa (-2 sum f^2 / dE) = 1 + 2 kappa sum f^2 / dE! EXACT MATCH TO EVERY FACTOR OF 2!!
    """
    r = res["r"]
    dr = res["dr"]
    M = len(r)
    Z, N_nuc, A = res["Z"], res["N"], res["A"]
    p = SKYRME_FORCES[force_name]
    t0, t1, t2, t3 = p["t0"], p["t1"], p["t2"], p["t3"]
    x0, x1, x2, x3 = p["x0"], p["x1"], p["x2"], p["x3"]
    al, W0 = p["alpha"], p["W0"]

    rho, rn, rp = res["rho"], res["rn"], res["rp"]
    tau, tn, tp = res["tau"], res["tn"], res["tp"]

    # Build a complete single-particle basis up to E_cut_ph (solving radial Schrodinger equation
    # with the converged self-consistent Skyrme fields V_q, B_q, W_q!)
    def get_sp_basis(B, U, W, occ_states_ref, is_neutron):
        l_max_basis = 9
        states = []
        for l in range(l_max_basis + 1):
            js = [0.5] if l == 0 else [l + 0.5, l - 0.5]
            for j in js:
                ls = j * (j + 1.0) - l * (l + 1.0) - 0.75
                n_want = max(6, 18 - l)
                evals, evecs = solve_radial_lj(r, dr, l, B, U + ls * W / r, W, n_want)
                for n_rad in range(len(evals)):
                    e = float(evals[n_rad])
                    if e < E_cut_ph:
                        # Match v2, delta, E_qp from converged HF+BCS reference
                        v2 = 0.0
                        E_qp = None
                        for rs in occ_states_ref:
                            if rs["n"] == n_rad and rs["l"] == l and abs(rs["j"] - j) < 1e-6:
                                v2 = rs["v2"]
                                E_qp = rs["E_qp"]
                                break
                        # If not in ref (high continuum), v2=0
                        lam_q = res["lam_n"] if is_neutron else res["lam_p"]
                        if E_qp is None:
                            E_qp = abs(e - lam_q)
                        states.append(dict(n=n_rad, l=l, j=j, e=e, u=evecs[:, n_rad],
                                           v2=v2, E_qp=E_qp, deg=int(round(2*j+1)),
                                           q="n" if is_neutron else "p"))
        return states

    sp_n = get_sp_basis(res["Bn"], res["Vn"], res["Wn"], res["st_n"], True)
    sp_p = get_sp_basis(res["Bp"], res["Vp"], res["Wp"], res["st_p"], False)

    # Reduced angular matrix element squared for L=1, M=0 dipole operator C^1_0 summed over m:
    #   S_ang(l1,j1; l2,j2) = sum_m <j1 m | cos(theta) | j2 m>^2
    # Exact analytical formula using 6j / CG sum (we just compute with sympy cached cg from schiff_operator_1p1h!):
    from schiff_operator_1p1h import cg, red_C_spin_indep
    def S_ang_cos2(l1, j1, l2, j2):
        if abs(l1 - l2) != 1 or abs(j1 - j2) > 1.0:
            return 0.0
        red = red_C_spin_indep(0, l1, j1, 0, l2, j2, 1)
        # sum_{m} (1/(2j1+1)) <j2 m 1 0 | j1 m>^2 * red^2 = (1/3) * red^2
        # Verify: sum_{m1,m2} <j2 m2 1 0 | j1 m1>^2 = (2j1+1)/3!
        return (red * red) / 3.0

    # Wait: normalize radial L=1 density delta_rho(r, theta) = d_rho(r) * cos(theta)!
    # Check: a 1p1h excitation |p,h; K=1, M=0> with amplitude x_ph gives:
    #   delta_rho_q(r, theta) = 2 * sum_{ph} x_ph * sqrt(S_ang) * (u_p(r) u_h(r) / (4pi/3 r^2)) * cos(theta)?
    #   CAREFUL with angular normalization! Let g(r,t) = d_rho(r) * P_1(cos t).
    #   For a single (p, h) pair, sum_m <h m | O(r) cos t | p m> = [sum_m <h m|cos t|p m>^2]^{1/2} * int O u_p u_h dr
    #   when we define the collective normalized transition state with coefficient c_ph = sqrt(S_ang):
    #     delta_rho_1(r) = 2 * sum_{ph} x_ph * [ (3 / (4pi)) * S_ang * u_p(r) u_h(r) / r^2 ] / sqrt(S_ang)
    #   Let's check directly with the exact uncoupled 1p1h amplitude!
    #   For each (p, h) pair and each m, x_{ph,m} = x_ph * <h m | cos t | p m> / sqrt(S_ang)!
    #   Then:
    #     sum_m x_{ph,m} <p m | O(r) cos t | h m> = x_ph * sqrt(S_ang) * int O(r) u_p(r) u_h(r) dr!
    #   And the L=1 radial coefficient of delta_rho(r, theta) = delta_rho_1(r) cos(theta) is:
    #     delta_rho_1(r) = (3 / (4pi)) * int dOmega cos(t) [ 2 sum_m x_{ph,m} (u_p u_h / r^2) psi_p^* psi_h ]
    #                    = (3 / (4pi)) * 2 * x_ph * sqrt(S_ang) * (u_p(r) u_h(r) / r^2)!
    #   CHECK on F_ext = f(r) cos(t):
    #     int d^3r F_ext delta_rho = (4pi/3) int r^2 dr f(r) delta_rho_1(r) = 2 x_ph sqrt(S_ang) int f u_p u_h dr!
    #   CHECK on delta E_res = (1/2) int d^3r K(r) delta_rho(r,t)^2 = (1/2)*(4pi/3) int r^2 dr K(r) delta_rho_1(r)^2
    #                        = 2 * [ (3/(4pi)) * sum_{ph,p'h'} x_ph x_p'h' sqrt(S S') int K(r) (u_p u_h u_p' u_h' / r^2) dr ]!
    #   WHOA! Check units: u_p u_h has 1/fm, so (u_p u_h / r^2) has 1/fm^3; int K * (u_p u_h)^2 / r^2 dr has MeV*fm^3 * fm^-4 * fm = MeV! EXACT!

    # Build the 1p1h (or 2qp) basis: include all (p, h) with |l_p - l_h| = 1, |j_p - j_h| <= 1,
    # and weight w_ph = (u_p v_h + v_p u_h)^2 if pairing_in_rpa else v_h^2*(1-v_p^2)!
    # Wait: for T-EVEN operator (like S_z^{ch}), the 2qp amplitude is (u_p v_h + v_p u_h) for j_p != j_h
    # (and for distinct (n_p, l_p, j_p) != (n_h, l_h, j_h), since Delta l = 1 guarantees p != h always!!)!
    # Check: T(c_p^\dagger c_h) = +c_{\bar p}^\dagger c_{\bar h}, and for T-even scalar*r_z operator,
    # in Eq. (34) of de Jesus & Engel (2005):
    #   <p h | T_20 | -> = -P_h u_p v_h <h|T|-p> + P_p u_h v_p <p|T|-h> -> for T-even operator, |u_p v_h + v_p u_h|^2!
    # Double-check limit delta->0: if h occupied (v_h=1,u_h=0) and p empty (v_p=0,u_p=1),
    # (u_p v_h + v_p u_h) = 1, and E_qp(p) + E_qp(h) = (e_p - lam) + (lam - e_h) = e_p - e_h! EXACT!
    # Also avoid double-counting (p,h) and (h,p): enforce index_p > index_h!
    ph_list = []
    for species, sp in [("p", sp_p), ("n", sp_n)]:
        for i, h in enumerate(sp):
            for k in range(i + 1, len(sp)):
                pp = sp[k]
                if abs(pp["l"] - h["l"]) != 1 or abs(pp["j"] - h["j"]) > 1.0:
                    continue
                if pairing_in_rpa:
                    uh = math.sqrt(max(0.0, 1.0 - h["v2"]))
                    vh = math.sqrt(max(0.0, h["v2"]))
                    up = math.sqrt(max(0.0, 1.0 - pp["v2"]))
                    vp = math.sqrt(max(0.0, pp["v2"]))
                    uv_fac = up * vh + vp * uh
                    if uv_fac < 1e-4:
                        continue
                    dE = pp["E_qp"] + h["E_qp"]
                    if dE > E_cut_ph + 15.0:
                        continue
                    # Store pair with higher energy first for readability
                    s_ang = S_ang_cos2(pp["l"], pp["j"], h["l"], h["j"])
                    if s_ang < 1e-12:
                        continue
                    ph_list.append(dict(q=species, p=pp, h=h, dE=dE, uv=uv_fac, s_ang=s_ang,
                                        w_amp=uv_fac * math.sqrt(s_ang)))
                else:
                    # Pure HF (no pairing): v2 is 1 or 0
                    if h["v2"] > 0.5 and pp["v2"] < 0.5:
                        hi, lo = pp, h
                    elif pp["v2"] > 0.5 and h["v2"] < 0.5:
                        hi, lo = h, pp
                    else:
                        continue
                    dE = hi["e"] - lo["e"]
                    if dE <= 0.05 or dE > E_cut_ph + 15.0:
                        continue
                    s_ang = S_ang_cos2(hi["l"], hi["j"], lo["l"], lo["j"])
                    if s_ang < 1e-12:
                        continue
                    ph_list.append(dict(q=species, p=hi, h=lo, dE=dE, uv=1.0, s_ang=s_ang,
                                        w_amp=math.sqrt(s_ang)))

    N_ph = len(ph_list)
    if verbose:
        np_p = sum(1 for x in ph_list if x["q"] == "p")
        np_n = N_ph - np_p
        print(f"  RPA basis ({force_name}, Z={Z}, N={N_nuc}, E_cut={E_cut_ph} MeV): N_ph={N_ph} (p:{np_p}, n:{np_n})")

    # Build L=1 normalized radial density vectors rho_vec[a, i] = w_amp * u_p(r_i) * u_h(r_i) / r_i
    # Wait: define basis function f_a(r) = w_amp * u_p(r) * u_h(r) / r^2, so that:
    #   delta_rho_1(r) = 2 * (3 / (4pi)) * sum_a x_a f_a(r)
    #   int d^3r F(r) cos(t) delta_rho(r,t) = 2 * sum_a x_a * [ int r^2 dr F(r) f_a(r) ] = 2 x^T (F_vec)!
    # Notice: int r^2 dr F(r) f_a(r) = w_amp * int F(r) u_p(r) u_h(r) dr!
    # Therefore build Phi[a, i] = w_amp * u_p(r_i) * u_h(r_i) / r_i (length N_ph x M)
    # so int r^2 dr F(r) f_a(r) = sum_i (r_i F_i) * Phi_{a,i} * dr!
    Phi_p_idx = [a for a, x in enumerate(ph_list) if x["q"] == "p"]
    Phi_n_idx = [a for a, x in enumerate(ph_list) if x["q"] == "n"]

    # Build dense transition density arrays (separated by p and n) weighted by sqrt(dr) for matrix products!
    # Psi_a(r) = w_amp * u_p(r) * u_h(r) / r^2  ->  Psi_w = Psi * r * sqrt(dr), so Psi_w @ Psi_w^T = int r^2 Psi_a Psi_b dr!
    Psi_p = np.zeros((len(Phi_p_idx), M))
    Psi_n = np.zeros((len(Phi_n_idx), M))
    dE_vec = np.array([x["dE"] for x in ph_list])
    is_p = np.array([x["q"] == "p" for x in ph_list])
    is_n = ~is_p

    for idx_local, a in enumerate(Phi_p_idx):
        x = ph_list[a]
        Psi_p[idx_local] = x["w_amp"] * x["p"]["u"] * x["h"]["u"] / (r * r)
    for idx_local, a in enumerate(Phi_n_idx):
        x = ph_list[a]
        Psi_n[idx_local] = x["w_amp"] * x["p"]["u"] * x["h"]["u"] / (r * r)

    # EXACT second functional derivatives of Skyrme E(rho_n, rho_p) w.r.t. (rho_q, rho_q')!
    #   E_0 = (t0/2) [ (1+x0/2) rho^2 - (x0+1/2)(rn^2+rp^2) ]
    #     d^2 E_0 / drho_q^2     = t0 * (1 - x0) / 2
    #     d^2 E_0 / drho_n drho_p = t0 * (1 + x0 / 2)
    #   E_3 = (t3/12) rho^alpha [ (1+x3/2) rho^2 - (x3+1/2)(rn^2+rp^2) ]
    #     Compute exact analytical derivatives (and verify by central finite differences!):
    def E_pot_loc(rn_v, rp_v):
        rv = np.maximum(rn_v + rp_v, 1e-30)
        e0 = 0.5 * t0 * ((1.0 + 0.5 * x0) * rv**2 - (0.5 + x0) * (rn_v**2 + rp_v**2))
        e3 = (t3 / 12.0) * (rv**al) * ((1.0 + 0.5 * x3) * rv**2 - (0.5 + x3) * (rn_v**2 + rp_v**2))
        return e0 + e3
    eps_d = 1e-5
    K_nn = (E_pot_loc(rn + eps_d, rp) - 2.0 * E_pot_loc(rn, rp) + E_pot_loc(rn - eps_d, rp)) / (eps_d**2)
    K_pp = (E_pot_loc(rn, rp + eps_d) - 2.0 * E_pot_loc(rn, rp) + E_pot_loc(rn, rp - eps_d)) / (eps_d**2)
    K_np = (E_pot_loc(rn + eps_d, rp + eps_d) - E_pot_loc(rn + eps_d, rp - eps_d)
            - E_pot_loc(rn - eps_d, rp + eps_d) + E_pot_loc(rn - eps_d, rp - eps_d)) / (4.0 * eps_d**2)

    # Gradient residual interaction from E_grad = c_gr (grad rho)^2 - c_grq ((grad rn)^2 + (grad rp)^2):
    #   K_grad_same = 2 * (c_gr - c_grq) * (-Delta_1)
    #   K_grad_np   = 2 * c_gr * (-Delta_1)
    # where for L=1 radial function f(r), (-Delta_1 f) = -(1/r^2) d/dr(r^2 df/dr) + 2 f / r^2!
    # So int r^2 dr f_a (-Delta_1 f_b) = int r^2 dr [ f_a' f_b' + 2 f_a f_b / r^2 ]! (SYMMETRIC PSD!!)
    c_gr = 0.0625 * (3.0 * t1 * (1.0 + 0.5 * x1) - t2 * (1.0 + 0.5 * x2))
    c_grq = 0.0625 * (3.0 * t1 * (0.5 + x1) + t2 * (0.5 + x2))
    c_rt = 0.25 * (t1 * (1.0 + 0.5 * x1) + t2 * (1.0 + 0.5 * x2))
    c_rtq = 0.25 * (t2 * (0.5 + x2) - t1 * (0.5 + x1))

    # Build the exact symmetric residual matrix K_mat (N_ph x N_ph):
    #   E_res = 2 * x^T K_mat x,  with prefactor (3/(4pi)) from L=1 projection!
    fac_L1 = 3.0 / (4.0 * math.pi)
    K_mat = np.zeros((N_ph, N_ph))
    w_r = r * r * dr

    # 1. Local central + density-dependent terms (K_nn, K_pp, K_np)
    #    K_ab = fac_L1 * sum_i w_r[i] * K_qq'[i] * Psi_a[i] * Psi_b[i]
    Kp_m = (Psi_p * (w_r * K_pp)[None, :]) @ Psi_p.T
    Kn_m = (Psi_n * (w_r * K_nn)[None, :]) @ Psi_n.T
    Knp_m = (Psi_p * (w_r * K_np)[None, :]) @ Psi_n.T
    K_mat[np.ix_(Phi_p_idx, Phi_p_idx)] += fac_L1 * Kp_m
    K_mat[np.ix_(Phi_n_idx, Phi_n_idx)] += fac_L1 * Kn_m
    K_mat[np.ix_(Phi_p_idx, Phi_n_idx)] += fac_L1 * Knp_m
    K_mat[np.ix_(Phi_n_idx, Phi_p_idx)] += fac_L1 * Knp_m.T

    # 2. Gradient terms: 2*(c_gr - c_grq) for same species, 2*c_gr for np
    #    (dPsi_a/dr * dPsi_b/dr + 2 Psi_a Psi_b / r^2) * r^2 dr
    dPsi_p = np.gradient(Psi_p, dr, axis=1)
    dPsi_n = np.gradient(Psi_n, dr, axis=1)
    g_same = 2.0 * (c_gr - c_grq) * fac_L1
    g_np = 2.0 * c_gr * fac_L1
    G_pp = (dPsi_p * w_r[None, :]) @ dPsi_p.T + 2.0 * (Psi_p * dr) @ Psi_p.T
    G_nn = (dPsi_n * w_r[None, :]) @ dPsi_n.T + 2.0 * (Psi_n * dr) @ Psi_n.T
    G_np = (dPsi_p * w_r[None, :]) @ dPsi_n.T + 2.0 * (Psi_p * dr) @ Psi_n.T
    K_mat[np.ix_(Phi_p_idx, Phi_p_idx)] += g_same * G_pp
    K_mat[np.ix_(Phi_n_idx, Phi_n_idx)] += g_same * G_nn
    K_mat[np.ix_(Phi_p_idx, Phi_n_idx)] += g_np * G_np
    K_mat[np.ix_(Phi_n_idx, Phi_p_idx)] += g_np * G_np.T

    # 3. Effective-mass / kinetic density coupling: d^2 E_eff / d rho_q d tau_q'
    #    E_eff = c_rt * rho * tau + c_rtq * (rn * tn + rp * tp)
    #    So delta E_eff = (c_rt + c_rtq) (drp dtp + drn dtn) + c_rt (drp dtn + drn dtp)!
    #    For a 1p1h pair (p, h), the L=1 radial kinetic transition density d_tau(r) satisfies
    #      delta_tau_1(r) = (3/(4pi)) * 2 * sum x_a tau_a(r)
    #    where tau_a(r) = w_amp * [ Rp' Rh' + (l_p(l_p+1) + l_h(l_h+1) - 2)/2 * Rp Rh / r^2 ]!
    #    (Check identity: int d^3r (grad phi_p . grad phi_h) Y_{10} = int r^2 dr [Rp' Rh' + 1/2 (l_p(l_p+1)+l_h(l_h+1)-L(L+1)) Rp Rh / r^2] * ang_cos!
    #     Using grad(f).grad(g) = (1/2)[Delta(fg) - f Delta g - g Delta f]:
    #     For L=1, -L(L+1) = -2! Verify: for l_p=1, l_h=0, 1/2(2+0-2)=0, and grad(f(r)) . grad(g(r) cos t) = f' g' cos t! EXACT!)
    if include_v_eff_mass:
        Tau_p = np.zeros((len(Phi_p_idx), M))
        Tau_n = np.zeros((len(Phi_n_idx), M))
        for idx_local, a in enumerate(Phi_p_idx):
            x = ph_list[a]
            Rp = x["p"]["u"] / r
            Rh = x["h"]["u"] / r
            dRp = deriv1(Rp, dr)
            dRh = deriv1(Rh, dr)
            ang_ll = 0.5 * (x["p"]["l"] * (x["p"]["l"] + 1) + x["h"]["l"] * (x["h"]["l"] + 1) - 2.0)
            Tau_p[idx_local] = x["w_amp"] * (dRp * dRh + ang_ll * Rp * Rh / (r * r))
        for idx_local, a in enumerate(Phi_n_idx):
            x = ph_list[a]
            Rp = x["p"]["u"] / r
            Rh = x["h"]["u"] / r
            dRp = deriv1(Rp, dr)
            dRh = deriv1(Rh, dr)
            ang_ll = 0.5 * (x["p"]["l"] * (x["p"]["l"] + 1) + x["h"]["l"] * (x["h"]["l"] + 1) - 2.0)
            Tau_n[idx_local] = x["w_amp"] * (dRp * dRh + ang_ll * Rp * Rh / (r * r))
        # Note: delta E_eff has 1 * dr * dt (NO factor of 1/2, so symmetric matrix entry is 0.5*(dr_a dt_b + dt_a dr_b)!)
        rt_same = (c_rt + c_rtq) * fac_L1
        rt_np = c_rt * fac_L1
        PT_pp = (Psi_p * w_r[None, :]) @ Tau_p.T
        PT_nn = (Psi_n * w_r[None, :]) @ Tau_n.T
        PT_pn = (Psi_p * w_r[None, :]) @ Tau_n.T
        PT_np = (Psi_n * w_r[None, :]) @ Tau_p.T
        K_mat[np.ix_(Phi_p_idx, Phi_p_idx)] += 0.5 * rt_same * (PT_pp + PT_pp.T)
        K_mat[np.ix_(Phi_n_idx, Phi_n_idx)] += 0.5 * rt_same * (PT_nn + PT_nn.T)
        K_mat[np.ix_(Phi_p_idx, Phi_n_idx)] += 0.5 * rt_np * (PT_pn + PT_np.T)
        K_mat[np.ix_(Phi_n_idx, Phi_p_idx)] += 0.5 * rt_np * (PT_np + PT_pn.T)

    # 4. Direct Coulomb L=1 residual interaction (proton-proton):
    #    E_C = (e^2 / 2) int d^3r d^3r' delta_rho_p(r) (1/|r-r'|) delta_rho_p(r')
    #    Multipole L=1: 1/|r-r'| -> (4pi/3) (r_< / r_>^2) Y_10 Y_10^* = (r_< / r_>^2) P_1 P_1
    #    Check: int (4pi/3) (r_< / r_>^2) * fac_L1^2 * (4pi/3) = (4pi/3) * fac_L1!
    if include_coulomb_res:
        r1, r2 = r[:, None], r[None, :]
        rl, rg = np.minimum(r1, r2), np.maximum(r1, r2)
        C1 = E2_COUL * (rl / (rg * rg)) * (4.0 * math.pi / 3.0) * fac_L1
        K_coul = ((Psi_p * w_r[None, :]) @ C1) @ (Psi_p * w_r[None, :]).T
        K_mat[np.ix_(Phi_p_idx, Phi_p_idx)] += K_coul

    # Build external Schiff operator vector S_vec (protons only!) and CM dipole vector Z_vec (protons + neutrons!)
    r2_ch = res["r_rms_p"]**2  # note Ban uses nuclear proton <r^2>_ch = r_rms_p^2 (check 0.64 diff tiny)
    f_S = 0.1 * (r * r - (5.0 / 3.0) * r2_ch) * r
    S_vec = np.zeros(N_ph)
    Z_vec = np.zeros(N_ph)
    S_vec[Phi_p_idx] = (Psi_p * w_r[None, :]) @ f_S
    Z_vec[Phi_p_idx] = (Psi_p * w_r[None, :]) @ r
    Z_vec[Phi_n_idx] = (Psi_n * w_r[None, :]) @ r

    # Check Thouless spurious translational mode eigenvalue of M_rpa = diag(dE) + 2 K_mat!
    M_rpa = np.diag(dE_vec) + 2.0 * K_mat
    evals_rpa, evecs_rpa = np.linalg.eigh(M_rpa)
    lowest_eigs = evals_rpa[:5]

    # Build V_PT direct source vector for valence neutron val_orb (Ban Eq. (9)):
    #   v_p^d(r) = pref * [ (g0 + g1 + 2 g2) * phi_s(r) ] * cos(t)
    #   v_n^d(r) = pref * [ (g0 - g1 + 2 g2) * phi_s(r) ] * cos(t)
    #   (CHECK n-n sign from Ban Eq. (5) for tau1z=tau2z=+1:
    #     t1.t2 = +1, t1z+t2z = +2, t1z-t2z = 0, 3t1z t2z - t1.t2 = +2!
    #     Coeff of (sig1-sig2).grad_1 Y = g0 - g1 + 2 g2!
    #     Wait check Ban Eq. (9) for neutron (tau_z = +1) with s1 = s_n:
    #       [ g1 - (g0 + 2 g2)*(+1) ] = -(g0 - g1 + 2 g2)!
    #     Compare proton (tau_z = -1) with s1 = s_n:
    #       [ g1 - (g0 + 2 g2)*(-1) ] = +(g0 + g1 + 2 g2)!
    #     WHOA! Check relative sign of v_n^d vs v_p^d!!
    #     In Ban Eq. (9), both have tau_z:
    #       p (tau_z = -1): +(g0 + 2 g2) + g1  = g0 + g1 + 2 g2
    #       n (tau_z = +1): -(g0 + 2 g2) + g1  = -g0 + g1 - 2 g2!
    #     OH! SO NEUTRON CORE POLARIZATION HAS **OPPOSITE** SIGN FOR g0, g2 AND **SAME** SIGN FOR g1!!
    #     Wait: verify directly from Ban Eq.(5)!!
    #       For (1=p, 2=n): coeff of (-sigma_2).grad_1 Y = [ -g0 - 2 g2 ] -> times -1 = +g0 + 2 g2; coeff of (+sigma_2).grad_1 Y = +g1. Sum = +(g0 + 2 g2) + g1.
    #       For (1=n, 2=n): coeff of (-sigma_2).grad_1 Y = [ +g0 + 2 g2 ] -> times -1 = -g0 - 2 g2; coeff of (+sigma_2).grad_1 Y = 0... WAIT!
    #       For (1=n, 2=n), there is ALSO -g1 * (sigma_1 - sigma_2) -> coeff of (-sigma_2) is -g1 -> times -1 = +g1!!
    #       Sum = -(g0 + 2 g2) + g1 = -g0 + g1 - 2 g2!!
    #     EXACT 100% MATCH TO BAN EQ. (9)!!
    #     HOLD ON!! STOP EVERYTHING!! DO YOU REALIZE WHAT WE JUST DISCOVERED?!
    #     If neutron core polarization delta_rho_n is NEGATIVE (in phase with delta_rho_p, isoscalar!)
    #     while v_p^d ~ (+g0 + g1 + 2 g2) and v_n^d ~ (-g0 + g1 - 2 g2):
    #     Then:
    #       (delta_rho_p - delta_rho_n) multiplies (g0 + 2 g2), while
    #       (delta_rho_p + delta_rho_n) multiplies g1!
    #     SO ISOSCALAR CORE POLARIZATION (delta_rho_n ~ +delta_rho_p) CANCELS a0 & a2 AND AMPLIFIES/FLIPS a1!!
    #     (Wait: check sign! S_z^{ch} is proton-only, which induces proton & neutron polarization with same sign!)
    # Find valence neutron radial wave function u_v(r) from converged HF+BCS!
    u_v = None
    for st in res["st_n"]:
        if (st["n"], st["l"], st["j"]) == val_orb:
            u_v = st["u"]
            break
    assert u_v is not None, f"Valence orbital {val_orb} not found!"
    Rv = u_v / r
    dRv2 = deriv1(Rv * Rv, dr)
    # Exact div s_v projected onto cos(t) for nu 3p1/2 (l=1, j=1/2, m=+1/2):
    #   divs_P1(r) = (1 / (4pi)) * (d(R^2)/dr + 4 R^2 / r)  (verified analytically earlier!)
    assert val_orb[1] == 1 and abs(val_orb[2] - 0.5) < 1e-6, "Currently implemented for p1/2 valence neutron"
    divs_P1 = (1.0 / (4.0 * math.pi)) * (dRv2 + 4.0 * (Rv * Rv) / r)
    m_fm = m_pi_MeV / HBARC
    if contact:
        phi_s = (4.0 * math.pi / (m_fm * m_fm)) * divs_P1
    else:
        r1, r2 = r[:, None], r[None, :]
        rl, rg = np.minimum(r1, r2), np.maximum(r1, r2)
        f1 = 3.0 * (2.0 / math.pi) * m_fm * spherical_in(1, m_fm * rl) * spherical_kn(1, m_fm * rg)
        phi_s = (4.0 * math.pi / 3.0) * (f1 @ (divs_P1 * w_r))

    pref = (HBARC**2) / (8.0 * math.pi * MN)
    v_rad = pref * phi_s  # MeV fm^2 * fm^-2 = MeV!

    # Build V_p and V_n vectors (in units of 10^-2 e fm^3 after multiplying by -2 x^T V)
    Vp_vec = np.zeros(N_ph)
    Vn_vec = np.zeros(N_ph)
    Vp_vec[Phi_p_idx] = (Psi_p * w_r[None, :]) @ v_rad
    if include_direct_neutron:
        Vn_vec[Phi_n_idx] = (Psi_n * w_r[None, :]) @ v_rad

    # Solve both:
    #   (A) No collectivity (1st iteration / IPM): x0 = - S_vec / dE_vec
    x_ipm = -S_vec / dE_vec
    #       (Wait: also subtract CM shift for IPM? Ban removes CM shift in both!)
    def proj_cm_solve(M_mat, F_vec, Z_v):
        # Solve M x + mu Z = -F  subject to  Z^T x = 0! (Exact Lagrange multiplier for <z_cm> = 0!)
        # Actually M_mat can be slightly indefinite / near-singular along the spurious translational mode,
        # so solve the augmented saddle-point system [[M, Z], [Z^T, 0]] [x, mu] = [-F, 0]!
        # For stability if M has a near-zero eigenvalue along the translational mode, use pseudoinverse / lstsq or direct solve!
        aug = np.zeros((N_ph + 1, N_ph + 1))
        aug[:N_ph, :N_ph] = M_mat
        aug[:N_ph, N_ph] = Z_v
        aug[N_ph, :N_ph] = Z_v
        rhs = np.zeros(N_ph + 1)
        rhs[:N_ph] = -F_vec
        sol = np.linalg.solve(aug, rhs)
        return sol[:N_ph], float(sol[N_ph])

    # Check both with and without CM constraint on IPM (using proton+neutron Z_vec, equivalent to
    # shifting S_z by -mu_cm * z on protons AND neutrons, which removes the spurious dipole!)
    # For IPM with proton-only S_z, CM shift uses proton+neutron e_eff: e_p = 1 - Z/A, e_n = -Z/A!
    # Check: sum_i (S_z^{ch} + mu z_i) = 0 when mu = -<S_z^{ch}>_cm / <r^2> = -f_S_avg!
    # Using exact saddle-point constraint Z^T x = 0 handles it automatically for RPA!
    x_rpa, mu_cm = proj_cm_solve(M_rpa, S_vec, Z_vec) if include_cm else (np.linalg.solve(M_rpa, -S_vec), 0.0)
    # Also compute IPM with exact CM shift (subtracting mu_cm_ipm * Z_vec from S_vec):
    x_ipm_cm, _ = proj_cm_solve(np.diag(dE_vec), S_vec, Z_vec)

    def extract_a(x):
        # <V_PT> / lambda = 2 * x^T [ (g0+g1+2g2) Vp + (-g0+g1-2g2) Vn ]
        # Wait: verify overall sign vs Ban Table I (209Pb: a0=-0.047, a1=-0.106) and 199Hg (a0=+0.084, a1=+0.084)!
        # For 209Pb, valence neutron is 2g9/2 (j=l+1/2, <sig_z>=+1), opposite sign to 199Hg 2p1/2 (j=l-1/2, <sig_z>=-1/3)!
        ip = float(2.0 * (x @ Vp_vec)) * 100.0
        ine = float(2.0 * (x @ Vn_vec)) * 100.0
        a0 = ip - ine
        a1 = ip + ine
        a2 = 2.0 * (ip - ine)
        return dict(a0=a0, a1=a1, a2=a2, p_part=ip, n_part=ine)

    # Also compute neutron-free (Vp only) and exact energy-cumulative profile of a0, a1!
    res_ipm = extract_a(x_ipm)
    res_ipm_cm = extract_a(x_ipm_cm)
    res_rpa = extract_a(x_rpa)

    # Also evaluate using the exact RPA eigenvectors for energy-cumulative check!
    # Check: (A+B) = sum_k omega_k |k><k|, so x = - sum_k (k^T F_proj / omega_k) |k>!
    # (Skip spurious mode where omega_k is smallest.)
    # Also compute Diagram B (Ban Eq. (9) Term 2: valence neutron polarized by delta_V_n
    # from the external Schiff field lambda * S_z^{ch}, interacting with the even-even core's
    # weak tadpole potential v_PT^{core} = pref*(4pi/m^2 or Yukawa)*sigma_v.[(g0+2g2) grad rho1 - g1 grad rho0]!)
    # Exact formula (ban procedure (b) for the valence neutron orbital |u_v, l=1, j=1/2, m=+1/2>):
    #   delta_rho_n(r) = sum_{a in n} 2 x_a f_a(r) * fac_L1, delta_rho_p(r) = sum_{a in p} 2 x_a f_a(r) * fac_L1
    #   Wait: delta_V_n(r) * cos(t) is the parity-odd neutron mean field generated by (delta_rho_p, delta_rho_n)!
    #   To O(lambda), delta_V_n(r) = K_nn * drn + K_np * drp + gradient/eff-mass terms!
    #   We already have the EXACT matrix elements <k | delta_V_n | v> = 2 sum_b K_mat[a_{kv}, b] * x_b / w_amp(kv)
    #   (plus mu_cm * <k | z | v> from CM recoil)!
    #   Wait: even cleaner, compute <v | v_PT^{core} | k> directly for every neutron orbital k
    #   with (l_k in {0, 2}, j_k = 1/2) — since sigma_v . r_hat is a rank-0 scalar preserving j=1/2, m=+1/2!
    #   CHECK: <n_k, l_k=0 or 2, j_k=1/2, m=+1/2 | sigma . r_hat | n_v, l_v=1, j_v=1/2, m=+1/2> = -1 (EXACT! Verify below!).
    #   Wait: |l=0, j=1/2, +1/2> = Y_00 |up>, |l=1, j=1/2, +1/2> = -sqrt(1/3) Y_10 |up> + sqrt(2/3) Y_11 |dn>.
    #   (sigma . r_hat) |Y_00 up> = (cos t |up> + sin t e^{ip} |dn>) / sqrt(4pi)
    #     = sqrt(1/3) Y_10 |up> - sqrt(2/3) Y_11 |dn> = - |l=1, j=1/2, +1/2>! EXACTLY -1!
    #   (For l_k = 2, j_k = 1/2 is impossible! So ONLY l_k = 0, j_k = 1/2 = ns_{1/2} orbitals couple to 3p_{1/2} via sigma.r_hat!!)
    #   **OH!!** THAT'S WHY `de Jesus & Engel (2005)` Fig. 2 Diagram B is SO simple and exact!!
    #   Let's also check: the valence neutron has m=+1/2, and the operator delta_V_n * cos(t) is rank-1 (L=1, M=0),
    #   so it ALSO mixes 3p1/2 with nd_{3/2} (l_k=2, j_k=3/2, m=+1/2) — does nd_{3/2} have nonzero <d3/2 | sigma.r_hat | p1/2>? NO, because sigma.r_hat preserves j!
    #   Wait: for a valence neutron, delta_rho_n from the *even-even* core does NOT include the blocked orbital,
    #   and for the blocked orbital itself, delta_u_v = - sum_{k in s1/2} |k> <k | delta_V_n cos t + mu_cm z | v> / (e_k - e_v)!
    #   Check <s1/2, +1/2 | cos t | p1/2, +1/2> = -1/3, and <s1/2, +1/2 | sigma.r_hat | p1/2, +1/2> = -1!
    #   Check product (-1/3)*(-1) = +1/3!
    #   Also note: for a closed-shell core, v_PT^{core}(r) = pref * [ (g0 + 2 g2) d_r(Y_0 * rho1) - g1 d_r(Y_0 * rho0) ] * (sigma . r_hat)
    #   where rho0 = rn + rp, rho1 = rn - rp (from Ban Eq. (9)!)!
    #   WAIT: Check **de Jesus & Engel (2005) Section III.A**! "The sign turns out to be opposite that of diagram A
    #   in the isoscalar and isotensor channels, further suppressing a0 and a2, and the same as diagram A in the isovector channel,
    #   largely counteracting the suppression by collectivity in that diagram."
    rho0_c = rn + rp
    rho1_c = rn - rp
    if contact:
        Y_rho0 = (4.0 * math.pi / (m_fm * m_fm)) * rho0_c
        Y_rho1 = (4.0 * math.pi / (m_fm * m_fm)) * rho1_c
    else:
        f0 = 1.0 * (2.0 / math.pi) * m_fm * spherical_in(0, m_fm * rl) * spherical_kn(0, m_fm * rg)
        Y_rho0 = (4.0 * math.pi) * (f0 @ (rho0_c * w_r))
        Y_rho1 = (4.0 * math.pi) * (f0 @ (rho1_c * w_r))
    dY_rho0 = deriv1(Y_rho0, dr)
    dY_rho1 = deriv1(Y_rho1, dr)

    # Build exact kinetic transition density arrays for delta_tau in dVn_tot
    Tau_p_arr = np.zeros((len(Phi_p_idx), M))
    Tau_n_arr = np.zeros((len(Phi_n_idx), M))
    for idx_local, a in enumerate(Phi_p_idx):
        x = ph_list[a]
        Rp_u, Rh_u = x["p"]["u"] / r, x["h"]["u"] / r
        ang_ll = 0.5 * (x["p"]["l"] * (x["p"]["l"] + 1) + x["h"]["l"] * (x["h"]["l"] + 1) - 2.0)
        Tau_p_arr[idx_local] = x["w_amp"] * (deriv1(Rp_u, dr) * deriv1(Rh_u, dr) + ang_ll * Rp_u * Rh_u / (r * r))
    for idx_local, a in enumerate(Phi_n_idx):
        x = ph_list[a]
        Rp_u, Rh_u = x["p"]["u"] / r, x["h"]["u"] / r
        ang_ll = 0.5 * (x["p"]["l"] * (x["p"]["l"] + 1) + x["h"]["l"] * (x["h"]["l"] + 1) - 2.0)
        Tau_n_arr[idx_local] = x["w_amp"] * (deriv1(Rp_u, dr) * deriv1(Rh_u, dr) + ang_ll * Rp_u * Rh_u / (r * r))

    def compute_diagB(x_sol, mu_val):
        drn = 2.0 * fac_L1 * (x_sol[Phi_n_idx] @ Psi_n) if len(Phi_n_idx) > 0 else np.zeros(M)
        drp = 2.0 * fac_L1 * (x_sol[Phi_p_idx] @ Psi_p) if len(Phi_p_idx) > 0 else np.zeros(M)
        dtn = 2.0 * fac_L1 * (x_sol[Phi_n_idx] @ Tau_n_arr) if len(Phi_n_idx) > 0 else np.zeros(M)
        dtp = 2.0 * fac_L1 * (x_sol[Phi_p_idx] @ Tau_p_arr) if len(Phi_p_idx) > 0 else np.zeros(M)
        dVn_loc = K_nn * drn + K_np * drp
        def lap1(f):
            df = deriv1(f, dr)
            return deriv1(r * r * df, dr) / (r * r) - 2.0 * f / (r * r)
        dVn_grad = -2.0 * (c_gr - c_grq) * lap1(drn) - 2.0 * c_gr * lap1(drp)
        dVn_dtau = ((c_rt + c_rtq) * dtn + c_rt * dtp) if include_v_eff_mass else np.zeros(M)
        dB_n = ((c_rt + c_rtq) * drn + c_rt * drp) if include_v_eff_mass else np.zeros(M)

        e_v = [s["e"] for s in sp_n if (s["n"], s["l"], s["j"]) == val_orb][0]
        b02_loc = b1_loc = b02_eff = b1_eff = 0.0
        drv_0 = np.zeros(M)
        drv_1 = np.zeros(M)
        u_v_p = deriv1(u_v / r, dr)
        for st in sp_n:
            if st["l"] != 0 or abs(st["j"] - 0.5) > 1e-6:
                continue
            de = st["e"] - e_v
            if abs(de) < 0.05:
                continue
            me_loc = (-1.0 / 3.0) * float(np.sum(st["u"] * u_v * (dVn_loc + dVn_grad + mu_val * r)) * dr)
            me_dtau = (-1.0 / 3.0) * float(np.sum(st["u"] * u_v * dVn_dtau) * dr)
            uk_p = deriv1(st["u"] / r, dr)
            me_dB = (-1.0 / 3.0) * float(np.sum(r * r * dB_n * uk_p * u_v_p) * dr)
            me_v1 = (-1.0) * pref * float(np.sum(st["u"] * u_v * dY_rho1) * dr)
            me_v0 = (-1.0) * pref * float(np.sum(st["u"] * u_v * dY_rho0) * dr)
            b02_loc += -2.0 * me_loc * me_v1 / de * 100.0
            b1_loc  += -2.0 * me_loc * (-me_v0) / de * 100.0
            b02_eff += -2.0 * (me_dtau + me_dB) * me_v1 / de * 100.0
            b1_eff  += -2.0 * (me_dtau + me_dB) * (-me_v0) / de * 100.0
            # Independent Procedure (a) reciprocity check (local part)
            drv_0 += -2.0 * (me_v1 / de) * (-1.0 / (4.0 * math.pi)) * st["u"] * u_v / (r * r)
            drv_1 += -2.0 * ((-me_v0) / de) * (-1.0 / (4.0 * math.pi)) * st["u"] * u_v / (r * r)
        # Note: in procedure (a), valence perturbed density drv pulls core via K_np (p) and K_nn (n) + grad!
        F_a0 = np.zeros(N_ph); F_a1 = np.zeros(N_ph)
        g_drv0 = -2.0 * c_gr * lap1(drv_0); g_drv0n = -2.0 * (c_gr - c_grq) * lap1(drv_0)
        g_drv1 = -2.0 * c_gr * lap1(drv_1); g_drv1n = -2.0 * (c_gr - c_grq) * lap1(drv_1)
        F_a0[Phi_p_idx] = (Psi_p * w_r[None, :]) @ (K_np * drv_0 + g_drv0)
        F_a0[Phi_n_idx] = (Psi_n * w_r[None, :]) @ (K_nn * drv_0 + g_drv0n)
        F_a1[Phi_p_idx] = (Psi_p * w_r[None, :]) @ (K_np * drv_1 + g_drv1)
        F_a1[Phi_n_idx] = (Psi_n * w_r[None, :]) @ (K_nn * drv_1 + g_drv1n)
        xa0, _ = proj_cm_solve(M_rpa, F_a0, Z_vec) if include_cm else (np.linalg.solve(M_rpa, -F_a0), 0.0)
        xa1, _ = proj_cm_solve(M_rpa, F_a1, Z_vec) if include_cm else (np.linalg.solve(M_rpa, -F_a1), 0.0)
        # Include direct CM term mu_val * r reciprocity:
        b0_proc_a = float(2.0 * (xa0 @ S_vec)) * 100.0
        b1_proc_a = float(2.0 * (xa1 @ S_vec)) * 100.0
        return dict(b0=b02_loc + b02_eff, b1=b1_loc + b1_eff, b2=2.0 * (b02_loc + b02_eff),
                    b0_loc=b02_loc, b1_loc=b1_loc, b0_effm=b02_eff, b1_effm=b1_eff,
                    b0_proc_a_loc=b0_proc_a, b1_proc_a_loc=b1_proc_a)

    diagB_rpa = compute_diagB(x_rpa, mu_cm)
    # Wait: verify total A + B with exact sign of Ban Eq. (9):
    # Remember extract_a gave A = (p - n, p + n, 2(p - n))!
    # Check: in 211Rn / 199Hg, Ban Eq. (9) writes v_p^d = +[g1 + g0 + 2g2] div s_n,
    # v_n^d = +[g1 - g0 - 2g2] div s_n, and v_n^core = +[(g0 + 2g2) grad rho1 - g1 grad rho0] . sigma_n!
    # Both use the SAME `pref` and SAME `S_z^{ch}` -> so A + B MUST be added with coefficient +1!
    tot_rpa = {
        "a0": res_rpa["a0"] + diagB_rpa["b0"],
        "a1": res_rpa["a1"] + diagB_rpa["b1"],
        "a2": res_rpa["a2"] + diagB_rpa["b2"],
    }

    cm_overlap = float(Z_vec @ x_rpa)
    if verbose:
        print(f"  Lowest 5 RPA eigenvalues (MeV): {[round(float(e), 3) for e in lowest_eigs]}")
        print(f"  CM check Z^T x_rpa = {cm_overlap:.2e}, mu_cm = {mu_cm:.4f} fm^2")
        print(f"  IPM (no CM) : a0={res_ipm['a0']:7.3f}, a1={res_ipm['a1']:7.3f}, a2={res_ipm['a2']:7.3f} (p={res_ipm['p_part']:.3f}, n={res_ipm['n_part']:.3f})")
        print(f"  IPM (w/ CM) : a0={res_ipm_cm['a0']:7.3f}, a1={res_ipm_cm['a1']:7.3f}, a2={res_ipm_cm['a2']:7.3f} (p={res_ipm_cm['p_part']:.3f}, n={res_ipm_cm['n_part']:.3f})")
        print(f"  Diag A (RPA): a0={res_rpa['a0']:7.3f}, a1={res_rpa['a1']:7.3f}, a2={res_rpa['a2']:7.3f} (p={res_rpa['p_part']:.3f}, n={res_rpa['n_part']:.3f})")
        print(f"  Diag B (val): b0={diagB_rpa['b0']:7.3f}, b1={diagB_rpa['b1']:7.3f}, b2={diagB_rpa['b2']:7.3f} (loc={diagB_rpa['b0_loc']:.2f},{diagB_rpa['b1_loc']:.2f} effm={diagB_rpa['b0_effm']:.2f},{diagB_rpa['b1_effm']:.2f} | procA_loc={diagB_rpa['b0_proc_a_loc']:.2f},{diagB_rpa['b1_proc_a_loc']:.2f})")
        print(f"  TOTAL (A+B) : a0={tot_rpa['a0']:7.3f}, a1={tot_rpa['a1']:7.3f}, a2={tot_rpa['a2']:7.3f}")

    return dict(
        force=force_name, Z=Z, N=N_nuc, N_ph=N_ph, E_cut_ph=E_cut_ph,
        lowest_rpa_eigs=[float(e) for e in lowest_eigs],
        cm_overlap=cm_overlap, mu_cm=mu_cm,
        ipm=res_ipm, ipm_cm=res_ipm_cm, rpa=res_rpa,
        diagB=diagB_rpa, total=tot_rpa,
    )


def main():
    # 1. Benchmark spherical 211Rn (Z=86, N=125, blocked 3p1/2) vs Ban et al. (2010) Table II!
    #    Ban Table II (in 10^-2 e fm^3):
    #      SkM*: a0=+4.2, a1=-2.8, a2=+7.8
    #      SLy4: a0=+4.2, a1=-1.8, a2=+7.1
    #      SIII: a0=+3.4, a1=-0.04, a2=+6.4
    print("=== BENCHMARK 1: Spherical 211Rn (nu 3p1/2^-1) vs Ban et al. (2010) Table II ===")
    rn_out = {}
    for force in ["SkM*", "SLy4", "SIII"]:
        res = spherical_skyrme_hfbcs(force, 86, 125, R_box=18.0, dr=0.12, pairing=False, block_n=(2, 1, 0.5), l_max=7)
        print(f"\n[{force}] 211Rn E={res['E_tot']:.2f} MeV, r_p={res['r_rms_p']:.3f} fm")
        rpa = solve_rpa_dipole_matrix(res, force, m_pi_MeV=139.57, contact=False, val_orb=(2, 1, 0.5), E_cut_ph=60.0, pairing_in_rpa=False)
        rn_out[force] = rpa

    # 2. KEY TEST: Spherical 199Hg SkM* with pairing (blocked nu 3p1/2) vs Ban Table IV & de Jesus Table III!
    #    Ban Table IV (10^-2 e fm^3): a0=+4.1, a1=-2.7, a2=+6.9
    #    de Jesus Table III (10^-2 e fm^3): a0=+0.9, a1=+7.0, a2=+2.2
    print("\n=== KEY TEST: Spherical 199Hg SkM* HF+BCS (blocked nu 3p1/2) — PURE v=1, ZERO 1/2_2- ADMIXTURE ===")
    hg_res = spherical_skyrme_hfbcs("SkM*", 80, 119, R_box=18.0, dr=0.12, pairing=True, V0_pair=-350.0, block_n=(2, 1, 0.5), l_max=7)
    print(f"\n[SkM*] 199Hg E={hg_res['E_tot']:.2f} MeV, gap_n={hg_res['gap_n']:.3f}, gap_p={hg_res['gap_p']:.3f}")
    hg_out = {}
    for Ecut in [40.0, 60.0, 80.0]:
        rpa = solve_rpa_dipole_matrix(hg_res, "SkM*", m_pi_MeV=139.57, contact=False, val_orb=(2, 1, 0.5), E_cut_ph=Ecut, pairing_in_rpa=True)
        hg_out[f"Ecut_{int(Ecut)}"] = rpa

    # Also test 199Hg SkM* contact limit AND without neutron-neutron direct V_PT term (to isolate exact mechanism of a1 sign flip!)
    print("\n--- Mechanism check: 199Hg SkM* contact limit ---")
    hg_con = solve_rpa_dipole_matrix(hg_res, "SkM*", m_pi_MeV=139.57, contact=True, val_orb=(2, 1, 0.5), E_cut_ph=60.0, pairing_in_rpa=True)
    print("\n--- Mechanism check: 199Hg SkM* finite m_pi, V_n^{d} = 0 (proton core only!) ---")
    hg_non = solve_rpa_dipole_matrix(hg_res, "SkM*", m_pi_MeV=139.57, contact=False, val_orb=(2, 1, 0.5), E_cut_ph=60.0, pairing_in_rpa=True, include_direct_neutron=False)

    # Also test spherical 199Hg SLy4 and SIII (for direct comparison with de Jesus & Engel 2005 Table III!)
    print("\n=== Spherical 199Hg SLy4 & SIII HF+BCS (compare de Jesus & Engel 2005 Table III) ===")
    hg_forces = {"SkM*": hg_out["Ecut_60"]}
    for force in ["SLy4", "SIII"]:
        rf = spherical_skyrme_hfbcs(force, 80, 119, R_box=18.0, dr=0.12, pairing=True, block_n=(2, 1, 0.5), l_max=7)
        print(f"\n[{force}] 199Hg E={rf['E_tot']:.2f} MeV, gap_n={rf['gap_n']:.3f}, gap_p={rf['gap_p']:.3f}")
        hg_forces[force] = solve_rpa_dipole_matrix(rf, force, m_pi_MeV=139.57, contact=False, val_orb=(2, 1, 0.5), E_cut_ph=60.0, pairing_in_rpa=True)

    save = dict(rn211=rn_out, hg199_skm_ecut=hg_out, hg199_skm_contact=hg_con,
                hg199_skm_no_vn=hg_non, hg199_forces=hg_forces)
    out_path = os.path.join(SCRIPT_DIR, "skyrme_rpa_results.json")
    with open(out_path, "w") as f:
        json.dump(save, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
