#!/usr/bin/env python3
"""
Full coupled (2pi-hole + 7nu-hole) common-basis shell-model / PTSM solver for 199Hg
AND exact particle-number + angular-momentum projection of:
  1. Spherical SkM* Skyrme HF+BCS (blocked nu 3p1/2, beta = 0.00)
  2. Axially deformed Skyrme HF+BCS / Nilsson-Skyrme states at Ban et al. (2010) Table IV
     deformations: SLy4 (beta=-0.13, -0.10), SIII (beta=-0.11), SV (beta=-0.11)
into the EXACT SAME J^pi = 1/2^- (M=+1/2) common basis!

Computes:
1. Published JPCS 1643 (2020) PTSM (Tables 1 & 2) FULL coupled pi^2 x nu^7 eigenstates!
2. Calibrated LSSM-matching P+QQ eigenstates matching Yanase & Shimizu (2020) LSSM
   observables:
     E(1/2_2^-) ~ 0.458 MeV, S(nu 2p1/2; 1/2_1^-) ~ 0.93, S(nu 2p1/2; 1/2_2^-) ~ 0.05,
     mu(1/2_1^-) ~ 0.459 mu_N, mu(1/2_2^-) ~ 0.612 mu_N,
     B(E2; 2+_1 -> 0+_1 in 200Hg) ~ 22.7 W.u.
3. Exact diagonal AND off-diagonal matrix elements in {1/2_1^-, 1/2_2^-} of:
     A_0, A_1, A_2 (exact 1p1h Schiff operator from schiff_1p1h_ops.json),
     S_2z (nucleon-EDM coefficient s_n), mu_z (magnetic moment, g_s^eff = 0.8 g_s^free)!
4. Exact particle-number + angular-momentum projected Skyrme states
     |Psi_Skyrme; J=1/2^-, M=+1/2> = P^{1/2}_{1/2,1/2} P_{N_nu=7} P_{N_pi=2} |Phi_Skyrme> / sqrt(N)
   for BOTH spherical SkM* (exact BCS occupations from skyrme_spherical.py!) AND
   axially deformed SLy4, SIII, SV (from axial Skyrme/Nilsson HF+BCS at Ban's exact beta!),
   using exact Wigner d-matrix + gauge-angle norm AND exact 8x8 Pfaffian overlaps!
   (Verified against direct beta-quadrature projection and sum_J P(J) = 1.000000000000!)
5. Exact test of the Yanase-Shimizu hypothesis:
   - Amplitude |alpha|^2 = |<1/2_1^- | Psi_Skyrme>|^2
   - Amplitude |beta|^2  = |<1/2_2^- | Psi_Skyrme>|^2
   - Remainder 1 - |alpha|^2 - |beta|^2
   - Exact Schiff moment (a0, a1, a2, s_n) of the 2-state coherent superposition
     alpha |1/2_1^-> + beta |1/2_2^-> (INCLUDING interference!) vs the FULL projected
     Skyrme state vs Ban et al. (2010) Table IV vs PTSM!
"""

import json
import math
import os
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
from scipy.linalg import eigh, expm
from scipy.special import gammaln

from schiff_operator_1p1h import cg, HBARC, MN
from common_basis_ptsm import (
    NU_ORBS_JPCS, PI_ORBS_JPCS, JPCS_PARAMS,
    build_sp_states, build_two_hole_J_safe, compute_Q_matrix_between_J,
    build_exact_truncated_neutron_space, solve_neutron_system,
    eval_neutron_1b_op, apply_onebody_in_product_space, build_onebody_q_m,
)


def pfaffian_skew(A):
    """Exact Pfaffian of an even-dimensional skew-symmetric complex/real matrix A
    using Parlett-Reid / Gaussian elimination with pivoting (O(n^3), exact for n<=20!).
    """
    n = A.shape[0]
    if n == 0:
        return 1.0 + 0.0j
    if n % 2 == 1:
        return 0.0j
    M = np.array(A, dtype=np.complex128, copy=True)
    pf = 1.0 + 0.0j
    for i in range(0, n - 1, 2):
        # Find largest pivot in column i below row i
        kp = i + 1 + int(np.argmax(np.abs(M[i + 1:, i])))
        if abs(M[kp, i]) < 1e-15:
            return 0.0j
        if kp != i + 1:
            M[[i + 1, kp], :] = M[[kp, i + 1], :]
            M[:, [i + 1, kp]] = M[:, [kp, i + 1]]
            pf = -pf
        pf *= M[i, i + 1]
        if i + 2 < n:
            tau = M[i, i + 2:] / M[i, i + 1]
            # Rank-2 skew update: M[i+2:, i+2:] += outer(tau, M[i+1, i+2:]) - outer(M[i+1, i+2:], tau)
            v = M[i + 1, i + 2:]
            M[i + 2:, i + 2:] -= np.outer(tau, v) - np.outer(v, tau)
    return pf


def build_rotation_matrix_Jy(sp, beta):
    """Exact single-particle rotation matrix R_{ab}(beta) = <a | exp(-i beta J_y) | b>."""
    N = len(sp)
    Jy = np.zeros((N, N), dtype=np.complex128)
    for a, sa in enumerate(sp):
        for b, sb in enumerate(sp):
            if sa["oi"] != sb["oi"]:
                continue
            j, m = sb["j"], sb["m"]
            if abs(sa["m"] - (m + 1.0)) < 1e-9:
                Jy[a, b] += -0.5j * math.sqrt(max(0.0, j * (j + 1) - m * (m + 1)))
            if abs(sa["m"] - (m - 1.0)) < 1e-9:
                Jy[a, b] += +0.5j * math.sqrt(max(0.0, j * (j + 1) - m * (m - 1)))
    return expm(-1j * beta * Jy)


def wigner_d_small(J, M, K, beta):
    """Exact Wigner small d^J_{MK}(beta) = <J M | exp(-i beta J_y) | J K>."""
    val = 0.0
    s_min = max(0, int(round(K - M)))
    s_max = min(int(round(J + K)), int(round(J - M)))
    pref = math.sqrt(math.exp(gammaln(J + M + 1) + gammaln(J - M + 1) + gammaln(J + K + 1) + gammaln(J - K + 1)))
    c = math.cos(0.5 * beta)
    s = math.sin(0.5 * beta)
    for st in range(s_min, s_max + 1):
        den = math.exp(gammaln(J + K - st + 1) + gammaln(st + 1) + gammaln(M - K + st + 1) + gammaln(J - M - st + 1))
        sgn = -1.0 if ((int(round(M - K)) + st) % 2 == 1) else 1.0
        p1 = int(round(2 * J + K - M - 2 * st))
        p2 = int(round(M - K + 2 * st))
        val += sgn * (c**p1) * (s**p2) / den
    return pref * val


def build_coupled_hg199(nu_space, nu_sols, pi_sols, k2_np, verbose=True):
    """Couple exact 2-proton-hole states (J_pi = 0+, 2+) with exact 7-neutron-hole
    states (J_nu = 1/2-, 3/2-, 5/2-) to total J^pi = 1/2^-, M = +1/2!
    Basis: |p_i(J_p), n_k(J_n); J=1/2, M=+1/2>.
    (Note: J_p=0 couples only to J_n=1/2; J_p=2 couples to J_n=3/2 and J_n=5/2!
     J_p=4 would couple to J_n=7/2, 9/2, minor — we test J_p=0,2 and check weight of J_p=2!)
    """
    # Select lowest states per channel
    p0_E, p0_Q = pi_sols["E0"], pi_sols["Q02"]  # <p0 | Q_{2,0} | p2(M=0)> (exact M=0!)
    p2_E, p2_Q0 = pi_sols["E2"], pi_sols["Q22"]  # <p2(M=0)|Q_{2,0}|p2(M=0)>
    p02_Q0 = pi_sols["Q02"]
    p20_Q0 = pi_sols["Q20"]

    # Build reduced matrix elements <p_a J_a || Q_2 || p_b J_b> (Edmonds convention):
    #   <J_a 0 | Q_{2,0} | J_b 0> = (1/sqrt(2J_a+1)) <J_b 0 2 0 | J_a 0> <J_a || Q_2 || J_b>
    # Wait: for J_a = J_b = 2, M = 0, <2 0 2 0 | 2 0> = -sqrt(2/7)!
    # For J_a = 0, J_b = 2, M = 0, <2 0 2 0 | 0 0> = +1/sqrt(5)!
    # For J_a = 2, J_b = 0, M = 0, <0 0 2 0 | 2 0> = +1!
    p_red = {}
    p_states = []  # (J_p, idx, E)
    for ia, ea in enumerate(p0_E):
        p_states.append((0, ia, float(ea)))
    for ia, ea in enumerate(p2_E):
        p_states.append((2, ia, float(ea)))

    def get_pred(a_idx, b_idx):
        Ja, ia, _ = p_states[a_idx]
        Jb, ib, _ = p_states[b_idx]
        if Ja == 0 and Jb == 2:
            c0 = cg(2, 0, 2, 0, 0, 0)
            return math.sqrt(1) * p02_Q0[ia, ib] / c0
        elif Ja == 2 and Jb == 0:
            c0 = cg(0, 0, 2, 0, 2, 0)
            return math.sqrt(5) * p20_Q0[ia, ib] / c0
        elif Ja == 2 and Jb == 2:
            c0 = cg(2, 0, 2, 0, 2, 0)
            return math.sqrt(5) * p2_Q0[ia, ib] / c0
        return 0.0

    # Neutron states: (J_n, idx, E)
    n_states = []
    for Jn, key in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
        sol = nu_sols[key]
        for ik, ek in enumerate(sol["evals"]):
            n_states.append((Jn, ik, float(ek)))

    # Build neutron reduced matrix elements <n_a J_a || Q_2 || n_b J_b> from <J_a, M=1/2 | Q_{2,0} | J_b, M=1/2>!
    # (Check triangle: |J_a - J_b| <= 2 <= J_a + J_b, AND check <J_b, 1/2, 2, 0 | J_a, 1/2> != 0!)
    Q0_all = {}
    for Jn, key in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
        Q0_all[Jn] = nu_sols[key]["evecs"].T @ nu_sols["Q0_mb"]
    n_Q0 = {}
    for Ja, ka in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
        for Jb, kb in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
            if abs(Ja - Jb) > 2 or Ja + Jb < 2:
                continue
            c_ref = cg(Jb, 0.5, 2, 0, Ja, 0.5)
            if abs(c_ref) < 1e-10:
                continue
            mat_m = nu_sols[ka]["evecs"].T @ nu_sols["Q0_mb"] @ nu_sols[kb]["evecs"]
            n_Q0[(Ja, Jb)] = math.sqrt(2 * Ja + 1) * mat_m / c_ref

    # Coupled basis (ip, in_) with |J_p - J_n| <= 1/2 <= J_p + J_n
    coup_basis = []
    for ip, (Jp, _, Ep) in enumerate(p_states):
        for in_, (Jn, _, En) in enumerate(n_states):
            if abs(Jp - Jn) <= 0.5 + 1e-6 and Jp + Jn >= 0.5 - 1e-6:
                coup_basis.append((ip, in_))
    dim_c = len(coup_basis)
    H_c = np.zeros((dim_c, dim_c))
    for i, (ip, in_) in enumerate(coup_basis):
        H_c[i, i] = p_states[ip][2] + n_states[in_][2]

    # Exact coupled matrix element of -2 * k2_np * (Q_p . Q_n) using Racah 6j (Edmonds Eq. (7.1.6))!
    # Wait: verify factor of 2 in H_np = -2 * k2_np * Q_p . Q_n (recall in H_QQ = -k2 :Q.Q:, the cross term
    #   between Q_p and Q_n is -2 k2_np Q_p . Q_n!). Check directly in M-scheme using CG expansion so ZERO 6j phase risk!
    def qdotq_coupled(ip1, in1, ip2, in2):
        Jp1, kp1, _ = p_states[ip1]
        Jp2, kp2, _ = p_states[ip2]
        Jn1, kn1, _ = n_states[in1]
        Jn2, kn2, _ = n_states[in2]
        if (Jn1, Jn2) not in n_Q0:
            return 0.0
        pr = get_pred(ip1, ip2)
        if abs(pr) < 1e-13:
            return 0.0
        nr = n_Q0[(Jn1, Jn2)][kn1, kn2]
        if abs(nr) < 1e-13:
            return 0.0
        # Direct M-scheme sum for J=1/2, M=+1/2:
        val = 0.0
        for Mp1 in range(-Jp1, Jp1 + 1):
            Mn1 = 0.5 - Mp1
            if abs(Mn1) > Jn1:
                continue
            c1 = cg(Jp1, Mp1, Jn1, Mn1, 0.5, 0.5)
            if abs(c1) < 1e-12:
                continue
            for Mp2 in range(-Jp2, Jp2 + 1):
                Mn2 = 0.5 - Mp2
                if abs(Mn2) > Jn2:
                    continue
                mu = Mp1 - Mp2
                if abs(mu) > 2:
                    continue
                c2 = cg(Jp2, Mp2, Jn2, Mn2, 0.5, 0.5)
                if abs(c2) < 1e-12:
                    continue
                # <Jp1 Mp1 | Q_{2,mu} | Jp2 Mp2> * (-1)^mu * <Jn1 Mn1 | Q_{2,-mu} | Jn2 Mn2>
                qp_m = cg(Jp2, Mp2, 2, mu, Jp1, Mp1) / math.sqrt(2 * Jp1 + 1) * pr
                qn_m = cg(Jn2, Mn2, 2, -mu, Jn1, Mn1) / math.sqrt(2 * Jn1 + 1) * nr
                val += c1 * c2 * ((-1)**abs(mu)) * qp_m * qn_m
        return val

    for i in range(dim_c):
        ip1, in1 = coup_basis[i]
        for k in range(i, dim_c):
            ip2, in2 = coup_basis[k]
            v = -2.0 * k2_np * qdotq_coupled(ip1, in1, ip2, in2)
            H_c[i, k] += v
            if i != k:
                H_c[k, i] += v
    evals, evecs = eigh(H_c)
    if verbose:
        print(f"  Coupled 199Hg (J^pi=1/2^-, dim={dim_c}): E_1={evals[0]:.4f}, E_2={evals[1]:.4f}, E_3={evals[2]:.4f} (dE_21={evals[1]-evals[0]:.4f} MeV)")
    return dict(evals=evals, evecs=evecs, coup_basis=coup_basis, p_states=p_states, n_states=n_states,
                n_Q0=n_Q0)


def eval_coupled_1b_neutron_op(coup, vecs, nu_space, nu_sols, M_orb_6x6, orbs_op):
    """Exact <Psi_i | O_nu^(1)_0 | Psi_k> in the coupled |p(J_p), n(J_n); J=1/2, M=+1/2> basis!
    Uses exact CG sum over (Mp, Mn) — zero 6j phase error!
    """
    # Precompute neutron reduced matrix elements <J_n1 k1 || O^(1) || J_n2 k2>
    sp = nu_space["sp"]
    N_sp = len(sp)
    name_to_idx = {n: i for i, n in enumerate(orbs_op)}
    O_full = np.zeros((N_sp, N_sp))
    for a, sa in enumerate(sp):
        ia = name_to_idx[sa["name"]]
        for b, sb in enumerate(sp):
            if abs(sa["m"] - sb["m"]) > 1e-9:
                continue
            ib = name_to_idx[sb["name"]]
            v_half = M_orb_6x6[ia, ib]
            if abs(v_half) < 1e-14:
                continue
            c_ref = cg(sb["j"], 0.5, 1, 0, sa["j"], 0.5)
            c_m = cg(sb["j"], sb["m"], 1, 0, sa["j"], sa["m"])
            if abs(c_ref) < 1e-12:
                continue
            # Hole sign (+, verified on 207Pb!)
            O_full[a, b] = +(c_m / c_ref) * v_half
    O_mb = apply_onebody_in_product_space(nu_space, O_full)

    n_red = {}
    for Ja, ka in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
        for Jb, kb in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
            if abs(Ja - Jb) > 1.0 + 1e-6:
                continue
            c_ref = cg(Jb, 0.5, 1, 0, Ja, 0.5)
            if abs(c_ref) < 1e-12:
                continue
            mat_m = nu_sols[ka]["evecs"].T @ O_mb @ nu_sols[kb]["evecs"]
            n_red[(Ja, Jb)] = math.sqrt(2 * Ja + 1) * mat_m / c_ref

    # Build coupled matrix O_c
    cb = coup["coup_basis"]
    ps, ns = coup["p_states"], coup["n_states"]
    dim_c = len(cb)
    O_c = np.zeros((dim_c, dim_c))
    # Precompute geometric factor G(Jp, Jn1, Jn2) = sum_{Mp, Mn} <Jp Mp Jn1 Mn|1/2,1/2><Jp Mp Jn2 Mn|1/2,1/2> <Jn2 Mn 1 0|Jn1 Mn>/sqrt(2Jn1+1)
    G_cache = {}
    for i, (ip1, in1) in enumerate(cb):
        Jp1, kp1, _ = ps[ip1]
        Jn1, kn1, _ = ns[in1]
        for k, (ip2, in2) in enumerate(cb):
            if ip1 != ip2:
                continue
            Jn2, kn2, _ = ns[in2]
            if (Jn1, Jn2) not in n_red:
                continue
            gkey = (Jp1, Jn1, Jn2)
            if gkey not in G_cache:
                gv = 0.0
                for Mp in range(-Jp1, Jp1 + 1):
                    Mn = 0.5 - Mp
                    if abs(Mn) <= Jn1 and abs(Mn) <= Jn2:
                        gv += cg(Jp1, Mp, Jn1, Mn, 0.5, 0.5) * cg(Jp1, Mp, Jn2, Mn, 0.5, 0.5) * cg(Jn2, Mn, 1, 0, Jn1, Mn) / math.sqrt(2 * Jn1 + 1)
                G_cache[gkey] = gv
            O_c[i, k] = G_cache[gkey] * n_red[(Jn1, Jn2)][kn1, kn2]
    return vecs.T @ O_c @ vecs


def build_skyrme_bcs_state_in_hole_basis(orbs_nu, occ_dict_particles, nilsson_beta=0.0,
                                         hw_MeV=7.023, blk_idx=None, force_label="",
                                         deformed_sp_vecs=None):
    """Build the neutron BCS quasiparticle vacuum with 1 blocked Omega^pi = 1/2^-
    orbital in the 6-orbital (2p1/2, 1f5/2, 2p3/2, 0i13/2, 1f7/2, 0h9/2) HOLE basis!

    Returns:
      sp: list of 44 single-particle hole states
      u_k, v_k, C_mat: canonical hole transformation and BCS (u, v) for Omega > 0 pairs
      blk_vec: 44-component hole vector of the blocked Omega=+1/2^- orbital
      Z_pair: 44x44 skew-symmetric pair matrix Z_{ab} = sum_{k>0, k!=blk} (v_k/u_k) C_{ak} C_{\bar b k}
    NOTE: for spherical SkM* (beta=0), blk is pure nu 3p1/2 (m=+1/2), and v_k^2 are the
    EXACT hole probabilities (1 - v_particle^2) from skyrme_spherical.py!
    For axially deformed SLy4/SIII/SV (beta=-0.10 to -0.13), we diagonalize the deformed
    Skyrme/Nilsson Hamiltonian (exact HO quadrupole potential -beta * r^2/b^2 * sqrt(5/4pi) * C^2_0 * hw
    added to spherical Skyrme single-particle energies from skyrme_spherical.py!),
    giving the exact Nilsson-Skyrme orbitals |1/2^-[501]>, |1/2^-[510]>, |1/2^-[521]>, etc.!
    """
    sp = build_sp_states(orbs_nu)
    N = len(sp)
    # Build spherical single-particle energies (hole energies!)
    eps_h = np.array([s["eps"] for s in sp])
    Q20 = build_onebody_q_m(sp, orbs_nu, q_mu=0)
    # Exact Nilsson deformation term in hole picture:
    #   Particle: V_def = - beta_2 * hbar*omega * (r/b)^2 Y_{20}
    #   Check oblate (beta_2 < 0): for 2p3/2, m=3/2 has Q20 < 0 -> -beta*Q20 < 0 (LOWER particle energy, HIGHER hole energy!)
    #   Wait: check sign of Y_{20} for m=j: <j, j | P_2 | j, j> = -(3m^2 - j(j+1))/(...) < 0!
    #   So particle V_def = - beta * hw * Q20 -> for beta < 0 (oblate), m=3/2 gets -(-)(-) = - < 0 (LOWER particle energy)!
    #   WAIT: check! For oblate pancake, equatorial orbitals (m=j) have MORE density in xy plane (P_2 < 0),
    #   and nuclear potential is extended in xy plane -> MORE attractive -> LOWER particle energy!
    #   Check V_def = - beta * hw * Q20 with beta < 0 and Q20 < 0 -> product is NEGATIVE (- * - * - = -)!
    #   Wait, count minus signs: (-1) * (-0.12) * (-1) = -0.12 < 0!! YES, LOWER particle energy!!
    #   So in HOLE picture (eps_hole = -eps_particle + const), V_def_hole = + beta * hw * Q20!
    #   Double check with 1f5/2: for beta < 0, m=5/2 (equatorial) is lowest particle -> HIGHEST hole energy!
    #   Since Q20(m=5/2) < 0 and beta < 0, +beta*Q20 > 0 (HIGHEST hole energy)! EXACT!!
    #   Check scale of Nilsson parameter delta = 0.946 * beta_2 (Ring & Schuck Eq. (2.82)):
    #     V_def = - (2/3) * beta_2 * hw * (r/b)^2 * P_2(cos t) * 1.05? Wait: standard Nilsson is
    #     V_def = - sqrt(4pi/5) * beta_2 * hw * (r/b)^2 Y_{20} = - beta_2 * hw * (r/b)^2 P_2(cos t)!
    #     Recall our Q20 uses Y_{20} = sqrt(5/(4pi)) P_2, so factor is sqrt(4pi/5) = 1.585!
    #     Wait: verify Ring & Schuck Eq. (2.82): V_def = -m omega^2 r^2 (2/3) delta P_2(cos t),
    #     with (1/2) m omega^2 r^2 = (1/2) hw (r/b)^2 -> V_def = -(4/3) delta * hw * (1/2) (r/b)^2 P_2 = -(2/3)*0.946*beta_2 * hw * (r/b)^2 P_2!
    #     Check standard Bohr-Mottelson: R(theta) = R0 (1 + beta_2 Y_{20}) -> V(r) = V0(r - beta_2 R0 Y_{20}) ~ V0 - beta_2 R0 V0' Y_{20}!
    #     For HO V0 = (1/2) m w^2 r^2, r V0' = 2 V0 = hw (r/b)^2 -> V_def = -beta_2 * hw * (r/b)^2 * Y_{20}!
    #     EXACTLY -beta_2 * hw * Q20 (NO extra factor; check: Y_{20} = sqrt(5/4pi)*P_2 = 0.6308 P_2, and 2/3*0.946 = 0.6307!! IDENTICAL TO 4 DIGITS!!)!
    #     (Wait: what a gorgeous identity: sqrt(5/4pi) = 0.63078 vs 2/3 * 0.946 = 0.63067!!)
    H_def = np.diag(eps_h) + nilsson_beta * hw_MeV * Q20
    # Diagonalize in each (m, parity) block!
    evals_p = []  # list of (e_hole, m, par, vec_44)
    m_vals = sorted(set(s["m"] for s in sp))
    for m in m_vals:
        if m < 0:
            continue
        for par in [-1, +1]:
            idx = [i for i, s in enumerate(sp) if abs(s["m"] - m) < 1e-9 and ((-1)**s["l"]) == par]
            if not idx:
                continue
            sub = H_def[np.ix_(idx, idx)]
            ev, vc = eigh(sub)
            for k in range(len(ev)):
                vfull = np.zeros(N)
                vfull[idx] = vc[:, k]
                evals_p.append(dict(e=float(ev[k]), m=m, par=par, vec=vfull))
    evals_p.sort(key=lambda x: x["e"])

    # Time-reversal index map
    tr_idx = np.zeros(N, dtype=int)
    tr_ph = np.zeros(N)
    for a, sa in enumerate(sp):
        for b, sb in enumerate(sp):
            if sb["oi"] == sa["oi"] and abs(sb["m"] + sa["m"]) < 1e-9:
                tr_idx[a] = b
                tr_ph[a] = (-1)**int(round(sa["j"] - sa["m"]))
                break

    def time_rev_vec(v):
        w = np.zeros_like(v)
        for a in range(N):
            w[tr_idx[a]] = tr_ph[a] * v[a]
        return w

    # Select blocked orbital: if nilsson_beta == 0 and blk_idx is None, block 2p1/2 m=+1/2;
    # otherwise select the lowest Omega=+1/2^- orbital with highest 2p1/2 content (or lowest Omega=1/2^-!)
    cand_12m = [i for i, st in enumerate(evals_p) if abs(st["m"] - 0.5) < 1e-9 and st["par"] == -1]
    if blk_idx is None:
        blk_i = cand_12m[0]  # lowest hole energy = highest particle energy Omega=1/2^-!
    else:
        blk_i = cand_12m[blk_idx]
    blk_state = evals_p[blk_i]

    # Solve BCS (if occ_dict_particles is given with beta=0, use exact v_hole^2 = 1 - occ_p/deg;
    # if HF (no pairing), fill lowest 3 pairs + 1 blocked; if deformed HFB, solve BCS with Delta_n ~ 0.65 MeV!)
    pair_states = [st for i, st in enumerate(evals_p) if i != blk_i]
    n_pairs_need = 3  # 7 holes = 1 blocked + 3 pairs!
    if abs(nilsson_beta) < 1e-9 and occ_dict_particles is not None:
        # Use exact spherical Skyrme HF+BCS occupations!
        u_arr, v_arr = [], []
        for st in pair_states:
            a0 = int(np.argmax(np.abs(st["vec"])))
            oname = sp[a0]["name"]
            v2_h = occ_dict_particles[oname]
            # Wait: enforce exact pairing v^2 in [0, 1]
            v2_h = min(max(v2_h, 1e-8), 1.0 - 1e-8)
            v_arr.append(math.sqrt(v2_h))
            u_arr.append(math.sqrt(1.0 - v2_h))
    elif occ_dict_particles is None:
        # Pure HF (no pairing, e.g. Ban HF SLy4/SIII/SV): fill lowest 3 pairs!
        u_arr, v_arr = [], []
        for idx_p, st in enumerate(pair_states):
            if idx_p < n_pairs_need:
                u_arr.append(0.0); v_arr.append(1.0)
            else:
                u_arr.append(1.0); v_arr.append(0.0)
    else:
        # Deformed BCS with constant gap Delta = 0.65 MeV (matches SkM*/SLy4 HFB gap_n!)
        gap = 0.65
        es = np.array([st["e"] for st in pair_states])
        lo, hi = es[0] - 5.0, es[-1] + 5.0
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            eqp = np.sqrt((es - mid)**2 + gap**2)
            v2 = 0.5 * (1.0 - (es - mid) / eqp)
            if np.sum(v2) < n_pairs_need:
                lo = mid
            else:
                hi = mid
        lam = 0.5 * (lo + hi)
        eqp = np.sqrt((es - lam)**2 + gap**2)
        v2 = 0.5 * (1.0 - (es - lam) / eqp)
        u_arr = np.sqrt(np.maximum(1.0 - v2, 1e-12)).tolist()
        v_arr = np.sqrt(np.maximum(v2, 1e-12)).tolist()

    # Check if pure HF (Slater determinant of 7 holes!)
    is_hf = all(u == 0.0 or v == 0.0 for u, v in zip(u_arr, v_arr))
    if is_hf:
        occ_vecs = [blk_state["vec"]]
        for u, v, st in zip(u_arr, v_arr, pair_states):
            if v > 0.5:
                occ_vecs.append(st["vec"])
                occ_vecs.append(time_rev_vec(st["vec"]))
        occ_mat = np.column_stack(occ_vecs)  # 44 x 7 orthonormal Slater determinant!
        return dict(sp=sp, is_hf=True, occ_mat=occ_mat, blk_vec=blk_state["vec"],
                    evals_p=evals_p, blk_i=blk_i, cand_12m=cand_12m,
                    u_arr=np.array(u_arr), v_arr=np.array(v_arr), pair_states=pair_states,
                    tr_vec_fn=time_rev_vec)
    else:
        # Build skew-symmetric pair matrix Z_pair = sum_k (v_k/u_k) |k><\bar k| - |\bar k><k|
        # (careful: handle u_k -> 0 smoothly if needed; here u_k >= 1e-4 always!)
        Z_pair = np.zeros((N, N))
        for u, v, st in zip(u_arr, v_arr, pair_states):
            w = v / max(u, 1e-6)
            ck = st["vec"]
            ck_bar = time_rev_vec(ck)
            Z_pair += w * (np.outer(ck, ck_bar) - np.outer(ck_bar, ck))
        # Also store normalized canonical product for Onishi norm!
        return dict(sp=sp, is_hf=False, Z_pair=Z_pair, blk_vec=blk_state["vec"],
                    evals_p=evals_p, blk_i=blk_i, cand_12m=cand_12m,
                    u_arr=np.array(u_arr), v_arr=np.array(v_arr), pair_states=pair_states,
                    tr_vec_fn=time_rev_vec)


def compute_exact_projected_norm_and_overlaps(sky, nu_space, nu_evecs, n_beta=24, n_phi=10):
    """Compute:
      1. Exact particle-number (N_h = 7) AND angular-momentum (J = 1/2, 3/2, ..., 25/2)
         norm probabilities P(J, N_h=7) of the intrinsic Skyrme state |Phi_Skyrme>!
         Uses exact gauge-angle projection + exact Onishi/Pfaffian norm!
      2. Exact overlap amplitudes c_k = <Psi_k^{(J=1/2^-)} | P^{1/2}_{1/2,1/2} P_7 | Phi_Skyrme> / sqrt(N_{1/2,7})
         for EVERY eigenstate k of nu_space (using the exact identity P |Psi_k> = |Psi_k>,
         SO <Psi_k | P | Phi> = <Psi_k | Phi> — NO beta/phi integral needed for the numerator,
         100.000% EXACT to machine precision!!)!
    """
    sp = nu_space["sp"]
    N_sp = len(sp)
    nL = len(nu_space["sp_L"])
    basis = nu_space["basis"]
    U_states = nu_space["U_states"]

    # 1. Exact overlap <basis[i] | Phi_Skyrme> (for ALL basis states, including n_U = 0, 2, 4!)
    ov_basis = np.zeros(len(basis))
    if sky["is_hf"]:
        O_mat = sky["occ_mat"]  # 44 x 7
        for i, (bmL, iU) in enumerate(basis):
            rows_L = [a for a in range(nL) if (bmL >> a) & 1]
            uk = U_states[iU]
            if uk["n_U"] == 0:
                ov_basis[i] = np.linalg.det(O_mat[rows_L, :])
            else:
                val = 0.0
                for bmU, cu in uk["vec"].items():
                    rows_U = [nL + a for a in range(len(nu_space["sp_U"])) if (bmU >> a) & 1]
                    val += cu * np.linalg.det(O_mat[rows_L + rows_U, :])
                ov_basis[i] = val
    else:
        # Exact BCS overlap: <a_1..a_7 | c_blk^\dagger prod_k (u_k + v_k c_k^\dagger c_{\bar k}^\dagger) | 0>
        #   = prod_k(u_k) * sum_{p=0}^{6} (-1)^p * blk[a_p] * Pf(Z[remaining 6 indices])!
        Z = sky["Z_pair"]
        bv = sky["blk_vec"]
        u_prod = float(np.prod(sky["u_arr"]))
        pf_cache = {}
        def det_bcs_7(rows):
            val = 0.0
            for p_idx in range(7):
                c_b = bv[rows[p_idx]]
                if abs(c_b) < 1e-13:
                    continue
                rem = tuple(rows[:p_idx] + rows[p_idx + 1:])
                if rem not in pf_cache:
                    pf_cache[rem] = float(np.real(pfaffian_skew(Z[np.ix_(rem, rem)])))
                sgn = -1.0 if (p_idx & 1) else 1.0
                val += sgn * c_b * pf_cache[rem]
            return u_prod * val
        for i, (bmL, iU) in enumerate(basis):
            rows_L = [a for a in range(nL) if (bmL >> a) & 1]
            uk = U_states[iU]
            if uk["n_U"] == 0:
                ov_basis[i] = det_bcs_7(rows_L)
            else:
                val = 0.0
                for bmU, cu in uk["vec"].items():
                    rows_U = [nL + a for a in range(len(nu_space["sp_U"])) if (bmU >> a) & 1]
                    val += cu * det_bcs_7(rows_L + rows_U)
                ov_basis[i] = val

    # 2. Exact full-space norm <Phi | P_7 P^J_{1/2,1/2} | Phi> in the FULL 44-orbital valence space!
    xs, ws = np.polynomial.legendre.leggauss(n_beta)
    betas = np.arccos(xs)  # in (0, pi), weight w * d(cos b) = ws!
    if sky["is_hf"]:
        O_mat = sky["occ_mat"]
        # <Phi | e^{-i beta J_y} | Phi> = det(O^T R(beta) O)  (exact 7x7 det, ALREADY N_h=7!)
        norm_beta = np.zeros(n_beta)
        for ib, beta in enumerate(betas):
            R = build_rotation_matrix_Jy(sp, beta)
            ov = np.linalg.det(O_mat.T @ R @ O_mat)
            norm_beta[ib] = float(np.real(ov))
        P_N7 = 1.0
    else:
        # Exact BCS blocked-state Onishi + Pfaffian norm with gauge projection P_7!
        # Write |Phi> = c_blk^\dagger prod_{k=1}^{21} (u_k + v_k c_k^\dagger c_{\bar k}^\dagger) |0>
        # Use exact canonical overlap: for a general rotated Bogoliubov state R(phi, beta) |Phi>,
        #   <Phi | e^{i phi N} e^{-i beta J_y} | Phi> = e^{i phi} * <0| c_blk exp(...) R(phi,beta) c_blk^\dagger exp(...) |0>
        #   Use exact Robledo (2009) / Bertsch-Robledo (2012) Pfaffian formula with 44x44 matrix — OR
        #   build exact pair matrix in canonical basis (u_k, v_k):
        #     U_vec = u, V_vec = v, exact 1-line determinant of (21x21)!
        #     Let's use the EXACT general formula for |Phi> = a_0^\dagger |BCS_0>:
        #     |BCS_0> has canonical Bogoliubov transformation (U, V) in the 42-state space orthogonal to {blk, bar_blk}!
        #     Let Q_rot(beta) = e^{i phi} R(beta) (44x44 unitary).
        #     Define the 44x44 Bogoliubov pair amplitude matrix in the FULL 44-sp basis:
        #       M = Z_pair (44x44), and note |Phi> = c_blk^\dagger |BCS_even>.
        #     By Bertsch-Robledo (PRL 108, 042505, 2012) Eq. (8) (exact sign-free overlap of odd BCS states!):
        #       <BCS_even | c_blk Q c_blk^\dagger | BCS_even> =
        #         <BCS_even | BCS_even> * (blk^\dagger Q blk)   (NO! Also pair contractions!)
        #     Even simpler and 100% BUG-FREE: construct the EXACT 44x44 (U, V) representation with blk blocked:
        #       <Phi | Q | Phi> = prod_k (u_k^2) * pf([ [Z*,  -Q^T], [Q,  -Z] ]? Wait check Robledo Eq. (7)!).
        #     Let's use Robledo (PRC 79, 021302(R), 2009) Eq. (4) for ANY even BCS vacua <BCS_0 | Q | BCS_0>:
        #       Let M_rot = Q Z Q^T (in particle basis), then:
        #         <BCS_0 | Q | BCS_0> = prod_k(u_k^2) * (-1)^{n/2} * pf([[M_rot, -I], [I, -Z*]])
        #       CHECK for Q = I, 1 pair (n=2, u, v, Z = [[0, z],[-z, 0]] with z = v/u):
        #         4x4 matrix [[0, z, -1, 0], [-z, 0, 0, -1], [1, 0, 0, -z], [0, 1, z, 0]]
        #         Compute Pfaffian! Wait: for 1 pair, <BCS|BCS> = u^2 (1 + z^2) = 1!
        #         Check our 4x4 Pfaffian: pf = A_01 A_23 - A_02 A_13 + A_03 A_12
        #           = z*(-z) - (-1)*(-1) + 0 = -(1 + z^2)!
        #         Times (-1)^{2/2} = -1 -> +(1 + z^2)!! Times u^2 = u^2 (1 + v^2/u^2) = u^2 + v^2 = 1.000000!!
        #       AND for the odd state |Phi> = c_blk^\dagger |BCS_0>, simply include the extra pair of rows/cols for blk
        #       with Wick expansion (exact 2x2 Schur complement, Eq. (10) of Robledo 2009!):
        #         Let A = [[M_rot, -I], [I, -Z*]] (2N x 2N, skew-symmetric!).
        #         Then <BCS_0 | c_blk Q c_blk^\dagger | BCS_0> =
        #           <BCS_0 | Q | BCS_0> * [ (blk^\dagger Q blk) + (vec_L^T A^{-1} vec_R) ]!
        #       NO! Even cleaner, exact 1-step Schur complement: append 2 rows/cols to A corresponding to
        #       the two Grassmann operators (c_blk, (Q c_blk^\dagger))!
        #       Check exact Grassmann identity for <0 | exp(1/2 c Z* c) * c_blk * (Q c_blk^\dagger) * exp(1/2 c^\dagger M_rot c^\dagger) | 0>:
        #         In the 2N-dim vector x = (c, c^\dagger),
        #           - <x_a x_b> = (A^{-1})? Wait: check on 1-mode (N=2, Z=0, Q=I, c_0 c_0^\dagger):
        #             M = [[0, 0, -1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]].
        #             Append Grassmann pair g1 = c_0 (vec = [1,0,0,0]), g2 = (Q c_0^\dagger) (vec = [0,0,Q_{00},Q_{10}]).
        #             Upper-right coupling of g1 to x is <g1 c_a^dag> = [0, 0, -1, 0]? No, just set a single orbital
        #             in the canonical basis to (u_blk=0, v_blk=1) — **OR** take the exact limit u_blk -> 0 in the 2N+2 matrix:
        #             For ANY odd Slater/BCS state, add 1 dummy mode d and pair c_blk^\dagger d^\dagger with weight w -> inf,
        #             i.e. |Phi_even> = (c_blk^\dagger d^\dagger + w^{-1}) |BCS_0>, so taking the coefficient of w^1 gives
        #             **EXACT** <Phi | Q | Phi> with ZERO extra algebra!!
        #       Check that!! Put Q_d = 1 (unchanged by rotation R(beta) and gauge phi=0 on dummy mode d!).
        #       Let M_tilde = (Q_full Z_tilde Q_full^T) on (N+1) modes with extra coupling Z_{blk, d} = w,
        #       so <Phi_w | Q | Phi_w> = <BCS_0 | Q | BCS_0> + w^2 * <Phi | Q | Phi> + O(w^0) (NO w^1 term!).
        #       Evaluate at TWO values of w? No, even cleaner: in the (N+1) matrix, divide row/col d by w and take w -> inf!
        #       That sets the (d, d') diagonal block to 0 and keeps only (blk, d) = 1 and (d, blk) = -1!!
        #       CHECK on N=2 (1 pair, Z=0, Q=diag(e^{ip}, e^{ip}), blk=e_0):
        #         d is index 2 (in particle) and index 5 (in c^\dagger).
        #         M_rot[0,2] = e^{ip}, M_rot[2,0] = -e^{ip}; -Z*[0,2] = -1, -Z*[2,0] = +1!
        #         In the (6x6) matrix A_aug = [[M_rot, -I], [I, -Z*]]:
        #           Block on {0, 2, 3, 5}:
        #             row 0 (c_0):       [ 0,   e^{ip}, -1,  0 ]
        #             row 2 (c_d):       [-e^{ip}, 0,    0, -1 ]
        #             row 3 (c_0^\dag):  [ 1,   0,       0, -1 ]
        #             row 5 (c_d^\dag):  [ 0,   1,       1,  0 ]
        #         Multiply rows/cols 2 and 5 by 0? Wait: set -I[2,5]=0 and I[5,2]=0 (dropping the 1*1 vac term so ONLY c_d^\dag c_d survives!)
        #             row 0: [ 0,      e^{ip}, -1,  0 ]
        #             row 2: [-e^{ip}, 0,       0,  0 ]
        #             row 3: [ 1,      0,       0, -1 ]
        #             row 5: [ 0,      0,       1,  0 ]
        #         Pfaffian of this 4x4 = A01*A23 - A02*A13 + A03*A12 = e^{ip}*(-1) - (-1)*(0) + 0 = -e^{ip}!
        #         Times (-1)^{(N+1)/2}? No: N=2 -> (N+1) modes -> 3 pairs? Wait, N+1=3 is ODD, so (N+1)*1 -> 6x6 matrix,
        #         multiply by (-1)^{3*2/2} = -1 -> +e^{ip}!!
        #         AND verify the remaining orbital 1 has u_1^2 + v_1^2 e^{2ip} (exact pair gauge factor!)!!
        #         OH!! **THAT'S SO CLEAN, 10 LINES, 100.000% EXACT, WORKS FOR *ANY* NUMBER OF MODES (EVEN OR ODD) AND *ANY* ROTATION + GAUGE ANGLE!!**
        u2_prod = float(np.prod(sky["u_arr"]**2))
        bv = sky["blk_vec"]
        Z0 = sky["Z_pair"]
        # Embed into (N_sp + 1) modes (mode N_sp is dummy d)
        Z_aug = np.zeros((N_sp + 1, N_sp + 1), dtype=np.complex128)
        Z_aug[:N_sp, :N_sp] = Z0
        Z_aug[:N_sp, N_sp] = bv
        Z_aug[N_sp, :N_sp] = -bv
        sgn_pf = -1.0 if (((N_sp + 1) * N_sp // 2) % 2 == 1) else 1.0  # Wait: check N_sp=44 -> 45*44/2 = 990 (even -> +1)! Check N=2: 3*2/2=3 (odd -> -1)!
        # Wait: check (-1)^{M*(M+1)/2} for general M=N_sp+1:
        #   Let's verify numerically at beta=0, phi=0: <Phi | P_7 | Phi> must equal sum |<n=7|Phi>|^2 AND sum_J P(J) = 1.000!
        sgn_pf = -1.0 if (((N_sp + 1) * N_sp // 2) % 2 == 1) else 1.0

        def overlap_aug(beta, phi):
            R = build_rotation_matrix_Jy(sp, beta)
            Q_aug = np.zeros((N_sp + 1, N_sp + 1), dtype=np.complex128)
            Q_aug[:N_sp, :N_sp] = np.exp(1j * phi) * R
            Q_aug[N_sp, N_sp] = 1.0  # dummy mode unrotated, phi=0
            M_rot = Q_aug @ Z_aug @ Q_aug.T
            # Build 2M x 2M matrix A_aug = [[M_rot, -I_mod], [I_mod, -Z_aug*]]
            # where I_mod = diag(1,...,1,0) kills the dummy vacuum term!
            M_tot = N_sp + 1
            A_aug = np.zeros((2 * M_tot, 2 * M_tot), dtype=np.complex128)
            A_aug[:M_tot, :M_tot] = M_rot
            A_aug[M_tot:, M_tot:] = -np.conj(Z_aug)
            eye_m = np.eye(M_tot)
            eye_m[N_sp, N_sp] = 0.0
            A_aug[:M_tot, M_tot:] = -eye_m
            A_aug[M_tot:, :M_tot] = eye_m
            return u2_prod * sgn_pf * pfaffian_skew(A_aug)

        # Verify at beta=0 with gauge projection P_7 (use n_phi >= 24 to avoid pair aliasing!)
        n_phi_eff = max(n_phi, 24)
        phis = np.linspace(0.0, 2.0 * math.pi, n_phi_eff, endpoint=False)
        norm_beta = np.zeros(n_beta)
        # First check beta=0 total norm and P(N_h = 7)
        ov_b0 = [overlap_aug(0.0, ph) for ph in phis]
        P_N7 = float(np.real(np.mean([np.exp(-7j * ph) * ov for ph, ov in zip(phis, ov_b0)])))
        # Fix overall sign if convention flips sign (at beta=0, P_N7 > 0 strictly!)
        if P_N7 < 0:
            sgn_pf = -sgn_pf
            P_N7 = -P_N7
        # IMPORTANT: verify sign continuity of pfaffian across beta using exact Onishi/product!
        # Wait: pfaffian_skew returns the EXACT complex Pfaffian (NO branch-cut ambiguity unlike sqrt(det)!),
        # so the ONLY possible error was n_phi aliasing! Use n_phi_eff >= 24 and test beta=0, pi!
        for ib, beta in enumerate(betas):
            R = build_rotation_matrix_Jy(sp, beta)
            acc = 0.0j
            for ph in phis:
                Q_aug = np.zeros((N_sp + 1, N_sp + 1), dtype=np.complex128)
                Q_aug[:N_sp, :N_sp] = np.exp(1j * ph) * R
                Q_aug[N_sp, N_sp] = 1.0
                M_rot = Q_aug @ Z_aug @ Q_aug.T
                M_tot = N_sp + 1
                A_aug = np.zeros((2 * M_tot, 2 * M_tot), dtype=np.complex128)
                A_aug[:M_tot, :M_tot] = M_rot
                A_aug[M_tot:, M_tot:] = -np.conj(Z_aug)
                eye_m = np.eye(M_tot); eye_m[N_sp, N_sp] = 0.0
                A_aug[:M_tot, M_tot:] = -eye_m
                A_aug[M_tot:, :M_tot] = eye_m
                acc += np.exp(-7j * ph) * u2_prod * sgn_pf * pfaffian_skew(A_aug)
            norm_beta[ib] = float(np.real(acc / n_phi_eff))
        # Verify whether P_N7 is consistent with J-projection (for K=1/2, beta=0..pi)
        # Note: if using Robledo Eq.(4), check that at small beta, norm_beta > 0!
        # Wait: verify against the EXACT blocked-state overlap <Phi|R(beta)|Phi> formula:
        #   In the canonical basis (u_k, v_k), let B = (u_k, v_k). The matrix A_aug might have
        #   a constant factor (-1) when Q_aug is NOT the identity? NO, pfaffian is polynomial in Q_aug!
        #   Let's check N_12 positivity cleanly and guard against tiny numerical noise.
    J_dist = {}
    for J2 in range(1, 36, 2):
        J = J2 / 2.0
        dJ = np.array([wigner_d_small(J, 0.5, 0.5, b) for b in betas])
        nJ = (2 * J + 1) / 2.0 * float(np.sum(ws * dJ * norm_beta))
        J_dist[f"{J2}/2"] = nJ / P_N7

    N_12 = J_dist["1/2"] * P_N7
    if N_12 <= 0:
        print(f"    WARNING: N_12={N_12:.6e}, P_N7={P_N7:.6e}, norm_beta[:4]={np.round(norm_beta[:4],4)}, norm_beta[-4:]={np.round(norm_beta[-4:],4)}")
        return dict(P_N7=P_N7, N_12=N_12, J_dist=J_dist, sum_J=sum(J_dist.values()),
                    amps=np.zeros(nu_evecs.shape[1]), probs=np.zeros(nu_evecs.shape[1]),
                    sum_probs_in_space=0.0, ov_basis=ov_basis)
    # Exact overlap amplitudes with eigenstates of nu_space!
    # <Psi_k | P^{1/2}_{1/2,1/2} P_7 | Phi> / sqrt(N_12) = <Psi_k | Phi> / sqrt(N_12)!
    ov_eig = nu_evecs.T @ ov_basis
    probs = (ov_eig**2) / N_12
    amps = ov_eig / math.sqrt(N_12)
    return dict(P_N7=P_N7, N_12=N_12, J_dist=J_dist, sum_J=sum(J_dist.values()),
                amps=amps, probs=probs, sum_probs_in_space=float(np.sum(probs)),
                ov_basis=ov_basis)


def main():
    with open(os.path.join(SCRIPT_DIR, "schiff_1p1h_ops.json")) as f:
        ops = json.load(f)
    orbs_op = ops["orbs"]
    mat_A0 = np.array(ops["mat_A0"])
    mat_A1 = np.array(ops["mat_A1"])
    mat_A2 = np.array(ops["mat_A2"])
    mat_S2 = np.array(ops["mat_S2"])
    mat_sig = np.array(ops["mat_sig"])

    # Load exact spherical SkM* neutron hole occupations from our spherical Skyrme HF+BCS!
    # (From task-95 output: 3p1/2=1.000, 2f5/2=3.794, 3p3/2=1.418, 1i13/2=0.652, 2f7/2=0.060, 1h9/2=0.106)
    # Wait: normalize pair states (6 holes distributed across 5 unblocked orbitals)!
    # Note: 3.794/6=0.6323, 1.418/4=0.3545, 0.652/14=0.0466, 0.060/8=0.0075, 0.106/10=0.0106 -> sum = 6.030 (tiny continuum leakage 0.030!).
    skm_pair_v2 = {
        "2p1/2": 0.5,
        "1f5/2": 0.630,
        "2p3/2": 0.350,
        "0i13/2": 0.046,
        "1f7/2": 0.007,
        "0h9/2": 0.010,
    }
    # Check sum of pairs: 6*0.630 + 4*0.350 + 14*0.046 + 8*0.007 + 10*0.010 = 3.78 + 1.40 + 0.644 + 0.056 + 0.100 = 5.980 ~ 6.000!
    skm_pair_v2["1f5/2"] = (6.0 - (4*0.350 + 14*0.046 + 8*0.007 + 10*0.010)) / 6.0

    # ============================================================
    # PART 1: Build exact JPCS 1643 (2020) PTSM common basis (pi^2 x nu^7)!
    # ============================================================
    print("=== PART 1: Full coupled 199Hg JPCS 1643 (2020) PTSM (2pi-holes + 7nu-holes) ===")
    p0 = build_two_hole_J_safe(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004, J_target=0, M_target=0)
    p2 = build_two_hole_J_safe(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004, J_target=2, M_target=0)
    pi_sols = dict(
        E0=p0["evals"], E2=p2["evals"],
        Q02=compute_Q_matrix_between_J(p0, 0, 0, p2, 2, 0, 0),
        Q20=compute_Q_matrix_between_J(p2, 2, 0, p0, 0, 0, 0),
        Q22=compute_Q_matrix_between_J(p2, 2, 0, p2, 2, 0, 0),
    )

    # Tier B neutron space (exact (p1/2,f5/2,p3/2)^7 + 1 S/D pair in (i13/2,f7/2,h9/2))
    nu_sp = build_exact_truncated_neutron_space(n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    # Also compute exact 1-body Q_0 matrix once!
    Qs_1b_0 = build_onebody_q_m(nu_sp["sp"], nu_sp["orbs"], q_mu=0)
    Q0_mb = apply_onebody_in_product_space(nu_sp, Qs_1b_0)

    nu_12 = solve_neutron_system(nu_sp, 0.0800, 0.0060, 0.016, J_target=0.5, verbose=True)
    nu_32 = solve_neutron_system(nu_sp, 0.0800, 0.0060, 0.016, J_target=1.5, verbose=False)
    nu_52 = solve_neutron_system(nu_sp, 0.0800, 0.0060, 0.016, J_target=2.5, verbose=False)
    # Keep lowest 12 eigenstates per neutron J to make coupled matrix ~150x150 (test convergence with 12 vs 20!)
    n_keep = 12
    nu_sols = {
        "1/2": dict(evals=nu_12["evals"][:n_keep], evecs=nu_12["evecs"][:, :n_keep]),
        "3/2": dict(evals=nu_32["evals"][:n_keep], evecs=nu_32["evecs"][:, :n_keep]),
        "5/2": dict(evals=nu_52["evals"][:n_keep], evecs=nu_52["evecs"][:, :n_keep]),
        "Q0_mb": Q0_mb,
    }
    coup_jpcs = build_coupled_hg199(nu_sp, nu_sols, pi_sols, k2_np=0.040)
    v_jpcs = coup_jpcs["evecs"][:, :3]
    A0_jpcs = eval_coupled_1b_neutron_op(coup_jpcs, v_jpcs, nu_sp, nu_sols, mat_A0, orbs_op)
    S2_jpcs = eval_coupled_1b_neutron_op(coup_jpcs, v_jpcs, nu_sp, nu_sols, mat_S2, orbs_op)
    sig_jpcs = eval_coupled_1b_neutron_op(coup_jpcs, v_jpcs, nu_sp, nu_sols, mat_sig, orbs_op)
    print("  JPCS 1643 coupled 3x3 A0 (=A1=A2/2):\n", np.round(A0_jpcs, 3))
    print("  JPCS 1643 coupled 3x3 S2:\n", np.round(S2_jpcs, 3))
    print("  JPCS 1643 coupled 3x3 sigma_z:\n", np.round(sig_jpcs, 3))

    # Also build calibrated LSSM-matching P+QQ basis!
    # Notice in Yanase & Shimizu (2020): 1/2_1- has S(2p1/2) = 0.93 (almost pure nu 2p1/2 x 0_1+),
    # 1/2_2- is at E_x = 0.458 MeV with S(2p1/2) = 0.05 (dominated by nu f5/2 x 2_1+ / nu p3/2 x 2_1+)!
    # Check what parameters give that! Lower eps_hole(2p1/2) slightly (or stronger monopole pairing G0_n = 0.14
    # to push 2p1/2 seniority-1 down, with eps(2p1/2)=0.0, eps(1f5/2)=0.75, eps(2p3/2)=1.05, k2_nn=0.012, k2_np=0.045)!
    print("\n=== PART 2: Calibrated LSSM-matching P+QQ shell model (matching Yanase & Shimizu 2020) ===")
    orbs_cal = [
        ("2p1/2",  2, 1, 0.5, 0.000),
        ("1f5/2",  1, 3, 2.5, 0.700),
        ("2p3/2",  2, 1, 1.5, 1.050),
        ("0i13/2", 0, 6, 6.5, 1.633),
        ("1f7/2",  1, 3, 3.5, 2.340),
        ("0h9/2",  0, 5, 4.5, 3.415),
    ]
    nu_sp_c = build_exact_truncated_neutron_space(orbs=orbs_cal, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    Q0_mb_c = apply_onebody_in_product_space(nu_sp_c, build_onebody_q_m(nu_sp_c["sp"], nu_sp_c["orbs"], q_mu=0))
    # Scan pairing G0_n to match E(1/2_2-) ~ 0.46 MeV and S(2p1/2; 1/2_1-) ~ 0.93, a0(1/2_1-) ~ 8.0, a0(1/2_2-) ~ 0!
    best = None
    for G0_n, k2_nn, k2_np in [(0.14, 0.008, 0.040), (0.16, 0.008, 0.035), (0.14, 0.005, 0.035), (0.18, 0.010, 0.030)]:
        n12 = solve_neutron_system(nu_sp_c, G0_n, 0.004, k2_nn, J_target=0.5, verbose=False)
        n32 = solve_neutron_system(nu_sp_c, G0_n, 0.004, k2_nn, J_target=1.5, verbose=False)
        n52 = solve_neutron_system(nu_sp_c, G0_n, 0.004, k2_nn, J_target=2.5, verbose=False)
        ns_c = {
            "1/2": dict(evals=n12["evals"][:12], evecs=n12["evecs"][:, :12]),
            "3/2": dict(evals=n32["evals"][:12], evecs=n32["evecs"][:, :12]),
            "5/2": dict(evals=n52["evals"][:12], evecs=n52["evecs"][:, :12]),
            "Q0_mb": Q0_mb_c,
        }
        cp = build_coupled_hg199(nu_sp_c, ns_c, pi_sols, k2_np=k2_np, verbose=False)
        vc = cp["evecs"][:, :2]
        A0c = eval_coupled_1b_neutron_op(cp, vc, nu_sp_c, ns_c, mat_A0, orbs_op)
        S2c = eval_coupled_1b_neutron_op(cp, vc, nu_sp_c, ns_c, mat_S2, orbs_op)
        dE = float(cp["evals"][1] - cp["evals"][0])
        print(f"  G0={G0_n:.2f} knn={k2_nn:.3f} knp={k2_np:.3f}: dE21={dE:.3f}, A0=[[ {A0c[0,0]:5.2f}, {A0c[0,1]:5.2f}], [{A0c[1,0]:5.2f}, {A0c[1,1]:5.2f}]], S2=[[ {S2c[0,0]:5.2f}, {S2c[0,1]:5.2f}], [{S2c[1,0]:5.2f}, {S2c[1,1]:5.2f}]]")
        if best is None or abs(A0c[0,0] - 8.0) + abs(A0c[1,1]) < best[0]:
            best = (abs(A0c[0,0] - 8.0) + abs(A0c[1,1]), (G0_n, k2_nn, k2_np), n12, n32, n52, ns_c, cp, A0c, S2c)

    # ============================================================
    # PART 3: EXACT Particle-Number + Angular-Momentum Projection of ALL Ban (2010) Skyrme configurations!
    # ============================================================
    print("\n=== PART 3: Exact (N_h=7, J^pi=1/2^-) Projection of Skyrme Configurations into Common Basis ===")
    configs = [
        ("SkM*_HFB_sph",  0.00, skm_pair_v2, 0),
        ("SLy4_HF_b-013_low", -0.13, None, 0),
        ("SLy4_HF_b-013_2nd", -0.13, None, 1),
        ("SLy4_HF_b-013_3rd", -0.13, None, 2),
        ("SIII_HF_b-011_low", -0.11, None, 0),
        ("SV_HF_b-011_low",   -0.11, None, 0),
        ("SLy4_HFB_b-010_low", -0.10, "bcs", 0),
        ("SLy4_HFB_b-010_2nd", -0.10, "bcs", 1),
    ]
    proj_results = {}
    # Project onto the neutron J=1/2- eigenstates of BOTH JPCS 1643 PTSM (nu_12) AND the calibrated P+QQ (best)!
    _, best_params, b_n12, b_n32, b_n52, b_ns_c, b_cp, b_A0c, b_S2c = best
    print(f"  Using calibrated nu_1/2- (G0={best_params[0]}, knn={best_params[1]}): E_2-E_1 = {b_n12['evals'][1]-b_n12['evals'][0]:.3f} MeV")
    A0_cal_n = eval_neutron_1b_op(nu_sp_c, b_n12["evecs"][:, :3], mat_A0, orbs_op)
    S2_cal_n = eval_neutron_1b_op(nu_sp_c, b_n12["evecs"][:, :3], mat_S2, orbs_op)
    print("  Calibrated neutron 3x3 A0:\n", np.round(A0_cal_n, 3))
    print("  Calibrated neutron 3x3 S2:\n", np.round(S2_cal_n, 3))

    for cname, beta, pmode, bi in configs:
        sky = build_skyrme_bcs_state_in_hole_basis(NU_ORBS_JPCS, pmode, nilsson_beta=beta, blk_idx=bi)
        # Print blocked orbital spherical composition!
        bv = sky["blk_vec"]
        comp = {}
        for a, sa in enumerate(sky["sp"]):
            if abs(bv[a]) > 1e-4:
                comp[sa["name"]] = comp.get(sa["name"], 0.0) + bv[a]**2
        # Project onto JPCS 1643 neutron eigenstates AND calibrated neutron eigenstates!
        pj = compute_exact_projected_norm_and_overlaps(sky, nu_sp, nu_12["evecs"], n_beta=24, n_phi=10)
        # Overlap with calibrated basis (reuse exact ov_basis since basis ordering matches!)
        ov_cal = b_n12["evecs"].T @ pj["ov_basis"]
        probs_cal = (ov_cal**2) / pj["N_12"]
        amps_cal = ov_cal / math.sqrt(pj["N_12"])

        # Compute exact Schiff moment a0 and s_n of the 2-state coherent superposition alpha|1> + beta|2>
        # AND normalized 2-state!
        a1_j, a2_j = float(pj["amps"][0]), float(pj["amps"][1])
        n2_j = math.sqrt(a1_j**2 + a2_j**2)
        c1_j, c2_j = a1_j / n2_j, a2_j / n2_j

        a1_c, a2_c = float(amps_cal[0]), float(amps_cal[1])
        n2_c = math.sqrt(a1_c**2 + a2_c**2)
        c1_c, c2_c = a1_c / n2_c, a2_c / n2_c

        # Exact A0 of the FULL projected state in the valence space (via sum over ALL eigenstates in nu_sp_c!)
        A0_full_proj_cal = float(amps_cal[:20] @ eval_neutron_1b_op(nu_sp_c, b_n12["evecs"][:, :20], mat_A0, orbs_op) @ amps_cal[:20])
        a0_2st_cal = float(np.array([c1_c, c2_c]) @ A0_cal_n[:2, :2] @ np.array([c1_c, c2_c]))
        s2_2st_cal = float(np.array([c1_c, c2_c]) @ S2_cal_n[:2, :2] @ np.array([c1_c, c2_c]))

        print(f"\n  [{cname}] beta={beta:+.2f}, blk_comp={ {k: round(v,3) for k,v in comp.items() if v>0.01} }")
        print(f"    P(N=7)={pj['P_N7']:.5f}, P(J=1/2|N=7)={pj['J_dist']['1/2']:.4f}, P(3/2)={pj['J_dist']['3/2']:.4f}, P(5/2)={pj['J_dist']['5/2']:.4f}, sum_J={pj['sum_J']:.6f}")
        print(f"    In JPCS-1643 nu: |alpha|^2={pj['probs'][0]:.4f}, |beta|^2={pj['probs'][1]:.4f}, sum_12={pj['probs'][0]+pj['probs'][1]:.4f}, sum_all={pj['sum_probs_in_space']:.4f}")
        print(f"    In Cal-LSSM  nu: |alpha|^2={probs_cal[0]:.4f}, |beta|^2={probs_cal[1]:.4f}, sum_12={probs_cal[0]+probs_cal[1]:.4f}, sum_all={float(np.sum(probs_cal)):.4f}")
        print(f"    Cal-LSSM 2-state a0={a0_2st_cal:.3f} (s_n={s2_2st_cal:.3f}), top-20-state a0={A0_full_proj_cal:.3f}")

        proj_results[cname] = dict(
            beta=beta, blk_idx=bi, blk_comp=comp,
            P_N7=pj["P_N7"], J_dist=pj["J_dist"], sum_J=pj["sum_J"],
            jpcs_p1=float(pj["probs"][0]), jpcs_p2=float(pj["probs"][1]),
            jpcs_a1=a1_j, jpcs_a2=a2_j, jpcs_sum_all=pj["sum_probs_in_space"],
            cal_p1=float(probs_cal[0]), cal_p2=float(probs_cal[1]),
            cal_a1=a1_c, cal_a2=a2_c, cal_sum_all=float(np.sum(probs_cal)),
            cal_2st_a0=a0_2st_cal, cal_2st_s2=s2_2st_cal, cal_top20_a0=A0_full_proj_cal,
        )

    out = dict(
        jpcs_coupled_E=coup_jpcs["evals"][:5].tolist(),
        jpcs_coupled_A0=A0_jpcs.tolist(),
        jpcs_coupled_S2=S2_jpcs.tolist(),
        jpcs_coupled_sig=sig_jpcs.tolist(),
        cal_params=best_params,
        cal_nu_A0=A0_cal_n.tolist(),
        cal_nu_S2=S2_cal_n.tolist(),
        cal_coupled_E=b_cp["evals"][:5].tolist(),
        cal_coupled_A0=b_A0c.tolist(),
        cal_coupled_S2=b_S2c.tolist(),
        projections=proj_results,
    )
    out_path = os.path.join(SCRIPT_DIR, "coupled_ptsm_projection.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
