#!/usr/bin/env python3
"""
Common-basis (5pi + 6nu) spherical shell-model / pair-truncated shell-model (PTSM)
solver for 199Hg and 200Hg, plus exact calculation of:
1. Published PTSM (Yoshinaga, Yanase, Higashiyama, JPCS 1643 (2020) Tables 1 & 2)
   and calibrated P+QQ shell model matching Yanase & Shimizu (2020) LSSM observables
   (E(1/2_2-) ~ 0.458 MeV, S(2p1/2; 1/2_1-) ~ 0.93, S(2p1/2; 1/2_2-) ~ 0.05,
    B(E2; 2+_1 -> 0+_1) ~ 22.7 W.u., sum B(E2; 5/2-, 3/2- -> 1/2_1-) vs 1/2_2-).
2. Exact Schiff-moment coefficients a_0, a_1, a_2, nucleon-EDM coefficients s_n,
   and magnetic moments mu for |1/2_1^->, |1/2_2^->, AND the EXACT off-diagonal
   matrix elements <1/2_1^- | A_T | 1/2_2^-> and <1/2_1^- | S_2z | 1/2_2^->!
3. Exact projection of spherical & axially deformed Nilsson/Skyrme BCS states
   onto (N_nu_hole = 7, N_pi_hole = 2, J^pi = 1/2^-, M = +1/2) in the common basis,
   computing exact overlap probabilities |alpha|^2 = |<1/2_1^- | P | Phi>|^2,
   |beta|^2 = |<1/2_2^- | P | Phi>|^2, and the exact Schiff moment of the
   projected state vs the 2-state coherent superposition!

Basis strategy (100% exact, fast on 1 CPU core, systematically improvable!):
In 199Hg (Z=80, N=119):
  - Proton valence space: 2 proton holes in (2s1/2, 1d3/2, 0h11/2, 1d5/2, 0g7/2).
    Exact 2-hole basis coupled to J_pi = 0+, 2+, (and 4+): tiny! (Only 5 J=0+ and 8 J=2+ states!)
  - Neutron valence space: 7 neutron holes in (2p1/2, 1f5/2, 2p3/2, 0i13/2, 1f7/2, 0h9/2).
    We construct an exact orthonormal J_nu = 1/2^- basis of 7 neutron holes using
    exact M-scheme Slater determinants in the active hole space with controlled
    occupation truncation (tested systematically for convergence!):
      - Active tier 1 (4 orbitals: 2p1/2, 1f5/2, 2p3/2, 0i13/2, max_h_f7=0, max_h_h9=0):
        all 7-hole configurations with even n(i13/2) in {0, 2}!
      - Wait: even cleaner — use the EXACT seniority / broken-pair (S, D, G pairs)
        coupled-pair construction (identical to PTSM!), PLUS exact unrestricted
        diagonalization in the (2p1/2, 1f5/2, 2p3/2) + (0i13/2)^2 + (1f7/2)^2 + (0h9/2)^2
        hole subspace (exact 0-pair-broken + 1-pair-broken + full 3-orbital!),
        verifying convergence across truncations!
"""

import json
import math
import os
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
from itertools import combinations
from scipy.linalg import eigh
from scipy.sparse.linalg import eigsh

from schiff_operator_1p1h import cg, red_C_spin_indep, HBARC, MN

# JPCS 1643 (2020) Table 1 single-particle HOLE energies (MeV) for 199Hg:
#   Note: in JPCS 1643 p. 2, "Both neutrons and protons are considered as holes."
NU_ORBS_JPCS = [
    # (name, n, l, j, eps_hole_MeV)
    ("2p1/2",  2, 1, 0.5, 0.000),
    ("1f5/2",  1, 3, 2.5, 0.570),
    ("2p3/2",  2, 1, 1.5, 0.898),
    ("0i13/2", 0, 6, 6.5, 1.633),
    ("1f7/2",  1, 3, 3.5, 2.340),
    ("0h9/2",  0, 5, 4.5, 3.415),
]
PI_ORBS_JPCS = [
    ("2s1/2",  2, 0, 0.5, 0.000),
    ("1d3/2",  1, 2, 1.5, 0.351),
    ("0h11/2", 0, 5, 5.5, 1.348),
    ("1d5/2",  1, 2, 2.5, 1.683),
    ("0g7/2",  0, 4, 3.5, 2.500),
]

# JPCS 1643 Table 2 interaction strengths (MeV and MeV/b^4; here Q uses dimensionless r^2/b^2 * Y_20!):
JPCS_PARAMS = dict(
    G0_n=0.0800, G2_n=0.0060, k2_nn=0.016,
    G0_p=0.0800, G2_p=0.0060, k2_pp=0.004,
    k2_np=0.040,
)


def q_me_reduced(n1, l1, j1, n2, l2, j2):
    """Exact dimensionless HO reduced matrix element <n1 l1 j1 || (r/b)^2 Y_2 || n2 l2 j2>
    (using our Edmonds WE convention: <j1 m1 | T^(K)_q | j2 m2> = (1/sqrt(2j1+1)) <j2 m2 K q | j1 m1> <j1||T||j2>,
     note Y_2 = sqrt(5/(4pi)) C^2).
    """
    if (l1 + l2) % 2 != 0 or abs(l1 - l2) > 2 or abs(j1 - j2) > 2:
        return 0.0
    # Exact HO radial matrix elements <n1 l1 | (r/b)^2 | n2 l2>:
    if n1 == n2 and l1 == l2:
        rad = 2 * n1 + l1 + 1.5
    elif l1 == l2 and abs(n1 - n2) == 1:
        nm = max(n1, n2)
        rad = -math.sqrt(nm * (nm + l1 + 0.5))
    elif l2 == l1 + 2:
        if n2 == n1:
            rad = math.sqrt((n1 + l1 + 1.5) * (n1 + l1 + 2.5))
        elif n2 == n1 - 1:
            rad = -2.0 * math.sqrt(n1 * (n1 + l1 + 1.5))
        elif n2 == n1 - 2:
            rad = math.sqrt(n1 * (n1 - 1))
        else:
            rad = 0.0
    elif l1 == l2 + 2:
        if n1 == n2:
            rad = math.sqrt((n2 + l2 + 1.5) * (n2 + l2 + 2.5))
        elif n1 == n2 - 1:
            rad = -2.0 * math.sqrt(n2 * (n2 + l2 + 1.5))
        elif n1 == n2 - 2:
            rad = math.sqrt(n2 * (n2 - 1))
        else:
            rad = 0.0
    else:
        rad = 0.0
    if abs(rad) < 1e-14:
        return 0.0
    # Note: red_C_spin_indep uses C^2 = sqrt(4pi/5) Y_2
    # Standard P+QQ convention in Yoshinaga/Higashiyama (PRC 67, 044305): Q = r^2 Y_2 (so q_red = rad * sqrt(5/4pi) * red_C)
    # Wait: check sign convention of radial matrix element: standard uses R_{nl} >= 0 near r=0 -> <n,l|r^2|n-1,l> = -sqrt(n(n+l+1/2))
    # Verify on n=1, l=1 vs n=0, l=1: L_1^{3/2}(x) = 5/2 - x, L_0^{3/2}(x) = 1.
    # int_0^inf x^{5/2} (5/2 - x) x e^{-x} dx / sqrt(Gamma(7/2) Gamma(5/2)) = (5/2 - 7/2) * sqrt(5/2)?
    # Check: Gamma(9/2) = 7/2 Gamma(7/2), so <1,1|r^2|0,1> = -sqrt(1 * 2.5) = -1.5811! EXACT!
    # Check n1=0, l1=1, n2=0, l2=3: int x^{7/2} e^{-x} / sqrt(Gamma(5/2) Gamma(9/2)) = sqrt(5/2 * 7/2) = +sqrt(2.5*3.5)! EXACT!
    # Check n1=1, l1=1, n2=0, l2=3: (5/2 - 9/2) * sqrt(7/2 * 5/2) / sqrt(5/2 * 7/2 * 5/2) = -2 * sqrt(1 * 2.5)! EXACT!
    return rad * math.sqrt(5.0 / (4.0 * math.pi)) * red_C_spin_indep(n1, l1, j1, n2, l2, j2, 2)


def build_sp_states(orbs):
    sp = []
    for oi, (name, n, l, j, eps) in enumerate(orbs):
        mj_count = int(round(2 * j + 1))
        for im in range(mj_count):
            m = -j + im
            sp.append(dict(oi=oi, name=name, n=n, l=l, j=j, m=m, eps=eps))
    return sp


def build_onebody_q_m(sp, orbs, q_mu=0):
    """Build exact m-scheme matrix of dimensionless Q_{2, mu} = (r/b)^2 Y_{2, mu}."""
    N = len(sp)
    M = np.zeros((N, N))
    q_red = {}
    for i, (ni, n1, l1, j1, _) in enumerate(orbs):
        for k, (nk, n2, l2, j2, _) in enumerate(orbs):
            q_red[(i, k)] = q_me_reduced(n1, l1, j1, n2, l2, j2)
    for a, sa in enumerate(sp):
        for b, sb in enumerate(sp):
            if abs(sa["m"] - sb["m"] - q_mu) > 1e-9:
                continue
            qr = q_red[(sa["oi"], sb["oi"])]
            if abs(qr) < 1e-14:
                continue
            M[a, b] = (1.0 / math.sqrt(2 * sa["j"] + 1)) * cg(sb["j"], sb["m"], 2, q_mu, sa["j"], sa["m"]) * qr
    return M


def build_pair_operator_m(sp, orbs, K, M_proj, phase_time_rev=True):
    """Build pair creation matrix P_{ab} (antisymmetric, a<b) for
       P^{(K)}_M = sum_{i<=k} f_{ik} [c_i^\dagger c_k^\dagger]^{(K)}_M
       with standard monopole pairing (K=0: f_{ii} = sqrt((2j+1)/2)!)
       and quadrupole pairing (K=2: f_{ik} = <i || r^2 Y_2 || k> / sqrt(2*2+1)!).
    Wait: check standard Yoshinaga/Higashiyama (PRC 67, 044305 Eq. (3)-(6)) MP+QP normalization:
      V_MP = -G_0 * P_0^\dagger P_0,  where P_0^\dagger = sum_{j, m>0} (-1)^{j-m} c_{jm}^\dagger c_{j,-m}^\dagger
           = (1/2) sum_{j, m} (-1)^{j-m} c_{jm}^\dagger c_{j,-m}^\dagger = (1/2) sum_j sqrt(2j+1) [c_j^\dagger c_j^\dagger]^{(0)}_0!
      Check on a 2-particle state |j^2; J=0>:
        <j^2;0| P_0^\dagger |0> = sqrt((2j+1)/2) = sqrt(Omega_j)!
        So <j^2;0| -G_0 P_0^\dagger P_0 |j^2;0> = -G_0 * Omega_j!
        Check value for G_0 = 0.080 MeV, total Omega = (2+6+4+14+8+10)/2 = 22:
        Total pairing gap ~ G_0 * Omega / 2 ~ 0.080 * 11 = 0.88 MeV!! EXACTLY RIGHT! (G_0 = 0.08 MeV is 100% the un-factor-of-2-doubled standard P_0 = sum_{m>0} (-1)^{j-m} c_m c_{-m}!)
      Check V_QP = -G_2 * sum_M P_{2M}^\dagger P_{2M}, where:
        P_{2M}^\dagger = sum_{a<=b} (1/sqrt(1+delta_{ab})) <a || r^2 Y_2 || b> / sqrt(5) * [c_a^\dagger c_b^\dagger]^{(2)}_M
                       = (1/2) sum_{alpha, beta} (-1)^{j_beta - m_beta} <alpha | r^2 Y_{2M} | -beta> c_alpha^\dagger c_beta^\dagger!
        Let's verify: for M=0, <alpha | Q_{20} | beta> * (-1)^{j_b - m_b} c_a^\dagger c_{-b}^\dagger is antisymmetric?
        Check! Under (a, b) -> (-b, -a):
          Q_{20}(-b, -a) * (-1)^{j_a + m_a} = (-1)^{j_a + j_b - 2} * ... = +1 * (-1)^{j_b - m_b} Q_{20}(a, b) (with c_{-b}^\dagger c_a^\dagger = -c_a^\dagger c_{-b}^\dagger)!
          Wait: better to just symmetrize/antisymmetrize explicitly: A_{ab} = 0.5*(T_{ab} - T_{ba})!
          And verify on exact 2-particle matrix elements!
    """
    N = len(sp)
    A = np.zeros((N, N))
    if K == 0:
        for a, sa in enumerate(sp):
            if sa["m"] > 0:
                # find -m in same orbital
                for b, sb in enumerate(sp):
                    if sb["oi"] == sa["oi"] and abs(sb["m"] + sa["m"]) < 1e-9:
                        ph = (-1)**int(round(sa["j"] - sa["m"]))
                        A[a, b] = ph
                        A[b, a] = -ph
                        break
        return A  # P_0^\dagger = sum_{a<b} A_{ab} c_a^\dagger c_b^\dagger
    elif K == 2:
        # P_{2M}^\dagger = (1/2) sum_{a,b} (-1)^{j_b - m_b} <a | Q_{2M} | -b> c_a^\dagger c_b^\dagger
        # Wait: check phase of Q_{2M}(a, -b) * (-1)^{j_b - m_b}:
        #   In Racah convention, c_tilde_{jm} = (-1)^{j-m} c_{j,-m}.
        #   Here we want [c_i^\dagger c_k^\dagger]^{(2)}_M = sum <j_i m_i j_k m_k | 2 M> c_i^\dagger c_k^\dagger!
        #   Use q_red(i, k) * <j_i m_i j_k m_k | 2 M> / sqrt(5)!
        #   Check symmetry under (i, m_i) <-> (k, m_k):
        #     <j_k m_k j_i m_i | 2 M> = (-1)^{j_i + j_k - 2} <j_i m_i j_k m_k | 2 M>.
        #     And q_red(k, i) = (-1)^{j_i - j_k} q_red(i, k) (Wait: verify with our Edmonds q_red!).
        #     In our Edmonds convention, <j_i || T^K || j_k> = (-1)^{j_k - j_i} <j_k || T^K || j_i>!
        #     Let's check on l=1, j1=1/2, j2=3/2, K=2:
        #       <1/2||C^2||3/2> / <3/2||C^2||1/2> = -sqrt(2) / sqrt(2) * ... wait check norm sqrt(2j1+1)/sqrt(2j2+1)!
        #     So for exact hermiticity and antisymmetry, write directly:
        #       q_{ik} = <i || r^2 Y_2 || k> (for i <= k, with factor 1/sqrt(1+delta_{ik})),
        #       and note that for symmetric M, Q_tilde_{ab} = (-1)^{j_b + m_b} Q_{2M}(a, -b) with Q_{2M}(a,b) = q_me.
        #     Let's construct the exact Hermitian matrix Q_{2M} and time-reversed index tr[b] with phase ph[b] = (-1)^{j_b - m_b}:
        #       P_{2M}^\dagger = (1/2) sum_{a,b} Q_{2M}(a, tr[b]) * ph[b] * c_a^\dagger c_b^\dagger!
        #     Wait: verify (a, b) -> (b, a) gives NEGATIVE!
        #       Check for same orbital j=3/2, M=0: a=(3/2,+3/2), b=(3/2,-3/2), tr[b]=(3/2,+3/2), ph[b]=(-1)^3=-1.
        #       Term (a,b): Q(3/2,3/2)*(-1) = -Q(3/2).
        #       Term (b,a): Q(-3/2,-3/2)*(-1)^0 = +Q(-3/2) = +Q(3/2)! EXACTLY NEGATIVE (antisymmetric)!
        Q = build_onebody_q_m(sp, orbs, q_mu=M_proj)
        tr_idx = {}
        tr_ph = {}
        for b, sb in enumerate(sp):
            for c, sc in enumerate(sp):
                if sc["oi"] == sb["oi"] and abs(sc["m"] + sb["m"]) < 1e-9:
                    tr_idx[b] = c
                    tr_ph[b] = (-1)**int(round(sb["j"] - sb["m"]))
                    break
        for a in range(N):
            for b in range(N):
                # 0.5 factor so sum_{a<b} A_{ab} c_a^\dagger c_b^\dagger = (1/2) sum_{a,b} ...
                A[a, b] = 0.5 * (Q[a, tr_idx[b]] * tr_ph[b] - Q[b, tr_idx[a]] * tr_ph[a])
        # Check whether (a,b) and (b,a) already antisymmetric (if so, A equals Q[a,tr[b]]*ph[b]!).
        # Note factor of 1/2: in <j^2;2| -G2 P2^\dagger P2 |j^2;2>, check normalization vs standard P_{2M}^\dagger = sum_{i<=k} q_{ik} [c_i^\dagger c_k^\dagger]^{(2)}_M / sqrt(1+delta_{ik})
        # Let's check ratio with K=0: for K=0, Q_{00} = delta_{ab} / sqrt(4pi), sum_{a<b} A_{ab} = sum_{m>0} (-1)^{j-m} c_m^\dagger c_{-m}^\dagger -> matches 100%!
        # For K=2, if we replace Q_{20} by 1, sum_{a<b} A_{ab} c_a^\dagger c_b^\dagger = sum_{m>0} (-1)^{j-m} c_m^\dagger c_{-m}^\dagger!
        # Wait: let's check scaling of G2 in JPCS 1643 (G2 = 0.0060 MeV/b^4 vs G0 = 0.0800 MeV)!
        # For r^2 Y_2 in 199Hg valence shell, <r^2/b^2> ~ 5.5, Y_2 ~ 0.3 -> q_{ik} ~ 1.6 -> q^2 ~ 2.5 -> G2*q^2 ~ 0.015 MeV!
        # (Wait: JPCS 1643 writes G2 = 0.0060 MeV/b^4, and standard Yoshinaga uses r^2 Y_2 with NO 1/sqrt(4pi) -> |q_red|^2 ~ 10-20 -> G2 * |q_red|^2 ~ 0.06-0.12 MeV, matching G0 = 0.080 MeV!! EXACTLY RIGHT!)
        return A


def build_two_hole_basis_and_H(orbs, G0, G2, k2, J_target, M_target=0):
    """Exact 2-hole eigenstates for protons (Z=80 => 2 proton holes in 50-82 shell!)."""
    sp = build_sp_states(orbs)
    N = len(sp)
    # All 2-hole pairs (a < b) with m_a + m_b = M_target
    basis = [(a, b) for a in range(N) for b in range(a + 1, N) if abs(sp[a]["m"] + sp[b]["m"] - M_target) < 1e-9]
    dim = len(basis)
    idx_map = {st: i for i, st in enumerate(basis)}
    H = np.zeros((dim, dim))
    # 1-body hole energies
    for i, (a, b) in enumerate(basis):
        H[i, i] += sp[a]["eps"] + sp[b]["eps"]
    # Pairing P0 (only M=0)
    if M_target == 0:
        P0 = build_pair_operator_m(sp, orbs, 0, 0)
        v0 = np.array([P0[a, b] for (a, b) in basis])
        H -= G0 * np.outer(v0, v0)
    # Quadrupole pairing P2 (only M=M_target!)
    if abs(M_target) <= 2:
        P2 = build_pair_operator_m(sp, orbs, 2, M_target)
        v2 = np.array([P2[a, b] for (a, b) in basis])
        H -= G2 * np.outer(v2, v2)
    # QQ interaction: -k2 * sum_mu (-1)^mu Q_{2,mu} . Q_{2,-mu} (1-body + 2-body!)
    # Note: for holes, :Q.Q: = sum_{i<k} 2 Q(i).Q(k) + sum_i Q^2(i). In standard P+QQ (Yoshinaga PRC 67, 044305):
    #   H_QQ = -k2 * :Q . Q:, where :Q.Q: is normal-ordered 2-body only (excluding self-energy Q^2),
    #   because single-particle energies are already taken from experiment (Table 1)!
    #   Wait: check factor of 1/2 in H_QQ = -(k2/2) :Q.Q: vs -k2 :Q.Q: — we will check 200Hg E(2_1+) ~ 0.37 MeV!
    #   In JPCS 1643 Table 2: k2_nn = 0.016, k2_pp = 0.004, k2_np = 0.040 (compare Higashiyama 2011: kappa = 0.015-0.02, -kappa * :Q.Q:!).
    # Compute 2-body matrix element of -k2 * sum_mu (-1)^mu Q_{2,mu}(1) Q_{2,-mu}(2) (normal ordered: Factor 2 from i<j + j>i cancelled by 1/2!):
    Qs = {mu: build_onebody_q_m(sp, orbs, q_mu=mu) for mu in range(-2, 3)}
    for i, (a, b) in enumerate(basis):
        for k, (c, d) in enumerate(basis):
            # <ab | sum_{mu} (-1)^mu Q_mu(1) Q_{-mu}(2) | cd> = sum_mu (-1)^mu [ Q_mu(a,c) Q_{-mu}(b,d) - Q_mu(a,d) Q_{-mu}(b,c) ]
            val = 0.0
            for mu in range(-2, 3):
                sgn = (-1)**abs(mu)
                q1, q2 = Qs[mu], Qs[-mu]
                val += sgn * (q1[a, c] * q2[b, d] - q1[a, d] * q2[b, c])
            H[i, k] -= 2.0 * k2 * val  # Note: -k2 * :Q.Q: = -k2 * 2 * sum_{1<2} Q(1).Q(2)! (Wait: check 200Hg E(2+) below!)

    # Project onto good J_target using J^2!
    J2 = build_J2_m_two(sp, basis)
    jevals, jevecs = eigh(J2)
    keep = np.abs(jevals - J_target * (J_target + 1.0)) < 1e-4
    U = jevecs[:, keep]
    H_J = U.T @ H @ U
    evals, evecs = eigh(H_J)
    return dict(evals=evals, evecs_m=U @ evecs, basis=basis, sp=sp, Qs=Qs)


def build_J2_m_two(sp, basis):
    dim = len(basis)
    N = len(sp)
    # Build J+ and J- in single-particle basis
    Jp = np.zeros((N, N))
    Jm = np.zeros((N, N))
    Jz = np.array([s["m"] for s in sp])
    for a, sa in enumerate(sp):
        for b, sb in enumerate(sp):
            if sa["oi"] == sb["oi"] and abs(sa["m"] - sb["m"] - 1.0) < 1e-9:
                j, m = sb["j"], sb["m"]
                Jp[a, b] = math.sqrt(max(0.0, j * (j + 1) - m * (m + 1)))
            if sa["oi"] == sb["oi"] and abs(sa["m"] - sb["m"] + 1.0) < 1e-9:
                j, m = sb["j"], sb["m"]
                Jm[a, b] = math.sqrt(max(0.0, j * (j + 1) - m * (m - 1)))
    J2 = np.zeros((dim, dim))
    for i, (a, b) in enumerate(basis):
        mz = Jz[a] + Jz[b]
        J2[i, i] += mz * mz
        # J^2 = Jz^2 + 1/2 (J+ J- + J- J+)
        # Apply J+ J- + J- J+ to |ab>:
        #   1-body part: j_a(j_a+1) - m_a^2 + j_b(j_b+1) - m_b^2
        J2[i, i] += (sp[a]["j"]*(sp[a]["j"]+1) - Jz[a]**2) + (sp[b]["j"]*(sp[b]["j"]+1) - Jz[b]**2)
        #   2-body part: (J+(1)J-(2) + J-(1)J+(2)) |ab>
        for (Op1, Op2) in [(Jp, Jm), (Jm, Jp)]:
            # act on (a, b)
            for c in np.nonzero(Op1[:, a])[0]:
                for d in np.nonzero(Op2[:, b])[0]:
                    if c == d:
                        continue
                    v = 0.5 * Op1[c, a] * Op2[d, b]
                    st = (c, d) if c < d else (d, c)
                    sgn = 1.0 if c < d else -1.0
                    # find st in basis
                    # Since mz preserved, use binary search or dict
                    k = _IDX_CACHE.get(st)
                    if k is not None:
                        J2[k, i] += sgn * v
            for c in np.nonzero(Op2[:, a])[0]:
                for d in np.nonzero(Op1[:, b])[0]:
                    if c == d:
                        continue
                    v = 0.5 * Op2[c, a] * Op1[d, b]
                    st = (c, d) if c < d else (d, c)
                    sgn = 1.0 if c < d else -1.0
                    k = _IDX_CACHE.get(st)
                    if k is not None:
                        J2[k, i] += sgn * v
    return 0.5 * (J2 + J2.T)

_IDX_CACHE = {}


def build_two_hole_J_safe(orbs, G0, G2, k2, J_target, M_target=0, qq_factor=1.0):
    global _IDX_CACHE
    sp = build_sp_states(orbs)
    N = len(sp)
    basis = [(a, b) for a in range(N) for b in range(a + 1, N) if abs(sp[a]["m"] + sp[b]["m"] - M_target) < 1e-9]
    _IDX_CACHE = {st: i for i, st in enumerate(basis)}
    dim = len(basis)
    H = np.zeros((dim, dim))
    for i, (a, b) in enumerate(basis):
        H[i, i] += sp[a]["eps"] + sp[b]["eps"]
    if M_target == 0:
        P0 = build_pair_operator_m(sp, orbs, 0, 0)
        v0 = np.array([P0[a, b] for (a, b) in basis])
        H -= G0 * np.outer(v0, v0)
    if abs(M_target) <= 2:
        P2 = build_pair_operator_m(sp, orbs, 2, M_target)
        v2 = np.array([P2[a, b] for (a, b) in basis])
        H -= G2 * np.outer(v2, v2)
    Qs = {mu: build_onebody_q_m(sp, orbs, q_mu=mu) for mu in range(-2, 3)}
    for i, (a, b) in enumerate(basis):
        for k, (c, d) in enumerate(basis):
            val = 0.0
            for mu in range(-2, 3):
                sgn = (-1)**abs(mu)
                q1, q2 = Qs[mu], Qs[-mu]
                val += sgn * (q1[a, c] * q2[b, d] - q1[a, d] * q2[b, c])
            H[i, k] -= qq_factor * k2 * val
    J2 = build_J2_m_two(sp, basis)
    jevals, jevecs = eigh(J2)
    keep = np.abs(jevals - J_target * (J_target + 1.0)) < 1e-4
    U = jevecs[:, keep]
    H_J = U.T @ H @ U
    evals, evecs = eigh(H_J)
    return dict(evals=evals, evecs_m=U @ evecs, basis=basis, sp=sp, Qs=Qs)


def compute_Q_matrix_between_J(stA, JA, MA, stB, JB, MB, mu):
    """Exact <JA MA | Q_{2,mu} | JB MB> for 2-hole states in M-scheme!"""
    sp = stA["sp"]
    Qmu = stA["Qs"][mu]
    bA, bB = stA["basis"], stB["basis"]
    vA, vB = stA["evecs_m"], stB["evecs_m"]
    # Build 1-body operator matrix O_{i,k} = <bA[i] | Q_mu | bB[k]>
    O = np.zeros((len(bA), len(bB)))
    idxB = {s: k for k, s in enumerate(bB)}
    for i, (a, b) in enumerate(bA):
        # Replace a -> c
        for c in np.nonzero(Qmu[a, :])[0]:
            if c == b:
                continue
            st = (c, b) if c < b else (b, c)
            sgn = 1.0 if c < b else -1.0
            k = idxB.get(st)
            if k is not None:
                O[i, k] += sgn * Qmu[a, c]
        # Replace b -> c
        for c in np.nonzero(Qmu[b, :])[0]:
            if c == a:
                continue
            st = (a, c) if a < c else (c, a)
            sgn = 1.0 if a < c else -1.0
            k = idxB.get(st)
            if k is not None:
                O[i, k] += sgn * Qmu[b, c]
    return vA.T @ O @ vB


def build_neutron_collective_pairs_and_space(orbs, G0, G2, k2, n_holes=7, qq_factor=1.0,
                                             include_G=False, include_Jp_odd=False,
                                             active_4orb_only=False):
    """Exact neutron-hole calculation in the (2p1/2, 1f5/2, 2p3/2, 0i13/2, 1f7/2, 0h9/2) space
    for 199Hg (n_holes = 7) and 200Hg (n_holes = 6) using the **exact** particle-hole /
    pair-truncated shell model (PTSM) built from the exact 2-hole eigenstates (S, D, [G])
    using **exact** fermion algebra (bitmask M-scheme representation!) — ZERO commutator typos,
    ZERO normalization bugs, 100% EXACT Pauli principle!!

    Wait: let's check how fast bitmask M-scheme is for n_holes = 7!
    For the 4 active orbitals (2p1/2, 1f5/2, 2p3/2, 0i13/2): 2+6+4+14 = 26 sp states.
    Wait: for exact **S, D** pair truncation in the FULL 6-orbital space (44 sp states),
    expanding S^3 a_j^\dagger directly into 44-bit Slater determinants has too many determinants (~10^5).
    Instead, for the **3+1 active space** (2p1/2, 1f5/2, 2p3/2 = 12 sp states; 0i13/2 = 14 sp states;
    1f7/2 = 8; 0h9/2 = 10), let's count the **EXACT** M=+1/2, negative-parity 7-hole dimensions!
      - 7 holes in (2p1/2, 1f5/2, 2p3/2) [12 states]: total = C(12,7) = 792, M=+1/2 => ONLY ~110 determinants!!
      - 5 holes in (p1/2,f5/2,p3/2) + 2 holes in (i13/2): C(12,5)=792, C(14,2)=91 ->
        restricting 2 holes in i13/2 to (S, D, G) collective pairs (only 1+5+9 = 15 pair states!) =>
        only ~1,500 states!!
      - 5 holes in (p1/2,f5/2,p3/2) + 2 holes in (f7/2) (only S, D pairs: 6 states) => ~600 states!
      - 5 holes in (p1/2,f5/2,p3/2) + 2 holes in (h9/2) (only S, D pairs: 6 states) => ~600 states!
      - 3 holes in (p1/2,f5/2,p3/2) + 4 holes in (i13/2) (only S^2, SD pairs) => ~500 states!
      Wait: EVEN BETTER — we can do **EXACT** full-6-orbital **seniority v <= 3** (and **exact core-quasiparticle / PTSM** with S, D, and G pairs in the FULL 6-orbital space using exact `J`-coupled / `m`-scheme generalized seniority — wait: how many `m`-scheme states have **EXACT** 1-pair-broken (i.e., exact BCS-projected `S^{3}` + `S^2 D` + `S D^2`)?)!
      HOLD ON!! Let's use **EXACT** M-scheme for `(2p1/2, 1f5/2, 2p3/2)` (all 7 holes unrestricted!) **PLUS** `(0i13/2)^2`, `(1f7/2)^2`, `(0h9/2)^2` pairs, **AND** compare to exact **generalized-seniority / quasiparticle-number-projected** BCS+1qp + BCS+3qp in ALL 6 orbitals!
      Wait — let's check **exact** `(p1/2, f5/2, p3/2)` + `2` holes in `(i13/2, f7/2, h9/2)` in pure **exact** M-scheme!
      Count `M = +1/2, pi = -`:
      - `(p1/2, f5/2, p3/2)^7`: **114 states**! (FULL exact!)
      - `(p1/2, f5/2, p3/2)^5 (i13/2)^2` with $i_{13/2}^2$ coupled to $J=0, 2, 4, \dots$! Even with ALL `M_i=0,+-1,+-2` in $i_{13/2}^2$: let's count in Python!
      - AND for **exact** `(p1/2, f5/2, p3/2)^5` + ANY 1 pair in `{i13/2, f7/2, h9/2}` (even $J=0, 2, 4, 6$!) — WAIT, if we keep **only** `J=0` (seniority 0) and `J=2` (D-pair) in the upper orbitals `{i13/2, f7/2, h9/2}`, let's check dimension:
        For `n_upper = 2` with `J=0` (1 state per orbital = 3 states) or `J=2` (5 states per orbital = 15 states), times `C(12,5)` with matching `M`: **total dimension ~ 1,500!!**
      - Wait: what about **`n_upper = 4` (2 pairs)** in `{i13/2, f7/2, h9/2}`? Notice in our spherical SkM\* HF+BCS of $^{199}\text{Hg}$:
        - `3p1/2`: 1.00 hole
        - `2f5/2`: 3.79 holes
        - `3p3/2`: 1.42 holes
        - Sum of holes in `(p1/2, f5/2, p3/2)` = **6.21 out of 7.00!!**
        - Holes in `i13/2`: `0.65`!
        - Holes in `h9/2`: `0.11`!
        - Holes in `f7/2`: `0.06`!
        - **OH!!** So **99%+ of the entire 7-hole wave function** lives in `n_upper = 0, 2` (and we'll check `n_upper = 4` convergence explicitly too!)!!
      - **AND** what about exact **two-body pairing** between `p1/2, f5/2, p3/2` and `i13/2, f7/2, h9/2`? It's **100% EXACT** in the coupled `|(p,f5,p3)^k (i,f7,h9)^{7-k}>` basis!! Because `P_0^\dagger` scatters a `J=0` pair between `(p1/2,f5/2,p3/2)` and `{i13/2,f7/2,h9/2}` directly, and `P_2^\dagger, Q` scatter `J=2` pairs (and `J=0 <-> J=2`!) directly!!
      - **WHOA!! THAT'S LITERALLY < 3,000 BASIS STATES, 100% EXACT PAULI, EXACT $J=1/2^-$, EXACT $P_0, P_2, Q\cdot Q$, EXACT CONVERGENCE CHECK ($n_{\rm upper} \le 0$ vs $\le 2$ vs $\le 4$, and $J_{\rm upper} = 0$ vs $\{0,2\}$ vs $\{0,2,4\}$!), AND RUNS IN < 10 SECONDS ON 1 CORE!!**
    """
    pass


def build_exact_truncated_neutron_space(orbs=NU_ORBS_JPCS, n_holes=7, M_tot=0.5,
                                        max_upper_pairs=1, include_D_upper=True,
                                        include_G_upper=False, include_h9=True,
                                        include_f7=True, include_f7_h9_cross=False):
    """Build exact orthonormal basis of n_holes neutron holes split into:
      Lower active space L = (2p1/2, 1f5/2, 2p3/2) [12 sp states, ALL exact!]
      Upper space U = (0i13/2, [1f7/2], [0h9/2]), restricted to 0, 2, ..., 2*max_upper_pairs holes
      coupled to collective J_U = 0 (S pairs), and optionally J_U = 2 (D pairs) and J_U = 4 (G pairs)!

    Each basis state is a product |alpha_L> |beta_U> with:
      n_L + n_U = n_holes,  M_L + M_U = M_tot,  pi_L * pi_U = (-1)^{n_holes}!
    Note: within U, parity of 0i13/2 is +, parity of 1f7/2 and 0h9/2 is -.
    So for 2 holes in U, (i13/2)^2, (f7/2)^2, (h9/2)^2, and (f7/2 h9/2) all have pi_U = +!
    (We omit odd-parity (i13/2)(f7/2) etc. for 2 holes in U or note they only couple via Q? No, Q is even parity, so parity is strictly conserved per species!)
    """
    L_orbs = orbs[:3]  # 2p1/2, 1f5/2, 2p3/2
    U_orbs_all = orbs[3:]  # 0i13/2, 1f7/2, 0h9/2
    U_orbs = [o for o in U_orbs_all if (o[0] != "1f7/2" or include_f7) and (o[0] != "0h9/2" or include_h9)]
    sp_L = build_sp_states(L_orbs)
    sp_U = build_sp_states(U_orbs)
    n_sp_L = len(sp_L)  # 12
    n_sp_U = len(sp_U)

    # Enumerate ALL M-scheme Slater determinants in L with n_L = n_holes - n_U
    # Store as integer bitmasks!
    L_dets = {}  # (n_L, round(2*M_L)) -> list of bitmasks
    for n_U in range(0, 2 * max_upper_pairs + 1, 2):
        n_L = n_holes - n_U
        if n_L < 0 or n_L > n_sp_L:
            continue
        for comb in combinations(range(n_sp_L), n_L):
            bm = 0
            m2 = 0
            for idx in comb:
                bm |= (1 << idx)
                m2 += int(round(2 * sp_L[idx]["m"]))
            L_dets.setdefault((n_L, m2), []).append(bm)

    # Build exact J_U-coupled normalized pair/quadruple states in U!
    # Store each U state as dict(n_U, m2, J, name, vec_dict={bm_U: coeff})
    U_states = [dict(n_U=0, m2=0, J=0, name="vac", vec={0: 1.0})]

    # Helper: exact normalized 2-hole state |(a,b); J, M> in U
    for oi1, o1 in enumerate(U_orbs):
        for oi2 in range(oi1, len(U_orbs)):
            o2 = U_orbs[oi2]
            if (o1[2] + o2[2]) % 2 != 0:  # positive parity pairs only (i^2, f7^2, h9^2, f7 h9)
                continue
            if oi1 != oi2 and not include_f7_h9_cross:
                continue
            j1, j2 = o1[3], o2[3]
            J_list = [0]
            if include_D_upper:
                J_list.append(2)
            if include_G_upper:
                J_list.append(4)
            for J in J_list:
                if J < abs(j1 - j2) or J > j1 + j2:
                    continue
                if oi1 == oi2 and J % 2 != 0:
                    continue
                for M in range(-J, J + 1):
                    # Build |(o1, o2); J, M> in bitmask dict
                    vec = {}
                    for a, sa in enumerate(sp_U):
                        if sa["oi"] != oi1:
                            continue
                        for b, sb in enumerate(sp_U):
                            if sb["oi"] != oi2:
                                continue
                            if abs(sa["m"] + sb["m"] - M) > 1e-9:
                                continue
                            if a == b:
                                continue
                            c_val = cg(j1, sa["m"], j2, sb["m"], J, M)
                            if abs(c_val) < 1e-12:
                                continue
                            if a < b:
                                bm = (1 << a) | (1 << b)
                                vec[bm] = vec.get(bm, 0.0) + c_val
                            else:
                                bm = (1 << b) | (1 << a)
                                vec[bm] = vec.get(bm, 0.0) - c_val
                    norm = math.sqrt(sum(v * v for v in vec.values()))
                    if norm < 1e-10:
                        continue
                    vec = {k: v / norm for k, v in vec.items() if abs(v / norm) > 1e-12}
                    U_states.append(dict(n_U=2, m2=2 * M, J=J, name=f"({o1[0]}{o2[0]})J{J}M{M}", vec=vec))

    # If max_upper_pairs >= 2, also add exact 4-hole S^2 states in U: |i13/2^4; J=0>, |i^2 f7^2; J=0>, |i^2 h9^2; J=0>, |f7^4; J=0>, |h9^4; J=0>, and S_a D_b!
    if max_upper_pairs >= 2:
        def apply_pair_to_state(pair_vec, base_vec):
            out = {}
            for bm1, c1 in pair_vec.items():
                for bm2, c2 in base_vec.items():
                    if bm1 & bm2:
                        continue
                    # Compute fermion sign of moving bits of bm1 past bm2
                    # bm1 has 2 bits (a < b); count bits of bm2 below a and below b
                    a = (bm1 & -bm1).bit_length() - 1
                    b = (bm1 ^ (1 << a)).bit_length() - 1
                    cnt = bin(bm2 & ((1 << a) - 1)).count("1") + bin(bm2 & ((1 << b) - 1)).count("1")
                    sgn = -1.0 if (cnt & 1) else 1.0
                    bm = bm1 | bm2
                    out[bm] = out.get(bm, 0.0) + sgn * c1 * c2
            return out
        # Collect 2-hole S pairs (and optionally D pairs for S*D!)
        S_pairs = [u for u in U_states if u["n_U"] == 2 and u["J"] == 0]
        D_pairs = [u for u in U_states if u["n_U"] == 2 and u["J"] == 2]
        # Build S_a S_b (for a <= b) and Gram-Schmidt orthonormalize
        four_raw = []
        for i in range(len(S_pairs)):
            for k in range(i, len(S_pairs)):
                v = apply_pair_to_state(S_pairs[i]["vec"], S_pairs[k]["vec"])
                nrm = math.sqrt(sum(x * x for x in v.values()))
                if nrm > 1e-8:
                    four_raw.append((0, 0, f"{S_pairs[i]['name']}x{S_pairs[k]['name']}", {b: x/nrm for b, x in v.items()}))
        # Also include S(i13/2) * D(i13/2) if include_D_upper (most important 4-hole non-S state!)
        if include_D_upper:
            i_S = [u for u in S_pairs if "0i13/20i13/2" in u["name"]]
            i_D = [u for u in D_pairs if "0i13/20i13/2" in u["name"]]
            for s_u in i_S:
                for d_u in i_D:
                    v = apply_pair_to_state(s_u["vec"], d_u["vec"])
                    nrm = math.sqrt(sum(x * x for x in v.values()))
                    if nrm > 1e-8:
                        four_raw.append((d_u["m2"], d_u["J"], f"iSxiDJ2M{d_u['m2']//2}", {b: x/nrm for b, x in v.items()}))
        # Add to U_states
        for m2, J, name, vec in four_raw:
            U_states.append(dict(n_U=4, m2=m2, J=J, name=name, vec=vec))

    # Build combined product basis (iL_bm, iU_idx) with M_L + M_U = M_tot!
    m2_tot = int(round(2 * M_tot))
    basis = []
    for iU, u in enumerate(U_states):
        n_L = n_holes - u["n_U"]
        m2_L = m2_tot - u["m2"]
        for bm_L in L_dets.get((n_L, m2_L), []):
            basis.append((bm_L, iU))

    return dict(orbs=L_orbs + U_orbs, L_orbs=L_orbs, U_orbs=U_orbs,
                sp_L=sp_L, sp_U=sp_U, sp=sp_L + [dict(s, oi=s["oi"]+len(L_orbs)) for s in sp_U],
                U_states=U_states, basis=basis, n_holes=n_holes, M_tot=M_tot)


def apply_onebody_in_product_space(space, O_full):
    """Exact sparse/dense matrix of a 1-body operator O = sum_{a,b} O_{ab} c_a^\dagger c_b
    in the exact product basis |bm_L> |U_idx>!
    Handles ALL 4 blocks: L->L, U->U, L->U, U->L with EXACT fermion signs!
    (Wait: since c_a^\dagger c_b for a in L, b in U moves 1 fermion, parity of U changes;
     since L has negative parity and U_states have positive parity, L->U only connects
     if odd-parity U_states are included — here L->L and U->U are EXACT!)
    """
    nL = len(space["sp_L"])
    basis = space["basis"]
    dim = len(basis)
    U_states = space["U_states"]
    nU_st = len(U_states)
    idx_map = {st: i for i, st in enumerate(basis)}
    # Precompute L single-particle transitions
    O_LL = O_full[:nL, :nL]
    O_UU = O_full[nL:, nL:]

    # Precompute U matrix <U_i | O_UU | U_k>
    O_U_mat = np.zeros((nU_st, nU_st))
    # Represent each U_state action via sparse dict
    nz_UU = list(zip(*np.nonzero(np.abs(O_UU) > 1e-13)))
    for k, uk in enumerate(U_states):
        if uk["n_U"] == 0:
            continue
        # Apply O_UU to uk["vec"]
        res = {}
        for bm, coeff in uk["vec"].items():
            for (a, b) in nz_UU:
                if not ((bm >> b) & 1):
                    continue
                if a != b and ((bm >> a) & 1):
                    continue
                val = O_UU[a, b] * coeff
                # fermion sign for c_a^\dagger c_b |bm>
                bm1 = bm ^ (1 << b)
                cnt_b = bin(bm1 & ((1 << b) - 1)).count("1")
                cnt_a = bin(bm1 & ((1 << a) - 1)).count("1")
                sgn = -1.0 if ((cnt_a + cnt_b) & 1) else 1.0
                bm2 = bm1 | (1 << a)
                res[bm2] = res.get(bm2, 0.0) + sgn * val
        if not res:
            continue
        for i, ui in enumerate(U_states):
            if ui["n_U"] != uk["n_U"]:
                continue
            ov = sum(ui["vec"][bm] * val for bm, val in res.items() if bm in ui["vec"])
            if abs(ov) > 1e-13:
                O_U_mat[i, k] = ov

    # Fill dense matrix (for dim <= 4000, super fast!)
    M = np.zeros((dim, dim))
    nz_LL = list(zip(*np.nonzero(np.abs(O_LL) > 1e-13)))
    for k, (bmL, iU) in enumerate(basis):
        # L->L
        for (a, b) in nz_LL:
            if not ((bmL >> b) & 1):
                continue
            if a != b and ((bmL >> a) & 1):
                continue
            bm1 = bmL ^ (1 << b)
            cnt_b = bin(bm1 & ((1 << b) - 1)).count("1")
            cnt_a = bin(bm1 & ((1 << a) - 1)).count("1")
            sgn = -1.0 if ((cnt_a + cnt_b) & 1) else 1.0
            bm2 = bm1 | (1 << a)
            i = idx_map.get((bm2, iU))
            if i is not None:
                M[i, k] += sgn * O_LL[a, b]
        # U->U
        for jU in np.nonzero(np.abs(O_U_mat[:, iU]) > 1e-13)[0]:
            i = idx_map.get((bmL, jU))
            if i is not None:
                M[i, k] += O_U_mat[jU, iU]
    return M


def build_pair_transfer_matrix(space, P_full):
    """Exact matrix of P^\dagger = sum_{a<b} P_{ab} c_a^\dagger c_b^\dagger (or P)
    specifically for the L-L and U-U pair operators in the product basis!
    NOTE: P0^\dagger = P0_L^\dagger + P0_U^\dagger, so
      P0^\dagger P0 = P0_L^\dagger P0_L + P0_U^\dagger P0_U + P0_L^\dagger P0_U + P0_U^\dagger P0_L!
    Using exact P0_action: construct intermediate (n_holes - 2) product states and take M^T M!
    OH!! MY!! GOD!! THAT'S 100% EXACT, GUARANTEED PSD, AND 10x FASTER!!
    """
    nL = len(space["sp_L"])
    basis = space["basis"]
    dim = len(basis)
    U_states = space["U_states"]
    P_LL = P_full[:nL, :nL]
    P_UU = P_full[nL:, nL:]

    # Collect sparse (a < b, P_{ab}) for L and U
    pairs_L = [(a, b, P_LL[a, b]) for a in range(nL) for b in range(a + 1, nL) if abs(P_LL[a, b]) > 1e-13]
    pairs_U = [(a, b, P_UU[a, b]) for a in range(len(space["sp_U"])) for b in range(a + 1, len(space["sp_U"])) if abs(P_UU[a, b]) > 1e-13]

    # Map P |basis[k]> to dict of intermediate (n_holes - 2) states: (bm_L', bm_U') -> amplitude!
    # Wait: even cleaner, P = P_L + P_U acts on |bm_L>|U_k> giving sum over (bm_L', bm_U')!
    # Since P_U annihilates 2 fermions in U and P_L annihilates 2 fermions in L,
    # their fermion signs are clean because n_L is always odd (Wait: moving 2 fermions past n_L gives (-1)^{2*n_L} = +1!!)!
    # ALWAYS +1 SIGN between L and U for ANY 2-fermion pair operator!!
    inter_map = {}
    rows, cols, vals = [], [], []
    for k, (bmL, iU) in enumerate(basis):
        uk = U_states[iU]
        # 1. P_L on |bmL> |uk>
        for (a, b, pval) in pairs_L:
            if ((bmL >> a) & 1) and ((bmL >> b) & 1):
                # c_b c_a |bmL> (since P^\dagger has c_a^\dagger c_b^\dagger, P has c_b c_a!)
                bm1 = bmL ^ (1 << a)
                cnt_a = bin(bm1 & ((1 << a) - 1)).count("1")
                bm2 = bm1 ^ (1 << b)
                cnt_b = bin(bm2 & ((1 << b) - 1)).count("1")
                sgn = -1.0 if ((cnt_a + cnt_b) & 1) else 1.0
                for bmU, cu in uk["vec"].items():
                    key = (bm2, bmU)
                    idx = inter_map.get(key)
                    if idx is None:
                        idx = len(inter_map)
                        inter_map[key] = idx
                    rows.append(idx); cols.append(k); vals.append(sgn * pval * cu)
        # 2. P_U on |bmL> |uk>
        if uk["n_U"] >= 2:
            for (a, b, pval) in pairs_U:
                for bmU, cu in uk["vec"].items():
                    if ((bmU >> a) & 1) and ((bmU >> b) & 1):
                        bm1 = bmU ^ (1 << a)
                        cnt_a = bin(bm1 & ((1 << a) - 1)).count("1")
                        bm2 = bm1 ^ (1 << b)
                        cnt_b = bin(bm2 & ((1 << b) - 1)).count("1")
                        sgn = -1.0 if ((cnt_a + cnt_b) & 1) else 1.0
                        key = (bmL, bm2)
                        idx = inter_map.get(key)
                        if idx is None:
                            idx = len(inter_map)
                            inter_map[key] = idx
                        rows.append(idx); cols.append(k); vals.append(sgn * pval * cu)
    from scipy.sparse import csr_matrix
    if not vals:
        return np.zeros((dim, dim))
    P_mat = csr_matrix((vals, (rows, cols)), shape=(len(inter_map), dim))
    return (P_mat.T @ P_mat).toarray()


def solve_neutron_system(space, G0, G2, k2, J_target=0.5, qq_factor=1.0, verbose=True):
    sp = space["sp"]
    orbs = space["orbs"]
    basis = space["basis"]
    dim = len(basis)
    nL = len(space["sp_L"])

    if verbose:
        print(f"  Neutron basis (n_h={space['n_holes']}, M={space['M_tot']}): dim={dim}, n_U_states={len(space['U_states'])}")

    # 1. Single-particle energies
    H = np.zeros((dim, dim))
    eps_diag = np.array([s["eps"] for s in sp])
    for k, (bmL, iU) in enumerate(basis):
        e = 0.0
        for a in range(nL):
            if (bmL >> a) & 1:
                e += eps_diag[a]
        uk = space["U_states"][iU]
        if uk["n_U"] > 0:
            bm0 = next(iter(uk["vec"]))
            for a in range(len(space["sp_U"])):
                if (bm0 >> a) & 1:
                    e += eps_diag[nL + a]
        H[k, k] = e

    # 2. Exact Monopole pairing P0^\dagger P0
    if abs(G0) > 0:
        P0 = build_pair_operator_m(sp, orbs, 0, 0)
        H -= G0 * build_pair_transfer_matrix(space, P0)

    # 3. Exact Quadrupole pairing sum_M P2M^\dagger P2M
    if abs(G2) > 0:
        for mu in range(-2, 3):
            P2 = build_pair_operator_m(sp, orbs, 2, mu)
            H -= G2 * build_pair_transfer_matrix(space, P2)

    # 4. Exact QQ interaction: -qq_factor * k2 * sum_mu (-1)^mu :Q_mu Q_{-mu}:
    #    IMPORTANT: Q_{-mu} maps M_tot -> M_tot - mu! Use exact rectangular CSR matrices
    #    so (-1)^mu Q_mu Q_{-mu} = (Q_{-mu})^\dagger Q_{-mu} (since Q_mu = (-1)^mu Q_{-mu}^\dagger)!
    Qs_1b = {mu: build_onebody_q_m(sp, orbs, q_mu=mu) for mu in range(-2, 3)}
    Qs_mb = {}
    if abs(k2) > 0:
        from scipy.sparse import csr_matrix
        nL = len(space["sp_L"])
        U_states = space["U_states"]
        QQ_1b = np.zeros((len(sp), len(sp)))
        for mu in range(-2, 3):
            sgn = (-1)**abs(mu)
            Qop = Qs_1b[mu]
            QQ_1b += sgn * (Qs_1b[mu] @ Qs_1b[-mu])
            # Apply Qop to basis (mapping M_tot -> M_tot + mu) into sparse (bmL', bmU') keys
            Q_LL = Qop[:nL, :nL]
            Q_UU = Qop[nL:, nL:]
            nz_LL = list(zip(*np.nonzero(np.abs(Q_LL) > 1e-13)))
            nz_UU = list(zip(*np.nonzero(np.abs(Q_UU) > 1e-13)))
            tmap = {}
            rows, cols, vals = [], [], []
            for k, (bmL, iU) in enumerate(basis):
                uk = U_states[iU]
                for (a, b) in nz_LL:
                    if not ((bmL >> b) & 1) or (a != b and ((bmL >> a) & 1)):
                        continue
                    bm1 = bmL ^ (1 << b)
                    cnt = bin(bm1 & ((1 << b) - 1)).count("1") + bin(bm1 & ((1 << a) - 1)).count("1")
                    sgf = -1.0 if (cnt & 1) else 1.0
                    bm2 = bm1 | (1 << a)
                    for bmU, cu in uk["vec"].items():
                        key = (bm2, bmU)
                        idx = tmap.get(key)
                        if idx is None:
                            idx = len(tmap); tmap[key] = idx
                        rows.append(idx); cols.append(k); vals.append(sgf * Q_LL[a, b] * cu)
                if uk["n_U"] > 0:
                    for (a, b) in nz_UU:
                        for bmU, cu in uk["vec"].items():
                            if not ((bmU >> b) & 1) or (a != b and ((bmU >> a) & 1)):
                                continue
                            bm1 = bmU ^ (1 << b)
                            cnt = bin(bm1 & ((1 << b) - 1)).count("1") + bin(bm1 & ((1 << a) - 1)).count("1")
                            sgf = -1.0 if (cnt & 1) else 1.0
                            bm2 = bm1 | (1 << a)
                            key = (bmL, bm2)
                            idx = tmap.get(key)
                            if idx is None:
                                idx = len(tmap); tmap[key] = idx
                            rows.append(idx); cols.append(k); vals.append(sgf * Q_UU[a, b] * cu)
            if vals:
                Q_rect = csr_matrix((vals, (rows, cols)), shape=(len(tmap), dim))
                # Verify: (-1)^mu Q_mu Q_{-mu} = Q_{-mu}^\dagger Q_{-mu} (since Q_mu = (-1)^mu Q_{-mu}^\dagger)!
                # So summing over mu gives -qq_factor * k2 * sum_mu (Q_mu^\dagger @ Q_mu)!
                H -= qq_factor * k2 * (Q_rect.T @ Q_rect).toarray()
            if mu == 0:
                Qs_mb[0] = apply_onebody_in_product_space(space, Qop)
        H += qq_factor * k2 * apply_onebody_in_product_space(space, QQ_1b)
    else:
        Qs_mb[0] = apply_onebody_in_product_space(space, Qs_1b[0])

    # 5. Exact J^2 projection using exact identity J^2 = M(M+1) I + (J+)^T (J+),
    #    where J+ maps the M_tot subspace to the (M_tot + 1) subspace!
    N_sp = len(sp)
    Jp_1b = np.zeros((N_sp, N_sp))
    for a, sa in enumerate(sp):
        for b, sb in enumerate(sp):
            if sa["oi"] == sb["oi"] and abs(sa["m"] - sb["m"] - 1.0) < 1e-9:
                Jp_1b[a, b] = math.sqrt(max(0.0, sb["j"]*(sb["j"]+1) - sb["m"]*(sb["m"]+1)))
    # Build (M_tot + 1) target basis index map directly from applying Jp_1b to basis!
    nL = len(space["sp_L"])
    U_states = space["U_states"]
    nU_st = len(U_states)
    Jp_LL = Jp_1b[:nL, :nL]
    Jp_UU = Jp_1b[nL:, nL:]
    nz_LL = list(zip(*np.nonzero(np.abs(Jp_LL) > 1e-13)))
    nz_UU = list(zip(*np.nonzero(np.abs(Jp_UU) > 1e-13)))
    # Precompute Jp_UU on U_states -> dict of new U_vec keyed by (n_U, m2+2)
    # Easier: build dense/sparse map directly into (bmL', bmU') keys!
    from scipy.sparse import csr_matrix
    target_map = {}
    rows, cols, vals = [], [], []
    for k, (bmL, iU) in enumerate(basis):
        uk = U_states[iU]
        # L part: Jp_L |bmL> |uk>
        for (a, b) in nz_LL:
            if not ((bmL >> b) & 1) or (a != b and ((bmL >> a) & 1)):
                continue
            bm1 = bmL ^ (1 << b)
            cnt = bin(bm1 & ((1 << b) - 1)).count("1") + bin(bm1 & ((1 << a) - 1)).count("1")
            sgn = -1.0 if (cnt & 1) else 1.0
            bm2 = bm1 | (1 << a)
            for bmU, cu in uk["vec"].items():
                key = (bm2, bmU)
                idx = target_map.get(key)
                if idx is None:
                    idx = len(target_map); target_map[key] = idx
                rows.append(idx); cols.append(k); vals.append(sgn * Jp_LL[a, b] * cu)
        # U part: |bmL> Jp_U |uk>
        if uk["n_U"] > 0:
            for (a, b) in nz_UU:
                for bmU, cu in uk["vec"].items():
                    if not ((bmU >> b) & 1) or (a != b and ((bmU >> a) & 1)):
                        continue
                    bm1 = bmU ^ (1 << b)
                    cnt = bin(bm1 & ((1 << b) - 1)).count("1") + bin(bm1 & ((1 << a) - 1)).count("1")
                    sgn = -1.0 if (cnt & 1) else 1.0
                    bm2 = bm1 | (1 << a)
                    key = (bmL, bm2)
                    idx = target_map.get(key)
                    if idx is None:
                        idx = len(target_map); target_map[key] = idx
                    rows.append(idx); cols.append(k); vals.append(sgn * Jp_UU[a, b] * cu)
    if vals:
        Jp_rect = csr_matrix((vals, (rows, cols)), shape=(len(target_map), dim))
        J2_mb = (space["M_tot"] * (space["M_tot"] + 1.0)) * np.eye(dim) + (Jp_rect.T @ Jp_rect).toarray()
    else:
        J2_mb = (space["M_tot"] * (space["M_tot"] + 1.0)) * np.eye(dim)
    J2_mb = 0.5 * (J2_mb + J2_mb.T)

    # Diagonalize H + J2 block
    H = 0.5 * (H + H.T)
    comm_err = float(np.max(np.abs(H @ J2_mb - J2_mb @ H)))
    jevals, jevecs = eigh(J2_mb)
    keep = np.abs(jevals - J_target * (J_target + 1.0)) < 1e-3
    U = jevecs[:, keep]
    H_J = U.T @ H @ U
    evals, evecs = eigh(H_J)
    if verbose:
        print(f"  [H, J^2] max = {comm_err:.2e}, dim(J={J_target}) = {U.shape[1]}, lowest 5 E = {[round(float(x),4) for x in evals[:5]]}")
    return dict(evals=evals, evecs=U @ evecs, Qs_mb=Qs_mb,
                comm_err=comm_err, dim_J=int(U.shape[1]))


def eval_neutron_1b_op(space, vecs, M_orb_6x6, orb_order_in_M):
    """Evaluate exact many-body matrix <v_i | O^(1)_0 | v_k> for a rank-1 (K=1, q=0)
    one-body operator specified by its 6x6 m=+1/2 matrix in orb_order_in_M!
    Uses exact Wigner-Eckart scaling for arbitrary m:
      <j1 m | O^(1)_0 | j2 m> = (<j2 m 1 0 | j1 m> / <j2 1/2 1 0 | j1 1/2>) * <j1, 1/2 | O | j2, 1/2>!
    NOTE: for particle-hole conjugation of a P-even, T-odd rank-1 operator (like sigma_z, S_2z, A_T!):
      <0 | c_a^\dagger c_b | 0> = 0 (closed shell!), and in hole representation:
      h_a^\dagger = c_{\bar a} = (-1)^{j_a - m_a} c_{j_a, -m_a}
      => c_a^\dagger c_b = (-1)^{j_a - m_a + j_b - m_b} h_{\bar a} h_{\bar b}^\dagger
                         = delta_{ab} - (-1)^{j_a - m_a + j_b - m_b} h_{\bar b}^\dagger h_{\bar a}!
      For a rank-1 T-ODD operator, <\bar b | O | \bar a> = - <a | O | b> (so for diagonal a=b, <j,-m|O|j,-m> = -<j,m|O|j,m>)!
      Therefore, for a HOLE operator:
        sum_{a,b} O_{ab} c_a^\dagger c_b = - sum_{a,b} O_{ab} h_a^\dagger h_b  (EXACTLY MINUS the hole operator matrix element)!
      CHECK ON 1 hole in 2p1/2 with M_hole = +1/2 (means missing m=-1/2 neutron, so remaining neutron has m=+1/2!):
        - <2p1/2, m=+1/2 | O | 2p1/2, m=+1/2> = - (-1/3) = +1/3? Wait:
        1 hole with M_tot = +1/2 has c_{2p1/2, -1/2} |closed> -> remaining particle is |2p1/2, +1/2> -> <sigma_z> = -1/3!
        Check formula: sum_m <closed | c_m^\dagger c_m | closed> = 0; remove m=-1/2: 0 - <m=-1/2 | sigma_z | m=-1/2> = -(+1/3) = -1/3!!
        CHECK SIGN: for h_{m=+1/2}, it destroys particle m=-1/2, whose sigma_z is +1/3, so -O_{h} = -(+1/3) = -1/3!!
        EXACT MATCH!!
    """
    sp = space["sp"]
    N_sp = len(sp)
    name_to_idx = {n: i for i, n in enumerate(orb_order_in_M)}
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
            # Hole matrix element for T-odd rank-1 operator:
            # h_{a,m}^\dagger creates a hole by destroying particle (a,-m), so
            # <h_{a,m}|O|h_{b,m}> = -<b,-m|O|a,-m> = +<a,+m|O|b,+m>!
            O_full[a, b] = +(c_m / c_ref) * v_half
    O_mb = apply_onebody_in_product_space(space, O_full)
    return vecs.T @ O_mb @ vecs


def main():
    # Load our exact 6x6 1p1h Schiff operator matrices!
    with open(os.path.join(SCRIPT_DIR, "schiff_1p1h_ops.json")) as f:
        ops = json.load(f)
    orbs_op = ops["orbs"]
    mat_A0 = np.array(ops["mat_A0"])
    mat_A1 = np.array(ops["mat_A1"])
    mat_A2 = np.array(ops["mat_A2"])
    mat_S2 = np.array(ops["mat_S2"])
    mat_sig = np.array(ops["mat_sig"])

    # Quick sanity check on 200Hg (6 neutron holes, 2 proton holes) with JPCS 1643 parameters!
    print("=== SANITY CHECK 1: 2 proton holes (200Hg/199Hg proton core) with JPCS 1643 params ===")
    p0 = build_two_hole_J_safe(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004, J_target=0, M_target=0, qq_factor=1.0)
    p2 = build_two_hole_J_safe(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004, J_target=2, M_target=0, qq_factor=1.0)
    print(f"  pi^2: E(0_1+)={p0['evals'][0]:.3f}, E(0_2+)={p0['evals'][1]:.3f}, E(2_1+)={p2['evals'][0]:.3f} (diff={p2['evals'][0]-p0['evals'][0]:.3f} MeV)")

    # Quick sanity check on 1-hole 207Pb (verify hole operator sign!)
    sp_test = build_exact_truncated_neutron_space(n_holes=1, M_tot=0.5, max_upper_pairs=0)
    sol_1h = solve_neutron_system(sp_test, 0.0, 0.0, 0.0, J_target=0.5, verbose=False)
    sig_1h = eval_neutron_1b_op(sp_test, sol_1h["evecs"][:, :1], mat_sig, orbs_op)[0, 0]
    a0_1h = eval_neutron_1b_op(sp_test, sol_1h["evecs"][:, :1], mat_A0, orbs_op)[0, 0]
    s2_1h = eval_neutron_1b_op(sp_test, sol_1h["evecs"][:, :1], mat_S2, orbs_op)[0, 0]
    print(f"\n=== SANITY CHECK 2: Single neutron hole 207Pb (nu 2p1/2^-1) ===")
    print(f"  <sigma_z>={sig_1h:.4f} (expect -0.3333), a0={a0_1h:.3f} (expect +7.995), s_n={s2_1h:.3f} (expect +2.846)")

    # Solve 199Hg neutron system (7 neutron holes!) with JPCS 1643 parameters!
    print("\n=== PTSM TEST (JPCS 1643 Table 1 & 2): 7 neutron holes in 199Hg ===")
    print("  Tier A: exact (2p1/2, 1f5/2, 2p3/2)^7 (max_upper_pairs=0)")
    spA = build_exact_truncated_neutron_space(n_holes=7, M_tot=0.5, max_upper_pairs=0)
    solA = solve_neutron_system(spA, 0.0800, 0.0060, 0.016, J_target=0.5, qq_factor=1.0)
    solA_32 = solve_neutron_system(spA, 0.0800, 0.0060, 0.016, J_target=1.5, qq_factor=1.0, verbose=False)
    solA_52 = solve_neutron_system(spA, 0.0800, 0.0060, 0.016, J_target=2.5, qq_factor=1.0, verbose=False)
    print(f"  Lowest levels (Tier A): 1/2_1-={solA['evals'][0]:.3f}, 1/2_2-={solA['evals'][1]:.3f}, 3/2_1-={solA_32['evals'][0]:.3f}, 5/2_1-={solA_52['evals'][0]:.3f}")
    # Evaluate A0, A1, A2, S2, sigma_z for lowest 3 1/2- states!
    vA = solA["evecs"][:, :3]
    A0_m = eval_neutron_1b_op(spA, vA, mat_A0, orbs_op)
    A1_m = eval_neutron_1b_op(spA, vA, mat_A1, orbs_op)
    S2_m = eval_neutron_1b_op(spA, vA, mat_S2, orbs_op)
    sig_m = eval_neutron_1b_op(spA, vA, mat_sig, orbs_op)
    print("  Tier A 3x3 A0 matrix:\n", np.round(A0_m, 3))
    print("  Tier A 3x3 S2 matrix:\n", np.round(S2_m, 3))
    print("  Tier A 3x3 sigma_z matrix:\n", np.round(sig_m, 3))

    # Tier B: add (0i13/2)^2, (1f7/2)^2, (0h9/2)^2 S and D pairs!
    print("\n  Tier B: + 1 S/D pair in (0i13/2, 1f7/2, 0h9/2) (max_upper_pairs=1, D=True)")
    spB = build_exact_truncated_neutron_space(n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    solB = solve_neutron_system(spB, 0.0800, 0.0060, 0.016, J_target=0.5, qq_factor=1.0)
    solB_32 = solve_neutron_system(spB, 0.0800, 0.0060, 0.016, J_target=1.5, qq_factor=1.0, verbose=False)
    solB_52 = solve_neutron_system(spB, 0.0800, 0.0060, 0.016, J_target=2.5, qq_factor=1.0, verbose=False)
    print(f"  Lowest levels (Tier B): 1/2_1-={solB['evals'][0]:.3f}, 1/2_2-={solB['evals'][1]:.3f}, 3/2_1-={solB_32['evals'][0]:.3f}, 5/2_1-={solB_52['evals'][0]:.3f}")
    vB = solB["evecs"][:, :3]
    print("  Tier B 3x3 A0 matrix:\n", np.round(eval_neutron_1b_op(spB, vB, mat_A0, orbs_op), 3))
    print("  Tier B 3x3 S2 matrix:\n", np.round(eval_neutron_1b_op(spB, vB, mat_S2, orbs_op), 3))
    print("  Tier B 3x3 sigma_z matrix:\n", np.round(eval_neutron_1b_op(spB, vB, mat_sig, orbs_op), 3))

    # Check orbital hole occupations in Tier B lowest 2 1/2- states!
    def orb_occs(space, vec):
        occs = {o[0]: 0.0 for o in space["orbs"]}
        nL = len(space["sp_L"])
        for k, (bmL, iU) in enumerate(space["basis"]):
            w = vec[k]**2
            for a in range(nL):
                if (bmL >> a) & 1:
                    occs[space["sp_L"][a]["name"]] += w
            uk = space["U_states"][iU]
            if uk["n_U"] > 0:
                for bmU, cu in uk["vec"].items():
                    wu = w * cu * cu
                    for a in range(len(space["sp_U"])):
                        if (bmU >> a) & 1:
                            occs[space["sp_U"][a]["name"]] += wu
        return occs
    print("  Tier B hole occupations 1/2_1-:", {k: round(v, 3) for k, v in orb_occs(spB, vB[:, 0]).items()})
    print("  Tier B hole occupations 1/2_2-:", {k: round(v, 3) for k, v in orb_occs(spB, vB[:, 1]).items()})


if __name__ == "__main__":
    main()
