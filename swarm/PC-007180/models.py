"""Realistic 3D spherical-basis nuclear models (pairing + quadrupole + octupole)
and symmetry-violating transition operators (E1, E2, E3, Schiff-like S_z, PT-odd V_PT).

Single-particle basis: |n, l, j, m> with spherical harmonic oscillator radial functions
and standard Condon-Shortley phases:
    Time reversal: T |n l j m> = (-1)^{l + j - m} |n l j, -m>
    Parity:        Pi |n l j m> = (-1)^l |n l j m>
"""
from __future__ import annotations

from dataclasses import dataclass
from math import gamma, sqrt
from typing import List, Tuple
import numpy as np
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan


@dataclass(frozen=True)
class Orbital:
    n: int       # radial quantum number (0, 1, ...)
    l: int       # orbital angular momentum
    two_j: int   # 2*j (odd integer)
    two_m: int   # 2*m (-two_j, ..., +two_j)

    @property
    def j(self) -> float:
        return 0.5 * self.two_j

    @property
    def m(self) -> float:
        return 0.5 * self.two_m

    @property
    def parity(self) -> int:
        return -1 if (self.l % 2 == 1) else 1

    @property
    def label(self) -> str:
        spdf = "spdfgh"
        return f"{self.n}{spdf[self.l]}{self.two_j}/2({self.two_m:+d}/2)"


def build_basis(shells: List[Tuple[int, int, int]]) -> List[Orbital]:
    """shells: list of (n, l, two_j)."""
    orbs: List[Orbital] = []
    for n, l, two_j in shells:
        for two_m in range(-two_j, two_j + 1, 2):
            orbs.append(Orbital(n, l, two_j, two_m))
    return orbs


def shells_m12() -> List[Tuple[int, int, int]]:
    """M=12 actinide-like dual parity-doublet complex: {0s1/2, 0p1/2, 0p3/2, 0d3/2}."""
    return [(0, 0, 1), (0, 1, 1), (0, 1, 3), (0, 2, 3)]


def shells_m16() -> List[Tuple[int, int, int]]:
    """M=16 larger complex: {0p1/2, 0p3/2, 0d3/2, 0d5/2}."""
    return [(0, 1, 1), (0, 1, 3), (0, 2, 3), (0, 2, 5)]


def ho_radial_me(n1: int, l1: int, n2: int, l2: int, k: int) -> float:
    """Exact 3D harmonic-oscillator radial integral <n1 l1 | r^k | n2 l2> / b^k.
    Implemented explicitly for n1=n2=0 (sufficient for nodeless shells) and throws otherwise.
    """
    if n1 == 0 and n2 == 0:
        return sqrt(4.0 / (gamma(l1 + 1.5) * gamma(l2 + 1.5))) * 0.5 * gamma(0.5 * (l1 + l2 + k + 3))
    raise NotImplementedError("Only n=0 shells implemented")


def _c_lambda_red(l1: int, l2: int, lam: int) -> float:
    """Reduced matrix element <l1 || C_lam || l2> in Edmonds convention:
        <l1 m1 | C_{lam, mu} | l2 m2> = (1/sqrt(2 l1 + 1)) <l2 m2 lam mu | l1 m1> <l1 || C_lam || l2>.
    Using <l1 || C_lam || l2> = sqrt(2 l2 + 1) <l2 0 lam 0 | l1 0>.
    """
    if (l1 + l2 + lam) % 2 != 0:
        return 0.0
    cg0 = float(clebsch_gordan(l2, lam, l1, 0, 0, 0))
    return sqrt(2 * l2 + 1) * cg0


def build_c_lambda(orbs: List[Orbital], lam: int, mu: int, radial_power: int | None = None) -> np.ndarray:
    """Matrix elements <p | r^k C_{lam, mu} | q> computed directly by decoupling
    | (l, 1/2) j m > into | l m_l, 1/2 m_s > to guarantee 100% phase consistency.
    If radial_power is None, radial_power = lam.
    """
    k = lam if radial_power is None else radial_power
    M = len(orbs)
    mat = np.zeros((M, M), dtype=np.complex128)
    for i, o1 in enumerate(orbs):
        for j, o2 in enumerate(orbs):
            if (o1.l + o2.l + lam) % 2 != 0:
                continue
            if o1.two_m - o2.two_m != 2 * mu:
                continue
            rad = ho_radial_me(o1.n, o1.l, o2.n, o2.l, k)
            ang = 0.0
            for two_ms in (-1, 1):
                ml1 = (o1.two_m - two_ms) // 2
                ml2 = (o2.two_m - two_ms) // 2
                if abs(ml1) > o1.l or abs(ml2) > o2.l:
                    continue
                if ml1 - ml2 != mu:
                    continue
                c1 = float(clebsch_gordan(o1.l, Rational(1, 2), Rational(o1.two_j, 2),
                                          ml1, Rational(two_ms, 2), Rational(o1.two_j * 0 + o1.two_m, 2)))
                c2 = float(clebsch_gordan(o2.l, Rational(1, 2), Rational(o2.two_j, 2),
                                          ml2, Rational(two_ms, 2), Rational(o2.two_m, 2)))
                # <l1 ml1 | C_{lam, mu} | l2 ml2> = sqrt((2 l2 + 1)/(2 l1 + 1)) <l2 0 lam 0|l1 0> <l2 ml2 lam mu|l1 ml1>
                clm = sqrt((2 * o2.l + 1) / (2 * o1.l + 1)) \
                    * float(clebsch_gordan(o2.l, lam, o1.l, 0, 0, 0)) \
                    * float(clebsch_gordan(o2.l, lam, o1.l, ml2, mu, ml1))
                ang += c1 * c2 * clm
            mat[i, j] = rad * ang
    return mat


def build_r2(orbs: List[Orbital]) -> np.ndarray:
    """Matrix elements of r^2 (scalar, parity-even)."""
    M = len(orbs)
    mat = np.zeros((M, M), dtype=np.complex128)
    for i, o1 in enumerate(orbs):
        for j, o2 in enumerate(orbs):
            if o1.l == o2.l and o1.two_j == o2.two_j and o1.two_m == o2.two_m:
                mat[i, j] = ho_radial_me(o1.n, o1.l, o2.n, o2.l, 2)
    return mat


def build_sigma_dot_rhat(orbs: List[Orbital], radial_power: int = 0) -> np.ndarray:
    """PT-odd rotational-scalar one-body operator: V_PT = r^k (sigma . r_hat).
    Built directly in the decoupled |l m_l, 1/2 m_s> basis.
    sigma.r_hat = sigma_z C_{1,0} + (sigma_- C_{1,+1} - sigma_+ C_{1,-1}) * ...
    Specifically: sigma . r_hat = sum_q (-1)^q sigma_{-q} C_{1,q}, where
    C_{1,0}=cos(theta), C_{1,+1}=-sin(theta)e^{i phi}/sqrt(2), C_{1,-1}=sin(theta)e^{-i phi}/sqrt(2),
    and sigma_0 = sigma_z, sigma_{+1} = -(sigma_x + i sigma_y)/sqrt(2), sigma_{-1} = (sigma_x - i sigma_y)/sqrt(2).
    Check: sigma_0 C_{1,0} - sigma_{-1} C_{1,+1} - sigma_{+1} C_{1,-1}
         = sigma_z cos + (sigma_x - i sigma_y) sin e^{i phi}/2 + (sigma_x + i sigma_y) sin e^{-i phi}/2
         = sigma_z cos + sigma_x sin cos phi + sigma_y sin sin phi = sigma . r_hat.
    """
    M = len(orbs)
    mat = np.zeros((M, M), dtype=np.complex128)
    # Pauli spherical components in basis |+1/2>, |-1/2>
    sig_sph = {
        0: np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128),
        1: np.array([[0.0, -sqrt(2.0)], [0.0, 0.0]], dtype=np.complex128),
        -1: np.array([[0.0, 0.0], [sqrt(2.0), 0.0]], dtype=np.complex128),
    }
    for i, o1 in enumerate(orbs):
        for j, o2 in enumerate(orbs):
            if o1.two_j != o2.two_j or o1.two_m != o2.two_m or abs(o1.l - o2.l) != 1:
                continue
            rad = ho_radial_me(o1.n, o1.l, o2.n, o2.l, radial_power)
            ang = 0.0 + 0.0j
            for ms1_idx, two_ms1 in enumerate((1, -1)):
                for ms2_idx, two_ms2 in enumerate((1, -1)):
                    ml1 = (o1.two_m - two_ms1) // 2
                    ml2 = (o2.two_m - two_ms2) // 2
                    if abs(ml1) > o1.l or abs(ml2) > o2.l:
                        continue
                    q = ml1 - ml2
                    if abs(q) > 1:
                        continue
                    c1 = float(clebsch_gordan(o1.l, Rational(1, 2), Rational(o1.two_j, 2),
                                              ml1, Rational(two_ms1, 2), Rational(o1.two_m, 2)))
                    c2 = float(clebsch_gordan(o2.l, Rational(1, 2), Rational(o2.two_j, 2),
                                              ml2, Rational(two_ms2, 2), Rational(o2.two_m, 2)))
                    clm = sqrt((2 * o2.l + 1) / (2 * o1.l + 1)) \
                        * float(clebsch_gordan(o2.l, 1, o1.l, 0, 0, 0)) \
                        * float(clebsch_gordan(o2.l, 1, o1.l, ml2, q, ml1))
                    phase = -1.0 if (q % 2 != 0) else 1.0
                    ang += c1 * c2 * phase * sig_sph[-q][ms1_idx, ms2_idx] * clm
            mat[i, j] = rad * ang
    return mat


def build_angular_momentum(orbs: List[Orbital]) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """One-body J_x, J_y, J_z matrices in the |n l j m> basis."""
    M = len(orbs)
    Jx = np.zeros((M, M), dtype=np.complex128)
    Jy = np.zeros((M, M), dtype=np.complex128)
    Jz = np.zeros((M, M), dtype=np.complex128)
    for i, o1 in enumerate(orbs):
        Jz[i, i] = o1.m
        for j, o2 in enumerate(orbs):
            if o1.n == o2.n and o1.l == o2.l and o1.two_j == o2.two_j:
                jj = o1.j
                if o1.two_m == o2.two_m + 2:
                    jp = sqrt(jj * (jj + 1.0) - o2.m * (o2.m + 1.0))
                    Jx[i, j] += 0.5 * jp
                    Jy[i, j] += -0.5j * jp
                elif o1.two_m == o2.two_m - 2:
                    jm = sqrt(jj * (jj + 1.0) - o2.m * (o2.m - 1.0))
                    Jx[i, j] += 0.5 * jm
                    Jy[i, j] += 0.5j * jm
    return Jx, Jy, Jz


def build_time_reversal_matrix(orbs: List[Orbital]) -> np.ndarray:
    """Unitary matrix U_T such that T c_p^dag T^{-1} = sum_q (U_T)_{qp} c_q^dag,
    with standard nuclear time-reversal phase T |n l j m> = (-1)^{l + j - m} |n l j, -m>
    (equivalent to including i^l in the single-particle basis, making all electric
    multipoles Q_{lam,0} and S_0 T-even and sigma.r_hat T-odd!).
    """
    M = len(orbs)
    UT = np.zeros((M, M), dtype=np.complex128)
    idx = {(o.n, o.l, o.two_j, o.two_m): i for i, o in enumerate(orbs)}
    for p, o in enumerate(orbs):
        q = idx[(o.n, o.l, o.two_j, -o.two_m)]
        phase = -1.0 if ((o.l + (o.two_j - o.two_m) // 2) % 2 == 1) else 1.0
        UT[q, p] = phase
    return UT


def build_pair_matrix(orbs: List[Orbital]) -> np.ndarray:
    """Skew-symmetric pair creation matrix pi_{pq} for J=0, pi=+, T=+ monopole pair:
        P^dag = 1/2 sum_{pq} pi_{pq} c_p^dag c_q^dag
              = sum_{nlj, m>0} (-1)^{l + j - m} c_{jm}^dag c_{j,-m}^dag.
    Note pi_{pq} = (U_T)_{qp} = -pi_{qp}.
    """
    UT = build_time_reversal_matrix(orbs)
    assert np.allclose(UT, -UT.T)
    return UT.copy()


def _add_multipole_interaction(h: np.ndarray, v: np.ndarray, ops: dict, lam: int, chi: float,
                               normal_ordered_only: bool = False) -> None:
    """Add -(chi/2) sum_mu (-1)^mu Q_{lam, mu} Q_{lam, -mu} to (h, v).
    With H = sum h_{pq} c_p^dag c_q + 1/4 sum v_{pqrs} c_p^dag c_q^dag c_s c_r.
    """
    if chi == 0.0:
        return
    M = h.shape[0]
    w_raw = np.zeros((M, M, M, M), dtype=np.complex128)
    for mu in range(-lam, lam + 1):
        phase = -1.0 if (mu % 2 != 0) else 1.0
        Q1 = ops[mu]
        Q2 = ops[-mu]
        if not normal_ordered_only:
            h += -0.5 * chi * phase * (Q1 @ Q2)
        w_raw += -0.5 * chi * phase * np.einsum("pr,qs->pqrs", Q1, Q2)
    # Antisymmetrize: sum w_{pqrs} c_p^dag c_q^dag c_s c_r
    #   = 1/4 sum (w_{pqrs} - w_{pqsr} - w_{qprs} + w_{qpsr}) c_p^dag c_q^dag c_s c_r
    v += w_raw - w_raw.transpose(0, 1, 3, 2) - w_raw.transpose(1, 0, 2, 3) + w_raw.transpose(1, 0, 3, 2)


@dataclass
class NuclearModel:
    name: str
    orbs: List[Orbital]
    h: np.ndarray          # (M, M) one-body Hamiltonian
    v: np.ndarray          # (M, M, M, M) antisymmetrized two-body Hamiltonian
    Jx: np.ndarray
    Jy: np.ndarray
    Jz: np.ndarray
    pi_vec: np.ndarray     # (+1 or -1) parity of each orbital
    UT: np.ndarray         # time-reversal matrix
    pair_mat: np.ndarray   # skew-symmetric monopole pair matrix
    Q1: dict               # mu -> matrix r C_{1,mu}
    Q2: dict               # mu -> matrix r^2 C_{2,mu}
    Q3: dict               # mu -> matrix r^3 C_{3,mu}
    S_vec: dict            # mu -> Schiff-like (r^2 - (5/3)<r^2>_ref) r C_{1,mu}
    V_PT: np.ndarray       # PT-odd, rotational-scalar sigma.r_hat * f(r)
    r2_mat: np.ndarray
    r2_ref: float
    eps_shells: dict
    G: float
    chi2: float
    chi3: float

    @property
    def M(self) -> int:
        return len(self.orbs)

    @property
    def N_minus_diag(self) -> np.ndarray:
        return (self.pi_vec < 0).astype(np.float64)


def make_model(
    shells: List[Tuple[int, int, int]] | None = None,
    eps_shells: dict | None = None,
    G: float = 0.5,
    chi2: float = 0.12,
    chi3: float = 0.04,
    r2_ref: float | None = None,
    name: str = "m12_pqo",
    normal_ordered_only: bool = False,
) -> NuclearModel:
    """Construct a rotationally, parity-, number-, and time-reversal-invariant
    pairing + quadrupole + octupole nuclear Hamiltonian with 3D HO matrix elements.
    """
    if shells is None:
        shells = shells_m12()
    if eps_shells is None:
        if len(shells) == 4 and shells == shells_m12():
            # Near-degenerate parity-doublet shells mimicking actinide structure:
            # s1/2 (0.0), p1/2 (0.6), p3/2 (1.1), d3/2 (1.7)
            eps_shells = {(0, 0, 1): 0.0, (0, 1, 1): 0.6, (0, 1, 3): 1.1, (0, 2, 3): 1.7}
        elif len(shells) == 4 and shells == shells_m16():
            eps_shells = {(0, 1, 1): 0.0, (0, 1, 3): 0.5, (0, 2, 3): 1.0, (0, 2, 5): 1.5}
        else:
            eps_shells = {s: 0.6 * i for i, s in enumerate(shells)}

    orbs = build_basis(shells)
    M = len(orbs)
    Jx, Jy, Jz = build_angular_momentum(orbs)
    pi_vec = np.array([o.parity for o in orbs], dtype=np.int64)
    UT = build_time_reversal_matrix(orbs)
    pair_mat = build_pair_matrix(orbs)
    r2_mat = build_r2(orbs)

    Q1 = {mu: build_c_lambda(orbs, 1, mu, radial_power=1) for mu in range(-1, 2)}
    Q2 = {mu: build_c_lambda(orbs, 2, mu, radial_power=2) for mu in range(-2, 3)}
    Q3 = {mu: build_c_lambda(orbs, 3, mu, radial_power=3) for mu in range(-3, 4)}
    Q1_r3 = {mu: build_c_lambda(orbs, 1, mu, radial_power=3) for mu in range(-1, 2)}

    if r2_ref is None:
        # Mean r^2 over the basis (representative of occupied states; keeps S_mu state-independent)
        r2_ref = float(np.real(np.trace(r2_mat)) / M)

    # Schiff-like operator: S_mu = (r^2 - (5/3) r2_ref) r C_{1, mu}
    # Distinct from dipole Q1_mu because (0s,0p) has r^3/r=2.5 while (0p,0d) has r^3/r=3.5!
    S_vec = {mu: Q1_r3[mu] - (5.0 / 3.0) * r2_ref * Q1[mu] for mu in range(-1, 2)}

    # PT-odd scalar operator: V_PT = sigma . r_hat * (1 + 0.15 r^2) -> purely P-odd, T-odd, J=0
    V_PT = build_sigma_dot_rhat(orbs, radial_power=0) + 0.15 * build_sigma_dot_rhat(orbs, radial_power=2)

    h = np.zeros((M, M), dtype=np.complex128)
    for i, o in enumerate(orbs):
        h[i, i] = eps_shells[(o.n, o.l, o.two_j)]

    # Monopole pairing: -G P^dag P
    v = -G * np.einsum("pq,rs->pqrs", pair_mat, pair_mat.conj())

    # Quadrupole + Octupole invariant interactions
    _add_multipole_interaction(h, v, Q2, 2, chi2, normal_ordered_only=normal_ordered_only)
    _add_multipole_interaction(h, v, Q3, 3, chi3, normal_ordered_only=normal_ordered_only)

    return NuclearModel(
        name=name, orbs=orbs, h=h, v=v,
        Jx=Jx, Jy=Jy, Jz=Jz, pi_vec=pi_vec, UT=UT, pair_mat=pair_mat,
        Q1=Q1, Q2=Q2, Q3=Q3, S_vec=S_vec, V_PT=V_PT, r2_mat=r2_mat,
        r2_ref=r2_ref, eps_shells=dict(eps_shells), G=G, chi2=chi2, chi3=chi3,
    )


def make_pairing_octupole_model(
    n_pairs: int = 6,
    delta_eps: float = 1.0,
    delta_pi: float = 0.25,
    G: float = 0.6,
    chi3: float = 0.25,
    chi2: float = 0.0,
    seed: int = 42,
) -> dict:
    """Schematic deformed pairing-plus-octupole model (entry-point benchmark, M = 2*n_pairs).
    Levels come in time-reversed pairs (p, p_bar) with alternating parities (+, -, +, -, ...).
    Includes distinct parity-odd operators Q3 (octupole), S_z (Schiff-like, T-even),
    and V_PT (P-odd, T-odd, nonzero for odd-A blocked states!).
    """
    M = 2 * n_pairs
    # Order: 0, 1, ..., n_pairs-1 (unbarred), then n_pairs, ..., 2*n_pairs-1 (barred)
    pi_vec = np.array([1 if (p % 2 == 0) else -1 for p in range(n_pairs)] * 2, dtype=np.int64)
    # Paired parity-doublet spectrum
    eps = np.zeros(n_pairs)
    for k in range(n_pairs):
        shell = k // 2
        eps[k] = shell * delta_eps + (delta_pi if (k % 2 == 1) else 0.0)
    h = np.diag(np.concatenate([eps, eps])).astype(np.complex128)

    # Time-reversal & pair matrix
    UT = np.zeros((M, M), dtype=np.complex128)
    for p in range(n_pairs):
        UT[p + n_pairs, p] = 1.0
        UT[p, p + n_pairs] = -1.0
    pair_mat = UT.copy()

    # Parity-odd real symmetric T-even octupole matrix q3 (connects k and k^1 doublets + cross shells)
    q_sub = np.zeros((n_pairs, n_pairs), dtype=np.float64)
    s_sub = np.zeros((n_pairs, n_pairs), dtype=np.float64)
    vpt_sub = np.zeros((n_pairs, n_pairs), dtype=np.float64)
    q2_sub = np.zeros((n_pairs, n_pairs), dtype=np.float64)
    for i in range(n_pairs):
        for j in range(i + 1, n_pairs):
            if pi_vec[i] * pi_vec[j] == -1:
                dist = abs((i // 2) - (j // 2))
                val_q3 = 1.0 / (1.0 + 0.8 * dist)
                val_s = (0.7 + 0.4 * (i // 2 + j // 2) / max(1, n_pairs)) / (1.0 + 0.5 * dist)
                val_v = (1.0 if dist == 0 else 0.3 / dist) * ((-1) ** (i + j))
                q_sub[i, j] = q_sub[j, i] = val_q3
                s_sub[i, j] = s_sub[j, i] = val_s
                vpt_sub[i, j] = vpt_sub[j, i] = val_v
            else:
                q2_sub[i, j] = q2_sub[j, i] = 0.5 / (1.0 + abs(i - j))
    for i in range(n_pairs):
        q2_sub[i, i] = 1.0 - 2.0 * i / max(1, n_pairs - 1)

    # For T-even (Q3, S_z, Q2): block diag(A, A).
    # For T-odd (V_PT): block diag(A, -A) so T (c_p^dag c_q - c_{pbar}^dag c_{qbar}) T^{-1} = -(same)!
    Q3 = np.block([[q_sub, np.zeros_like(q_sub)], [np.zeros_like(q_sub), q_sub]]).astype(np.complex128)
    S_z = np.block([[s_sub, np.zeros_like(s_sub)], [np.zeros_like(s_sub), s_sub]]).astype(np.complex128)
    Q2 = np.block([[q2_sub, np.zeros_like(q2_sub)], [np.zeros_like(q2_sub), q2_sub]]).astype(np.complex128)
    V_PT = np.block([[vpt_sub, np.zeros_like(vpt_sub)], [np.zeros_like(vpt_sub), -vpt_sub]]).astype(np.complex128)

    v = -G * np.einsum("pq,rs->pqrs", pair_mat, pair_mat.conj())
    _add_multipole_interaction(h, v, {0: Q3}, 0, chi3)
    if chi2 != 0.0:
        _add_multipole_interaction(h, v, {0: Q2}, 0, chi2)

    return dict(
        M=M, n_pairs=n_pairs, h=h, v=v, pi_vec=pi_vec, UT=UT, pair_mat=pair_mat,
        Q2=Q2, Q3=Q3, S_z=S_z, V_PT=V_PT, G=G, chi2=chi2, chi3=chi3,
    )
