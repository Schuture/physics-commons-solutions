#!/usr/bin/env python3
"""Two-nucleon chiral EFT engine in Long-Yang partially perturbative counting
(LO nonperturbative + subleading OPE/TPE in DWPT through N3LO) and matched
soft-cutoff iterated potentials.

Conventions match Thim, Ekstrom, and Forssen, Phys. Rev. C 109, 064001 (2024)
[arXiv:2402.15325]:
  - Physical constants: g_A = 1.29, f_pi = 92.1 MeV, m_pi = 138.039 MeV,
    m_n = 939.5654205 MeV, m_p = 938.27208816 MeV, m_N = 2 m_n m_p / (m_n + m_p),
    hbar*c = 197.3269804 MeV*fm.
  - piN LECs (Siemens et al. 2016 NLO Roy-Steiner):
    c_1 = -0.74e-3 MeV^-1, c_3 = -3.61e-3 MeV^-1, c_4 = +2.44e-3 MeV^-1.
  - Partial-wave resolution of identity: 1 = sum_l int_0^inf dk k^2 |k, l><k, l|.
  - Matrix elements: <p', l'| V |p, l> = (2*pi)^-3 int dOmega' dOmega ...
    which gives (1/(4*pi^2)) int_{-1}^1 dz P_l(z) V_C(q) for central potentials,
    and S_{l'l} = delta_{l'l} - i * pi * m_N * p_on * T_{l'l}(p_on, p_on).
  - Contact LECs C, D, E, F are defined WITH the 1/(2*pi^2) factor absorbed
    into V_ct (equivalently C_code = C_3D / (2*pi^2)), i.e.:
      <p', 0| V_ct^{1S0} |p, 0> = C + D (p'^2 + p^2) + E p'^2 p^2 + F p'^2 p^2 (p'^2 + p^2).
    We also report C_3D = 2*pi^2 * C_code (in fm^2, etc.) in the tables.
"""

from __future__ import annotations
import json
import math
import os
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import least_squares

# Physical constants (MeV, fm)
HBARC = 197.3269804
MN_N = 939.5654205
MN_P = 938.27208816
M_N = 2.0 * MN_N * MN_P / (MN_N + MN_P)  # 938.9183079 MeV (np reduced mass * 2)
G_A = 1.29
F_PI = 92.1
M_PI = 138.039
# Roy-Steiner NLO piN LECs (MeV^-1)
C1_RS = -0.74e-3
C3_RS = -3.61e-3
C4_RS = 2.44e-3

TWO_PI2 = 2.0 * math.pi**2
FOUR_PI2 = 4.0 * math.pi**2


def p_on_from_tlab(tlab: float) -> float:
    """Relativistic np c.m. momentum (MeV) from lab kinetic energy T_lab (MeV)."""
    return math.sqrt(
        MN_P**2 * tlab * (2.0 * MN_N + tlab) / ((MN_N + MN_P) ** 2 + 2.0 * MN_P * tlab)
    )


def tlab_from_p_on(p: float) -> float:
    """Inverse of p_on_from_tlab (MeV)."""
    s = (math.sqrt(MN_N**2 + p**2) + math.sqrt(MN_P**2 + p**2)) ** 2
    return (s - (MN_N + MN_P) ** 2) / (2.0 * MN_P)


def regulator_fn(p: np.ndarray, lam: float, kind: str = "exp6") -> np.ndarray:
    """Nonlocal regulator f_Lambda(p)."""
    x = p / lam
    if kind == "exp6":
        return np.exp(-(x**6))
    if kind == "exp4":
        return np.exp(-(x**4))
    if kind == "exp8":
        return np.exp(-(x**8))
    if kind == "exp2":
        return np.exp(-(x**2))
    if kind == "dipole2":
        return 1.0 / (1.0 + x**2) ** 2
    if kind == "dipole3":
        return 1.0 / (1.0 + x**2) ** 3
    raise ValueError(f"Unknown regulator kind: {kind}")


def leg_poly_table(lmax: int, z: np.ndarray) -> np.ndarray:
    """Return P_l(z) for l = 0..lmax, shape (lmax+1, len(z))."""
    P = np.zeros((lmax + 1, z.shape[0]), dtype=float)
    P[0] = 1.0
    if lmax >= 1:
        P[1] = z
    for l in range(1, lmax):
        P[l + 1] = ((2 * l + 1) * z * P[l] - l * P[l - 1]) / (l + 1)
    return P


def pion_components(q2: np.ndarray, order: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (V_C, V_S, V_T) in momentum space (MeV^-2) for given isospin factor tau1.tau2
    Wait: returns (V_C, W_C, V_S, W_S, V_T, W_T) so caller multiplies W_* by tau1.tau2.
    """
    q = np.sqrt(np.maximum(q2, 1e-30))
    m2 = M_PI**2
    zeros = np.zeros_like(q2)
    if order == "OPE":
        wt = -((G_A / (2.0 * F_PI)) ** 2) / (q2 + m2)
        return zeros, zeros, zeros, zeros, zeros, wt
    elif order == "TPE2":
        w = np.sqrt(4.0 * m2 + q2)
        L = (w / q) * np.log((w + q) / (2.0 * M_PI))
        # For tiny q, L(q) -> 1 + q^2/(12 m^2) - q^4/(120 m^4)
        small = q < 1e-4 * M_PI
        if np.any(small):
            r = q2[small] / m2
            L = L.copy()
            L[small] = 1.0 + r / 12.0 - r**2 / 120.0
        pref = 1.0 / (384.0 * math.pi**2 * F_PI**4)
        wc = -pref * L * (
            4.0 * m2 * (5.0 * G_A**4 - 4.0 * G_A**2 - 1.0)
            + q2 * (23.0 * G_A**4 - 10.0 * G_A**2 - 1.0)
            + 48.0 * G_A**4 * m2**2 / (w**2)
        )
        vs = 3.0 * G_A**4 * L * q2 / (64.0 * math.pi**2 * F_PI**4)
        vt = -3.0 * G_A**4 * L / (64.0 * math.pi**2 * F_PI**4)
        return zeros, wc, vs, zeros, vt, zeros
    elif order == "TPE3":
        w2 = 4.0 * m2 + q2
        wt2 = 2.0 * m2 + q2
        A = np.arctan(q / (2.0 * M_PI)) / (2.0 * q)
        small = q < 1e-4 * M_PI
        if np.any(small):
            r = q2[small] / (4.0 * m2)
            A = A.copy()
            A[small] = (1.0 - r / 3.0 + r**2 / 5.0) / (4.0 * M_PI)
        vc = (
            -(3.0 * G_A**2 / (16.0 * math.pi * F_PI**4))
            * (2.0 * m2 * (2.0 * C1_RS - C3_RS) - q2 * C3_RS)
            * wt2
            * A
        )
        wt = -(G_A**2 * A / (32.0 * math.pi * F_PI**4)) * C4_RS * w2
        ws = -q2 * wt
        return vc, zeros, zeros, ws, zeros, wt
    else:
        raise ValueError(f"Unknown pion order: {order}")


def isospin_from_ls(l: int, s: int) -> int:
    """Pauli principle (-1)^(l+s+T) = -1 -> T in {0, 1}."""
    return 0 if ((l + s) % 2 == 1) else 1


def tau_dot_tau(T: int) -> float:
    return -3.0 if T == 0 else 1.0


def pw_project_pion(
    p_grid: np.ndarray,
    j: int,
    s: int,
    coupled: bool,
    order: str,
    n_ang: int = 40,
) -> np.ndarray:
    """Compute unregulated partial-wave matrix elements <p_a, l'| V_order |p_b, l>
    on momentum grid p_grid (length M).
    Returns shape (M, M) if uncoupled, or (2M, 2M) with blocks [--, -+; +-, ++]
    where - is l=j-1 and + is l=j+1.
    """
    M = len(p_grid)
    z, wz = leggauss(n_ang)
    lmax = j + 2
    P = leg_poly_table(lmax, z)  # (lmax+1, n_ang)

    # Exploit symmetry in (p', p): compute q2 shape (M, M, n_ang) in chunks to keep RAM tiny
    if not coupled:
        l = j
        T = isospin_from_ls(l, s)
        tt = tau_dot_tau(T)
        out = np.zeros((M, M), dtype=float)
        sig_dot = -3.0 if s == 0 else 1.0
        for i in range(M):
            pp = p_grid[i]
            pp2 = pp * pp
            p2 = p_grid[i:] ** 2
            q2 = np.maximum(pp2 + p2[:, None] - 2.0 * pp * p_grid[i:, None] * z[None, :], 0.0)
            vc, wc, vs, ws, vt, wt = pion_components(q2, order)
            VC = vc + tt * wc
            VS = vs + tt * ws
            VT = vt + tt * wt
            if s == 0:
                kern = (VC + sig_dot * VS - q2 * VT) @ (wz * P[l])
            else:
                # Uncoupled triplet l = j >= 1
                Pj = wz * P[j]
                Pjm = wz * P[j - 1]
                Pjp = wz * P[j + 1]
                t_ang = (pp2 + p2)[:, None] * Pj[None, :] - (
                    2.0 * pp * p_grid[i:, None] / (2 * j + 1)
                ) * (j * Pjp[None, :] + (j + 1) * Pjm[None, :])
                kern = (VC + sig_dot * VS) @ Pj + np.sum(VT * t_ang, axis=1)
            val = kern / FOUR_PI2
            out[i, i:] = val
            out[i:, i] = val
        return out
    else:
        assert s == 1 and j >= 1
        lm, lp_ = j - 1, j + 1
        T = isospin_from_ls(lm, 1)  # same parity as lp_
        tt = tau_dot_tau(T)
        out = np.zeros((2 * M, 2 * M), dtype=float)
        W_m = wz * P[lm]
        W_j = wz * P[j]
        W_p = wz * P[lp_]
        inv_2jp1 = 1.0 / (2 * j + 1)
        c_off = 2.0 * math.sqrt(j * (j + 1)) * inv_2jp1
        for i in range(M):
            pp = p_grid[i]
            pp2 = pp * pp
            p = p_grid
            p2 = p**2
            q2 = np.maximum(pp2 + p2[:, None] - 2.0 * pp * p[:, None] * z[None, :], 0.0)
            vc, wc, vs, ws, vt, wt = pion_components(q2, order)
            VCS = (vc + tt * wc) + (vs + tt * ws)
            VT = vt + tt * wt
            I_m = VT @ W_m
            I_j = VT @ W_j
            I_p = VT @ W_p
            # (j-1, j-1)
            out[i, :M] = (
                VCS @ W_m + inv_2jp1 * ((pp2 + p2) * I_m - 2.0 * pp * p * I_j)
            ) / FOUR_PI2
            # (j+1, j+1)
            out[M + i, M:] = (
                VCS @ W_p + inv_2jp1 * (2.0 * pp * p * I_j - (pp2 + p2) * I_p)
            ) / FOUR_PI2
            # (j-1, j+1) and (j+1, j-1): include i^(l - l') = -1 to match standard
            # real radial wave functions (coordinate-space S12) and Stapp nuclear-bar sign
            # (eps_1 > 0, eps_2 < 0, eps_3 > 0).
            out[i, M:] = -(c_off * (p2 * I_m + pp2 * I_p - 2.0 * pp * p * I_j)) / FOUR_PI2
            out[M + i, :M] = -(c_off * (pp2 * I_m + p2 * I_p - 2.0 * pp * p * I_j)) / FOUR_PI2
        # Symmetrize exact roundoff
        out = 0.5 * (out + out.T)
        return out


# Channel definitions: name -> (j, s, coupled, nonpert_at_LO)
CHANNELS = {
    "1S0": (0, 0, False, True),
    "3S1-3D1": (1, 1, True, True),
    "1P1": (1, 0, False, True),
    "3P0": (0, 1, False, True),
    "3P1": (1, 1, False, True),
    "3P2-3F2": (2, 1, True, True),
    "1D2": (2, 0, False, False),
    "3D2": (2, 1, False, False),
    "3D3-3G3": (3, 1, True, False),
    "1F3": (3, 0, False, False),
    "3F3": (3, 1, False, False),
}

# For uncoupled triplet j=0 (3P0), note l=1=j+1 with no l=j-1 partner!
# Handle 3P0 explicitly in pw_project_channel.


def pw_project_channel(p_grid: np.ndarray, ch: str, order: str, n_ang: int = 40) -> np.ndarray:
    if ch == "3P0":
        # j=0, s=1, l=1: exact formula is the (j+1, j+1) block at j=0!
        M = len(p_grid)
        z, wz = leggauss(n_ang)
        P = leg_poly_table(1, z)
        W0 = wz * P[0]
        W1 = wz * P[1]
        tt = tau_dot_tau(1)  # l=1, s=1 -> T=1
        out = np.zeros((M, M), dtype=float)
        for i in range(M):
            pp = p_grid[i]
            pp2 = pp * pp
            p = p_grid[i:]
            p2 = p**2
            q2 = np.maximum(pp2 + p2[:, None] - 2.0 * pp * p[:, None] * z[None, :], 0.0)
            vc, wc, vs, ws, vt, wt = pion_components(q2, order)
            VCS = (vc + tt * wc) + (vs + tt * ws)
            VT = vt + tt * wt
            val = (VCS @ W1 + 2.0 * pp * p * (VT @ W0) - (pp2 + p2) * (VT @ W1)) / FOUR_PI2
            out[i, i:] = val
            out[i:, i] = val
        return out
    j, s, coupled, _ = CHANNELS[ch]
    return pw_project_pion(p_grid, j, s, coupled, order, n_ang=n_ang)


def contact_basis_matrices(p_grid: np.ndarray, ch: str) -> dict[str, np.ndarray]:
    """Return unregulated basis matrices for each contact operator in channel ch.
    Matches Table IV (tab:LYvK_LECs_up_to_N3LO) of arXiv:2402.15325.
    """
    M = len(p_grid)
    pp = p_grid[:, None]
    p = p_grid[None, :]
    pp2 = pp**2
    p2 = p**2
    Z = np.zeros((M, M), dtype=float)

    def blk(a, b, c, d):
        return np.block([[a, b], [c, d]])

    if ch == "1S0":
        return {
            "C": np.ones((M, M)),
            "D": pp2 + p2,
            "E": pp2 * p2,
            "F": pp2 * p2 * (pp2 + p2),
        }
    elif ch == "3S1-3D1":
        return {
            "C": blk(np.ones((M, M)), Z, Z, Z),
            "D": blk(pp2 + p2, Z, Z, Z),
            "D_SD": blk(Z, np.broadcast_to(p2, (M, M)).copy(), np.broadcast_to(pp2, (M, M)).copy(), Z),
        }
    elif ch in ("1P1", "3P0", "3P1"):
        p_pp = pp * p
        res = {"D": p_pp}
        if ch == "3P0":
            res["E"] = p_pp * (pp2 + p2)
        return res
    elif ch == "3P2-3F2":
        p_pp = pp * p
        return {
            "D": blk(p_pp, Z, Z, Z),
            "E": blk(p_pp * (pp2 + p2), Z, Z, Z),
            "E_PF": blk(Z, p_pp * p2, p_pp * pp2, Z),
        }
    else:
        return {}


# Long-Yang operator content per order (name -> operator key in contact_basis_matrices)
LY_ORDER_OPS = {
    "1S0": {
        0: [("C0", "C")],
        1: [("C1", "C"), ("D0", "D")],
        2: [("C2", "C"), ("D1", "D"), ("E0", "E")],
        3: [("C3", "C"), ("D2", "D"), ("E1", "E"), ("F0", "F")],
    },
    "3S1-3D1": {
        0: [("C0", "C")],
        1: [],
        2: [("C1", "C"), ("D0", "D"), ("D0_SD", "D_SD")],
        3: [("C2", "C"), ("D1", "D"), ("D1_SD", "D_SD")],
    },
    "3P0": {
        0: [("D0", "D")],
        1: [],
        2: [("D1", "D"), ("E0", "E")],
        3: [("D2", "D"), ("E1", "E")],
    },
    "1P1": {0: [], 1: [], 2: [("D0", "D")], 3: [("D1", "D")]},
    "3P1": {0: [], 1: [], 2: [("D0", "D")], 3: [("D1", "D")]},
    "3P2-3F2": {
        0: [("D0", "D")],
        1: [],
        2: [("D1", "D"), ("E0", "E"), ("E0_PF", "E_PF")],
        3: [("D2", "D"), ("E1", "E"), ("E1_PF", "E_PF")],
    },
}

# Total operator set for soft-cutoff iterated potential (Long-Yang basis vs WPC basis)
SOFT_OPS_LY = {
    "1S0": {0: ["C"], 1: ["C", "D"], 2: ["C", "D", "E"], 3: ["C", "D", "E", "F"]},
    "3S1-3D1": {0: ["C"], 1: ["C"], 2: ["C", "D", "D_SD"], 3: ["C", "D", "D_SD"]},
    "3P0": {0: ["D"], 1: ["D"], 2: ["D", "E"], 3: ["D", "E"]},
    "1P1": {0: [], 1: [], 2: ["D"], 3: ["D"]},
    "3P1": {0: [], 1: [], 2: ["D"], 3: ["D"]},
    "3P2-3F2": {0: ["D"], 1: ["D"], 2: ["D", "E", "E_PF"], 3: ["D", "E", "E_PF"]},
}

# Weinberg PC baseline at N2LO/N3LO (no promoted 3P0 LO, no promoted 3P2 LO, no 1S0 NLO D, etc.)
# Specifically in Weinberg counting:
#   LO (Q^0): 1S0 C, 3S1 C
#   NLO (Q^2): 1S0 C,D; 3S1 C,D,D_SD; 1P1 D; 3P0 D; 3P1 D; 3P2 D
#   N2LO (Q^3): same contacts as NLO (only adds TPE3)!
#   N3LO (Q^4): adds E, E_PF, etc.
SOFT_OPS_WPC_Q3 = {
    "1S0": ["C", "D"],
    "3S1-3D1": ["C", "D", "D_SD"],
    "3P0": ["D"],
    "1P1": ["D"],
    "3P1": ["D"],
    "3P2-3F2": ["D"],
}


def make_quadrature(n_quad: int, lam_max: float) -> tuple[np.ndarray, np.ndarray]:
    """Gauss-Legendre grid on [0, lam_max]."""
    x, w = leggauss(n_quad)
    k = 0.5 * lam_max * (x + 1.0)
    wk = 0.5 * lam_max * w
    return k, wk


def build_propagator_weights(k: np.ndarray, wk: np.ndarray, p_on: float, lam_max: float) -> np.ndarray:
    """Return vector F of length N+1 from arXiv:2402.15325 Appendix B."""
    N = len(k)
    F = np.empty(N + 1, dtype=complex)
    denom = p_on**2 - k**2
    F[:N] = M_N / denom
    tail = M_N * p_on * math.atanh(p_on / lam_max) if p_on < lam_max else 0.0
    f_val = M_N * p_on**2 * np.sum(wk / denom) + 0.5j * math.pi * M_N * p_on - tail
    F[N] = -f_val
    return F


def build_measure(k: np.ndarray, wk: np.ndarray, p_on: float) -> np.ndarray:
    """Diagonal factor mu_i such that A G0+ B = A_hat diag(F) B_hat where
    A_hat = A * sqrt(mu) (columns) and B_hat = sqrt(mu) * B (rows).
    Specifically k_i^2 * w_i for i=1..N and 1 for i=N+1 (p_on).
    """
    mu = np.empty(len(k) + 1, dtype=float)
    mu[: len(k)] = (k**2) * wk
    mu[len(k)] = 1.0
    return mu


class ChannelGrid:
    """Precomputed regulated pion potentials and contact basis on (k_1..k_N, p_on)."""

    def __init__(
        self,
        ch: str,
        lam: float,
        n_quad: int = 80,
        lam_max: float | None = None,
        reg_kind: str = "exp6",
        n_ang: int = 44,
        p_on_list: list[float] | None = None,
    ):
        self.ch = ch
        self.j, self.s, self.coupled, self.nonpert_lo = (
            (0, 1, False, True) if ch == "3P0" else CHANNELS[ch]
        )
        self.lam = lam
        self.reg_kind = reg_kind
        self.n_quad = n_quad
        # For soft/dipole regulators make sure lam_max captures tail well
        if lam_max is None:
            if reg_kind.startswith("dipole"):
                lam_max = max(lam * 20.0, 6000.0)
            else:
                lam_max = lam + 1500.0
        self.lam_max = lam_max
        self.n_ang = n_ang
        self.k, self.wk = make_quadrature(n_quad, lam_max)
        if p_on_list is None:
            p_on_list = []
        self.p_on_list = list(p_on_list)
        # Combined grid: [k_0..k_{N-1}, p_on_0..p_on_{P-1}]
        self.p_all = np.concatenate([self.k, np.array(self.p_on_list, dtype=float)])
        self.M = len(self.p_all)
        self.N = n_quad
        self.reg_all = regulator_fn(self.p_all, lam, reg_kind)
        if self.coupled:
            self.reg_vec = np.concatenate([self.reg_all, self.reg_all])
        else:
            self.reg_vec = self.reg_all
        self._pion_cache: dict[str, np.ndarray] = {}
        self._ct_raw = contact_basis_matrices(self.p_all, ch)
        self._ct_reg = {
            name: (self.reg_vec[:, None] * mat * self.reg_vec[None, :])
            for name, mat in self._ct_raw.items()
        }

    def pion(self, order: str) -> np.ndarray:
        if order not in self._pion_cache:
            raw = pw_project_channel(self.p_all, self.ch, order, n_ang=self.n_ang)
            self._pion_cache[order] = self.reg_vec[:, None] * raw * self.reg_vec[None, :]
        return self._pion_cache[order]

    def ct(self, name: str) -> np.ndarray:
        return self._ct_reg[name]

    def idx_for_on_shell(self, p_idx: int) -> np.ndarray:
        """Indices into the M-length grid corresponding to [0..N-1, N+p_idx]."""
        base = np.append(np.arange(self.N), self.N + p_idx)
        if self.coupled:
            return np.concatenate([base, self.M + base])
        return base

    def submatrix(self, mat: np.ndarray, p_idx: int) -> np.ndarray:
        idx = self.idx_for_on_shell(p_idx)
        return mat[np.ix_(idx, idx)]

    def on_shell_indices(self) -> tuple[int, ...]:
        n1 = self.N + 1
        if self.coupled:
            return (n1 - 1, 2 * n1 - 1)
        return (n1 - 1,)

    def G0_diag(self, p_idx: int) -> np.ndarray:
        p_on = self.p_on_list[p_idx]
        F = build_propagator_weights(self.k, self.wk, p_on, self.lam_max)
        mu = build_measure(self.k, self.wk, p_on)
        g = F * mu
        if self.coupled:
            return np.concatenate([g, g])
        return g

    def solve_ls_on_shell(self, V_full: np.ndarray, p_idx: int) -> np.ndarray:
        """Solve T = V + V G0+ T exactly at energy p_idx; return on-shell T (1x1 or 2x2)."""
        V = self.submatrix(V_full, p_idx)
        g = self.G0_diag(p_idx)
        n = len(g)
        A = np.eye(n, dtype=complex) - V * g[None, :]
        os_idx = list(self.on_shell_indices())
        rhs = V[:, os_idx]
        sol = np.linalg.solve(A, rhs)
        return sol[os_idx, :]

    def solve_dwpt_on_shell(
        self, V_list: list[np.ndarray], p_idx: int
    ) -> list[np.ndarray]:
        """Solve DWPT orders T^(0), T^(1), ..., T^(K) where V_list = [V^(0), V^(1), ..., V^(K)].
        Uses two-potential Moller expansion (Eq. 10-13 of 2402.15325).
        """
        K = len(V_list) - 1
        g = self.G0_diag(p_idx)
        n = len(g)
        os_idx = list(self.on_shell_indices())
        V0 = self.submatrix(V_list[0], p_idx)
        # Solve (1 - V0 g) T0 = V0 directly (for full matrix columns needed in Moller ops)
        # Wait: more efficient: solve (1 - V0 g) Omega_+[:, os] = I[:, os]!
        # Let's check: (1 - V0 g) (1 + g T0) = 1 - V0 g + g (V0 + V0 g T0) = ...
        # Specifically: (1 - g V0) Omega_+ = 1, and Omega_-^dag = Omega_+^T (for symmetric V0).
        A_left = np.eye(n, dtype=complex) - g[:, None] * V0
        # Columns of Omega_+ acting on on-shell states:
        e_os = np.zeros((n, len(os_idx)), dtype=complex)
        for col, r in enumerate(os_idx):
            e_os[r, col] = 1.0
        Om_p = np.linalg.solve(A_left, e_os)  # (n, d) where d=1 or 2
        Om_m = Om_p.T  # since V0 = V0^T and g is diagonal!
        T0_os = (V0 @ Om_p)[os_idx, :]  # (d, d): check V0 (1 - g V0)^-1 = T0!
        out = [T0_os]
        if K == 0:
            return out

        Vs = [self.submatrix(V_list[nu], p_idx) for nu in range(K + 1)]
        # Helper: apply G1+ = (1 - g V0)^-1 g to a matrix X: solve (1 - g V0) Y = g X
        def apply_G1(X: np.ndarray) -> np.ndarray:
            return np.linalg.solve(A_left, g[:, None] * X)

        # Build perturbative right-dressed wave vectors psi^(nu) for nu = 0..K:
        #   psi^(0) = Om_p
        #   psi^(nu) = G1+ sum_{i=1}^nu V^(i) psi^(nu-i)
        # Then T^(nu)_os = Om_m sum_{i=1}^nu V^(i) psi^(nu-i) !!
        # CHECK: nu=1: Om_m V1 Om_p.
        #        nu=2: Om_m (V2 Om_p + V1 G1 V1 Om_p).
        #        nu=3: Om_m (V3 Om_p + V2 G1 V1 Om_p + V1 G1 (V2 Om_p + V1 G1 V1 Om_p)).
        # Exact match to Eqs. (TNLO, TN2LO, TN3LO) of 2402.15325!!
        psis = [Om_p]
        for nu in range(1, K + 1):
            acc = np.zeros_like(Om_p)
            for i in range(1, nu + 1):
                acc += Vs[i] @ psis[nu - i]
            out.append(Om_m @ acc)
            if nu < K:
                psis.append(apply_G1(acc))
        return out

    def solve_dwpt_modified_ls(
        self, V_list: list[np.ndarray], p_idx: int
    ) -> list[np.ndarray]:
        """Independent cross-check using modified LS equations (Eq. 14 of 2402.15325)."""
        K = len(V_list) - 1
        g = self.G0_diag(p_idx)
        n = len(g)
        os_idx = list(self.on_shell_indices())
        Vs = [self.submatrix(V_list[nu], p_idx) for nu in range(K + 1)]
        A = np.eye(n, dtype=complex) - Vs[0] * g[None, :]
        # Need T^(nu)[:, os_idx]
        T_cols = [np.linalg.solve(A, Vs[0][:, os_idx])]
        for nu in range(1, K + 1):
            rhs = Vs[nu][:, os_idx].astype(complex)
            for i in range(1, nu + 1):
                rhs += Vs[i] @ (g[:, None] * T_cols[nu - i])
            T_cols.append(np.linalg.solve(A, rhs))
        return [T[os_idx, :] for T in T_cols]


def s_from_t(T_os: np.ndarray, p_on: float) -> np.ndarray:
    d = T_os.shape[0]
    return np.eye(d, dtype=complex) - 1j * math.pi * M_N * p_on * T_os


def phases_from_s(S: np.ndarray, coupled: bool, d1_pos: bool = False) -> np.ndarray:
    """Return nuclear-bar Stapp phase shifts in DEGREES.
    Uncoupled: [delta]. Coupled: [delta_1, delta_2, eps].
    If d1_pos=True (e.g. 3S1-3D1 by Levinson's theorem below ~350 MeV), place d1 in (0, pi].
    """
    rad2deg = 180.0 / math.pi
    if not coupled:
        d = 0.5 * np.angle(S[0, 0])
        return np.array([d * rad2deg])
    d1 = 0.5 * np.angle(S[0, 0])
    if d1_pos and d1 < 0.0:
        d1 += math.pi
    d2 = 0.5 * np.angle(S[1, 1])
    val = (S[0, 1] / (1j * np.exp(1j * (d1 + d2)))).real
    eps = 0.5 * math.asin(np.clip(val, -1.0, 1.0))
    return np.array([d1, d2, eps]) * rad2deg


def pert_phases_from_t_list(
    T_list: list[np.ndarray], p_on: float, coupled: bool, d1_pos: bool = False
) -> list[np.ndarray]:
    """Compute perturbative order-by-order Stapp phase shifts [delta^(0), ..., delta^(K)] in DEGREES.
    Derived by exact Taylor expansion of S(lambda) = sum lambda^nu S^(nu) matching Stapp S(delta(lambda)).
    """
    K = len(T_list) - 1
    rad2deg = 180.0 / math.pi
    S_list = [s_from_t(T_list[0], p_on)]
    for nu in range(1, K + 1):
        S_list.append(-1j * math.pi * M_N * p_on * T_list[nu])

    if not coupled:
        s0 = S_list[0][0, 0]
        d0 = 0.5 * np.angle(s0)
        # Write R(lambda) = S(lambda) / S0 = 1 + sum_{nu>=1} r_nu lambda^nu = exp(2i sum_{nu>=1} d_nu lambda^nu)
        # So 2i sum d_nu lambda^nu = log(1 + sum r_nu lambda^nu)!
        r = [S_list[nu][0, 0] / s0 for nu in range(1, K + 1)]
        ds = [d0]
        if K >= 1:
            d1 = (r[0] / 2j).real
            ds.append(d1)
        if K >= 2:
            d2 = ((r[1] - 0.5 * r[0] ** 2) / 2j).real
            ds.append(d2)
        if K >= 3:
            d3 = ((r[2] - r[0] * r[1] + (1.0 / 3.0) * r[0] ** 3) / 2j).real
            ds.append(d3)
        return [np.array([d * rad2deg]) for d in ds]
    else:
        # Exact power-series expansion of Stapp parameters from S(lambda):
        # Use S11 = c e^{2i d1}, S22 = c e^{2i d2}, S12 = i s e^{i(d1+d2)}
        # where c = cos(2e), s = sin(2e).
        # Let u_nu = S11^(nu)/S11^(0), v_nu = S22^(nu)/S22^(0), w_nu = S12^(nu)/(i e^{i(d10+d20)}).
        # Then:
        #   log(S11/S11_0) = log(c/c0) + 2i (d1 - d10)
        #   log(S22/S22_0) = log(c/c0) + 2i (d2 - d20)
        # Since c/c0 is REAL, Im[log(S11/S11_0)] / 2 = d1 - d10 EXACTLY to ALL orders!
        # And sin(2e) = Im[ S12 * exp(-i(d1 + d2)) ] EXACTLY to ALL orders!
        # Expand both as formal power series in lambda up to order K!
        S0 = S_list[0]
        d10 = 0.5 * np.angle(S0[0, 0])
        if d1_pos and d10 < 0.0:
            d10 += math.pi
        d20 = 0.5 * np.angle(S0[1, 1])
        phase12_0 = np.exp(-1j * (d10 + d20))
        e0 = 0.5 * math.asin(np.clip((S0[0, 1] * phase12_0 / 1j).real, -1.0, 1.0))

        def series_log1p(a: list[complex]) -> list[complex]:
            # a = [a1, a2, ..., aK]; returns [b1, ..., bK] of log(1 + a1 l + a2 l^2 + ...)
            b = []
            if len(a) >= 1:
                b.append(a[0])
            if len(a) >= 2:
                b.append(a[1] - 0.5 * a[0] ** 2)
            if len(a) >= 3:
                b.append(a[2] - a[0] * a[1] + (1.0 / 3.0) * a[0] ** 3)
            return b

        def series_exp(c: list[complex]) -> list[complex]:
            # exp(c1 l + c2 l^2 + ...) = 1 + e1 l + e2 l^2 + ...
            e = []
            if len(c) >= 1:
                e.append(c[0])
            if len(c) >= 2:
                e.append(c[1] + 0.5 * c[0] ** 2)
            if len(c) >= 3:
                e.append(c[2] + c[0] * c[1] + (1.0 / 6.0) * c[0] ** 3)
            return e

        def series_mul(x: list[complex], y: list[complex]) -> list[complex]:
            # (x0 + x1 l + ...)(y0 + y1 l + ...) up to order K
            m = min(len(x), len(y))
            res = []
            for k in range(m):
                res.append(sum(x[i] * y[k - i] for i in range(k + 1)))
            return res

        u = [S_list[nu][0, 0] / S0[0, 0] for nu in range(1, K + 1)]
        v = [S_list[nu][1, 1] / S0[1, 1] for nu in range(1, K + 1)]
        lu = series_log1p(u)
        lv = series_log1p(v)
        d1_corr = [0.5 * x.imag for x in lu]
        d2_corr = [0.5 * x.imag for x in lv]

        # W(lambda) = -i S12(lambda) * exp(-i(d10+d20)) * exp(-i sum (d1_nu + d2_nu) lambda^nu) = sin(2 e(lambda))
        w_ser = [(-1j * S_list[nu][0, 1] * phase12_0) for nu in range(K + 1)]
        c_ser = [-1j * (d1_corr[nu] + d2_corr[nu]) for nu in range(K)]
        exp_ser = [1.0 + 0j] + series_exp(c_ser)
        sin2e_ser = series_mul(w_ser, exp_ser)
        s_corr = [x.real for x in sin2e_ser[1:]]

        # Expand 2e = arcsin(s0 + s1 l + s2 l^2 + s3 l^3) around s0 = sin(2 e0)
        s0 = math.sin(2.0 * e0)
        c0 = math.cos(2.0 * e0)
        f1 = 1.0 / c0
        f2 = s0 / (c0**3)
        f3 = (1.0 + 2.0 * s0**2) / (c0**5)
        e_corr = []
        if K >= 1:
            e_corr.append(0.5 * f1 * s_corr[0])
        if K >= 2:
            e_corr.append(0.5 * (f1 * s_corr[1] + 0.5 * f2 * s_corr[0] ** 2))
        if K >= 3:
            e_corr.append(
                0.5 * (f1 * s_corr[2] + f2 * s_corr[0] * s_corr[1] + (1.0 / 6.0) * f3 * s_corr[0] ** 3)
            )

        out = [np.array([d10, d20, e0]) * rad2deg]
        for nu in range(K):
            out.append(np.array([d1_corr[nu], d2_corr[nu], e_corr[nu]]) * rad2deg)
        return out


def build_ly_potentials(
    cg: ChannelGrid, lecs: dict[str, float], max_order: int
) -> list[np.ndarray]:
    """Build [V^(0), V^(1), ..., V^(max_order)] in Long-Yang PC."""
    ch = cg.ch
    n = cg.M * (2 if cg.coupled else 1)
    Vs = [np.zeros((n, n), dtype=float) for _ in range(max_order + 1)]
    nonpert = cg.nonpert_lo
    if nonpert:
        Vs[0] += cg.pion("OPE")
        if max_order >= 2:
            Vs[2] += cg.pion("TPE2")
        if max_order >= 3:
            Vs[3] += cg.pion("TPE3")
        for nu in range(max_order + 1):
            for lkey, opkey in LY_ORDER_OPS[ch][nu]:
                if lkey in lecs:
                    Vs[nu] += lecs[lkey] * cg.ct(opkey)
    else:
        if max_order >= 1:
            Vs[1] += cg.pion("OPE")
        if max_order >= 3:
            Vs[3] += cg.pion("TPE2")
    return Vs


def calibrate_ly_channel(
    ch: str,
    lam: float,
    pwa93: dict[str, dict[str, float]],
    n_quad: int = 80,
    reg_kind: str = "exp6",
    fit_energies: dict[int, list[tuple[str, float]]] | None = None,
    max_order: int = 3,
    n_ang: int = 44,
) -> tuple[dict[str, float], ChannelGrid]:
    """Calibrate Long-Yang LECs for channel ch up to max_order against PWA93.
    Uses exact fit points from Table I of arXiv:2402.15325 by default.
    """
    default_fits = {
        "1S0": {
            0: [("1S0", 5.0)],
            1: [("1S0", 5.0), ("1S0", 25.0)],
            2: [("1S0", 5.0), ("1S0", 25.0), ("1S0", 50.0)],
            3: [("1S0", 5.0), ("1S0", 25.0), ("1S0", 50.0), ("1S0", 75.0)],
        },
        "3S1-3D1": {
            0: [("3S1", 30.0)],
            1: [],
            2: [("3S1", 30.0), ("3S1", 50.0), ("e1", 50.0)],
            3: [("3S1", 30.0), ("3S1", 50.0), ("e1", 50.0)],
        },
        "3P0": {
            0: [("3P0", 25.0)],
            1: [],
            2: [("3P0", 25.0), ("3P0", 50.0)],
            3: [("3P0", 75.0), ("3P0", 100.0)],
        },
        "1P1": {0: [], 1: [], 2: [("1P1", 50.0)], 3: [("1P1", 50.0)]},
        "3P1": {0: [], 1: [], 2: [("3P1", 50.0)], 3: [("3P1", 50.0)]},
        "3P2-3F2": {
            0: [("3P2", 30.0)],
            1: [],
            2: [("3P2", 30.0), ("3P2", 50.0), ("e2", 50.0)],
            3: [("3P2", 30.0), ("3P2", 50.0), ("e2", 50.0)],
        },
    }
    fits = fit_energies if fit_energies is not None else default_fits[ch]
    # Collect unique energies
    tlabs = sorted({t for nu in range(max_order + 1) for _, t in fits[nu]})
    p_ons = [p_on_from_tlab(t) for t in tlabs]
    t_idx = {t: i for i, t in enumerate(tlabs)}
    cg = ChannelGrid(ch, lam, n_quad=n_quad, reg_kind=reg_kind, n_ang=n_ang, p_on_list=p_ons)

    def obs_idx(pw_name: str) -> int:
        if not cg.coupled:
            return 0
        if pw_name in ("3S1", "3P2"):
            return 0
        if pw_name in ("3D1", "3F2"):
            return 1
        return 2

    def target_val(pw_name: str, tlab: float) -> float:
        return pwa93[pw_name][f"{tlab:g}"]

    lecs: dict[str, float] = {}
    # Order 0 (exact bracketed 1D root finder in dimensionless u = x / scale)
    d1_pos = (ch == "3S1-3D1")
    if LY_ORDER_OPS[ch][0]:
        from scipy.optimize import brentq
        lkey, opkey = LY_ORDER_OPS[ch][0][0]
        pw_name, t0 = fits[0][0]
        tgt = target_val(pw_name, t0)
        pidx = t_idx[t0]
        oi = obs_idx(pw_name)
        V_ope = cg.pion("OPE")
        V_ct = cg.ct(opkey)

        if opkey == "C":
            scale = 1e-6
            u_scan = np.linspace(-30.0, 15.0, 181)
        else:
            scale = 1e-12
            u_scan = np.unique(np.concatenate([
                np.linspace(-25.0, 25.0, 201),
                np.linspace(-1.5, 1.5, 301),  # catches narrow high-Lambda P-wave poles (e.g. 3P2 at 2500 MeV)
            ]))

        def res0_u(u: float) -> float:
            V = V_ope + (u * scale) * V_ct
            T = cg.solve_ls_on_shell(V, pidx)
            ph = phases_from_s(s_from_t(T, p_ons[pidx]), cg.coupled, d1_pos=d1_pos)[oi]
            return float(ph - tgt)

        def find_brackets(us, vs):
            bs = []
            for i in range(len(us) - 1):
                if vs[i] * vs[i + 1] <= 0.0 and abs(vs[i] - vs[i + 1]) < 120.0:
                    bs.append((float(us[i]), float(us[i + 1])))
            return bs

        vals = np.array([res0_u(float(u)) for u in u_scan])
        brackets = find_brackets(u_scan, vals)
        # Zoom into any steep jump (narrow resonance / bound-state crossing like 1S0 at Lam=2500!)
        for i in range(len(u_scan) - 1):
            if abs(vals[i + 1] - vals[i]) > 15.0 or (vals[i] < 0.0 < vals[i + 1]):
                us_z = np.linspace(u_scan[i], u_scan[i + 1], 41)
                vs_z = np.array([res0_u(float(u)) for u in us_z])
                brackets.extend(find_brackets(us_z, vs_z))
        if not brackets:
            u_scan = np.linspace(-200.0, 200.0, 801)
            vals = np.array([res0_u(float(u)) for u in u_scan])
            brackets = find_brackets(u_scan, vals)
        # Pick bracket closest to 0 (no extra spurious bound state unless required by limit cycle)
        brackets.sort(key=lambda ab: abs(0.5 * (ab[0] + ab[1])))
        u_root = None
        for a, b in brackets:
            r = brentq(res0_u, a, b, xtol=1e-14, rtol=1e-14, maxiter=200)
            if abs(res0_u(r)) < 1e-8:
                u_root = r
                break
        if u_root is None:
            raise RuntimeError(f"Order-0 root not found for {ch} at Lam={lam}")
        lecs[lkey] = float(u_root * scale)

    # Orders nu >= 1 are STRICTLY LINEAR in the new LECs at order nu!!
    for nu in range(1, max_order + 1):
        ops = LY_ORDER_OPS[ch][nu]
        if not ops:
            continue
        pts = fits[nu]
        assert len(pts) == len(ops), f"{ch} order {nu}: {len(pts)} != {len(ops)}"
        m = len(ops)
        # Base potentials with new LECs at order nu set to 0
        Vs_base = build_ly_potentials(cg, lecs, nu)
        A_lin = np.zeros((m, m), dtype=float)
        b_rhs = np.zeros(m, dtype=float)
        for r, (pw_name, tlab) in enumerate(pts):
            pidx = t_idx[tlab]
            oi = obs_idx(pw_name)
            T_base = cg.solve_dwpt_on_shell(Vs_base, pidx)
            ph_base = pert_phases_from_t_list(T_base, p_ons[pidx], cg.coupled, d1_pos=d1_pos)
            # Total phase shift with new LECs = 0
            tot_base = sum(x[oi] for x in ph_base)
            b_rhs[r] = target_val(pw_name, tlab) - tot_base
            # Linear response of order nu to unit operator j at order nu (only enters V^(nu) linearly!)
            for c_idx, (_, opkey) in enumerate(ops):
                op_mat = cg.ct(opkey)
                alpha = 1.0 / max(float(np.max(np.abs(op_mat))), 1e-30) * 1e-4
                Vs_tmp = list(Vs_base)
                Vs_tmp[nu] = Vs_base[nu] + alpha * op_mat
                T_tmp = cg.solve_dwpt_on_shell(Vs_tmp, pidx)
                ph_tmp = pert_phases_from_t_list(T_tmp, p_ons[pidx], cg.coupled, d1_pos=d1_pos)
                tot_tmp = sum(x[oi] for x in ph_tmp)
                A_lin[r, c_idx] = (tot_tmp - tot_base) / alpha
        # Solve linear system with column scaling for numerical stability
        col_norms = np.linalg.norm(A_lin, axis=0)
        A_sc = A_lin / col_norms[None, :]
        x_sc = np.linalg.solve(A_sc, b_rhs)
        x_sol = x_sc / col_norms
        for c_idx, (lkey, _) in enumerate(ops):
            lecs[lkey] = float(x_sol[c_idx])
    return lecs, cg


def eval_ly_phases(
    ch: str,
    lam: float,
    lecs: dict[str, float],
    tlabs: list[float],
    max_order: int = 3,
    n_quad: int = 80,
    reg_kind: str = "exp6",
    n_ang: int = 44,
) -> dict[int, np.ndarray]:
    """Return dict order -> array of shape (len(tlabs), d_obs) cumulative phase shifts (deg)."""
    p_ons = [p_on_from_tlab(t) for t in tlabs]
    cg = ChannelGrid(ch, lam, n_quad=n_quad, reg_kind=reg_kind, n_ang=n_ang, p_on_list=p_ons)
    Vs = build_ly_potentials(cg, lecs, max_order)
    d_obs = 3 if cg.coupled else 1
    out = {nu: np.zeros((len(tlabs), d_obs), dtype=float) for nu in range(max_order + 1)}
    d1_pos = (ch == "3S1-3D1")
    for i, p_on in enumerate(p_ons):
        T_list = cg.solve_dwpt_on_shell(Vs, i)
        ph_list = pert_phases_from_t_list(T_list, p_on, cg.coupled, d1_pos=d1_pos)
        cum = np.zeros(d_obs, dtype=float)
        for nu in range(max_order + 1):
            cum = cum + ph_list[nu]
            out[nu][i] = cum
    return out


def eval_ly_t_matrices(
    ch: str,
    lam: float,
    lecs: dict[str, float],
    tlabs: list[float],
    max_order: int = 3,
    n_quad: int = 80,
    reg_kind: str = "exp6",
    n_ang: int = 44,
) -> dict[int, list[np.ndarray]]:
    """Return dict order -> list of cumulative on-shell T matrices."""
    p_ons = [p_on_from_tlab(t) for t in tlabs]
    cg = ChannelGrid(ch, lam, n_quad=n_quad, reg_kind=reg_kind, n_ang=n_ang, p_on_list=p_ons)
    Vs = build_ly_potentials(cg, lecs, max_order)
    out = {nu: [] for nu in range(max_order + 1)}
    for i in range(len(p_ons)):
        T_list = cg.solve_dwpt_on_shell(Vs, i)
        cum = np.zeros_like(T_list[0])
        for nu in range(max_order + 1):
            cum = cum + T_list[nu]
            out[nu].append(cum.copy())
    return out


def build_soft_potential(
    cg: ChannelGrid, op_names: list[str], params: np.ndarray, order: int, nonpert_lo: bool | None = None
) -> np.ndarray:
    """Full potential V_soft^(order) = f_Lam [ V_pi^(<=order) + sum_i params[i] * ct_i ] f_Lam."""
    if nonpert_lo is None:
        nonpert_lo = cg.nonpert_lo
    V = np.zeros_like(cg.pion("OPE"))
    if nonpert_lo:
        V += cg.pion("OPE")
        if order >= 2:
            V += cg.pion("TPE2")
        if order >= 3:
            V += cg.pion("TPE3")
    else:
        if order >= 1:
            V += cg.pion("OPE")
        if order >= 3:
            V += cg.pion("TPE2")
    for op, val in zip(op_names, params):
        V += val * cg.ct(op)
    return V


def run_self_tests() -> None:
    print("=== Running nn_eft.py self-tests ===")
    # 1. Test partial-wave projection against direct 3D integration (already checked in standalone, verify Hermiticity + Born sign vs PWA93)
    pwa = json.load(open("submission/PC-005350/data/pwa93_np.json"))["data"]
    tlab = 50.0
    p50 = p_on_from_tlab(tlab)
    print(f"p_on(50 MeV) = {p50:.6f} MeV, M_N = {M_N:.6f} MeV")
    print("Test 1: Born OPE vs PWA93 in peripheral waves at T_lab = 50 MeV:")
    for ch, names in [
        ("1D2", ["1D2"]),
        ("3D2", ["3D2"]),
        ("3D3-3G3", ["3D3", "3G3", "e3"]),
        ("1F3", ["1F3"]),
        ("3F3", ["3F3"]),
    ]:
        cg = ChannelGrid(ch, lam=2500.0, n_quad=32, p_on_list=[p50])
        V = cg.submatrix(cg.pion("OPE"), 0)
        os_idx = list(cg.on_shell_indices())
        V_os = V[np.ix_(os_idx, os_idx)]
        ph_born = pert_phases_from_t_list([np.zeros_like(V_os), V_os], p50, cg.coupled)[1]
        ph_ref = [pwa[nm]["50"] for nm in names]
        diffs = [a - b for a, b in zip(ph_born, ph_ref)]
        print(f"  {ch:8s}: Born={np.round(ph_born,4)}  PWA93={np.round(ph_ref,4)}  diff={np.round(diffs,4)}")

    # 2. Test DWPT vs modified LS equations to machine precision!
    print("Test 2: Two-potential Moller DWPT vs modified LS equations:")
    for ch in ["1S0", "3S1-3D1", "3P0", "3P2-3F2"]:
        cg = ChannelGrid(ch, lam=500.0, n_quad=48, p_on_list=[p50])
        if ch == "1S0":
            lecs = {"C0": -6e-6, "C1": 1e-6, "D0": 2e-11, "C2": -3e-7, "D1": -5e-12, "E0": -1e-16, "C3": 1e-7, "D2": 1e-12, "E1": 2e-17, "F0": 1e-22}
        elif ch == "3S1-3D1":
            lecs = {"C0": -5e-6, "C1": 8e-7, "D0": 1.5e-11, "D0_SD": 3e-12, "C2": -2e-7, "D1": -4e-12, "D1_SD": -1e-12}
        elif ch == "3P0":
            lecs = {"D0": -3e-12, "D1": 5e-13, "E0": 2e-17, "D2": -2e-13, "E1": -5e-18}
        else:
            lecs = {"D0": -1e-12, "D1": 2e-13, "E0": -1e-17, "E0_PF": 2e-18, "D2": -1e-13, "E1": 3e-18, "E1_PF": -5e-19}
        Vs = build_ly_potentials(cg, lecs, 3)
        T_dw = cg.solve_dwpt_on_shell(Vs, 0)
        T_ls = cg.solve_dwpt_modified_ls(Vs, 0)
        err = max(np.max(np.abs(a - b)) for a, b in zip(T_dw, T_ls))
        print(f"  {ch:8s}: max|T_DWPT - T_modLS| = {err:.3e}")
        assert err < 1e-12, f"Mismatch in {ch}: {err}"

    # 3. Test perturbative Stapp phase shifts vs exact numerical derivatives at lambda = 0!
    print("Test 3: Perturbative Stapp phase shifts vs central finite differences:")
    for ch in ["1S0", "3S1-3D1"]:
        cg = ChannelGrid(ch, lam=500.0, n_quad=48, p_on_list=[p50])
        if ch == "1S0":
            lecs = {"C0": -6e-6, "C1": 1e-7, "D0": 2e-12, "C2": -3e-8, "D1": -5e-13, "E0": -1e-17, "C3": 1e-8, "D2": 1e-13, "E1": 2e-18, "F0": 1e-23}
        else:
            lecs = {"C0": -5e-6, "C1": 8e-8, "D0": 1.5e-12, "D0_SD": 3e-13, "C2": -2e-8, "D1": -4e-13, "D1_SD": -1e-13}
        Vs = build_ly_potentials(cg, lecs, 3)
        ph_pert = pert_phases_from_t_list(cg.solve_dwpt_on_shell(Vs, 0), p50, cg.coupled)

        def ph_of_l(lam_p):
            V = Vs[0] + lam_p * Vs[1] + (lam_p**2) * Vs[2] + (lam_p**3) * Vs[3]
            return phases_from_s(s_from_t(cg.solve_ls_on_shell(V, 0), p50), cg.coupled)

        h = 0.01
        # 4th-order central stencils for 0, 1st, 2nd, 3rd derivatives
        f0 = ph_of_l(0.0)
        fm2, fm1, fp1, fp2 = ph_of_l(-2*h), ph_of_l(-h), ph_of_l(h), ph_of_l(2*h)
        fm3, fp3 = ph_of_l(-3*h), ph_of_l(3*h)
        d0 = f0
        d1 = (fp2 * (-1) + fp1 * 8 + fm1 * (-8) + fm2 * 1) / (12 * h)
        d2 = (-fp2 + 16 * fp1 - 30 * f0 + 16 * fm1 - fm2) / (12 * h**2) / 2.0
        d3 = (-fp3 + 8 * fp2 - 13 * fp1 + 13 * fm1 - 8 * fm2 + fm3) / (8 * h**3) / 6.0
        for nu, (ap, fd) in enumerate(zip(ph_pert, [d0, d1, d2, d3])):
            print(f"  {ch:8s} nu={nu}: pert={np.round(ap,6)}  FD={np.round(fd,6)}  diff={np.max(np.abs(ap-fd)):.2e}")
            assert np.max(np.abs(ap - fd)) < (1e-4 if nu < 3 else 1e-2)

    # 4. Verify Hermiticity of all pion partial waves
    print("Test 4: Hermiticity of pion partial waves:")
    for ch in ["1S0", "3S1-3D1", "3P0", "3P1", "3P2-3F2"]:
        cg = ChannelGrid(ch, lam=500.0, n_quad=24, p_on_list=[p50])
        for ord_name in ["OPE", "TPE2", "TPE3"]:
            V = cg.pion(ord_name)
            asym = np.max(np.abs(V - V.T))
            assert asym < 1e-14, f"{ch} {ord_name} asym={asym}"
    print("ALL SELF-TESTS PASSED!")


if __name__ == "__main__":
    run_self_tests()
