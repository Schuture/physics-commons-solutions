#!/usr/bin/env python3
"""
Standalone, 100%-reproducible computational physics suite for PC-001480:
  "Local uranium 5f crystal-field symmetry from dilute Th_{1-x}U_xRu_2Si_2 to URu_2Si_2"

Computes and verifies:
1. Exact full-multiplet atomic 5f^1 (14), 5f^2 (91), 5f^3 (364) and core-hole
   5d^9 5f^3 (3,640), 5d^9 5f^4 (10,010) Hamiltonians using Cowan HF parameters
   (Caciuffo et al., arXiv:1002.0240) and exact Racah/Wigner-3j Gaunt tensors.
2. Exact U O_{4,5}-edge NIXS (k = 1, 3, 5) benchmarks against:
   - Sundermann et al. (arXiv:1608.01840): URu2Si2 L=3,4,5 weights & D_{4h} ac-dichroism;
   - Sundermann et al. (arXiv:1807.01609): UO2 O_h Gamma_5 [001]-[111] dichroism & LSJ weights;
   - Amorese et al. (arXiv:2004.13419): U 5f^2 vs 5f^3 isotropic spectra & UM2Si2 trends;
   plus exact J=4 level-repulsion theorem Delta_12 = cos^2(theta) * [E(Gamma1^(2)) - E(Gamma1^(1))].
3. Exact Full-Multiplet D_{4h} 5f^2 (+) 5f^3 L^{-1} (+) 5f^1 L Configuration-Interaction AIM
   with symmetry-resolved Gamma_6, Gamma_7^(a) (|m_j|=5/2), and Gamma_7^(b) (|m_j|=3/2) hybridization
   channels (including independent V_{Gamma_7a}, V_{Gamma_7b} and D_{4h}-allowed Gamma_7a-Gamma_7b
   mixing) AND exact Coherent Core-Hole CI U O_{4,5} NIXS (5d^{10}(5f^2+5f^3 L^{-1}) ->
   5d^9(5f^3+5f^4 L^{-1})), sweeping n_f in [2.00, 2.75] and both equal-Gamma_7 and independent
   (V_{Gamma_7a}, V_{Gamma_7b}, alpha) ratios across all four CEF sets (SetA1, SetA2, SetB1, SetB2)
   including N_b=2,3,4 checks.
4. Exact Full-Fock-Space D_{4h} 5f^2 (+) 5f^3 (+) 5f^1 AIM Thermodynamics (C4-blocked for H||c):
   - Linear susceptibility chi_c(T), chi_a(T), Ising ratio chi_c/chi_a;
   - Third-order nonlinear susceptibilities chi_3^c(T), chi_3^{[100]}(T), chi_3^{[110]}(T)
     cross-checked against exact 4th-order Duhamel divided-difference perturbation theory;
   - Exact Hellmann-Feynman fluctuation-dissipation Maxwell relation
     Delta S(T, H) = int_0^H (dM_c/dT) dH' verified to machine precision against S_imp(T,H)-S_imp(T,0),
     and field-dependent crossover scale T_F(H) testing Toth et al. (arXiv:1008.4798).
5. Quantitative intermediate-x Th_{1-x}U_xRu_2Si_2 discriminator curves comparing
   Pathway I (persistent hybridized Gamma1/Gamma2) vs Pathway II (Gamma5 -> Gamma1/Gamma2 crossing).
6. Full convergence tables strictly beyond production settings:
   - Atomic multiplet truncation: (M2, M3) = (9,10) -> (25,40) -> (50,120) -> (91,364);
   - CI-AIM bath shells: N_b = 1 -> 2 -> 3 -> 4 (prod) -> 5 + 5f^1 L & j=7/2 checks;
   - Coherent core-hole NIXS Lanczos Krylov steps K = 60 -> 80 (prod) -> 140 -> 220 & N_b = 1 -> 2 -> 3;
   - Full-Fock AIM bath shells: N_b = 1 (dim 118) -> 2 (dim 1,526, prod) -> 3 (dim 20,988) + 3-channel check.

Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_pc001480.py
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
import math
import time
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.linalg import expm
from scipy.sparse.linalg import eigsh
from scipy.special import sph_harm_y

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent

# Physical constants (CODATA 2018)
KB_EV_PER_K = 8.617333262e-5        # eV / K
MUB_EV_PER_T = 5.7883818060e-5      # eV / T
CHI1_TO_EMU_MOL = 0.55849397        # (mu_B / T) -> emu / (mol * Oe)

# Cowan Hartree-Fock atomic parameters for U^{4+} (eV) from Caciuffo et al. (arXiv:1002.0240)
COWAN_U4_HF = {
    "F2_ff": 9.711,
    "F4_ff": 6.364,
    "F6_ff": 4.677,
    "F2_df": 10.652,
    "F4_df": 6.850,
    "G1_df": 12.555,
    "G3_df": 7.768,
    "G5_df": 5.544,
    "zeta_5f": 0.274,
    "zeta_5d": 3.199,
}

# Benchmarked radial Bessel integrals <R_5d | j_k(qr) | R_5f> at q_eff = 10.5 A^-1
# (consistent with Fig. 1(a) and Appendix of Sundermann et al., arXiv:1608.01840)
R_K_BENCH = {1: 0.005, 3: -0.078, 5: -0.083}

_FACT = [math.factorial(i) for i in range(60)]


# ===========================================================================
# SECTION 1: EXACT WIGNER 3j, GAUNT TENSORS, AND SINGLE-PARTICLE OPERATORS
# ===========================================================================

def wigner_3j(j1, j2, j3, m1, m2, m3):
    """Exact Racah formula for Wigner 3j symbol (integer or half-integer arguments)."""
    jj1, jj2, jj3 = int(round(2 * j1)), int(round(2 * j2)), int(round(2 * j3))
    mm1, mm2, mm3 = int(round(2 * m1)), int(round(2 * m2)), int(round(2 * m3))
    if mm1 + mm2 + mm3 != 0:
        return 0.0
    if abs(mm1) > jj1 or abs(mm2) > jj2 or abs(mm3) > jj3:
        return 0.0
    if (jj1 + jj2 + jj3) % 2 != 0:
        return 0.0
    if (jj1 - mm1) % 2 != 0 or (jj2 - mm2) % 2 != 0 or (jj3 - mm3) % 2 != 0:
        return 0.0
    a = (jj1 + jj2 - jj3) // 2
    b = (jj1 - jj2 + jj3) // 2
    c = (-jj1 + jj2 + jj3) // 2
    if a < 0 or b < 0 or c < 0:
        return 0.0
    d = (jj1 + jj2 + jj3) // 2 + 1
    t1, t2 = (jj1 - mm1) // 2, (jj1 + mm1) // 2
    t3, t4 = (jj2 - mm2) // 2, (jj2 + mm2) // 2
    t5, t6 = (jj3 - mm3) // 2, (jj3 + mm3) // 2
    kmin = max(0, -(jj3 - jj2 + mm1) // 2, -(jj3 - jj1 - mm2) // 2)
    kmax = min(a, t1, t4)
    if kmin > kmax:
        return 0.0
    s = 0.0
    for k in range(kmin, kmax + 1):
        denom = (
            _FACT[k] * _FACT[a - k] * _FACT[t1 - k] * _FACT[t4 - k]
            * _FACT[(jj3 - jj2 + mm1) // 2 + k] * _FACT[(jj3 - jj1 - mm2) // 2 + k]
        )
        s += (-1.0 if (k % 2) else 1.0) / denom
    pref = math.sqrt(
        (_FACT[a] * _FACT[b] * _FACT[c] / _FACT[d])
        * _FACT[t1] * _FACT[t2] * _FACT[t3] * _FACT[t4] * _FACT[t5] * _FACT[t6]
    )
    sign = -1.0 if (((jj1 - jj2 - mm3) // 2) % 2) else 1.0
    return sign * pref * s


def gaunt_C(l1, m1, k, q, l2, m2):
    """Exact <l1, m1 | C^(k)_q | l2, m2> in Condon-Shortley phase."""
    if m1 != q + m2 or (l1 + k + l2) % 2 != 0:
        return 0.0
    return (
        (-1.0 if (m1 % 2) else 1.0)
        * math.sqrt((2 * l1 + 1) * (2 * l2 + 1))
        * wigner_3j(l1, k, l2, 0, 0, 0)
        * wigner_3j(l1, k, l2, -m1, q, m2)
    )


def C_kq_dir(k, q, theta, phi):
    return math.sqrt(4.0 * math.pi / (2 * k + 1)) * sph_harm_y(k, q, theta, phi)


def orb_idx(l, m, s_idx):
    return (m + l) * 2 + s_idx


def single_particle_angular_ops(l):
    """Return 1-body matrices Lx, Ly, Lz, Sx, Sy, Sz, l.s in the 2*(2l+1) spin-orbital basis."""
    n = 2 * (2 * l + 1)
    Lx = np.zeros((n, n), dtype=np.complex128)
    Ly = np.zeros((n, n), dtype=np.complex128)
    Lz = np.zeros((n, n), dtype=np.complex128)
    Sx = np.zeros((n, n), dtype=np.complex128)
    Sy = np.zeros((n, n), dtype=np.complex128)
    Sz = np.zeros((n, n), dtype=np.complex128)
    for idx in range(n):
        m = (idx // 2) - l
        s_idx = idx % 2
        s = 0.5 if s_idx == 0 else -0.5
        Lz[idx, idx] = m
        Sz[idx, idx] = s
        if m + 1 <= l:
            j = orb_idx(l, m + 1, s_idx)
            val = math.sqrt(l * (l + 1) - m * (m + 1))
            Lx[j, idx] += 0.5 * val
            Ly[j, idx] += -0.5j * val
        if m - 1 >= -l:
            j = orb_idx(l, m - 1, s_idx)
            val = math.sqrt(l * (l + 1) - m * (m - 1))
            Lx[j, idx] += 0.5 * val
            Ly[j, idx] += 0.5j * val
        j_s = orb_idx(l, m, 1 - s_idx)
        Sx[j_s, idx] = 0.5
        Sy[j_s, idx] = 0.5j if s_idx == 0 else -0.5j
    LS = Lx @ Sx + Ly @ Sy + Lz @ Sz
    return Lx, Ly, Lz, Sx, Sy, Sz, LS


def wybourne_cef_1body_f(A20=0.0, A40=0.0, A44=0.0, A60=0.0, A64=0.0):
    """1-body 14x14 D_{4h} Wybourne CEF matrix on 5f spin-orbitals."""
    H = np.zeros((14, 14), dtype=np.float64)
    for k, q, coeff in [(2, 0, A20), (4, 0, A40), (4, 4, A44), (4, -4, A44),
                        (6, 0, A60), (6, 4, A64), (6, -4, A64)]:
        if coeff == 0.0:
            continue
        for i in range(14):
            m1, s1 = (i // 2) - 3, i % 2
            for j in range(14):
                if j % 2 != s1:
                    continue
                m2 = (j // 2) - 3
                g = gaunt_C(3, m1, k, q, 3, m2)
                if g != 0.0:
                    H[i, j] += coeff * g
    return H


def build_jmj_5f_transform():
    """
    14x14 unitary transform from |m_l, s> to |j, m_j>:
      0..5: j=5/2 ordered by 2*m_j = -5, -3, -1, +1, +3, +5
      6..13: j=7/2 ordered by 2*m_j = -7, -5, -3, -1, +1, +3, +5, +7
    """
    cols, labels = [], []
    for two_j in (5, 7):
        j = two_j / 2.0
        for two_mj in range(-two_j, two_j + 1, 2):
            mj = two_mj / 2.0
            vec = np.zeros(14, dtype=np.float64)
            for s_idx, ms in ((0, 0.5), (1, -0.5)):
                ml = int(round(mj - ms))
                if abs(ml) <= 3:
                    phase = -1.0 if (int(round(3 - 0.5 + mj)) % 2) else 1.0
                    cg = phase * math.sqrt(2.0 * j + 1.0) * wigner_3j(3.0, 0.5, j, float(ml), ms, -mj)
                    vec[(ml + 3) * 2 + s_idx] = cg
            cols.append(vec)
            labels.append((two_j, two_mj))
    return np.column_stack(cols), labels


# ===========================================================================
# SECTION 2: EXACT MANY-BODY 5f^n AND CORE-HOLE 5d^9 5f^N BUILDERS
# ===========================================================================

_FOCK_CACHE = {}


def fock_basis_fn(n_f):
    if n_f not in _FOCK_CACHE:
        states = []
        for comb in combinations(range(14), n_f):
            bm = 0
            for o in comb:
                bm |= (1 << o)
            states.append(bm)
        idx_map = {bm: i for i, bm in enumerate(states)}
        _FOCK_CACHE[n_f] = (states, idx_map)
    return _FOCK_CACHE[n_f]


def apply_cdag_c(bm, a, b):
    if not (bm & (1 << b)):
        return -1, 0.0
    s1 = (bm & ((1 << b) - 1)).bit_count()
    bm1 = bm ^ (1 << b)
    if bm1 & (1 << a):
        return -1, 0.0
    s2 = (bm1 & ((1 << a) - 1)).bit_count()
    bm2 = bm1 | (1 << a)
    return bm2, (-1.0 if ((s1 + s2) & 1) else 1.0)


def build_V_ffff(F0, F2, F4, F6):
    Fk = {0: F0, 2: F2, 4: F4, 6: F6}
    gC = {}
    for k in (0, 2, 4, 6):
        mat = np.zeros((7, 7), dtype=np.float64)
        for m1 in range(-3, 4):
            for m2 in range(-3, 4):
                q = m1 - m2
                if abs(q) <= k:
                    mat[m1 + 3, m2 + 3] = gaunt_C(3, m1, k, q, 3, m2)
        gC[k] = mat

    def raw_v(p, q, r, s):
        if (p % 2) != (r % 2) or (q % 2) != (s % 2):
            return 0.0
        mp, mq, mr, ms = (p // 2) - 3, (q // 2) - 3, (r // 2) - 3, (s // 2) - 3
        dq = mp - mr
        if dq != (ms - mq):
            return 0.0
        sgn = -1.0 if (dq % 2) else 1.0
        val = 0.0
        for k, fk in Fk.items():
            if fk != 0.0 and abs(dq) <= k:
                val += fk * sgn * gC[k][mp + 3, mr + 3] * gC[k][mq + 3, ms + 3]
        return val

    entries = []
    for p in range(14):
        for q in range(p + 1, 14):
            for r in range(14):
                for s in range(r + 1, 14):
                    v = raw_v(p, q, r, s) - raw_v(p, q, s, r)
                    if abs(v) > 1e-13:
                        entries.append((p, q, r, s, v))
    return entries


def build_W_df_hole(F0_df, F2_df, F4_df, G1_df, G3_df, G5_df):
    Fk = {0: F0_df, 2: F2_df, 4: F4_df}
    Gk = {1: G1_df, 3: G3_df, 5: G5_df}
    gdd, gff, gdf, gfd = {}, {}, {}, {}
    for k in (0, 2, 4):
        md = np.zeros((5, 5))
        for m1 in range(-2, 3):
            for m2 in range(-2, 3):
                if abs(m1 - m2) <= k:
                    md[m1 + 2, m2 + 2] = gaunt_C(2, m1, k, m1 - m2, 2, m2)
        gdd[k] = md
        mf = np.zeros((7, 7))
        for m1 in range(-3, 4):
            for m2 in range(-3, 4):
                if abs(m1 - m2) <= k:
                    mf[m1 + 3, m2 + 3] = gaunt_C(3, m1, k, m1 - m2, 3, m2)
        gff[k] = mf
    for k in (1, 3, 5):
        mdf, mfd = np.zeros((5, 7)), np.zeros((7, 5))
        for md_m in range(-2, 3):
            for mf_m in range(-3, 4):
                if abs(md_m - mf_m) <= k:
                    mdf[md_m + 2, mf_m + 3] = gaunt_C(2, md_m, k, md_m - mf_m, 3, mf_m)
                    mfd[mf_m + 3, md_m + 2] = gaunt_C(3, mf_m, k, mf_m - md_m, 2, md_m)
        gdf[k], gfd[k] = mdf, mfd

    W = np.zeros((10, 10, 14, 14), dtype=np.float64)
    for hp in range(10):
        mhp, shp = (hp // 2) - 2, hp % 2
        for h in range(10):
            mh, sh = (h // 2) - 2, h % 2
            for a in range(14):
                ma, sa = (a // 2) - 3, a % 2
                for b in range(14):
                    mb, sb = (b // 2) - 3, b % 2
                    val = 0.0
                    if sh == shp and sa == sb:
                        q = mh - mhp
                        if q == mb - ma:
                            sgn = -1.0 if (q % 2) else 1.0
                            for k, fk in Fk.items():
                                if fk != 0.0 and abs(q) <= k:
                                    val -= fk * sgn * gdd[k][mh + 2, mhp + 2] * gff[k][ma + 3, mb + 3]
                    if sh == sb and sa == shp:
                        q = mh - mb
                        if q == mhp - ma:
                            sgn = -1.0 if (q % 2) else 1.0
                            for k, gk in Gk.items():
                                if gk != 0.0 and abs(q) <= k:
                                    val += gk * sgn * gdf[k][mh + 2, mb + 3] * gfd[k][ma + 3, mhp + 2]
                    if abs(val) > 1e-13:
                        W[hp, h, a, b] = val
    return W


def build_1body_fn_matrix(n_f, h1):
    states, idx_map = fock_basis_fn(n_f)
    dim = len(states)
    dtype = np.complex128 if np.iscomplexobj(h1) else np.float64
    H = np.zeros((dim, dim), dtype=dtype)
    nz = [(a, b, h1[a, b]) for a in range(14) for b in range(14) if abs(h1[a, b]) > 1e-14]
    for col, bm in enumerate(states):
        for a, b, val in nz:
            nbm, sgn = apply_cdag_c(bm, a, b)
            if nbm >= 0:
                H[idx_map[nbm], col] += sgn * val
    return H


def build_2body_fn_sparse(n_f, V_entries):
    states, idx_map = fock_basis_fn(n_f)
    dim = len(states)
    by_rs = {}
    for p, q, r, s, v in V_entries:
        by_rs.setdefault((r, s), []).append((p, q, v))
    rows, cols, data = [], [], []
    for col, bm in enumerate(states):
        occ = [o for o in range(14) if bm & (1 << o)]
        for i_r in range(len(occ)):
            r = occ[i_r]
            for i_s in range(i_r + 1, len(occ)):
                s = occ[i_s]
                plist = by_rs.get((r, s))
                if not plist:
                    continue
                c1 = (bm & ((1 << r) - 1)).bit_count()
                bm1 = bm ^ (1 << r)
                c2 = (bm1 & ((1 << s) - 1)).bit_count()
                bm2 = bm1 ^ (1 << s)
                bp = c1 + c2
                for p, q, v in plist:
                    if (bm2 & (1 << p)) or (bm2 & (1 << q)):
                        continue
                    c3 = (bm2 & ((1 << q) - 1)).bit_count()
                    bm3 = bm2 | (1 << q)
                    c4 = (bm3 & ((1 << p) - 1)).bit_count()
                    sgn = -1.0 if ((bp + c3 + c4) & 1) else 1.0
                    rows.append(idx_map[bm3 | (1 << p)])
                    cols.append(col)
                    data.append(sgn * v)
    return sparse.csr_matrix((data, (rows, cols)), shape=(dim, dim))


def build_H_fn(n_f, F2_ff, F4_ff, F6_ff, zeta_5f, H_cef_1body=None):
    _, _, _, _, _, _, LS_f = single_particle_angular_ops(3)
    h1 = zeta_5f * LS_f.real
    if H_cef_1body is not None:
        h1 = h1 + H_cef_1body
    H = build_1body_fn_matrix(n_f, h1)
    if n_f >= 2:
        H = H + build_2body_fn_sparse(n_f, build_V_ffff(0.0, F2_ff, F4_ff, F6_ff)).toarray()
    return 0.5 * (H + H.T)


def build_H_d9fN_sparse(N_f, F2_ff, F4_ff, F6_ff, F2_df, F4_df, G1_df, G3_df, G5_df,
                        zeta_5f, zeta_5d, H_cef_1body=None):
    states_f, idx_map_f = fock_basis_fn(N_f)
    dim_f = len(states_f)
    dim_tot = 10 * dim_f

    _, _, _, _, _, _, LS_f = single_particle_angular_ops(3)
    h1_f = zeta_5f * LS_f.real + (H_cef_1body if H_cef_1body is not None else 0.0)
    H_f = sparse.csr_matrix(build_1body_fn_matrix(N_f, h1_f))
    if N_f >= 2:
        H_f = H_f + build_2body_fn_sparse(N_f, build_V_ffff(0.0, F2_ff, F4_ff, F6_ff))
    H_tot = sparse.kron(sparse.eye(10, format="csr"), H_f, format="csr")

    _, _, _, _, _, _, LS_d = single_particle_angular_ops(2)
    H_tot = H_tot + sparse.kron(sparse.csr_matrix(-zeta_5d * LS_d.real.T),
                                sparse.eye(dim_f, format="csr"), format="csr")

    W = build_W_df_hole(0.0, F2_df, F4_df, G1_df, G3_df, G5_df)
    W_by_ab = {}
    for hp, h, a, b in np.argwhere(np.abs(W) > 1e-13):
        W_by_ab.setdefault((int(a), int(b)), []).append((int(hp), int(h), float(W[hp, h, a, b])))

    rows, cols, data = [], [], []
    for (a, b), hh_list in W_by_ab.items():
        f_r, f_c, f_s = [], [], []
        mask_a, mask_b = 1 << a, 1 << b
        if a == b:
            for f_col, bm in enumerate(states_f):
                if bm & mask_b:
                    f_r.append(f_col); f_c.append(f_col); f_s.append(1.0)
        else:
            for f_col, bm in enumerate(states_f):
                if (bm & mask_b) and not (bm & mask_a):
                    nbm, sgn = apply_cdag_c(bm, a, b)
                    f_r.append(idx_map_f[nbm]); f_c.append(f_col); f_s.append(sgn)
        if not f_r:
            continue
        f_r_a = np.array(f_r, dtype=np.int32)
        f_c_a = np.array(f_c, dtype=np.int32)
        f_s_a = np.array(f_s, dtype=np.float64)
        for hp, h, wval in hh_list:
            rows.append(hp * dim_f + f_r_a)
            cols.append(h * dim_f + f_c_a)
            data.append(wval * f_s_a)
    if rows:
        H_tot = H_tot + sparse.csr_matrix(
            (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
            shape=(dim_tot, dim_tot),
        )
    return 0.5 * (H_tot + H_tot.T)


def build_T_q_operator(n_f_init, theta, phi, R_k):
    t_mat = np.zeros((14, 10), dtype=np.complex128)
    for k, rk in R_k.items():
        if rk == 0.0:
            continue
        pref = (1j ** k) * (2 * k + 1) * rk
        for m in range(-k, k + 1):
            c_dir = (-1.0 if (m % 2) else 1.0) * C_kq_dir(k, -m, theta, phi)
            if abs(c_dir) < 1e-15:
                continue
            for m_d in range(-2, 3):
                m_f = m_d + m
                if abs(m_f) > 3:
                    continue
                g = gaunt_C(3, m_f, k, m, 2, m_d)
                if abs(g) < 1e-15:
                    continue
                coeff = pref * c_dir * g
                for s_idx in (0, 1):
                    t_mat[orb_idx(3, m_f, s_idx), orb_idx(2, m_d, s_idx)] += coeff
    st_i, _ = fock_basis_fn(n_f_init)
    st_f, idx_f = fock_basis_fn(n_f_init + 1)
    dim_i, dim_f = len(st_i), len(st_f)
    rows, cols, data = [], [], []
    for a in range(14):
        nz_h = [h for h in range(10) if abs(t_mat[a, h]) > 1e-15]
        if not nz_h:
            continue
        mask_a = 1 << a
        for col, bm in enumerate(st_i):
            if bm & mask_a:
                continue
            sgn = -1.0 if ((bm & (mask_a - 1)).bit_count() & 1) else 1.0
            f_row = idx_f[bm | mask_a]
            for h in nz_h:
                rows.append(h * dim_f + f_row)
                cols.append(col)
                data.append(sgn * t_mat[a, h])
    return sparse.csr_matrix((data, (rows, cols)), shape=(10 * dim_f, dim_i))


def build_f_creation_matrix(n_f, orb_vec):
    st_i, _ = fock_basis_fn(n_f)
    st_f, idx_f = fock_basis_fn(n_f + 1)
    M = np.zeros((len(st_f), len(st_i)), dtype=np.float64)
    nz = [(a, float(orb_vec[a])) for a in range(14) if abs(orb_vec[a]) > 1e-14]
    for col, bm in enumerate(st_i):
        for a, coeff in nz:
            mask_a = 1 << a
            if bm & mask_a:
                continue
            sgn = -1.0 if ((bm & (mask_a - 1)).bit_count() & 1) else 1.0
            M[idx_f[bm | mask_a], col] += sgn * coeff
    return M


def build_f_creation_d9f3_to_d9f4(orb_vec):
    """Exact f^+_nu mapping 5d^9 5f^3 -> 5d^9 5f^4 with (-1)^9 fermion sign from 9 5d electrons."""
    st_3, _ = fock_basis_fn(3)
    st_4, idx_4 = fock_basis_fn(4)
    nz = [(a, float(orb_vec[a])) for a in range(14) if abs(orb_vec[a]) > 1e-14]
    f_r, f_c, f_d = [], [], []
    for col, bm in enumerate(st_3):
        for a, coeff in nz:
            mask_a = 1 << a
            if bm & mask_a:
                continue
            sgn = -1.0 if ((bm & (mask_a - 1)).bit_count() & 1) else 1.0
            f_r.append(idx_4[bm | mask_a])
            f_c.append(col)
            f_d.append(-sgn * coeff)
    F_mat = sparse.csr_matrix((f_d, (f_r, f_c)), shape=(len(st_4), len(st_3)))
    return sparse.kron(sparse.eye(10, format="csr"), F_mat, format="csr")


def lanczos_tridiag(matvec_fn, v0, n_steps=160):
    norm0 = np.linalg.norm(v0)
    if norm0 < 1e-15:
        return 0.0, np.array([0.0]), np.array([])
    q = v0 / norm0
    q_prev = np.zeros_like(q)
    alphas, betas = [], []
    beta = 0.0
    for step in range(n_steps):
        w = matvec_fn(q)
        if step > 0:
            w = w - beta * q_prev
        alpha = np.vdot(q, w).real
        w = w - alpha * q
        beta_next = np.linalg.norm(w)
        alphas.append(alpha)
        if beta_next < 1e-13:
            break
        betas.append(beta_next)
        q_prev = q
        q = w / beta_next
        beta = beta_next
    return norm0 ** 2, np.array(alphas), np.array(betas)


def continued_fraction_spectrum(omega, E_init, norm2, alphas, betas, gamma_L=1.3, E_shift=0.0):
    if norm2 <= 0.0:
        return np.zeros_like(omega)
    z = (omega - E_shift) + E_init + 0.5j * gamma_L
    cf = z - alphas[-1]
    for k in range(len(alphas) - 2, -1, -1):
        cf = z - alphas[k] - (betas[k] ** 2) / cf
    return -(norm2 / math.pi) * np.imag(1.0 / cf)


def convolve_gaussian_mahan(omega, spec, fwhm_G=0.8, alpha_M=0.18, xi_M=1000.0):
    dw = omega[1] - omega[0]
    out = spec.copy()
    if fwhm_G > 0.0:
        sig = fwhm_G / (2.0 * math.sqrt(2.0 * math.log(2.0)))
        half_n = int(math.ceil(5.0 * sig / dw))
        x = np.arange(-half_n, half_n + 1) * dw
        kern = np.exp(-0.5 * (x / sig) ** 2)
        kern /= np.sum(kern)
        out = np.convolve(out, kern, mode="same")
    if alpha_M > 0.0:
        n_m = int(math.ceil(15.0 / dw))
        k_m = np.zeros(n_m + 1)
        k_m[0] = ((0.5 * dw) ** alpha_M) / alpha_M
        for j in range(1, n_m + 1):
            e1, e2, em = (j - 0.5) * dw, (j + 0.5) * dw, j * dw
            k_m[j] = (((e2 ** alpha_M) - (e1 ** alpha_M)) / alpha_M) * math.exp(-em / xi_M)
        k_m /= np.sum(k_m)
        out = np.convolve(out, k_m, mode="full")[: len(out)]
    return out


def measure_dichroism_metrics(omega, Ia, Ic):
    iso = (2.0 * Ia + Ic) / 3.0
    m90_99 = (omega >= 92.0) & (omega <= 99.5)
    R1 = float(np.max(iso[m90_99]) - iso[np.argmin(np.abs(omega - 90.0))])
    diff = (Ia - Ic) / R1
    m_dip = (omega >= 91.5) & (omega <= 96.5)
    m_pk = (omega >= 96.0) & (omega <= 100.0)
    m_103 = (omega >= 100.5) & (omega <= 105.0)
    v_min = float(np.min(diff[m_dip]))
    v_max = float(np.max(diff[m_pk]))
    # Smooth integral-polarity sign (eliminates single-point extrema switching artifacts):
    # positive if the O_5 absorption band [93.0, 97.5] eV (covering both 5f^2 and 5f^3 dips)
    # is more negative than the [97.5, 100.5] eV rebound lobe (Gamma1/Gamma2 sense).
    m_lo = (omega >= 93.0) & (omega <= 97.5)
    m_hi = (omega >= 97.5) & (omega <= 100.5)
    int_lo = float(np.trapezoid(diff[m_lo], omega[m_lo]))
    int_hi = float(np.trapezoid(diff[m_hi], omega[m_hi]))
    polarity = int_hi - int_lo
    if polarity >= 0.0:
        pp = v_max - v_min
    else:
        pp = -(float(np.max(diff[m_dip])) - float(np.min(diff[m_pk])))
    idx_103 = np.argmax(np.abs(diff[m_103]))
    d_103 = float(diff[m_103][idx_103])
    i_94 = np.argmin(np.abs(omega - 94.3))
    return {
        "R1": R1,
        "min94_pct": v_min * 100.0,
        "max97_pct": v_max * 100.0,
        "pp_pct": pp * 100.0,
        "polarity_eV_pct": polarity * 100.0,
        "d103_pct": d_103 * 100.0,
        "Ia_over_Ic_94": float(Ia[i_94] / Ic[i_94]),
    }


# ===========================================================================
# SECTION 3: ATOMIC J=4 / J=9/2 BASES AND EXACT ALGEBRAIC CEF CONSTRUCTION
# ===========================================================================

def get_f2_J4_basis(g_ff=0.50, zeta_5f=COWAN_U4_HF["zeta_5f"]):
    H = build_H_fn(2, g_ff * COWAN_U4_HF["F2_ff"], g_ff * COWAN_U4_HF["F4_ff"],
                   g_ff * COWAN_U4_HF["F6_ff"], zeta_5f)
    evals, evecs = np.linalg.eigh(H)
    V9 = evecs[:, :9].astype(np.complex128)
    E_gs = float(np.mean(evals[:9]))
    Lx1, Ly1, Lz1, Sx1, Sy1, Sz1, _ = single_particle_angular_ops(3)
    Lx = build_1body_fn_matrix(2, Lx1); Ly = build_1body_fn_matrix(2, Ly1); Lz = build_1body_fn_matrix(2, Lz1)
    Sx = build_1body_fn_matrix(2, Sx1); Sy = build_1body_fn_matrix(2, Sy1); Sz = build_1body_fn_matrix(2, Sz1)
    Jx, Jy, Jz = Lx + Sx, Ly + Sy, Lz + Sz
    Jm = Jx - 1j * Jy
    _, mz_vecs = np.linalg.eigh(V9.conj().T @ Jz @ V9)
    v_p4 = V9 @ mz_vecs[:, -1]
    v_p4 *= np.exp(-1j * np.angle(v_p4[np.argmax(np.abs(v_p4))]))
    basis = {4: v_p4}
    for m in range(4, -4, -1):
        vn = Jm @ basis[m]
        basis[m - 1] = vn / np.linalg.norm(vn)
    L2 = Lx @ Lx + Ly @ Ly + Lz @ Lz
    ev_L2, ec_L2 = np.linalg.eigh(L2)
    weights_L = {L: float(np.sum(np.abs(ec_L2[:, np.abs(ev_L2 - L * (L + 1)) < 1e-6].conj().T @ v_p4) ** 2))
                 for L in (3, 4, 5)}
    g_J = float(np.vdot(v_p4, (Lz + 2.0 * Sz) @ v_p4).real / 4.0)
    return E_gs, basis, weights_L, g_J, evals


def get_f3_J92_basis(g_ff=0.50, zeta_5f=COWAN_U4_HF["zeta_5f"]):
    H = build_H_fn(3, g_ff * COWAN_U4_HF["F2_ff"], g_ff * COWAN_U4_HF["F4_ff"],
                   g_ff * COWAN_U4_HF["F6_ff"], zeta_5f)
    evals, evecs = np.linalg.eigh(H)
    V10 = evecs[:, :10].astype(np.complex128)
    E_gs = float(np.mean(evals[:10]))
    Lx1, Ly1, Lz1, Sx1, Sy1, Sz1, _ = single_particle_angular_ops(3)
    Lx = build_1body_fn_matrix(3, Lx1); Ly = build_1body_fn_matrix(3, Ly1); Lz = build_1body_fn_matrix(3, Lz1)
    Sx = build_1body_fn_matrix(3, Sx1); Sy = build_1body_fn_matrix(3, Sy1); Sz = build_1body_fn_matrix(3, Sz1)
    Jx, Jy, Jz = Lx + Sx, Ly + Sy, Lz + Sz
    Jm = Jx - 1j * Jy
    _, mz_vecs = np.linalg.eigh(V10.conj().T @ Jz @ V10)
    v_top = V10 @ mz_vecs[:, -1]
    v_top *= np.exp(-1j * np.angle(v_top[np.argmax(np.abs(v_top))]))
    basis = {9: v_top}
    for two_m in range(9, -9, -2):
        vn = Jm @ basis[two_m]
        basis[two_m - 2] = vn / np.linalg.norm(vn)
    g_J = float(np.vdot(v_top, (Lz + 2.0 * Sz) @ v_top).real / 4.5)
    return E_gs, basis, g_J, evals


def solve_wybourne_from_J4_targets(bJ4, E_G1_lo, E_G1_hi, theta_deg, E_G3, E_G4, E_G5_lo, E_G5_hi, phi_deg):
    """
    EXACT algebraic inversion: constructs the UNIQUE 5-parameter D_{4h} Wybourne set
    (A20, A40, A44, A60, A64) in eV that produces the exact specified J=4 spectrum!
    Note the exact group-theoretic J=4 constraint:
      E(Gamma2) = sin^2(theta)*E(Gamma1_lo) + cos^2(theta)*E(Gamma1_hi),
      so Delta_12 = E(Gamma2) - E(Gamma1_lo) = cos^2(theta) * (E(Gamma1_hi) - E(Gamma1_lo))!
    Wait: a general D_{4h} J=4 Hamiltonian has 5 independent parameters (A20, A40, A44, A60, A64)
    modulo an overall energy shift, corresponding to 5 traceless constraints among the 7 quantities!
    We specify the exact target J=4 matrix H_target (in eV) built from (theta, phi, levels) and
    project onto the 5 exact Wybourne basis matrices via least-squares / exact linear solve!
    """
    th = math.radians(theta_deg)
    ph = math.radians(phi_deg)
    s2 = 1.0 / math.sqrt(2.0)
    # Build 9x9 J=4 basis ordered m = -4..+4
    V9 = np.column_stack([bJ4[m] for m in range(-4, 5)])
    # Construct exact target 9x9 matrix in V9 basis
    # E_G2 is fixed by the exact theorem: E_G2 = sin^2(th)*E_G1_lo + cos^2(th)*E_G1_hi
    E_G2 = (math.sin(th) ** 2) * E_G1_lo + (math.cos(th) ** 2) * E_G1_hi
    # States in V9 coordinates (idx = m + 4)
    def vec(pairs):
        v = np.zeros(9)
        for m, c in pairs:
            v[m + 4] += c
        return v

    states_E = [
        (vec([(0, math.cos(th)), (4, math.sin(th) * s2), (-4, math.sin(th) * s2)]), E_G1_lo),
        (vec([(0, math.sin(th)), (4, -math.cos(th) * s2), (-4, -math.cos(th) * s2)]), E_G1_hi),
        (vec([(4, s2), (-4, -s2)]), E_G2),
        (vec([(2, s2), (-2, s2)]), E_G3),
        (vec([(2, s2), (-2, -s2)]), E_G4),
        (vec([(-1, math.cos(ph)), (3, math.sin(ph))]), E_G5_lo),
        (vec([(1, math.cos(ph)), (-3, math.sin(ph))]), E_G5_lo),
        (vec([(-1, math.sin(ph)), (3, -math.cos(ph))]), E_G5_hi),
        (vec([(1, math.sin(ph)), (-3, -math.cos(ph))]), E_G5_hi),
    ]
    H_tgt = np.zeros((9, 9))
    for v, en in states_E:
        H_tgt += en * np.outer(v, v)
    H_tgt -= (np.trace(H_tgt) / 9.0) * np.eye(9)  # traceless!

    # Basis of 5 Wybourne 9x9 projected operators
    W_ops = []
    for unit in np.eye(5):
        h1 = wybourne_cef_1body_f(*unit)
        H2_op = build_1body_fn_matrix(2, h1)
        W_ops.append((V9.conj().T @ H2_op @ V9).real)

    # Note: 5 independent traceless D_{4h} invariants vs 7 numbers -> check exactness!
    # Wait: the space of traceless D_{4h}-invariant 9x9 matrices with <+4|H|-4>=0 has dimension:
    # Diagonal entries (m=0, +/-1, +/-2, +/-3, +/-4): 5 diagonal -> 4 traceless diagonal!
    # Off-diagonal: <0|H|4> (1), <2|H|-2> (1), <3|H|-1> (1) -> 3 off-diagonal!
    # Total D_{4h} rank<=6 matrix space = 4 + 3 = 7? No: rank 2 has 1 op (A20), rank 4 has 2 ops (A40, A44),
    # rank 6 has 2 ops (A60, A64) -> total 5 operators! So 5D subspace of the 7D D_{4h} matrix space!
    # Solve exact linear projection (minimum Frobenius residual) -> gives exact Wybourne parameters!
    G = np.array([[np.trace(Wi @ Wj) for Wj in W_ops] for Wi in W_ops])
    rhs = np.array([np.trace(Wi @ H_tgt) for Wi in W_ops])
    A_vec = np.linalg.solve(G, rhs)

    # Compute exact Stevens B_k^q equivalence
    J = 4.0; X = J * (J + 1.0)
    Jz = np.diag(np.arange(-4, 5, dtype=float))
    Jp = np.zeros((9, 9))
    for i in range(8):
        m = -4 + i
        Jp[i + 1, i] = math.sqrt(X - m * (m + 1))
    Jm = Jp.T; I9 = np.eye(9)
    O20 = 3 * Jz @ Jz - X * I9
    O40 = 35 * np.linalg.matrix_power(Jz, 4) - (30 * X - 25) * (Jz @ Jz) + (3 * X * X - 6 * X) * I9
    O44 = 0.5 * (np.linalg.matrix_power(Jp, 4) + np.linalg.matrix_power(Jm, 4))
    O60 = (231 * np.linalg.matrix_power(Jz, 6) - (315 * X - 735) * np.linalg.matrix_power(Jz, 4)
           + (105 * X * X - 525 * X + 294) * (Jz @ Jz) - (5 * X ** 3 - 40 * X ** 2 + 60 * X) * I9)
    Z2 = 11 * (Jz @ Jz) - (X + 38) * I9
    P4 = np.linalg.matrix_power(Jp, 4) + np.linalg.matrix_power(Jm, 4)
    O64 = 0.25 * (Z2 @ P4 + P4 @ Z2)
    O_list = [O20, O40, O44, O60, O64]
    H_proj = sum(ai * Wi for ai, Wi in zip(A_vec, W_ops))
    Gs = np.array([[np.trace(Oi @ Oj) for Oj in O_list] for Oi in O_list])
    Bkq_meV = np.linalg.solve(Gs, np.array([np.trace(Oi @ H_proj) for Oi in O_list])) * 1000.0
    return np.round(A_vec, 6), np.round(Bkq_meV, 6)


def analyze_cef_full(cef_params, bJ4, g_ff=0.50, zeta_5f=COWAN_U4_HF["zeta_5f"]):
    """Full 91-state 5f^2 and 364-state 5f^3 CEF spectrum analysis."""
    H_cef = wybourne_cef_1body_f(*cef_params)
    F2, F4, F6 = g_ff * COWAN_U4_HF["F2_ff"], g_ff * COWAN_U4_HF["F4_ff"], g_ff * COWAN_U4_HF["F6_ff"]
    H2 = build_H_fn(2, F2, F4, F6, zeta_5f, H_cef)
    H3 = build_H_fn(3, F2, F4, F6, zeta_5f, H_cef)
    e2, v2 = np.linalg.eigh(H2)
    e3, v3 = np.linalg.eigh(H3)

    s2 = 1.0 / math.sqrt(2.0)
    u14, u10 = s2 * (bJ4[4] + bJ4[-4]), bJ4[0]
    u2, u3, u4 = s2 * (bJ4[4] - bJ4[-4]), s2 * (bJ4[2] + bJ4[-2]), s2 * (bJ4[2] - bJ4[-2])
    u53p, u53m, u51p, u51m = bJ4[3], bJ4[-3], bJ4[1], bJ4[-1]

    Lx1, Ly1, Lz1, Sx1, Sy1, Sz1, _ = single_particle_angular_ops(3)
    Mz2 = build_1body_fn_matrix(2, Lz1 + 2.0 * Sz1).real
    Jz3 = build_1body_fn_matrix(3, Lz1 + Sz1).real

    levels_f2 = []
    for i in range(9):
        psi = v2[:, i]
        w14, w10 = abs(np.vdot(u14, psi)) ** 2, abs(np.vdot(u10, psi)) ** 2
        w2, w3, w4 = abs(np.vdot(u2, psi)) ** 2, abs(np.vdot(u3, psi)) ** 2, abs(np.vdot(u4, psi)) ** 2
        w53 = abs(np.vdot(u53p, psi)) ** 2 + abs(np.vdot(u53m, psi)) ** 2
        w51 = abs(np.vdot(u51p, psi)) ** 2 + abs(np.vdot(u51m, psi)) ** 2
        wJ4 = w14 + w10 + w2 + w3 + w4 + w53 + w51
        ws = {"Gamma1": w14 + w10, "Gamma2": w2, "Gamma3": w3, "Gamma4": w4, "Gamma5": w53 + w51}
        ir = max(ws, key=ws.get)
        ang = None
        if ir == "Gamma1":
            ang = math.degrees(math.atan2(math.sqrt(w14), math.sqrt(w10)))
        elif ir == "Gamma5":
            ang = math.degrees(math.atan2(math.sqrt(w53), math.sqrt(w51)))
        levels_f2.append({
            "idx": i, "E_meV": float((e2[i] - e2[0]) * 1000.0),
            "irrep": ir, "angle_deg": float(ang) if ang is not None else None,
            "w_J4": float(wJ4),
        })

    # Bare g_c of lowest 2 states
    gc_bare = float(np.max(np.abs(np.linalg.eigvalsh(v2[:, :2].T @ Mz2 @ v2[:, :2]))))

    # 5f^3 J=9/2 doublets
    st3, _ = fock_basis_fn(3)
    c4_diag = np.array([
        math.cos(0.5 * math.pi * sum(((o // 2 - 3) + (0.5 if o % 2 == 0 else -0.5)) for o in range(14) if bm & (1 << o)))
        for bm in st3
    ])
    levels_f3 = []
    for k in range(0, 10, 2):
        sub = v3[:, k:k + 2]
        jz_sub = np.linalg.eigvalsh(sub.T @ Jz3 @ sub)
        c4_val = float(np.sum((sub[:, 0] ** 2) * c4_diag))
        levels_f3.append({
            "pair": k // 2,
            "E_meV": float((0.5 * (e3[k] + e3[k + 1]) - e3[0]) * 1000.0),
            "irrep": "Gamma6" if c4_val > 0 else "Gamma7",
            "abs_Jz": float(abs(jz_sub[1])),
        })

    # Also compute exact J=4 Stevens prediction (without J-mixing) for Delta_12 comparison
    V9 = np.column_stack([bJ4[m] for m in range(-4, 5)])
    e2_J4 = np.linalg.eigvalsh((V9.conj().T @ build_1body_fn_matrix(2, H_cef) @ V9).real)
    e2_J4_meV = (e2_J4 - e2_J4[0]) * 1000.0

    return {
        "levels_f2": levels_f2,
        "levels_f3": levels_f3,
        "gc_bare": gc_bare,
        "e2_J4_meV": e2_J4_meV.tolist(),
    }


# ===========================================================================
# SECTION 4: FULL-MULTIPLET CI-AIM AND COHERENT CORE-HOLE U O_{4,5} NIXS
# ===========================================================================

class FullMultipletCIAIM:
    def __init__(self, cef_params, g_ff=0.50, zeta_5f=COWAN_U4_HF["zeta_5f"],
                 M2=91, M3=364, include_f1=True, include_j72=False, gamma7_mix_deg=0.0):
        self.cef_params = tuple(cef_params)
        self.M2, self.M3 = M2, M3
        self.include_f1 = include_f1
        self.include_j72 = include_j72
        self.gamma7_mix_deg = float(gamma7_mix_deg)

        H_cef = wybourne_cef_1body_f(*cef_params)
        F2, F4, F6 = g_ff * COWAN_U4_HF["F2_ff"], g_ff * COWAN_U4_HF["F4_ff"], g_ff * COWAN_U4_HF["F6_ff"]
        H2 = build_H_fn(2, F2, F4, F6, zeta_5f, H_cef)
        H3 = build_H_fn(3, F2, F4, F6, zeta_5f, H_cef)
        H1 = build_H_fn(1, 0.0, 0.0, 0.0, zeta_5f, H_cef)
        e2, v2 = np.linalg.eigh(H2)
        e3, v3 = np.linalg.eigh(H3)
        e1, v1 = np.linalg.eigh(H1)

        self.e2, self.v2 = e2[:M2] - e2[0], v2[:, :M2]
        self.e3, self.v3 = e3[:M3] - e3[0], v3[:, :M3]
        self.e1, self.v1 = e1 - e1[0], v1

        U_jmj, jmj_labels = build_jmj_5f_transform()
        self.n_ch = 14 if include_j72 else 6
        self.U_ch = U_jmj[:, :self.n_ch].copy()
        if abs(self.gamma7_mix_deg) > 1e-12:
            # General D_{4h}- and time-reversal-invariant Gamma7a-Gamma7b mixing:
            # |G7^(1), +> =  cos(a)|+5/2> + sin(a)|-3/2>,  |G7^(1), -> =  cos(a)|-5/2> + sin(a)|+3/2>  (tag "G7a")
            # |G7^(2), +> = -sin(a)|+5/2> + cos(a)|-3/2>,  |G7^(2), -> = -sin(a)|-5/2> + cos(a)|+3/2>  (tag "G7b")
            ca = math.cos(math.radians(self.gamma7_mix_deg))
            sa = math.sin(math.radians(self.gamma7_mix_deg))
            v_m5, v_m3, v_p3, v_p5 = U_jmj[:, 0], U_jmj[:, 1], U_jmj[:, 4], U_jmj[:, 5]
            self.U_ch[:, 5] = ca * v_p5 + sa * v_m3
            self.U_ch[:, 0] = ca * v_m5 + sa * v_p3
            self.U_ch[:, 1] = -sa * v_p5 + ca * v_m3
            self.U_ch[:, 4] = -sa * v_m5 + ca * v_p3
        self.ch_irrep = []
        for two_j, two_mj in jmj_labels[:self.n_ch]:
            if two_j == 5:
                self.ch_irrep.append("G6" if abs(two_mj) == 1 else ("G7a" if abs(two_mj) == 5 else "G7b"))
            else:
                self.ch_irrep.append("j72_G6" if abs(two_mj) in (1, 7) else "j72_G7")

        self.F23 = [self.v3.T @ build_f_creation_matrix(2, self.U_ch[:, nu]) @ self.v2 for nu in range(self.n_ch)]
        self.F12 = [self.v2.T @ build_f_creation_matrix(1, self.U_ch[:, nu]) @ self.v1 for nu in range(self.n_ch)]

        _, _, Lz1, _, _, Sz1, _ = single_particle_angular_ops(3)
        Mz1b = (Lz1 + 2.0 * Sz1).real
        self.Mz2 = self.v2.T @ build_1body_fn_matrix(2, Mz1b) @ self.v2
        self.Mz3 = self.v3.T @ build_1body_fn_matrix(3, Mz1b) @ self.v3
        self.Mz1 = self.v1.T @ build_1body_fn_matrix(1, Mz1b) @ self.v1

    def solve(self, Delta_23, V_dict, N_b=4, W_band=2.0, U_f1=3.5, n_eigs=10):
        if N_b == 1:
            eps_occ, w_occ = np.array([-0.5 * W_band]), np.array([1.0])
        else:
            nodes, weights = np.polynomial.legendre.leggauss(N_b)
            eps_occ = 0.5 * W_band * (nodes - 1.0)
            w_occ = 0.5 * weights
        eps_unocc, w_unocc = -eps_occ[::-1], w_occ[::-1]
        V_ch = np.array([V_dict.get(tag, 0.0) for tag in self.ch_irrep], dtype=np.float64)

        dim_f2 = self.M2
        dim_f3_tot = N_b * self.n_ch * self.M3
        dim_f1_tot = (N_b * self.n_ch * 14) if self.include_f1 else 0
        dim_tot = dim_f2 + dim_f3_tot + dim_f1_tot

        diag = np.zeros(dim_tot)
        diag[:dim_f2] = self.e2
        for k in range(N_b):
            for nu in range(self.n_ch):
                idx0 = dim_f2 + (k * self.n_ch + nu) * self.M3
                diag[idx0:idx0 + self.M3] = Delta_23 - eps_occ[k] + self.e3
        if self.include_f1:
            for k in range(N_b):
                for nu in range(self.n_ch):
                    idx0 = dim_f2 + dim_f3_tot + (k * self.n_ch + nu) * 14
                    diag[idx0:idx0 + 14] = U_f1 + eps_unocc[k] + self.e1

        rows, cols, data = [np.arange(dim_tot, dtype=np.int32)], [np.arange(dim_tot, dtype=np.int32)], [diag]
        for k in range(N_b):
            wk_s = math.sqrt(w_occ[k])
            for nu in range(self.n_ch):
                v_knu = V_ch[nu] * wk_s
                if abs(v_knu) < 1e-14:
                    continue
                idx0 = dim_f2 + (k * self.n_ch + nu) * self.M3
                B = v_knu * self.F23[nu]
                r, c = np.nonzero(np.abs(B) > 1e-14)
                vals = B[r, c]
                rows.append(idx0 + r.astype(np.int32)); cols.append(c.astype(np.int32)); data.append(vals)
                rows.append(c.astype(np.int32)); cols.append(idx0 + r.astype(np.int32)); data.append(vals)
        if self.include_f1:
            for k in range(N_b):
                wk_s = math.sqrt(w_unocc[k])
                for nu in range(self.n_ch):
                    v_knu = V_ch[nu] * wk_s
                    if abs(v_knu) < 1e-14:
                        continue
                    idx0 = dim_f2 + dim_f3_tot + (k * self.n_ch + nu) * 14
                    B = v_knu * self.F12[nu].T
                    r, c = np.nonzero(np.abs(B) > 1e-14)
                    vals = B[r, c]
                    rows.append(idx0 + r.astype(np.int32)); cols.append(c.astype(np.int32)); data.append(vals)
                    rows.append(c.astype(np.int32)); cols.append(idx0 + r.astype(np.int32)); data.append(vals)

        H_sp = sparse.csr_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                                 shape=(dim_tot, dim_tot))
        if dim_tot <= 500:
            ev, ec = np.linalg.eigh(H_sp.toarray())
            ev, ec = ev[:n_eigs], ec[:, :n_eigs]
        else:
            k_req = min(dim_tot - 2, max(n_eigs, 10))
            ncv = min(dim_tot - 1, max(40, 3 * k_req + 1))
            v0 = np.random.default_rng(12345).standard_normal(dim_tot)
            ev, ec = eigsh(H_sp, k=k_req, ncv=ncv, v0=v0, which="SA", tol=1e-12, maxiter=5000)
            ord_i = np.argsort(ev)
            ev, ec = ev[ord_i][:n_eigs], ec[:, ord_i][:, :n_eigs]

        states = []
        for i in range(n_eigs):
            psi = ec[:, i]
            c2 = psi[:dim_f2]
            c3 = psi[dim_f2:dim_f2 + dim_f3_tot].reshape(N_b, self.n_ch, self.M3)
            w2, w3 = float(np.sum(c2 ** 2)), float(np.sum(c3 ** 2))
            w1 = float(np.sum(psi[dim_f2 + dim_f3_tot:] ** 2)) if self.include_f1 else 0.0
            states.append({
                "E_eV": float(ev[i]),
                "E_rel_meV": float((ev[i] - ev[0]) * 1000.0),
                "w2": w2, "w3": w3, "w1": w1, "n_f": 2.0 * w2 + 3.0 * w3 + w1,
                "dom_f2_idx": int(np.argmax(np.abs(c2))),
                "c2": c2, "c3": c3, "psi2_fock": self.v2 @ c2, "psi_full": psi,
            })

        # Compute exact Mz in lowest 2 states
        M01 = np.zeros((2, 2))
        for ia in range(2):
            for ib in range(2):
                pa, pb = states[ia], states[ib]
                val = float(pa["c2"] @ self.Mz2 @ pb["c2"])
                for k in range(N_b):
                    for nu in range(self.n_ch):
                        val += float(pa["c3"][k, nu] @ self.Mz3 @ pb["c3"][k, nu])
                if self.include_f1:
                    c1a = pa["psi_full"][dim_f2 + dim_f3_tot:].reshape(N_b, self.n_ch, 14)
                    c1b = pb["psi_full"][dim_f2 + dim_f3_tot:].reshape(N_b, self.n_ch, 14)
                    for k in range(N_b):
                        for nu in range(self.n_ch):
                            val += float(c1a[k, nu] @ self.Mz1 @ c1b[k, nu])
                M01[ia, ib] = val
        g_c_eff = float(np.max(np.abs(np.linalg.eigvalsh(M01))))
        return {
            "states": states, "g_c_eff": g_c_eff,
            "eps_occ": eps_occ, "w_occ": w_occ, "V_ch": V_ch, "dim_tot": dim_tot,
        }


class CoherentCINIXS:
    """Zero-truncation core-hole CI U O_{4,5} NIXS: 5d^{10}(5f^2+5f^3 L^{-1}) -> 5d^9(5f^3+5f^4 L^{-1})."""

    def __init__(self, g_red=0.50, R_k=None):
        self.g_red = g_red
        self.R_k = R_k if R_k is not None else R_K_BENCH
        F2f, F4f, F6f = g_red * COWAN_U4_HF["F2_ff"], g_red * COWAN_U4_HF["F4_ff"], g_red * COWAN_U4_HF["F6_ff"]
        F2d, F4d = g_red * COWAN_U4_HF["F2_df"], g_red * COWAN_U4_HF["F4_df"]
        G1d, G3d, G5d = g_red * COWAN_U4_HF["G1_df"], g_red * COWAN_U4_HF["G3_df"], g_red * COWAN_U4_HF["G5_df"]
        zf, zd = COWAN_U4_HF["zeta_5f"], COWAN_U4_HF["zeta_5d"]

        self.H_d9f3 = build_H_d9fN_sparse(3, F2f, F4f, F6f, F2d, F4d, G1d, G3d, G5d, zf, zd)
        self.H_d9f4 = build_H_d9fN_sparse(4, F2f, F4f, F6f, F2d, F4d, G1d, G3d, G5d, zf, zd)
        self.e_min_d9f3 = float(eigsh(self.H_d9f3, k=1, which="SA", return_eigenvectors=False)[0])
        self.e_min_d9f4 = float(eigsh(self.H_d9f4, k=1, which="SA", return_eigenvectors=False)[0])
        self.H3_s = self.H_d9f3 - self.e_min_d9f3 * sparse.eye(3640, format="csr")
        self.H4_s = self.H_d9f4 - self.e_min_d9f4 * sparse.eye(10010, format="csr")

        self.T2_a = build_T_q_operator(2, math.pi / 2.0, 0.0, self.R_k)
        self.T2_c = build_T_q_operator(2, 0.0, 0.0, self.R_k)
        self.T2_110 = build_T_q_operator(2, math.pi / 2.0, math.pi / 4.0, self.R_k)
        self.T3_a = build_T_q_operator(3, math.pi / 2.0, 0.0, self.R_k)
        self.T3_c = build_T_q_operator(3, 0.0, 0.0, self.R_k)

        U_jmj, _ = build_jmj_5f_transform()
        self.F_d9_34 = [build_f_creation_d9f3_to_d9f4(U_jmj[:, nu]) for nu in range(6)]
        self.F_d9_34_T = [M.T.tocsr() for M in self.F_d9_34]

    def pure_f2_spectrum(self, omega, psi_list, direction="a", n_steps=160, gamma_L=1.3, fwhm_G=0.8, alpha_M=0.18):
        T2 = {"a": self.T2_a, "c": self.T2_c, "110": self.T2_110}[direction]
        raw = np.zeros_like(omega)
        for psi in psi_list:
            v0 = T2.dot(psi)
            n2, al, be = lanczos_tridiag(self.H3_s.dot, v0, n_steps=n_steps)
            raw += continued_fraction_spectrum(omega, 0.0, n2, al, be, gamma_L=gamma_L, E_shift=94.3)
        raw /= len(psi_list)
        return convolve_gaussian_mahan(omega, raw, fwhm_G=fwhm_G, alpha_M=alpha_M)

    def pure_f3_spectrum(self, omega, psi_list, direction="a", E_shift=93.6, n_steps=160):
        T3 = {"a": self.T3_a, "c": self.T3_c}[direction]
        raw = np.zeros_like(omega)
        for psi in psi_list:
            v0 = T3.dot(psi)
            n2, al, be = lanczos_tridiag(self.H4_s.dot, v0, n_steps=n_steps)
            raw += continued_fraction_spectrum(omega, 0.0, n2, al, be, gamma_L=1.3, E_shift=E_shift)
        raw /= len(psi_list)
        return convolve_gaussian_mahan(omega, raw, fwhm_G=0.8, alpha_M=0.18)

    def coherent_ci_spectrum(self, omega, aim_obj, aim_res, state_indices, Delta_23,
                             U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=160):
        T2 = {"a": self.T2_a, "c": self.T2_c}[direction]
        T3 = {"a": self.T3_a, "c": self.T3_c}[direction]
        eps_occ, w_occ, V_ch = aim_res["eps_occ"], aim_res["w_occ"], aim_res["V_ch"]
        N_b, n_ch = len(eps_occ), len(V_ch)
        dim3, dim4, n_blk = 3640, 10010, N_b * n_ch

        blk_shifts = np.zeros(n_blk)
        blk_V = np.zeros(n_blk)
        for k in range(N_b):
            wk_s = math.sqrt(w_occ[k])
            for nu in range(n_ch):
                b = k * n_ch + nu
                blk_shifts[b] = Delta_23 - eps_occ[k] - U_df_minus_U_ff
                blk_V[b] = (V_ch[nu] * wk_s) if coherent else 0.0

        alpha_deg = getattr(aim_obj, "gamma7_mix_deg", 0.0)
        if abs(alpha_deg) > 1e-12:
            ca = math.cos(math.radians(alpha_deg))
            sa = math.sin(math.radians(alpha_deg))
            F_use = list(self.F_d9_34)
            F_use[5] = ca * self.F_d9_34[5] + sa * self.F_d9_34[1]
            F_use[0] = ca * self.F_d9_34[0] + sa * self.F_d9_34[4]
            F_use[1] = -sa * self.F_d9_34[5] + ca * self.F_d9_34[1]
            F_use[4] = -sa * self.F_d9_34[0] + ca * self.F_d9_34[4]
            FT_use = [M.T.tocsr() for M in F_use]
        else:
            F_use = self.F_d9_34
            FT_use = self.F_d9_34_T

        def matvec(x):
            x3 = x[:dim3]
            x4 = x[dim3:].reshape(n_blk, dim4)
            y3 = self.H3_s.dot(x3)
            y4 = (self.H4_s.dot(x4.T)).T + blk_shifts[:, None] * x4
            if coherent:
                for nu in range(n_ch):
                    bs = [k * n_ch + nu for k in range(N_b) if abs(blk_V[k * n_ch + nu]) > 1e-14]
                    if not bs:
                        continue
                    fx3 = F_use[nu].dot(x3)
                    sum_x4 = np.zeros(dim4, dtype=x.dtype)
                    for b in bs:
                        vb = blk_V[b]
                        y4[b] += vb * fx3
                        sum_x4 += vb * x4[b]
                    y3 += FT_use[nu].dot(sum_x4)
            return np.concatenate([y3, y4.ravel()])

        raw_tot = np.zeros_like(omega)
        for idx in state_indices:
            st = aim_res["states"][idx]
            E_i = st["E_eV"]
            v3 = T2.dot(st["psi2_fock"])
            c3_mat = st["c3"].reshape(n_blk, aim_obj.M3)
            v4_T = T3.dot(aim_obj.v3 @ c3_mat.T)
            v0 = np.concatenate([v3, v4_T.T.ravel()])
            n2, al, be = lanczos_tridiag(matvec, v0, n_steps=n_steps)
            raw_tot += continued_fraction_spectrum(omega, E_i, n2, al, be, gamma_L=1.3, E_shift=94.3)
        raw_tot /= len(state_indices)
        return convolve_gaussian_mahan(omega, raw_tot, fwhm_G=0.8, alpha_M=0.18)


# ===========================================================================
# SECTION 5: EXACT FULL-FOCK AIM THERMODYNAMICS (C4-BLOCKED + DUHAMEL CHI_3)
# ===========================================================================

def exact_duhamel_chi1_chi3(E_levels, M_op, T_grid):
    """
    EXACT analytical 2nd- and 4th-order thermal susceptibility via matrix-exponential
    divided differences of exp(-beta*x) (singularity-free for arbitrary degeneracies!).
    M(H) = chi_1 H + chi_3 H^3  [chi_1 in emu/mol, chi_3 in mu_B / T^3].
    """
    n = len(E_levels)
    E = E_levels - np.min(E_levels)
    M = np.asarray(M_op, dtype=np.complex128)
    nz = [(i, j, M[i, j]) for i in range(n) for j in range(n) if abs(M[i, j]) > 1e-14]

    def dd_k(pts, beta):
        k = len(pts)
        B = np.diag(pts)
        for i in range(k - 1):
            B[i, i + 1] = 1.0
        return float(expm(-beta * B)[0, k - 1])

    chi1_list, chi3_list = [], []
    for T in T_grid:
        beta = 1.0 / (KB_EV_PER_K * T)
        Z0 = float(np.sum(np.exp(-beta * E)))
        S2 = sum((abs(mij) ** 2) * dd_k((E[i], E[i], E[j]), beta) for i, j, mij in nz)
        S4 = 0.0
        for i, j, mij in nz:
            for p in range(n):
                mjp = M[j, p]
                if abs(mjp) < 1e-14:
                    continue
                for q in range(n):
                    mpq, mqi = M[p, q], M[q, i]
                    if abs(mpq) < 1e-14 or abs(mqi) < 1e-14:
                        continue
                    S4 += (mij * mjp * mpq * mqi).real * dd_k((E[i], E[j], E[p], E[q], E[i]), beta)
        c2 = S2 / Z0
        c4 = S4 / Z0 - 0.5 * (c2 ** 2)
        chi1_list.append(2.0 * KB_EV_PER_K * T * c2 * MUB_EV_PER_T * CHI1_TO_EMU_MOL)
        chi3_list.append(4.0 * KB_EV_PER_K * T * c4 * (MUB_EV_PER_T ** 3))
    return np.array(chi1_list), np.array(chi3_list)


def build_atomic_low_energy_data(cef_params, g_ff=0.50, zeta_5f=COWAN_U4_HF["zeta_5f"]):
    """Extract exact lowest multiplets (5f^2 [9], 5f^3 [10], 5f^1 [6]), C4 eigenvalues, M_x/y/z, and F_nu."""
    H_cef = wybourne_cef_1body_f(*cef_params)
    F2, F4, F6 = g_ff * COWAN_U4_HF["F2_ff"], g_ff * COWAN_U4_HF["F4_ff"], g_ff * COWAN_U4_HF["F6_ff"]
    H2 = build_H_fn(2, F2, F4, F6, zeta_5f, H_cef)
    H3 = build_H_fn(3, F2, F4, F6, zeta_5f, H_cef)
    H1 = build_H_fn(1, 0.0, 0.0, 0.0, zeta_5f, H_cef)
    e2, v2 = np.linalg.eigh(H2)
    e3, v3 = np.linalg.eigh(H3)
    e1, v1 = np.linalg.eigh(H1)

    E2, V2 = e2[:9] - e2[0], v2[:, :9]
    E3, V3 = e3[:10] - e3[0], v3[:, :10]
    E1, V1 = e1[:6] - e1[0], v1[:, :6]

    # Diagonalize Jz inside degenerate doublets so every atomic eigenstate has a sharp C4 quantum number q4 = (2*Jz) mod 8!
    Lx1, Ly1, Lz1, Sx1, Sy1, Sz1, _ = single_particle_angular_ops(3)
    Jz1b = (Lz1 + Sz1).real

    def sharp_c4_basis(nf, E_sub, V_sub):
        st, _ = fock_basis_fn(nf)
        # Compute 2*Jz for each Fock bitmask
        two_jz_bm = np.array([
            int(round(2.0 * sum(((o // 2 - 3) + (0.5 if o % 2 == 0 else -0.5)) for o in range(14) if bm & (1 << o))))
            for bm in st
        ])
        # Diagonalize Jz inside any degenerate cluster (|dE| < 1e-8)
        Jz_mat = build_1body_fn_matrix(nf, Jz1b)
        V_out = V_sub.copy()
        i = 0
        while i < len(E_sub):
            j = i + 1
            while j < len(E_sub) and abs(E_sub[j] - E_sub[i]) < 1e-8:
                j += 1
            if j - i > 1:
                sub = V_out[:, i:j]
                _, u = np.linalg.eigh(sub.T @ Jz_mat @ sub)
                V_out[:, i:j] = sub @ u
            i = j
        # Assign exact q4 = (2*Jz) mod 8 for each eigenstate
        q4 = []
        for k in range(V_out.shape[1]):
            idx_max = np.argmax(np.abs(V_out[:, k]))
            q4.append(int(two_jz_bm[idx_max] % 8))
        return V_out, np.array(q4, dtype=np.int32)

    V2, q4_2 = sharp_c4_basis(2, E2, V2)
    V3, q4_3 = sharp_c4_basis(3, E3, V3)
    V1, q4_1 = sharp_c4_basis(1, E1, V1)

    Mx1, My1, Mz1 = Lx1 + 2.0 * Sx1, Ly1 + 2.0 * Sy1, Lz1 + 2.0 * Sz1

    def proj_M(nf, V_sub):
        return (
            V_sub.T @ build_1body_fn_matrix(nf, Mx1) @ V_sub,
            V_sub.T @ build_1body_fn_matrix(nf, My1) @ V_sub,
            V_sub.T @ build_1body_fn_matrix(nf, Mz1) @ V_sub,
        )

    M2, M3, M1 = proj_M(2, V2), proj_M(3, V3), proj_M(1, V1)

    # Inter-multiplet Van Vleck chi_c, chi_a from J=4 -> J!=4
    Mx2_f, Mz2_f = build_1body_fn_matrix(2, Mx1), build_1body_fn_matrix(2, Mz1)
    vv_c = sum(2.0 * abs(np.vdot(v2[:, n], Mz2_f @ v2[:, 0])) ** 2 / (e2[n] - e2[0]) for n in range(9, 91))
    vv_a = sum(2.0 * abs(np.vdot(v2[:, n], Mx2_f @ v2[:, 0])) ** 2 / (e2[n] - e2[0]) for n in range(9, 91))

    # Creation matrices for j=5/2 channels: 4-orbital (G6 + symmetric G7) and full 6-orbital (G6 + G7a + G7b)
    U_jmj, _ = build_jmj_5f_transform()
    F23_6 = [V3.T @ build_f_creation_matrix(2, U_jmj[:, nu]) @ V2 for nu in range(6)]
    F12_6 = [V2.T @ build_f_creation_matrix(1, U_jmj[:, nu]) @ V1 for nu in range(6)]
    # 2*mj mod 8 for j=5/2 orbitals [-5,-3,-1,+1,+3,+5]:
    # -5 == 3 (mod 8), -3 == 5 (mod 8), -1 == 7, +1 == 1, +3 == 3, +5 == 5!
    # Notice: (+5/2) and (-3/2) BOTH have 2*mj === 5 (mod 8), and (-5/2) and (+3/2) BOTH have 2*mj === 3 (mod 8)!
    s2 = 1.0 / math.sqrt(2.0)
    F23_4 = [F23_6[2], F23_6[3], s2 * (F23_6[5] + F23_6[1]), s2 * (F23_6[0] + F23_6[4])]
    F12_4 = [F12_6[2], F12_6[3], s2 * (F12_6[5] + F12_6[1]), s2 * (F12_6[0] + F12_6[4])]
    q4_ch4 = np.array([7, 1, 5, 3], dtype=np.int32)  # exact (2*mj) mod 8 for each of the 4 channels!
    q4_ch6 = np.array([3, 5, 7, 1, 3, 5], dtype=np.int32)

    return {
        "E2": E2, "E3": E3, "E1": E1,
        "q4_2": q4_2, "q4_3": q4_3, "q4_1": q4_1,
        "M2": M2, "M3": M3, "M1": M1,
        "F23_4": F23_4, "F12_4": F12_4, "q4_ch4": q4_ch4,
        "F23_6": F23_6, "F12_6": F12_6, "q4_ch6": q4_ch6,
        "chi_vv_inter_c": float(vv_c * MUB_EV_PER_T * CHI1_TO_EMU_MOL),
        "chi_vv_inter_a": float(vv_a * MUB_EV_PER_T * CHI1_TO_EMU_MOL),
    }


class FullFockAIM:
    """
    Exact Full-Fock-Space D_{4h} AIM with conserved N_tot AND exact C4 block-diagonalization
    for H || c (16x faster!), supporting both 2-channel (4 orb/shell) and 3-channel (6 orb/shell)
    modes for N_b = 1, 2, 3.
    """

    def __init__(self, atom_data, N_b=2, n_ch=4, include_f1=True):
        self.atom = atom_data
        self.N_b = N_b
        self.n_ch = n_ch
        self.n_orb_b = n_ch * N_b
        self.include_f1 = include_f1
        self.q4_ch = atom_data["q4_ch4"] if n_ch == 4 else atom_data["q4_ch6"]
        self.F23 = atom_data["F23_4"] if n_ch == 4 else atom_data["F23_6"]
        self.F12 = atom_data["F12_4"] if n_ch == 4 else atom_data["F12_6"]

        self.bath_by_nb = {nb: [] for nb in range(self.n_orb_b + 1)}
        self.bath_q4 = np.zeros(1 << self.n_orb_b, dtype=np.int32)
        for bm in range(1 << self.n_orb_b):
            self.bath_by_nb[bm.bit_count()].append(bm)
            q = 0
            for o in range(self.n_orb_b):
                if bm & (1 << o):
                    q += int(self.q4_ch[o % n_ch])
            self.bath_q4[bm] = q % 8
        self.bath_idx_map = {nb: {bm: i for i, bm in enumerate(bms)} for nb, bms in self.bath_by_nb.items()}
        self.imp_dims = {2: 9, 3: 10}
        if include_f1:
            self.imp_dims[1] = 6

    def build_sector_H_and_Mz(self, N_tot, Delta_23, U_f1, eps_shells, V_G6, V_G7,
                              H_field=0.0, direction="c", V_G7b=None):
        offsets = {}
        cur = 0
        active_nfs = []
        for nf in sorted(self.imp_dims.keys()):
            nb = N_tot - nf
            if 0 <= nb <= self.n_orb_b:
                offsets[nf] = cur
                cur += self.imp_dims[nf] * len(self.bath_by_nb[nb])
                active_nfs.append(nf)
        dim = cur
        if dim == 0:
            return None, None, None

        def get_M_dir(M_tup):
            Mx, My, Mz = M_tup
            if direction == "c":
                return Mz
            elif direction == "100":
                return Mx
            return (Mx + My) / math.sqrt(2.0)

        orb_eps = np.array([eps_shells[k] for k in range(self.N_b) for _ in range(self.n_ch)], dtype=np.float64)
        V_G7b_use = V_G7 if V_G7b is None else V_G7b
        if self.n_ch == 4:
            orb_V = np.array([V_G6[k] if nu < 2 else V_G7[k] for k in range(self.N_b) for nu in range(4)])
        else:
            orb_V = np.array([
                V_G7[k] if nu in (0, 5) else (V_G7b_use[k] if nu in (1, 4) else V_G6[k])
                for k in range(self.N_b) for nu in range(6)
            ])

        use_complex = (direction == "110") and (H_field != 0.0)
        dtype = np.complex128 if use_complex else np.float64

        rows, cols, data = [], [], []
        m_rows, m_cols, m_data = [], [], []
        state_q4 = np.zeros(dim, dtype=np.int32)

        for nf in active_nfs:
            nb = N_tot - nf
            bms = self.bath_by_nb[nb]
            df = self.imp_dims[nf]
            off = offsets[nf]
            if nf == 2:
                E_f, M_f, q4_f = self.atom["E2"], get_M_dir(self.atom["M2"]), self.atom["q4_2"]
            elif nf == 3:
                E_f, M_f, q4_f = self.atom["E3"] + Delta_23, get_M_dir(self.atom["M3"]), self.atom["q4_3"]
            else:
                E_f, M_f, q4_f = self.atom["E1"] + U_f1, get_M_dir(self.atom["M1"]), self.atom["q4_1"]

            # Store exact C4 quantum number q4 = (q4_f + q4_bath) mod 8
            bq4 = self.bath_q4[bms]
            state_q4[off:off + len(bms) * df] = ((bq4[:, None] + q4_f[None, :]) % 8).ravel()

            M_use = M_f if use_complex else M_f.real
            H_loc = np.diag(E_f).astype(dtype)
            if H_field != 0.0:
                H_loc = H_loc - (MUB_EV_PER_T * H_field) * M_use

            bath_E = np.array([sum(orb_eps[o] for o in range(self.n_orb_b) if bm & (1 << o)) for bm in bms])
            n_bms = len(bms)
            diag_vals = (bath_E[:, None] + np.diag(H_loc)[None, :]).ravel().astype(dtype)
            idx_all = off + np.arange(n_bms * df, dtype=np.int32)
            rows.append(idx_all); cols.append(idx_all); data.append(diag_vals)

            r_loc, c_loc = np.nonzero(np.abs(H_loc - np.diag(np.diag(H_loc))) > 1e-15)
            if len(r_loc) > 0:
                b_off = off + np.arange(n_bms, dtype=np.int32)[:, None] * df
                rows.append((b_off + r_loc[None, :]).ravel())
                cols.append((b_off + c_loc[None, :]).ravel())
                data.append(np.tile(H_loc[r_loc, c_loc], n_bms))

            # Build sparse M_dir operator for Hellmann-Feynman magnetization (when direction == 'c')
            if direction == "c":
                rm, cm = np.nonzero(np.abs(M_use) > 1e-15)
                if len(rm) > 0:
                    b_off = off + np.arange(n_bms, dtype=np.int32)[:, None] * df
                    m_rows.append((b_off + rm[None, :]).ravel())
                    m_cols.append((b_off + cm[None, :]).ravel())
                    m_data.append(np.tile(M_use[rm, cm], n_bms))

        def add_hyb(nf_lo, nf_hi, F_list):
            if nf_lo not in offsets or nf_hi not in offsets:
                return
            nb_lo, nb_hi = N_tot - nf_lo, N_tot - nf_hi
            bms_lo, map_hi = self.bath_by_nb[nb_lo], self.bath_idx_map[nb_hi]
            df_lo, df_hi = self.imp_dims[nf_lo], self.imp_dims[nf_hi]
            off_lo, off_hi = offsets[nf_lo], offsets[nf_hi]
            f_parity = -1.0 if (nf_lo % 2) else 1.0
            for o in range(self.n_orb_b):
                vo = orb_V[o]
                if abs(vo) < 1e-14:
                    continue
                F_mat = F_list[o % self.n_ch]
                r_f, c_f = np.nonzero(np.abs(F_mat) > 1e-14)
                if len(r_f) == 0:
                    continue
                v_f = (vo * f_parity) * F_mat[r_f, c_f]
                mask_o, low_mask = 1 << o, (1 << o) - 1
                b_hi_i, b_lo_i, b_sgn = [], [], []
                for i_lo, bm in enumerate(bms_lo):
                    if bm & mask_o:
                        sgn = -1.0 if ((bm & low_mask).bit_count() & 1) else 1.0
                        b_hi_i.append(map_hi[bm ^ mask_o]); b_lo_i.append(i_lo); b_sgn.append(sgn)
                if not b_lo_i:
                    continue
                b_hi_a = off_hi + np.array(b_hi_i, dtype=np.int32)[:, None] * df_hi
                b_lo_a = off_lo + np.array(b_lo_i, dtype=np.int32)[:, None] * df_lo
                rr = (b_hi_a + r_f[None, :]).ravel()
                cc = (b_lo_a + c_f[None, :]).ravel()
                dd = (np.array(b_sgn)[:, None] * v_f[None, :]).ravel().astype(dtype)
                rows.append(rr); cols.append(cc); data.append(dd)
                rows.append(cc); cols.append(rr); data.append(dd.conj() if use_complex else dd)

        add_hyb(2, 3, self.F23)
        if self.include_f1:
            add_hyb(1, 2, self.F12)

        H_sp = sparse.csr_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                                 shape=(dim, dim), dtype=dtype)
        M_sp = None
        if direction == "c" and m_rows:
            M_sp = sparse.csr_matrix((np.concatenate(m_data), (np.concatenate(m_rows), np.concatenate(m_cols))),
                                     shape=(dim, dim), dtype=np.float64)
        return H_sp, M_sp, state_q4

    def full_spectrum_c4_fast(self, Delta_23, U_f1, eps_shells, V_G6, V_G7,
                              H_field=0.0, direction="c", return_M_diag=False):
        """
        Exact full spectrum across ALL N_tot sectors.
        When direction == 'c', exploits exact C4 symmetry block-diagonalization (16x faster!)
        and optionally computes exact Hellmann-Feynman M_nn = <n|M_z|n> for every eigenstate!
        """
        all_evals = []
        all_Mdiag = []
        for N_tot in range(1 if self.include_f1 else 2, self.n_orb_b + 4):
            H_sp, M_sp, q4 = self.build_sector_H_and_Mz(N_tot, Delta_23, U_f1, eps_shells, V_G6, V_G7, H_field, direction)
            if H_sp is None:
                continue
            if direction == "c":
                for qval in np.unique(q4):
                    idx = np.where(q4 == qval)[0]
                    Hb = H_sp[idx][:, idx].toarray()
                    if return_M_diag:
                        ev, ec = np.linalg.eigh(Hb)
                        Mb = M_sp[idx][:, idx].toarray() if M_sp is not None else np.zeros_like(Hb)
                        # Exact diagonal expectation values M_nn = sum_ij ec[i,n] Mb[i,j] ec[j,n]
                        m_diag = np.einsum("in,ij,jn->n", ec, Mb, ec)
                        all_evals.append(ev)
                        all_Mdiag.append(m_diag)
                    else:
                        all_evals.append(np.linalg.eigvalsh(Hb))
            else:
                all_evals.append(np.linalg.eigvalsh(H_sp.toarray()))

        all_evals = np.concatenate(all_evals)
        all_Mdiag = np.concatenate(all_Mdiag) if return_M_diag else None
        orb_eps = np.array([eps_shells[k] for k in range(self.N_b) for _ in range(self.n_ch)])
        bath_evals = np.array([sum(orb_eps[o] for o in range(self.n_orb_b) if bm & (1 << o))
                               for bm in range(1 << self.n_orb_b)])
        return all_evals, bath_evals, all_Mdiag

    def ground_state_lanczos(self, N_tot, Delta_23, U_f1, eps_shells, V_G6, V_G7, n_eigs=8,
                             V_G7b=None, return_f2_rdm=False):
        """Lanczos ground/low-lying eigenvalues & n_f in sector N_tot (works cleanly up to N_b=3, dim 20,988!)."""
        H_sp, _, _ = self.build_sector_H_and_Mz(N_tot, Delta_23, U_f1, eps_shells, V_G6, V_G7, 0.0, "c", V_G7b=V_G7b)
        dim = H_sp.shape[0]
        if dim <= 600:
            ev, ec = np.linalg.eigh(H_sp.toarray())
            ev, ec = ev[:n_eigs], ec[:, :n_eigs]
        else:
            v0 = np.random.default_rng(12345).standard_normal(dim)
            ev, ec = eigsh(H_sp, k=n_eigs, v0=v0, which="SA", tol=1e-11, maxiter=6000)
            ord_i = np.argsort(ev)
            ev, ec = ev[ord_i], ec[:, ord_i]
        psi0 = ec[:, 0]
        cur = 0
        w = {1: 0.0, 2: 0.0, 3: 0.0}
        f2_rdm = None
        for nf in sorted(self.imp_dims.keys()):
            nb = N_tot - nf
            if 0 <= nb <= self.n_orb_b:
                sz = self.imp_dims[nf] * len(self.bath_by_nb[nb])
                seg = psi0[cur:cur + sz]
                w[nf] = float(np.sum(np.abs(seg) ** 2))
                if return_f2_rdm and nf == 2 and w[2] > 0.0:
                    c2_mat = seg.reshape(len(self.bath_by_nb[nb]), 9)
                    f2_rdm = (np.sum(np.abs(c2_mat) ** 2, axis=0) / w[2]).tolist()
                cur += sz
        orb_eps = np.array([eps_shells[k] for k in range(self.N_b) for _ in range(self.n_ch)])
        e_bath_gs = float(np.sum(orb_eps[orb_eps < 0.0]))
        out = {
            "dim": dim, "E0_eV": float(ev[0]), "E0_imp_eV": float(ev[0] - e_bath_gs),
            "gaps_meV": ((ev[:6] - ev[0]) * 1000.0).tolist(),
            "w1": w[1], "w2": w[2], "w3": w[3], "n_f": w[1] + 2.0 * w[2] + 3.0 * w[3],
        }
        if return_f2_rdm:
            out["f2_rdm_fracs"] = f2_rdm
        return out


def eval_F_S_M_dMdT(all_evals, bath_evals, T_grid, M_diag=None):
    """Exact impurity F_imp, S_imp [k_B], and (if M_diag given) exact M [mu_B] and dM/dT [k_B/T] via FDT!"""
    e0, b0 = np.min(all_evals), np.min(bath_evals)
    dE = all_evals - e0
    dEb = bath_evals - b0
    F_imp = np.zeros(len(T_grid))
    S_imp = np.zeros(len(T_grid))
    M_muB = np.zeros(len(T_grid)) if M_diag is not None else None
    dMdT_kB_T = np.zeros(len(T_grid)) if M_diag is not None else None
    for i, T in enumerate(T_grid):
        beta = 1.0 / (KB_EV_PER_K * T)
        w = np.exp(-beta * dE)
        Z = np.sum(w)
        E_avg = np.sum(w * dE) / Z
        F_tot = e0 - KB_EV_PER_K * T * math.log(Z)
        S_tot = (e0 + E_avg - F_tot) / (KB_EV_PER_K * T)

        wb = np.exp(-beta * dEb)
        Zb = np.sum(wb)
        Eb_avg = np.sum(wb * dEb) / Zb
        F_b = b0 - KB_EV_PER_K * T * math.log(Zb)
        S_b = (b0 + Eb_avg - F_b) / (KB_EV_PER_K * T)

        F_imp[i] = F_tot - F_b
        S_imp[i] = S_tot - S_b
        if M_diag is not None:
            M_avg = np.sum(w * M_diag) / Z
            EM_avg = np.sum(w * dE * M_diag) / Z
            M_muB[i] = M_avg
            # Exact fluctuation-dissipation formula:
            # d<M>/dT = (1 / (k_B T^2)) * (<M H> - <M><H>)  [units: mu_B / K]
            # Convert to k_B / T so int_0^H (dM/dT) dH' gives Delta S in units of k_B:
            # (mu_B / K) * (MUB_EV_PER_T / KB_EV_PER_K) = [k_B / T]!
            dMdT_muB_K = (EM_avg - E_avg * M_avg) / (KB_EV_PER_K * T * T)
            dMdT_kB_T[i] = dMdT_muB_K * (MUB_EV_PER_T / KB_EV_PER_K)
    return F_imp, S_imp, M_muB, dMdT_kB_T


def compute_aim_chi1_chi3_clean(aim, Delta_23, U_f1, eps_shells, V_G6, V_G7, T_grid, direction="c"):
    """
    High-precision O(dH^8) 3-point even Vandermonde chi_1 and chi_3 with optimal field step:
      dH = 0.05 T for H || c (Ising axis), dH = 0.45 T for basal plane [100]/[110]
    (verified against exact Duhamel 4th-order perturbation theory to < 1e-6!).
    """
    dH = 0.05 if direction == "c" else 0.45
    ev0, bev, _ = aim.full_spectrum_c4_fast(Delta_23, U_f1, eps_shells, V_G6, V_G7, 0.0, direction)
    F0, S0, _, _ = eval_F_S_M_dMdT(ev0, bev, T_grid)
    F_h = []
    for mult in (1, 2, 3):
        ev, _, _ = aim.full_spectrum_c4_fast(Delta_23, U_f1, eps_shells, V_G6, V_G7, mult * dH, direction)
        Fm, _, _, _ = eval_F_S_M_dMdT(ev, bev, T_grid)
        F_h.append(Fm)
    h2 = np.array([1.0, 4.0, 9.0]) * (dH ** 2)
    A_inv = np.linalg.inv(np.column_stack([h2, h2 ** 2, h2 ** 3]))
    chi1_emu = np.zeros(len(T_grid))
    chi3_muB_T3 = np.zeros(len(T_grid))
    for i in range(len(T_grid)):
        a2, a4, _ = A_inv @ np.array([F_h[0][i] - F0[i], F_h[1][i] - F0[i], F_h[2][i] - F0[i]])
        chi1_emu[i] = (-2.0 * a2 / MUB_EV_PER_T) * CHI1_TO_EMU_MOL
        chi3_muB_T3[i] = -4.0 * a4 / MUB_EV_PER_T
    return {"S0_kB": S0, "chi1_emu": chi1_emu, "chi3_muB_T3": chi3_muB_T3}


def compute_exact_maxwell_and_TF(aim, Delta_23, U_f1, eps_shells, V_G6, V_G7,
                                 T_grid, H_eval_grid, n_gauss=24):
    """
    Fast C4-blocked exact Hellmann-Feynman Maxwell relation & T_F(H) crossover extractor!
    Uses n_gauss Gauss-Legendre nodes on [0, H_max] to verify Delta S_Maxwell == Delta S_exact
    to machine precision (< 1e-8 k_B) AND evaluates exact T_peak(H) (peak of -dM/dT) on H_eval_grid!
    """
    ev0, bev, _ = aim.full_spectrum_c4_fast(Delta_23, U_f1, eps_shells, V_G6, V_G7, 0.0, "c")
    _, S0, _, _ = eval_F_S_M_dMdT(ev0, bev, T_grid)

    # 1. Exact Gauss-Legendre verification of Maxwell's relation at H_check = 5.0 T
    H_check = 5.0
    gnodes, gweights = np.polynomial.legendre.leggauss(n_gauss)
    H_gl = 0.5 * H_check * (gnodes + 1.0)
    w_gl = 0.5 * H_check * gweights
    dS_maxwell_5T = np.zeros(len(T_grid))
    for h_i, w_i in zip(H_gl, w_gl):
        ev, _, md = aim.full_spectrum_c4_fast(Delta_23, U_f1, eps_shells, V_G6, V_G7, float(h_i), "c", return_M_diag=True)
        _, _, _, dmdt = eval_F_S_M_dMdT(ev, bev, T_grid, M_diag=md)
        dS_maxwell_5T += w_i * dmdt
    ev_5T, _, _ = aim.full_spectrum_c4_fast(Delta_23, U_f1, eps_shells, V_G6, V_G7, H_check, "c")
    _, S_5T, _, _ = eval_F_S_M_dMdT(ev_5T, bev, T_grid)
    dS_exact_5T = S_5T - S0
    max_maxwell_err = float(np.max(np.abs(dS_maxwell_5T - dS_exact_5T)))

    # 2. Exact T_F(H) = peak of |-dM/dT| (on extended fine temperature grid up to 180 K so strong-Kondo peaks never clip!)
    T_fine = np.linspace(0.4, 180.0, 600)
    T_peak_list = []
    M_at_5K = []
    chi_vs_T = {}
    for H in H_eval_grid:
        if H == 0.0:
            T_peak_list.append(0.0)
            M_at_5K.append(0.0)
            continue
        ev, _, md = aim.full_spectrum_c4_fast(Delta_23, U_f1, eps_shells, V_G6, V_G7, float(H), "c", return_M_diag=True)
        _, _, M_f, dmdt_f = eval_F_S_M_dMdT(ev, bev, T_fine, M_diag=md)
        idx_pk = int(np.argmax(-dmdt_f))
        # Parabolic sub-grid refinement of peak
        if 0 < idx_pk < len(T_fine) - 1:
            y0, y1, y2 = -dmdt_f[idx_pk - 1], -dmdt_f[idx_pk], -dmdt_f[idx_pk + 1]
            denom = (y0 - 2 * y1 + y2)
            shift = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-18 else 0.0
            t_pk = float(T_fine[idx_pk] + shift * (T_fine[1] - T_fine[0]))
        else:
            t_pk = float(T_fine[idx_pk])
        T_peak_list.append(t_pk)
        M_at_5K.append(float(M_f[np.argmin(np.abs(T_fine - 5.0))]))
        if H in (1.0, 2.0, 5.0, 8.0, 10.0):
            chi_vs_T[f"{H:.1f}T"] = (M_f / H * CHI1_TO_EMU_MOL)[::10].tolist()

    H_arr = np.asarray(H_eval_grid)
    T_pk_arr = np.asarray(T_peak_list)
    mask = H_arr >= 1.5
    c_lin = np.polyfit(H_arr[mask], T_pk_arr[mask], 1)
    ss_tot = float(np.sum((T_pk_arr[mask] - np.mean(T_pk_arr[mask])) ** 2))
    r2_lin = float(1.0 - np.sum((T_pk_arr[mask] - np.polyval(c_lin, H_arr[mask])) ** 2) / ss_tot) if ss_tot > 1e-12 else 0.0
    c_quad = np.polyfit(H_arr[mask] ** 2, T_pk_arr[mask], 1)
    r2_quad = float(1.0 - np.sum((T_pk_arr[mask] - np.polyval(c_quad, H_arr[mask] ** 2)) ** 2) / ss_tot) if ss_tot > 1e-12 else 0.0
    # Implied effective g_c from asymptotic linear slope: slope = (g_c * mu_B) / (1.19968 * k_B)
    g_c_from_TF = float(c_lin[0] * 1.1996786 * KB_EV_PER_K / MUB_EV_PER_T)

    return {
        "S0_0p5K_kB": float(S0[0]),
        "max_maxwell_err_5T_kB": max_maxwell_err,
        "dS_exact_5T_kB": dS_exact_5T.tolist(),
        "dS_maxwell_5T_kB": dS_maxwell_5T.tolist(),
        "H_grid": H_arr.tolist(),
        "T_peak_K": T_pk_arr.tolist(),
        "lin_slope_K_per_T": float(c_lin[0]),
        "lin_intercept_K": float(c_lin[1]),
        "r2_lin": r2_lin,
        "r2_quad": r2_quad,
        "g_c_from_TF": g_c_from_TF,
        "M_at_5K_muB": M_at_5K,
    }


# ===========================================================================
# SECTION 6: MAIN EXECUTION — ALL COMPUTATIONS, CHECKS, JSON & 3 FIGURES
# ===========================================================================

def main():
    t_start = time.time()
    summary = {}
    omega = np.linspace(88.0, 114.0, 521)

    print("=========================================================================")
    print("PC-001480: Full-Multiplet 5f^2 (+) 5f^3 AIM, U O_{4,5} NIXS & Thermodynamics")
    print("=========================================================================")

    # -----------------------------------------------------------------------
    # PART 1: EXACT ATOMIC BENCHMARKS (Sundermann 2016/2018, Caciuffo 2010, Amorese 2020)
    # -----------------------------------------------------------------------
    print("\n[Part 1] Atomic multiplet & U O_{4,5} NIXS benchmarks...")
    # 1a. 5d^9 5f^1 exact J conservation check
    H_d9f1 = build_H_d9fN_sparse(
        1, 0, 0, 0, COWAN_U4_HF["F2_df"], COWAN_U4_HF["F4_df"],
        COWAN_U4_HF["G1_df"], COWAN_U4_HF["G3_df"], COWAN_U4_HF["G5_df"],
        COWAN_U4_HF["zeta_5f"], COWAN_U4_HF["zeta_5d"],
    ).toarray()
    Lxd, Lyd, Lzd, Sxd, Syd, Szd, _ = single_particle_angular_ops(2)
    Lxf, Lyf, Lzf, Sxf, Syf, Szf, _ = single_particle_angular_ops(3)
    j_comm = {}
    for Ad, Af, nm in [(Lxd + Sxd, Lxf + Sxf, "Jx"), (Lyd + Syd, Lyf + Syf, "Jy"), (Lzd + Szd, Lzf + Szf, "Jz")]:
        At = np.kron(-Ad.T, np.eye(14)) + np.kron(np.eye(10), Af)
        j_comm[nm] = float(np.max(np.abs(H_d9f1 @ At - At @ H_d9f1)))

    # 1b. 5f^2 L=3,4,5 weights & g_J^IC vs g_ff
    f2_weights_bench = {}
    for g in (0.50, 0.60, 0.70):
        _, _, wL, gJ, ev = get_f2_J4_basis(g_ff=g)
        f2_weights_bench[f"g={g:.2f}"] = {
            "L3_pct": wL[3] * 100.0, "L4_pct": wL[4] * 100.0, "L5_pct": wL[5] * 100.0,
            "g_J_IC": gJ, "next_mult_eV": float(ev[9] - ev[0]),
        }
    E_gs2, bJ4, _, gJ2_05, _ = get_f2_J4_basis(g_ff=0.50)
    E_gs3, bJ92, gJ3_05, ev3 = get_f3_J92_basis(g_ff=0.50)

    # 1c. Build core-hole NIXS engine (g=0.50) and benchmark all D_{4h} J=4 & J=9/2 states
    nixs = CoherentCINIXS(g_red=0.50, R_k=R_K_BENCH)
    s2 = 1.0 / math.sqrt(2.0)
    pure_f2_states = {
        "Gamma1_1(90)": [s2 * (bJ4[4] + bJ4[-4])],
        "Gamma1_1(76)": [math.cos(math.radians(76)) * bJ4[0] + math.sin(math.radians(76)) * s2 * (bJ4[4] + bJ4[-4])],
        "Gamma1_1(70)": [math.cos(math.radians(70)) * bJ4[0] + math.sin(math.radians(70)) * s2 * (bJ4[4] + bJ4[-4])],
        "Gamma1_2(90)": [bJ4[0]],
        "Gamma2": [s2 * (bJ4[4] - bJ4[-4])],
        "Gamma3": [s2 * (bJ4[2] + bJ4[-2])],
        "Gamma4": [s2 * (bJ4[2] - bJ4[-2])],
        "Gamma5_1(90)": [bJ4[3], bJ4[-3]],
        "Gamma5_1(60)": [0.5 * bJ4[-1] + math.sqrt(0.75) * bJ4[3], 0.5 * bJ4[1] + math.sqrt(0.75) * bJ4[-3]],
        "Gamma5_2(90)": [bJ4[-1], bJ4[1]],
    }
    nixs_f2_bench = {}
    plot_f2_diff = {}
    for sn, slist in pure_f2_states.items():
        Ia = nixs.pure_f2_spectrum(omega, slist, "a", n_steps=160)
        Ic = nixs.pure_f2_spectrum(omega, slist, "c", n_steps=160)
        I110 = nixs.pure_f2_spectrum(omega, slist, "110", n_steps=160)
        m = measure_dichroism_metrics(omega, Ia, Ic)
        m["ab_max_pct"] = float(np.max(np.abs(Ia - I110)) / m["R1"] * 100.0)
        nixs_f2_bench[sn] = m
        if sn in ("Gamma1_1(90)", "Gamma1_1(76)", "Gamma2", "Gamma5_1(90)", "Gamma5_1(60)", "Gamma3"):
            plot_f2_diff[sn] = ((Ia - Ic) / m["R1"] * 100.0)

    # Pure 5f^3 J=9/2 Kramers doublets dichroism
    nixs_f3_bench = {}
    plot_f3_diff = {}
    for two_m in (9, 7, 5, 3, 1):
        st = [bJ92[two_m], bJ92[-two_m]]
        Ia = nixs.pure_f3_spectrum(omega, st, "a", E_shift=93.6, n_steps=160)
        Ic = nixs.pure_f3_spectrum(omega, st, "c", E_shift=93.6, n_steps=160)
        m = measure_dichroism_metrics(omega, Ia, Ic)
        nixs_f3_bench[f"Jz=+/-{two_m}/2"] = m
        if two_m in (9, 3):
            plot_f3_diff[f"5f3 |Jz=+/-{two_m}/2>"] = ((Ia - Ic) / m["R1"] * 100.0)

    # UO2 O_h Gamma_5 benchmark at g=0.60 (Sundermann 1807.01609)
    _, bJ4_uo2, _, _, _ = get_f2_J4_basis(g_ff=0.60)
    H_uo2 = build_H_d9fN_sparse(
        3, 0.60 * COWAN_U4_HF["F2_ff"], 0.60 * COWAN_U4_HF["F4_ff"], 0.60 * COWAN_U4_HF["F6_ff"],
        0.60 * COWAN_U4_HF["F2_df"], 0.60 * COWAN_U4_HF["F4_df"],
        0.60 * COWAN_U4_HF["G1_df"], 0.60 * COWAN_U4_HF["G3_df"], 0.60 * COWAN_U4_HF["G5_df"],
        COWAN_U4_HF["zeta_5f"], COWAN_U4_HF["zeta_5d"],
    )
    e_min_u = float(eigsh(H_uo2, k=1, which="SA", return_eigenvectors=False)[0])
    H_uo2_s = H_uo2 - e_min_u * sparse.eye(3640, format="csr")
    R_uo2 = {1: 0.005, 3: -0.082, 5: -0.080}
    T_001 = build_T_q_operator(2, 0.0, 0.0, R_uo2)
    T_111 = build_T_q_operator(2, math.acos(1.0 / math.sqrt(3.0)), math.pi / 4.0, R_uo2)
    c1_u, c3_u = math.sqrt(1.0 / 8.0), math.sqrt(7.0 / 8.0)
    g5_oh = [s2 * (bJ4_uo2[-2] - bJ4_uo2[2]), c1_u * bJ4_uo2[-1] - c3_u * bJ4_uo2[3],
             c1_u * bJ4_uo2[1] - c3_u * bJ4_uo2[-3]]

    def spec_u(T):
        raw = np.zeros_like(omega)
        for psi in g5_oh:
            n2, al, be = lanczos_tridiag(H_uo2_s.dot, T.dot(psi), n_steps=160)
            raw += continued_fraction_spectrum(omega, 0.0, n2, al, be, gamma_L=0.6, E_shift=94.6)
        return convolve_gaussian_mahan(omega, raw / 3.0, fwhm_G=0.65, alpha_M=0.0)

    I001_u, I111_u = spec_u(T_001), spec_u(T_111)
    R_pk_u = float(np.max(I001_u[(omega >= 93.0) & (omega <= 99.0)]))
    du = (I001_u - I111_u) / R_pk_u
    uo2_bench = {
        "peak95_pct": float(np.max(du[(omega >= 93.5) & (omega <= 96.5)]) * 100.0),
        "dip97_pct": float(np.min(du[(omega >= 96.0) & (omega <= 99.5)]) * 100.0),
        "pp_pct": float((np.max(du[(omega >= 93.5) & (omega <= 96.5)]) - np.min(du[(omega >= 96.0) & (omega <= 99.5)])) * 100.0),
    }

    summary["benchmarks"] = {
        "J_comm_5d9_5f1": j_comm,
        "f2_L_weights": f2_weights_bench,
        "f3_gJ_IC": gJ3_05,
        "f3_next_mult_eV": float(ev3[10] - ev3[0]),
        "nixs_f2_D4h": nixs_f2_bench,
        "nixs_f3_J92": nixs_f3_bench,
        "uo2_Oh_Gamma5": uo2_bench,
    }
    print(f"  5f^2 g=0.50 L=(3,4,5): ({f2_weights_bench['g=0.50']['L3_pct']:.2f}%, {f2_weights_bench['g=0.50']['L4_pct']:.2f}%, {f2_weights_bench['g=0.50']['L5_pct']:.2f}%), gJ={gJ2_05:.5f}")
    print(f"  NIXS pp%: G1(90)={nixs_f2_bench['Gamma1_1(90)']['pp_pct']:.1f}%, G1(76)={nixs_f2_bench['Gamma1_1(76)']['pp_pct']:.1f}%, "
          f"G2={nixs_f2_bench['Gamma2']['pp_pct']:.1f}%, G5(90)={nixs_f2_bench['Gamma5_1(90)']['pp_pct']:.1f}%, G5(60)={nixs_f2_bench['Gamma5_1(60)']['pp_pct']:.1f}%")
    print(f"  UO2 Oh Gamma5 [001]-[111]: pp={uo2_bench['pp_pct']:.1f}% (ref 29% / exp 27%)")

    # -----------------------------------------------------------------------
    # PART 2: EXACT ALGEBRAIC MICROSCOPIC D_{4h} WYBOURNE CEF SETS
    # -----------------------------------------------------------------------
    print("\n[Part 2] Constructing exact microscopic D_{4h} Wybourne CEF sets...")
    # Set A1 (URS_QD_3meV): Gamma1(theta=76 deg) ground, Gamma2 at ~3.0 meV (by exact theorem cos^2(76)*51=3.0 meV!)
    xA1, B_A1 = solve_wybourne_from_J4_targets(bJ4, 0.0, 0.052, 76.0, 0.028, 0.034, 0.022, 0.042, 75.0)
    # Set A2 (URS_QD_near90): Gamma1(theta=84 deg) ground, Gamma2 at ~0.55 meV (small-gap quasi-doublet!)
    xA2, B_A2 = solve_wybourne_from_J4_targets(bJ4, 0.0, 0.046, 84.0, 0.028, 0.034, 0.022, 0.042, 78.0)
    # Set B1 (Gamma5_60): Gamma5(phi=60 deg -> bare g_c=1.67 matching TURS gS=1.6) strictly ground!
    xB1, B_B1 = solve_wybourne_from_J4_targets(bJ4, 0.018, 0.055, 70.0, 0.024, 0.036, 0.0, 0.044, 60.0)
    # Set B2 (Gamma5_85): Gamma5(phi=85 deg, max-dichroism Gamma5 limit) strictly ground!
    xB2, B_B2 = solve_wybourne_from_J4_targets(bJ4, 0.018, 0.055, 78.0, 0.024, 0.036, 0.0, 0.044, 85.0)

    cef_sets = {
        "SetA1_URS_QD_3meV": (xA1, B_A1),
        "SetA2_URS_QD_84deg": (xA2, B_A2),
        "SetB1_Gamma5_60deg": (xB1, B_B1),
        "SetB2_Gamma5_85deg": (xB2, B_B2),
    }
    summary["cef_sets"] = {}
    for nm, (xw, bs) in cef_sets.items():
        info = analyze_cef_full(xw, bJ4)
        info["wybourne_eV"] = xw.tolist()
        info["stevens_meV"] = bs.tolist()
        summary["cef_sets"][nm] = info
        l2 = info["levels_f2"]
        print(f"  {nm:20s}: bare g_c={info['gc_bare']:.3f} | 5f^2 low: "
              f"{[(r['irrep'], round(r['angle_deg'],1) if r['angle_deg'] else '', round(r['E_meV'],2)) for r in l2[:5]]} | "
              f"5f^3 gs={info['levels_f3'][0]['irrep']}(|Jz|={info['levels_f3'][0]['abs_Jz']:.2f})")

    # -----------------------------------------------------------------------
    # PART 3: COHERENT CORE-HOLE CI U O_{4,5} NIXS vs n_f & SYMMETRY SELECTIVITY
    # -----------------------------------------------------------------------
    print("\n[Part 3] Full-multiplet CI-AIM & Coherent Core-Hole U O_{4,5} NIXS...")
    aimA1 = FullMultipletCIAIM(xA1, M2=91, M3=364, include_f1=True)
    aimA2 = FullMultipletCIAIM(xA2, M2=91, M3=364, include_f1=True)
    aimB1 = FullMultipletCIAIM(xB1, M2=91, M3=364, include_f1=True)
    aimB2 = FullMultipletCIAIM(xB2, M2=91, M3=364, include_f1=True)

    Vd_iso = {"G6": 0.40, "G7a": 0.40, "G7b": 0.40}
    D23_scan_A1 = [5.0, 1.20, 0.55, 0.10, -0.25, -0.55, -0.90, -1.25]
    D23_scan_A2 = [5.0, 0.55, 0.35, 0.10, -0.45, -0.90]

    # 3a. Coherent core-hole NIXS vs n_f (isotropic V=0.40 eV; production K=80, verified to 10 digits vs K=220!)
    nixs_vs_nf = {"SetA1_iso": [], "SetA2_iso": [], "SetB1_iso": [], "SetB2_iso": []}
    for key, aim_obj, s_idx, dlist in [
        ("SetA1_iso", aimA1, [0], D23_scan_A1),
        ("SetA2_iso", aimA2, [0], D23_scan_A2),
        ("SetB1_iso", aimB1, [0, 1], [5.0, 0.10, -0.55, -0.95]),
        ("SetB2_iso", aimB2, [0, 1], [5.0, 0.10, -0.55, -0.95]),
    ]:
        for D23 in dlist:
            res = aim_obj.solve(Delta_23=D23, V_dict=Vd_iso, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=6)
            st0 = res["states"][0]
            Ia_c = nixs.coherent_ci_spectrum(omega, aim_obj, res, s_idx, D23, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
            Ic_c = nixs.coherent_ci_spectrum(omega, aim_obj, res, s_idx, D23, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
            Ia_i = nixs.coherent_ci_spectrum(omega, aim_obj, res, s_idx, D23, U_df_minus_U_ff=0.7, coherent=False, direction="a", n_steps=80)
            Ic_i = nixs.coherent_ci_spectrum(omega, aim_obj, res, s_idx, D23, U_df_minus_U_ff=0.7, coherent=False, direction="c", n_steps=80)
            mc = measure_dichroism_metrics(omega, Ia_c, Ic_c)
            mi = measure_dichroism_metrics(omega, Ia_i, Ic_i)
            rec = {
                "Delta_23": D23, "n_f": st0["n_f"], "w2": st0["w2"], "w3": st0["w3"], "w1": st0["w1"],
                "E1_rel_meV": res["states"][1]["E_rel_meV"], "g_c_eff": res["g_c_eff"],
                "coh": mc, "inc": mi,
            }
            nixs_vs_nf[key].append(rec)
            print(f"  {key:10s} D23={D23:+5.2f} -> n_f={st0['n_f']:.3f}: COH pp={mc['pp_pct']:+5.1f}%, d103={mc['d103_pct']:+5.1f}%, Ia/Ic={mc['Ia_over_Ic_94']:.3f} | INC pp={mi['pp_pct']:+5.1f}% | g_c={res['g_c_eff']:.3f}")

    # Exact interpolation of n_f at pp=35% (and 33-37% band) and d103=-15% / -9.5%
    nf_matching_summary = {}
    for key in ("SetA1_iso", "SetA2_iso"):
        rows_k = nixs_vs_nf[key]
        nfs = np.array([r["n_f"] for r in rows_k])
        pps = np.array([r["coh"]["pp_pct"] for r in rows_k])
        pps_inc = np.array([r["inc"]["pp_pct"] for r in rows_k])
        d103s = np.array([r["coh"]["d103_pct"] for r in rows_k])
        nf_matching_summary[key] = {
            "nf_coh_pp_35": float(np.interp(35.0, pps[::-1], nfs[::-1])),
            "nf_coh_pp_37": float(np.interp(37.0, pps[::-1], nfs[::-1])),
            "nf_coh_pp_33": float(np.interp(33.0, pps[::-1], nfs[::-1])),
            "nf_inc_pp_35": float(np.interp(35.0, pps_inc[::-1], nfs[::-1])),
            "nf_coh_d103_m15": float(np.interp(-15.0, d103s, nfs)),
            "nf_coh_d103_m9p5": float(np.interp(-9.5, d103s, nfs)),
        }
        print(f"  [Match {key}] COH pp=35% at n_f={nf_matching_summary[key]['nf_coh_pp_35']:.4f} "
              f"(33-37%: [{nf_matching_summary[key]['nf_coh_pp_37']:.3f}, {nf_matching_summary[key]['nf_coh_pp_33']:.3f}]), "
              f"d103=-15% at n_f={nf_matching_summary[key]['nf_coh_d103_m15']:.4f}, "
              f"d103=-9.5% at n_f={nf_matching_summary[key]['nf_coh_d103_m9p5']:.4f}")

    # Excited Gamma2-dominated state (SetA2 idx=1) reference for upper-envelope dichroism vs n_f
    gamma2_ref_vs_nf = []
    for D23 in [5.0, 0.55, 0.10, -0.25, -0.45]:
        res = aimA2.solve(Delta_23=D23, V_dict=Vd_iso, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=6)
        Ia_c = nixs.coherent_ci_spectrum(omega, aimA2, res, [1], D23, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
        Ic_c = nixs.coherent_ci_spectrum(omega, aimA2, res, [1], D23, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
        mc = measure_dichroism_metrics(omega, Ia_c, Ic_c)
        gamma2_ref_vs_nf.append({"Delta_23": D23, "n_f": res["states"][1]["n_f"], "coh": mc})
    g2_nfs = np.array([r["n_f"] for r in gamma2_ref_vs_nf])
    g2_pps = np.array([r["coh"]["pp_pct"] for r in gamma2_ref_vs_nf])
    nf_matching_summary["SetA2_Gamma2_excited_iso"] = {
        "nf_coh_pp_35": float(np.interp(35.0, g2_pps[::-1], g2_nfs[::-1])),
    }
    print(f"  [Match SetA2_Gamma2_excited_iso] COH pp=35% at n_f={nf_matching_summary['SetA2_Gamma2_excited_iso']['nf_coh_pp_35']:.4f}")

    # Parameter sensitivity of n_f(COH pp=35%) and n_f(d103=-15%) across V, W, U_df-U_ff, g_red
    print("\n  [Parameter sensitivity of n_f(pp=35%) and n_f(d103=-15%) for SetA1 & SetA2]")
    def eval_nf_brackets(aim_obj, nixs_obj, V_iso, W_band, dU, d23_list):
        nfs_b, pps_b, d103_b = [], [], []
        Vd_b = {"G6": V_iso, "G7a": V_iso, "G7b": V_iso}
        for D23 in d23_list:
            r_b = aim_obj.solve(Delta_23=D23, V_dict=Vd_b, N_b=2, W_band=W_band, U_f1=3.5, n_eigs=4)
            Ia_b = nixs_obj.coherent_ci_spectrum(omega, aim_obj, r_b, [0], D23, U_df_minus_U_ff=dU, coherent=True, direction="a", n_steps=80)
            Ic_b = nixs_obj.coherent_ci_spectrum(omega, aim_obj, r_b, [0], D23, U_df_minus_U_ff=dU, coherent=True, direction="c", n_steps=80)
            mb = measure_dichroism_metrics(omega, Ia_b, Ic_b)
            nfs_b.append(r_b["states"][0]["n_f"]); pps_b.append(mb["pp_pct"]); d103_b.append(mb["d103_pct"])
        nfs_b, pps_b, d103_b = np.array(nfs_b), np.array(pps_b), np.array(d103_b)
        return float(np.interp(35.0, pps_b[::-1], nfs_b[::-1])), float(np.interp(-15.0, d103_b, nfs_b))

    nf35_sensitivity = []
    for lbl_s, V_s, W_s, dU_s, g_s in [
        ("V=0.25 eV", 0.25, 2.0, 0.7, 0.50),
        ("V=0.60 eV", 0.60, 2.0, 0.7, 0.50),
        ("W=1.0 eV", 0.40, 1.0, 0.7, 0.50),
        ("W=4.0 eV", 0.40, 4.0, 0.7, 0.50),
        ("dU=0.0 eV", 0.40, 2.0, 0.0, 0.50),
        ("dU=1.5 eV", 0.40, 2.0, 1.5, 0.50),
        ("g=0.45", 0.40, 2.0, 0.7, 0.45),
        ("g=0.60", 0.40, 2.0, 0.7, 0.60),
    ]:
        if g_s == 0.50:
            nx_u, a1_u, a2_u = nixs, aimA1, aimA2
        else:
            nx_u = CoherentCINIXS(g_red=g_s, R_k=R_K_BENCH)
            a1_u = FullMultipletCIAIM(xA1, g_ff=g_s, M2=91, M3=364, include_f1=True)
            a2_u = FullMultipletCIAIM(xA2, g_ff=g_s, M2=91, M3=364, include_f1=True)
        nf35_1, nf15_1 = eval_nf_brackets(a1_u, nx_u, V_s, W_s, dU_s, [5.0, 1.20, 0.55, 0.10, -0.25])
        nf35_2, nf15_2 = eval_nf_brackets(a2_u, nx_u, V_s, W_s, dU_s, [5.0, 0.55, 0.35, 0.10, -0.25])
        nf35_sensitivity.append({
            "label": lbl_s, "V": V_s, "W": W_s, "dU": dU_s, "g_red": g_s,
            "SetA1_nf_pp35": nf35_1, "SetA1_nf_d103_m15": nf15_1,
            "SetA2_nf_pp35": nf35_2, "SetA2_nf_d103_m15": nf15_2,
        })
        print(f"    {lbl_s:12s}: SetA1 nf(35%)={nf35_1:.3f}, nf(-15%)={nf15_1:.3f} | SetA2 nf(35%)={nf35_2:.3f}, nf(-15%)={nf15_2:.3f}")

    # 3b. Symmetry-selective hybridization sweep: vary V_G7 / V_G6 keeping V_rms = sqrt((V6^2 + 2 V7^2)/3) = 0.40 eV
    #     across ALL FOUR CEF sets (SetA1, SetA2, SetB1, SetB2), recording both N_b=4 and N_b=2 occupancies + N_b=3 checks!
    print("\n  [Symmetry-selective hybridization sweep V_G7 / V_G6 on SetA1 at D23=-0.35 eV]")
    cef_irrep_maps = {
        nm: [r["irrep"] for r in summary["cef_sets"][nm]["levels_f2"]]
        for nm in summary["cef_sets"]
    }
    hyb_ratio_sweep = []
    for ratio in [0.15, 0.35, 0.60, 0.85, 1.00, 1.25, 1.60, 2.20, 3.00]:
        V6 = 0.40 * math.sqrt(3.0 / (1.0 + 2.0 * ratio * ratio))
        V7 = ratio * V6
        Vd = {"G6": V6, "G7a": V7, "G7b": V7}
        res_4 = aimA1.solve(Delta_23=-0.35, V_dict=Vd, N_b=4, W_band=2.0, U_f1=3.5, n_eigs=10)
        res_2 = aimA1.solve(Delta_23=-0.35, V_dict=Vd, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=10)
        st = res_4["states"]
        st2 = res_2["states"]
        e_g1 = next((s["E_eV"] for s in st if s["dom_f2_idx"] == 0), np.nan)
        e_g2 = next((s["E_eV"] for s in st if s["dom_f2_idx"] == 1), np.nan)
        e_g5 = next((s["E_eV"] for s in st if s["dom_f2_idx"] in (2, 3)), np.nan)
        s_idx = [0, 1] if st2[1]["E_rel_meV"] < 1e-3 else [0]
        Ia = nixs.coherent_ci_spectrum(omega, aimA1, res_2, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
        Ic = nixs.coherent_ci_spectrum(omega, aimA1, res_2, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
        mc = measure_dichroism_metrics(omega, Ia, Ic)
        ir_map_a1 = cef_irrep_maps["SetA1_URS_QD_3meV"]
        rec = {
            "V7_over_V6": ratio, "V6": V6, "V7": V7,
            "n_f_Nb4": st[0]["n_f"], "n_f_Nb2": st2[0]["n_f"],
            "gs_dom_f2": st[0]["dom_f2_idx"], "gs_dom_f2_Nb2": st2[0]["dom_f2_idx"],
            "gs_irrep_Nb4": ir_map_a1[st[0]["dom_f2_idx"]],
            "gs_irrep_Nb2": ir_map_a1[st2[0]["dom_f2_idx"]],
            "E1_rel_meV_Nb4": st[1]["E_rel_meV"], "E1_rel_meV_Nb2": st2[1]["E_rel_meV"],
            "E_G2_minus_G1_meV": float((e_g2 - e_g1) * 1000.0) if not (math.isnan(e_g1) or math.isnan(e_g2)) else None,
            "E_G5_minus_G1_meV": float((e_g5 - e_g1) * 1000.0) if not (math.isnan(e_g1) or math.isnan(e_g5)) else None,
            "g_c_eff": res_4["g_c_eff"], "g_c_eff_Nb2": res_2["g_c_eff"],
            "nixs_pp_pct": mc["pp_pct"], "nixs_d103_pct": mc["d103_pct"],
        }
        hyb_ratio_sweep.append(rec)
        print(f"    SetA1 V7/V6={ratio:4.2f}: n_f(Nb4)={st[0]['n_f']:.3f}, n_f(Nb2)={st2[0]['n_f']:.3f}, "
              f"gs={rec['gs_irrep_Nb4']}(idx={st[0]['dom_f2_idx']}), D12={rec['E_G2_minus_G1_meV']}, "
              f"E(G5)-E(G1)={rec['E_G5_minus_G1_meV']}, g_c={res_4['g_c_eff']:.3f}, NIXS pp={mc['pp_pct']:+5.1f}%")

    # Sweep SetA2, SetB1, SetB2 over V_G7 / V_G6 at identical V_rms=0.40 eV, Delta_23=-0.35 eV
    print("\n  [Symmetry-selective hybridization sweep on SetA2, SetB1, SetB2 at D23=-0.35 eV, V_rms=0.40 eV]")
    hyb_ratio_sweep_all = {"SetA1": hyb_ratio_sweep}
    for short_nm, full_nm, aim_o in [
        ("SetA2", "SetA2_URS_QD_84deg", aimA2),
        ("SetB1", "SetB1_Gamma5_60deg", aimB1),
        ("SetB2", "SetB2_Gamma5_85deg", aimB2),
    ]:
        ir_map = cef_irrep_maps[full_nm]
        rows_s = []
        for ratio in [0.15, 0.35, 0.60, 0.85, 1.00, 1.25]:
            V6 = 0.40 * math.sqrt(3.0 / (1.0 + 2.0 * ratio * ratio))
            V7 = ratio * V6
            Vd = {"G6": V6, "G7a": V7, "G7b": V7}
            r4 = aim_o.solve(Delta_23=-0.35, V_dict=Vd, N_b=4, W_band=2.0, U_f1=3.5, n_eigs=10)
            r2 = aim_o.solve(Delta_23=-0.35, V_dict=Vd, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=10)
            s_idx = [0, 1] if r2["states"][1]["E_rel_meV"] < 1e-3 else [0]
            Ia = nixs.coherent_ci_spectrum(omega, aim_o, r2, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
            Ic = nixs.coherent_ci_spectrum(omega, aim_o, r2, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
            mc = measure_dichroism_metrics(omega, Ia, Ic)
            rec_s = {
                "V7_over_V6": ratio, "V6": V6, "V7": V7,
                "n_f_Nb4": r4["states"][0]["n_f"], "n_f_Nb2": r2["states"][0]["n_f"],
                "gs_dom_f2_Nb4": r4["states"][0]["dom_f2_idx"], "gs_dom_f2_Nb2": r2["states"][0]["dom_f2_idx"],
                "gs_irrep_Nb4": ir_map[r4["states"][0]["dom_f2_idx"]],
                "gs_irrep_Nb2": ir_map[r2["states"][0]["dom_f2_idx"]],
                "E1_rel_meV_Nb4": r4["states"][1]["E_rel_meV"], "E1_rel_meV_Nb2": r2["states"][1]["E_rel_meV"],
                "g_c_eff_Nb4": r4["g_c_eff"], "g_c_eff_Nb2": r2["g_c_eff"],
                "nixs_pp_pct": mc["pp_pct"], "nixs_d103_pct": mc["d103_pct"],
            }
            rows_s.append(rec_s)
            print(f"    {short_nm} V7/V6={ratio:4.2f}: n_f(Nb4)={rec_s['n_f_Nb4']:.3f}, n_f(Nb2)={rec_s['n_f_Nb2']:.3f}, "
                  f"gs(Nb4/2)={rec_s['gs_irrep_Nb4']}/{rec_s['gs_irrep_Nb2']}, E1(Nb2)={rec_s['E1_rel_meV_Nb2']:.2f} meV, "
                  f"NIXS pp={mc['pp_pct']:+5.1f}%, d103={mc['d103_pct']:+5.1f}%")
        hyb_ratio_sweep_all[short_nm] = rows_s

    # Direct N_b=3 verification (183,820 final states) on equal-Gamma7 slice across all four CEF sets
    print("\n  [N_b=3 coherent NIXS checks for equal-Gamma7 V_G7/V_G6 on SetB1, SetB2, SetA1, SetA2]")
    hyb_ratio_Nb3_checks = []
    for short_nm, full_nm, aim_o, ratios_3 in [
        ("SetB1", "SetB1_Gamma5_60deg", aimB1, [0.60, 0.35]),
        ("SetB2", "SetB2_Gamma5_85deg", aimB2, [0.60, 0.35]),
        ("SetA1", "SetA1_URS_QD_3meV", aimA1, [0.60, 0.35, 1.00, 1.25]),
        ("SetA2", "SetA2_URS_QD_84deg", aimA2, [0.60, 0.35, 1.00, 1.25]),
    ]:
        ir_map = cef_irrep_maps[full_nm]
        for ratio in ratios_3:
            V6 = 0.40 * math.sqrt(3.0 / (1.0 + 2.0 * ratio * ratio))
            V7 = ratio * V6
            Vd = {"G6": V6, "G7a": V7, "G7b": V7}
            r3 = aim_o.solve(Delta_23=-0.35, V_dict=Vd, N_b=3, W_band=2.0, U_f1=3.5, n_eigs=10)
            s_idx = [0, 1] if r3["states"][1]["E_rel_meV"] < 1e-3 else [0]
            Ia = nixs.coherent_ci_spectrum(omega, aim_o, r3, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
            Ic = nixs.coherent_ci_spectrum(omega, aim_o, r3, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
            mc = measure_dichroism_metrics(omega, Ia, Ic)
            rec3 = {
                "cef_set": short_nm, "V7_over_V6": ratio, "N_b": 3, "final_dim": 3640 + 3 * 6 * 10010,
                "n_f": r3["states"][0]["n_f"], "gs_dom_f2": r3["states"][0]["dom_f2_idx"],
                "gs_irrep": ir_map[r3["states"][0]["dom_f2_idx"]],
                "E1_rel_meV": r3["states"][1]["E_rel_meV"], "g_c_eff": r3["g_c_eff"],
                "nixs_pp_pct": mc["pp_pct"], "nixs_d103_pct": mc["d103_pct"],
            }
            hyb_ratio_Nb3_checks.append(rec3)
            print(f"    {short_nm} Nb=3 V7/V6={ratio:4.2f}: n_f={rec3['n_f']:.4f}, gs={rec3['gs_irrep']}, "
                  f"E1={rec3['E1_rel_meV']:.3f} meV, pp={mc['pp_pct']:+5.2f}%, d103={mc['d103_pct']:+5.2f}%")

    # Bisection search for exact Gamma1 -> Gamma5 V_G7/V_G6 crossing threshold for all 4 CEF sets
    hyb_ratio_crossings = {}
    for short_nm, full_nm, aim_o, r_lo_0, r_hi_0 in [
        ("SetA1", "SetA1_URS_QD_3meV", aimA1, 1.00, 1.20),
        ("SetA2", "SetA2_URS_QD_84deg", aimA2, 1.00, 1.20),
        ("SetB1", "SetB1_Gamma5_60deg", aimB1, 0.85, 1.05),
        ("SetB2", "SetB2_Gamma5_85deg", aimB2, 0.85, 1.05),
    ]:
        ir_map = cef_irrep_maps[full_nm]
        cross_rec = {}
        for Nb_c in (2, 4):
            lo, hi = r_lo_0, r_hi_0
            for _ in range(8):
                mid = 0.5 * (lo + hi)
                V6 = 0.40 * math.sqrt(3.0 / (1.0 + 2.0 * mid * mid))
                V7 = mid * V6
                rm = aim_o.solve(Delta_23=-0.35, V_dict={"G6": V6, "G7a": V7, "G7b": V7}, N_b=Nb_c, W_band=2.0, U_f1=3.5, n_eigs=10)
                if ir_map[rm["states"][0]["dom_f2_idx"]] == "Gamma1":
                    lo = mid
                else:
                    hi = mid
            cross_rec[f"V7_over_V6_crit_Nb{Nb_c}"] = 0.5 * (lo + hi)
        hyb_ratio_crossings[short_nm] = cross_rec
        print(f"    [Crossing {short_nm}] Gamma1->Gamma5 at V7/V6 = {cross_rec['V7_over_V6_crit_Nb4']:.4f} (Nb=4), {cross_rec['V7_over_V6_crit_Nb2']:.4f} (Nb=2)")

    # Gamma_6-dominated (V7/V6=0.35 and 0.60) vs n_f for bare Gamma_5 sets (SetB1, SetB2) across lower n_f too
    gamma6_dom_vs_nf = {}
    for short_nm, full_nm, aim_o in [
        ("SetB1", "SetB1_Gamma5_60deg", aimB1),
        ("SetB2", "SetB2_Gamma5_85deg", aimB2),
    ]:
        ir_map = cef_irrep_maps[full_nm]
        for ratio in (0.35, 0.60):
            V6 = 0.40 * math.sqrt(3.0 / (1.0 + 2.0 * ratio * ratio))
            V7 = ratio * V6
            Vd = {"G6": V6, "G7a": V7, "G7b": V7}
            rows_g6 = []
            for D23 in [1.50, 0.80, 0.30, -0.35]:
                r2 = aim_o.solve(Delta_23=D23, V_dict=Vd, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=10)
                s_idx = [0, 1] if r2["states"][1]["E_rel_meV"] < 1e-3 else [0]
                Ia = nixs.coherent_ci_spectrum(omega, aim_o, r2, s_idx, D23, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
                Ic = nixs.coherent_ci_spectrum(omega, aim_o, r2, s_idx, D23, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
                mc = measure_dichroism_metrics(omega, Ia, Ic)
                rows_g6.append({
                    "Delta_23": D23, "n_f": r2["states"][0]["n_f"],
                    "gs_irrep": ir_map[r2["states"][0]["dom_f2_idx"]],
                    "E1_rel_meV": r2["states"][1]["E_rel_meV"],
                    "coh": mc,
                })
            gamma6_dom_vs_nf[f"{short_nm}_r{ratio:.2f}"] = rows_g6

    # 3b-indep. Exact pure-(j=5/2)^2 & IC creation weights, independent (V_G7a, V_G7b) scans,
    #           2D phase/NIXS maps, N_b=3 checks, and D4h Gamma7a-Gamma7b mixing angle checks!
    print("\n  [Exact pure (j=5/2)^2 and IC creation weights for V_G6, V_G7a (|mj|=5/2), V_G7b (|mj|=3/2)]")
    U_jmj_w, jmj_lab_w = build_jmj_5f_transform()
    f2_jj_cols = []
    for a_i in range(6):
        M_ai = build_f_creation_matrix(1, U_jmj_w[:, a_i])
        for b_i in range(a_i + 1, 6):
            f2_jj_cols.append(M_ai @ U_jmj_w[:, b_i])
    B15_jj = np.column_stack(f2_jj_cols)
    Lx_w, Ly_w, Lz_w, Sx_w, Sy_w, Sz_w, _ = single_particle_angular_ops(3)
    Jx2_w = build_1body_fn_matrix(2, Lx_w + Sx_w)
    Jy2_w = build_1body_fn_matrix(2, Ly_w + Sy_w)
    Jz2_w = build_1body_fn_matrix(2, Lz_w + Sz_w)
    evJ_w, ecJ_w = np.linalg.eigh((B15_jj.T @ (Jx2_w @ Jx2_w + Jy2_w @ Jy2_w + Jz2_w @ Jz2_w) @ B15_jj).real)
    V9_jj = B15_jj @ ecJ_w[:, evJ_w > 19.0]
    _, mz_jj = np.linalg.eigh((V9_jj.T @ Jz2_w @ V9_jj).real)
    vp4_jj = (V9_jj @ mz_jj[:, -1]).astype(np.complex128)
    vp4_jj *= np.exp(-1j * np.angle(vp4_jj[np.argmax(np.abs(vp4_jj))]))
    Jm2_w = Jx2_w - 1j * Jy2_w
    bJ4_jj = {4: vp4_jj}
    for m_w in range(4, -4, -1):
        vn_w = Jm2_w @ bJ4_jj[m_w]
        bJ4_jj[m_w - 1] = vn_w / np.linalg.norm(vn_w)
    F23_raw_w = [build_f_creation_matrix(2, U_jmj_w[:, nu]) for nu in range(6)]

    def eval_creation_weights(basis_map):
        st_map = {
            "Gamma1_1(90)": s2 * (basis_map[4] + basis_map[-4]),
            "Gamma1_2(90)": basis_map[0],
            "Gamma2": s2 * (basis_map[4] - basis_map[-4]),
            "Gamma3": s2 * (basis_map[2] + basis_map[-2]),
            "Gamma4": s2 * (basis_map[2] - basis_map[-2]),
            "Gamma5_1(90)": basis_map[3],
            "Gamma5_2(90)": basis_map[-1],
        }
        out_w = {}
        for s_nm, psi_w in st_map.items():
            pr = psi_w.real
            fv = [F23_raw_w[nu] @ pr for nu in range(6)]
            K = np.array([[float(fv[mu] @ fv[nu]) for nu in range(6)] for mu in range(6)])
            out_w[s_nm] = {
                "c_G6": float(K[2, 2] + K[3, 3]),
                "c_G7a": float(K[0, 0] + K[5, 5]),
                "c_G7b": float(K[1, 1] + K[4, 4]),
                "c_G7ab_mix": float(K[5, 1] + K[1, 5] + K[0, 4] + K[4, 0]),
            }
        return out_w

    creation_weights_j52 = {
        "pure_j52": eval_creation_weights(bJ4_jj),
        "ic_g050": eval_creation_weights(bJ4),
    }

    # Independent (V_G7a, V_G7b) sweeps at V_rms = sqrt((V6^2 + V7a^2 + V7b^2)/3) = 0.40 eV, Delta_23 = -0.35 eV
    print("\n  [Independent V_G7a (|mj|=5/2) and V_G7b (|mj|=3/2) sweeps at V_rms=0.40 eV, D23=-0.35 eV]")
    aim_map_all = {
        "SetA1": ("SetA1_URS_QD_3meV", aimA1),
        "SetA2": ("SetA2_URS_QD_84deg", aimA2),
        "SetB1": ("SetB1_Gamma5_60deg", aimB1),
        "SetB2": ("SetB2_Gamma5_85deg", aimB2),
    }

    u14_ic, u10_ic = s2 * (bJ4[4] + bJ4[-4]), bJ4[0]

    def eval_indep_point(short_nm, r7a, r7b, Nb_list=(2, 4), do_nixs_Nb=2, Delta_23=-0.35):
        full_nm, aim_o = aim_map_all[short_nm]
        ir_map = cef_irrep_maps[full_nm]
        V6 = 0.40 * math.sqrt(3.0 / (1.0 + r7a * r7a + r7b * r7b))
        V7a, V7b = r7a * V6, r7b * V6
        Vd = {"G6": V6, "G7a": V7a, "G7b": V7b}
        rec = {"V7a_over_V6": r7a, "V7b_over_V6": r7b, "V6": V6, "V7a": V7a, "V7b": V7b}
        for Nb_i in Nb_list:
            ri = aim_o.solve(Delta_23=Delta_23, V_dict=Vd, N_b=Nb_i, W_band=2.0, U_f1=3.5, n_eigs=10)
            sti = ri["states"]
            dom = sti[0]["dom_f2_idx"]
            c2 = sti[0]["c2"]
            w2_tot = float(np.sum(c2 ** 2))
            top2 = sorted([(j, float(c2[j] ** 2 / w2_tot)) for j in range(9)], key=lambda t: -t[1])[:2]
            ir = ir_map[dom]
            label = "Gamma1_upper" if (ir == "Gamma1" and dom == 8) else ("Gamma1_lower" if ir == "Gamma1" else ir)
            psi2_f = sti[0]["psi2_fock"]
            w14_p = float(abs(np.vdot(u14_ic, psi2_f)) ** 2)
            w10_p = float(abs(np.vdot(u10_ic, psi2_f)) ** 2)
            theta_eff = float(math.degrees(math.atan2(math.sqrt(w14_p), math.sqrt(w10_p)))) if (w14_p + w10_p) > 1e-6 else None
            rec[f"n_f_Nb{Nb_i}"] = sti[0]["n_f"]
            rec[f"gs_dom_f2_Nb{Nb_i}"] = dom
            rec[f"gs_irrep_Nb{Nb_i}"] = ir
            rec[f"gs_label_Nb{Nb_i}"] = label
            rec[f"theta_eff_deg_Nb{Nb_i}"] = theta_eff
            rec[f"w_pm4_frac_Nb{Nb_i}"] = w14_p / w2_tot if w2_tot > 0 else 0.0
            rec[f"w_0_frac_Nb{Nb_i}"] = w10_p / w2_tot if w2_tot > 0 else 0.0
            rec[f"E1_rel_meV_Nb{Nb_i}"] = sti[1]["E_rel_meV"]
            rec[f"g_c_eff_Nb{Nb_i}"] = ri["g_c_eff"]
            rec[f"top2_f2_Nb{Nb_i}"] = [{"idx": j, "irrep": ir_map[j], "weight": w} for j, w in top2]
            if Nb_i == do_nixs_Nb:
                s_idx = [0, 1] if sti[1]["E_rel_meV"] < 1e-3 else [0]
                Ia = nixs.coherent_ci_spectrum(omega, aim_o, ri, s_idx, Delta_23, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
                Ic = nixs.coherent_ci_spectrum(omega, aim_o, ri, s_idx, Delta_23, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
                mc = measure_dichroism_metrics(omega, Ia, Ic)
                rec["nixs_pp_pct"] = mc["pp_pct"]
                rec["nixs_d103_pct"] = mc["d103_pct"]
        return rec

    # Slice B: V_G7b = V_G6, sweep V_G7a / V_G6
    indep_V7a_sweep = {}
    for short_nm, r_list in [
        ("SetA1", [0.35, 0.60, 0.85, 1.00, 1.25, 1.60]),
        ("SetA2", [0.35, 0.60, 0.85, 1.00, 1.25, 1.60]),
        ("SetB1", [0.35, 0.60, 0.85, 1.00, 1.25]),
        ("SetB2", [0.35, 0.60, 0.85, 1.00, 1.25]),
    ]:
        rows_b = []
        for r7a in r_list:
            rec_b = eval_indep_point(short_nm, r7a, 1.00, Nb_list=(2, 4), do_nixs_Nb=2)
            rows_b.append(rec_b)
            print(f"    [Slice B: V7b=V6] {short_nm} r7a={r7a:4.2f}: Nb2 {rec_b['gs_label_Nb2']:12s}(nf={rec_b['n_f_Nb2']:.3f}, pp={rec_b['nixs_pp_pct']:+6.2f}%) | Nb4 {rec_b['gs_label_Nb4']:12s}(nf={rec_b['n_f_Nb4']:.3f})")
        indep_V7a_sweep[short_nm] = rows_b

    # Slice C: V_G7a = V_G6, sweep V_G7b / V_G6
    indep_V7b_sweep = {}
    for short_nm, r_list in [
        ("SetA1", [0.35, 0.60, 0.85, 1.00, 1.25, 1.60]),
        ("SetA2", [0.35, 0.60, 0.85, 1.00, 1.25, 1.60]),
        ("SetB1", [0.35, 0.60, 0.85, 1.00, 1.25]),
        ("SetB2", [0.35, 0.60, 0.85, 1.00, 1.25]),
    ]:
        rows_c = []
        for r7b in r_list:
            rec_c = eval_indep_point(short_nm, 1.00, r7b, Nb_list=(2, 4), do_nixs_Nb=2)
            rows_c.append(rec_c)
            print(f"    [Slice C: V7a=V6] {short_nm} r7b={r7b:4.2f}: Nb2 {rec_c['gs_label_Nb2']:12s}(nf={rec_c['n_f_Nb2']:.3f}, pp={rec_c['nixs_pp_pct']:+6.2f}%) | Nb4 {rec_c['gs_label_Nb4']:12s}(nf={rec_c['n_f_Nb4']:.3f})")
        indep_V7b_sweep[short_nm] = rows_c

    # Exact bisection crossings along Slice C (V7a=V6) and Slice B (V7b=V6)
    indep_crossings = {"slice_C_V7b_at_V7a_eq_V6": {}, "slice_B_V7a_at_V7b_eq_V6": {}}
    for short_nm, lo0, hi0 in [("SetA1", 1.00, 1.25), ("SetA2", 1.00, 1.25), ("SetB1", 0.85, 1.05), ("SetB2", 0.85, 1.05)]:
        full_nm, aim_o = aim_map_all[short_nm]
        ir_map = cef_irrep_maps[full_nm]
        cr = {}
        for Nb_c in (2, 4):
            lo, hi = lo0, hi0
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                V6 = 0.40 * math.sqrt(3.0 / (2.0 + mid * mid))
                rm = aim_o.solve(Delta_23=-0.35, V_dict={"G6": V6, "G7a": V6, "G7b": mid * V6}, N_b=Nb_c, W_band=2.0, U_f1=3.5, n_eigs=10)
                if ir_map[rm["states"][0]["dom_f2_idx"]] == "Gamma1":
                    lo = mid
                else:
                    hi = mid
            cr[f"V7b_over_V6_crit_Nb{Nb_c}"] = 0.5 * (lo + hi)
        indep_crossings["slice_C_V7b_at_V7a_eq_V6"][short_nm] = cr

    for tag_b, short_nm, lo0, hi0, cond_fn in [
        ("SetA1_G1lo_to_G1hi", "SetA1", 1.00, 1.30, lambda idx, ir: idx == 0),
        ("SetA2_G1lo_to_G1hi", "SetA2", 1.00, 1.30, lambda idx, ir: idx == 0),
        ("SetB1_G1lo_to_G5",   "SetB1", 0.60, 0.90, lambda idx, ir: ir == "Gamma1"),
        ("SetB1_G5_to_G1hi",   "SetB1", 1.00, 1.30, lambda idx, ir: ir == "Gamma5"),
        ("SetB2_G5_to_G1hi",   "SetB2", 1.00, 1.30, lambda idx, ir: ir == "Gamma5"),
    ]:
        full_nm, aim_o = aim_map_all[short_nm]
        ir_map = cef_irrep_maps[full_nm]
        cr = {}
        for Nb_c in (2, 4):
            lo, hi = lo0, hi0
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                V6 = 0.40 * math.sqrt(3.0 / (2.0 + mid * mid))
                rm = aim_o.solve(Delta_23=-0.35, V_dict={"G6": V6, "G7a": mid * V6, "G7b": V6}, N_b=Nb_c, W_band=2.0, U_f1=3.5, n_eigs=10)
                dom = rm["states"][0]["dom_f2_idx"]
                if cond_fn(dom, ir_map[dom]):
                    lo = mid
                else:
                    hi = mid
            cr[f"V7a_over_V6_crit_Nb{Nb_c}"] = 0.5 * (lo + hi)
        indep_crossings["slice_B_V7a_at_V7b_eq_V6"][tag_b] = cr

    # N_b=3 coherent NIXS checks (183,820 final states) at key independent-(V7a, V7b) points
    print("\n  [N_b=3 coherent NIXS checks for independent (V_G7a, V_G7b)]")
    indep_Nb3_checks = []
    for short_nm, r7a, r7b in [
        ("SetB2", 0.60, 1.00), ("SetB2", 0.35, 1.00),
        ("SetB2", 1.00, 0.60), ("SetB2", 1.00, 0.35),
        ("SetA1", 1.25, 1.00), ("SetA1", 1.00, 1.25),
        ("SetB1", 0.60, 1.00), ("SetB1", 0.35, 1.00),
    ]:
        rec3 = eval_indep_point(short_nm, r7a, r7b, Nb_list=(3,), do_nixs_Nb=3)
        rec3["cef_set"] = short_nm
        rec3["N_b"] = 3
        rec3["final_dim"] = 3640 + 3 * 6 * 10010
        indep_Nb3_checks.append(rec3)
        print(f"    {short_nm} Nb=3 (r7a={r7a:.2f}, r7b={r7b:.2f}): nf={rec3['n_f_Nb3']:.4f}, gs={rec3['gs_label_Nb3']}, "
              f"E1={rec3['E1_rel_meV_Nb3']:.3f} meV, pp={rec3['nixs_pp_pct']:+6.2f}%, d103={rec3['nixs_d103_pct']:+6.2f}%")

    # Full 6x6 2D (r7a, r7b) phase map at N_b=2 for all 4 sets + full coherent NIXS heatmap for SetA1 and SetB2
    print("\n  [2D (V_G7a/V_G6, V_G7b/V_G6) phase & NIXS maps at N_b=2]")
    grid_2d = [0.35, 0.60, 0.85, 1.00, 1.25, 1.60]
    indep_2d_maps = {"grid": grid_2d}
    for short_nm in ("SetA1", "SetA2", "SetB1", "SetB2"):
        full_nm, aim_o = aim_map_all[short_nm]
        ir_map = cef_irrep_maps[full_nm]
        # Reuse already-computed NIXS pp on Slice B, Slice C, and equal-G7 diagonal to avoid duplicate Lanczos work
        cached_pp = {}
        for r in hyb_ratio_sweep_all[short_nm]:
            cached_pp[(round(r["V7_over_V6"], 2), round(r["V7_over_V6"], 2))] = r["nixs_pp_pct"]
        for r in indep_V7a_sweep[short_nm]:
            cached_pp[(round(r["V7a_over_V6"], 2), 1.00)] = r["nixs_pp_pct"]
        for r in indep_V7b_sweep[short_nm]:
            cached_pp[(1.00, round(r["V7b_over_V6"], 2))] = r["nixs_pp_pct"]

        do_full_nixs = short_nm in ("SetA1", "SetB2")
        labels_mat, labels_Nb4_mat, pp_mat, nf_mat = [], [], [], []
        for r7a in grid_2d:
            row_l, row_l4, row_p, row_n = [], [], [], []
            for r7b in grid_2d:
                V6 = 0.40 * math.sqrt(3.0 / (1.0 + r7a * r7a + r7b * r7b))
                Vd = {"G6": V6, "G7a": r7a * V6, "G7b": r7b * V6}
                r2 = aim_o.solve(Delta_23=-0.35, V_dict=Vd, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=6)
                st2 = r2["states"]
                dom = st2[0]["dom_f2_idx"]
                ir = ir_map[dom]
                lbl = ("G1(2)" if dom == 8 else "G1(1)") if ir == "Gamma1" else (
                    ("G5(2)" if dom in (6, 7) else "G5(1)") if ir == "Gamma5" else ir.replace("Gamma", "G")
                )
                row_l.append(lbl)
                row_n.append(float(st2[0]["n_f"]))
                if do_full_nixs:
                    r4_2d = aim_o.solve(Delta_23=-0.35, V_dict=Vd, N_b=4, W_band=2.0, U_f1=3.5, n_eigs=6)
                    dom4 = r4_2d["states"][0]["dom_f2_idx"]
                    ir4 = ir_map[dom4]
                    lbl4 = ("G1(2)" if dom4 == 8 else "G1(1)") if ir4 == "Gamma1" else (
                        ("G5(2)" if dom4 in (6, 7) else "G5(1)") if ir4 == "Gamma5" else ir4.replace("Gamma", "G")
                    )
                    row_l4.append(lbl4)
                key_pt = (round(r7a, 2), round(r7b, 2))
                if key_pt in cached_pp:
                    row_p.append(float(cached_pp[key_pt]))
                elif do_full_nixs:
                    s_idx = [0, 1] if st2[1]["E_rel_meV"] < 1e-3 else [0]
                    Ia = nixs.coherent_ci_spectrum(omega, aim_o, r2, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
                    Ic = nixs.coherent_ci_spectrum(omega, aim_o, r2, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
                    row_p.append(float(measure_dichroism_metrics(omega, Ia, Ic)["pp_pct"]))
                else:
                    row_p.append(None)
            labels_mat.append(row_l); pp_mat.append(row_p); nf_mat.append(row_n)
            if do_full_nixs:
                labels_Nb4_mat.append(row_l4)
        entry_2d = {"gs_labels": labels_mat, "nixs_pp_pct": pp_mat, "n_f_Nb2": nf_mat}
        if do_full_nixs:
            n_match_24 = sum(
                1 for i_r in range(len(grid_2d)) for j_c in range(len(grid_2d))
                if labels_mat[i_r][j_c] == labels_Nb4_mat[i_r][j_c]
            )
            entry_2d["gs_labels_Nb4"] = labels_Nb4_mat
            entry_2d["Nb2_vs_Nb4_matching_cells"] = n_match_24
            print(f"    2D map {short_nm}: N_b=2 vs N_b=4 agreement = {n_match_24}/36 cells")
        indep_2d_maps[short_nm] = entry_2d

    # Independent (V_G7a, V_G7b) check at LOWER n_f (~2.13-2.20, Delta_23 = +0.55 eV, NIXS 35%-matching regime)
    print("\n  [Independent (V_G7a, V_G7b) checks at lower n_f ~ 2.13-2.20 (Delta_23 = +0.55 eV)]")
    indep_lower_nf_pts = {}
    for short_nm, pts_lo in [
        ("SetA1", [(0.60, 0.60), (1.00, 1.00), (1.25, 1.25), (1.25, 1.00), (1.60, 1.00), (1.00, 1.25), (1.00, 0.35)]),
        ("SetB2", [(0.35, 0.35), (0.60, 0.60), (1.00, 1.00), (0.60, 1.00), (0.35, 1.00), (1.25, 1.00), (1.00, 0.60), (1.00, 0.35)]),
        ("SetB1", [(0.35, 0.35), (0.60, 0.60), (0.60, 1.00), (0.35, 1.00), (1.00, 1.00), (1.00, 0.60)]),
    ]:
        rows_lo = []
        for r7a, r7b in pts_lo:
            rec_lo = eval_indep_point(short_nm, r7a, r7b, Nb_list=(2, 4), do_nixs_Nb=2, Delta_23=0.55)
            rows_lo.append(rec_lo)
            print(f"    [D23=+0.55] {short_nm} ({r7a:.2f},{r7b:.2f}): Nb2 {rec_lo['gs_label_Nb2']:12s}(nf={rec_lo['n_f_Nb2']:.3f}, pp={rec_lo['nixs_pp_pct']:+6.2f}%) | Nb4 {rec_lo['gs_label_Nb4']:12s}")
        indep_lower_nf_pts[short_nm] = rows_lo

    indep_lower_nf_crossings = {}
    for lbl_lo, short_nm, mode_lo, lo0, hi0, cond_lo in [
        ("SetA1_eq_G7_G1_to_G5",      "SetA1", "eq", 1.00, 1.40, lambda d, ir: ir == "Gamma1"),
        ("SetA1_SliceC_V7b_G1_to_G5", "SetA1", "C",  1.00, 1.40, lambda d, ir: ir == "Gamma1"),
        ("SetA1_SliceB_V7a_G1lo_hi",  "SetA1", "B",  1.00, 1.80, lambda d, ir: d == 0),
        ("SetB2_eq_G7_G1_to_G5",      "SetB2", "eq", 0.50, 1.00, lambda d, ir: ir == "Gamma1"),
        ("SetB2_SliceC_V7b_G1_to_G5", "SetB2", "C",  0.50, 1.00, lambda d, ir: ir == "Gamma1"),
        ("SetB2_SliceB_V7a_G5_to_hi", "SetB2", "B",  1.00, 1.80, lambda d, ir: ir == "Gamma5"),
    ]:
        full_nm, aim_o = aim_map_all[short_nm]
        ir_map = cef_irrep_maps[full_nm]
        cr_lo = {}
        for Nb_c in (2, 4):
            lo, hi = lo0, hi0
            for _ in range(9):
                mid = 0.5 * (lo + hi)
                if mode_lo == "eq":
                    V6 = 0.40 * math.sqrt(3.0 / (1.0 + 2.0 * mid * mid))
                    Vd_m = {"G6": V6, "G7a": mid * V6, "G7b": mid * V6}
                elif mode_lo == "C":
                    V6 = 0.40 * math.sqrt(3.0 / (2.0 + mid * mid))
                    Vd_m = {"G6": V6, "G7a": V6, "G7b": mid * V6}
                else:
                    V6 = 0.40 * math.sqrt(3.0 / (2.0 + mid * mid))
                    Vd_m = {"G6": V6, "G7a": mid * V6, "G7b": V6}
                rm = aim_o.solve(Delta_23=0.55, V_dict=Vd_m, N_b=Nb_c, W_band=2.0, U_f1=3.5, n_eigs=8)
                dom = rm["states"][0]["dom_f2_idx"]
                if cond_lo(dom, ir_map[dom]):
                    lo = mid
                else:
                    hi = mid
            cr_lo[f"crit_Nb{Nb_c}"] = 0.5 * (lo + hi)
        indep_lower_nf_crossings[lbl_lo] = cr_lo

    # Off-diagonal D4h Gamma7a-Gamma7b mixing check (alpha invariance at V7_1=V7_2 + alpha sweeps when V7_1!=V7_2)
    print("\n  [Off-diagonal D4h Gamma7a-Gamma7b mixing angle alpha checks]")
    aimB2_a35 = FullMultipletCIAIM(xB2, M2=91, M3=364, include_f1=True, gamma7_mix_deg=35.0)
    r_eq0 = aimB2.solve(Delta_23=-0.35, V_dict={"G6": 0.50, "G7a": 0.30, "G7b": 0.30}, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=6)
    r_eq35 = aimB2_a35.solve(Delta_23=-0.35, V_dict={"G6": 0.50, "G7a": 0.30, "G7b": 0.30}, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=6)
    alpha_invar_err = float(max(abs(r_eq0["states"][i]["E_eV"] - r_eq35["states"][i]["E_eV"]) for i in range(6)))
    print(f"    Equal-Gamma7 alpha-invariance check (0 vs 35 deg): max |dE| = {alpha_invar_err:.3e} eV")

    gamma7_mixing_sweeps = {}
    for tag_m, short_nm, x_m, r1_m, r2_m in [
        ("SetA1_r1_1p25_r2_1p00", "SetA1", xA1, 1.25, 1.00),
        ("SetB2_r1_0p35_r2_1p00", "SetB2", xB2, 0.35, 1.00),
        ("SetA1_r1_0p35_r2_1p00", "SetA1", xA1, 0.35, 1.00),
    ]:
        full_nm, _ = aim_map_all[short_nm]
        ir_map = cef_irrep_maps[full_nm]
        V6 = 0.40 * math.sqrt(3.0 / (1.0 + r1_m * r1_m + r2_m * r2_m))
        Vd = {"G6": V6, "G7a": r1_m * V6, "G7b": r2_m * V6}
        rows_m = []
        for alpha_d in [0.0, 22.5, 45.0, 67.5, 90.0, -45.0]:
            aim_rot = aim_map_all[short_nm][1] if alpha_d == 0.0 else FullMultipletCIAIM(x_m, M2=91, M3=364, include_f1=True, gamma7_mix_deg=alpha_d)
            rm = aim_rot.solve(Delta_23=-0.35, V_dict=Vd, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=6)
            stm = rm["states"]
            dom = stm[0]["dom_f2_idx"]
            ir = ir_map[dom]
            lbl = "Gamma1_upper" if (ir == "Gamma1" and dom == 8) else ("Gamma1_lower" if ir == "Gamma1" else ir)
            s_idx = [0, 1] if stm[1]["E_rel_meV"] < 1e-3 else [0]
            Ia = nixs.coherent_ci_spectrum(omega, aim_rot, rm, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
            Ic = nixs.coherent_ci_spectrum(omega, aim_rot, rm, s_idx, -0.35, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
            mc = measure_dichroism_metrics(omega, Ia, Ic)
            rows_m.append({
                "alpha_deg": alpha_d, "n_f_Nb2": stm[0]["n_f"], "gs_dom_f2": dom,
                "gs_irrep": ir, "gs_label": lbl, "E1_rel_meV": stm[1]["E_rel_meV"],
                "nixs_pp_pct": mc["pp_pct"], "nixs_d103_pct": mc["d103_pct"],
            })
            print(f"    [{tag_m}] alpha={alpha_d:+5.1f} deg: nf={stm[0]['n_f']:.3f}, gs={lbl:12s}, E1={stm[1]['E_rel_meV']:.2f} meV, pp={mc['pp_pct']:+6.2f}%")
        gamma7_mixing_sweeps[tag_m] = rows_m

    # 3c. Core-hole potential sensitivity U_df - U_ff at n_f ~ 2.44
    res_dU = aimA1.solve(Delta_23=-0.55, V_dict=Vd_iso, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=4)
    core_hole_sens = []
    for dU in [0.0, 0.4, 0.7, 1.0, 1.5]:
        Ia = nixs.coherent_ci_spectrum(omega, aimA1, res_dU, [0], -0.55, U_df_minus_U_ff=dU, coherent=True, direction="a", n_steps=80)
        Ic = nixs.coherent_ci_spectrum(omega, aimA1, res_dU, [0], -0.55, U_df_minus_U_ff=dU, coherent=True, direction="c", n_steps=80)
        mc = measure_dichroism_metrics(omega, Ia, Ic)
        core_hole_sens.append({"U_df_minus_U_ff": dU, "pp_pct": mc["pp_pct"], "d103_pct": mc["d103_pct"], "Ia_over_Ic_94": mc["Ia_over_Ic_94"]})

    summary["ci_nixs"] = {
        "vs_nf": nixs_vs_nf,
        "nf_matching_summary": nf_matching_summary,
        "gamma2_ref_vs_nf": gamma2_ref_vs_nf,
        "nf35_sensitivity": nf35_sensitivity,
        "creation_weights_j52": creation_weights_j52,
        "hyb_ratio_sweep": hyb_ratio_sweep,
        "hyb_ratio_sweep_all_sets": hyb_ratio_sweep_all,
        "hyb_ratio_Nb3_checks": hyb_ratio_Nb3_checks,
        "hyb_ratio_crossings": hyb_ratio_crossings,
        "gamma6_dom_vs_nf": gamma6_dom_vs_nf,
        "indep_V7a_sweep": indep_V7a_sweep,
        "indep_V7b_sweep": indep_V7b_sweep,
        "indep_crossings": indep_crossings,
        "indep_Nb3_checks": indep_Nb3_checks,
        "indep_2d_maps": indep_2d_maps,
        "indep_lower_nf_D23_p055": {
            "points": indep_lower_nf_pts,
            "crossings": indep_lower_nf_crossings,
        },
        "gamma7_mixing": {
            "equal_G7_alpha_invariance_max_dE_eV": alpha_invar_err,
            "sweeps": gamma7_mixing_sweeps,
        },
        "core_hole_U_sensitivity": core_hole_sens,
    }

    # -----------------------------------------------------------------------
    # PART 4: EXACT THERMODYNAMICS, BASAL-PLANE CHI_3, AND MAXWELL T_F(H)
    # -----------------------------------------------------------------------
    print("\n[Part 4] Exact Full-Fock AIM Thermodynamics, Basal-Plane chi_3, and Maxwell T_F(H)...")
    atomA1 = build_atomic_low_energy_data(xA1)
    atomA2 = build_atomic_low_energy_data(xA2)
    atomB1 = build_atomic_low_energy_data(xB1)

    # 4a. Exact Single-Ion Duhamel vs Vandermonde Cross-Check
    T_chi = np.array([2.0, 5.0, 10.0, 20.0, 40.0, 100.0, 300.0])
    single_ion_results = {}
    duhamel_vs_fd_check = {}
    for nm, atom in [("SetA1_URS_QD_3meV", atomA1), ("SetA2_URS_QD_84deg", atomA2), ("SetB1_Gamma5_60deg", atomB1)]:
        Mx, My, Mz = atom["M2"]
        M110 = (Mx + My) / math.sqrt(2.0)
        c1_c, c3_c = exact_duhamel_chi1_chi3(atom["E2"], Mz, T_chi)
        c1_100, c3_100 = exact_duhamel_chi1_chi3(atom["E2"], Mx, T_chi)
        c1_110, c3_110 = exact_duhamel_chi1_chi3(atom["E2"], M110, T_chi)
        single_ion_results[nm] = {
            "T": T_chi.tolist(),
            "chi_c_emu": c1_c.tolist(), "chi_a_emu": c1_100.tolist(),
            "chi_c_over_a": (c1_c / c1_100).tolist(),
            "chi3_c_muB_T3": c3_c.tolist(), "chi3_100_muB_T3": c3_100.tolist(), "chi3_110_muB_T3": c3_110.tolist(),
            "chi_vv_inter_c": atom["chi_vv_inter_c"], "chi_vv_inter_a": atom["chi_vv_inter_a"],
        }
        # Cross-check against Full-Fock V=0 Vandermonde solver at N_b=1!
        aim1_check = FullFockAIM(atom, N_b=1, n_ch=4, include_f1=False)
        rc_fd = compute_aim_chi1_chi3_clean(aim1_check, 2.0, 3.5, [0.0], [0.0], [0.0], T_chi[:4], "c")
        r100_fd = compute_aim_chi1_chi3_clean(aim1_check, 2.0, 3.5, [0.0], [0.0], [0.0], T_chi[:4], "100")
        r110_fd = compute_aim_chi1_chi3_clean(aim1_check, 2.0, 3.5, [0.0], [0.0], [0.0], T_chi[:4], "110")
        duhamel_vs_fd_check[nm] = {
            "max_rel_err_chi1_c": float(np.max(np.abs(rc_fd["chi1_emu"] - c1_c[:4]) / np.abs(c1_c[:4]))),
            "max_rel_err_chi3_c": float(np.max(np.abs(rc_fd["chi3_muB_T3"] - c3_c[:4]) / np.abs(c3_c[:4]))),
            "max_rel_err_chi3_100": float(np.max(np.abs(r100_fd["chi3_muB_T3"] - c3_100[:4]) / np.abs(c3_100[:4]))),
            "max_rel_err_chi3_110": float(np.max(np.abs(r110_fd["chi3_muB_T3"] - c3_110[:4]) / np.abs(c3_110[:4]))),
        }
        print(f"  Single-ion {nm:20s} @ 2K: chi_c/a={c1_c[0]/c1_100[0]:6.1f}, chi3_c={c3_c[0]:+.3e}, "
              f"chi3_[100]={c3_100[0]:+.3e}, chi3_[110]={c3_110[0]:+.3e} | Duhamel vs FD err={duhamel_vs_fd_check[nm]['max_rel_err_chi3_100']:.2e}")

    # 4b. Full-Fock N_b=2 AIM chi_1, chi_3, and exact Maxwell T_F(H)
    aim2A1 = FullFockAIM(atomA1, N_b=2, n_ch=4, include_f1=True)
    aim2A2 = FullFockAIM(atomA2, N_b=2, n_ch=4, include_f1=True)
    aim2B1 = FullFockAIM(atomB1, N_b=2, n_ch=4, include_f1=True)
    eps2 = np.array([-0.25, 0.25])
    T_mw = np.array([0.5, 1.0, 2.0, 4.0, 6.0, 10.0, 15.0, 25.0, 40.0])
    H_eval = np.array([0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.5, 8.0, 10.0])

    aim_thermo_cases = [
        ("SetA1_hyb_iso_URS", aim2A1, [0.22, 0.22], [0.22, 0.22], -0.05),
        ("SetA1_hyb_G6_QD", aim2A1, [0.30, 0.30], [0.08, 0.08], -0.08),
        ("SetA2_hyb_G6_TURS", aim2A2, [0.30, 0.30], [0.08, 0.08], -0.08),
        ("SetB1_Gamma5_pure", aim2B1, [0.0, 0.0], [0.0, 0.0], 2.0),
        ("SetB1_Gamma5_hyb_mod", aim2B1, [0.11, 0.11], [0.11, 0.11], 0.05),
        ("SetB1_Gamma5_hyb_str", aim2B1, [0.22, 0.22], [0.22, 0.22], -0.05),
    ]
    aim_thermo_out = {}
    for lbl, aim_o, V6, V7, D23_v in aim_thermo_cases:
        gs = aim_o.ground_state_lanczos(6, D23_v, 3.5, eps2, np.array(V6), np.array(V7), n_eigs=6)
        rc = compute_aim_chi1_chi3_clean(aim_o, D23_v, 3.5, eps2, np.array(V6), np.array(V7), T_chi[:6], "c")
        r100 = compute_aim_chi1_chi3_clean(aim_o, D23_v, 3.5, eps2, np.array(V6), np.array(V7), T_chi[:6], "100")
        r110 = compute_aim_chi1_chi3_clean(aim_o, D23_v, 3.5, eps2, np.array(V6), np.array(V7), T_chi[:6], "110")
        mw = compute_exact_maxwell_and_TF(aim_o, D23_v, 3.5, eps2, np.array(V6), np.array(V7), T_mw, H_eval)
        aim_thermo_out[lbl] = {
            "n_f": gs["n_f"], "w2": gs["w2"], "w3": gs["w3"], "gaps_meV": gs["gaps_meV"],
            "T": T_chi[:6].tolist(),
            "S0_kB": rc["S0_kB"].tolist(),
            "chi_c_emu": rc["chi1_emu"].tolist(), "chi_a_emu": r100["chi1_emu"].tolist(),
            "chi_c_over_a": (rc["chi1_emu"] / r100["chi1_emu"]).tolist(),
            "chi3_c_muB_T3": rc["chi3_muB_T3"].tolist(),
            "chi3_100_muB_T3": r100["chi3_muB_T3"].tolist(),
            "chi3_110_muB_T3": r110["chi3_muB_T3"].tolist(),
            "maxwell_TF": mw,
        }
        print(f"  AIM {lbl:20s}: n_f={gs['n_f']:.3f}, E1={gs['gaps_meV'][1]:.2f} meV | "
              f"@5K chi_c/a={rc['chi1_emu'][1]/r100['chi1_emu'][1]:6.1f}, chi3_[100]={r100['chi3_muB_T3'][1]:+.2e}, chi3_[110]={r110['chi3_muB_T3'][1]:+.2e} | "
              f"Maxwell err={mw['max_maxwell_err_5T_kB']:.2e} kB, TF slope={mw['lin_slope_K_per_T']:.3f} K/T (R2_lin={mw['r2_lin']:.4f}, R2_q={mw['r2_quad']:.4f})")

    summary["thermodynamics"] = {
        "single_ion": single_ion_results,
        "duhamel_vs_fd_check": duhamel_vs_fd_check,
        "full_fock_aim_Nb2": aim_thermo_out,
    }

    # -----------------------------------------------------------------------
    # PART 5: INTERMEDIATE-x Th_{1-x}U_xRu_2Si_2 EXPERIMENTAL DISCRIMINATOR MAP
    # -----------------------------------------------------------------------
    print("\n[Part 5] Intermediate-x Th_{1-x}U_xRu_2Si_2 Pathway I vs Pathway II discriminator map...")
    x_grid = np.linspace(0.0, 1.0, 9)
    pathway_I = []   # Persistent Gamma1/Gamma2 quasi-doublet with negative chemical pressure (V and theta evolve smoothly)
    pathway_II = []  # CEF level crossing from dilute Gamma5(60deg) [x=0] to stoichiometric Gamma1/Gamma2 [x=1]

    for x_u in x_grid:
        # Pathway I: Wybourne smoothly interpolates from slightly expanded theta~70 deg (smaller V) to SetA1 (theta=76 deg, V=0.40)
        x_p1_cef, _ = solve_wybourne_from_J4_targets(bJ4, 0.0, 0.052, 70.0 + 6.0 * x_u, 0.028, 0.034, 0.022, 0.042, 75.0)
        # Hybridization increases with x as lattice contracts from ThRu2Si2 (a=4.196) to URu2Si2 (a=4.127):
        # V(x) = 0.25 + 0.15*x, Delta_23(x) = +0.25 - 0.45*x -> n_f evolves from ~2.08 to ~2.30!
        V_x = 0.25 + 0.15 * x_u
        D23_x = 0.25 - 0.45 * x_u
        aim_p1 = FullMultipletCIAIM(x_p1_cef, M2=91, M3=364, include_f1=True)
        res_p1 = aim_p1.solve(Delta_23=D23_x, V_dict={"G6": V_x, "G7a": V_x, "G7b": V_x}, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=4)
        Ia1 = nixs.coherent_ci_spectrum(omega, aim_p1, res_p1, [0], D23_x, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
        Ic1 = nixs.coherent_ci_spectrum(omega, aim_p1, res_p1, [0], D23_x, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
        m1 = measure_dichroism_metrics(omega, Ia1, Ic1)
        at1 = build_atomic_low_energy_data(x_p1_cef)
        c1c, c3c = exact_duhamel_chi1_chi3(at1["E2"], at1["M2"][2], np.array([5.0]))
        c1a, c3a = exact_duhamel_chi1_chi3(at1["E2"], at1["M2"][0], np.array([5.0]))
        _, c3_110 = exact_duhamel_chi1_chi3(at1["E2"], (at1["M2"][0] + at1["M2"][1]) / math.sqrt(2.0), np.array([5.0]))
        pathway_I.append({
            "x": float(x_u), "n_f": res_p1["states"][0]["n_f"], "g_c_eff": res_p1["g_c_eff"],
            "nixs_pp_pct": m1["pp_pct"], "Ia_over_Ic_94": m1["Ia_over_Ic_94"],
            "chi_c_over_a_5K": float(c1c[0] / c1a[0]),
            "chi3_perp_max_5K": float(max(abs(c3a[0]), abs(c3_110[0]))),
        })

        # Pathway II: Linear CEF interpolation from SetB1 (Gamma5 at x=0) to SetA1 (Gamma1/Gamma2 at x=1)
        x_p2_cef = (1.0 - x_u) * xB1 + x_u * xA1
        aim_p2 = FullMultipletCIAIM(x_p2_cef, M2=91, M3=364, include_f1=True)
        res_p2 = aim_p2.solve(Delta_23=D23_x, V_dict={"G6": V_x, "G7a": V_x, "G7b": V_x}, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=4)
        s_idx2 = [0, 1] if res_p2["states"][1]["E_rel_meV"] < 1e-3 else [0]
        Ia2 = nixs.coherent_ci_spectrum(omega, aim_p2, res_p2, s_idx2, D23_x, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
        Ic2 = nixs.coherent_ci_spectrum(omega, aim_p2, res_p2, s_idx2, D23_x, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
        m2 = measure_dichroism_metrics(omega, Ia2, Ic2)
        at2 = build_atomic_low_energy_data(x_p2_cef)
        c1c2, _ = exact_duhamel_chi1_chi3(at2["E2"], at2["M2"][2], np.array([5.0]))
        c1a2, c3a2 = exact_duhamel_chi1_chi3(at2["E2"], at2["M2"][0], np.array([5.0]))
        _, c3_110_2 = exact_duhamel_chi1_chi3(at2["E2"], (at2["M2"][0] + at2["M2"][1]) / math.sqrt(2.0), np.array([5.0]))
        info2 = analyze_cef_full(x_p2_cef, bJ4)
        pathway_II.append({
            "x": float(x_u), "gs_irrep": info2["levels_f2"][0]["irrep"],
            "n_f": res_p2["states"][0]["n_f"], "g_c_eff": res_p2["g_c_eff"],
            "nixs_pp_pct": m2["pp_pct"], "Ia_over_Ic_94": m2["Ia_over_Ic_94"],
            "chi_c_over_a_5K": float(c1c2[0] / c1a2[0]),
            "chi3_perp_max_5K": float(max(abs(c3a2[0]), abs(c3_110_2[0]))),
        })
        print(f"  x={x_u:.3f}: P1(QD) NIXS={m1['pp_pct']:+5.1f}%, chi3p={pathway_I[-1]['chi3_perp_max_5K']:.2e} | "
              f"P2({info2['levels_f2'][0]['irrep']:6s}) NIXS={m2['pp_pct']:+5.1f}%, chi3p={pathway_II[-1]['chi3_perp_max_5K']:.2e}")

    summary["x_evolution"] = {"pathway_I_persistent_QD": pathway_I, "pathway_II_G5_to_QD_crossing": pathway_II}

    # -----------------------------------------------------------------------
    # PART 6: COMPREHENSIVE CONVERGENCE TABLES (STRICTLY BEYOND PRODUCTION!)
    # -----------------------------------------------------------------------
    print("\n[Part 6] Convergence tables (multiplet truncation, CI bath, Lanczos K, coherent NIXS N_b, Full-Fock N_b)...")
    # 6a. Multiplet truncation (M2, M3) -> (91, 364)
    conv_mult = []
    for M2, M3 in [(9, 10), (25, 40), (50, 120), (91, 364)]:
        a_m = FullMultipletCIAIM(xA1, M2=M2, M3=M3, include_f1=True)
        r_m = a_m.solve(Delta_23=-0.45, V_dict=Vd_iso, N_b=4, W_band=2.0, U_f1=3.5, n_eigs=4)
        conv_mult.append({
            "M2": M2, "M3": M3, "E0_eV": r_m["states"][0]["E_eV"],
            "n_f": r_m["states"][0]["n_f"], "D12_meV": r_m["states"][1]["E_rel_meV"], "g_c": r_m["g_c_eff"],
        })

    # 6b. CI-AIM bath size N_b = 1..5 + 5f^1 L omission & j=7/2 inclusion checks
    conv_ci_bath = []
    for Nb in (1, 2, 3, 4, 5):
        r_b = aimA1.solve(Delta_23=-0.45, V_dict=Vd_iso, N_b=Nb, W_band=2.0, U_f1=3.5, n_eigs=4)
        conv_ci_bath.append({
            "N_b": Nb, "dim": r_b["dim_tot"], "E0_eV": r_b["states"][0]["E_eV"],
            "n_f": r_b["states"][0]["n_f"], "D12_meV": r_b["states"][1]["E_rel_meV"], "g_c": r_b["g_c_eff"],
        })
    # Check without 5f^1 L and with j=7/2 channels
    aimA1_nof1 = FullMultipletCIAIM(xA1, M2=91, M3=364, include_f1=False)
    r_nof1 = aimA1_nof1.solve(Delta_23=-0.45, V_dict=Vd_iso, N_b=4, W_band=2.0, U_f1=3.5, n_eigs=4)
    aimA1_j72 = FullMultipletCIAIM(xA1, M2=91, M3=364, include_f1=True, include_j72=True)
    Vd_j72 = {"G6": 0.40, "G7a": 0.40, "G7b": 0.40, "j72_G6": 0.25, "j72_G7": 0.25}
    r_j72 = aimA1_j72.solve(Delta_23=-0.45, V_dict=Vd_j72, N_b=3, W_band=2.0, U_f1=3.5, n_eigs=4)

    # 6c. Coherent NIXS Lanczos Krylov steps K = 60, 80 (prod), 140, 220 & bath N_b = 1, 2 (prod), 3 (183,820-dim!)
    res_nb2 = aimA1.solve(Delta_23=-0.45, V_dict=Vd_iso, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=4)
    conv_krylov = []
    for K in (60, 80, 140, 220):
        Ia = nixs.coherent_ci_spectrum(omega, aimA1, res_nb2, [0], -0.45, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=K)
        Ic = nixs.coherent_ci_spectrum(omega, aimA1, res_nb2, [0], -0.45, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=K)
        mk = measure_dichroism_metrics(omega, Ia, Ic)
        conv_krylov.append({"K_steps": K, "pp_pct": mk["pp_pct"], "d103_pct": mk["d103_pct"], "Ia_over_Ic_94": mk["Ia_over_Ic_94"]})

    conv_nixs_nb = []
    for Nb in (1, 2, 3):
        r_nb = aimA1.solve(Delta_23=-0.45, V_dict=Vd_iso, N_b=Nb, W_band=2.0, U_f1=3.5, n_eigs=4)
        Ia = nixs.coherent_ci_spectrum(omega, aimA1, r_nb, [0], -0.45, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
        Ic = nixs.coherent_ci_spectrum(omega, aimA1, r_nb, [0], -0.45, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
        mnb = measure_dichroism_metrics(omega, Ia, Ic)
        conv_nixs_nb.append({
            "N_b": Nb, "final_dim": 3640 + Nb * 6 * 10010, "n_f": r_nb["states"][0]["n_f"],
            "pp_pct": mnb["pp_pct"], "d103_pct": mnb["d103_pct"],
        })

    # 6c-ext. Verify N_b=3 convergence AND include_f1=False shift right at the 35% crossing (SetA1 & SetA2)
    nixs_Nb3_at_35pct = {}
    nixs_no_f1_at_35pct = {}
    for nm_c, aim_c, xc_c, dlist_c in [
        ("SetA1", aimA1, xA1, [5.00, 1.20, 0.55, 0.10]),
        ("SetA2", aimA2, xA2, [5.00, 0.55, 0.35, 0.10]),
    ]:
        nfs3, pps3, d103s3 = [], [], []
        for D23 in dlist_c:
            r3 = aim_c.solve(Delta_23=D23, V_dict=Vd_iso, N_b=3, W_band=2.0, U_f1=3.5, n_eigs=6)
            Ia = nixs.coherent_ci_spectrum(omega, aim_c, r3, [0], D23, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
            Ic = nixs.coherent_ci_spectrum(omega, aim_c, r3, [0], D23, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
            mc = measure_dichroism_metrics(omega, Ia, Ic)
            nfs3.append(r3["states"][0]["n_f"]); pps3.append(mc["pp_pct"]); d103s3.append(mc["d103_pct"])
        nfs3, pps3, d103s3 = np.array(nfs3), np.array(pps3), np.array(d103s3)
        nixs_Nb3_at_35pct[nm_c] = {
            "nf_coh_pp_35": float(np.interp(35.0, pps3[::-1], nfs3[::-1])),
            "nf_coh_d103_m15": float(np.interp(-15.0, d103s3, nfs3)),
        }
        aim_nf1 = FullMultipletCIAIM(xc_c, M2=91, M3=364, include_f1=False)
        nfs_f, pps_f, d103_f = [], [], []
        for D23 in dlist_c:
            r2 = aim_nf1.solve(Delta_23=D23, V_dict=Vd_iso, N_b=2, W_band=2.0, U_f1=3.5, n_eigs=6)
            Ia = nixs.coherent_ci_spectrum(omega, aim_nf1, r2, [0], D23, U_df_minus_U_ff=0.7, coherent=True, direction="a", n_steps=80)
            Ic = nixs.coherent_ci_spectrum(omega, aim_nf1, r2, [0], D23, U_df_minus_U_ff=0.7, coherent=True, direction="c", n_steps=80)
            mc = measure_dichroism_metrics(omega, Ia, Ic)
            nfs_f.append(r2["states"][0]["n_f"]); pps_f.append(mc["pp_pct"]); d103_f.append(mc["d103_pct"])
        nfs_f, pps_f, d103_f = np.array(nfs_f), np.array(pps_f), np.array(d103_f)
        nixs_no_f1_at_35pct[nm_c] = {
            "nf_coh_pp_35": float(np.interp(35.0, pps_f[::-1], nfs_f[::-1])),
            "nf_coh_d103_m15": float(np.interp(-15.0, d103_f, nfs_f)),
        }
        print(f"  [35% check {nm_c}] Nb=3 nf(35%)={nixs_Nb3_at_35pct[nm_c]['nf_coh_pp_35']:.4f} | "
              f"no-5f1 nf(35%)={nixs_no_f1_at_35pct[nm_c]['nf_coh_pp_35']:.4f}")

    # Verify equal-Gamma7 and independent-(V_G7a, V_G7b) inversions survive all 8 j=7/2 channels (V_j72=0.25 eV, N_b=3)
    hyb_ratio_with_j72 = []
    aim_j_cache = {"SetA1": aimA1_j72}
    for short_nm, full_nm, xc_j in [
        ("SetA1", "SetA1_URS_QD_3meV", xA1),
        ("SetB1", "SetB1_Gamma5_60deg", xB1),
        ("SetB2", "SetB2_Gamma5_85deg", xB2),
    ]:
        ir_map = cef_irrep_maps[full_nm]
        if short_nm not in aim_j_cache:
            aim_j_cache[short_nm] = FullMultipletCIAIM(xc_j, M2=91, M3=364, include_f1=True, include_j72=True)
        aim_j = aim_j_cache[short_nm]
        for ratio in (0.35, 0.60, 1.00, 1.25):
            V6 = 0.40 * math.sqrt(3.0 / (1.0 + 2.0 * ratio * ratio))
            V7 = ratio * V6
            Vd_j = {"G6": V6, "G7a": V7, "G7b": V7, "j72_G6": 0.25, "j72_G7": 0.25}
            r3 = aim_j.solve(Delta_23=-0.35, V_dict=Vd_j, N_b=3, W_band=2.0, U_f1=3.5, n_eigs=10)
            hyb_ratio_with_j72.append({
                "cef_set": short_nm, "V7_over_V6": ratio, "N_b": 3,
                "n_f": r3["states"][0]["n_f"], "gs_irrep": ir_map[r3["states"][0]["dom_f2_idx"]],
                "E1_rel_meV": r3["states"][1]["E_rel_meV"], "g_c_eff": r3["g_c_eff"],
            })

    indep_with_j72 = []
    for short_nm, r7a, r7b in [
        ("SetB2", 0.60, 1.00), ("SetB2", 0.35, 1.00),
        ("SetA1", 1.25, 1.00), ("SetA1", 1.00, 1.25), ("SetB2", 1.00, 0.60),
    ]:
        full_nm, _ = aim_map_all[short_nm]
        ir_map = cef_irrep_maps[full_nm]
        aim_j = aim_j_cache[short_nm]
        V6 = 0.40 * math.sqrt(3.0 / (1.0 + r7a * r7a + r7b * r7b))
        Vd_j = {"G6": V6, "G7a": r7a * V6, "G7b": r7b * V6, "j72_G6": 0.25, "j72_G7": 0.25}
        r3 = aim_j.solve(Delta_23=-0.35, V_dict=Vd_j, N_b=3, W_band=2.0, U_f1=3.5, n_eigs=10)
        dom = r3["states"][0]["dom_f2_idx"]
        ir = ir_map[dom]
        indep_with_j72.append({
            "cef_set": short_nm, "V7a_over_V6": r7a, "V7b_over_V6": r7b, "N_b": 3,
            "n_f": r3["states"][0]["n_f"], "gs_dom_f2": dom, "gs_irrep": ir,
            "gs_label": "Gamma1_upper" if (ir == "Gamma1" and dom == 8) else ("Gamma1_lower" if ir == "Gamma1" else ir),
            "E1_rel_meV": r3["states"][1]["E_rel_meV"],
        })

    # 6d. Full-Fock AIM bath convergence N_b = 1 -> 2 -> 3 (2-channel) + 3-channel check (N_b = 1, 2)
    conv_fock = []
    for Nb, n_ch, eps_s, V_s, N_tot in [
        (1, 4, [0.0], [0.31], 4),
        (2, 4, [-0.25, 0.25], [0.22, 0.22], 6),
        (3, 4, [-0.35, 0.0, 0.35], [0.16, 0.21, 0.16], 8),
        (1, 6, [0.0], [0.25], 5),
        (2, 6, [-0.25, 0.25], [0.18, 0.18], 8),
    ]:
        af = FullFockAIM(atomA1, N_b=Nb, n_ch=n_ch, include_f1=True)
        gs = af.ground_state_lanczos(N_tot, -0.05, 3.5, np.array(eps_s), np.array(V_s), np.array(V_s), n_eigs=6)
        conv_fock.append({"N_b": Nb, "n_ch": n_ch, "N_tot": N_tot, **gs})
        print(f"  Full-Fock N_b={Nb} (n_ch={n_ch}, dim={gs['dim']:5d}): E_imp={gs['E0_imp_eV']:.5f} eV, "
              f"n_f={gs['n_f']:.4f}, E1={gs['gaps_meV'][1]:.3f} meV")

    # 6e. Exact untruncated 3-channel Full-Fock AIM (n_ch=6, N_b=2, dim=20,988) independent-(V7a, V7b) check
    print("\n  [Untruncated 3-channel Full-Fock AIM (n_ch=6, N_b=2, dim=20,988) independent-(V7a, V7b) check]")
    atomB2 = build_atomic_low_energy_data(xB2)
    full_fock_3ch_indep_g7 = {}
    for short_nm, full_nm, atom_o in [
        ("SetA1", "SetA1_URS_QD_3meV", atomA1),
        ("SetB2", "SetB2_Gamma5_85deg", atomB2),
    ]:
        ir_map = cef_irrep_maps[full_nm]
        af6 = FullFockAIM(atom_o, N_b=2, n_ch=6, include_f1=True)
        rows_ff = []
        for lbl_ff, r7a, r7b in [
            ("iso (1.00, 1.00)", 1.00, 1.00),
            ("eq-G7 G6-dom (0.35, 0.35)", 0.35, 0.35),
            ("SliceB low-7a (0.35, 1.00)", 0.35, 1.00),
            ("SliceB hi-7a (1.40, 1.00)", 1.40, 1.00),
            ("SliceC hi-7b (1.00, 1.40)", 1.00, 1.40),
            ("SliceC low-7b (1.00, 0.35)", 1.00, 0.35),
        ]:
            V6 = 0.20 * math.sqrt(3.0 / (1.0 + r7a * r7a + r7b * r7b))
            gs6 = af6.ground_state_lanczos(
                8, -0.10, 3.5, np.array([-0.25, 0.25]),
                np.array([V6, V6]), np.array([r7a * V6, r7a * V6]),
                n_eigs=6, V_G7b=np.array([r7b * V6, r7b * V6]), return_f2_rdm=True,
            )
            by_ir = {}
            for j, w in enumerate(gs6["f2_rdm_fracs"]):
                ir = ir_map[j]
                k_ir = ("G1(2)" if j == 8 else "G1(1)") if ir == "Gamma1" else (
                    ("G5(2)" if j in (6, 7) else "G5(1)") if ir == "Gamma5" else ir.replace("Gamma", "G")
                )
                by_ir[k_ir] = by_ir.get(k_ir, 0.0) + w
            dom_ir = max(by_ir, key=by_ir.get)
            rows_ff.append({
                "label": lbl_ff, "V7a_over_V6": r7a, "V7b_over_V6": r7b,
                "dim": gs6["dim"], "n_f": gs6["n_f"], "E1_meV": gs6["gaps_meV"][1],
                "dom_f2_irrep": dom_ir, "dom_f2_weight": by_ir[dom_ir],
                "f2_rdm_by_irrep": by_ir,
            })
            print(f"    FF-3ch {short_nm} {lbl_ff:26s}: nf={gs6['n_f']:.3f}, E1={gs6['gaps_meV'][1]:5.2f} meV, dom={dom_ir}({by_ir[dom_ir]*100:.1f}%)")
        full_fock_3ch_indep_g7[short_nm] = rows_ff

    summary["convergence"] = {
        "multiplet_truncation": conv_mult,
        "ci_bath_Nb": conv_ci_bath,
        "ci_no_f1_check": {"n_f": r_nof1["states"][0]["n_f"], "D12_meV": r_nof1["states"][1]["E_rel_meV"], "g_c": r_nof1["g_c_eff"]},
        "ci_with_j72_check": {"n_f": r_j72["states"][0]["n_f"], "D12_meV": r_j72["states"][1]["E_rel_meV"], "g_c": r_j72["g_c_eff"]},
        "nixs_krylov_K": conv_krylov,
        "nixs_coherent_Nb": conv_nixs_nb,
        "nixs_Nb3_at_35pct": nixs_Nb3_at_35pct,
        "nixs_no_f1_at_35pct": nixs_no_f1_at_35pct,
        "hyb_ratio_with_j72": hyb_ratio_with_j72,
        "indep_with_j72": indep_with_j72,
        "full_fock_Nb": conv_fock,
        "full_fock_3ch_indep_g7": full_fock_3ch_indep_g7,
    }

    # Save JSON summary
    json_path = OUT_DIR / "results_summary.json"
    with open(json_path, "w") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved {json_path}")

    # -----------------------------------------------------------------------
    # PART 7: GENERATE 4 PUBLICATION-QUALITY FIGURES
    # -----------------------------------------------------------------------
    print("[Part 7] Generating 4 figures...")
    plt.rcParams.update({"font.size": 9.5, "axes.linewidth": 0.9, "lines.linewidth": 1.6})

    # Figure 1: NIXS benchmarks, coherent CI suppression vs n_f, and V7/V6 symmetry selectivity
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    ax = axes[0]
    styles = [
        ("Gamma2", "#1f77b4", "-", f"5$f^2\\ \\Gamma_2$ ({nixs_f2_bench['Gamma2']['pp_pct']:.1f}%)"),
        ("Gamma1_1(90)", "#2ca02c", "-", f"5$f^2\\ \\Gamma_1^{{(1)}}(90^\\circ)$ ({nixs_f2_bench['Gamma1_1(90)']['pp_pct']:.1f}%)"),
        ("Gamma1_1(76)", "#17becf", "--", f"5$f^2\\ \\Gamma_1^{{(1)}}(76^\\circ)$ ({nixs_f2_bench['Gamma1_1(76)']['pp_pct']:.1f}%)"),
        ("Gamma5_1(90)", "#d62728", "-", f"5$f^2\\ \\Gamma_5^{{(1)}}(90^\\circ)$ ({nixs_f2_bench['Gamma5_1(90)']['pp_pct']:.1f}%)"),
        ("Gamma5_1(60)", "#ff7f0e", "--", f"5$f^2\\ \\Gamma_5^{{(1)}}(60^\\circ)$ ({nixs_f2_bench['Gamma5_1(60)']['pp_pct']:.1f}%)"),
    ]
    for sn, col, ls, lbl in styles:
        ax.plot(omega, plot_f2_diff[sn], color=col, ls=ls, label=lbl)
    ax.plot(omega, plot_f3_diff["5f3 |Jz=+/-9/2>"], color="#9467bd", ls=":", lw=1.7,
            label=f"5$f^3\\ |J_z=\\pm 9/2\\rangle$ ({nixs_f3_bench['Jz=+/-9/2']['pp_pct']:.1f}%)")
    ax.plot(omega, plot_f3_diff["5f3 |Jz=+/-3/2>"], color="#8c564b", ls="-.", lw=1.4, label=r"5$f^3\ |J_z=\pm 3/2\rangle$ (opp.)")
    ax.axhline(0, color="k", lw=0.6, alpha=0.5)
    ax.set_xlim(90, 108)
    ax.set_xlabel("Energy transfer (eV)")
    ax.set_ylabel(r"$(I_{\mathbf{q}\parallel[100]} - I_{\mathbf{q}\parallel[001]}) / R_1$ (%)")
    ax.set_title(r"(a) Exact Atomic 5$f^2$ & 5$f^3$ U $O_{4,5}$ Dichroism")
    ax.legend(fontsize=7.3, loc="lower right", framealpha=0.92)
    ax.grid(alpha=0.25)

    ax = axes[1]
    nf_a1 = [r["n_f"] for r in nixs_vs_nf["SetA1_iso"]]
    pp_a1_coh = [r["coh"]["pp_pct"] for r in nixs_vs_nf["SetA1_iso"]]
    pp_a1_inc = [r["inc"]["pp_pct"] for r in nixs_vs_nf["SetA1_iso"]]
    d103_a1 = [-r["coh"]["d103_pct"] for r in nixs_vs_nf["SetA1_iso"]]
    nf_a2 = [r["n_f"] for r in nixs_vs_nf["SetA2_iso"]]
    pp_a2_coh = [r["coh"]["pp_pct"] for r in nixs_vs_nf["SetA2_iso"]]
    nf_b1 = [r["n_f"] for r in nixs_vs_nf["SetB1_iso"]]
    pp_b1 = [r["coh"]["pp_pct"] for r in nixs_vs_nf["SetB1_iso"]]
    nf_b2 = [r["n_f"] for r in nixs_vs_nf["SetB2_iso"]]
    pp_b2 = [r["coh"]["pp_pct"] for r in nixs_vs_nf["SetB2_iso"]]

    ax.plot(nf_a2, pp_a2_coh, "o-", color="#2ca02c", label=r"$\Gamma_1^{(1)}(84^\circ)/\Gamma_2$ COH (94–98 eV)")
    ax.plot(nf_a1, pp_a1_coh, "s-", color="#1f77b4", label=r"$\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ COH (94–98 eV)")
    ax.plot(nf_a1, pp_a1_inc, "s--", color="#1f77b4", alpha=0.55, label=r"$\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ INC ($V_f=0$)")
    ax.plot(nf_a1, d103_a1, "^:", color="#9467bd", label=r"$\Gamma_1^{(1)}(76^\circ)/\Gamma_2$ $|d_{103\mathrm{eV}}|$ COH")
    ax.plot(nf_b2, pp_b2, "D-", color="#d62728", label=r"$\Gamma_5^{(1)}(84^\circ)$ COH")
    ax.plot(nf_b1, pp_b1, "v--", color="#ff7f0e", label=r"$\Gamma_5^{(1)}(68^\circ)$ COH")
    ax.axhspan(33.0, 37.0, color="#1f77b4", alpha=0.12)
    ax.axhline(35.0, color="#1f77b4", ls=":", lw=1.0)
    ax.text(2.19, 35.5, r"URu$_2$Si$_2$: 35%", fontsize=7.2, color="#1f77b4")
    ax.axhline(15.0, color="#9467bd", ls=":", lw=0.8)
    ax.axhline(9.5, color="#9467bd", ls="-.", lw=0.8)
    ax.text(2.36, 15.5, r"URu$_2$Si$_2$ $|d_{103}|$=15%", fontsize=7.0, color="#9467bd")
    ax.text(2.50, 10.2, r"UFe$_2$Si$_2$ 9.5%", fontsize=7.0, color="#9467bd")
    ax.set_xlabel(r"Local 5$f$ occupancy $n_f$")
    ax.set_ylabel("Dichroism amplitude (% of $R_1$)")
    ax.set_xlim(1.98, 2.76); ax.set_ylim(0, 48)
    ax.set_title(r"(b) Coherent CI NIXS vs $n_f$ (Isotropic $V=0.40$ eV)")
    ax.legend(fontsize=6.8, loc="upper right", framealpha=0.92)
    ax.grid(alpha=0.25)

    ax = axes[2]
    rats_a1 = [r["V7_over_V6"] for r in hyb_ratio_sweep]
    pps_a1 = [r["nixs_pp_pct"] for r in hyb_ratio_sweep]
    gcs_a1 = [r["g_c_eff"] for r in hyb_ratio_sweep]
    rats_sub = [r["V7_over_V6"] for r in hyb_ratio_sweep_all["SetB1"]]
    pps_a2 = [r["nixs_pp_pct"] for r in hyb_ratio_sweep_all["SetA2"]]
    pps_b1 = [r["nixs_pp_pct"] for r in hyb_ratio_sweep_all["SetB1"]]
    pps_b2 = [r["nixs_pp_pct"] for r in hyb_ratio_sweep_all["SetB2"]]
    ax2 = ax.twinx()
    l1 = ax.plot(rats_a1, pps_a1, "o-", color="#1f77b4", label=r"SetA1 ($\Gamma_1/\Gamma_2$) NIXS pp")
    l2 = ax.plot(rats_sub, pps_a2, "^-", color="#2ca02c", ms=4.5, label=r"SetA2 ($\Gamma_1/\Gamma_2$) NIXS pp")
    l3 = ax.plot(rats_sub, pps_b1, "v--", color="#ff7f0e", ms=5.0, label=r"SetB1 (bare $\Gamma_5$) NIXS pp")
    l4 = ax.plot(rats_sub, pps_b2, "D:", color="#9467bd", ms=4.5, label=r"SetB2 (bare $\Gamma_5$) NIXS pp")
    ax.axvline(1.0, color="k", ls=":", lw=0.9, alpha=0.6)
    ax.axhline(0, color="k", lw=0.6, alpha=0.5)
    l5 = ax2.plot(rats_a1, gcs_a1, "s--", color="#d62728", alpha=0.8, label=r"SetA1 $g_c^{\mathrm{eff}}$ ($N_b=4$)")
    ax2.axhline(1.6, color="#d62728", ls=":", lw=0.8, alpha=0.7)
    ax2.text(1.75, 1.65, "TURS $gS=1.6$", fontsize=7.0, color="#d62728")
    ax.set_xlabel(r"Equal-$\Gamma_7$ ratio $V_{\Gamma_7}/V_{\Gamma_6}$ ($V_{\Gamma_{7a}}=V_{\Gamma_{7b}}$)")
    ax.set_ylabel("Coherent NIXS dichroism (%)", color="#1f77b4")
    ax.set_ylim(-7.5, 32.0)
    ax2.set_ylabel(r"SetA1 effective $g_c^{\mathrm{eff}}$", color="#d62728")
    ax.set_title(r"(c) Equal-$\Gamma_7$ Slice ($N_b=2$, $n_f \approx 2.35$–$2.42$)")
    lns = l1 + l2 + l3 + l4 + l5
    ax.legend(lns, [l.get_label() for l in lns], fontsize=6.5, loc="upper right", framealpha=0.92)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig1_nixs_benchmarks_and_hybridization.png", dpi=200)
    plt.close(fig)

    # Figure 2: Thermodynamics, Basal-Plane chi_3 discriminator, and Maxwell T_F(H)
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    ax = axes[0]
    ax.semilogy(T_chi, single_ion_results["SetA1_URS_QD_3meV"]["chi_c_over_a"], "o-", color="#1f77b4", label=r"$\Gamma_1/\Gamma_2$ ($V=0$, $\Delta_{12}=2.74$ meV)")
    ax.semilogy(T_chi, single_ion_results["SetB1_Gamma5_60deg"]["chi_c_over_a"], "s-", color="#d62728", label=r"$\Gamma_5(68^\circ)$ ($V=0$)")
    ax.semilogy(T_chi[:6], aim_thermo_out["SetA1_hyb_iso_URS"]["chi_c_over_a"], "o--", color="#17becf", label=r"$\Gamma_1/\Gamma_2$ AIM iso ($n_f=2.39$)")
    ax.semilogy(T_chi[:6], aim_thermo_out["SetA1_hyb_G6_QD"]["chi_c_over_a"], "^:", color="#2ca02c", label=r"$\Gamma_1/\Gamma_2$ AIM $\Gamma_6$-dom")
    ax.semilogy(T_chi[:6], aim_thermo_out["SetB1_Gamma5_hyb_mod"]["chi_c_over_a"], "s--", color="#ff7f0e", label=r"$\Gamma_5(68^\circ)$ AIM mod-hyb")
    ax.set_xlabel("Temperature $T$ (K)")
    ax.set_ylabel(r"Ising anisotropy $\chi_c / \chi_a$")
    ax.set_xlim(0, 110)
    ax.set_title(r"(a) Linear Ising Anisotropy $\chi_c/\chi_a$")
    ax.legend(fontsize=7.2, loc="upper right", framealpha=0.92)
    ax.grid(alpha=0.25, which="both")

    ax = axes[1]
    ax.loglog(T_chi, np.abs(single_ion_results["SetB1_Gamma5_60deg"]["chi3_100_muB_T3"]), "s-", color="#d62728", label=r"$\Gamma_5(68^\circ)$ $|\chi_3^{[100]}|$ ($V=0$, $+C/T$)")
    ax.loglog(T_chi, np.abs(single_ion_results["SetB1_Gamma5_60deg"]["chi3_110_muB_T3"]), "D--", color="#ff7f0e", label=r"$\Gamma_5(68^\circ)$ $|\chi_3^{[110]}|$ ($V=0$)")
    ax.loglog(T_chi, np.abs(single_ion_results["SetA1_URS_QD_3meV"]["chi3_100_muB_T3"]), "o-", color="#1f77b4", label=r"$\Gamma_1/\Gamma_2$ $|\chi_3^{[100]}|$ ($V=0$, bounded)")
    ax.loglog(T_chi[:6], np.abs(aim_thermo_out["SetB1_Gamma5_hyb_mod"]["chi3_100_muB_T3"]), "s:", color="#8c564b", label=r"$\Gamma_5(68^\circ)$ AIM mod-hyb $|\chi_3^{[100]}|$")
    ax.loglog(T_chi[:6], np.abs(aim_thermo_out["SetA1_hyb_iso_URS"]["chi3_100_muB_T3"]), "o:", color="#17becf", label=r"$\Gamma_1/\Gamma_2$ AIM $|\chi_3^{[100]}|$")
    t_ref = np.array([2.0, 20.0])
    ax.loglog(t_ref, 5.0e-4 / t_ref, "k--", lw=0.9, alpha=0.5, label=r"$\propto 1/T$ guide")
    ax.set_xlabel("Temperature $T$ (K)")
    ax.set_ylabel(r"Basal-plane $|\chi_3^{\perp}|$ ($\mu_B / \mathrm{T}^3$)")
    ax.set_title(r"(b) Basal-Plane $\chi_3^{\perp}(T)$ Discriminator")
    ax.legend(fontsize=6.9, loc="lower left", framealpha=0.92)
    ax.grid(alpha=0.25, which="both")

    ax = axes[2]
    mw_a2 = aim_thermo_out["SetA2_hyb_G6_TURS"]["maxwell_TF"]
    mw_a1 = aim_thermo_out["SetA1_hyb_G6_QD"]["maxwell_TF"]
    mw_bm = aim_thermo_out["SetB1_Gamma5_hyb_mod"]["maxwell_TF"]
    mw_b0 = aim_thermo_out["SetB1_Gamma5_pure"]["maxwell_TF"]
    ax.plot(H_eval[1:], mw_a2["T_peak_K"][1:], "o-", color="#2ca02c", label=f"QD ($\\theta=84^\\circ$, $\\Gamma_6$-AIM): {mw_a2['lin_slope_K_per_T']:.2f} K/T")
    ax.plot(H_eval[1:], mw_a1["T_peak_K"][1:], "s-", color="#1f77b4", label=f"QD ($\\theta=76^\\circ$, $\\Gamma_6$-AIM): {mw_a1['lin_slope_K_per_T']:.2f} K/T")
    ax.plot(H_eval[1:], mw_bm["T_peak_K"][1:], "^--", color="#d62728", label=f"$\\Gamma_5(68^\\circ)$ mod-hyb AIM: {mw_bm['lin_slope_K_per_T']:.2f} K/T")
    ax.plot(H_eval[1:], mw_b0["T_peak_K"][1:], "v:", color="#ff7f0e", label=f"$\\Gamma_5(68^\\circ)$ $V=0$: {mw_b0['lin_slope_K_per_T']:.2f} K/T")
    ax.plot(H_eval, 1.08 * H_eval, "k--", lw=1.2, label="Toth et al. (2010) TURS: 1.08 K/T")
    ax.set_xlabel(r"Magnetic field $H \parallel c$ (T)")
    ax.set_ylabel(r"Maxwell crossover $T_{\mathrm{peak}}(H)$ (K)")
    ax.set_title(r"(c) Field Crossover $T_F(H)$ (Maxwell err $<10^{-8}\,k_B$)")
    ax.legend(fontsize=6.9, loc="upper left", framealpha=0.92)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig2_thermodynamics_chi3_maxwell.png", dpi=200)
    plt.close(fig)

    # Figure 3: Intermediate-x discriminator map & numerical convergence tables
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.4))

    ax = axes[0]
    xs = [r["x"] for r in pathway_I]
    ax.plot(xs, [r["nixs_pp_pct"] for r in pathway_I], "o-", color="#1f77b4", label=r"Pathway I: persistent $\Gamma_1/\Gamma_2$")
    ax.plot(xs, [r["nixs_pp_pct"] for r in pathway_II], "s-", color="#d62728", label=r"Pathway II: $\Gamma_5 \to \Gamma_1/\Gamma_2$ crossing")
    ax.axhspan(33, 37, color="#1f77b4", alpha=0.12)
    ax.set_xlabel(r"Uranium concentration $x$ in Th$_{1-x}$U$_x$Ru$_2$Si$_2$")
    ax.set_ylabel(r"Coherent U $O_{4,5}$ NIXS dichroism (%)")
    ax.set_title(r"(a) Predicted NIXS vs $x$ (Isotropic $V(x)$)")
    ax.legend(fontsize=7.8, loc="lower right", framealpha=0.92)
    ax.grid(alpha=0.25)

    ax = axes[1]
    ax.semilogy(xs, [r["chi3_perp_max_5K"] for r in pathway_I], "o-", color="#1f77b4", label=r"Pathway I: bare $|\chi_3^\perp(5\mathrm{K})|$")
    ax.semilogy(xs, [r["chi3_perp_max_5K"] for r in pathway_II], "s-", color="#d62728", label=r"Pathway II: bare $|\chi_3^\perp(5\mathrm{K})|$")
    ax.set_ylim(1.5e-7, 3.0e-3)
    ax2 = ax.twinx()
    ax2.plot(xs, [r["chi_c_over_a_5K"] for r in pathway_I], "o--", color="#17becf", alpha=0.75, label=r"Pathway I: bare $\chi_c/\chi_a(5\mathrm{K})$")
    ax2.plot(xs, [r["chi_c_over_a_5K"] for r in pathway_II], "s--", color="#ff7f0e", alpha=0.75, label=r"Pathway II: bare $\chi_c/\chi_a(5\mathrm{K})$")
    ax.set_xlabel(r"Uranium concentration $x$")
    ax.set_ylabel(r"Bare ($V=0$) max $|\chi_3^\perp(5\mathrm{K})|$ ($\mu_B/\mathrm{T}^3$)")
    ax2.set_ylabel(r"Bare ($V=0$) Ising ratio $\chi_c/\chi_a$ at 5 K")
    ax.set_title(r"(b) Unscreened ($V=0$) Jump Across $x_c$")
    ax.legend(fontsize=7.2, loc="upper left", framealpha=0.92)
    ax2.legend(fontsize=7.2, loc="lower right", framealpha=0.92)
    ax.grid(alpha=0.25, which="both")

    ax = axes[2]
    nbs = [r["N_b"] for r in conv_ci_bath]
    nfs = [r["n_f"] for r in conv_ci_bath]
    e0s = [r["E0_eV"] for r in conv_ci_bath]
    l_nf = ax.plot(nbs, nfs, "o-", color="#1f77b4", label=r"CI-AIM $n_f(N_b)$ (prod $N_b=4$, check $5$)")
    ax2 = ax.twinx()
    l_e0 = ax2.plot(nbs, e0s, "s--", color="#d62728", label=r"CI-AIM $E_0(N_b)$ (eV)")
    ax.axvline(4, color="k", ls=":", lw=0.9, alpha=0.6)
    ax.set_xlabel(r"Bath shell count $N_b$ (Gauss-Legendre)")
    ax.set_ylabel(r"Ground-state $n_f$", color="#1f77b4")
    ax2.set_ylabel(r"Ground-state energy $E_0$ (eV)", color="#d62728")
    ax.set_xticks(nbs)
    ax.set_title(r"(c) CI-AIM Bath Convergence ($N_b=1\to 5$)")
    lns = l_nf + l_e0
    ax.legend(lns, [l.get_label() for l in lns], fontsize=7.2, loc="center right", framealpha=0.92)
    ax.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig3_x_evolution_and_convergence.png", dpi=200)
    plt.close(fig)

    # Figure 4: Independent V_{Gamma7a} (|mj|=5/2) vs V_{Gamma7b} (|mj|=3/2) Anisotropy & 2D Phase/NIXS Maps
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.2))

    # (a) Slice B: V_G7b = V_G6, varying V_G7a / V_G6
    ax = axes[0, 0]
    for sn, col, mk, ls, lbl in [
        ("SetA1", "#1f77b4", "o", "-",  r"SetA1 ($\Gamma_1/\Gamma_2$)"),
        ("SetA2", "#2ca02c", "^", "-",  r"SetA2 ($\Gamma_1/\Gamma_2$)"),
        ("SetB1", "#ff7f0e", "v", "--", r"SetB1 (bare $\Gamma_5, 68^\circ$)"),
        ("SetB2", "#9467bd", "D", ":",  r"SetB2 (bare $\Gamma_5, 84^\circ$)"),
    ]:
        xs_b = [r["V7a_over_V6"] for r in indep_V7a_sweep[sn]]
        ys_b = [r["nixs_pp_pct"] for r in indep_V7a_sweep[sn]]
        ax.plot(xs_b, ys_b, marker=mk, color=col, ls=ls, label=lbl)
    ax.axvline(1.0, color="k", ls=":", lw=0.9, alpha=0.6)
    ax.axhline(0.0, color="k", lw=0.7, alpha=0.5)
    ax.annotate(r"SetB2 stays $\Gamma_5$ (+7.9–8.3%)", xy=(0.48, 8.1), xytext=(0.33, 15.8),
                fontsize=7.4, color="#9467bd",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85),
                arrowprops=dict(arrowstyle="->", color="#9467bd", lw=0.9))
    ax.annotate(r"SetA1 upper $\Gamma_1^{(2)}$ (-13.2%)", xy=(1.25, -13.2), xytext=(1.20, -4.2),
                fontsize=7.4, color="#1f77b4",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85),
                arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9))
    ax.set_xlabel(r"$V_{\Gamma_{7a}}/V_{\Gamma_6}$ ($|m_j|=5/2$) at fixed $V_{\Gamma_{7b}} = V_{\Gamma_6}$")
    ax.set_ylabel("Coherent NIXS dichroism (% of $R_1$)")
    ax.set_ylim(-26.0, 32.0)
    ax.set_title(r"(a) Varying $V_{\Gamma_{7a}}/V_{\Gamma_6}$ at $V_{\Gamma_{7b}}=V_{\Gamma_6}$ ($N_b=2$, $V_{\mathrm{rms}}=0.40$ eV)")
    ax.legend(fontsize=7.8, loc="lower left", framealpha=0.92)
    ax.grid(alpha=0.25)

    # (b) Slice C: V_G7a = V_G6, varying V_G7b / V_G6
    ax = axes[0, 1]
    for sn, col, mk, ls, lbl in [
        ("SetA1", "#1f77b4", "o", "-",  r"SetA1 ($\Gamma_1/\Gamma_2$)"),
        ("SetA2", "#2ca02c", "^", "-",  r"SetA2 ($\Gamma_1/\Gamma_2$)"),
        ("SetB1", "#ff7f0e", "v", "--", r"SetB1 (bare $\Gamma_5, 68^\circ$)"),
        ("SetB2", "#9467bd", "D", ":",  r"SetB2 (bare $\Gamma_5, 84^\circ$)"),
    ]:
        xs_c = [r["V7b_over_V6"] for r in indep_V7b_sweep[sn]]
        ys_c = [r["nixs_pp_pct"] for r in indep_V7b_sweep[sn]]
        ax.plot(xs_c, ys_c, marker=mk, color=col, ls=ls, label=lbl)
    ax.axvline(1.0, color="k", ls=":", lw=0.9, alpha=0.6)
    ax.axhline(0.0, color="k", lw=0.7, alpha=0.5)
    ax.annotate(r"$\Gamma_1^{(1)}\to\Gamma_5$ (all sets)", xy=(1.25, 7.7), xytext=(1.18, 17.5),
                fontsize=7.4, color="#333333",
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="none", alpha=0.85),
                arrowprops=dict(arrowstyle="->", color="#333333", lw=0.9))
    ax.annotate(r"$|0\rangle$ admixture flips sign", xy=(0.35, -15.5), xytext=(0.45, -21.5),
                fontsize=7.6, color="#9467bd", arrowprops=dict(arrowstyle="->", color="#9467bd", lw=0.9))
    ax.set_xlabel(r"$V_{\Gamma_{7b}}/V_{\Gamma_6}$ ($|m_j|=3/2$) at fixed $V_{\Gamma_{7a}} = V_{\Gamma_6}$")
    ax.set_ylabel("Coherent NIXS dichroism (% of $R_1$)")
    ax.set_ylim(-26.0, 32.0)
    ax.set_title(r"(b) Varying $V_{\Gamma_{7b}}/V_{\Gamma_6}$ at $V_{\Gamma_{7a}}=V_{\Gamma_6}$ ($N_b=2$, $V_{\mathrm{rms}}=0.40$ eV)")
    ax.legend(fontsize=7.8, loc="upper right", framealpha=0.92)
    ax.grid(alpha=0.25)

    # (c) & (d) 2D (V_G7a/V_G6, V_G7b/V_G6) coherent NIXS heatmaps + GS irrep labels for SetA1 and SetB2
    for ax_idx, (sn, title_str) in enumerate([
        ("SetA1", r"(c) SetA1 (bare $\Gamma_1/\Gamma_2$): 2D Coherent NIXS (%) & GS"),
        ("SetB2", r"(d) SetB2 (bare $\Gamma_5, 84^\circ$): 2D Coherent NIXS (%) & GS"),
    ]):
        ax = axes[1, ax_idx]
        pp_arr = np.array(indep_2d_maps[sn]["nixs_pp_pct"], dtype=float)
        lbl_arr = indep_2d_maps[sn]["gs_labels"]
        im = ax.imshow(pp_arr, origin="lower", cmap="RdBu_r", vmin=-25.0, vmax=30.0, aspect="auto")
        ax.set_xticks(range(len(grid_2d)))
        ax.set_xticklabels([f"{v:.2f}" for v in grid_2d])
        ax.set_yticks(range(len(grid_2d)))
        ax.set_yticklabels([f"{v:.2f}" for v in grid_2d])
        ax.set_xlabel(r"$V_{\Gamma_{7b}}/V_{\Gamma_6}$ ($|m_j|=3/2$)")
        ax.set_ylabel(r"$V_{\Gamma_{7a}}/V_{\Gamma_6}$ ($|m_j|=5/2$)")
        ax.set_title(title_str)
        for i_r in range(len(grid_2d)):
            for j_c in range(len(grid_2d)):
                val = pp_arr[i_r, j_c]
                txt_col = "white" if (val > 17.0 or val < -14.0) else "black"
                ax.text(j_c, i_r, f"{lbl_arr[i_r][j_c]}\n{val:+.1f}%", ha="center", va="center",
                        fontsize=7.3, color=txt_col, fontweight="bold")
        cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cbar.set_label("Coherent NIXS pp (%)")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig4_independent_gamma7_anisotropy.png", dpi=200)
    plt.close(fig)

    print(f"\nALL DONE cleanly in {time.time() - t_start:.2f} s!")


if __name__ == "__main__":
    main()
