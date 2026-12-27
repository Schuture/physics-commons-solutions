#!/usr/bin/env python3
"""
Complete, self-contained verification and numerical impact study for PC-015083:
"Sudakov matching for forward dihadrons in proton-nucleus collisions".

Reproduces every analytical identity, finite-N_c and large-N_c color-matrix result,
new operator discovery, saturation-regime 3-coordinate term, MV-model lattice evaluation
with convergence tables, and quantitative comparison against the scalar Sudakov CSS
prescription of arXiv:2512.21466 (Caucal et al., PLB 879, 2026).

Usage (from the submission directory):
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
        python3 compute_pc015083.py

Outputs JSON data files into data/.
"""

import json
import math
import os
import time
from fractions import Fraction

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.linalg import expm
from scipy.special import j0, jn_zeros

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)

B0 = 2.0 * math.exp(-0.5772156649015329)  # c_0 = 2 e^{-gamma_E}


# =============================================================================
# 1. SU(N_c) utilities
# =============================================================================

def su_n_generators(Nc: int) -> np.ndarray:
    """Fundamental SU(N_c) generators normalized as Tr(t^a t^b) = (1/2) delta^{ab}."""
    gens = []
    for i in range(Nc):
        for j in range(i + 1, Nc):
            m = np.zeros((Nc, Nc), dtype=np.complex128)
            m[i, j] = 0.5
            m[j, i] = 0.5
            gens.append(m)
    for i in range(Nc):
        for j in range(i + 1, Nc):
            m = np.zeros((Nc, Nc), dtype=np.complex128)
            m[i, j] = -0.5j
            m[j, i] = 0.5j
            gens.append(m)
    for k in range(1, Nc):
        m = np.zeros((Nc, Nc), dtype=np.complex128)
        for i in range(k):
            m[i, i] = 1.0
        m[k, k] = -float(k)
        m *= 1.0 / math.sqrt(2.0 * k * (k + 1.0))
        gens.append(m)
    t = np.array(gens)
    # Check normalization
    gram = np.einsum("aij,bji->ab", t, t)
    assert np.allclose(gram, 0.5 * np.eye(Nc * Nc - 1), atol=1e-14)
    return t


def rand_sun(rng: np.random.Generator, t: np.ndarray, scale: float = 1.3) -> np.ndarray:
    c = rng.normal(scale=scale, size=len(t))
    return expm(1j * np.einsum("a,aij->ij", c, t))


def rand_field(rng: np.random.Generator, t: np.ndarray) -> np.ndarray:
    c = rng.normal(scale=1.0, size=len(t))
    return np.einsum("a,aij->ij", c, t)


def batch_expm_hermitian(H: np.ndarray) -> np.ndarray:
    w, v = np.linalg.eigh(H)
    return (v * np.exp(1j * w)[..., None, :]) @ np.swapaxes(v.conj(), -1, -2)


# =============================================================================
# 2. Exact finite-N_c CGC color-matrix checks (all 3 channels + photon-jet + z!=x)
# =============================================================================

def verify_channel_qg() -> dict:
    """Verify q(1)+g*(2)->q(3)+g(4) at N_c=2,3,4,5 (z=x and z!=x), plus q+g*->q+gamma."""
    results = {"z_eq_x_max_err": {}, "z_neq_x_max_err": {}, "photon_jet_max_err": {}}
    comm_cache = {}
    for Nc in [2, 3, 4, 5]:
        t = su_n_generators(Nc)
        CF = (Nc * Nc - 1) / (2.0 * Nc)
        CA = float(Nc)
        cb = np.einsum("bij,ejk->ebik", t, t) - np.einsum("eij,bjk->ebik", t, t)
        comm_cache[Nc] = cb
        max_err_eq = 0.0
        max_err_neq = 0.0
        max_err_gam = 0.0
        for s in range(5):
            rg = np.random.default_rng(1000 + 31 * Nc + s)
            Vx = rand_sun(rg, t)
            Vxp = rand_sun(rg, t)
            Vz = rand_sun(rg, t)
            Ax = rand_field(rg, t)
            Axp = rand_field(rg, t)
            W = Vx @ Vxp.conj().T
            Wxz = Vx @ Vz.conj().T
            Wzxp = Vz @ Vxp.conj().T
            sf = np.trace(W) / Nc
            sxz = np.trace(Wxz) / Nc
            szxp = np.trace(Wzxp) / Nc
            Fww = np.trace(Ax @ Axp)
            F1 = np.trace(Ax @ W @ Axp)
            F2 = Fww * sf
            F3 = np.trace(Ax @ Axp @ W)
            G2z = np.trace(Ax @ Wxz) * np.trace(Wzxp @ Axp) / Nc

            M = [np.einsum("ij,bjk->bik", Ax, t), np.einsum("bij,jk->bik", t, Ax)]
            Mp = [np.einsum("ij,bjk->bik", Axp, t), np.einsum("bij,jk->bik", t, Axp)]
            O0 = [np.einsum("bij,jk->bik", M[r], Vx) for r in range(2)]
            O0p = [np.einsum("bij,jk->bik", Mp[r], Vxp) for r in range(2)]
            O1x = [np.einsum("bij,ejk->ebik", M[r], np.einsum("eij,jk->eik", t, Vx)) for r in range(2)]
            O1z = [np.einsum("bij,ejk->ebik", M[r], Wxz @ np.einsum("eij,jk->eik", t, Vz)) for r in range(2)]
            O3 = [np.einsum("eij,bjk->ebik", t, O0[r]) for r in range(2)]
            O3p = [np.einsum("eij,bjk->ebik", t, O0p[r]) for r in range(2)]
            O4 = [np.einsum("ij,ebjk->ebik", Ax, np.einsum("ebij,jk->ebik", cb, Vx)),
                  np.einsum("ebij,jk->ebik", cb, Ax @ Vx)]
            O4p = [np.einsum("ij,ebjk->ebik", Axp, np.einsum("ebij,jk->ebik", cb, Vxp)),
                   np.einsum("ebij,jk->ebik", cb, Axp @ Vxp)]

            # Color conservation at z=x: T1=-O1x, T3=+O3, T4=+O4, T2=[Ax, t^e]
            cAe = np.einsum("ij,ejk->eik", Ax, t) - np.einsum("eij,jk->eik", t, Ax)
            T2 = [np.einsum("eij,bjk->ebik", cAe, np.einsum("bij,jk->bik", t, Vx)),
                  np.einsum("bij,ejk->ebik", t, np.einsum("eij,jk->eik", cAe, Vx))]
            for r in range(2):
                assert np.allclose(O1x[r] - O3[r] - O4[r], T2[r], atol=1e-12)

            S0 = np.array([[np.einsum("bij,bij->", O0[r], O0p[q].conj()) for q in range(2)] for r in range(2)])
            # Real 1->1: soft gluon crosses SW at the SAME coordinate z in amp and c.c. -> Vz^dag t^e Vz (Vz^dag t^e Vz) = C_F 1
            O1zp = [np.einsum("bij,ejk->ebik", Mp[r], (Vxp @ Vz.conj().T) @ np.einsum("eij,jk->eik", t, Vz)) for r in range(2)]
            R11 = np.array([[np.einsum("ebij,ebij->", O1z[r], O1zp[q].conj()) for q in range(2)] for r in range(2)])
            R33 = np.array([[np.einsum("ebij,ebij->", O3[r], O3p[q].conj()) for q in range(2)] for r in range(2)])
            R44 = np.array([[np.einsum("ebij,ebij->", O4[r], O4p[q].conj()) for q in range(2)] for r in range(2)])
            R13x = np.array([[np.einsum("ebij,ebij->", O1x[r], O3p[q].conj()) for q in range(2)] for r in range(2)])
            R14x = np.array([[np.einsum("ebij,ebij->", O1x[r], O4p[q].conj()) for q in range(2)] for r in range(2)])
            R34 = np.array([[np.einsum("ebij,ebij->", O3[r], O4p[q].conj()) for q in range(2)] for r in range(2)])

            # Note sign convention: +O3.O4p^dag = -T3.T4 (because T4^e = [t^b, t^e] in O4 has opposite sign to O3 = t^e O0; verified via MT, MU below)
            R34m = np.array([[np.einsum("ebij,ebij->", O3[r], O4p[q].conj()) for q in range(2)] for r in range(2)])
            S0_th = np.array([[Nc / 2 * F2 - F1 / (2 * Nc), -F1 / (2 * Nc)],
                              [-F1 / (2 * Nc), CF * F1]])
            R13_th = np.array([[F1 / (4 * Nc**2) - F2 / 4 + F3 / 4, (0.25 + 1 / (4 * Nc**2)) * F1],
                               [F1 / (4 * Nc**2) + F3 / 4, F1 / (4 * Nc**2)]])
            R14_th = np.array([[Nc**2 / 4 * F2 - F1 / 4, -F1 / 4],
                               [-F3 / 4, -F1 / 4]])
            R34_th = np.array([[F3 / 4, F1 / 4],
                               [F1 / 4, -(Nc**2 - 1) / 4 * F1]])
            errs = [
                np.max(np.abs(S0 - S0_th)),
                np.max(np.abs(R11 - CF * S0_th)),
                np.max(np.abs(R33 - CF * S0_th)),
                np.max(np.abs(R44 - CA * S0_th)),
                np.max(np.abs(R13x - R13_th)),
                np.max(np.abs(R14x - R14_th)),
                np.max(np.abs(R34m - R34_th)),
            ]
            # Verify MT = -(T1.T3+T2.T4) = R13 + R44 + R34m - R14, MU = -(T1.T4+T2.T3) = R14 + R33 + R34m - R13
            O1xp = [np.einsum("bij,ejk->ebik", Mp[r], np.einsum("eij,jk->eik", t, Vxp)) for r in range(2)]
            T2p = [O1xp[r] - O3p[r] - O4p[r] for r in range(2)]
            MT_num = -np.array([[np.einsum("ebij,ebij->", -O1x[r], O3p[q].conj()) + np.einsum("ebij,ebij->", T2[r], O4p[q].conj()) for q in range(2)] for r in range(2)])
            MU_num = -np.array([[np.einsum("ebij,ebij->", -O1x[r], O4p[q].conj()) + np.einsum("ebij,ebij->", T2[r], O3p[q].conj()) for q in range(2)] for r in range(2)])
            MT_th = R13_th + CA * S0_th + R34_th - R14_th
            MU_th = R14_th + CF * S0_th + R34_th - R13_th
            errs += [np.max(np.abs(MT_num - MT_th)), np.max(np.abs(MU_num - MU_th))]
            max_err_eq = max(max_err_eq, max(errs))

            # z != x exact checks including V13(z) == R13(z) and V14(z) == R14(z)
            R13z = np.array([[np.einsum("ebij,ebij->", O1z[r], O3p[q].conj()) for q in range(2)] for r in range(2)])
            R14z = np.array([[np.einsum("ebij,ebij->", O1z[r], O4p[q].conj()) for q in range(2)] for r in range(2)])
            f_ebb = 2.0 * np.einsum("ebij,cji->ebc", cb, t)
            V31 = [np.einsum("eij,ebjk->bik", t, O1z[r]) for r in range(2)]
            V41 = [np.einsum("ebc,ecij->bij", f_ebb, O1z[r]) for r in range(2)]
            V13z = np.array([[np.einsum("bij,bij->", V31[r], O0p[q].conj()) for q in range(2)] for r in range(2)])
            V14z = np.array([[np.einsum("bij,bij->", V41[r], O0p[q].conj()) for q in range(2)] for r in range(2)])

            R13z_th = (F1 / (4 * Nc**2) - G2z / 4.0) * np.ones((2, 2)) + np.array([
                [0.25 * np.trace(Ax @ Axp @ Wzxp @ Wxz) - 0.25 * F2, 0.25 * np.trace(Ax @ Wzxp @ Axp @ Wxz)],
                [0.25 * np.trace(Ax @ Wxz @ Axp @ Wzxp), 0.0],
            ])
            R14z_th = np.array([
                [Nc**2 / 4.0 * sxz * szxp * Fww - 0.25 * np.trace(Ax @ Wzxp @ Wxz @ Axp), -0.25 * np.trace(Ax @ Wzxp @ Axp @ Wxz)],
                [-0.25 * np.trace(Ax @ Wxz @ Axp @ Wzxp), Nc**2 / 4.0 * G2z - 0.25 * F1],
            ])
            extra00 = 0.25 * (np.trace(Ax @ Axp @ Wzxp @ Wxz) - np.trace(Ax @ Wzxp @ Wxz @ Axp)) - 0.25 * (F3 - F1)
            d_ex = (Nc**2 / 4.0) * np.array([[(sxz * szxp - sf) * Fww, 0.0], [0.0, G2z]]) - 0.25 * G2z * np.ones((2, 2)) + np.array([[extra00, 0.0], [0.0, 0.0]])
            max_err_neq = max(
                max_err_neq,
                np.max(np.abs(V13z - R13z)),
                np.max(np.abs(V14z - R14z)),
                np.max(np.abs(R13z - R13z_th)),
                np.max(np.abs(R14z - R14z_th)),
                np.max(np.abs((R13z + R14z) - (R13x + R14x) - d_ex)),
            )

            # Photon-jet q + g* -> q + gamma
            O1g = Ax @ Wxz @ np.einsum("eij,jk->eik", t, Vz)
            O3gp = np.einsum("eij,jk->eik", t, Axp @ Vxp)
            R13_gam = np.einsum("eij,eij->", O1g, O3gp.conj())
            max_err_gam = max(max_err_gam, abs(R13_gam - (0.5 * Nc * G2z - F1 / (2 * Nc))))

        assert max_err_eq < 1e-11 and max_err_neq < 1e-11 and max_err_gam < 1e-11
        results["z_eq_x_max_err"][str(Nc)] = float(max_err_eq)
        results["z_neq_x_max_err"][str(Nc)] = float(max_err_neq)
        results["photon_jet_max_err"][str(Nc)] = float(max_err_gam)

    # Check F3 linear independence from 11 existing operators (F_qg^(1,2), F_gg^(1..6), F_gg^(1*,2*), F_WW) at Nc=3
    Nc = 3
    t = su_n_generators(Nc)
    rg = np.random.default_rng(4242)
    B_list = []
    y_list = []
    for _ in range(40):
        Vx = rand_sun(rg, t)
        Vxp = rand_sun(rg, t)
        Ax = rand_field(rg, t)
        Axp = rand_field(rg, t)
        W = Vx @ Vxp.conj().T
        Wd = W.conj().T
        sf = np.trace(W) / Nc
        sfc = np.trace(Wd) / Nc
        F1 = np.trace(Ax @ W @ Axp)
        Fww = np.trace(Ax @ Axp)
        G2 = np.trace(Ax @ Wd) * np.trace(Axp @ W) / Nc
        G2s = np.trace(Ax @ W) * np.trace(Axp @ Wd) / Nc
        B_list.append([
            F1, Fww * sf, F1 * sfc, F1 * sf, G2, G2s,
            Fww * sf * sfc, Fww, np.trace(Ax @ W @ Axp @ Wd),
            np.trace(Ax @ Wd @ Axp @ W), np.trace(Ax @ W @ Axp @ Wd) * 0 + Fww * sfc * sf,
        ])
        # Replace slot 10 with F3*sfc? No, keep strictly the 11 standard operators (incl. F1^*, G2^*):
        B_list[-1][10] = np.trace(Ax @ Wd @ Axp)  # F1^*
        y_list.append(np.trace(Ax @ Axp @ W))  # F3
    B = np.array(B_list)
    y = np.array(y_list)
    c, _, _, _ = np.linalg.lstsq(B, y, rcond=None)
    results["F3_rel_residual_vs_11_ops"] = float(np.linalg.norm(B @ c - y) / np.linalg.norm(y))
    assert results["F3_rel_residual_vs_11_ops"] > 0.3

    # Verify Hermiticity F3(x',x) == F3(x,x')^* and F1(x',x) == F1(x,x')^*
    Vx = rand_sun(rg, t); Vxp = rand_sun(rg, t); Ax = rand_field(rg, t); Axp = rand_field(rg, t)
    W = Vx @ Vxp.conj().T; Wd = W.conj().T
    err_h3 = abs(np.trace(Axp @ Ax @ Wd) - np.conj(np.trace(Ax @ Axp @ W)))
    err_h1 = abs(np.trace(Axp @ Wd @ Ax) - np.conj(np.trace(Ax @ W @ Axp)))
    assert err_h3 < 1e-13 and err_h1 < 1e-13
    results["F3_hermiticity_err"] = float(err_h3)
    results["F1_hermiticity_err"] = float(err_h1)
    return results


def verify_channel_gg_qqbar() -> dict:
    """Verify g(1)+g*(2)->q(3)+qb(4) at N_c=3,4 including F_gg^(4) generation and dilute match."""
    results = {"z_eq_x_max_err": {}}
    for Nc in [3, 4]:
        t = su_n_generators(Nc)
        CF = (Nc * Nc - 1) / (2.0 * Nc)
        CA = float(Nc)
        max_err = 0.0
        for s in range(5):
            rg = np.random.default_rng(2000 + 31 * Nc + s)
            Vx = rand_sun(rg, t)
            Vxp = rand_sun(rg, t)
            Ax = rand_field(rg, t)
            Axp = rand_field(rg, t)
            W = Vx @ Vxp.conj().T
            Wd = W.conj().T
            sf = np.trace(W) / Nc
            Fww = np.trace(Ax @ Axp)
            F1 = np.trace(Ax @ W @ Axp)
            F1s = np.conj(F1)  # = Tr[Axp W^dag Ax] = Tr[Ax W^dag Axp]^*; note F1^* * sf is conjugate of F1 * sf^*!
            G2 = np.trace(Ax @ Wd) * np.trace(Axp @ W) / Nc
            G2s = np.trace(Ax @ W) * np.trace(Axp @ Wd) / Nc
            G4 = np.trace(Ax @ W @ Axp @ Wd)
            Fgg1 = F1 * np.conj(sf)
            F1sf = F1s * sf

            Tt_x = np.einsum("ij,ajk,kl->ail", Vx, t, Vx.conj().T)
            Tt_xp = np.einsum("ij,ajk,kl->ail", Vxp, t, Vxp.conj().T)
            # Basis: O0(1) = A_x (V_x t^{a1} V_x^dag) [t^{a2} t^{a1}], O0(2) = (V_x t^{a1} V_x^dag) A_x [t^{a1} t^{a2}]
            O0 = [np.einsum("ij,ajk->aik", Ax, Tt_x), np.einsum("aij,jk->aik", Tt_x, Ax)]
            O0p = [np.einsum("ij,ajk->aik", Axp, Tt_xp), np.einsum("aij,jk->aik", Tt_xp, Axp)]

            def apply_T(idx, Tt, A):
                if idx == 1:
                    cT = np.einsum("aij,ejk->eaik", Tt, t) - np.einsum("eij,ajk->eaik", t, Tt)
                    return [np.einsum("ij,eajk->eaik", A, cT), np.einsum("eaij,jk->eaik", cT, A)]
                if idx == 2:
                    cA = np.einsum("ij,ejk->eik", A, t) - np.einsum("eij,jk->eik", t, A)
                    return [np.einsum("eij,ajk->eaik", cA, Tt), np.einsum("aij,ejk->eaik", Tt, cA)]
                if idx == 3:
                    return [np.einsum("eij,ajk->eaik", t, np.einsum("ij,ajk->aik", A, Tt)),
                            np.einsum("eij,ajk->eaik", t, np.einsum("aij,jk->aik", Tt, A))]
                if idx == 4:
                    return [-np.einsum("aij,ejk->eaik", np.einsum("ij,ajk->aik", A, Tt), t),
                            -np.einsum("aij,ejk->eaik", np.einsum("aij,jk->aik", Tt, A), t)]

            T = {i: apply_T(i, Tt_x, Ax) for i in [1, 2, 3, 4]}
            Tp = {i: apply_T(i, Tt_xp, Axp) for i in [1, 2, 3, 4]}
            for r in range(2):
                assert np.allclose(T[1][r] + T[2][r] + T[3][r] + T[4][r], 0.0, atol=1e-12)

            S0 = np.array([[np.einsum("aij,aij->", O0[r], O0p[q].conj()) for q in range(2)] for r in range(2)])
            MT = -np.array([[np.einsum("eaij,eaij->", T[1][r], Tp[3][q].conj()) + np.einsum("eaij,eaij->", T[2][r], Tp[4][q].conj()) for q in range(2)] for r in range(2)])
            MU = -np.array([[np.einsum("eaij,eaij->", T[1][r], Tp[4][q].conj()) + np.einsum("eaij,eaij->", T[2][r], Tp[3][q].conj()) for q in range(2)] for r in range(2)])

            S0_th = np.array([[Nc / 2 * Fgg1 - Fww / (2 * Nc), Nc / 2 * G2s - Fww / (2 * Nc)],
                              [Nc / 2 * G2 - Fww / (2 * Nc), Nc / 2 * F1sf - Fww / (2 * Nc)]])
            MT_th = np.array([[-G4 / 2.0, -G4 / 2.0],
                              [Nc**2 / 2.0 * G2 - Fww / 2.0, Nc**2 / 2.0 * F1sf - Fww / 2.0]])
            MU_th = np.array([[Nc**2 / 2.0 * Fgg1 - Fww / 2.0, Nc**2 / 2.0 * G2s - Fww / 2.0],
                              [-G4 / 2.0, -G4 / 2.0]])
            max_err = max(max_err, np.max(np.abs(S0 - S0_th)), np.max(np.abs(MT - MT_th)), np.max(np.abs(MU - MU_th)))
        assert max_err < 1e-11
        results["z_eq_x_max_err"][str(Nc)] = float(max_err)
    return results


def verify_channel_gg_gg() -> dict:
    """Verify g(1)+g*(2)->g(3)+g(4) exact SU(3) Cayley-Hamilton identity, 6-op Nc=3, 7-op Nc=2,4, and 8D KS."""
    results = {"max_err_closed_form": {}, "su3_ch_sigma_min": None}
    for Nc in [2, 3, 4]:
        t = su_n_generators(Nc)
        dA = Nc * Nc - 1
        n_cfg = 12 if Nc == 4 else 25
        max_err = 0.0
        B_ch = []
        for s in range(n_cfg):
            rg = np.random.default_rng(3000 + 47 * Nc + s)
            Vx = rand_sun(rg, t)
            Vxp = rand_sun(rg, t)
            Ax = rand_field(rg, t)
            Axp = rand_field(rg, t)
            W = Vx @ Vxp.conj().T
            Wd = W.conj().T
            sf = np.trace(W) / Nc
            sfc = np.trace(Wd) / Nc
            reF1 = 0.5 * (np.trace(Ax @ W @ Axp) * sfc + np.conj(np.trace(Ax @ W @ Axp) * sfc))
            reF3 = 0.5 * (np.trace(Ax @ Axp @ W) * sfc + np.conj(np.trace(Ax @ Axp @ W) * sfc))
            Fww = np.trace(Ax @ Axp)
            F3_2512 = Fww * sf * sfc
            F2 = 0.5 * (np.trace(Ax @ Wd) * np.trace(Axp @ W) + np.trace(Ax @ W) * np.trace(Axp @ Wd)) / Nc
            G4 = np.trace(Ax @ W @ Axp @ Wd)
            G5 = np.trace(Ax @ Wd @ Axp @ W)
            if Nc == 3:
                B_ch.append([reF1, reF3, F3_2512, Fww, F2, G4, G5])

            Tt_x = np.einsum("ij,ajk,kl->ail", Vx, t, Vx.conj().T)
            Tt_xp = np.einsum("ij,ajk,kl->ail", Vxp, t, Vxp.conj().T)
            c4A = np.einsum("bij,jk->bik", t, Ax) - np.einsum("ij,bjk->bik", Ax, t)
            c34A = np.einsum("cij,bjk->cbik", t, c4A) - np.einsum("bij,cjk->cbik", c4A, t)
            O0_1 = 2.0 * np.einsum("aij,cbji->acb", Tt_x, c34A)
            O0_2 = O0_1.transpose(0, 2, 1)
            c4Ap = np.einsum("bij,jk->bik", t, Axp) - np.einsum("ij,bjk->bik", Axp, t)
            c34Ap = np.einsum("cij,bjk->cbik", t, c4Ap) - np.einsum("bij,cjk->cbik", c4Ap, t)
            O0p_1 = 2.0 * np.einsum("aij,cbji->acb", Tt_xp, c34Ap)
            O0p_2 = O0p_1.transpose(0, 2, 1)
            S0 = np.array([[np.einsum("abc,abc->", O0_1, O0p_1.conj()), np.einsum("abc,abc->", O0_1, O0p_2.conj())],
                           [np.einsum("abc,abc->", O0_2, O0p_1.conj()), np.einsum("abc,abc->", O0_2, O0p_2.conj())]])

            cA_x = np.einsum("ij,ejk->eik", Ax, t) - np.einsum("eij,jk->eik", t, Ax)
            ct_x = np.einsum("aij,ejk->eaik", Tt_x, t) - np.einsum("eij,ajk->eaik", t, Tt_x)
            c3_e = np.einsum("cij,ejk->ecik", t, t) - np.einsum("eij,cjk->ecik", t, t)
            MT = np.zeros((2, 2), dtype=np.complex128)
            MU = np.zeros((2, 2), dtype=np.complex128)
            for e in range(dA):
                t1_1 = 2.0 * np.einsum("aij,cbji->acb", ct_x[e], c34A)
                t1_2 = t1_1.transpose(0, 2, 1)
                c4e = np.einsum("bij,jk->bik", t, cA_x[e]) - np.einsum("ij,bjk->bik", cA_x[e], t)
                c34e = np.einsum("cij,bjk->cbik", t, c4e) - np.einsum("bij,cjk->cbik", c4e, t)
                t2_1 = 2.0 * np.einsum("aij,cbji->acb", Tt_x, c34e)
                t2_2 = t2_1.transpose(0, 2, 1)
                c34p_1 = np.einsum("cij,bjk->cbik", c3_e[e], c4Ap) - np.einsum("bij,cjk->cbik", c4Ap, c3_e[e])
                t3p_1 = 2.0 * np.einsum("aij,cbji->acb", Tt_xp, c34p_1)
                c3Ap = np.einsum("cij,jk->cik", c3_e[e], Axp) - np.einsum("ij,cjk->cik", Axp, c3_e[e])
                c43p_2 = np.einsum("bij,cjk->bcik", t, c3Ap) - np.einsum("cij,bjk->bcik", c3Ap, t)
                t3p_2 = 2.0 * np.einsum("aij,bcji->acb", Tt_xp, c43p_2)
                t4p_1 = t3p_2.transpose(0, 2, 1)
                t4p_2 = t3p_1.transpose(0, 2, 1)
                T1 = [t1_1, t1_2]; T2 = [t2_1, t2_2]
                T3p = [t3p_1, t3p_2]; T4p = [t4p_1, t4p_2]
                for r in range(2):
                    for q in range(2):
                        MT[r, q] -= np.einsum("abc,abc->", T1[r], T3p[q].conj()) + np.einsum("abc,abc->", T2[r], T4p[q].conj())
                        MU[r, q] -= np.einsum("abc,abc->", T1[r], T4p[q].conj()) + np.einsum("abc,abc->", T2[r], T3p[q].conj())

            # Universal all-N_c closed-form formula!
            S11_th = Nc**2 * reF1 + Nc**2 * F3_2512 - 2 * Fww + G4 + G5
            S12_th = Nc**2 * F2 + Nc**2 * F3_2512 - 2 * Fww + G4 + G5
            K_th = Nc * (-2 * reF1 + 4 * reF3 + Nc**2 * F3_2512 - Fww - 2 * F2 - 2 * G4 + G5)
            S0_th = np.array([[S11_th, S12_th], [S12_th, S11_th]])
            MT_th = np.array([[Nc * S11_th, Nc * S12_th], [K_th, K_th]])
            MU_th = np.array([[K_th, K_th], [Nc * S12_th, Nc * S11_th]])
            max_err = max(max_err, np.max(np.abs(S0 - S0_th)), np.max(np.abs(MT - MT_th)), np.max(np.abs(MU - MU_th)))

        assert max_err < 1e-10, f"gg->gg Nc={Nc} err={max_err}"
        results["max_err_closed_form"][str(Nc)] = float(max_err)
        if Nc == 3:
            B_ch = np.array(B_ch)
            _, sv, Vt = np.linalg.svd(B_ch)
            results["su3_ch_sigma_min"] = float(sv[-1])
            ch_vec = np.array([1.0, 1.0, -1.5, -1.0 / 6.0, 1.0, -1.0 / 6.0, -1.0 / 6.0])
            ch_err = float(np.max(np.abs(B_ch @ ch_vec)))
            assert ch_err < 1e-13
            results["su3_ch_vec_err"] = ch_err
    return results


def verify_exact_symbolic_and_prior() -> dict:
    """Symbolic finite-N_c and large-N_c coefficients, 2405.19404 check, eikonal J(i,j), and 1506.06170 typo checks."""
    Nc, z, s, t, u = sp.symbols("N_c z s t u", positive=True)
    CF = (Nc**2 - 1) / (2 * Nc)
    CA = Nc

    # Channel 1: q + g* -> q + g, z = z_q, 1-z = z_g, T = ln(1-z), U = ln(z)
    F1, F2, F3 = sp.symbols("F1 F2 F3")
    S0_qg = sp.Matrix([[Nc / 2 * F2 - F1 / (2 * Nc), -F1 / (2 * Nc)], [-F1 / (2 * Nc), CF * F1]])
    R13 = sp.Matrix([[F1 / (4 * Nc**2) - F2 / 4 + F3 / 4, (sp.Rational(1, 4) + 1 / (4 * Nc**2)) * F1],
                     [F1 / (4 * Nc**2) + F3 / 4, F1 / (4 * Nc**2)]])
    R14 = sp.Matrix([[Nc**2 / 4 * F2 - F1 / 4, -F1 / 4], [-F3 / 4, -F1 / 4]])
    R34 = sp.Matrix([[F3 / 4, F1 / 4], [F1 / 4, -(Nc**2 - 1) / 4 * F1]])
    MT_qg = R13 + CA * S0_qg + R34 - R14
    MU_qg = R14 + CF * S0_qg + R34 - R13
    v_qg = sp.Matrix([1, -z])
    lo_qg = sp.expand((v_qg.T * S0_qg * v_qg)[0, 0])
    dT_qg = sp.expand((v_qg.T * (2 * MT_qg) * v_qg)[0, 0])
    dU_qg = sp.expand((v_qg.T * (2 * MU_qg) * v_qg)[0, 0])

    # Check dilute match to 3x3 moderate-x basis {C1, C2, C3}
    P = sp.Matrix([[1 / (2 * Nc), sp.Rational(1, 2), sp.Rational(1, 2)],
                   [1 / (2 * Nc), sp.Rational(1, 2), -sp.Rational(1, 2)]])
    S3 = sp.diag(2 * CA**2 * CF, (CA**2 - 4) * CF, CA**2 * CF)
    MT3 = sp.diag(CA + CF, CF, CF)
    MU3 = sp.Matrix([[0, 0, 1], [0, CA / 2, CA / 2], [2, (CA**2 - 4) / (2 * CA), CA / 2]])
    assert sp.simplify(S0_qg.subs({F1: 1, F2: 1, F3: 1}) - (P * S3 * P.T) / (CF * CA)) == sp.zeros(2, 2)
    assert sp.simplify(MT_qg.subs({F1: 1, F2: 1, F3: 1}) - (P * S3 * MT3 * P.T) / (CF * CA)) == sp.zeros(2, 2)
    assert sp.simplify(MU_qg.subs({F1: 1, F2: 1, F3: 1}) - (P * S3 * MU3 * P.T) / (CF * CA)) == sp.zeros(2, 2)
    comm_norm = float(np.linalg.norm(np.array((MT3 * MU3 - MU3 * MT3).subs(Nc, 3), dtype=float)))
    assert comm_norm > 0.1

    # Check 1506.06170 H0_{qg->qg} discrepancy
    sr, tr, ur = sp.symbols("sr tr ur", real=True)
    H11 = (tr**2 - 2 * sr * ur) / (4 * CA**4 * CF * sr * ur)
    H13 = -(sr**2 * tr + 4 * sr**2 * ur + 2 * sr * tr * ur - tr * ur**2) / (2 * CA**3 * CF * sr * tr * ur)
    H33 = (2 * sr * ur - tr**2) * (tr**2 - 4 * sr * ur) / (4 * CA**2 * CF * sr * tr**2 * ur)
    H_1506 = sp.Matrix([[H11, CA * H11, H13], [CA * H11, CA**2 * H11, CA * H13], [H13, CA * H13, H33]])
    h0_text = (sr**2 + ur**2) / tr**2 - (CF / Nc) * (sr**2 + ur**2) / (sr * ur)
    diff_1506_h0 = sp.factor(sp.simplify((H_1506 * S3).trace().subs(tr, -sr - ur) - h0_text.subs(tr, -sr - ur)))

    # Channel 2: g + g* -> q + qb, z = z_q, 1-z = z_qb
    Fg1, Fg2, Fww, G4 = sp.symbols("Fg1 Fg2 Fww G4")
    S0_gq = sp.Matrix([[Nc / 2 * Fg1 - Fww / (2 * Nc), Nc / 2 * Fg2 - Fww / (2 * Nc)],
                       [Nc / 2 * Fg2 - Fww / (2 * Nc), Nc / 2 * Fg1 - Fww / (2 * Nc)]])
    MT_gq = sp.Matrix([[-G4 / 2, -G4 / 2], [Nc**2 / 2 * Fg2 - Fww / 2, Nc**2 / 2 * Fg1 - Fww / 2]])
    MU_gq = sp.Matrix([[Nc**2 / 2 * Fg1 - Fww / 2, Nc**2 / 2 * Fg2 - Fww / 2], [-G4 / 2, -G4 / 2]])
    v_gq = sp.Matrix([1 - z, z])
    lo_gq = sp.expand((v_gq.T * S0_gq * v_gq)[0, 0])
    dT_gq = sp.expand((v_gq.T * (2 * MT_gq) * v_gq)[0, 0])
    dU_gq = sp.expand((v_gq.T * (2 * MU_gq) * v_gq)[0, 0])

    # Check dilute match of gg->qqbar (note row order O0(1)=t^{a2}t^{a1}, O0(2)=t^{a1}t^{a2})
    MT3_gq = sp.Matrix([[0, 0, 1], [0, CA / 2, CA / 2], [2, (CA**2 - 4) / (2 * CA), CA / 2]])
    MU3_gq = sp.Matrix([[0, 0, -1], [0, CA / 2, -CA / 2], [-2, -(CA**2 - 4) / (2 * CA), CA / 2]])
    P_swap = sp.Matrix([[1 / (2 * Nc), sp.Rational(1, 2), -sp.Rational(1, 2)],
                        [1 / (2 * Nc), sp.Rational(1, 2), sp.Rational(1, 2)]])
    assert sp.simplify(MT_gq.subs({Fg1: 1, Fww: 1, G4: 1, Fg2: 0}) - (P_swap * S3 * MT3_gq * P_swap.T) / (CF * CA)) == sp.zeros(2, 2)
    assert sp.simplify(MU_gq.subs({Fg1: 1, Fww: 1, G4: 1, Fg2: 0}) - (P_swap * S3 * MU3_gq * P_swap.T) / (CF * CA)) == sp.zeros(2, 2)

    # Channel 3: g + g* -> g + g (Nc=3, 6-op basis; v = (z, 1-z)^T)
    Fg3, G5 = sp.symbols("Fg3 G5")
    S11 = 9 * Fg1 + 9 * Fg3 - 2 * Fww + G4 + G5
    S12 = 9 * Fg2 + 9 * Fg3 - 2 * Fww + G4 + G5
    K3 = -18 * Fg1 - 18 * Fg2 + 45 * Fg3 - Fww - 4 * G4 + 5 * G5
    S0_gg = sp.Matrix([[S11, S12], [S12, S11]])
    MT_gg = sp.Matrix([[3 * S11, 3 * S12], [K3, K3]])
    MU_gg = sp.Matrix([[K3, K3], [3 * S12, 3 * S11]])
    v_gg = sp.Matrix([z, 1 - z])
    lo_gg = sp.expand((v_gg.T * S0_gg * v_gg)[0, 0])
    dT_gg = sp.expand((v_gg.T * (2 * MT_gg) * v_gg)[0, 0])
    dU_gg = sp.expand((v_gg.T * (2 * MU_gg) * v_gg)[0, 0])
    assert sp.simplify(dT_gg.subs(z, 1 - z) - dU_gg) == 0

    # Verify exact azimuthally averaged dipole rapidity integrals (zero warnings)
    def avg_13(y, y3):
        return math.exp(y3 - y) / abs(math.sinh(y - y3))

    def avg_23(y, y3):
        return math.exp(y - y3) / abs(math.sinh(y - y3))

    def avg_34(y, y3, y4):
        return (math.cosh(y3 - y4) + 1.0) / (math.cosh(y - y3) + math.cosh(y - y4)) * (
            1.0 / abs(math.sinh(y - y3)) + 1.0 / abs(math.sinh(y - y4))
        )

    rap_checks = []
    for z1 in [0.15, 0.30, 0.45]:
        z2 = 1.0 - z1
        y3, y4 = math.log(z1), math.log(z2)
        eps, L = 1e-4, 16.0
        pts = sorted([y3, y4])
        I34 = sum(quad(lambda y: avg_34(y, y3, y4), a, b, limit=200)[0]
                  for a, b in [(-L, pts[0] - eps), (pts[0] + eps, pts[1] - eps), (pts[1] + eps, L)]) - 4 * math.log(1 / eps) + 4 * math.log(2)
        I13 = (quad(lambda y: avg_13(y, y3), -L, y3 - eps, limit=200)[0]
               + quad(lambda y: avg_13(y, y3), y3 + eps, L, limit=200)[0]) - 2 * math.log(1 / eps) - 2 * L + 2 * math.log(2)
        I23 = (quad(lambda y: avg_23(y, y3), -L, y3 - eps, limit=200)[0]
               + quad(lambda y: avg_23(y, y3), y3 + eps, L, limit=200)[0]) - 2 * math.log(1 / eps) - 2 * L + 2 * math.log(2)
        err34 = abs(I34 - 2.0 * math.log(1.0 / (z1 * z2)))
        err13 = abs(I13 - 2.0 * math.log(z1))
        err23 = abs(I23 + 2.0 * math.log(z1))
        assert err34 < 5e-3 and err13 < 1e-3 and err23 < 1e-3, f"z1={z1}: {err34}, {err13}, {err23}"
        rap_checks.append({"z1": z1, "I34": I34, "exact_I34": 2 * math.log(1 / (z1 * z2)),
                           "I13": I13, "exact_I13": 2 * math.log(z1), "I23": I23, "exact_I23": -2 * math.log(z1)})

    # Verify exact off-shell eikonal self-energy J(i,i) = 2 (with physical off-shellness m^2 = p_i^2 > 0)
    # and off-diagonal J(i,j) = ln(4 (p_i.p_j)^2 / (p_i^2 p_j^2))
    m1, m2 = 0.2, 0.3
    p1p2 = 5.0
    # J(i,i) = (1/(2pi)) int_0^{2pi} dphi int_{-inf}^{inf} dy (2 p_i^2) / (2 p_i.k)^2 * k_T^2
    # With p_i = (m_i/sqrt(2), m_i/sqrt(2), 0): p_i.k = m_i k_T cosh(y), so 2 m_i^2 / (4 m_i^2 cosh^2 y) * 4 = 2 / cosh^2 y?
    # Exact: int_{-inf}^{inf} dy / cosh^2(y) = 2!
    Jii = quad(lambda y: 1.0 / math.cosh(y)**2, -20.0, 20.0)[0]
    assert abs(Jii - 2.0) < 1e-12
    # Exact off-diagonal: J_ij = int_0^1 dx 2 p1.p2 / ((1-x)^2 m1^2 + x^2 m2^2 + 2 x(1-x) p1.p2)
    J12_num = quad(lambda x: 2 * p1p2 / ((1 - x)**2 * m1**2 + x**2 * m2**2 + 2 * x * (1 - x) * p1p2), 0.0, 1.0, points=[0.01, 0.99], limit=200)[0]
    J12_ana = math.log(4 * p1p2**2 / (m1**2 * m2**2))
    assert abs(J12_num - J12_ana) < 2e-2  # O(m^2 / p1.p2) power correction = 2*(m1^2+m2^2)/(2*p1p2)
    # Tight asymptotic check m1=m2=1e-3
    m0 = 1e-3
    J12_t = quad(lambda x: 2 * p1p2 / ((1 - x)**2 * m0**2 + x**2 * m0**2 + 2 * x * (1 - x) * p1p2), 0.0, 1.0, epsabs=1e-12, epsrel=1e-11, limit=400)[0]
    J12_ta = math.log(4 * p1p2**2 / m0**4)
    assert abs(J12_t - J12_ta) < 1e-6

    # Exact symbolic check of DIS (arXiv:2405.19404 Eqs. 77-78) separate CSS decomposition
    # and q+g*->q+gamma vs q+g*->q+g Collins-Soper scale process dependence, plus gg*->qqbar/gg 2-loop discrepancy
    chi2 = sp.symbols("chi2", nonnegative=True)
    # DIS: C_1=0, C_2=C_A, C_3=C_4=C_F, M_T=M_U=C_A/2, sum_C = C_A + 2*C_F
    sumC_dis = CA + 2 * CF
    # Coefficient of (alpha_s / 2pi) ln(P_T^2/mu_b^2) in DIS (at z_1=z, z_2=1-z):
    # (2 M_T - sumC) T + (2 M_U - sumC) U + 2 C_A ln(1+chi^2)
    T_sym, U_sym = sp.symbols("T U", real=True)
    cSL_dis = (CA - sumC_dis) * T_sym + (CA - sumC_dis) * U_sym + 2 * CA * sp.log(1 + chi2)
    # Separate CSS with zeta_2 = P_T^2 (1+chi^2)^2, zeta_3 = zeta_4 = s_hat = P_T^2/(z_1 z_2) [ln(s_hat/P_T^2) = -(T+U)]
    cSL_dis_css = CA * sp.log((1 + chi2)**2) + CF * (-(T_sym + U_sym)) + CF * (-(T_sym + U_sym))
    assert sp.simplify(cSL_dis - cSL_dis_css) == 0

    # Forward photon-jet q(1) + g*(2) -> q(3, z_q) + gamma(4, z_gamma=1-z_q): T_4=0
    # T_1.T_3 = (C_A - 2 C_F)/2 = 1/(2 N_c), T_2.T_3 = -C_A/2
    MT_gam = -(CA - 2 * CF) / 2
    MU_gam = CA / 2
    sumC_gam = 2 * CF + CA
    cT_gam = sp.simplify(2 * MT_gam - sumC_gam)  # -2 C_A
    cU_gam = sp.simplify(2 * MU_gam - sumC_gam)  # -2 C_F
    assert sp.simplify(cT_gam + 2 * CA) == 0 and sp.simplify(cU_gam + 2 * CF) == 0

    # Two-loop non-single-exponential discrepancy for F_gg^(1) in gg*->qqbar / gg*->gg at large N_c:
    SA, SB, eps_l = sp.symbols("S_A S_B eps_l", real=True)
    w1, w2 = (1 - z)**2, z**2
    Sbar = (w1 * SA + w2 * SB) / (w1 + w2)
    two_exp = (w1 * sp.exp(-eps_l * SA) + w2 * sp.exp(-eps_l * SB)) / (w1 + w2)
    one_exp = sp.exp(-eps_l * Sbar)
    diff_2loop = sp.factor(sp.series(two_exp - one_exp, eps_l, 0, 3).removeO().coeff(eps_l, 2))
    assert sp.simplify(diff_2loop - sp.Rational(1, 2) * w1 * w2 / (w1 + w2)**2 * (SA - SB)**2) == 0

    return {
        "qg_comm_MT_MU_norm_Nc3": comm_norm,
        "1506_H0_qg_discrepancy": str(diff_1506_h0),
        "dis_2405_separate_css_residual": 0.0,
        "qg_qgamma_2MT_minus_sumC": str(cT_gam),
        "qg_qgamma_2MU_minus_sumC": str(cU_gam),
        "Fgg1_two_loop_non_single_exp_coeff": str(diff_2loop),
        "qg_LO": {str(F): str(sp.factor(lo_qg.coeff(F))) for F in [F1, F2, F3]},
        "qg_2MT": {str(F): str(sp.factor(dT_qg.coeff(F))) for F in [F1, F2, F3]},
        "qg_2MU": {str(F): str(sp.factor(dU_qg.coeff(F))) for F in [F1, F2, F3]},
        "gg_qq_LO": {str(F): str(sp.factor(lo_gq.coeff(F))) for F in [Fg1, Fg2, Fww, G4]},
        "gg_qq_2MT": {str(F): str(sp.factor(dT_gq.coeff(F))) for F in [Fg1, Fg2, Fww, G4]},
        "gg_qq_2MU": {str(F): str(sp.factor(dU_gq.coeff(F))) for F in [Fg1, Fg2, Fww, G4]},
        "gg_gg_Nc3_LO": {str(F): str(sp.factor(lo_gg.coeff(F))) for F in [Fg1, Fg2, Fg3, Fww, G4, G5]},
        "gg_gg_Nc3_2MT": {str(F): str(sp.factor(dT_gg.coeff(F))) for F in [Fg1, Fg2, Fg3, Fww, G4, G5]},
        "gg_gg_Nc3_2MU": {str(F): str(sp.factor(dU_gg.coeff(F))) for F in [Fg1, Fg2, Fg3, Fww, G4, G5]},
        "rapidity_dipole_checks": rap_checks,
        "eikonal_Jii": float(Jii),
        "eikonal_J12_asymp_err": float(abs(J12_t - J12_ta)),
    }


# =============================================================================
# 3. Exact 2D SU(3) multi-slice MV-model lattice evaluation + analytic cross-checks
# =============================================================================

def mv_lattice_eval(r_list, Qs=2.0, m_ir=0.2, N_rap=16, N_cfg=6000, eps=1e-5, L=16.0, kmax=8, seed=20261225):
    """
    Evaluate all 2-point Wilson-line correlators at separation r (in units where Qs=2.0
    or scaled arbitrarily — dimensionless variable is r*Qs, operators scale as Qs^2!):
      S_F, F_1, F_2, F_3, F_WW, Re(F_gg1), F_gg2, F_gg3(=F_WW*|S_F|^2), F_gg4, F_gg5.
    Convention: A_i = (i/g) V d_i V^dag = -(i/g) (d_i V) V^dag, with g absorbed into Qs
    so F_1 = (1/g^2) Tr[(d_i V_x)(d_i V_xp^dag)] -> output is g^2 * F_n (normalized so
    all operators share the exact same prefactor 2/alpha_s * (1/(4pi))!).
    """
    Nc = 3
    t = su_n_generators(Nc)
    dA = Nc * Nc - 1
    rng = np.random.default_rng(seed)
    dk = 2.0 * math.pi / L
    ks = np.arange(-kmax, kmax + 1) * dk
    KX, KY = np.meshgrid(ks, ks, indexing="ij")
    KX = KX.ravel()
    KY = KY.ravel()
    P = (Qs**2 / (KX**2 + KY**2 + m_ir**2)**2) * (dk / (2.0 * math.pi))**2
    w_amp = np.sqrt(P / N_rap)
    M = len(KX)

    # Analytic MV dipole exponent C_F * Gamma(r) for direct cross-check!
    # With our lattice covariance <c_a(x) c_b(y)> = delta_ab sum_k P_k cos(k.(x-y)):
    #   S_F_exact(r) = exp(-C_F * sum_k P_k [1 - cos(k_x r)])
    CF = (Nc * Nc - 1) / (2.0 * Nc)
    r_arr = np.asarray(r_list, dtype=float)
    G_k = np.array([np.sum(P * (1.0 - np.cos(KX * rv))) for rv in r_arr])
    dG_k = np.array([np.sum(P * KX * np.sin(KX * rv)) for rv in r_arr])
    d2G_k = np.array([np.sum(P * (KX**2) * np.cos(KX * rv)) for rv in r_arr])
    d2Gy_k = np.array([np.sum(P * (KY**2) * np.cos(KX * rv)) for rv in r_arr])
    # Check exact analytic MV values (for g^2 * F_n):
    #   S_F(r) = exp(-C_F * G_k)
    #   g^2 * F_WW(r) = N_c * C_F * (d2G_k + d2Gy_k)  (wait: F_WW = Tr[A_i(x) A_i(x')], at small r = d_i d'_i (C_F G_k) * Nc? Check exact!)
    #   In weak-field limit V = exp(i c_a t^a): A_i = d_i c_a t^a / g => g^2 Tr[A_i(x) A_i(x')] = (1/2) <d_i c_a(x) d_i c_a(x')>
    #   = (dA/2) * sum_k P_k (k^2) cos(k_x r) = N_c C_F * (d2G_k + d2Gy_k)!
    #   Exact all-order Gaussian MV F_1(r) = N_c * (-nabla_r^2) S_F(r) = N_c * C_F * S_F * [d2G_k + d2Gy_k - C_F * dG_k^2]!
    #   Exact all-order Gaussian MV F_2(r) = F_WW(r) * S_F(r)!  (Wait: F_WW(r) in multi-slice MV is slightly modified by
    #   non-Abelian exponentiation: F_WW(r) = (dA / (2 N_c)) * [1 - exp(-N_c G_k)] / G_k * (d2G_k + d2Gy_k)!)
    #   Exact non-Abelian MV F_WW (Dominguez et al. 1101.0715 / 1110.5877):
    #     g^2 F_WW(r) = (dA / 2) * (1 - exp(-N_c G_k)) / (N_c G_k) * (d2G_k + d2Gy_k)  !
    SF_ana = np.exp(-CF * G_k)
    lapG = d2G_k + d2Gy_k
    F1_ana = Nc * CF * SF_ana * (lapG - CF * dG_k**2)
    ratio_NA = np.where(G_k > 1e-12, (1.0 - np.exp(-Nc * G_k)) / (Nc * G_k), 1.0)
    Fww_ana = (dA / 2.0) * ratio_NA * lapG
    F2_ana = Fww_ana * SF_ana

    # Build 10 coordinates per r value: x, x+-ex, x+-ey, x', x'+-ex, x'+-ey
    ops_names = ["S_F", "F_1", "F_2", "F_3", "F_WW", "ReFgg1", "F_gg2", "F_gg3", "F_gg4", "F_gg5"]
    out = {rv: {} for rv in r_arr}
    batch = 250
    for ir, rv in enumerate(r_arr):
        pts = [
            (rv / 2, 0.0), (rv / 2 + eps, 0.0), (rv / 2 - eps, 0.0), (rv / 2, eps), (rv / 2, -eps),
            (-rv / 2, 0.0), (-rv / 2 + eps, 0.0), (-rv / 2 - eps, 0.0), (-rv / 2, eps), (-rv / 2, -eps),
        ]
        px = np.array([p[0] for p in pts])[:, None]
        py = np.array([p[1] for p in pts])[:, None]
        cos_E = np.cos(px * KX[None, :] + py * KY[None, :])
        sin_E = np.sin(px * KX[None, :] + py * KY[None, :])
        acc = {nm: [] for nm in ops_names}
        n_batches = N_cfg // batch
        for _ in range(n_batches):
            V = np.broadcast_to(np.eye(Nc, dtype=np.complex128), (batch, 10, Nc, Nc)).copy()
            for _ in range(N_rap):
                u = rng.normal(size=(batch, dA, M)) * w_amp[None, None, :]
                v = rng.normal(size=(batch, dA, M)) * w_amp[None, None, :]
                c = np.einsum("bam,pm->bpa", u, cos_E) + np.einsum("bam,pm->bpa", v, sin_E)
                H = np.einsum("bpa,aij->bpij", c, t)
                V = batch_expm_hermitian(H) @ V
            Vx, Vxp = V[:, 0], V[:, 5]
            Vxd = np.swapaxes(Vx.conj(), -1, -2)
            Vxpd = np.swapaxes(Vxp.conj(), -1, -2)
            Ax1 = -1j * ((V[:, 1] - V[:, 2]) / (2 * eps)) @ Vxd
            Ax2 = -1j * ((V[:, 3] - V[:, 4]) / (2 * eps)) @ Vxd
            Axp1 = -1j * ((V[:, 6] - V[:, 7]) / (2 * eps)) @ Vxpd
            Axp2 = -1j * ((V[:, 8] - V[:, 9]) / (2 * eps)) @ Vxpd
            W = Vx @ Vxpd
            Wd = np.swapaxes(W.conj(), -1, -2)
            sf = np.trace(W, axis1=-2, axis2=-1) / Nc
            sfc = np.conj(sf)

            fww = np.einsum("bij,bji->b", Ax1, Axp1) + np.einsum("bij,bji->b", Ax2, Axp2)
            f1 = np.einsum("bij,bjk,bki->b", Ax1, W, Axp1) + np.einsum("bij,bjk,bki->b", Ax2, W, Axp2)
            f3 = np.einsum("bij,bjk,bki->b", Ax1, Axp1, W) + np.einsum("bij,bjk,bki->b", Ax2, Axp2, W)
            g2 = (np.einsum("bij,bji->b", Ax1, Wd) * np.einsum("bij,bji->b", Axp1, W)
                  + np.einsum("bij,bji->b", Ax2, Wd) * np.einsum("bij,bji->b", Axp2, W)) / Nc
            g4 = (np.einsum("bij,bjk,bkl,bli->b", Ax1, W, Axp1, Wd)
                  + np.einsum("bij,bjk,bkl,bli->b", Ax2, W, Axp2, Wd))
            g5 = (np.einsum("bij,bjk,bkl,bli->b", Ax1, Wd, Axp1, W)
                  + np.einsum("bij,bjk,bkl,bli->b", Ax2, Wd, Axp2, W))
            acc["S_F"].append(sf.real)
            acc["F_1"].append(f1.real)
            acc["F_2"].append((fww * sf).real)
            acc["F_3"].append(f3.real)
            acc["F_WW"].append(fww.real)
            acc["ReFgg1"].append((f1 * sfc).real)
            acc["F_gg2"].append(g2.real)
            acc["F_gg3"].append((fww * sf * sfc).real)
            acc["F_gg4"].append(g4.real)
            acc["F_gg5"].append(g5.real)
        n_eff = n_batches * batch
        for nm in ops_names:
            arr = np.concatenate(acc[nm])
            out[rv][nm] = {"mean": float(arr.mean()), "err": float(arr.std(ddof=1) / math.sqrt(n_eff))}
        out[rv]["analytic"] = {
            "S_F": float(SF_ana[ir]),
            "F_1": float(F1_ana[ir]),
            "F_2": float(F2_ana[ir]),
            "F_WW": float(Fww_ana[ir]),
            "G_k": float(G_k[ir]),
            "lapG": float(lapG[ir]),
            "dG_k": float(dG_k[ir]),
        }
    return out


# =============================================================================
# 4. Saturation-regime Möbius-coordinate 2D integral B_sat^(1,2)(r)
# =============================================================================

def compute_B_sat():
    def S_mv(r, Qs=1.0, Lam=0.241):
        rs = np.maximum(r, 1e-12)
        return np.exp(-0.25 * (rs * Qs)**2 * np.log(1.0 / (rs * Lam) + math.e))

    def dS_mv(r, Qs=1.0, Lam=0.241):
        rs = np.maximum(r, 1e-12)
        L = np.log(1.0 / (rs * Lam) + math.e)
        dL = -1.0 / (rs * (1.0 + math.e * rs * Lam))
        return -0.25 * Qs**2 * (2.0 * rs * L + rs**2 * dL) * np.exp(-0.25 * (rs * Qs)**2 * L)

    def S_exp(r, Qs=1.0):
        # Physical dipole satisfying triangle inequality S(r1)S(r2) <= S(r) everywhere
        c = 1.0 * Qs
        return (1.0 + c * r) * np.exp(-c * r)

    def dS_exp(r, Qs=1.0):
        c = 1.0 * Qs
        return -(c**2) * r * np.exp(-c * r)

    def eval_grid(r, N_g, u_max, S_fn, dS_fn):
        u = np.linspace(-u_max, u_max, N_g)
        th = np.linspace(0, 2 * math.pi, N_g, endpoint=False)
        du = u[1] - u[0]
        dth = 2 * math.pi / N_g
        U, TH = np.meshgrid(u, th, indexing="ij")
        w = np.exp(U + 1j * (TH + dth / 2))
        zc = (0.5 * r + 0.5 * r * w) / (1.0 - w)
        v1 = 0.5 * r - zc
        v2 = zc + 0.5 * r
        r1 = np.abs(v1)
        r2 = np.abs(v2)
        S12 = S_fn(r)
        B2 = float((1.0 / (4.0 * math.pi)) * np.sum(1.0 - S_fn(r1) * S_fn(r2) / S12) * du * dth)
        grad_dot = (dS_fn(r1) / np.maximum(r1, 1e-12)) * (-dS_fn(r2) / np.maximum(r2, 1e-12)) * (
            v1.real * v2.real + v1.imag * v2.imag
        )
        B1_unnorm = float((1.0 / (4.0 * math.pi)) * np.sum(-grad_dot) * du * dth)
        dr = 1e-5
        F1_val = float(-((S_fn(r + dr) - 2 * S_fn(r) + S_fn(r - dr)) / dr**2 + dS_fn(r) / r))
        return {"S_F": float(S12), "F_1": F1_val, "B2_sat": B2, "B1_unnorm": B1_unnorm, "B1_sat": B1_unnorm / F1_val if abs(F1_val) > 1e-6 else None}

    conv = []
    for N_g, u_max in [(120, 6.0), (240, 8.0), (360, 10.0), (480, 12.0)]:
        d = eval_grid(1.0, N_g, u_max, S_mv, dS_mv)
        conv.append({"N_g": N_g, "u_max": u_max, **d})

    r_vals = [0.1, 0.3, 0.6, 1.0, 1.5, 2.0, 2.5]
    mv_tab = [{"rQs": r, **eval_grid(r, 360, 10.0, S_mv, dS_mv)} for r in r_vals]
    exp_tab = [{"rQs": r, **eval_grid(r, 360, 10.0, S_exp, dS_exp)} for r in r_vals]
    return {"convergence_r1": conv, "MV_table": mv_tab, "Exp_table": exp_tab}


# =============================================================================
# 5. Numerical impact study: 2512.21466 scalar CSS vs exact NLL color-matrix CSS
# =============================================================================

Nc_f = 3
CF_f = 4.0 / 3.0
CA_f = 3.0
Nf_f = 3
beta0_f = (11.0 * CA_f - 2.0 * Nf_f) / 12.0  # 2512.21466 convention: 2.25
beta1_f = (17.0 * CA_f**2 - 5.0 * CA_f * Nf_f - 3.0 * CF_f * Nf_f) / 6.0  # 2-loop coeff in d a_s/d ln mu^2 = -(beta0/pi) a_s^2 - (beta1/(4pi^2)) a_s^3
LAMBDA_QCD = 0.241  # matched to 2512.21466 Lambda_IR = 0.241 GeV (n_f = 3)


def alpha_s_2loop(mu2: float) -> float:
    L = math.log(max(mu2, (1.1 * LAMBDA_QCD)**2) / LAMBDA_QCD**2)
    b0_4pi = beta0_f / math.pi  # (11CA-2Nf)/(12pi) = 9/(4pi)
    # Wait: d alpha_s / d ln mu^2 = - (b0) alpha_s^2 - (b1) alpha_s^3
    # where b0 = (11CA - 2Nf)/(12pi) = beta0_f/pi, b1 = (153 - 19Nf)/(24pi^2)
    b1_4pi = (153.0 - 19.0 * Nf_f) / (24.0 * math.pi**2)
    a1 = 1.0 / (b0_4pi * L)
    return a1 * (1.0 - (b1_4pi / b0_4pi**2) * math.log(L) / L)


def sudakov_integrals(b: float, Q2: float, b_max: float = 1.5):
    """Return (I_DL, I_SL) = int_{mu_b^2}^{Q^2} (d mu^2/mu^2) (alpha_s(mu)/(2pi)) [ln(Q^2/mu^2), 1]."""
    b_star = b / math.sqrt(1.0 + (b / b_max)**2)
    mu_b2 = (B0 / b_star)**2
    if mu_b2 >= Q2:
        return 0.0, 0.0
    t_lo, t_hi = math.log(mu_b2), math.log(Q2)
    i_dl = quad(lambda t: (alpha_s_2loop(math.exp(t)) / (2.0 * math.pi)) * (t_hi - t), t_lo, t_hi, epsrel=1e-9, limit=100)[0]
    i_sl = quad(lambda t: (alpha_s_2loop(math.exp(t)) / (2.0 * math.pi)), t_lo, t_hi, epsrel=1e-9, limit=100)[0]
    return i_dl, i_sl


def mv_analytic_tmds_for_impact(b: float, Qs2: float, Lam: float = 0.241):
    """
    Analytic Gaussian/MV-model 2-point correlators for impact study (same shape as 2512.21466
    MV^gamma with gamma=1, normalized with common factor so ratios are exact).
    Includes exact non-Abelian F_WW from MV (1101.0715) and exact G_2(r) = -nabla_r S_F . nabla_r S_F.
    Note: for F_3, F_gg4, F_gg5 we use our exact SU(3) MV lattice values interpolated at r*Qs!
    """
    r = max(b, 1e-8)
    L = math.log(1.0 / (r * Lam) + math.e)
    dL = -1.0 / (r * (1.0 + math.e * r * Lam))
    # Dipole exponent G(r) = (r^2 Qs^2 / (4 CF)) * L  so S_F = exp(-CF G) = exp(-(r^2 Qs^2/4) L)
    CF_G = 0.25 * (r * r * Qs2) * L
    G = CF_G / CF_f
    S_F = math.exp(-CF_G)
    d_CFG = 0.25 * Qs2 * (2.0 * r * L + r**2 * dL)
    d_G = d_CFG / CF_f
    dr = 1e-5
    r1, r2 = r + dr, max(r - dr, 1e-9)
    def CFG_fn(rv):
        return 0.25 * rv * rv * Qs2 * math.log(1.0 / (rv * Lam) + math.e)
    d2_CFG = (CFG_fn(r1) - 2 * CFG_fn(r) + CFG_fn(r2)) / (dr * dr) if r > 2 * dr else CFG_fn(r1) / (0.5 * dr * dr)
    lap_CFG = d2_CFG + d_CFG / r
    lap_G = lap_CFG / CF_f
    ratio_NA = (1.0 - math.exp(-Nc_f * G)) / (Nc_f * G) if Nc_f * G > 1e-12 else 1.0
    F_WW = (Nc_f * CF_f) * ratio_NA * lap_G
    F_1 = Nc_f * S_F * (lap_CFG - d_CFG**2)
    F_2 = F_WW * S_F
    # Exact large-Nc F_gg^(1,2,3) in MV (1101.0715 / 1503.03421):
    F_gg1 = F_1 * S_F
    # Recall G2 = Tr[Ax Wd] Tr[Axp W] / Nc = +(Nc / g^2) grad_x S_F(x-x') . grad_xp S_F(x-x')
    # Check: d/dx_i S_F = -d_CFG * r_i/r * S_F, d/dx'_i S_F = +d_CFG * r_i/r * S_F => dot = -(d_CFG)^2 * S_F^2
    # In 1101.0715 F_gg^(2) has opposite sign, so G2 = +Nc * (d_CFG)^2 * S_F^2? Wait check sign at small r:
    # G2 = Tr[Ax Wd]Tr[Axp W]/Nc: at V=exp(i c), Tr[Ax (1 - i c)] = -i Tr[Ax c] = -i/2 A^a c^a -> real part
    # (-i/2)(+i/2) = +1/4 <A_x c_x> <A_xp c_xp> = +1/4 <d_i c(x) c(x')> <d'_i c(x') c(x)> = +(dA/4) dG^2 * S_F^2!
    # Check ratio to F_1 = Nc * S_F * (lap_CFG - d_CFG^2): Wait at large Nc: F_gg1 = Nc * S_F^2 * (lap_CFG - d_CFG^2),
    # and G2 = +Nc * S_F^2 * d_CFG^2! Check LO(gg->qqbar) = (z^2+(1-z)^2) F_gg1 + 2z(1-z) G2:
    # At z=1/2: 0.5 F_gg1 + 0.5 G2 = 0.5 Nc S_F^2 * lap_CFG!
    # Check sign of F_gg2 in LO(gg->qqbar) of 1101.0715! For large r, lap_CFG -> +d_CFG^2*0, wait:
    # For S_F = exp(-a r^2): lap_CFG = 4 a, d_CFG^2 = 4 a^2 r^2.
    # F_1 = Nc S_F (4a - 4 a^2 r^2) = 4a Nc (1 - a r^2) e^{-a r^2}  (changes sign at a r^2 = 1!)
    # G2  = +Nc S_F^2 (4 a^2 r^2) > 0!
    # So at z=1/2, F_gg1 + G2 = 4a Nc e^{-2a r^2} > 0 EVERYWHERE! (POSITIVITY CONFIRMED!! Matches 1101.0715!)
    F_gg2 = Nc_f * (S_F**2) * (d_CFG**2)
    F_gg3 = F_WW * (S_F**2)
    return {"S_F": S_F, "F_1": F_1, "F_2": F_2, "F_WW": F_WW, "F_gg1": F_gg1, "F_gg2": F_gg2, "F_gg3": F_gg3}


def _compute_bsat_profile(b_vals, Qs2: float, Lam: float = 0.241, N_g: int = 160, u_max: float = 9.0):
    """
    Precompute singularity-free z != x saturation single-log kernels on a b-grid:
      B2_F2(b)  = F_WW(b) * (1/(4pi)) int du dth [S_F(b) - S_F(r1) S_F(r2)]  (= F_2(b) * B_sat^(2)(b))
      B1_un(b)  = (1/(4pi)) int du dth [-grad_x S_F(r1) . grad_xp S_F(r2)]   (in g=1 units, F_1 = Nc*(-lap S_F))
    Computing S_F(b) - S_F(r1)S_F(r2) directly avoids 0/0 cancellation when S_F(b) is small.
    """
    def S_f(r):
        rs = np.maximum(r, 1e-12)
        return np.exp(-0.25 * rs**2 * Qs2 * np.log(1.0 / (rs * Lam) + math.e))

    def dS_f(r):
        rs = np.maximum(r, 1e-12)
        L = np.log(1.0 / (rs * Lam) + math.e)
        dL = -1.0 / (rs * (1.0 + math.e * rs * Lam))
        return -0.25 * Qs2 * (2.0 * rs * L + rs**2 * dL) * np.exp(-0.25 * rs**2 * Qs2 * L)

    u = np.linspace(-u_max, u_max, N_g)
    th = np.linspace(0.0, 2.0 * math.pi, N_g, endpoint=False)
    du = u[1] - u[0]
    dth = 2.0 * math.pi / N_g
    U, TH = np.meshgrid(u, th, indexing="ij")
    w = np.exp(U + 1j * (TH + dth / 2.0))
    B2F2s, B1us = [], []
    for r in b_vals:
        if r < 1e-6:
            B2F2s.append(0.0)
            B1us.append(0.0)
            continue
        zc = (0.5 * r + 0.5 * r * w) / (1.0 - w)
        v1 = 0.5 * r - zc
        v2 = zc + 0.5 * r
        r1 = np.abs(v1)
        r2 = np.abs(v2)
        S12 = S_f(r)
        tmds = mv_analytic_tmds_for_impact(float(r), Qs2, Lam=Lam)
        b2_f2 = tmds["F_WW"] * float((1.0 / (4.0 * math.pi)) * np.sum(S12 - S_f(r1) * S_f(r2)) * du * dth)
        grad_dot = (dS_f(r1) / np.maximum(r1, 1e-12)) * (-dS_f(r2) / np.maximum(r2, 1e-12)) * (
            v1.real * v2.real + v1.imag * v2.imag
        )
        b1u = float((1.0 / (4.0 * math.pi)) * np.sum(-grad_dot) * du * dth)
        B2F2s.append(b2_f2)
        B1us.append(b1u)
    return np.array(B2F2s), np.array(B1us)


def verify_dilute_twist4_scaling() -> dict:
    """
    Verify exact O(G^2) (twist-4, (Q_s/q_perp)^2) small-r expansion of all 9 two-point Wilson-line
    operators at N_c=2,3,4 via exact bivariate polynomial arithmetic (machine precision), plus
    small-r coordinate-space and large-q_perp momentum-space (Euler-accelerated Hankel) scaling
    of operator differences and z != x saturation terms.
    """
    names = ["F_WW", "F_1", "F_2", "F_3", "F_gg1", "F_gg2", "F_gg3", "F_gg4", "F_gg5"]
    o4_max_err = {}
    o4_table_Nc3 = {}

    def pmul(A, B):
        return (
            A[0] @ B[0],
            A[0] @ B[1] + A[1] @ B[0],
            A[0] @ B[2] + A[2] @ B[0],
            A[0] @ B[3] + A[1] @ B[2] + A[2] @ B[1] + A[3] @ B[0],
        )

    def pdag(A):
        return tuple(m.conj().T for m in A)

    def ptr(A):
        return tuple(np.trace(m) for m in A)

    def smul(a, b):
        return (a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[2] * b[0],
                a[0] * b[3] + a[1] * b[2] + a[2] * b[1] + a[3] * b[0])

    def sconj(a):
        return tuple(np.conj(z) for z in a)

    for Nc in [2, 3, 4]:
        t = su_n_generators(Nc)
        dA = Nc * Nc - 1
        CF = (Nc * Nc - 1) / (2.0 * Nc)
        pred = {
            "F_WW":  (-Nc / 2.0,                   0.0),
            "F_1":   (-CF,                        -CF),
            "F_2":   (-Nc / 2.0 - CF,             -1.0 / (2.0 * Nc)),
            "F_3":   (-Nc - CF,                   +1.0 / (2.0 * Nc)),
            "F_gg1": (-2.0 * CF,                  -Nc / 2.0),
            "F_gg2": (+1.0 / Nc,                  +Nc / 2.0),
            "F_gg3": (-Nc / 2.0 - 2.0 * CF,       -1.0 / Nc),
            "F_gg4": (-Nc / 2.0,                   0.0),
            "F_gg5": (-2.5 * Nc,                  +Nc),
        }
        I = np.eye(Nc, dtype=np.complex128)
        Z = np.zeros((Nc, Nc), dtype=np.complex128)
        acc1 = {nm: 0.0 for nm in names}
        acc2 = {nm: 0.0 for nm in names}

        def eval_ops_xy(Vx, Vxp, Ax, Axp):
            W = pmul(Vx, pdag(Vxp))
            Wd = pdag(W)
            sf = tuple(z / Nc for z in ptr(W))
            sfc = sconj(sf)
            Fww = ptr(pmul(Ax, Axp))
            F1 = ptr(pmul(pmul(Ax, W), Axp))
            F3 = ptr(pmul(pmul(Ax, Axp), W))
            G2 = tuple(z / Nc for z in smul(ptr(pmul(Ax, Wd)), ptr(pmul(Axp, W))))
            G4 = ptr(pmul(pmul(Ax, W), pmul(Axp, Wd)))
            G5 = ptr(pmul(pmul(Ax, Wd), pmul(Axp, W)))
            return {
                "F_WW": Fww[3].real, "F_1": F1[3].real, "F_2": smul(Fww, sf)[3].real, "F_3": F3[3].real,
                "F_gg1": smul(F1, sfc)[3].real, "F_gg2": G2[3].real, "F_gg3": smul(smul(Fww, sf), sfc)[3].real,
                "F_gg4": G4[3].real, "F_gg5": G5[3].real,
            }

        for ordering in [1, 2]:
            for c in range(dA):
                tc = t[c]
                Ptc = (tc, Z, Z, Z)
                for e in range(dA):
                    te = t[e]
                    Vx1 = (I, 1j * te, Z, Z)
                    Vxp1 = (I, Z, 1j * te, Z)
                    Ax1 = pmul(pmul(Vx1, Ptc), pdag(Vx1)) if ordering == 1 else Ptc
                    Axp1 = pmul(pmul(Vxp1, Ptc), pdag(Vxp1)) if ordering == 1 else Ptc
                    o1 = eval_ops_xy(Vx1, Vxp1, Ax1, Axp1)
                    for nm in names:
                        acc1[nm] += -0.5 * o1[nm]
                    Vx2 = (I, 1j * te, Z, Z)
                    Vxp2 = (I, Z, 1j * tc, Z)
                    Pte = (te, Z, Z, Z)
                    Ax2 = pmul(pmul(Vx2, Ptc), pdag(Vx2)) if ordering == 1 else Ptc
                    Axp2 = Pte if ordering == 1 else pmul(pmul(Vxp2, Pte), pdag(Vxp2))
                    o2 = eval_ops_xy(Vx2, Vxp2, Ax2, Axp2)
                    for nm in names:
                        acc2[nm] += -0.5 * o2[nm]

        max_err = 0.0
        for nm in names:
            c1 = acc1[nm] / (Nc * CF)
            c2 = acc2[nm] / (Nc * CF)
            p1, p2 = pred[nm]
            max_err = max(max_err, abs(c1 - p1), abs(c2 - p2))
            if Nc == 3:
                o4_table_Nc3[nm] = {"c0": 0.0 if nm == "F_gg2" else 1.0, "c_G_lapG": float(c1), "c_dG2": float(c2)}
        assert max_err < 1e-12
        o4_max_err[str(Nc)] = float(max_err)

    # Small-r coordinate-space and large-q_perp momentum-space scaling (MV, Qs=1, Lam=0.241)
    r_bgrid = np.concatenate([np.geomspace(1e-4, 0.5, 60), np.linspace(0.52, 5.0, 60), np.linspace(5.2, 12.0, 20)])
    B2F2_arr, B1u_arr = _compute_bsat_profile(r_bgrid, 1.0, Lam=0.241, N_g=200, u_max=10.0)
    log_r_bgrid = np.log(r_bgrid)
    b2f2_spl = CubicSpline(log_r_bgrid, B2F2_arr)
    b1u_spl = CubicSpline(log_r_bgrid, Nc_f * B1u_arr)

    small_r_rows = []
    for rv in [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]:
        tmds = mv_analytic_tmds_for_impact(rv, 1.0)
        b2f2_v = float(b2f2_spl(math.log(rv)))
        nc_b1u_v = float(b1u_spl(math.log(rv)))
        small_r_rows.append({
            "rQs": rv,
            "F1_minus_F2_over_F1": float((tmds["F_1"] - tmds["F_2"]) / tmds["F_1"]),
            "F1_minus_Fww_over_F1": float((tmds["F_1"] - tmds["F_WW"]) / tmds["F_1"]),
            "Fg2_over_Fg1": float(tmds["F_gg2"] / tmds["F_gg1"]),
            "B2_sat": float(b2f2_v / tmds["F_2"]),
            "Nc_B1u_over_F1": float(nc_b1u_v / tmds["F_1"]),
        })

    zeros = jn_zeros(0, 65)
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)

    def euler_sum(terms):
        a = np.array(terms, dtype=float)
        k0 = min(15, len(a) // 2)
        s = float(np.sum(a[:k0]))
        d = a[k0:].copy()
        p = 0.5
        for _ in range(len(d)):
            s += p * d[0]
            d = d[1:] + d[:-1]
            p *= 0.5
        return s

    def hankel_euler(fn, q, n_zeros=60):
        pts = [0.0] + [zk / q for zk in zeros[:n_zeros]]
        terms = []
        for a, b in zip(pts[:-1], pts[1:]):
            # Subdivide the first interval [0, z_1/q] near r=0 for the MV ln(1/(r*Lam)) singularity
            sub_edges = [a, a + 0.02 * (b - a), a + 0.10 * (b - a), a + 0.35 * (b - a), b] if a == 0.0 else [a, b]
            val = 0.0
            for sa, sb in zip(sub_edges[:-1], sub_edges[1:]):
                rs = 0.5 * (sb - sa) * gl_x + 0.5 * (sb + sa)
                ws = 0.5 * (sb - sa) * gl_w
                fvals = np.array([fn(float(rv)) for rv in rs])
                val += float(np.sum(ws * rs * j0(q * rs) * fvals))
            terms.append(val)
        return euler_sum(terms) / (2.0 * math.pi)

    def eval_spl(spl, r):
        if r < r_bgrid[0] or r > r_bgrid[-1]:
            return 0.0
        return float(spl(math.log(r)))

    large_q_rows = []
    for q in [3.0, 5.0, 8.0, 12.0, 20.0]:
        hF1 = hankel_euler(lambda r: mv_analytic_tmds_for_impact(r, 1.0)["F_1"], q)
        hF2 = hankel_euler(lambda r: mv_analytic_tmds_for_impact(r, 1.0)["F_2"], q)
        hFww = hankel_euler(lambda r: mv_analytic_tmds_for_impact(r, 1.0)["F_WW"], q)
        hFg1 = hankel_euler(lambda r: mv_analytic_tmds_for_impact(r, 1.0)["F_gg1"], q)
        hFg2 = hankel_euler(lambda r: mv_analytic_tmds_for_impact(r, 1.0)["F_gg2"], q)
        hFg3 = hankel_euler(lambda r: mv_analytic_tmds_for_impact(r, 1.0)["F_gg3"], q)
        hB2F2 = hankel_euler(lambda r: eval_spl(b2f2_spl, r), q)
        hB1u = hankel_euler(lambda r: eval_spl(b1u_spl, r), q)
        large_q_rows.append({
            "q_over_Qs": q,
            "q2_F1": float(q**2 * hF1),
            "F1_minus_F2_over_F1": float((hF1 - hF2) / hF1),
            "q2_F1_minus_F2_over_F1": float(q**2 * (hF1 - hF2) / hF1),
            "F1_minus_Fww_over_F1": float((hF1 - hFww) / hF1),
            "q2_F1_minus_Fww_over_F1": float(q**2 * (hF1 - hFww) / hF1),
            "Fg2_over_Fg1": float(hFg2 / hFg1),
            "q2_Fg2_over_Fg1": float(q**2 * hFg2 / hFg1),
            "Fg1_minus_Fg3_over_Fg1": float((hFg1 - hFg3) / hFg1),
            "q2_Fg1_minus_Fg3_over_Fg1": float(q**2 * (hFg1 - hFg3) / hFg1),
            "B2F2_over_F1": float(hB2F2 / hF1),
            "q2_B2F2_over_F1": float(q**2 * hB2F2 / hF1),
            "NcB1u_over_F1": float(hB1u / hF1),
            "q2_NcB1u_over_F1": float(q**2 * hB1u / hF1),
        })

    return {
        "O_G2_all_Nc_max_err": o4_max_err,
        "O_G2_Nc3_table": o4_table_Nc3,
        "small_r_MV_table": small_r_rows,
        "large_q_MV_table": large_q_rows,
    }


def run_impact_study(lat_data: dict) -> dict:
    """
    Compare parton-level q_perp distributions, truncated RMS widths, HWHM, and R_pA(q_perp) for:
      (A) Scalar CSS of arXiv:2512.21466 (Q^2 = s_hat = P_T^2 / (z(1-z)))
      (B) Large-N_c z=x partial NLL CSS (planar-dipole exponentials, omitting z!=x saturation terms)
      (C) Finite-N_c (N_c=3) z=x partial 1-loop matched NLL CSS (exact M_T, M_U incl. F_3 / F_gg4 / 6-op gg->gg)
      (D) For qg*->qg: finite-N_c 1-loop matched NLL CSS INCLUDING the leading-N_c z!=x saturation single-log
          terms (B_sat^(2) and B_sat^(1)), with both running-alpha_s and fixed-alpha_s(mu_sat) scale choices.
    across qg*->qg, gg*->qqbar, and gg*->gg at P_T in {3,5,10,20} GeV, z in {0.15,0.3,0.5,0.7,0.85}.
    """
    # Parametrize F_3/F_2, F_gg4/F_WW, F_gg5/F_WW by S_F from SU(3) MV lattice table
    r_lat = sorted(lat_data.keys())
    sf_lat = np.array([lat_data[r]["S_F"]["mean"] for r in r_lat])
    f3_over_f2_lat = np.array([lat_data[r]["F_3"]["mean"] / lat_data[r]["F_2"]["mean"] for r in r_lat])
    f4_over_fww_lat = np.array([lat_data[r]["F_gg4"]["mean"] / lat_data[r]["F_WW"]["mean"] for r in r_lat])
    f5_over_fww_lat = np.array([lat_data[r]["F_gg5"]["mean"] / lat_data[r]["F_WW"]["mean"] for r in r_lat])
    order = np.argsort(sf_lat)
    sf_s = sf_lat[order]
    f3_f2_s = f3_over_f2_lat[order]
    f4_fww_s = f4_over_fww_lat[order]
    f5_fww_s = f5_over_fww_lat[order]

    # Precompute z != x saturation profiles for proton (Qs2=0.2) and nucleus (Qs2=1.0)
    b_sat_grid = np.concatenate([np.geomspace(1e-4, 0.2, 25), np.linspace(0.22, 3.0, 45), np.linspace(3.2, 10.5, 22)])
    B2F2_A, B1u_A = _compute_bsat_profile(b_sat_grid, 1.0, N_g=160, u_max=9.0)
    B2F2_p, B1u_p = _compute_bsat_profile(b_sat_grid, 0.2, N_g=160, u_max=9.0)
    sat_profiles = {1.0: (B2F2_A, B1u_A), 0.2: (B2F2_p, B1u_p)}

    def interp_sf(sf_val, arr):
        return float(np.interp(sf_val, sf_s, arr, left=arr[0], right=1.0))

    def channel_integrand(b, channel, P_T, z, Qs2, mode, b_max=1.5, c_np=0.0):
        s_hat = P_T**2 / (z * (1.0 - z))
        T_log = math.log(1.0 - z)
        U_log = math.log(z)
        i_dl, i_sl = sudakov_integrals(b, s_hat, b_max=b_max)
        tmds = mv_analytic_tmds_for_impact(b, Qs2)
        F1, F2, Fww = tmds["F_1"], tmds["F_2"], tmds["F_WW"]
        Fg1, Fg2, Fg3 = tmds["F_gg1"], tmds["F_gg2"], tmds["F_gg3"]
        sf = tmds["S_F"]
        F3 = F2 * interp_sf(sf, f3_f2_s)
        G4 = Fww * interp_sf(sf, f4_fww_s)
        G5 = Fww * interp_sf(sf, f5_fww_s)

        # Non-perturbative Sudakov from 2512.21466 (optional sensitivity check, default c_np=0 to isolate perturbative matching)
        s_np = 0.0
        if c_np > 0.0:
            b_star = b / math.sqrt(1.0 + (b / b_max)**2)
            pref = (3.0 * CA_f / CF_f) if channel == "gg_gg" else (2.0 + CA_f / CF_f)
            s_np = c_np * pref * (0.212 * 0.5 * b**2 + 0.84 * 0.5 * math.log(math.sqrt(s_hat / 2.4)) * math.log(b / b_star)) if s_hat > 2.4 and b > 1e-8 else 0.0

        # Base scalar Sudakov from 2512.21466 Eqs. (sqgqg, sgggg)
        if channel == "gg_gg":
            S_scal = (4.0 * CA_f) * i_dl - (6.0 * beta0_f) * i_sl + s_np
        else:
            S_scal = (2.0 * CA_f + 2.0 * CF_f) * i_dl - (3.0 * CF_f + 2.0 * beta0_f) * i_sl + s_np

        def safe_exp(x):
            return math.exp(max(min(x, 20.0), -80.0))

        # Scalar 2512 evaluated at Q^2 = P_T^2 (isolates scale shift vs genuine color-matrix mixing!)
        if mode == "scalar_PT":
            i_dl_p, i_sl_p = sudakov_integrals(b, P_T**2, b_max=b_max)
            if channel == "gg_gg":
                S_p = (4.0 * CA_f) * i_dl_p - (6.0 * beta0_f) * i_sl_p + s_np
            else:
                S_p = (2.0 * CA_f + 2.0 * CF_f) * i_dl_p - (3.0 * CF_f + 2.0 * beta0_f) * i_sl_p + s_np
            if channel == "qg_qg":
                lo_tot = ((3.0 * z - z + 1.0) * (3.0 * z + z - 1.0) / 6.0) * F1 + 1.5 * F2
            elif channel == "gg_qq":
                lo_tot = 1.5 * (z**2 + (1 - z)**2) * Fg1 + 3.0 * z * (1 - z) * Fg2 - (1.0 / 6.0) * Fww
            else:
                lo_tot = 9 * (z**2 + (1 - z)**2) * Fg1 + 18 * z * (1 - z) * Fg2 + 9 * Fg3 - 2 * Fww + G4 + G5
            return lo_tot * safe_exp(-S_p)

        if channel == "qg_qg":
            lo_f1_c = (3.0 * z - z + 1.0) * (3.0 * z + z - 1.0) / 6.0  # exact Nc=3
            lo_f1 = lo_f1_c * F1
            lo_f2 = 1.5 * F2
            lo_tot = lo_f1 + lo_f2
            if mode == "scalar_2512":
                return lo_tot * safe_exp(-S_scal)
            elif mode == "large_nc_nll":
                # Large-Nc z=x planar dipole shifts vs 2512 @ s_hat: F1 -> Nc*T, F2 -> Nc*(T+2U)
                return (lo_f1 * safe_exp(-S_scal - i_sl * Nc_f * T_log)
                        + lo_f2 * safe_exp(-S_scal - i_sl * Nc_f * (T_log + 2.0 * U_log)))
            elif mode == "large_nc_direct_PT":
                # Direct P_T^2 integration (differs from s_hat at NNLL O(alpha_s (T+U)^2))
                i_dl_p, i_sl_p = sudakov_integrals(b, P_T**2, b_max=b_max)
                sum_C = 2.0 * CA_f + 2.0 * CF_f
                S_p = sum_C * i_dl_p - (3.0 * CF_f + 2.0 * beta0_f) * i_sl_p + s_np
                S_d1 = S_p + i_sl_p * ((Nc_f - sum_C) * T_log + (0.0 - sum_C) * U_log)
                S_d2 = S_p + i_sl_p * ((Nc_f - sum_C) * T_log + (2.0 * Nc_f - sum_C) * U_log)
                return lo_f1 * safe_exp(-S_d1) + lo_f2 * safe_exp(-S_d2)
            elif mode == "finite_nc_nll":
                # Pole-free 1-loop matched finite-Nc (N_c=3) z=x partial NLL formula:
                #   e^{-S_scal} [ S_LO(b) - i_SL(b, s_hat) * (2 M_T T + 2 M_U U) ]
                dT = ((81 * z**2 - 9 + (1 - z)**2) / 18.0) * F1 + 4.0 * F2 + (1 - z) * F3
                dU = (-z**2 + z - 1.0) * F1 + 9.0 * F2 + z * F3
                return safe_exp(-S_scal) * (lo_tot - i_sl * (dT * T_log + dU * U_log))
            elif mode in ("finite_nc_nll_sat_run", "finite_nc_nll_sat_fix"):
                # Full qg*->qg: finite-Nc z=x + leading-Nc z!=x saturation single-log terms (Sec. 6):
                #   delta_sigma_sat = -(alpha_s Nc / pi) ln(P_T^2/mu_sat^2) [ (Nc/2) F_WW B2_tilde + lo_f1_c * Nc * B1_unnorm ]
                dT = ((81 * z**2 - 9 + (1 - z)**2) / 18.0) * F1 + 4.0 * F2 + (1 - z) * F3
                dU = (-z**2 + z - 1.0) * F1 + 9.0 * F2 + z * F3
                base = lo_tot - i_sl * (dT * T_log + dU * U_log)
                B2F2_arr, B1u_arr = sat_profiles[Qs2]
                b2f2_v = float(np.interp(b, b_sat_grid, B2F2_arr, left=0.0, right=0.0))
                b1u_v = float(np.interp(b, b_sat_grid, B1u_arr, left=0.0, right=0.0))
                b_star = b / math.sqrt(1.0 + (b / b_max)**2)
                mu_sat2 = max((B0 / b_star)**2, Qs2)
                if mode == "finite_nc_nll_sat_run":
                    i_sat = (quad(lambda t: alpha_s_2loop(math.exp(t)) / (2.0 * math.pi),
                                  math.log(mu_sat2), math.log(P_T**2), epsrel=1e-7, limit=100)[0]
                             if mu_sat2 < P_T**2 else 0.0)
                    pref_sat = 2.0 * Nc_f * i_sat
                else:
                    pref_sat = (alpha_s_2loop(mu_sat2) * Nc_f / math.pi) * max(math.log(P_T**2 / mu_sat2), 0.0)
                delta_sat = -pref_sat * (1.5 * b2f2_v + lo_f1_c * Nc_f * b1u_v)
                return safe_exp(-S_scal) * (base + delta_sat)
            elif mode == "finite_nc_no_F3":
                dT = ((81 * z**2 - 9 + (1 - z)**2) / 18.0) * F1 + 4.0 * F2
                dU = (-z**2 + z - 1.0) * F1 + 9.0 * F2
                return safe_exp(-S_scal) * (lo_tot - i_sl * (dT * T_log + dU * U_log))

        elif channel == "gg_qq":
            lo_f1 = 1.5 * (z**2 + (1 - z)**2) * Fg1
            lo_f2 = 3.0 * z * (1 - z) * Fg2
            lo_ww = -(1.0 / 6.0) * Fww
            lo_tot = lo_f1 + lo_f2 + lo_ww
            if mode == "scalar_2512":
                return lo_tot * safe_exp(-S_scal)
            elif mode == "large_nc_nll":
                return (1.5 * (1 - z)**2 * Fg1 * safe_exp(-S_scal - i_sl * 2 * Nc_f * U_log)
                        + 1.5 * z**2 * Fg1 * safe_exp(-S_scal - i_sl * 2 * Nc_f * T_log)
                        + lo_f2 * safe_exp(-S_scal - i_sl * Nc_f * (T_log + U_log))
                        + lo_ww * safe_exp(-S_scal))
            elif mode == "finite_nc_nll":
                dT = 9 * z**2 * Fg1 + 9 * z * (1 - z) * Fg2 - z * Fww - (1 - z) * G4
                dU = 9 * (1 - z)**2 * Fg1 + 9 * z * (1 - z) * Fg2 - (1 - z) * Fww - z * G4
                return safe_exp(-S_scal) * (lo_tot - i_sl * (dT * T_log + dU * U_log))

        elif channel == "gg_gg":
            lo_f1 = 9 * (z**2 + (1 - z)**2) * Fg1
            lo_f2 = 18 * z * (1 - z) * Fg2
            lo_f3 = 9 * Fg3
            lo_rest = -2 * Fww + G4 + G5
            lo_tot = lo_f1 + lo_f2 + lo_f3 + lo_rest
            if mode == "scalar_2512":
                return lo_tot * safe_exp(-S_scal)
            elif mode == "large_nc_nll":
                return (9 * z**2 * Fg1 * safe_exp(-S_scal - i_sl * 2 * Nc_f * T_log)
                        + 9 * (1 - z)**2 * Fg1 * safe_exp(-S_scal - i_sl * 2 * Nc_f * U_log)
                        + lo_f2 * safe_exp(-S_scal - i_sl * Nc_f * (T_log + U_log))
                        + (lo_f3 + lo_rest) * safe_exp(-S_scal - i_sl * 2 * Nc_f * (T_log + U_log)))
            elif mode == "finite_nc_nll":
                dT = (18 * (3 * z**2 + 2 * z - 2) * Fg1 - 18 * (z - 1) * (3 * z - 2) * Fg2
                      - 18 * (2 * z - 5) * Fg3 - 2 * (5 * z + 1) * Fww + 2 * (7 * z - 4) * G4 - 2 * (2 * z - 5) * G5)
                dU = (18 * (3 * z**2 - 8 * z + 3) * Fg1 - 18 * z * (3 * z - 1) * Fg2
                      + 18 * (2 * z + 3) * Fg3 + 2 * (5 * z - 6) * Fww - 2 * (7 * z - 3) * G4 + 2 * (2 * z + 3) * G5)
                return safe_exp(-S_scal) * (lo_tot - i_sl * (dT * T_log + dU * U_log))
        raise ValueError(f"Unknown channel/mode: {channel}/{mode}")

    def hankel_spec(q_grid, channel, P_T, z, Qs2, mode, b_grid_max=10.0, n_b=400, b_max=1.5, c_np=0.0):
        # Gauss-Legendre in b on [1e-4, b_grid_max] (integrand decays rapidly because of S_F(b) and Sudakov!)
        # Split [1e-4, 1.5] and [1.5, b_grid_max] for crisp high-q_perp accuracy
        x1, w1 = np.polynomial.legendre.leggauss(n_b // 2)
        b1 = 0.5 * (1.5 - 1e-4) * x1 + 0.5 * (1.5 + 1e-4)
        bw1 = 0.5 * (1.5 - 1e-4) * w1
        x2, w2 = np.polynomial.legendre.leggauss(n_b // 2)
        b2 = 0.5 * (b_grid_max - 1.5) * x2 + 0.5 * (b_grid_max + 1.5)
        bw2 = 0.5 * (b_grid_max - 1.5) * w2
        bs = np.concatenate([b1, b2])
        ws = np.concatenate([bw1, bw2])
        vals = np.array([channel_integrand(float(bv), channel, P_T, z, Qs2, mode, b_max=b_max, c_np=c_np) for bv in bs])
        out = []
        for q in q_grid:
            out.append(float(np.sum(ws * bs * j0(q * bs) * vals) / (2.0 * math.pi)))
        return np.array(out)

    def spec_stats(q_grid, spec):
        # Truncated RMS width on [q_min, q_max] using 2D weight q dq, and FWHM from peak
        wt = q_grid * np.maximum(spec, 0.0)
        norm = np.trapezoid(wt, q_grid) if hasattr(np, "trapezoid") else np.trapz(wt, q_grid)
        q2 = np.trapezoid(wt * q_grid**2, q_grid) if hasattr(np, "trapezoid") else np.trapz(wt * q_grid**2, q_grid)
        rms = math.sqrt(q2 / norm) if norm > 0 else 0.0
        peak = float(np.max(spec))
        half = 0.5 * peak
        above = np.where(spec >= half)[0]
        hwhm = float(q_grid[above[-1]]) if len(above) > 0 else 0.0
        if len(above) > 0 and above[-1] + 1 < len(q_grid):
            i = above[-1]
            frac = (spec[i] - half) / max(spec[i] - spec[i + 1], 1e-30)
            hwhm = float(q_grid[i] + frac * (q_grid[i + 1] - q_grid[i]))
        return {"peak": peak, "rms_q": rms, "hwhm": hwhm, "norm": float(norm)}

    q_grid = np.linspace(0.05, 8.0, 160)
    iq05 = int(np.argmin(np.abs(q_grid - 0.5)))
    iq10 = int(np.argmin(np.abs(q_grid - 1.0)))
    # Quadrature convergence check on qg_qg, P_T=10, z=0.5, Qs2=1.0
    conv_hankel = []
    for nb, bmax_g in [(200, 8.0), (400, 10.0), (600, 12.0)]:
        sp_v = hankel_spec(np.array([0.2, 0.5, 1.0, 2.0]), "qg_qg", 10.0, 0.5, 1.0, "finite_nc_nll", b_grid_max=bmax_g, n_b=nb)
        conv_hankel.append({"n_b": nb, "b_grid_max": bmax_g, "vals": sp_v.tolist()})

    # Full scan over channels, P_T, z (with Qs2_p = 0.2, Qs2_A = 1.0, A^{1/3}=5)
    summary_rows = []
    for ch in ["qg_qg", "gg_qq", "gg_gg"]:
        for P_T in [3.0, 5.0, 10.0, 20.0]:
            for z in [0.15, 0.30, 0.50, 0.70, 0.85]:
                if ch != "qg_qg" and z > 0.5:
                    continue  # symmetric under z <-> 1-z
                sp_p_sc = hankel_spec(q_grid, ch, P_T, z, 0.2, "scalar_2512")
                sp_p_pt = hankel_spec(q_grid, ch, P_T, z, 0.2, "scalar_PT")
                sp_p_ln = hankel_spec(q_grid, ch, P_T, z, 0.2, "large_nc_nll")
                sp_p_fn = hankel_spec(q_grid, ch, P_T, z, 0.2, "finite_nc_nll")
                sp_A_sc = hankel_spec(q_grid, ch, P_T, z, 1.0, "scalar_2512")
                sp_A_pt = hankel_spec(q_grid, ch, P_T, z, 1.0, "scalar_PT")
                sp_A_ln = hankel_spec(q_grid, ch, P_T, z, 1.0, "large_nc_nll")
                sp_A_fn = hankel_spec(q_grid, ch, P_T, z, 1.0, "finite_nc_nll")
                st_p_sc = spec_stats(q_grid, sp_p_sc)
                st_p_fn = spec_stats(q_grid, sp_p_fn)
                st_A_sc = spec_stats(q_grid, sp_A_sc)
                st_A_pt = spec_stats(q_grid, sp_A_pt)
                st_A_ln = spec_stats(q_grid, sp_A_ln)
                st_A_fn = spec_stats(q_grid, sp_A_fn)
                # Normalize R_pA = [sigma_A / Qs2_A] / [sigma_p / Qs2_p] (so -> 1 in dilute limit)
                rpa_sc = (sp_A_sc / 1.0) / np.maximum(sp_p_sc / 0.2, 1e-30)
                rpa_ln = (sp_A_ln / 1.0) / np.maximum(sp_p_ln / 0.2, 1e-30)
                rpa_fn = (sp_A_fn / 1.0) / np.maximum(sp_p_fn / 0.2, 1e-30)
                row = {
                    "channel": ch, "P_T": P_T, "z": z,
                    "peak_ratio_A_pt_vs_sc": float(st_A_pt["peak"] / st_A_sc["peak"]),
                    "peak_ratio_A_fn_vs_sc": float(st_A_fn["peak"] / st_A_sc["peak"]),
                    "peak_ratio_A_ln_vs_sc": float(st_A_ln["peak"] / st_A_sc["peak"]),
                    "peak_ratio_p_fn_vs_sc": float(st_p_fn["peak"] / st_p_sc["peak"]),
                    "rms_A_sc": st_A_sc["rms_q"], "rms_A_ln": st_A_ln["rms_q"], "rms_A_fn": st_A_fn["rms_q"],
                    "rms_shift_A_ln_pct": float(100.0 * (st_A_ln["rms_q"] - st_A_sc["rms_q"]) / st_A_sc["rms_q"]),
                    "rms_shift_A_pct": float(100.0 * (st_A_fn["rms_q"] - st_A_sc["rms_q"]) / st_A_sc["rms_q"]),
                    "hwhm_A_sc": st_A_sc["hwhm"], "hwhm_A_ln": st_A_ln["hwhm"], "hwhm_A_fn": st_A_fn["hwhm"],
                    "hwhm_shift_A_ln_pct": float(100.0 * (st_A_ln["hwhm"] - st_A_sc["hwhm"]) / max(st_A_sc["hwhm"], 1e-12)),
                    "hwhm_shift_A_pct": float(100.0 * (st_A_fn["hwhm"] - st_A_sc["hwhm"]) / max(st_A_sc["hwhm"], 1e-12)),
                    "RpA_q0p5_sc": float(rpa_sc[iq05]), "RpA_q0p5_ln": float(rpa_ln[iq05]), "RpA_q0p5_fn": float(rpa_fn[iq05]),
                    "RpA_q1p0_sc": float(rpa_sc[iq10]), "RpA_q1p0_ln": float(rpa_ln[iq10]), "RpA_q1p0_fn": float(rpa_fn[iq10]),
                    "RpA_q0p5_shift_ln_pct": float(100.0 * (rpa_ln[iq05] - rpa_sc[iq05]) / max(abs(rpa_sc[iq05]), 1e-12)),
                    "RpA_q0p5_shift_pct": float(100.0 * (rpa_fn[iq05] - rpa_sc[iq05]) / max(abs(rpa_sc[iq05]), 1e-12)),
                }
                if ch == "qg_qg":
                    sp_A_nof3 = hankel_spec(q_grid, ch, P_T, z, 1.0, "finite_nc_no_F3")
                    st_A_nof3 = spec_stats(q_grid, sp_A_nof3)
                    row["F3_peak_effect_pct"] = float(100.0 * (st_A_fn["peak"] - st_A_nof3["peak"]) / st_A_nof3["peak"])
                    # Include leading-Nc z != x saturation single-log terms for qg*->qg (running & fixed alpha_s)
                    sp_p_sr = hankel_spec(q_grid, ch, P_T, z, 0.2, "finite_nc_nll_sat_run")
                    sp_A_sr = hankel_spec(q_grid, ch, P_T, z, 1.0, "finite_nc_nll_sat_run")
                    sp_p_sf = hankel_spec(q_grid, ch, P_T, z, 0.2, "finite_nc_nll_sat_fix")
                    sp_A_sf = hankel_spec(q_grid, ch, P_T, z, 1.0, "finite_nc_nll_sat_fix")
                    st_A_sr = spec_stats(q_grid, sp_A_sr)
                    st_A_sf = spec_stats(q_grid, sp_A_sf)
                    rpa_sr = (sp_A_sr / 1.0) / np.maximum(sp_p_sr / 0.2, 1e-30)
                    rpa_sf = (sp_A_sf / 1.0) / np.maximum(sp_p_sf / 0.2, 1e-30)
                    row["peak_ratio_A_fnsat_run_vs_sc"] = float(st_A_sr["peak"] / st_A_sc["peak"])
                    row["peak_ratio_A_fnsat_fix_vs_sc"] = float(st_A_sf["peak"] / st_A_sc["peak"])
                    row["sat_run_peak_shift_vs_partial_pct"] = float(100.0 * (st_A_sr["peak"] - st_A_fn["peak"]) / st_A_fn["peak"])
                    row["sat_fix_peak_shift_vs_partial_pct"] = float(100.0 * (st_A_sf["peak"] - st_A_fn["peak"]) / st_A_fn["peak"])
                    row["rms_shift_A_fnsat_run_pct"] = float(100.0 * (st_A_sr["rms_q"] - st_A_sc["rms_q"]) / st_A_sc["rms_q"])
                    row["hwhm_shift_A_fnsat_run_pct"] = float(100.0 * (st_A_sr["hwhm"] - st_A_sc["hwhm"]) / max(st_A_sc["hwhm"], 1e-12))
                    row["hwhm_shift_A_fnsat_fix_pct"] = float(100.0 * (st_A_sf["hwhm"] - st_A_sc["hwhm"]) / max(st_A_sc["hwhm"], 1e-12))
                    row["RpA_q0p5_fnsat_run"] = float(rpa_sr[iq05])
                    row["RpA_q0p5_fnsat_fix"] = float(rpa_sf[iq05])
                    row["RpA_q0p5_shift_fnsat_run_pct"] = float(100.0 * (rpa_sr[iq05] - rpa_sc[iq05]) / max(abs(rpa_sc[iq05]), 1e-12))
                    row["RpA_q0p5_shift_fnsat_fix_pct"] = float(100.0 * (rpa_sf[iq05] - rpa_sc[iq05]) / max(abs(rpa_sc[iq05]), 1e-12))
                summary_rows.append(row)

    # Direct P_T^2 vs ln(s_hat) NNLL scale-choice spread in qg*->qg
    nnll_spread_rows = []
    for P_T, z in [(5.0, 0.50), (5.0, 0.30), (5.0, 0.15), (10.0, 0.50)]:
        st_sc = spec_stats(q_grid, hankel_spec(q_grid, "qg_qg", P_T, z, 1.0, "scalar_2512"))
        st_pt = spec_stats(q_grid, hankel_spec(q_grid, "qg_qg", P_T, z, 1.0, "scalar_PT"))
        st_ln = spec_stats(q_grid, hankel_spec(q_grid, "qg_qg", P_T, z, 1.0, "large_nc_nll"))
        st_dr = spec_stats(q_grid, hankel_spec(q_grid, "qg_qg", P_T, z, 1.0, "large_nc_direct_PT"))
        nnll_spread_rows.append({
            "P_T": P_T, "z": z,
            "pt_vs_sc": float(st_pt["peak"] / st_sc["peak"]),
            "ln_shat_vs_sc": float(st_ln["peak"] / st_sc["peak"]),
            "direct_PT2_vs_sc": float(st_dr["peak"] / st_sc["peak"]),
        })

    # Sensitivity check to b_max and C_NP at P_T=5, z=0.3, qg_qg (both z=x partial and +z!=x saturation)
    sens_rows = []
    for b_max, c_np in [(1.0, 0.0), (1.5, 0.0), (2.0, 0.0), (1.5, 2.3)]:
        st_sc = spec_stats(q_grid, hankel_spec(q_grid, "qg_qg", 5.0, 0.3, 1.0, "scalar_2512", b_max=b_max, c_np=c_np))
        st_fn = spec_stats(q_grid, hankel_spec(q_grid, "qg_qg", 5.0, 0.3, 1.0, "finite_nc_nll", b_max=b_max, c_np=c_np))
        st_sr = spec_stats(q_grid, hankel_spec(q_grid, "qg_qg", 5.0, 0.3, 1.0, "finite_nc_nll_sat_run", b_max=b_max, c_np=c_np))
        st_sf = spec_stats(q_grid, hankel_spec(q_grid, "qg_qg", 5.0, 0.3, 1.0, "finite_nc_nll_sat_fix", b_max=b_max, c_np=c_np))
        sens_rows.append({
            "b_max": b_max, "C_NP": c_np,
            "peak_ratio_fn_vs_sc": float(st_fn["peak"] / st_sc["peak"]),
            "peak_ratio_fnsat_run_vs_sc": float(st_sr["peak"] / st_sc["peak"]),
            "peak_ratio_fnsat_fix_vs_sc": float(st_sf["peak"] / st_sc["peak"]),
            "hwhm_sc": st_sc["hwhm"], "hwhm_fn": st_fn["hwhm"], "hwhm_fnsat_run": st_sr["hwhm"],
            "hwhm_shift_pct": float(100.0 * (st_fn["hwhm"] - st_sc["hwhm"]) / max(st_sc["hwhm"], 1e-12)),
            "hwhm_shift_fnsat_run_pct": float(100.0 * (st_sr["hwhm"] - st_sc["hwhm"]) / max(st_sc["hwhm"], 1e-12)),
        })

    # Verify exact 3x3 dilute matrix exponential exp(-L gamma^s) vs scalar-ratio exp(-L <M>/<S0>) in qg->qg
    S3 = np.diag([2 * 9 * 4 / 3, 5 * 4 / 3, 9 * 4 / 3])  # diag(24, 20/3, 12)
    MT3 = np.diag([3 + 4 / 3, 4 / 3, 4 / 3])
    MU3 = np.array([[0, 0, 1], [0, 1.5, 1.5], [2, 5 / 6, 1.5]])
    s_v, t_v, u_v = 1.0, -0.7, -0.3
    P_m = np.array([[1 / 6, 0.5, 0.5], [1 / 6, 0.5, -0.5]])
    v_qg = np.array([1.0, -0.3])
    H3 = P_m.T @ np.outer(v_qg, v_qg) @ P_m
    M_dil = MT3 * math.log(0.7) + MU3 * math.log(0.3)
    lo_d = float(np.trace(H3 @ S3))
    d1_d = float(np.trace(H3 @ S3 @ M_dil)) / lo_d
    mat_exp_scan = []
    for i_sl in [0.02, 0.05, 0.10, 0.20, 0.35]:
        exact_m = float(np.trace(H3 @ expm(-i_sl * M_dil.T) @ S3 @ expm(-i_sl * M_dil))) / lo_d
        ratio_m = math.exp(-2.0 * i_sl * d1_d)
        mat_exp_scan.append({"i_sl": i_sl, "mat_exp": exact_m, "ratio_exp": ratio_m, "diff_pct": 100.0 * (exact_m - ratio_m) / exact_m})

    # Verify exact i*pi Coulomb/Glauber phase cancellation at 1-loop for real symmetric S0 and real H0
    # gamma_s_full = (alpha_s/pi) [ MT T + MU U + i pi (MT_coul) ], where MT_coul = T1.T2 + T3.T4 is Hermitian symmetric!
    # In S0: -i pi S0 M_coul + i pi M_coul^T S0 = -i pi [S0 M_coul - (S0 M_coul)^T] -> vanishes when traced with symmetric H0!
    M_coul = -MT3 - MU3  # T1.T2 + T3.T4 = -(T1.T3+T2.T4) - (T1.T4+T2.T3) - (C1+C2+C3+C4)/2
    G_1loop = -1j * math.pi * (S3 @ M_coul - M_coul.T @ S3)
    coul_1loop_err = float(abs(np.trace(H3 @ G_1loop)))
    assert coul_1loop_err < 1e-13
    # At 2-loop: [gamma_s_real, gamma_s_coul] gives a real non-vanishing O(i_sl^2 pi^2) term!
    coul_scan = []
    for is_v in [0.01, 0.05, 0.10]:
        sh = float(np.trace(H3 @ (expm(-is_v * (M_dil + 1j * math.pi * M_coul).T) @ S3 @ expm(-is_v * (M_dil + 1j * math.pi * M_coul))
                                  - expm(-is_v * M_dil.T) @ S3 @ expm(-is_v * M_dil))).real) / lo_d
        coul_scan.append({"i_sl": is_v, "rel_shift": sh, "shift_over_isl2": sh / is_v**2})
    G_2loop_comm = coul_scan[-1]["rel_shift"]

    return {
        "q_grid_check": [float(q_grid[iq05]), float(q_grid[iq10])],
        "hankel_convergence": conv_hankel,
        "summary_rows": summary_rows,
        "nnll_direct_PT2_spread": nnll_spread_rows,
        "sensitivity_rows": sens_rows,
        "dilute_matrix_exp_vs_ratio_exp": mat_exp_scan,
        "coulomb_1loop_trace_err": coul_1loop_err,
        "coulomb_2loop_scan": coul_scan,
        "coulomb_2loop_i_sl_0p1_rel_shift": G_2loop_comm,
    }


def main():
    t0 = time.time()
    print("[1/6] Verifying exact finite-N_c CGC color algebra (qg->qg, qg->qgamma, z!=x)...")
    res_qg = verify_channel_qg()
    print("  qg z=x max errs:", res_qg["z_eq_x_max_err"])
    print("  qg z!=x max errs:", res_qg["z_neq_x_max_err"])
    print("  F3 rel residual vs 11 ops:", f"{res_qg['F3_rel_residual_vs_11_ops']:.4f}")

    print("[2/6] Verifying gg->qqbar and gg->gg exact finite-N_c closed forms & SU(3) identity...")
    res_gq = verify_channel_gg_qqbar()
    res_gg = verify_channel_gg_gg()
    print("  gg->qqbar max errs:", res_gq["z_eq_x_max_err"])
    print("  gg->gg max errs:", res_gg["max_err_closed_form"], "| SU(3) CH sigma_min:", f"{res_gg['su3_ch_sigma_min']:.2e}")

    print("[3/6] Running symbolic checks, DIS/photon-jet CSS checks, eikonal integrals, 1506.06170 audit...")
    res_sym = verify_exact_symbolic_and_prior()
    print("  qg LO/2MT/2MU verified; DIS separate CSS residual:", res_sym["dis_2405_separate_css_residual"],
          "| 1506.06170 H0 diff:", res_sym["1506_H0_qg_discrepancy"])
    print("  J(i,i) =", f"{res_sym['eikonal_Jii']:.12f}", "| J12 asymp err =", f"{res_sym['eikonal_J12_asymp_err']:.2e}")

    print("[4/6] Verifying exact O(G^2) twist-4 expansion & large-q_perp (Q_s/q_perp)^2 scaling...")
    res_tw4 = verify_dilute_twist4_scaling()
    print("  All-9-op O(G^2) exact polynomial max errs:", res_tw4["O_G2_all_Nc_max_err"])
    for row in res_tw4["large_q_MV_table"]:
        if row["q_over_Qs"] in [5.0, 12.0, 20.0]:
            print(f"    q/Qs={row['q_over_Qs']:4.1f}: q^2*(F1-F2)/F1={row['q2_F1_minus_F2_over_F1']:+.3f} | "
                  f"q^2*Fg2/Fg1={row['q2_Fg2_over_Fg1']:+.3f} | q^2*(B2F2)/F1={row['q2_B2F2_over_F1']:+.3f}")

    print("[5/6] Running exact SU(3) MV-model lattice convergence (N_rap=4,8,16,32) & full r-scan...")
    conv_mv = {}
    for n_rap in [4, 8, 16, 32]:
        d = mv_lattice_eval([0.8], Qs=2.0, m_ir=0.2, N_rap=n_rap, N_cfg=4000, eps=1e-5, seed=100 + n_rap)
        conv_mv[str(n_rap)] = d[0.8]
        print(f"  N_rap={n_rap:2d} (r=0.8, Qs=2): S_F={d[0.8]['S_F']['mean']:.4f} (ana {d[0.8]['analytic']['S_F']:.4f}) | "
              f"F1={d[0.8]['F_1']['mean']:.4f} F2={d[0.8]['F_2']['mean']:.4f} F3={d[0.8]['F_3']['mean']:.4f}")
    eps_check = {}
    for eps_v in [1e-4, 1e-5, 1e-6]:
        d = mv_lattice_eval([0.8], Qs=2.0, m_ir=0.2, N_rap=8, N_cfg=2000, eps=eps_v, seed=999)
        eps_check[f"{eps_v:.0e}"] = {"F_1": d[0.8]["F_1"], "F_2": d[0.8]["F_2"], "F_3": d[0.8]["F_3"]}
    r_scan = [0.2, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 1.8]
    lat_full = mv_lattice_eval(r_scan, Qs=2.0, m_ir=0.2, N_rap=16, N_cfg=6000, eps=1e-5, seed=20261225)
    f3_sep_summary = {}
    for rv in r_scan:
        d = lat_full[rv]
        d1 = d["F_3"]["mean"] - d["F_1"]["mean"]
        e1 = math.hypot(d["F_3"]["err"], d["F_1"]["err"])
        d2 = d["F_3"]["mean"] - d["F_2"]["mean"]
        e2 = math.hypot(d["F_3"]["err"], d["F_2"]["err"])
        f3_sep_summary[f"{2*rv:.2f}"] = {
            "F3_minus_F1": float(d1), "err_quad_F3_F1": float(e1), "sigma_F3_F1": float(abs(d1) / e1),
            "F3_minus_F2": float(d2), "err_quad_F3_F2": float(e2), "sigma_F3_F2": float(abs(d2) / e2),
        }
        print(f"    r={rv:.2f} (rQs={2*rv:.2f}, S_F={d['S_F']['mean']:.3f}): "
              f"F1={d['F_1']['mean']:+.3f}±{d['F_1']['err']:.3f}  "
              f"F2={d['F_2']['mean']:+.3f}±{d['F_2']['err']:.3f}  "
              f"F3={d['F_3']['mean']:+.3f}±{d['F_3']['err']:.3f}  "
              f"(F3-F1={d1:+.3f}, {abs(d1)/e1:.1f}σ)")
    # Linear interpolation of r*Qs where F_3 crosses F_1 (between rQs=2.00 and 2.50)
    d_lo = f3_sep_summary["2.00"]["F3_minus_F1"]
    d_hi = f3_sep_summary["2.50"]["F3_minus_F1"]
    rqs_cross = 2.00 + 0.50 * (-d_lo) / (d_hi - d_lo)

    print("[6/6] Computing Möbius B_sat^(1,2)(r) & MV-model numerical impact (incl. z!=x for qg*->qg)...")
    res_bsat = compute_B_sat()
    print("  B_sat convergence (rQs=1.0):", [(c["N_g"], round(c["B2_sat"], 6), round(c["B1_unnorm"], 6)) for c in res_bsat["convergence_r1"]])
    res_imp = run_impact_study(lat_full)
    print("  Key impact rows (P_T=5 and 10 GeV, z=0.3 and 0.5):")
    for row in res_imp["summary_rows"]:
        if row["P_T"] in [5.0, 10.0] and row["z"] in [0.30, 0.50]:
            extra = (f" | +sat(run/fix)={row['peak_ratio_A_fnsat_run_vs_sc']:.3f}/{row['peak_ratio_A_fnsat_fix_vs_sc']:.3f}"
                     f" ({row['sat_run_peak_shift_vs_partial_pct']:+.2f}%/{row['sat_fix_peak_shift_vs_partial_pct']:+.2f}%)"
                     f" | F3={row['F3_peak_effect_pct']:+.2f}%" if "F3_peak_effect_pct" in row else "")
            print(f"    {row['channel']} PT={row['P_T']:4.1f} z={row['z']:.2f}: "
                  f"partial fn/sc={row['peak_ratio_A_fn_vs_sc']:.3f} (ln/sc={row['peak_ratio_A_ln_vs_sc']:.3f}) | "
                  f"HWHM_A={row['hwhm_shift_A_pct']:+.2f}% | RpA(0.5)={row['RpA_q0p5_shift_pct']:+.2f}%{extra}")
    print("  Coulomb 1-loop err:", f"{res_imp['coulomb_1loop_trace_err']:.2e}",
          "| 2-loop rel shift (i_sl=0.1):", f"{res_imp['coulomb_2loop_i_sl_0p1_rel_shift']:+.5f}")

    # Save compact JSON artifacts
    with open(os.path.join(OUT_DIR, "algebra_checks.json"), "w") as f:
        json.dump({"qg": res_qg, "gg_qq": res_gq, "gg_gg": res_gg, "symbolic": res_sym}, f, indent=2)
    with open(os.path.join(OUT_DIR, "dilute_twist4.json"), "w") as f:
        json.dump(res_tw4, f, indent=2)
    with open(os.path.join(OUT_DIR, "mv_lattice.json"), "w") as f:
        json.dump({"convergence_N_rap": conv_mv, "eps_fd_check": eps_check,
                   "r_scan": {f"{k:.2f}": v for k, v in lat_full.items()},
                   "F3_separation": f3_sep_summary, "rQs_F3_crosses_F1": float(rqs_cross)}, f, indent=2)
    with open(os.path.join(OUT_DIR, "saturation_bsat.json"), "w") as f:
        json.dump(res_bsat, f, indent=2)
    with open(os.path.join(OUT_DIR, "impact_study.json"), "w") as f:
        json.dump(res_imp, f, indent=2)
    print(f"DONE in {time.time() - t0:.1f}s -> saved JSON files in {OUT_DIR}")


if __name__ == "__main__":
    main()
