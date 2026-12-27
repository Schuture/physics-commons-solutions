#!/usr/bin/env python3
"""
Complete, exact antisymmetrized 1p1h nuclear Schiff moment operator
A_T^{exact} (T = 0 isoscalar, T = 1 isovector, T = 2 isotensor) in the
(5pi + 6nu) valence hole space of 199Hg, including ALL omitted terms from
the direct proton-core neutron-only baseline (schiff_operator_1p1h.py):
  1. Exact finite-range Yukawa direct + exchange (charged-pion pi^+- and
     identical-nucleon) two-body matrix elements of V_PT^(T) (Types I, II, III).
  2. Exact 1-body valence-neutron hole operator A_T^(1b,nu)[208Pb] (6x6).
  3. Exact 1-body valence-proton hole operator A_T^(1b,pi)[208Pb] (5x5),
     including BOTH spectator (p-p, Types I & III) and participant (Types I & II
     in the coherent Z+N core mean field bar{g}_1 grad(rho_p + rho_n) vs
     (bar{g}_0 + 2 bar{g}_2) grad(rho_p - rho_n)).
  4. Exact 2-body valence proton-hole x neutron-hole operator A_T^(2b,pi-nu)
     (Types I & II, via exact spherical-tensor recoupling up to K_pi=4).
  5. Exact 2-body valence proton-hole x proton-hole operator A_T^(2b,pi-pi)
     (Types I & II).

Because S_z is proton-only, no 2-body nu-nu term exists in the 1p1h expansion,
so A_T^(1b,nu) + A_T^(1b,pi) + A_T^(2b,pi-nu) + A_T^(2b,pi-pi) relative to the
closed 208Pb core is mathematically complete for the perturbative 1p1h operator
(Yanase & Shimizu, PRC 102, 065502, 2020, Appendix A, without intermediate-state
re-orthogonalization).

Verification checks included in this script:
  - Machine-precision (~1e-14) Slater-determinant benchmarks on:
      207Tl (pi 2s1/2^-1, pi 1d3/2^-1) -> checks 1b_pi
      206Tl (pi 1d3/2^-1 x nu 2p1/2^-1) -> checks 1b_pi + 1b_nu + 2b_pi-nu
      206Hg (pi 2s1/2^-1 x pi 1d3/2^-1) -> checks 1b_pi + 2b_pi-pi
  - Machine-precision (~1e-16) spherical-tensor reconstruction check on 2b_pi-nu.
  - Machine-precision (~1e-15) Wigner-Eckart check (M=0 vs M=1) on 2b_pi-pi.
  - Exact HO completeness check N_max_p = 8 -> 10, radial mesh n_r = 140 -> 180,
    and pion-mass sensitivity m_pi = 138.039 vs 139.570 MeV.
  - Coupled n_keep convergence (10 -> 14 -> 20 for JPCS 1643; 12 -> 20 for Cal-LSSM)
    and proton J_pi = 0+, 2+ vs 0+, 1+, 2+ (unshifted and +1.2 MeV shifted).
  - Full pi x nu projection of spherical SkM* HFB onto coupled JPCS 1643 and
    coupled Cal-LSSM with the complete (A_0, A_1, A_2) operator.
"""

import json
import math
import os
import time
import numpy as np
from scipy.linalg import eigh
from scipy.special import spherical_in, spherical_kn, eval_genlaguerre, gammaln

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

from schiff_operator_1p1h import (
    cg, red_C_spin_indep, ho_radial, ho_r2_diag, nilsson_energy, HBARC, MN
)
from common_basis_ptsm import (
    NU_ORBS_JPCS, PI_ORBS_JPCS,
    build_two_hole_J_safe, compute_Q_matrix_between_J,
    build_exact_truncated_neutron_space, solve_neutron_system,
    eval_neutron_1b_op, apply_onebody_in_product_space, build_onebody_q_m,
)
from coupled_ptsm_and_projection import (
    eval_coupled_1b_neutron_op, build_skyrme_bcs_state_in_hole_basis,
    compute_exact_projected_norm_and_overlaps,
)
from analysis_bounds import LSSM_1, LSSM_2, TARGETS


def build_single_particle_shells(A=199, N_max_p=8):
    """Build proton (Core Z<=50, Valence 50<Z<=82, Above Z>82) and occupied neutron
    (Core N<=82, Valence 82<N<=126) HO/Nilsson single-particle shells."""
    val_p_set = {(0, 4, 3.5), (1, 2, 2.5), (1, 2, 1.5), (2, 0, 0.5), (0, 5, 5.5)}
    val_n_set = {(0, 5, 4.5), (1, 3, 3.5), (1, 3, 2.5), (2, 1, 1.5), (2, 1, 0.5), (0, 6, 6.5)}

    p_core, p_val, p_above = [], [], []
    for N_sh in range(N_max_p + 1):
        for l in range(N_sh, -1, -2):
            n = (N_sh - l) // 2
            js = [0.5] if l == 0 else [l + 0.5, l - 0.5]
            for j in js:
                qn = (n, l, j)
                o = dict(n=n, l=l, j=j, qn=qn, N=N_sh, e=nilsson_energy(n, l, j, A), deg=int(round(2 * j + 1)))
                if qn in val_p_set:
                    p_val.append(o)
                elif N_sh <= 3 or qn == (0, 4, 4.5):
                    p_core.append(o)
                else:
                    p_above.append(o)
    assert sum(o["deg"] for o in p_core) == 50
    assert sum(o["deg"] for o in p_val) == 32

    n_core, n_val = [], []
    for N_sh in range(7):
        for l in range(N_sh, -1, -2):
            n = (N_sh - l) // 2
            js = [0.5] if l == 0 else [l + 0.5, l - 0.5]
            for j in js:
                qn = (n, l, j)
                o = dict(n=n, l=l, j=j, qn=qn, N=N_sh, e=nilsson_energy(n, l, j, A), deg=int(round(2 * j + 1)))
                if qn in val_n_set:
                    n_val.append(o)
                elif N_sh <= 4 or qn == (0, 5, 5.5):
                    n_core.append(o)
    assert sum(o["deg"] for o in n_core) == 82
    assert sum(o["deg"] for o in n_val) == 44
    return p_core, p_val, p_above, n_core, n_val


def build_fast_tbme_helper(orbs_all, r, dr, b, m_pi_MeV=138.039, contact=False, L_max=10):
    """Exact multipole Yukawa/contact spatial-spin TBME helper using the exact
    integration-by-parts + Dirac identity (sigma . r_hat) Y_{ljm} = -Y_{l_tilde,jm}."""
    m_fm = m_pi_MeV / HBARC
    n_r = len(r)
    w_r = r * r * dr
    R_map, DR_map = {}, {}
    for o in orbs_all:
        key = (o["n"], o["l"], o["j"])
        if key not in R_map:
            n, l, j = key
            R = ho_radial(n, l, r, b)
            x = r / b
            norm = math.sqrt(2.0 * math.exp(gammaln(n + 1) - gammaln(n + l + 1.5)) / (b**3))
            dR = ((l / r) - (r / (b * b))) * R
            if n >= 1:
                dR += norm * (x**l) * np.exp(-0.5 * x * x) * (-2.0 * x / b) * eval_genlaguerre(n - 1, l + 1.5, x * x)
            kap = int(round((l - j) * (2 * j + 1)))
            R_map[key] = R
            DR_map[key] = dR + ((1.0 + kap) / r) * R

    gL_map = {}
    if not contact:
        r1, r2 = r[:, None], r[None, :]
        rl, rg = np.minimum(r1, r2), np.maximum(r1, r2)
        for L in range(L_max + 1):
            gL_map[L] = (2 * L + 1) * (2.0 / math.pi) * m_fm * spherical_in(L, m_fm * rl) * spherical_kn(L, m_fm * rg)
    else:
        for L in range(L_max + 1):
            gL_map[L] = (2 * L + 1) / (m_fm * m_fm)

    redC_cache = {}
    def get_redC(l1, j1, l2, j2, L):
        k = (l1, int(round(2 * j1)), l2, int(round(2 * j2)), L)
        if k not in redC_cache:
            redC_cache[k] = red_C_spin_indep(0, l1, j1, 0, l2, j2, L)
        return redC_cache[k]

    rho_cache, s_cache = {}, {}
    def get_rho_red(a, c, L):
        k = (a, c, L)
        if k not in rho_cache:
            rc = get_redC(a[1], a[2], c[1], c[2], L)
            rho_cache[k] = None if abs(rc) < 1e-14 else (R_map[a] * R_map[c] * rc)
        return rho_cache[k]

    def get_s_red(a, c, L):
        k = (a, c, L)
        if k not in s_cache:
            lta, ltc = int(round(2 * a[2] - a[1])), int(round(2 * c[2] - c[1]))
            rc1 = get_redC(a[1], a[2], ltc, c[2], L)
            rc2 = get_redC(lta, a[2], c[1], c[2], L)
            if abs(rc1) < 1e-14 and abs(rc2) < 1e-14:
                s_cache[k] = None
            else:
                v = np.zeros(n_r)
                if abs(rc1) > 1e-14:
                    v -= R_map[a] * DR_map[c] * rc1
                if abs(rc2) > 1e-14:
                    v -= DR_map[a] * R_map[c] * rc2
                s_cache[k] = v
        return s_cache[k]

    rad_I_cache = {}
    def get_rad_I(a, c, b_q, d, L):
        k = (a, c, b_q, d, L)
        if k not in rad_I_cache:
            s_ac = get_s_red(a, c, L)
            r_bd = get_rho_red(b_q, d, L)
            if s_ac is not None and r_bd is not None:
                i1 = float((s_ac * w_r) @ gL_map[L] @ (r_bd * w_r)) if not contact else float(gL_map[L] * np.sum(s_ac * r_bd * w_r))
            else:
                i1 = 0.0
            r_ac = get_rho_red(a, c, L)
            s_bd = get_s_red(b_q, d, L)
            if r_ac is not None and s_bd is not None:
                i2 = float((r_ac * w_r) @ gL_map[L] @ (s_bd * w_r)) if not contact else float(gL_map[L] * np.sum(r_ac * s_bd * w_r))
            else:
                i2 = 0.0
            rad_I_cache[k] = (i1, i2)
        return rad_I_cache[k]

    def tbme_sig_grad(a, ma, b_q, mb, c, mc, d, md, sign_s2):
        if abs((ma + mb) - (mc + md)) > 1e-9:
            return 0.0
        M = ma - mc
        if (a[1] + b_q[1] + c[1] + d[1]) % 2 == 0:
            return 0.0
        L_lo = int(round(max(abs(M), abs(a[2] - c[2]), abs(b_q[2] - d[2]))))
        L_hi = int(round(min(L_max, a[2] + c[2], b_q[2] + d[2])))
        if L_lo > L_hi:
            return 0.0
        val = 0.0
        sgn_M = -1.0 if (int(round(abs(M))) % 2 == 1) else 1.0
        inv_norm = 1.0 / math.sqrt((2 * a[2] + 1) * (2 * b_q[2] + 1))
        for L in range(L_lo, L_hi + 1):
            c1 = cg(c[2], mc, L, M, a[2], ma)
            if abs(c1) < 1e-14:
                continue
            c2 = cg(d[2], md, L, -M, b_q[2], mb)
            if abs(c2) < 1e-14:
                continue
            i1, i2 = get_rad_I(a, c, b_q, d, L)
            if i1 != 0.0 or i2 != 0.0:
                val += sgn_M * inv_norm * c1 * c2 * (-i1 + sign_s2 * i2)
        return val

    return dict(tbme_sig_grad=tbme_sig_grad, R_map=R_map)


def v_antisym_T(tbme, a, ma, ta, b, mb, tb, c, mc, tc, d, md, td):
    """Exact antisymmetrized <a b | V_T | c d>_A = <a b | V_T | c d> - <a b | V_T | d c>
    in Engel/Ban/Yanase-Shimizu convention (tau_z(p)=-1, tau_z(n)=+1; F0=+1, F1=-1/2, F2=+1)."""
    out = np.zeros(3)
    if ta == tc and tb == td:
        if ta == tb:
            dm = tbme(a, ma, b, mb, c, mc, d, md, -1)
            em = tbme(a, ma, b, mb, d, md, c, mc, -1)
            out[0] += +1.0 * (dm - em)
            out[1] += (-ta) * (dm - em)
            out[2] += +2.0 * (dm - em)
        else:
            dm = tbme(a, ma, b, mb, c, mc, d, md, -1)
            dp = tbme(a, ma, b, mb, c, mc, d, md, +1)
            em = tbme(a, ma, b, mb, d, md, c, mc, -1)
            out[0] += -1.0 * dm - 2.0 * em
            out[1] += (-ta) * dp
            out[2] += -2.0 * dm + 2.0 * em
    elif ta == td and tb == tc and ta != tb:
        dm = tbme(a, ma, b, mb, c, mc, d, md, -1)
        em = tbme(a, ma, b, mb, d, md, c, mc, -1)
        ep = tbme(a, ma, b, mb, d, md, c, mc, +1)
        out[0] += +2.0 * dm + 1.0 * em
        out[1] += +ta * ep
        out[2] += -2.0 * dm + 2.0 * em
    return out


def build_exact_pb_1p1h_system(A=199, N_max_p=8, n_r=140, m_pi_MeV=138.039, contact=False,
                               r2_ch_Z=80, p_hole_occ=None, n_hole_occ=None):
    """Build exact 1b_nu (6x6), 1b_pi (5x5), 2b_pinu, and 2b_pipi 1p1h Schiff operators.
    When p_hole_occ=None and n_hole_occ=None, operators are exact normal-ordered relative to
    closed 208Pb (used for complete exact 1b+2b evaluation with zero double counting)."""
    hw = 41.0 * A**(-1.0 / 3.0)
    b = math.sqrt(HBARC**2 / (MN * hw))
    r_max = 18.0
    dr = r_max / n_r
    r = (np.arange(n_r) + 0.5) * dr

    p_core, p_val_raw, p_above, n_core, n_val_raw = build_single_particle_shells(A, N_max_p)
    nu_order = [(0, 5, 4.5), (1, 3, 3.5), (1, 3, 2.5), (2, 1, 1.5), (2, 1, 0.5), (0, 6, 6.5)]
    nu_names = ["0h9/2", "1f7/2", "1f5/2", "2p3/2", "2p1/2", "0i13/2"]
    pi_order = [(2, 0, 0.5), (1, 2, 1.5), (0, 5, 5.5), (1, 2, 2.5), (0, 4, 3.5)]
    pi_names = ["2s1/2", "1d3/2", "0h11/2", "1d5/2", "0g7/2"]
    p_val = [{o["qn"]: o for o in p_val_raw}[q] for q in pi_order]
    n_val = [{o["qn"]: o for o in n_val_raw}[q] for q in nu_order]

    p_hole_r2 = {(2, 0, 0.5): 2.0} if r2_ch_Z == 80 else {}
    Z_eff = 82.0 - sum(p_hole_r2.values())
    r2_ch = (sum(o["deg"] * ho_r2_diag(o["n"], o["l"], b) for o in p_core)
             + sum((o["deg"] - p_hole_r2.get(o["qn"], 0.0)) * ho_r2_diag(o["n"], o["l"], b) for o in p_val)) / Z_eff

    p_ho = {} if p_hole_occ is None else p_hole_occ
    n_ho = {} if n_hole_occ is None else n_hole_occ

    all_orbs = p_core + p_val + p_above + n_core + n_val
    helper = build_fast_tbme_helper(all_orbs, r, dr, b, m_pi_MeV=m_pi_MeV, contact=contact, L_max=10)
    tbme = helper["tbme_sig_grad"]
    R_map = helper["R_map"]
    pref = (HBARC**2) / (8.0 * math.pi * MN) * 100.0

    rad_S_cache = {}
    def s_me(o1, m1, o2, m2):
        if abs(m1 - m2) > 1e-9 or abs(o1["l"] - o2["l"]) != 1 or abs(o1["j"] - o2["j"]) > 1.0:
            return 0.0
        k = (o1["qn"], o2["qn"])
        if k not in rad_S_cache:
            rad_S_cache[k] = (0.1 * float(np.sum(R_map[o1["qn"]] * R_map[o2["qn"]] * (r**3) * (r**2 - (5.0 / 3.0) * r2_ch)) * dr)
                              * red_C_spin_indep(0, o1["l"], o1["j"], 0, o2["l"], o2["j"], 1))
        return rad_S_cache[k] * (1.0 / math.sqrt(2 * o1["j"] + 1)) * cg(o2["j"], m2, 1, 0, o1["j"], m1)

    p_occ_orbs = [(o, 1.0) for o in p_core] + [(o, 1.0 - p_ho.get(o["qn"], 0.0) / o["deg"]) for o in p_val]
    n_occ_orbs = [(o, 1.0) for o in n_core] + [(o, 1.0 - n_ho.get(o["qn"], 0.0) / o["deg"]) for o in n_val]

    core_U_cache = {}
    def get_core_U_p(o_p, o_h):
        if abs(o_p["j"] - o_h["j"]) > 1e-6 or abs(o_p["l"] - o_h["l"]) != 1:
            return np.zeros(3)
        k = (o_p["qn"], o_h["qn"])
        if k not in core_U_cache:
            val = np.zeros(3)
            for oc, fc in p_occ_orbs:
                if fc <= 1e-12:
                    continue
                for mc in np.arange(-oc["j"], oc["j"] + 0.1, 1.0):
                    val += fc * v_antisym_T(tbme, o_p["qn"], 0.5, -1, oc["qn"], mc, -1, o_h["qn"], 0.5, -1, oc["qn"], mc, -1)
            for oc, fc in n_occ_orbs:
                if fc <= 1e-12:
                    continue
                for mc in np.arange(-oc["j"], oc["j"] + 0.1, 1.0):
                    val += fc * v_antisym_T(tbme, o_p["qn"], 0.5, -1, oc["qn"], mc, +1, o_h["qn"], 0.5, -1, oc["qn"], mc, +1)
            core_U_cache[k] = val
        return core_U_cache[k]

    ph_pairs_nu = []
    for h in p_core:
        for p in p_above:
            if abs(p["l"] - h["l"]) == 1 and abs(p["j"] - h["j"]) <= 1.0:
                ph_pairs_nu.append((h, p, 1.0, "III"))
        for p in p_val:
            fp_hole = p_ho.get(p["qn"], 0.0) / p["deg"]
            if fp_hole > 1e-12 and abs(p["l"] - h["l"]) == 1 and abs(p["j"] - h["j"]) <= 1.0:
                ph_pairs_nu.append((h, p, fp_hole, "II"))
    for h in p_val:
        fh = 1.0 - p_ho.get(h["qn"], 0.0) / h["deg"]
        if fh > 1e-12:
            for p in p_above:
                if abs(p["l"] - h["l"]) == 1 and abs(p["j"] - h["j"]) <= 1.0:
                    ph_pairs_nu.append((h, p, fh, "I"))

    mat_nu = np.zeros((3, 6, 6))
    for i, oi in enumerate(n_val):
        for k in range(i, 6):
            ok = n_val[k]
            if (oi["l"] + ok["l"]) % 2 != 0 or abs(oi["l"] - ok["l"]) > 2 or abs(oi["j"] - ok["j"]) > 1.0:
                continue
            acc = np.zeros(3)
            for h, p, w_ph, _ in ph_pairs_nu:
                dE = p["e"] - h["e"]
                m_max = min(h["j"], p["j"])
                for mh in np.arange(-m_max, m_max + 0.1, 1.0):
                    s_hp = s_me(h, mh, p, mh)
                    if abs(s_hp) < 1e-14:
                        continue
                    v1 = v_antisym_T(tbme, p["qn"], mh, -1, oi["qn"], 0.5, +1, h["qn"], mh, -1, ok["qn"], 0.5, +1)
                    if i == k:
                        acc += (-2.0 * w_ph * s_hp * pref / dE) * v1
                    else:
                        v2 = v_antisym_T(tbme, p["qn"], mh, -1, ok["qn"], 0.5, +1, h["qn"], mh, -1, oi["qn"], 0.5, +1)
                        acc += (-1.0 * w_ph * s_hp * pref / dE) * (v1 + v2)
            mat_nu[:, i, k] = mat_nu[:, k, i] = acc

    mat_pi = np.zeros((3, 5, 5))
    mat_pi_spec = np.zeros((3, 5, 5))
    mat_pi_part1 = np.zeros((3, 5, 5))
    mat_pi_part2 = np.zeros((3, 5, 5))
    for i, oi in enumerate(p_val):
        for k in range(i, 5):
            ok = p_val[k]
            if (oi["l"] + ok["l"]) % 2 != 0 or abs(oi["l"] - ok["l"]) > 2 or abs(oi["j"] - ok["j"]) > 1.0:
                continue
            accS, acc1, acc2 = np.zeros(3), np.zeros(3), np.zeros(3)
            for h, p, w_ph, tp in ph_pairs_nu:
                if tp == "II":
                    continue
                dE = p["e"] - h["e"]
                m_max = min(h["j"], p["j"])
                for mh in np.arange(-m_max, m_max + 0.1, 1.0):
                    s_hp = s_me(h, mh, p, mh)
                    if abs(s_hp) < 1e-14:
                        continue
                    v1 = v_antisym_T(tbme, p["qn"], mh, -1, oi["qn"], 0.5, -1, h["qn"], mh, -1, ok["qn"], 0.5, -1)
                    if i == k:
                        accS += (-2.0 * w_ph * s_hp * pref / dE) * v1
                    else:
                        v2 = v_antisym_T(tbme, p["qn"], mh, -1, ok["qn"], 0.5, -1, h["qn"], mh, -1, oi["qn"], 0.5, -1)
                        accS += (-1.0 * w_ph * s_hp * pref / dE) * (v1 + v2)
            for p in p_above:
                if abs(p["j"] - ok["j"]) < 1e-6 and abs(p["l"] - ok["l"]) == 1:
                    s1 = s_me(oi, 0.5, p, 0.5)
                    if abs(s1) > 1e-14:
                        acc1 += (-1.0 * s1 * pref / (p["e"] - 0.5 * (oi["e"] + ok["e"]))) * get_core_U_p(p, ok)
                if abs(p["j"] - oi["j"]) < 1e-6 and abs(p["l"] - oi["l"]) == 1:
                    s2 = s_me(ok, 0.5, p, 0.5)
                    if abs(s2) > 1e-14:
                        acc1 += (-1.0 * s2 * pref / (p["e"] - 0.5 * (oi["e"] + ok["e"]))) * get_core_U_p(p, oi)
            ph_hole = (-1)**int(round(oi["j"] + ok["j"] - 1.0))
            for h in p_core:
                if abs(h["j"] - ok["j"]) < 1e-6 and abs(h["l"] - ok["l"]) == 1:
                    s1 = s_me(h, -0.5, oi, -0.5)
                    if abs(s1) > 1e-14:
                        acc2 += ph_hole * (-1.0 * s1 * pref / (0.5 * (oi["e"] + ok["e"]) - h["e"])) * get_core_U_p(ok, h)
                if abs(h["j"] - oi["j"]) < 1e-6 and abs(h["l"] - oi["l"]) == 1:
                    s2 = s_me(h, -0.5, ok, -0.5)
                    if abs(s2) > 1e-14:
                        acc2 += ph_hole * (-1.0 * s2 * pref / (0.5 * (oi["e"] + ok["e"]) - h["e"])) * get_core_U_p(oi, h)
            mat_pi_spec[:, i, k] = mat_pi_spec[:, k, i] = accS
            mat_pi_part1[:, i, k] = mat_pi_part1[:, k, i] = acc1
            mat_pi_part2[:, i, k] = mat_pi_part2[:, k, i] = acc2
            mat_pi[:, i, k] = mat_pi[:, k, i] = accS + acc1 + acc2

    p_above_nbr = [[p for p in p_above if abs(p["l"] - o["l"]) == 1 and abs(p["j"] - o["j"]) <= 1.0] for o in p_val]
    p_core_nbr = [[h for h in p_core if abs(h["l"] - o["l"]) == 1 and abs(h["j"] - o["j"]) <= 1.0] for o in p_val]

    def W_2b_pinu(ia, ma, ib, mb, ic, mc, id_, md):
        oa, ob, oc, od = p_val[ia], p_val[ib], n_val[ic], n_val[id_]
        mab, mbb, mcb, mdb = -ma, -mb, -mc, -md
        eta = (-1)**int(round((oa["j"] - ma) + (ob["j"] - mb) + (oc["j"] - mc) + (od["j"] - md)))
        val = np.zeros(3)
        eh_bar = 0.5 * (oa["e"] + ob["e"])
        for p in p_above_nbr[ib]:
            s1 = s_me(ob, mbb, p, mbb)
            if abs(s1) > 1e-14:
                val += (+eta * (-1.0) * s1 * pref / (p["e"] - eh_bar)) * v_antisym_T(tbme, p["qn"], mbb, -1, od["qn"], mdb, +1, oa["qn"], mab, -1, oc["qn"], mcb, +1)
        for p in p_above_nbr[ia]:
            s2 = s_me(oa, mab, p, mab)
            if abs(s2) > 1e-14:
                val += (+eta * (-1.0) * s2 * pref / (p["e"] - eh_bar)) * v_antisym_T(tbme, p["qn"], mab, -1, oc["qn"], mcb, +1, ob["qn"], mbb, -1, od["qn"], mdb, +1)
        for h in p_core_nbr[ia]:
            s1 = s_me(h, mab, oa, mab)
            if abs(s1) > 1e-14:
                val += (-eta * (-1.0) * s1 * pref / (eh_bar - h["e"])) * v_antisym_T(tbme, ob["qn"], mbb, -1, od["qn"], mdb, +1, h["qn"], mab, -1, oc["qn"], mcb, +1)
        for h in p_core_nbr[ib]:
            s2 = s_me(h, mbb, ob, mbb)
            if abs(s2) > 1e-14:
                val += (-eta * (-1.0) * s2 * pref / (eh_bar - h["e"])) * v_antisym_T(tbme, oa["qn"], mab, -1, oc["qn"], mcb, +1, h["qn"], mbb, -1, od["qn"], mdb, +1)
        return val

    def M_2b_pipi(ia, ma, ib, mb, ic, mc, id_, md):
        oa, ob, oc, od = p_val[ia], p_val[ib], p_val[ic], p_val[id_]
        mab, mbb, mcb, mdb = -ma, -mb, -mc, -md
        eta = (-1)**int(round((oa["j"] - ma) + (ob["j"] - mb) + (oc["j"] - mc) + (od["j"] - md)))
        val = np.zeros(3)
        for p in p_above_nbr[id_]:
            s1 = s_me(od, mdb, p, mdb)
            if abs(s1) > 1e-14:
                val += (+eta * (-1.0) * s1 * pref / (p["e"] - od["e"])) * v_antisym_T(tbme, p["qn"], mdb, -1, oc["qn"], mcb, -1, ob["qn"], mbb, -1, oa["qn"], mab, -1)
        for p in p_above_nbr[ic]:
            s2 = s_me(oc, mcb, p, mcb)
            if abs(s2) > 1e-14:
                val -= (+eta * (-1.0) * s2 * pref / (p["e"] - oc["e"])) * v_antisym_T(tbme, p["qn"], mcb, -1, od["qn"], mdb, -1, ob["qn"], mbb, -1, oa["qn"], mab, -1)
        for p in p_above_nbr[ib]:
            s3 = s_me(ob, mbb, p, mbb)
            if abs(s3) > 1e-14:
                val += (+eta * (-1.0) * s3 * pref / (p["e"] - ob["e"])) * v_antisym_T(tbme, p["qn"], mbb, -1, oa["qn"], mab, -1, od["qn"], mdb, -1, oc["qn"], mcb, -1)
        for p in p_above_nbr[ia]:
            s4 = s_me(oa, mab, p, mab)
            if abs(s4) > 1e-14:
                val -= (+eta * (-1.0) * s4 * pref / (p["e"] - oa["e"])) * v_antisym_T(tbme, p["qn"], mab, -1, ob["qn"], mbb, -1, od["qn"], mdb, -1, oc["qn"], mcb, -1)
        for h in p_core_nbr[ia]:
            s1 = s_me(h, mab, oa, mab)
            if abs(s1) > 1e-14:
                val += (+eta * (-1.0) * s1 * pref / (oa["e"] - h["e"])) * v_antisym_T(tbme, od["qn"], mdb, -1, oc["qn"], mcb, -1, h["qn"], mab, -1, ob["qn"], mbb, -1)
        for h in p_core_nbr[ib]:
            s2 = s_me(h, mbb, ob, mbb)
            if abs(s2) > 1e-14:
                val -= (+eta * (-1.0) * s2 * pref / (ob["e"] - h["e"])) * v_antisym_T(tbme, od["qn"], mdb, -1, oc["qn"], mcb, -1, h["qn"], mbb, -1, oa["qn"], mab, -1)
        for h in p_core_nbr[ic]:
            s3 = s_me(h, mcb, oc, mcb)
            if abs(s3) > 1e-14:
                val += (+eta * (-1.0) * s3 * pref / (oc["e"] - h["e"])) * v_antisym_T(tbme, ob["qn"], mbb, -1, oa["qn"], mab, -1, h["qn"], mcb, -1, od["qn"], mdb, -1)
        for h in p_core_nbr[id_]:
            s4 = s_me(h, mdb, od, mdb)
            if abs(s4) > 1e-14:
                val -= (+eta * (-1.0) * s4 * pref / (od["e"] - h["e"])) * v_antisym_T(tbme, ob["qn"], mbb, -1, oa["qn"], mab, -1, h["qn"], mdb, -1, oc["qn"], mcb, -1)
        return val

    return dict(nu_names=nu_names, pi_names=pi_names, mat_nu=mat_nu, mat_pi=mat_pi,
                mat_pi_spec=mat_pi_spec, mat_pi_part1=mat_pi_part1, mat_pi_part2=mat_pi_part2,
                p_core=p_core, p_val=p_val, p_above=p_above, n_core=n_core, n_val=n_val,
                W_2b_pinu=W_2b_pinu, M_2b_pipi=M_2b_pipi, tbme=tbme, s_me=s_me, pref=pref, r2_ch=r2_ch)


def direct_slater_A(res, p_holes_list, n_holes_list):
    """Brute-force 1p1h perturbation sum on an arbitrary Slater determinant with
    removed particles p_holes_list=[(qn, m_removed), ...], n_holes_list=[...]."""
    p_core, p_val, p_above, n_core, n_val = res["p_core"], res["p_val"], res["p_above"], res["n_core"], res["n_val"]
    tbme, s_me, pref = res["tbme"], res["s_me"], res["pref"]
    p_rem = set((q, round(2 * m)) for q, m in p_holes_list)
    n_rem = set((q, round(2 * m)) for q, m in n_holes_list)
    occ_p, unocc_p = [], []
    for o in p_core + p_val:
        for m in np.arange(-o["j"], o["j"] + 0.1, 1.0):
            if (o["qn"], round(2 * m)) in p_rem:
                unocc_p.append((o, m))
            else:
                occ_p.append((o, m))
    for o in p_above:
        for m in np.arange(-o["j"], o["j"] + 0.1, 1.0):
            unocc_p.append((o, m))
    occ_n = [(o, m) for o in n_core + n_val for m in np.arange(-o["j"], o["j"] + 0.1, 1.0)
             if (o["qn"], round(2 * m)) not in n_rem]
    a_tot = np.zeros(3)
    for (oh, mh) in occ_p:
        for (op, mp) in unocc_p:
            if abs(mh - mp) > 1e-6 or abs(op["l"] - oh["l"]) != 1 or abs(op["j"] - oh["j"]) > 1.0:
                continue
            s_hp = s_me(oh, mh, op, mp)
            if abs(s_hp) < 1e-14:
                continue
            dE = op["e"] - oh["e"]
            v_sum = np.zeros(3)
            for (oc, mc) in occ_p:
                v_sum += v_antisym_T(tbme, op["qn"], mp, -1, oc["qn"], mc, -1, oh["qn"], mh, -1, oc["qn"], mc, -1)
            for (oc, mc) in occ_n:
                v_sum += v_antisym_T(tbme, op["qn"], mp, -1, oc["qn"], mc, +1, oh["qn"], mh, -1, oc["qn"], mc, +1)
            a_tot += (-2.0 * s_hp * pref / dE) * v_sum
    return a_tot


def build_pi_sols_ext(pi_orbs, G0, G2, k2):
    """Exact 2-proton-hole eigenstates for J_p = 0+, 1+, 2+ with phase-locked M=0, 1 states."""
    p0 = build_two_hole_J_safe(pi_orbs, G0, G2, k2, J_target=0, M_target=0)
    p1_m0 = build_two_hole_J_safe(pi_orbs, G0, G2, k2, J_target=1, M_target=0)
    p1_m1 = build_two_hole_J_safe(pi_orbs, G0, G2, k2, J_target=1, M_target=1)
    p2_m0 = build_two_hole_J_safe(pi_orbs, G0, G2, k2, J_target=2, M_target=0)
    p2_m1 = build_two_hole_J_safe(pi_orbs, G0, G2, k2, J_target=2, M_target=1)

    def build_Jp_rect(st0, st1):
        sp = st0["sp"]
        b0, b1 = st0["basis"], st1["basis"]
        idx1 = {s: k for k, s in enumerate(b1)}
        N = len(sp)
        Jp1 = np.zeros((N, N))
        for a, sa in enumerate(sp):
            for b, sb in enumerate(sp):
                if sa["oi"] == sb["oi"] and abs(sa["m"] - sb["m"] - 1.0) < 1e-9:
                    j, m = sb["j"], sb["m"]
                    Jp1[a, b] = math.sqrt(max(0.0, j * (j + 1) - m * (m + 1)))
        O = np.zeros((len(b1), len(b0)))
        for i, (a, b) in enumerate(b0):
            for c in np.nonzero(Jp1[:, a])[0]:
                if c == b:
                    continue
                st = (c, b) if c < b else (b, c)
                k = idx1.get(st)
                if k is not None:
                    O[k, i] += (1.0 if c < b else -1.0) * Jp1[c, a]
            for c in np.nonzero(Jp1[:, b])[0]:
                if c == a:
                    continue
                st = (a, c) if a < c else (c, a)
                k = idx1.get(st)
                if k is not None:
                    O[k, i] += (1.0 if a < c else -1.0) * Jp1[c, b]
        return O

    p1_m1["evecs_m"] = (build_Jp_rect(p1_m0, p1_m1) @ p1_m0["evecs_m"]) / math.sqrt(2.0)
    p2_m1["evecs_m"] = (build_Jp_rect(p2_m0, p2_m1) @ p2_m0["evecs_m"]) / math.sqrt(6.0)
    assert np.max(np.abs(p1_m1["evecs_m"].T @ p1_m1["evecs_m"] - np.eye(len(p1_m0["evals"])))) < 1e-10
    assert np.max(np.abs(p2_m1["evecs_m"].T @ p2_m1["evecs_m"] - np.eye(len(p2_m0["evals"])))) < 1e-10

    Q_red = {}
    Q_red[(0, 2)] = math.sqrt(1) * compute_Q_matrix_between_J(p0, 0, 0, p2_m0, 2, 0, 0) / cg(2, 0, 2, 0, 0, 0)
    Q_red[(2, 0)] = math.sqrt(5) * compute_Q_matrix_between_J(p2_m0, 2, 0, p0, 0, 0, 0) / cg(0, 0, 2, 0, 2, 0)
    Q_red[(2, 2)] = math.sqrt(5) * compute_Q_matrix_between_J(p2_m0, 2, 0, p2_m0, 2, 0, 0) / cg(2, 0, 2, 0, 2, 0)
    Q_red[(1, 1)] = math.sqrt(3) * compute_Q_matrix_between_J(p1_m0, 1, 0, p1_m0, 1, 0, 0) / cg(1, 0, 2, 0, 1, 0)
    Q_red[(1, 2)] = math.sqrt(3) * compute_Q_matrix_between_J(p1_m1, 1, 1, p2_m1, 2, 1, 0) / cg(2, 1, 2, 0, 1, 1)
    Q_red[(2, 1)] = math.sqrt(5) * compute_Q_matrix_between_J(p2_m1, 2, 1, p1_m1, 1, 1, 0) / cg(1, 1, 2, 0, 2, 1)
    assert np.max(np.abs(Q_red[(1, 2)] + Q_red[(2, 1)].T)) < 1e-10
    return dict(E0=p0["evals"], E1=p1_m0["evals"], E2=p2_m0["evals"],
                p0=p0, p1_m0=p1_m0, p1_m1=p1_m1, p2_m0=p2_m0, p2_m1=p2_m1, Q_red=Q_red)


def build_coupled_hg199_ext(nu_space, nu_sols, pi_sols_ext, k2_np, include_Jp1=True):
    """Couple pi^2 (J_p = 0+, [1+], 2+) x nu^7 (J_n = 1/2-, 3/2-, 5/2-) -> J^pi = 1/2^-, M = +1/2."""
    p_states = []
    for Jp in ([0, 1, 2] if include_Jp1 else [0, 2]):
        for ia, ea in enumerate(pi_sols_ext[f"E{Jp}"]):
            p_states.append((Jp, ia, float(ea)))

    n_states = []
    for Jn, key in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
        sol = nu_sols[key]
        for ik, ek in enumerate(sol["evals"]):
            n_states.append((Jn, ik, float(ek)))

    n_Q0 = {}
    for Ja, ka in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
        for Jb, kb in [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]:
            if abs(Ja - Jb) > 2 or Ja + Jb < 2:
                continue
            c_ref = cg(Jb, 0.5, 2, 0, Ja, 0.5)
            if abs(c_ref) < 1e-10:
                continue
            n_Q0[(Ja, Jb)] = math.sqrt(2 * Ja + 1) * (nu_sols[ka]["evecs"].T @ nu_sols["Q0_mb"] @ nu_sols[kb]["evecs"]) / c_ref

    coup_basis = []
    for ip, (Jp, _, _) in enumerate(p_states):
        for in_, (Jn, _, _) in enumerate(n_states):
            if abs(Jp - Jn) <= 0.5 + 1e-6 and Jp + Jn >= 0.5 - 1e-6:
                coup_basis.append((ip, in_))
    dim_c = len(coup_basis)
    H_c = np.zeros((dim_c, dim_c))
    for i, (ip, in_) in enumerate(coup_basis):
        H_c[i, i] = p_states[ip][2] + n_states[in_][2]

    Q_red_p = pi_sols_ext["Q_red"]
    G_q_cache = {}
    for i in range(dim_c):
        Jp1, kp1, _ = p_states[coup_basis[i][0]]
        Jn1, kn1, _ = n_states[coup_basis[i][1]]
        for k in range(i, dim_c):
            Jp2, kp2, _ = p_states[coup_basis[k][0]]
            Jn2, kn2, _ = n_states[coup_basis[k][1]]
            if (Jp1, Jp2) not in Q_red_p or (Jn1, Jn2) not in n_Q0:
                continue
            pr = float(Q_red_p[(Jp1, Jp2)][kp1, kp2])
            nr = float(n_Q0[(Jn1, Jn2)][kn1, kn2])
            if abs(pr) < 1e-13 or abs(nr) < 1e-13:
                continue
            gkey = (Jp1, Jn1, Jp2, Jn2)
            if gkey not in G_q_cache:
                gv = 0.0
                for Mp1 in range(-Jp1, Jp1 + 1):
                    Mn1 = 0.5 - Mp1
                    if abs(Mn1) > Jn1:
                        continue
                    c1 = cg(Jp1, Mp1, Jn1, Mn1, 0.5, 0.5)
                    if abs(c1) < 1e-12:
                        continue
                    for Mp2 in range(-Jp2, Jp2 + 1):
                        Mn2 = 0.5 - Mp2
                        mu = Mp1 - Mp2
                        if abs(Mn2) > Jn2 or abs(mu) > 2:
                            continue
                        c2 = cg(Jp2, Mp2, Jn2, Mn2, 0.5, 0.5)
                        if abs(c2) < 1e-12:
                            continue
                        gv += (c1 * c2 * ((-1)**abs(mu))
                               * cg(Jp2, Mp2, 2, mu, Jp1, Mp1) / math.sqrt(2 * Jp1 + 1)
                               * cg(Jn2, Mn2, 2, -mu, Jn1, Mn1) / math.sqrt(2 * Jn1 + 1))
                G_q_cache[gkey] = gv
            v = -2.0 * k2_np * G_q_cache[gkey] * pr * nr
            H_c[i, k] += v
            if i != k:
                H_c[k, i] += v
    evals, evecs = eigh(H_c)
    return dict(evals=evals, evecs=evecs, coup_basis=coup_basis, p_states=p_states, n_states=n_states)


def precompute_proton_reduced_1b(pi_sols_ext, M_pi_5x5, pi_names):
    """Precompute <J_p1 || O_pi^(1) || J_p2> for a rank-1 1-body proton-hole operator."""
    sp = pi_sols_ext["p0"]["sp"]
    N_sp = len(sp)
    name_to_idx = {n: i for i, n in enumerate(pi_names)}
    O_sp = np.zeros((N_sp, N_sp))
    for a, sa in enumerate(sp):
        ia = name_to_idx[sa["name"]]
        for b, sb in enumerate(sp):
            if abs(sa["m"] - sb["m"]) > 1e-9:
                continue
            v_half = M_pi_5x5[ia, name_to_idx[sb["name"]]]
            if abs(v_half) < 1e-14:
                continue
            c_ref = cg(sb["j"], 0.5, 1, 0, sa["j"], 0.5)
            if abs(c_ref) < 1e-12:
                continue
            O_sp[a, b] = (cg(sb["j"], sb["m"], 1, 0, sa["j"], sa["m"]) / c_ref) * v_half

    def mat_2h_O(stA, stB):
        bA, bB = stA["basis"], stB["basis"]
        idxB = {s: k for k, s in enumerate(bB)}
        O = np.zeros((len(bA), len(bB)))
        for i, (a, b) in enumerate(bA):
            for c in np.nonzero(O_sp[a, :])[0]:
                if c == b:
                    continue
                k = idxB.get((c, b) if c < b else (b, c))
                if k is not None:
                    O[i, k] += (1.0 if c < b else -1.0) * O_sp[a, c]
            for c in np.nonzero(O_sp[b, :])[0]:
                if c == a:
                    continue
                k = idxB.get((a, c) if a < c else (c, a))
                if k is not None:
                    O[i, k] += (1.0 if a < c else -1.0) * O_sp[b, c]
        return stA["evecs_m"].T @ O @ stB["evecs_m"]

    p0 = pi_sols_ext["p0"]
    p1_0, p1_1 = pi_sols_ext["p1_m0"], pi_sols_ext["p1_m1"]
    p2_0, p2_1 = pi_sols_ext["p2_m0"], pi_sols_ext["p2_m1"]
    p_red = {
        (0, 1): math.sqrt(1) * mat_2h_O(p0, p1_0) / cg(1, 0, 1, 0, 0, 0),
        (1, 0): math.sqrt(3) * mat_2h_O(p1_0, p0) / cg(0, 0, 1, 0, 1, 0),
        (1, 1): math.sqrt(3) * mat_2h_O(p1_1, p1_1) / cg(1, 1, 1, 0, 1, 1),
        (1, 2): math.sqrt(3) * mat_2h_O(p1_0, p2_0) / cg(2, 0, 1, 0, 1, 0),
        (2, 1): math.sqrt(5) * mat_2h_O(p2_0, p1_0) / cg(1, 0, 1, 0, 2, 0),
        (2, 2): math.sqrt(5) * mat_2h_O(p2_1, p2_1) / cg(2, 1, 1, 0, 2, 1),
    }
    chk12 = math.sqrt(3) * mat_2h_O(p1_1, p2_1) / cg(2, 1, 1, 0, 1, 1)
    assert np.max(np.abs(chk12 - p_red[(1, 2)])) < 1e-10
    return p_red


def precompute_proton_reduced_2b_pipi(sys_op, pi_sols_ext):
    """Precompute <J_p1 || A_T^(2b,pi-pi) || J_p2> ONCE for all T=0,1,2."""
    sp = pi_sols_ext["p0"]["sp"]
    name_to_idx = {n: i for i, n in enumerate(sys_op["pi_names"])}
    M_2b = sys_op["M_2b_pipi"]

    def build_2h_mat(stA, stB):
        bA, bB = stA["basis"], stB["basis"]
        O = np.zeros((3, len(bA), len(bB)))
        for i, (a, b) in enumerate(bA):
            sa, sb = sp[a], sp[b]
            ia, ib = name_to_idx[sa["name"]], name_to_idx[sb["name"]]
            for k, (c, d) in enumerate(bB):
                sc, sd = sp[c], sp[d]
                O[:, i, k] = M_2b(ia, sa["m"], ib, sb["m"], name_to_idx[sc["name"]], sc["m"], name_to_idx[sd["name"]], sd["m"])
        res = np.zeros((3, stA["evecs_m"].shape[1], stB["evecs_m"].shape[1]))
        for T in range(3):
            res[T] = stA["evecs_m"].T @ O[T] @ stB["evecs_m"]
        return res

    p0 = pi_sols_ext["p0"]
    p1_0, p1_1 = pi_sols_ext["p1_m0"], pi_sols_ext["p1_m1"]
    p2_0, p2_1 = pi_sols_ext["p2_m0"], pi_sols_ext["p2_m1"]
    p_red = {
        (0, 1): math.sqrt(1) * build_2h_mat(p0, p1_0) / cg(1, 0, 1, 0, 0, 0),
        (1, 0): math.sqrt(3) * build_2h_mat(p1_0, p0) / cg(0, 0, 1, 0, 1, 0),
        (1, 1): math.sqrt(3) * build_2h_mat(p1_1, p1_1) / cg(1, 1, 1, 0, 1, 1),
        (1, 2): math.sqrt(3) * build_2h_mat(p1_0, p2_0) / cg(2, 0, 1, 0, 1, 0),
        (2, 1): math.sqrt(5) * build_2h_mat(p2_0, p1_0) / cg(1, 0, 1, 0, 2, 0),
        (2, 2): math.sqrt(5) * build_2h_mat(p2_1, p2_1) / cg(2, 1, 1, 0, 2, 1),
    }
    chk12 = math.sqrt(3) * build_2h_mat(p1_1, p2_1) / cg(2, 1, 1, 0, 1, 1)
    we_err = float(np.max(np.abs(chk12 - p_red[(1, 2)])))
    assert we_err < 1e-10
    return p_red, we_err


def eval_coupled_proton_from_pred(coup, vecs, p_red, multi_T=False):
    """Evaluate a rank-1 proton operator in coupled basis given precomputed p_red."""
    cb, ps, ns = coup["coup_basis"], coup["p_states"], coup["n_states"]
    dim_c = len(cb)
    O_c = np.zeros((3, dim_c, dim_c)) if multi_T else np.zeros((dim_c, dim_c))
    G_cache = {}
    for i, (ip1, in1) in enumerate(cb):
        Jp1, kp1, _ = ps[ip1]
        Jn1, _, _ = ns[in1]
        for k, (ip2, in2) in enumerate(cb):
            if in1 != in2:
                continue
            Jp2, kp2, _ = ps[ip2]
            if (Jp1, Jp2) not in p_red:
                continue
            gkey = (Jp1, Jp2, Jn1)
            if gkey not in G_cache:
                gv = 0.0
                for Mp in range(-min(Jp1, Jp2), min(Jp1, Jp2) + 1):
                    Mn = 0.5 - Mp
                    if abs(Mn) <= Jn1:
                        gv += (cg(Jp1, Mp, Jn1, Mn, 0.5, 0.5) * cg(Jp2, Mp, Jn1, Mn, 0.5, 0.5)
                               * cg(Jp2, Mp, 1, 0, Jp1, Mp) / math.sqrt(2 * Jp1 + 1))
                G_cache[gkey] = gv
            if multi_T:
                O_c[:, i, k] = G_cache[gkey] * p_red[(Jp1, Jp2)][:, kp1, kp2]
            else:
                O_c[i, k] = G_cache[gkey] * p_red[(Jp1, Jp2)][kp1, kp2]
    if multi_T:
        return np.array([vecs.T @ O_c[T] @ vecs for T in range(3)])
    return vecs.T @ O_c @ vecs


def precompute_pinu_tensors_and_proton_densities(sys_op, pi_sols_ext, max_Kp=4):
    """Compute exact spherical-tensor coefficients C^{(T)}_{(ab)Kp;(cd)Kn} and proton P_red ONCE."""
    p_val, n_val = sys_op["p_val"], sys_op["n_val"]
    W_fn = sys_op["W_2b_pinu"]
    pi_pairs = [(ia, ib) for ia in range(5) for ib in range(5) if (p_val[ia]["l"] + p_val[ib]["l"]) % 2 == 0]
    nu_pairs = [(ic, id_) for ic in range(6) for id_ in range(6) if (n_val[ic]["l"] + n_val[id_]["l"]) % 2 == 0]

    kk_list = []
    for Kp in range(max_Kp + 1):
        for Kn in range(max(0, Kp - 1), Kp + 2):
            if Kp + Kn >= 1:
                q_use = 0 if abs(cg(Kp, 0, Kn, 0, 1, 0)) > 1e-6 else 1
                kk_list.append((Kp, Kn, q_use, cg(Kp, q_use, Kn, -q_use, 1, 0)))

    C_dict = {(Kp, Kn): np.zeros((3, len(pi_pairs), len(nu_pairs))) for (Kp, Kn, _, _) in kk_list}
    for ip_idx, (ia, ib) in enumerate(pi_pairs):
        ja, jb = p_val[ia]["j"], p_val[ib]["j"]
        for in_idx, (ic, id_) in enumerate(nu_pairs):
            jc, jd = n_val[ic]["j"], n_val[id_]["j"]
            W_q = {}
            for q in (0, 1):
                if not any(q_use == q and abs(ja - jb) <= Kp <= ja + jb and abs(jc - jd) <= Kn <= jc + jd
                           for (Kp, Kn, q_use, _) in kk_list):
                    continue
                ms_a = [m for m in np.arange(-ja, ja + 0.1, 1.0) if abs(m - q) <= jb + 1e-9]
                ms_c = [m for m in np.arange(-jc, jc + 0.1, 1.0) if abs(m + q) <= jd + 1e-9]
                arr = np.zeros((len(ms_a), len(ms_c), 3))
                for r_a, ma in enumerate(ms_a):
                    for r_c, mc in enumerate(ms_c):
                        arr[r_a, r_c, :] = W_fn(ia, ma, ib, ma - q, ic, mc, id_, mc + q)
                W_q[q] = (ms_a, ms_c, arr)
            for (Kp, Kn, q, c_kk) in kk_list:
                if abs(ja - jb) > Kp or Kp > ja + jb or abs(jc - jd) > Kn or Kn > jc + jd:
                    continue
                ms_a, ms_c, arr = W_q[q]
                va = np.array([((-1)**int(round(jb - (ma - q)))) * cg(ja, ma, jb, -(ma - q), Kp, q) for ma in ms_a])
                vc = np.array([((-1)**int(round(jd - (mc + q)))) * cg(jc, mc, jd, -(mc + q), Kn, -q) for mc in ms_c])
                for T in range(3):
                    C_dict[(Kp, Kn)][T, ip_idx, in_idx] = float(va @ arr[:, :, T] @ vc) / c_kk

    # Exact tensor reconstruction verification on off-diagonal q=+1 element
    ia, ib, ic, id_ = 0, 1, 3, 4
    ip_idx, in_idx = pi_pairs.index((ia, ib)), nu_pairs.index((ic, id_))
    ja, jb, jc, jd = p_val[ia]["j"], p_val[ib]["j"], n_val[ic]["j"], n_val[id_]["j"]
    ma, mb, mc, md = 0.5, -0.5, -0.5, 0.5
    w_ex = W_fn(ia, ma, ib, mb, ic, mc, id_, md)
    w_rec = np.zeros(3)
    for (Kp, Kn, _, _) in kk_list:
        c_kk = cg(Kp, 1, Kn, -1, 1, 0)
        if abs(c_kk) < 1e-12:
            continue
        fa = ((-1)**int(round(jb - mb))) * cg(ja, ma, jb, -mb, Kp, 1)
        fc = ((-1)**int(round(jd - md))) * cg(jc, mc, jd, -md, Kn, -1)
        w_rec += c_kk * fa * fc * C_dict[(Kp, Kn)][:, ip_idx, in_idx]
    recon_err = float(np.max(np.abs(w_ex - w_rec)))
    assert recon_err < 1e-12

    # Proton reduced 1-body multipole densities P_red[(Kp, Jp1, Jp2)]
    sp_p = pi_sols_ext["p0"]["sp"]
    p_name_idx = {n: i for i, n in enumerate(sys_op["pi_names"])}
    p_st_map = {0: (pi_sols_ext["p0"], None), 1: (pi_sols_ext["p1_m0"], pi_sols_ext["p1_m1"]), 2: (pi_sols_ext["p2_m0"], pi_sols_ext["p2_m1"])}
    P_red = {}
    for Kp in range(max_Kp + 1):
        for Jp1 in [0, 1, 2]:
            for Jp2 in [0, 1, 2]:
                if abs(Jp1 - Jp2) > Kp or Kp > Jp1 + Jp2:
                    continue
                M_use = 0 if abs(cg(Jp2, 0, Kp, 0, Jp1, 0)) > 1e-6 else 1
                c_we = cg(Jp2, M_use, Kp, 0, Jp1, M_use)
                stA, stB = p_st_map[Jp1][M_use], p_st_map[Jp2][M_use]
                bA, bB = stA["basis"], stB["basis"]
                idxB = {s: k for k, s in enumerate(bB)}
                arr = np.zeros((len(pi_pairs), stA["evecs_m"].shape[1], stB["evecs_m"].shape[1]))
                for ip_idx, (ia, ib) in enumerate(pi_pairs):
                    O_sp = {}
                    for a, sa in enumerate(sp_p):
                        if p_name_idx[sa["name"]] != ia:
                            continue
                        for b, sb in enumerate(sp_p):
                            if p_name_idx[sb["name"]] != ib or abs(sa["m"] - sb["m"]) > 1e-9:
                                continue
                            v = ((-1)**int(round(sb["j"] - sb["m"]))) * cg(sa["j"], sa["m"], sb["j"], -sb["m"], Kp, 0)
                            if abs(v) > 1e-14:
                                O_sp[(a, b)] = v
                    if not O_sp:
                        continue
                    O = np.zeros((len(bA), len(bB)))
                    for i, (a, b) in enumerate(bA):
                        for c in range(len(sp_p)):
                            if (a, c) in O_sp and c != b:
                                k = idxB.get((c, b) if c < b else (b, c))
                                if k is not None:
                                    O[i, k] += (1.0 if c < b else -1.0) * O_sp[(a, c)]
                            if (b, c) in O_sp and c != a:
                                k = idxB.get((a, c) if a < c else (c, a))
                                if k is not None:
                                    O[i, k] += (1.0 if a < c else -1.0) * O_sp[(b, c)]
                    arr[ip_idx] = (math.sqrt(2 * Jp1 + 1) / c_we) * (stA["evecs_m"].T @ O @ stB["evecs_m"])
                P_red[(Kp, Jp1, Jp2)] = arr
    return dict(pi_pairs=pi_pairs, nu_pairs=nu_pairs, C_dict=C_dict, P_red=P_red, recon_err=recon_err)


def precompute_neutron_reduced_densities(nu_space, nu_sols, nu_pairs, nu_names):
    """Precompute neutron reduced 1-body multipole densities N_red[(Kn, Jn1, Jn2)]."""
    sp_n = nu_space["sp"]
    n_name_idx = {n: i for i, n in enumerate(nu_names)}
    Jn_keys = [(0.5, "1/2"), (1.5, "3/2"), (2.5, "5/2")]
    V_all = np.hstack([nu_sols[k]["evecs"] for _, k in Jn_keys])
    offsets, cur = {}, 0
    for Jn, k in Jn_keys:
        nk = nu_sols[k]["evecs"].shape[1]
        offsets[Jn] = (cur, cur + nk)
        cur += nk

    nL, nU = len(nu_space["sp_L"]), len(nu_space["sp_U"])
    basis, U_states = nu_space["basis"], nu_space["U_states"]
    idx_basis = {st: i for i, st in enumerate(basis)}
    rho_sp = {}

    for a in range(nL):
        for b in range(nL):
            if abs(sp_n[a]["m"] - sp_n[b]["m"]) > 1e-9 or (sp_n[a]["l"] + sp_n[b]["l"]) % 2 != 0:
                continue
            rows_i, rows_j, vals = [], [], []
            if a == b:
                mask = 1 << a
                for idx_b, (bmL, _) in enumerate(basis):
                    if bmL & mask:
                        rows_i.append(idx_b); rows_j.append(idx_b); vals.append(1.0)
            else:
                ma_b, mb_b = 1 << a, 1 << b
                lo_ab, hi_ab = (a, b) if a < b else (b, a)
                between_mask = ((1 << hi_ab) - 1) ^ ((1 << (lo_ab + 1)) - 1)
                for idx_b, (bmL, iU) in enumerate(basis):
                    if (bmL & mb_b) and not (bmL & ma_b):
                        idx2 = idx_basis.get(((bmL ^ mb_b) | ma_b, iU))
                        if idx2 is not None:
                            sgn = -1.0 if (bin(bmL & between_mask).count("1") & 1) else 1.0
                            rows_i.append(idx2); rows_j.append(idx_b); vals.append(sgn)
            if rows_i:
                rho_sp[(a, b)] = (V_all[rows_i, :].T * np.array(vals)[None, :]) @ V_all[rows_j, :]

    by_bmL = {}
    for idx_b, (bmL, iU) in enumerate(basis):
        by_bmL.setdefault(bmL, []).append((idx_b, iU))
    for a in range(nL, nL + nU):
        au = a - nL
        for b in range(nL, nL + nU):
            bu = b - nL
            if abs(sp_n[a]["m"] - sp_n[b]["m"]) > 1e-9 or (sp_n[a]["l"] + sp_n[b]["l"]) % 2 != 0:
                continue
            U_mat = {}
            for iU2, uk2 in enumerate(U_states):
                if uk2["n_U"] == 0:
                    continue
                res_vec = {}
                for bmU, cu in uk2["vec"].items():
                    if au == bu:
                        if (bmU >> au) & 1:
                            res_vec[bmU] = res_vec.get(bmU, 0.0) + cu
                    else:
                        if ((bmU >> bu) & 1) and not ((bmU >> au) & 1):
                            lo_ab, hi_ab = (au, bu) if au < bu else (bu, au)
                            between_mask = ((1 << hi_ab) - 1) ^ ((1 << (lo_ab + 1)) - 1)
                            sgn = -1.0 if (bin(bmU & between_mask).count("1") & 1) else 1.0
                            bm2 = (bmU ^ (1 << bu)) | (1 << au)
                            res_vec[bm2] = res_vec.get(bm2, 0.0) + sgn * cu
                if not res_vec:
                    continue
                for iU1, uk1 in enumerate(U_states):
                    if uk1["n_U"] != uk2["n_U"]:
                        continue
                    ov = sum(uk1["vec"].get(bm, 0.0) * v for bm, v in res_vec.items())
                    if abs(ov) > 1e-14:
                        U_mat[(iU1, iU2)] = ov
            if not U_mat:
                continue
            rows_i, rows_j, vals = [], [], []
            for bmL, lst in by_bmL.items():
                pos = {iU: idx_b for idx_b, iU in lst}
                for (iU1, iU2), ov in U_mat.items():
                    if iU1 in pos and iU2 in pos:
                        rows_i.append(pos[iU1]); rows_j.append(pos[iU2]); vals.append(ov)
            if rows_i:
                rho_sp[(a, b)] = (V_all[rows_i, :].T * np.array(vals)[None, :]) @ V_all[rows_j, :]

    N_red = {}
    for Kn in range(6):
        U_kn_all = []
        for (ic, id_) in nu_pairs:
            M = np.zeros((cur, cur))
            for a, sa in enumerate(sp_n):
                if n_name_idx[sa["name"]] != ic:
                    continue
                for b, sb in enumerate(sp_n):
                    if n_name_idx[sb["name"]] != id_ or (a, b) not in rho_sp:
                        continue
                    v = ((-1)**int(round(sb["j"] - sb["m"]))) * cg(sa["j"], sa["m"], sb["j"], -sb["m"], Kn, 0)
                    if abs(v) > 1e-14:
                        M += v * rho_sp[(a, b)]
            U_kn_all.append(M)
        U_kn_all = np.array(U_kn_all)
        for Jn1, _ in Jn_keys:
            r1a, r1b = offsets[Jn1]
            for Jn2, _ in Jn_keys:
                if abs(Jn1 - Jn2) > Kn or Kn > Jn1 + Jn2:
                    continue
                r2a, r2b = offsets[Jn2]
                N_red[(Kn, Jn1, Jn2)] = (math.sqrt(2 * Jn1 + 1) / cg(Jn2, 0.5, Kn, 0, Jn1, 0.5)) * U_kn_all[:, r1a:r1b, r2a:r2b]
    return N_red


def eval_coupled_2b_pinu_fast(pinu_data, N_red_full, coup, vecs, nk):
    """Contract precomputed C_dict, P_red, and sliced N_red in coupled basis."""
    C_dict, P_red = pinu_data["C_dict"], pinu_data["P_red"]
    cb, ps, ns = coup["coup_basis"], coup["p_states"], coup["n_states"]
    n_st = vecs.shape[1]
    out = np.zeros((3, n_st, n_st))

    Jp_list = sorted(set(x[0] for x in ps))
    Jn_list = [0.5, 1.5, 2.5]
    np_by_J = {J: sum(1 for x in ps if x[0] == J) for J in Jp_list}
    nn_by_J = {J: sum(1 for x in ns if abs(x[0] - J) < 1e-6) for J in Jn_list}
    V_blk = {}
    for Jp in Jp_list:
        for Jn in Jn_list:
            if abs(Jp - Jn) <= 0.5 + 1e-6 and Jp + Jn >= 0.5 - 1e-6:
                V_blk[(Jp, Jn)] = np.zeros((np_by_J[Jp], nn_by_J[Jn], n_st))
    for k, (ip, in_) in enumerate(cb):
        Jp, kp, _ = ps[ip]
        Jn, kn, _ = ns[in_]
        V_blk[(Jp, Jn)][kp, kn, :] = vecs[k, :]

    def G_rec(Jp1, Jn1, Jp2, Jn2, Kp, Kn):
        val = 0.0
        nfac = 1.0 / math.sqrt((2 * Jp1 + 1) * (2 * Jn1 + 1))
        for Mp1 in range(-Jp1, Jp1 + 1):
            Mn1 = 0.5 - Mp1
            if abs(Mn1) > Jn1:
                continue
            c1 = cg(Jp1, Mp1, Jn1, Mn1, 0.5, 0.5)
            if abs(c1) < 1e-12:
                continue
            for Mp2 in range(-Jp2, Jp2 + 1):
                Mn2 = 0.5 - Mp2
                q = Mp1 - Mp2
                if abs(Mn2) > Jn2 or abs(q) > Kp or abs(q) > Kn:
                    continue
                c2 = cg(Jp2, Mp2, Jn2, Mn2, 0.5, 0.5)
                if abs(c2) < 1e-12:
                    continue
                val += (c1 * c2 * cg(Kp, q, Kn, -q, 1, 0)
                        * cg(Jp2, Mp2, Kp, q, Jp1, Mp1) * cg(Jn2, Mn2, Kn, -q, Jn1, Mn1) * nfac)
        return val

    for (Kp, Kn), C_T in C_dict.items():
        for (Jp1, Jn1), V1 in V_blk.items():
            for (Jp2, Jn2), V2 in V_blk.items():
                if (Kp, Jp1, Jp2) not in P_red or (Kn, Jn1, Jn2) not in N_red_full:
                    continue
                g = G_rec(Jp1, Jn1, Jp2, Jn2, Kp, Kn)
                if abs(g) < 1e-14:
                    continue
                P = P_red[(Kp, Jp1, Jp2)]
                N = N_red_full[(Kn, Jn1, Jn2)][:, :nk, :nk]
                NV2 = np.einsum("jmn,qnb->jmqb", N, V2)
                PV1 = np.einsum("ipq,pna->iqna", P, V1)
                D = np.einsum("iqma,jmqb->ijab", PV1, NV2)
                out += g * np.einsum("tij,ijab->tab", C_T, D)
    return out


def build_sigma_pi_5x5():
    qns = [(2, 0, 0.5), (1, 2, 1.5), (0, 5, 5.5), (1, 2, 2.5), (0, 4, 3.5)]
    M = np.zeros((5, 5))
    for i, (n1, l1, j1) in enumerate(qns):
        for k, (n2, l2, j2) in enumerate(qns):
            if l1 != l2 or n1 != n2:
                continue
            M[i, k] = sum(cg(l1, 0.5 - ms, 0.5, ms, j1, 0.5) * cg(l2, 0.5 - ms, 0.5, ms, j2, 0.5) * (2.0 * ms)
                          for ms in [-0.5, 0.5] if abs(0.5 - ms) <= l1)
    return M


def min_a1_bound(a1_1, a1_2, a12_abs):
    """Exact minimum of p1*a1_1 + (1-p1)*a1_2 - 2*sqrt(p1*(1-p1))*|a12| over p1 in [0,1].
    Equals the smaller eigenvalue of [[a1_1, -|a12|], [-|a12|, a1_2]]."""
    M = np.array([[a1_1, -a12_abs], [-a12_abs, a1_2]])
    ev, ec = eigh(M)
    return float(ev[0]), float(ec[0, 0]**2)


def main():
    t_start = time.time()
    out = {}

    # ------------------------------------------------------------
    # 1. Exact 15-digit Slater-determinant verification checks
    # ------------------------------------------------------------
    print("=== 1. MACHINE-PRECISION SLATER-DETERMINANT VERIFICATION (N_max_p=6, n_r=100) ===")
    s_chk = build_exact_pb_1p1h_system(A=199, N_max_p=6, n_r=100, contact=False, r2_ch_Z=82)
    slater_checks = {}
    # 207Tl (2s1/2^-1 and 1d3/2^-1)
    for idx_h, lbl in [(0, "207Tl_2s12"), (1, "207Tl_1d32")]:
        o = s_chk["p_val"][idx_h]
        sl = direct_slater_A(s_chk, [(o["qn"], -0.5)], [])
        pr = s_chk["mat_pi"][:, idx_h, idx_h]
        diff = float(np.max(np.abs(sl - pr)))
        print(f"  {lbl:<14}: Slater={np.round(sl, 5)} vs Op={np.round(pr, 5)} (max diff={diff:.2e})")
        assert diff < 1e-12
        slater_checks[lbl] = dict(slater=sl.tolist(), op=pr.tolist(), max_diff=diff)
    # 206Tl (pi 1d3/2^-1 m=+3/2, nu 2p1/2^-1 m=+1/2) -> checks 1b_pi + 1b_nu + 2b_pinu
    oa, oc = s_chk["p_val"][1], s_chk["n_val"][4]
    sl_tl = direct_slater_A(s_chk, [(oa["qn"], -1.5)], [(oc["qn"], -0.5)])
    c_pi = cg(oa["j"], 1.5, 1, 0, oa["j"], 1.5) / cg(oa["j"], 0.5, 1, 0, oa["j"], 0.5)
    pr_tl = c_pi * s_chk["mat_pi"][:, 1, 1] + s_chk["mat_nu"][:, 4, 4] + s_chk["W_2b_pinu"](1, 1.5, 1, 1.5, 4, 0.5, 4, 0.5)
    diff_tl = float(np.max(np.abs(sl_tl - pr_tl)))
    print(f"  206Tl (2b pn) : Slater={np.round(sl_tl, 5)} vs Op={np.round(pr_tl, 5)} (max diff={diff_tl:.2e})")
    assert diff_tl < 1e-12
    slater_checks["206Tl_2b_pinu"] = dict(slater=sl_tl.tolist(), op=pr_tl.tolist(), max_diff=diff_tl)
    # 206Hg (pi 2s1/2^-1 m=+1/2, pi 1d3/2^-1 m=+3/2) -> checks 1b_pi + 2b_pipi
    o1, o2 = s_chk["p_val"][0], s_chk["p_val"][1]
    sl_hg = direct_slater_A(s_chk, [(o1["qn"], -0.5), (o2["qn"], -1.5)], [])
    pr_hg = s_chk["mat_pi"][:, 0, 0] + c_pi * s_chk["mat_pi"][:, 1, 1] + s_chk["M_2b_pipi"](0, 0.5, 1, 1.5, 0, 0.5, 1, 1.5)
    diff_hg = float(np.max(np.abs(sl_hg - pr_hg)))
    print(f"  206Hg (2b pp) : Slater={np.round(sl_hg, 5)} vs Op={np.round(pr_hg, 5)} (max diff={diff_hg:.2e})")
    assert diff_hg < 1e-12
    slater_checks["206Hg_2b_pipi"] = dict(slater=sl_hg.tolist(), op=pr_hg.tolist(), max_diff=diff_hg)
    out["slater_checks"] = slater_checks

    # ------------------------------------------------------------
    # 2. Convergence in (N_max_p, n_r, m_pi)
    # ------------------------------------------------------------
    print("\n=== 2. OPERATOR CONVERGENCE CHECKS (N_max_p, n_r, m_pi) ===")
    op_conv = {}
    for (Nmax, nr, mpi) in [(8, 140, 138.039), (8, 180, 138.039), (10, 180, 138.039), (8, 140, 139.570)]:
        sc = build_exact_pb_1p1h_system(A=199, N_max_p=Nmax, n_r=nr, m_pi_MeV=mpi, contact=False, r2_ch_Z=80)
        key = f"N{Nmax}_nr{nr}_mpi{mpi:.3f}"
        op_conv[key] = dict(
            nu_2p12=[float(sc["mat_nu"][T, 4, 4]) for T in range(3)],
            nu_2p32_2p12=[float(sc["mat_nu"][T, 3, 4]) for T in range(3)],
            pi_2s12_1d32=[float(sc["mat_pi"][T, 0, 1]) for T in range(3)],
        )
        print(f"  {key:<22}: nu(2p1/2)={np.round(op_conv[key]['nu_2p12'], 4)}, pi(s1/2,d3/2)={np.round(op_conv[key]['pi_2s12_1d32'], 4)}")
    out["operator_convergence"] = op_conv

    # ------------------------------------------------------------
    # 3. Production exact 199Hg 1p1h system (N_max_p=8, n_r=140)
    # ------------------------------------------------------------
    print("\n=== 3. PRODUCTION EXACT 199Hg 1p1h SYSTEM (208Pb-referenced, N_max_p=8, n_r=140) ===")
    sys_op = build_exact_pb_1p1h_system(A=199, N_max_p=8, n_r=140, m_pi_MeV=138.039, contact=False, r2_ch_Z=80)
    # Also compute 199Hg-monopole-corrected 1b_nu for neutron-only Tier B evaluation
    p_holes_199 = {(2, 0, 0.5): 2.0}
    n_holes_199 = {(2, 1, 0.5): 1.0, (1, 3, 2.5): 4.0, (2, 1, 1.5): 2.0}
    sys_mono = build_exact_pb_1p1h_system(A=199, N_max_p=8, n_r=140, m_pi_MeV=138.039, contact=False, r2_ch_Z=80,
                                          p_hole_occ=p_holes_199, n_hole_occ=n_holes_199)
    nu_names, pi_names = sys_op["nu_names"], sys_op["pi_names"]

    out["operators_199Hg_monopole"] = dict(
        nu_names=nu_names, pi_names=pi_names,
        mat_nu=[sys_mono["mat_nu"][T].tolist() for T in range(3)],
        mat_pi=[sys_mono["mat_pi"][T].tolist() for T in range(3)],
        mat_pi_spec=[sys_mono["mat_pi_spec"][T].tolist() for T in range(3)],
        mat_pi_part1=[sys_mono["mat_pi_part1"][T].tolist() for T in range(3)],
        mat_pi_part2=[sys_mono["mat_pi_part2"][T].tolist() for T in range(3)],
    )
    out["operators_208Pb_ref"] = dict(
        mat_nu=[sys_op["mat_nu"][T].tolist() for T in range(3)],
        mat_pi=[sys_op["mat_pi"][T].tolist() for T in range(3)],
    )

    # Proton solutions (0+, 1+, 2+) and precomputed proton reduced matrices
    pi_sols = build_pi_sols_ext(PI_ORBS_JPCS, 0.0800, 0.0060, 0.004)
    pi_sols_shift = dict(pi_sols, E1=pi_sols["E1"] + 1.2)
    p_red_1b = [precompute_proton_reduced_1b(pi_sols, sys_op["mat_pi"][T], pi_names) for T in range(3)]
    p_red_sig = precompute_proton_reduced_1b(pi_sols, build_sigma_pi_5x5(), pi_names)
    p_red_2b_pp, we_err_pp = precompute_proton_reduced_2b_pipi(sys_op, pi_sols)
    pinu_data = precompute_pinu_tensors_and_proton_densities(sys_op, pi_sols, max_Kp=4)
    print(f"  Precomputed 2b pi-pi (WE err={we_err_pp:.2e}) & 2b pi-nu tensors (recon err={pinu_data['recon_err']:.2e}) in {time.time()-t_start:.1f}s")
    out["we_err_2b_pipi"] = we_err_pp
    out["recon_err_2b_pinu"] = pinu_data["recon_err"]

    with open(os.path.join(SCRIPT_DIR, "schiff_1p1h_ops.json")) as f:
        mat_sig_nu = np.array(json.load(f)["mat_sig"])

    # ------------------------------------------------------------
    # 4. Neutron spaces (JPCS 1643 & Cal-LSSM) and neutron-only results
    # ------------------------------------------------------------
    nu_sp_j = build_exact_truncated_neutron_space(NU_ORBS_JPCS, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    Q0_j = apply_onebody_in_product_space(nu_sp_j, build_onebody_q_m(nu_sp_j["sp"], nu_sp_j["orbs"], q_mu=0))
    n12_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=0.5, verbose=False)
    n32_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=1.5, verbose=False)
    n52_j = solve_neutron_system(nu_sp_j, 0.0800, 0.0060, 0.016, J_target=2.5, verbose=False)

    orbs_cal = [("2p1/2", 2, 1, 0.5, 0.0), ("1f5/2", 1, 3, 2.5, 0.70), ("2p3/2", 2, 1, 1.5, 1.05),
                ("0i13/2", 0, 6, 6.5, 1.633), ("1f7/2", 1, 3, 3.5, 2.340), ("0h9/2", 0, 5, 4.5, 3.415)]
    nu_sp_c = build_exact_truncated_neutron_space(orbs_cal, n_holes=7, M_tot=0.5, max_upper_pairs=1, include_D_upper=True)
    Q0_c = apply_onebody_in_product_space(nu_sp_c, build_onebody_q_m(nu_sp_c["sp"], nu_sp_c["orbs"], q_mu=0))
    n12_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=0.5, verbose=False)
    n32_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=1.5, verbose=False)
    n52_c = solve_neutron_system(nu_sp_c, 0.18, 0.004, 0.010, J_target=2.5, verbose=False)

    print("\n=== 4. NEUTRON-ONLY TIER B (exact direct + exchange 1b_nu, 199Hg monopole) ===")
    nu_only_res = {}
    for lbl, sp_n, n12 in [("JPCS_nu_TierB", nu_sp_j, n12_j), ("CalLSSM_nu_TierB", nu_sp_c, n12_c)]:
        mats = [eval_neutron_1b_op(sp_n, n12["evecs"][:, :2], sys_mono["mat_nu"][T], nu_names) for T in range(3)]
        a1_lssm_min, p1_lssm = min_a1_bound(LSSM_1["a1"], LSSM_2["a1"], abs(mats[1][0, 1]))
        a1_self_min, p1_self = min_a1_bound(mats[1][0, 0], mats[1][1, 1], abs(mats[1][0, 1]))
        nu_only_res[lbl] = dict(
            A0=mats[0].tolist(), A1=mats[1].tolist(), A2=mats[2].tolist(),
            abs_A1_12=float(abs(mats[1][0, 1])),
            min_a1_with_LSSM_diag=a1_lssm_min, p1_at_min_LSSM=p1_lssm,
            min_a1_self_consistent=a1_self_min, p1_at_min_self=p1_self,
        )
        print(f"  {lbl:<18}: A0=({mats[0][0,0]:6.3f},{mats[0][1,1]:6.3f},|12|={abs(mats[0][0,1]):5.3f}) "
              f"A1=({mats[1][0,0]:6.3f},{mats[1][1,1]:6.3f},|12|={abs(mats[1][0,1]):5.3f}) "
              f"A2=({mats[2][0,0]:6.3f},{mats[2][1,1]:6.3f},|12|={abs(mats[2][0,1]):5.3f}) "
              f"=> min a1(LSSM diag)={a1_lssm_min:+.3f}, self={a1_self_min:+.3f}")
    out["neutron_only"] = nu_only_res

    # Precompute neutron reduced densities ONCE per neutron Hamiltonian (at nk_max = 20)
    ns_j20 = {"1/2": dict(evals=n12_j["evals"][:20], evecs=n12_j["evecs"][:, :20]),
              "3/2": dict(evals=n32_j["evals"][:20], evecs=n32_j["evecs"][:, :20]),
              "5/2": dict(evals=n52_j["evals"][:20], evecs=n52_j["evecs"][:, :20]),
              "Q0_mb": Q0_j}
    ns_c20 = {"1/2": dict(evals=n12_c["evals"][:20], evecs=n12_c["evecs"][:, :20]),
              "3/2": dict(evals=n32_c["evals"][:20], evecs=n32_c["evecs"][:, :20]),
              "5/2": dict(evals=n52_c["evals"][:20], evecs=n52_c["evecs"][:, :20]),
              "Q0_mb": Q0_c}
    N_red_j = precompute_neutron_reduced_densities(nu_sp_j, ns_j20, pinu_data["nu_pairs"], nu_names)
    N_red_c = precompute_neutron_reduced_densities(nu_sp_c, ns_c20, pinu_data["nu_pairs"], nu_names)

    # ------------------------------------------------------------
    # 5. Complete coupled pi^2 x nu^7 evaluation (1b_nu + 1b_pi + 2b_pn + 2b_pp)
    # ------------------------------------------------------------
    print("\n=== 5. COMPLETE EXACT 1p1h (1b_nu + 1b_pi + 2b_pn + 2b_pp) IN COUPLED BASES ===")
    coupled_res = {}
    coupled_objs = {}
    configs = [
        ("JPCS_nk10_Jp02",        nu_sp_j, n12_j, n32_j, n52_j, Q0_j, N_red_j, 0.040, 10, pi_sols,       False),
        ("JPCS_nk14_Jp02",        nu_sp_j, n12_j, n32_j, n52_j, Q0_j, N_red_j, 0.040, 14, pi_sols,       False),
        ("JPCS_nk20_Jp02",        nu_sp_j, n12_j, n32_j, n52_j, Q0_j, N_red_j, 0.040, 20, pi_sols,       False),
        ("JPCS_nk20_Jp012",       nu_sp_j, n12_j, n32_j, n52_j, Q0_j, N_red_j, 0.040, 20, pi_sols,       True),
        ("CalLSSM_nk12_Jp02",     nu_sp_c, n12_c, n32_c, n52_c, Q0_c, N_red_c, 0.030, 12, pi_sols,       False),
        ("CalLSSM_nk20_Jp02",     nu_sp_c, n12_c, n32_c, n52_c, Q0_c, N_red_c, 0.030, 20, pi_sols,       False),
        ("CalLSSM_nk20_Jp012",    nu_sp_c, n12_c, n32_c, n52_c, Q0_c, N_red_c, 0.030, 20, pi_sols,       True),
        ("CalLSSM_nk20_Jp012_sh", nu_sp_c, n12_c, n32_c, n52_c, Q0_c, N_red_c, 0.030, 20, pi_sols_shift, True),
    ]
    for lbl, nu_sp, n12, n32, n52, Q0, N_red, k2_np, nk, psol, inc1 in configs:
        ns = {"1/2": dict(evals=n12["evals"][:nk], evecs=n12["evecs"][:, :nk]),
              "3/2": dict(evals=n32["evals"][:nk], evecs=n32["evecs"][:, :nk]),
              "5/2": dict(evals=n52["evals"][:nk], evecs=n52["evecs"][:, :nk]),
              "Q0_mb": Q0}
        cp = build_coupled_hg199_ext(nu_sp, ns, psol, k2_np=k2_np, include_Jp1=inc1)
        vc = cp["evecs"][:, :2]
        sig_n = eval_coupled_1b_neutron_op(cp, vc, nu_sp, ns, mat_sig_nu, nu_names)
        sig_p = eval_coupled_proton_from_pred(cp, vc, p_red_sig, multi_T=False)
        M_2b_pp = eval_coupled_proton_from_pred(cp, vc, p_red_2b_pp, multi_T=True)
        M_2b_pn = eval_coupled_2b_pinu_fast(pinu_data, N_red, cp, vc, nk)
        w_Jp = []
        for st_i in range(2):
            w0 = sum(vc[k, st_i]**2 for k, (ip, _) in enumerate(cp["coup_basis"]) if cp["p_states"][ip][0] == 0)
            w1 = sum(vc[k, st_i]**2 for k, (ip, _) in enumerate(cp["coup_basis"]) if cp["p_states"][ip][0] == 1)
            w2 = sum(vc[k, st_i]**2 for k, (ip, _) in enumerate(cp["coup_basis"]) if cp["p_states"][ip][0] == 2)
            w_Jp.append(dict(w0=float(w0), w1=float(w1), w2=float(w2)))
        A_tot, A_parts = [], {}
        for T in range(3):
            M_1n = eval_coupled_1b_neutron_op(cp, vc, nu_sp, ns, sys_op["mat_nu"][T], nu_names)
            M_1p = eval_coupled_proton_from_pred(cp, vc, p_red_1b[T], multi_T=False)
            M_t = M_1n + M_1p + M_2b_pn[T] + M_2b_pp[T]
            A_tot.append(M_t)
            A_parts[f"A{T}"] = dict(
                m_1b_nu=M_1n.tolist(), m_1b_pi=M_1p.tolist(),
                m_2b_pn=M_2b_pn[T].tolist(), m_2b_pp=M_2b_pp[T].tolist(),
                total=M_t.tolist(),
            )
        a1_lssm_min, p1_lssm = min_a1_bound(LSSM_1["a1"], LSSM_2["a1"], abs(A_tot[1][0, 1]))
        a1_self_min, p1_self = min_a1_bound(A_tot[1][0, 0], A_tot[1][1, 1], abs(A_tot[1][0, 1]))
        # Also evaluate a0, a2 at the (p1, destructive phase) that achieves min a1 with LSSM diagonals!
        sgn_rel_01 = math.copysign(1.0, A_tot[0][0, 1] * A_tot[1][0, 1]) if abs(A_tot[0][0, 1] * A_tot[1][0, 1]) > 1e-12 else 0.0
        sgn_rel_21 = math.copysign(1.0, A_tot[2][0, 1] * A_tot[1][0, 1]) if abs(A_tot[2][0, 1] * A_tot[1][0, 1]) > 1e-12 else 0.0
        a0_at_mina1 = p1_lssm * LSSM_1["a0"] + (1.0 - p1_lssm) * LSSM_2["a0"] - 2.0 * math.sqrt(p1_lssm * (1.0 - p1_lssm)) * sgn_rel_01 * abs(A_tot[0][0, 1])
        a2_at_mina1 = p1_lssm * LSSM_1["a2"] + (1.0 - p1_lssm) * LSSM_2["a2"] - 2.0 * math.sqrt(p1_lssm * (1.0 - p1_lssm)) * sgn_rel_21 * abs(A_tot[2][0, 1])

        coupled_res[lbl] = dict(
            dim_c=len(cp["coup_basis"]),
            dE21=float(cp["evals"][1] - cp["evals"][0]),
            w_Jp=w_Jp,
            sigma_nu_z=[float(sig_n[0, 0]), float(sig_n[1, 1])],
            sigma_pi_z=[float(sig_p[0, 0]), float(sig_p[1, 1])],
            parts=A_parts,
            abs_A12=[float(abs(A_tot[T][0, 1])) for T in range(3)],
            min_a1_with_LSSM_diag=a1_lssm_min, p1_at_min_LSSM=p1_lssm,
            a0_at_min_a1_LSSM=float(a0_at_mina1), a2_at_min_a1_LSSM=float(a2_at_mina1),
            min_a1_self_consistent=a1_self_min, p1_at_min_self=p1_self,
        )
        if lbl in ("JPCS_nk20_Jp02", "JPCS_nk20_Jp012", "CalLSSM_nk20_Jp02", "CalLSSM_nk20_Jp012"):
            coupled_objs[lbl] = (cp, A_tot)
        print(f"  {lbl:<22} (dE={cp['evals'][1]-cp['evals'][0]:.3f}): "
              f"A0=({A_tot[0][0,0]:+5.2f},{A_tot[0][1,1]:+5.2f},|{abs(A_tot[0][0,1]):.3f}|) "
              f"A1=({A_tot[1][0,0]:+5.2f},{A_tot[1][1,1]:+5.2f},|{abs(A_tot[1][0,1]):.3f}|) "
              f"A2=({A_tot[2][0,0]:+5.2f},{A_tot[2][1,1]:+5.2f},|{abs(A_tot[2][0,1]):.3f}|) "
              f"=> min a1(LSSM)={a1_lssm_min:+.3f} [a0@min={a0_at_mina1:+.2f}], self={a1_self_min:+.3f}")
    out["coupled_models"] = coupled_res

    # ------------------------------------------------------------
    # 6. Full pi x nu projection of spherical SkM* HFB with full (A0, A1, A2)
    # ------------------------------------------------------------
    print("\n=== 6. SPHERICAL SkM* HFB FULL pi x nu PROJECTION (with complete A_0, A_1, A_2) ===")
    p0 = pi_sols["p0"]
    pi_v2_h = {"2s1/2": 0.556, "1d3/2": 0.1605, "0h11/2": 0.0187, "1d5/2": 0.0043, "0g7/2": 0.0009}
    sp_p, b_p = p0["sp"], p0["basis"]
    ov_p_m = np.zeros(len(b_p))
    for i, (a, b) in enumerate(b_p):
        sa, sb = sp_p[a], sp_p[b]
        if sa["oi"] == sb["oi"] and abs(sa["m"] + sb["m"]) < 1e-9:
            v2 = pi_v2_h[sa["name"]]
            ph = (-1)**int(round(sa["j"] - sa["m"])) if sa["m"] > 0 else -((-1)**int(round(sa["j"] + sa["m"])))
            ov_p_m[i] = ph * math.sqrt(v2 / (1.0 - v2))
    ov_p_eig = p0["evecs_m"].T @ ov_p_m
    ov_p_eig /= float(np.linalg.norm(ov_p_eig))

    skm_pair_v2 = {"2p1/2": 0.5, "1f5/2": 0.630, "2p3/2": 0.350, "0i13/2": 0.046, "1f7/2": 0.007, "0h9/2": 0.010}
    skm_pair_v2["1f5/2"] = (6.0 - (4 * 0.350 + 14 * 0.046 + 8 * 0.007 + 10 * 0.010)) / 6.0
    sky_j = build_skyrme_bcs_state_in_hole_basis(NU_ORBS_JPCS, skm_pair_v2, nilsson_beta=0.0, blk_idx=0)
    pj_j = compute_exact_projected_norm_and_overlaps(sky_j, nu_sp_j, n12_j["evecs"][:, :20], n_beta=24, n_phi=10)
    sky_c = build_skyrme_bcs_state_in_hole_basis(orbs_cal, skm_pair_v2, nilsson_beta=0.0, blk_idx=0)
    pj_c = compute_exact_projected_norm_and_overlaps(sky_c, nu_sp_c, n12_c["evecs"][:, :20], n_beta=24, n_phi=10)

    skm_proj_res = {}
    for lbl, pj in [("JPCS_nk20_Jp02", pj_j), ("JPCS_nk20_Jp012", pj_j),
                    ("CalLSSM_nk20_Jp02", pj_c), ("CalLSSM_nk20_Jp012", pj_c)]:
        cp, A_tot = coupled_objs[lbl]
        cb, ps, ns = cp["coup_basis"], cp["p_states"], cp["n_states"]
        ov_c = np.zeros(len(cb))
        for k, (ip, in_) in enumerate(cb):
            Jp, kp, _ = ps[ip]
            Jn, kn, _ = ns[in_]
            if Jp == 0 and abs(Jn - 0.5) < 1e-6:
                ov_c[k] = ov_p_eig[kp] * pj["amps"][kn]
        amps = cp["evecs"].T @ ov_c
        probs = amps**2
        c_vec = amps[:2] / math.sqrt(probs[0] + probs[1])
        a_2st = [float(c_vec @ A_tot[T] @ c_vec) for T in range(3)]
        # Also evaluate with LSSM diagonals + this model's signed off-diagonals at projected (c_1, c_2)
        a_2st_lssm = []
        for T, k_obs in enumerate(["a0", "a1", "a2"]):
            M_hyb = np.array([[LSSM_1[k_obs], A_tot[T][0, 1]], [A_tot[T][0, 1], LSSM_2[k_obs]]])
            a_2st_lssm.append(float(c_vec @ M_hyb @ c_vec))
        skm_proj_res[lbl] = dict(
            p1=float(probs[0]), p2=float(probs[1]), sum_12=float(probs[0] + probs[1]),
            sum_all=float(np.sum(probs)), a1_amp=float(amps[0]), a2_amp=float(amps[1]),
            two_state_self_A=a_2st, two_state_lssm_diag_A=a_2st_lssm,
        )
        print(f"  {lbl:<20}: |alpha|^2={probs[0]:.5f}, |beta|^2={probs[1]:.5f}, sum_all={float(np.sum(probs)):.4f} | "
              f"2st(self)=({a_2st[0]:+.2f},{a_2st[1]:+.2f},{a_2st[2]:+.2f}), "
              f"2st(LSSM diag)=({a_2st_lssm[0]:+.2f},{a_2st_lssm[1]:+.2f},{a_2st_lssm[2]:+.2f})")
    out["skm_coupled_projections"] = skm_proj_res

    # ------------------------------------------------------------
    # 7. Exact joint 3-channel (a0, a1, a2) coherent fit over (p1, cos_phi)
    # ------------------------------------------------------------
    print("\n=== 7. EXACT JOINT 3-CHANNEL COHERENT FIT (a0, a1, a2) AGAINST BAN TABLE IV ===")
    p_grid = np.linspace(0.0, 1.0, 1001)
    c_grid = np.linspace(-1.0, 1.0, 401)
    Pg, Cg = np.meshgrid(p_grid, c_grid, indexing="ij")
    S2g = 2.0 * np.sqrt(Pg * (1.0 - Pg)) * Cg
    v1_arr = [LSSM_1["a0"], LSSM_1["a1"], LSSM_1["a2"]]
    v2_arr = [LSSM_2["a0"], LSSM_2["a1"], LSSM_2["a2"]]
    ban_keys = ["HFB_SkM*_sph", "HF_SLy4", "HFB_SLy4", "HF_SV", "HF_SIII"]
    joint_fits = {}
    for m_lbl in ["JPCS_nk20_Jp02", "JPCS_nk20_Jp012", "CalLSSM_nk20_Jp02", "CalLSSM_nk20_Jp012_sh", "CalLSSM_nk20_Jp012"]:
        parts = coupled_res[m_lbl]["parts"]
        offs = [parts[f"A{T}"]["total"][0][1] for T in range(3)]
        A_pred = [Pg * v1_arr[T] + (1.0 - Pg) * v2_arr[T] + S2g * offs[T] for T in range(3)]
        joint_fits[m_lbl] = {}
        for bname in ban_keys:
            tgt = [TARGETS[bname]["a0"], TARGETS[bname]["a1"], TARGETS[bname]["a2"]]
            err_v1 = np.maximum.reduce([np.abs(A_pred[T] - tgt[T]) / abs(v1_arr[T]) for T in range(3)])
            idx = np.unravel_index(int(np.argmin(err_v1)), err_v1.shape)
            entry = dict(
                best_joint_err_v1=float(err_v1[idx]),
                best_joint_pred=[float(A_pred[T][idx]) for T in range(3)],
                best_joint_p1=float(Pg[idx]), best_joint_cosphi=float(Cg[idx]),
            )
            mask_a1 = np.abs(A_pred[1] - tgt[1]) <= 0.05
            if np.any(mask_a1):
                err_02 = np.where(mask_a1, np.maximum(np.abs(A_pred[0] - tgt[0]) / abs(v1_arr[0]),
                                                      np.abs(A_pred[2] - tgt[2]) / abs(v1_arr[2])), 1e9)
                idx2 = np.unravel_index(int(np.argmin(err_02)), err_02.shape)
                entry["a1_reachable"] = True
                entry["at_a1_match"] = dict(
                    pred=[float(A_pred[T][idx2]) for T in range(3)],
                    p1=float(Pg[idx2]), cosphi=float(Cg[idx2]),
                )
            else:
                entry["a1_reachable"] = False
                entry["min_a1_grid"] = float(np.min(A_pred[1]))
            joint_fits[m_lbl][bname] = entry
        print(f"  {m_lbl:<22}: SkM* err/v1={joint_fits[m_lbl]['HFB_SkM*_sph']['best_joint_err_v1']:.3f}, "
              f"SLy4 err/v1={joint_fits[m_lbl]['HF_SLy4']['best_joint_err_v1']:.3f}, "
              f"SV a1_reach={joint_fits[m_lbl]['HF_SV']['a1_reachable']}, "
              f"SIII a1_reach={joint_fits[m_lbl]['HF_SIII']['a1_reachable']}")
    out["joint_3channel_fits"] = joint_fits

    # ------------------------------------------------------------
    # 8. Coupling-strength sensitivity (k2_np = 0.020, 0.030, 0.045 on Cal-LSSM, nk=20, full 1b+2b)
    # ------------------------------------------------------------
    print("\n=== 8. PROTON-NEUTRON COUPLING SENSITIVITY (Cal-LSSM, nk=20, full 1b+2b) ===")
    knp_scan = {}
    for knp in [0.020, 0.030, 0.045]:
        for inc1 in [False, True]:
            cp = build_coupled_hg199_ext(nu_sp_c, ns_c20, pi_sols, k2_np=knp, include_Jp1=inc1)
            vc = cp["evecs"][:, :2]
            M_pp = eval_coupled_proton_from_pred(cp, vc, p_red_2b_pp, multi_T=True)
            M_pn = eval_coupled_2b_pinu_fast(pinu_data, N_red_c, cp, vc, 20)
            M1 = (eval_coupled_1b_neutron_op(cp, vc, nu_sp_c, ns_c20, sys_op["mat_nu"][1], nu_names)
                  + eval_coupled_proton_from_pred(cp, vc, p_red_1b[1], multi_T=False)
                  + M_pn[1] + M_pp[1])
            a12 = abs(float(M1[0, 1]))
            ma1, p1_m = min_a1_bound(LSSM_1["a1"], LSSM_2["a1"], a12)
            mself, _ = min_a1_bound(float(M1[0, 0]), float(M1[1, 1]), a12)
            key = f"knp{knp:.3f}_Jp{'012' if inc1 else '02'}"
            knp_scan[key] = dict(dE21=float(cp["evals"][1] - cp["evals"][0]), A1=M1.tolist(),
                                 abs_A1_12=a12, min_a1_LSSM=ma1, min_a1_self=mself)
            print(f"  {key:<18}: dE={cp['evals'][1]-cp['evals'][0]:.3f} A1=({M1[0,0]:+5.2f},{M1[1,1]:+5.2f},|{a12:.3f}|) "
                  f"=> min a1(LSSM)={ma1:+.3f}, self={mself:+.3f}")
    out["knp_sensitivity_scan"] = knp_scan

    # ------------------------------------------------------------
    # 9. Contact-limit (m_pi -> inf) benchmark on coupled JPCS 1643 (nk=20, Jp=0,2)
    # ------------------------------------------------------------
    print("\n=== 9. CONTACT LIMIT (m_pi -> inf) BENCHMARK (JPCS 1643, nk=20, Jp=0,2) ===")
    sys_con = build_exact_pb_1p1h_system(A=199, N_max_p=8, n_r=140, m_pi_MeV=138.039, contact=True, r2_ch_Z=80)
    p_red_1b_con = [precompute_proton_reduced_1b(pi_sols, sys_con["mat_pi"][T], pi_names) for T in range(3)]
    p_red_2b_pp_con, _ = precompute_proton_reduced_2b_pipi(sys_con, pi_sols)
    cp_j02 = coupled_objs["JPCS_nk20_Jp02"][0]
    vc_j02 = cp_j02["evecs"][:, :2]
    M_pp_con = eval_coupled_proton_from_pred(cp_j02, vc_j02, p_red_2b_pp_con, multi_T=True)
    contact_bench = {}
    for T in range(3):
        Mn = eval_coupled_1b_neutron_op(cp_j02, vc_j02, nu_sp_j, ns_j20, sys_con["mat_nu"][T], nu_names)
        Mp = eval_coupled_proton_from_pred(cp_j02, vc_j02, p_red_1b_con[T], multi_T=False)
        Mt = Mn + Mp + M_pp_con[T]
        contact_bench[f"A{T}"] = Mt.tolist()
        print(f"  Contact A_{T} (1b_nu+1b_pi+2b_pp): diag=({Mt[0,0]:+6.3f},{Mt[1,1]:+6.3f}), off={Mt[0,1]:+6.3f}")
    out["contact_limit_benchmark_jpcs"] = contact_bench

    out_path = os.path.join(SCRIPT_DIR, "exact_isovector_1p1h.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} (total runtime: {time.time()-t_start:.1f}s)")


if __name__ == "__main__":
    main()
