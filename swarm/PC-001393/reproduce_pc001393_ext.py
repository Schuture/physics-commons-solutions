#!/usr/bin/env python3
"""
Extension reproduction script for PC-001393:
  Section E1: Exact finite-J & full 2nd-order Schrieffer-Wolff (SW) 2-body
              defect-magnon S-matrix (superexchange + virtual-triplon -3/4 J P_{Lambda^3}
              + all 3-site correlated hopping terms):
              - Direct L=8 Fock-space SW projection verifying exact psi_+/psi_- decoupling
                and exact hole+magnon = symmetric (+) channel isomorphism.
              - Exact SymPy symbolic proofs of small-k_m Goldstone laws for minimal t-J
                and full 2nd-order SW (proving exact cancellation of O((J/t)^2) hole-magnon
                reflection by 3-site correlated hopping vs enhancement of SU(3) doublon
                Goldstone scattering).
              - High-precision numerical verification of unitarity, k_m=0 SU(3) Goldstone
                transparency, and all closed-form formulas across J/t and k_d.
  Section E2: Exact matrix-free open-chain L=10 SU(3) Chebyshev quantum dynamics
              (dim = 590,490 for 1 doublon, no periodic-ring wrap-around):
              - Exact L=5 continuity & Hermiticity checks (||i[H,X] - J_tot|| < 1e-14).
              - Open-chain L=10 Domain-Wall Quench (J=0 and J/t=0.2, t in [1,2,3,4,6])
                comparing clean, 1-hole, 1-doublon (minimal t-J), and 1-doublon + (-3/4 J P_{Lambda^3}).
              - Open-chain L=10 Central-Bond Bulk Conductivity sigma_ex^{mid}(t),
                sigma_hop^{mid}(t), D_tot^{mid}(t) at J/t=0.2 (t in [2,4,6,8,10]),
                eliminating the L=9 periodic-ring wrap-around cleanly.

Run:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 python3 reproduce_pc001393_ext.py
Writes:
  data_pc001393_ext.json
"""
import os
import time
import json
import numpy as np
import sympy as sp
from scipy.special import jv

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_JSON = os.path.join(OUT_DIR, "data_pc001393_ext.json")

# ======================================================================
# SECTION E1: EXACT FINITE-J & FULL 2ND-ORDER SCHRIEFFER-WOLFF S-MATRIX
# ======================================================================
def _fermion_hop_apply(state, i, j, c):
    b_i, b_j = 3 * i + c, 3 * j + c
    if not ((state >> b_i) & 1) or ((state >> b_j) & 1):
        return None, 0
    lo, hi = (b_i, b_j) if b_i < b_j else (b_j, b_i)
    mask = ((1 << hi) - 1) ^ ((1 << (lo + 1)) - 1)
    sign = -1 if (bin(state & mask).count("1") & 1) else 1
    return (state ^ (1 << b_i)) | (1 << b_j), sign

def _hubbard_V(state, L):
    v = 0
    for s in range(L):
        n = bin((state >> (3 * s)) & 7).count("1")
        v += n * (n - 1) // 2
    return v

def verify_fock_sw_L8():
    """Exact L=8 Fock-space 2nd-order SW check of psi_+/psi_- decoupling and hole=(+) isomorphism."""
    L = 8
    # 1. Doublon + magnon P-space on L=8 ring (N1=L-1, N2=1, N3=1)
    p_states = {}
    for xd in range(L):
        st0 = 0
        for s in range(L):
            st0 |= ((1 << (3*s+1)) | (1 << (3*s+2))) if s == xd else (1 << (3*s+0))
        p_states[st0] = (0, xd, 0)
        for m in range(1, L):
            xm = (xd + m) % L
            st1 = st2 = 0
            for s in range(L):
                if s == xd:
                    st1 |= (1 << (3*s+0)) | (1 << (3*s+2))
                    st2 |= (1 << (3*s+0)) | (1 << (3*s+1))
                elif s == xm:
                    st1 |= (1 << (3*s+1))
                    st2 |= (1 << (3*s+2))
                else:
                    st1 |= (1 << (3*s+0))
                    st2 |= (1 << (3*s+0))
            p_states[st1] = (1, xd, m)
            p_states[st2] = (2, xd, m)
    inv_map = {v: k for k, v in p_states.items()}
    H1_tr, H2_tr = {}, {}
    for ch, m in [(0, 0)] + [(c, m) for m in range(1, L) for c in (1, 2)]:
        st = inv_map[(ch, 0, m)]
        q_amps = {}
        t1 = []
        for i in range(L):
            j = (i + 1) % L
            for a, b in [(i, j), (j, i)]:
                for c in range(3):
                    nst, sgn = _fermion_hop_apply(st, a, b, c)
                    if nst is None:
                        continue
                    amp = -1.0 * sgn
                    if nst in p_states:
                        c2, xd2, m2 = p_states[nst]
                        dxd = xd2 if xd2 <= L // 2 else xd2 - L
                        t1.append((c2, m2, dxd, amp))
                    else:
                        q_amps[nst] = q_amps.get(nst, 0.0) + amp
        H1_tr[(ch, m)] = t1
        t2_dict = {}
        for qst, qamp in q_amps.items():
            dV = _hubbard_V(qst, L) - 1
            for i in range(L):
                j = (i + 1) % L
                for a, b in [(i, j), (j, i)]:
                    for c in range(3):
                        nst, sgn = _fermion_hop_apply(qst, a, b, c)
                        if nst is None or nst not in p_states:
                            continue
                        c2, xd2, m2 = p_states[nst]
                        dxd = xd2 if xd2 <= L // 2 else xd2 - L
                        val = -0.5 * (-1.0 * sgn) * qamp / dV  # units of J = 2 t^2/U
                        key = (c2, m2, dxd)
                        t2_dict[key] = t2_dict.get(key, 0.0) + val
        H2_tr[(ch, m)] = [(k[0], k[1], k[2], v) for k, v in t2_dict.items() if abs(v) > 1e-14]

    # Check exact psi_+/psi_- decoupling at generic P = 0.731
    P_test = 0.731
    idx_map = {(0, 0): 0}
    for m in range(1, L):
        idx_map[(1, m)] = 2 * m - 1
        idx_map[(2, m)] = 2 * m
    dim = 2 * L - 1
    H1_P = np.zeros((dim, dim), dtype=complex)
    H2_P = np.zeros((dim, dim), dtype=complex)
    for (ch, m), lst in H1_tr.items():
        col = idx_map[(ch, m)]
        for c2, m2, dxd, amp in lst:
            H1_P[idx_map[(c2, m2)], col] += amp * np.exp(-1j * P_test * dxd)
    for (ch, m), lst in H2_tr.items():
        col = idx_map[(ch, m)]
        for c2, m2, dxd, amp in lst:
            H2_P[idx_map[(c2, m2)], col] += amp * np.exp(-1j * P_test * dxd)
    U = np.zeros((dim, dim))
    U[0, L - 1] = 1.0
    s2 = 1.0 / np.sqrt(2.0)
    for m in range(1, L):
        i1, i2 = idx_map[(1, m)], idx_map[(2, m)]
        U[i1, m - 1] = s2; U[i2, m - 1] = s2
        U[i1, L + m - 1] = s2; U[i2, L + m - 1] = -s2
    H1_pm = U.T @ H1_P @ U
    H2_pm = U.T @ H2_P @ U
    cross1 = float(np.max(np.abs(H1_pm[:L-1, L-1:])))
    cross2 = float(np.max(np.abs(H2_pm[:L-1, L-1:])))

    # 2. Exact L=8 hole + magnon H2(P) vs doublon H2(+)(P)
    ph_states = {}
    for xh in range(L):
        for m in range(1, L):
            xm = (xh + m) % L
            st = 0
            for s in range(L):
                if s == xh:
                    continue
                st |= (1 << (3*s+1)) if s == xm else (1 << (3*s+0))
            ph_states[st] = (xh, m)
    inv_h = {v: k for k, v in ph_states.items()}
    H2_hole_P = np.zeros((L - 1, L - 1), dtype=complex)
    for m in range(1, L):
        st = inv_h[(0, m)]
        q_amps = {}
        for i in range(L):
            j = (i + 1) % L
            for a, b in [(i, j), (j, i)]:
                for c in range(3):
                    nst, sgn = _fermion_hop_apply(st, a, b, c)
                    if nst is None or nst in ph_states:
                        continue
                    q_amps[nst] = q_amps.get(nst, 0.0) - 1.0 * sgn
        for qst, qamp in q_amps.items():
            dV = _hubbard_V(qst, L)
            for i in range(L):
                j = (i + 1) % L
                for a, b in [(i, j), (j, i)]:
                    for c in range(3):
                        nst, sgn = _fermion_hop_apply(qst, a, b, c)
                        if nst is None or nst not in ph_states:
                            continue
                        xh2, m2 = ph_states[nst]
                        dxh = xh2 if xh2 <= L // 2 else xh2 - L
                        val = -0.5 * (-1.0 * sgn) * qamp / dV
                        H2_hole_P[m2 - 1, m - 1] += val * np.exp(-1j * P_test * dxh)
    hole_iso_err = float(np.max(np.abs(H2_hole_P - H2_pm[:L-1, :L-1])))
    assert cross1 < 1e-14 and cross2 < 1e-14 and hole_iso_err < 1e-14
    return dict(H1_pm_decouple_err=cross1, H2_fullSW_pm_decouple_err=cross2,
                H2_hole_equals_doublon_plus_err=hole_iso_err)

def solve_doublon_finiteJ(k_d, k_m, J, t=1.0, triplon=True, threesite=True):
    """Exact infinite-line 2-body doublon-magnon S-matrix (minimal t-J, +triplon, or full 2nd-order SW)."""
    P = k_d + k_m
    eP, emP = np.exp(1j * P), np.exp(-1j * P)
    e2P, em2P = np.exp(2j * P), np.exp(-2j * P)
    tau_p = t * emP + J
    tau_m = t * eP + J
    E = 2.0 * t * np.cos(k_d) + 2.0 * J * (np.cos(k_m) - 1.0)
    z_in = np.exp(1j * k_m)
    z_ref = (tau_m / tau_p) / z_in
    v_rel = 2.0 * t * np.sin(k_d) - 2.0 * J * np.sin(k_m)
    assert v_rel > 1e-12

    c_3s = 0.5 * J if threesite else 0.0
    c_tr = 1.0 if triplon else 0.0

    # Symmetric (+) channel
    A_p = np.zeros((6, 6), dtype=complex)
    b_p = np.zeros(6, dtype=complex)
    A_p[0, 0] = 1.0; A_p[0, 4] = -z_ref**(-2); b_p[0] = z_in**(-2)
    A_p[1, 3] = 1.0; A_p[1, 5] = -z_in**(+2)
    A_p[2, 4] = tau_m * z_ref**(-3); b_p[2] = -tau_m * z_in**(-3)
    A_p[2, 0] = -2.0 * J - E; A_p[2, 1] = tau_p; A_p[2, 2] = -c_3s * em2P; A_p[2, 3] = +c_3s * em2P
    A_p[3, 0] = tau_m; A_p[3, 1] = -1.0 * J - E; A_p[3, 2] = +t * emP + c_3s * em2P; A_p[3, 3] = -c_3s * em2P
    A_p[4, 0] = -c_3s * e2P; A_p[4, 1] = +t * eP + c_3s * e2P; A_p[4, 2] = -1.0 * J - E; A_p[4, 3] = tau_p
    A_p[5, 0] = +c_3s * e2P; A_p[5, 1] = -c_3s * e2P; A_p[5, 2] = tau_m; A_p[5, 3] = -2.0 * J - E; A_p[5, 5] = tau_p * z_in**(+3)
    sol_p = np.linalg.solve(A_p, b_p)
    r_p, t_p = sol_p[4], sol_p[5]

    # Antisymmetric (-) channel + |0>
    s2 = np.sqrt(2.0)
    A_m = np.zeros((7, 7), dtype=complex)
    b_m = np.zeros(7, dtype=complex)
    A_m[0, 0] = 1.0; A_m[0, 5] = -z_ref**(-2); b_m[0] = z_in**(-2)
    A_m[1, 4] = 1.0; A_m[1, 6] = -z_in**(+2)
    A_m[2, 5] = tau_m * z_ref**(-3); b_m[2] = -tau_m * z_in**(-3)
    A_m[2, 0] = -2.0 * J - E; A_m[2, 1] = tau_p; A_m[2, 3] = +c_3s * em2P; A_m[2, 4] = -c_3s * em2P
    A_m[3, 0] = tau_m; A_m[3, 1] = (-1.0 - 0.5 * c_tr) * J - E
    A_m[3, 2] = s2 * t * emP + c_tr * (s2 / 4.0) * J
    A_m[3, 3] = -t * emP - c_3s * em2P; A_m[3, 4] = +c_3s * em2P
    A_m[4, 1] = s2 * t * eP + c_tr * (s2 / 4.0) * J
    A_m[4, 2] = -0.5 * c_tr * J - E
    A_m[4, 3] = s2 * t * emP + c_tr * (s2 / 4.0) * J
    A_m[5, 0] = +c_3s * e2P; A_m[5, 1] = -t * eP - c_3s * e2P
    A_m[5, 2] = s2 * t * eP + c_tr * (s2 / 4.0) * J
    A_m[5, 3] = (-1.0 - 0.5 * c_tr) * J - E; A_m[5, 4] = tau_p
    A_m[6, 0] = -c_3s * e2P; A_m[6, 1] = +c_3s * e2P; A_m[6, 3] = tau_m; A_m[6, 4] = -2.0 * J - E; A_m[6, 6] = tau_p * z_in**(+3)
    sol_m = np.linalg.solve(A_m, b_m)
    r_m, t_m = sol_m[5], sol_m[6]

    u_err = float(max(abs(abs(t_p)**2 + abs(r_p)**2 - 1.0), abs(abs(t_m)**2 + abs(r_m)**2 - 1.0)))
    t11 = 0.5 * (t_p + t_m); t21 = 0.5 * (t_p - t_m)
    r11 = 0.5 * (r_p + r_m); r21 = 0.5 * (r_p - r_m)
    return dict(t_p=t_p, r_p=r_p, t_m=t_m, r_m=r_m,
                P_swap=float(abs(t21)**2 + abs(r21)**2),
                P_refl=float(abs(r11)**2 + abs(r21)**2),
                R_hole=float(abs(r_p)**2), u_err=u_err)

def run_symbolic_finiteJ_sw():
    """Fast exact SymPy proofs (<3s via linear_eq_to_matrix + LUsolve) of all finite-J and full 2nd-order SW Goldstone laws."""
    u, km, J, c3, ctr = sp.symbols("u k_m J c_3 c_tr")
    I = sp.I
    eP = u * (1 + I * km); emP = (1 / u) * (1 - I * km)
    e2P = u**2 * (1 + 2 * I * km); em2P = (1 / u**2) * (1 - 2 * I * km)
    tau_p = emP + J; tau_m = eP + J
    E = u + 1 / u
    z0 = (u + J) / (1 / u + J)

    def lin(expr):
        return sp.diff(expr, km).subs(km, 0)
    def abs_sq_u(expr):
        return sp.cancel(expr * expr.subs({I: -I, u: 1 / u}))
    def abs_sq_J(expr):
        return sp.factor(sp.cancel(expr * expr.subs(I, -I)))
    def solve_lin(eqs, syms):
        A, b = sp.linear_eq_to_matrix(eqs, syms)
        sol = A.solve(b, method="DM")
        return {s: sp.cancel(sol[i]) for i, s in enumerate(syms)}

    # 1. Symmetric (+) channel = hole + magnon (minimal t-J: c3=0; full 2nd-SW: c3=J/2)
    r1, t1, a1, b1 = sp.symbols("r1 t1 a1 b1")
    pm2 = 1 + (-2*I + r1 / z0**2) * km; pm3 = 1 + (-3*I + r1 / z0**3) * km
    pm1 = 1 + a1 * km; pp1 = 1 + b1 * km
    pp2 = 1 + (t1 + 2*I) * km; pp3 = 1 + (t1 + 3*I) * km
    eq_p_raw = [
        lin(tau_m * pm3 + (-2*J - E) * pm2 + tau_p * pm1 - c3 * em2P * pp1 + c3 * em2P * pp2),
        lin(tau_m * pm2 + (-J - E) * pm1 + (emP + c3 * em2P) * pp1 - c3 * em2P * pp2),
        lin(-c3 * e2P * pm2 + (eP + c3 * e2P) * pm1 + (-J - E) * pp1 + tau_p * pp2),
        lin(c3 * e2P * pm2 - c3 * e2P * pm1 + tau_m * pp1 + (-2*J - E) * pp2 + tau_p * pp3),
    ]
    sol_p_min = solve_lin([e.subs(c3, 0) for e in eq_p_raw], [r1, t1, a1, b1])
    sol_p_sw = solve_lin([e.subs(c3, J / 2) for e in eq_p_raw], [r1, t1, a1, b1])
    r1_min, t1_min = sol_p_min[r1], sol_p_min[t1]
    r1_sw, t1_sw = sol_p_sw[r1], sol_p_sw[t1]

    # Assert exact minimal t-J hole reflection = J^2 identically for all u, J
    assert sp.cancel(abs_sq_u(r1_min) - J**2) == 0
    # Assert exact O(J^2) cancellation for full 2nd-order SW hole reflection
    R_sw_exact = abs_sq_u(r1_sw)
    R_sw_J4 = sp.series(R_sw_exact, J, 0, 5).removeO()
    assert sp.cancel(R_sw_J4.coeff(J, 2)) == 0 and sp.cancel(R_sw_J4.coeff(J, 3)) == 0
    assert sp.cancel(R_sw_J4.coeff(J, 4) - sp.Rational(9, 16) * (u + 1 / u)**2) == 0
    R_sw_pi2_ser = sp.series(R_sw_exact.subs(u, I), J, 0, 9).removeO()
    assert sp.cancel(R_sw_pi2_ser - (sp.Rational(9, 16) * J**6 + sp.Rational(9, 32) * J**8)) == 0

    # 2. Antisymmetric (-) channel + |0> (use symbol s2 with s2^2=2 so SymPy stays in fast polynomial domain)
    rm1, tm1, am1, bm1, c01, s2 = sp.symbols("rm1 tm1 am1 bm1 c01 s2")
    mm2 = 1 + (-2*I + rm1 / z0**2) * km; mm3 = 1 + (-3*I + rm1 / z0**3) * km
    mm1 = 1 + am1 * km; mp1 = 1 + bm1 * km; p0 = s2 + c01 * km
    mp2 = 1 + (tm1 + 2*I) * km; mp3 = 1 + (tm1 + 3*I) * km
    eq_m_raw = [
        lin(tau_m * mm3 + (-2*J - E) * mm2 + tau_p * mm1 + c3 * em2P * mp1 - c3 * em2P * mp2),
        lin(tau_m * mm2 + ((-1 - ctr/2)*J - E) * mm1 + (s2*emP + ctr*s2/4*J) * p0 + (-emP - c3*em2P) * mp1 + c3*em2P * mp2),
        lin((s2*eP + ctr*s2/4*J) * mm1 + (-ctr/2*J - E) * p0 + (s2*emP + ctr*s2/4*J) * mp1),
        lin(c3 * e2P * mm2 + (-eP - c3*e2P) * mm1 + (s2*eP + ctr*s2/4*J) * p0 + ((-1 - ctr/2)*J - E) * mp1 + tau_p * mp2),
        lin(-c3 * e2P * mm2 + c3 * e2P * mm1 + tau_m * mp1 + (-2*J - E) * mp2 + tau_p * mp3),
    ]
    def sub_s2(expr):
        # Substitute even powers of s2 -> 2 (exact since c01 is linear in s2, so rm1, tm1 depend only on s2^2)
        return sp.cancel(sp.expand(expr).subs({s2**6: 8, s2**4: 4, s2**2: 2}))

    def solve_lin_m(eqs, syms):
        A, b = sp.linear_eq_to_matrix(eqs, syms)
        sol = A.solve(b, method="DM")
        return {s: sub_s2(sp.cancel(sol[i])) for i, s in enumerate(syms)}

    # 2a. Minimal t-J doublon (ALL u, J)
    sol_m_min = solve_lin_m([e.subs({c3: 0, ctr: 0}) for e in eq_m_raw], [rm1, tm1, am1, bm1, c01])
    t21_min = sp.cancel(sp.Rational(1, 2) * (t1_min - sol_m_min[tm1]))
    r11_min = sp.cancel(sp.Rational(1, 2) * (r1_min + sol_m_min[rm1]))
    r21_min = sp.cancel(sp.Rational(1, 2) * (r1_min - sol_m_min[rm1]))
    assert sp.cancel(abs_sq_u(t21_min) - 1) == 0
    sin2_u = -((u - 1 / u)**2) / 4
    cos_u = (u + 1 / u) / 2
    Pr_min_target = (1 + 2 * J * cos_u + J**2) / (2 * sin2_u)
    Ps_min_target = 1 + Pr_min_target / 2
    assert sp.cancel(abs_sq_u(r11_min) + abs_sq_u(r21_min) - Pr_min_target) == 0
    assert sp.cancel(abs_sq_u(t21_min) + abs_sq_u(r21_min) - Ps_min_target) == 0

    # 2b. Full 2nd-order SW doublon at k_d = pi/2 (u=I, ALL J)
    sol_m_sw_pi2 = solve_lin_m([e.subs({c3: J / 2, ctr: 1, u: I}) for e in eq_m_raw], [rm1, tm1, am1, bm1, c01])
    t21_sw_pi2 = sp.cancel(sp.Rational(1, 2) * (t1_sw.subs(u, I) - sol_m_sw_pi2[tm1]))
    r11_sw_pi2 = sp.cancel(sp.Rational(1, 2) * (r1_sw.subs(u, I) + sol_m_sw_pi2[rm1]))
    r21_sw_pi2 = sp.cancel(sp.Rational(1, 2) * (r1_sw.subs(u, I) - sol_m_sw_pi2[rm1]))
    Ps_sw_pi2 = abs_sq_J(t21_sw_pi2) + abs_sq_J(r21_sw_pi2)
    Pr_sw_pi2 = abs_sq_J(r11_sw_pi2) + abs_sq_J(r21_sw_pi2)
    Ps_ser = sp.series(Ps_sw_pi2, J, 0, 5).removeO()
    Pr_ser = sp.series(Pr_sw_pi2, J, 0, 5).removeO()
    assert sp.cancel(Ps_ser - (sp.Rational(5, 4) + sp.Rational(75, 64)*J**2 + sp.Rational(1923, 1024)*J**4)) == 0
    assert sp.cancel(Pr_ser - (sp.Rational(1, 2) + sp.Rational(75, 32)*J**2 + sp.Rational(2019, 512)*J**4)) == 0

    # 2c. General k_d O(J/t) expansion of full 2nd-order SW via fast 2-step perturbative LUsolve (<0.2s)
    eq_m_sw = [e.subs({c3: J / 2, ctr: 1}) for e in eq_m_raw]
    sol_m0 = solve_lin_m([e.subs(J, 0) for e in eq_m_sw], [rm1, tm1, am1, bm1, c01])
    dvars = sp.symbols("drm1 dtm1 dam1 dbm1 dc01")
    subs_O1 = {v: sol_m0[v] + dv * J for v, dv in zip([rm1, tm1, am1, bm1, c01], dvars)}
    eq_m1 = [sp.cancel(sp.diff(e.subs(subs_O1), J).subs(J, 0)) for e in eq_m_sw]
    sol_m1 = solve_lin_m(eq_m1, dvars)
    rm1_O1 = sol_m0[rm1] + sol_m1[dvars[0]] * J
    tm1_O1 = sol_m0[tm1] + sol_m1[dvars[1]] * J
    r1_sw_O1 = sp.series(r1_sw, J, 0, 2).removeO()
    t1_sw_O1 = sp.series(t1_sw, J, 0, 2).removeO()
    assert r1_sw_O1 == 0
    t21_O1 = sp.Rational(1, 2) * (t1_sw_O1 - tm1_O1)
    r21_O1 = sp.Rational(1, 2) * (-rm1_O1)
    Ps_O1_coeff = sp.cancel(sp.diff(abs_sq_u(t21_O1) + abs_sq_u(r21_O1), J).subs(J, 0))
    target_O1 = cos_u * (1 + 4 * sin2_u) / (4 * sin2_u)
    assert sp.cancel(Ps_O1_coeff - target_O1) == 0

    return dict(
        sympy_all_identities_proved=True,
        min_tJ_hole_R_over_km2="J^2 (exact for all k_h, J/t)",
        full_SW_hole_R_over_km2="(9/4) cos^2(k_h) (J/t)^4 + O((J/t)^5); at k_h=pi/2: (9/16)(J/t)^6 + (9/32)(J/t)^8 + ...",
        min_tJ_doublon_P_refl_over_km2="(1 + 2(J/t)cos(k_d) + (J/t)^2) / (2 sin^2 k_d) (exact for all k_d, J/t)",
        min_tJ_doublon_P_swap_over_km2="1 + (1 + 2(J/t)cos(k_d) + (J/t)^2) / (4 sin^2 k_d) (exact for all k_d, J/t)",
        full_SW_doublon_pi2_P_swap_over_km2="5/4 + (75/64)(J/t)^2 + (1923/1024)(J/t)^4 + ...",
        full_SW_doublon_pi2_P_refl_over_km2="1/2 + (75/32)(J/t)^2 + (2019/512)(J/t)^4 + ...",
        full_SW_doublon_gen_kd_O1_P_swap_over_km2="1 + 1/(4 sin^2 k_d) + [cos(k_d)(1 + 4 sin^2 k_d)/(4 sin^2 k_d)] (J/t) + O((J/t)^2)",
        full_SW_doublon_pi2_exact_J02_P_swap=float(Ps_sw_pi2.subs(J, sp.Rational(1, 5))),
        full_SW_doublon_pi2_exact_J02_P_refl=float(Pr_sw_pi2.subs(J, sp.Rational(1, 5))),
    )

def run_section_E1():
    print("=" * 82)
    print("SECTION E1: EXACT FINITE-J & FULL 2ND-ORDER SCHRIEFFER-WOLFF 2-BODY S-MATRIX")
    print("=" * 82)
    t0 = time.time()
    fock_chk = verify_fock_sw_L8()
    print(f"  L=8 Fock SW checks: H1 pm-decouple={fock_chk['H1_pm_decouple_err']:.2e}, "
          f"H2 full-SW pm-decouple={fock_chk['H2_fullSW_pm_decouple_err']:.2e}, "
          f"H2_hole==H2_doublon(+) err={fock_chk['H2_hole_equals_doublon_plus_err']:.2e}")
    sym_chk = run_symbolic_finiteJ_sw()
    print(f"  Exact SymPy proofs ALL PASSED ({time.time()-t0:.2f}s): "
          f"Full-SW J=0.2 (k_d=pi/2) P_swap/km^2={sym_chk['full_SW_doublon_pi2_exact_J02_P_swap']:.6f}, "
          f"P_refl/km^2={sym_chk['full_SW_doublon_pi2_exact_J02_P_refl']:.6f}")

    # Numerical scan at km=1e-4 across models & J/t
    km = 1e-4
    models_table = {}
    for name, Jv, tr, ts in [
        ("J=0",                  0.0, False, False),
        ("min_tJ_J=0.2",         0.2, False, False),
        ("tJ_triplon_J=0.2",     0.2, True,  False),
        ("full_SW_J=0.2",        0.2, True,  True),
        ("min_tJ_J=0.5",         0.5, False, False),
        ("full_SW_J=0.5",        0.5, True,  True),
        ("min_tJ_J=1.0",         1.0, False, False),
        ("full_SW_J=1.0",        1.0, True,  True),
    ]:
        max_u = 0.0
        max_km0 = 0.0
        for kd in np.linspace(0.4, np.pi - 0.4, 15):
            r0 = solve_doublon_finiteJ(kd, 0.0, Jv, triplon=tr, threesite=ts)
            max_km0 = max(max_km0, r0["P_swap"], r0["P_refl"], abs(r0["t_p"] - 1.0), abs(r0["t_m"] - 1.0))
            for km_t in (-0.3, -0.1, 0.1, 0.3):
                if 2 * np.sin(kd) - 2 * Jv * np.sin(km_t) > 0.05:
                    max_u = max(max_u, solve_doublon_finiteJ(kd, km_t, Jv, triplon=tr, threesite=ts)["u_err"])
        rs = solve_doublon_finiteJ(np.pi / 2, km, Jv, triplon=tr, threesite=ts)
        rs1 = solve_doublon_finiteJ(np.pi / 3, km, Jv, triplon=tr, threesite=ts)
        rs2 = solve_doublon_finiteJ(2 * np.pi / 3, km, Jv, triplon=tr, threesite=ts)
        assert max_u < 1e-13 and max_km0 < 1e-13
        models_table[name] = dict(
            J_over_t=Jv, unitarity_max_err=max_u, km0_transparency_err=max_km0,
            kd_pi2_P_swap_over_km2=rs["P_swap"] / km**2,
            kd_pi2_P_refl_over_km2=rs["P_refl"] / km**2,
            kd_pi2_R_hole_over_km2=rs["R_hole"] / km**2,
            kd_pi3_P_swap_over_km2=rs1["P_swap"] / km**2,
            kd_2pi3_P_swap_over_km2=rs2["P_swap"] / km**2,
        )
        print(f"    {name:18s} | u={max_u:.1e} km0={max_km0:.1e} | pi/2: P_swap/km^2={rs['P_swap']/km**2:.5f}, "
              f"P_refl/km^2={rs['P_refl']/km**2:.5f}, R_hole/km^2={rs['R_hole']/km**2:.6f}")

    # Cross-check hole R_SW vs (9/4) cos^2(k_h) (J/t)^4 across k_d at J=0.1, 0.2
    hole_cancel_scan = []
    for Jv in (0.1, 0.2):
        for kd in (0.5, 1.0, np.pi / 2, 2.0, 2.6):
            r_min = solve_doublon_finiteJ(kd, km, Jv, triplon=False, threesite=False)
            r_sw = solve_doublon_finiteJ(kd, km, Jv, triplon=True, threesite=True)
            hole_cancel_scan.append(dict(
                J_over_t=Jv, k_d=float(kd),
                min_tJ_R_hole_over_km2=r_min["R_hole"] / km**2,
                full_SW_R_hole_over_km2=r_sw["R_hole"] / km**2,
                asymptotic_9_4_cos2_J4=float(2.25 * (np.cos(kd)**2) * (Jv**4)),
                full_SW_P_swap_over_km2=r_sw["P_swap"] / km**2,
            ))
    return dict(fock_L8_checks=fock_chk, symbolic_proofs=sym_chk,
                models_table=models_table, hole_cancel_scan=hole_cancel_scan,
                elapsed_s=time.time() - t0)

# ======================================================================
# SECTION E2: EXACT MATRIX-FREE OPEN-CHAIN L=10 SU(3) CHEBYSHEV DYNAMICS
# ======================================================================
Q_SING = np.array([1.0, 0.0, -1.0])
Q_DOUB = np.array([-1.0, 0.0, 1.0])  # cyclic D_0=|12> (-1), D_1=|20> (0), D_2=|01> (+1)
DQ_SING = Q_SING[:, None] - Q_SING[None, :]

def apply_H_clean(psi, L, J):
    out = np.zeros_like(psi)
    if J == 0.0:
        return out
    pow3 = [3**k for k in range(L + 1)]
    for b in range(L - 1):
        pL, pR = pow3[b], pow3[L - 2 - b]
        v = psi.reshape(pL, 3, 3, pR)
        out.reshape(pL, 3, 3, pR)[:] += J * (v.swapaxes(1, 2) - v)
    return out

def apply_H_hole(psi, L, J, t=1.0):
    out = np.zeros_like(psi)
    out[:-1] -= t * psi[1:]
    out[1:] -= t * psi[:-1]
    if J != 0.0:
        pow3 = [3**k for k in range(L)]
        for k in range(L - 2):
            pL, pR = pow3[k], pow3[L - 3 - k]
            if k + 1 > 0:
                v = psi[:k+1].reshape((k+1)*pL, 3, 3, pR)
                out[:k+1].reshape((k+1)*pL, 3, 3, pR)[:] += J * (v.swapaxes(1, 2) - v)
            if k + 2 < L:
                v = psi[k+2:].reshape((L-k-2)*pL, 3, 3, pR)
                out[k+2:].reshape((L-k-2)*pL, 3, 3, pR)[:] += J * (v.swapaxes(1, 2) - v)
    return out

def apply_H_doublon(psi, L, J, t=1.0, lam3_coeff=0.0):
    out = np.zeros_like(psi)
    pow3 = [3**k for k in range(L)]
    for xd in range(L - 1):
        pL, pR = pow3[xd], pow3[L - 2 - xd]
        vl = psi[xd].reshape(3, pL, 3, pR)
        ol_r = out[xd + 1].reshape(3, pL, 3, pR)
        dl = vl[0, :, 0, :] + vl[1, :, 1, :] + vl[2, :, 2, :]
        ol_r += t * vl
        ol_r[0, :, 0, :] -= t * dl; ol_r[1, :, 1, :] -= t * dl; ol_r[2, :, 2, :] -= t * dl

        vr = psi[xd + 1].reshape(3, pL, 3, pR)
        or_l = out[xd].reshape(3, pL, 3, pR)
        dr = vr[0, :, 0, :] + vr[1, :, 1, :] + vr[2, :, 2, :]
        or_l += t * vr
        or_l[0, :, 0, :] -= t * dr; or_l[1, :, 1, :] -= t * dr; or_l[2, :, 2, :] -= t * dr

        if lam3_coeff != 0.0:
            c3 = lam3_coeff / 3.0
            ol = out[xd].reshape(3, pL, 3, pR)
            ol[0, :, 0, :] += c3 * dl; ol[1, :, 1, :] += c3 * dl; ol[2, :, 2, :] += c3 * dl
            orr = out[xd + 1].reshape(3, pL, 3, pR)
            orr[0, :, 0, :] += c3 * dr; orr[1, :, 1, :] += c3 * dr; orr[2, :, 2, :] += c3 * dr
    if J != 0.0:
        for k in range(L - 2):
            pL, pR = pow3[k], pow3[L - 3 - k]
            if k + 1 > 0:
                v = psi[:k+1].reshape((k+1)*3*pL, 3, 3, pR)
                out[:k+1].reshape((k+1)*3*pL, 3, 3, pR)[:] += J * (v.swapaxes(1, 2) - v)
            if k + 2 < L:
                v = psi[k+2:].reshape((L-k-2)*3*pL, 3, 3, pR)
                out[k+2:].reshape((L-k-2)*3*pL, 3, 3, pR)[:] += J * (v.swapaxes(1, 2) - v)
    return out

def apply_J_ex(psi, kind, L, J, bonds=None):
    out = np.zeros_like(psi)
    if J == 0.0:
        return out
    if bonds is None:
        bonds = range(L - 1)
    pow3 = [3**k for k in range(L + 1)]
    if kind == "clean":
        for b in bonds:
            pL, pR = pow3[b], pow3[L - 2 - b]
            v = psi.reshape(pL, 3, 3, pR)
            out.reshape(pL, 3, 3, pR)[:] += (1j * J) * DQ_SING[None, :, :, None] * v.swapaxes(1, 2)
    elif kind == "hole":
        for b in bonds:
            if b > 0:
                k = b - 1; pL, pR = pow3[k], pow3[L - 3 - k]
                v = psi[:b].reshape(b * pL, 3, 3, pR)
                out[:b].reshape(b * pL, 3, 3, pR)[:] += (1j * J) * DQ_SING[None, :, :, None] * v.swapaxes(1, 2)
            if b + 2 < L:
                k = b; pL, pR = pow3[k], pow3[L - 3 - k]
                v = psi[b+2:].reshape((L - b - 2) * pL, 3, 3, pR)
                out[b+2:].reshape((L - b - 2) * pL, 3, 3, pR)[:] += (1j * J) * DQ_SING[None, :, :, None] * v.swapaxes(1, 2)
    elif kind == "doublon":
        for b in bonds:
            if b > 0:
                k = b - 1; pL, pR = pow3[k], pow3[L - 3 - k]
                v = psi[:b].reshape(b * 3 * pL, 3, 3, pR)
                out[:b].reshape(b * 3 * pL, 3, 3, pR)[:] += (1j * J) * DQ_SING[None, :, :, None] * v.swapaxes(1, 2)
            if b + 2 < L:
                k = b; pL, pR = pow3[k], pow3[L - 3 - k]
                v = psi[b+2:].reshape((L - b - 2) * 3 * pL, 3, 3, pR)
                out[b+2:].reshape((L - b - 2) * 3 * pL, 3, 3, pR)[:] += (1j * J) * DQ_SING[None, :, :, None] * v.swapaxes(1, 2)
    return out

def apply_J_hop(psi, kind, L, t=1.0, lam3_coeff=0.0, bonds=None):
    out = np.zeros_like(psi)
    if kind == "clean":
        return out
    if bonds is None:
        bonds = range(L - 1)
    pow3 = [3**k for k in range(L + 1)]
    if kind == "hole":
        for b in bonds:
            pL, pR = pow3[b], pow3[L - 2 - b]
            vb = psi[b].reshape(pL, 3, pR)
            vbp = psi[b + 1].reshape(pL, 3, pR)
            out[b + 1].reshape(pL, 3, pR)[:] += (-1j * t) * Q_SING[None, :, None] * vb
            out[b].reshape(pL, 3, pR)[:] += (+1j * t) * Q_SING[None, :, None] * vbp
    elif kind == "doublon":
        for b in bonds:
            pL, pR = pow3[b], pow3[L - 2 - b]
            vl = psi[b].reshape(3, pL, 3, pR)
            vr = psi[b + 1].reshape(3, pL, 3, pR)
            q_vl = vl * Q_SING[None, None, :, None]
            q_vr = vr * Q_DOUB[:, None, None, None]

            def hop_block(a, coeff):
                d = a[0, :, 0, :] + a[1, :, 1, :] + a[2, :, 2, :]
                r = coeff * a.copy()
                r[0, :, 0, :] -= coeff * d; r[1, :, 1, :] -= coeff * d; r[2, :, 2, :] -= coeff * d
                return r

            out[b + 1].reshape(3, pL, 3, pR)[:] += 1j * (hop_block(q_vl, t) - hop_block(vl, t) * Q_DOUB[:, None, None, None])
            out[b].reshape(3, pL, 3, pR)[:] += 1j * (hop_block(q_vr, t) - hop_block(vr, t) * Q_SING[None, None, :, None])
            if lam3_coeff != 0.0:
                c3 = lam3_coeff / 3.0
                def p3_block(a):
                    d = a[0, :, 0, :] + a[1, :, 1, :] + a[2, :, 2, :]
                    r = np.zeros_like(a)
                    r[0, :, 0, :] = c3 * d; r[1, :, 1, :] = c3 * d; r[2, :, 2, :] = c3 * d
                    return r
                out[b].reshape(3, pL, 3, pR)[:] += 1j * (p3_block(q_vl) - p3_block(vl) * Q_SING[None, None, :, None])
                out[b + 1].reshape(3, pL, 3, pR)[:] += 1j * (p3_block(q_vr) - p3_block(vr) * Q_DOUB[:, None, None, None])
    return out

def apply_X_op(psi, kind, L):
    out = np.zeros_like(psi)
    pow3 = [3**k for k in range(L + 1)]
    if kind == "clean":
        for r in range(1, L):
            pL, pR = pow3[r], pow3[L - 1 - r]
            v = psi.reshape(pL, 3, pR); o = out.reshape(pL, 3, pR)
            o[:, 0, :] += r * v[:, 0, :]; o[:, 2, :] -= r * v[:, 2, :]
    elif kind == "hole":
        for r in range(1, L):
            if r > 0:
                pL, pR = pow3[r - 1], pow3[L - 1 - r]
                v = psi[:r].reshape(r * pL, 3, pR); o = out[:r].reshape(r * pL, 3, pR)
                o[:, 0, :] += r * v[:, 0, :]; o[:, 2, :] -= r * v[:, 2, :]
            if r < L - 1:
                pL, pR = pow3[r], pow3[L - 2 - r]
                v = psi[r+1:].reshape((L - 1 - r) * pL, 3, pR); o = out[r+1:].reshape((L - 1 - r) * pL, 3, pR)
                o[:, 0, :] += r * v[:, 0, :]; o[:, 2, :] -= r * v[:, 2, :]
    elif kind == "doublon":
        for r in range(1, L):
            out[r, 2, :] += r * psi[r, 2, :]; out[r, 0, :] -= r * psi[r, 0, :]
            if r > 0:
                pL, pR = pow3[r - 1], pow3[L - 1 - r]
                v = psi[:r].reshape(r * 3 * pL, 3, pR); o = out[:r].reshape(r * 3 * pL, 3, pR)
                o[:, 0, :] += r * v[:, 0, :]; o[:, 2, :] -= r * v[:, 2, :]
            if r < L - 1:
                pL, pR = pow3[r], pow3[L - 2 - r]
                v = psi[r+1:].reshape((L - 1 - r) * 3 * pL, 3, pR); o = out[r+1:].reshape((L - 1 - r) * 3 * pL, 3, pR)
                o[:, 0, :] += r * v[:, 0, :]; o[:, 2, :] -= r * v[:, 2, :]
    return out

def apply_DW_Q(psi, kind, L):
    out = np.zeros_like(psi)
    pow3 = [3**k for k in range(L + 1)]
    half = L // 2
    if kind == "clean":
        for r in range(L):
            s = 1.0 if r < half else -1.0
            pL, pR = pow3[r], pow3[L - 1 - r]
            v = psi.reshape(pL, 3, pR); o = out.reshape(pL, 3, pR)
            o[:, 0, :] += s * v[:, 0, :]; o[:, 2, :] -= s * v[:, 2, :]
    elif kind == "hole":
        for r in range(L):
            s = 1.0 if r < half else -1.0
            if r > 0:
                pL, pR = pow3[r - 1], pow3[L - 1 - r]
                v = psi[:r].reshape(r * pL, 3, pR); o = out[:r].reshape(r * pL, 3, pR)
                o[:, 0, :] += s * v[:, 0, :]; o[:, 2, :] -= s * v[:, 2, :]
            if r < L - 1:
                pL, pR = pow3[r], pow3[L - 2 - r]
                v = psi[r+1:].reshape((L - 1 - r) * pL, 3, pR); o = out[r+1:].reshape((L - 1 - r) * pL, 3, pR)
                o[:, 0, :] += s * v[:, 0, :]; o[:, 2, :] -= s * v[:, 2, :]
    elif kind == "doublon":
        for r in range(L):
            s = 1.0 if r < half else -1.0
            out[r, 2, :] += s * psi[r, 2, :]; out[r, 0, :] -= s * psi[r, 0, :]
            if r > 0:
                pL, pR = pow3[r - 1], pow3[L - 1 - r]
                v = psi[:r].reshape(r * 3 * pL, 3, pR); o = out[:r].reshape(r * 3 * pL, 3, pR)
                o[:, 0, :] += s * v[:, 0, :]; o[:, 2, :] -= s * v[:, 2, :]
            if r < L - 1:
                pL, pR = pow3[r], pow3[L - 2 - r]
                v = psi[r+1:].reshape((L - 1 - r) * 3 * pL, 3, pR); o = out[r+1:].reshape((L - 1 - r) * 3 * pL, 3, pR)
                o[:, 0, :] += s * v[:, 0, :]; o[:, 2, :] -= s * v[:, 2, :]
    return out

def measure_bilinear_charges(psi, phi, kind, L):
    prod = (psi.conj() * phi).real
    pow3 = [3**k for k in range(L + 1)]
    out = np.zeros(L)
    if kind == "clean":
        for r in range(L):
            pL, pR = pow3[r], pow3[L - 1 - r]
            v = prod.reshape(pL, 3, pR)
            out[r] = v[:, 0, :].sum() - v[:, 2, :].sum()
    elif kind == "hole":
        for r in range(L):
            val = 0.0
            if r > 0:
                pL, pR = pow3[r - 1], pow3[L - 1 - r]
                v = prod[:r].reshape(r * pL, 3, pR)
                val += v[:, 0, :].sum() - v[:, 2, :].sum()
            if r < L - 1:
                pL, pR = pow3[r], pow3[L - 2 - r]
                v = prod[r+1:].reshape((L - 1 - r) * pL, 3, pR)
                val += v[:, 0, :].sum() - v[:, 2, :].sum()
            out[r] = val
    elif kind == "doublon":
        for r in range(L):
            val = prod[r, 2, :].sum() - prod[r, 0, :].sum()
            if r > 0:
                pL, pR = pow3[r - 1], pow3[L - 1 - r]
                v = prod[:r].reshape(r * 3 * pL, 3, pR)
                val += v[:, 0, :].sum() - v[:, 2, :].sum()
            if r < L - 1:
                pL, pR = pow3[r], pow3[L - 2 - r]
                v = prod[r+1:].reshape((L - 1 - r) * 3 * pL, 3, pR)
                val += v[:, 0, :].sum() - v[:, 2, :].sum()
            out[r] = val
    return out

def cheb_evolve_grid(matvec, psi0, t_grid, Emin, Emax, eps=1e-11):
    a = 0.5 * (Emax - Emin) * 1.03
    b = 0.5 * (Emax + Emin)
    t_max = max(t_grid)
    M = int(np.ceil(a * t_max + 32 + 14 * np.cbrt(a * t_max)))
    n_arr = np.arange(M + 1)
    factors = (2.0 - (n_arr == 0)) * ((-1j) ** n_arr)
    coeffs = np.zeros((len(t_grid), M + 1), dtype=complex)
    for ti, t in enumerate(t_grid):
        coeffs[ti] = factors * jv(n_arr, a * t) * np.exp(-1j * b * t)
    active = np.where(np.max(np.abs(coeffs), axis=0) > eps)[0]
    M_eff = int(active[-1]) if len(active) > 0 else 0

    outs = [np.zeros_like(psi0) for _ in t_grid]
    T0 = psi0.copy()
    for ti in range(len(t_grid)):
        outs[ti] += coeffs[ti, 0] * T0
    if M_eff == 0:
        return outs
    T1 = (matvec(T0) - b * T0) / a
    for ti in range(len(t_grid)):
        outs[ti] += coeffs[ti, 1] * T1
    for n in range(2, M_eff + 1):
        T2 = 2.0 * (matvec(T1) - b * T1) / a - T0
        for ti in range(len(t_grid)):
            if abs(coeffs[ti, n]) > eps:
                outs[ti] += coeffs[ti, n] * T2
        T0, T1 = T1, T2
    return outs

def get_setup(kind, L, J, lam3_coeff=0.0):
    if kind == "clean":
        return (3**L,), 2.0 / 3.0, (lambda v: apply_H_clean(v, L, J)), -2.0 * J * (L - 1), 0.1
    elif kind == "hole":
        return (L, 3**(L - 1)), ((L - 1) / L) * (2.0 / 3.0), (lambda v: apply_H_hole(v, L, J)), -2.0 - 2.0 * J * (L - 2), 2.0 + 0.1
    else:
        return (L, 3, 3**(L - 1)), 2.0 / 3.0, (lambda v: apply_H_doublon(v, L, J, lam3_coeff=lam3_coeff)), -4.0 - 2.0 * J * (L - 2) - 2.0 * abs(lam3_coeff), 4.0 + 0.2

def run_dw_L10(kind, J, t_grid, n_samples, seed=2025, lam3_coeff=0.0):
    t0 = time.time()
    L = 10
    shape, chi_q, mv, Emin, Emax = get_setup(kind, L, J, lam3_coeff)
    rng = np.random.default_rng(seed)
    q_samps = np.zeros((n_samples, len(t_grid), L))
    for s in range(n_samples):
        psi = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
        psi /= np.linalg.norm(psi)
        phi = apply_DW_Q(psi, kind, L)
        psis = cheb_evolve_grid(mv, psi, t_grid, Emin, Emax)
        phis = cheb_evolve_grid(mv, phi, t_grid, Emin, Emax)
        for ti in range(len(t_grid)):
            q_samps[s, ti] = measure_bilinear_charges(psis[ti], phis[ti], kind, L) / chi_q
    P_samps = 0.5 * (L - q_samps[:, :, :L // 2].sum(axis=2) + q_samps[:, :, L // 2:].sum(axis=2))
    return dict(
        L=L, J=J, lam3_coeff=lam3_coeff, n_samples=n_samples, t_grid=list(t_grid),
        P_over_q0=P_samps.mean(axis=0).tolist(),
        P_over_q0_se=(P_samps.std(axis=0, ddof=1) / np.sqrt(n_samples)).tolist(),
        q_profile_t2=q_samps[:, 1, :].mean(axis=0).tolist(),
        q_profile_t4=q_samps[:, 3, :].mean(axis=0).tolist(),
        q_profile_t4_se=(q_samps[:, 3, :].std(axis=0, ddof=1) / np.sqrt(n_samples)).tolist(),
        elapsed_s=time.time() - t0,
    )

def run_open_gk_L10(kind, J, t_max=10.0, dt=0.25, n_samples=4, seed=3035, lam3_coeff=0.0):
    t0 = time.time()
    L = 10
    shape, chi_q, mv, Emin, Emax = get_setup(kind, L, J, lam3_coeff)
    rng = np.random.default_rng(seed)
    t_grid = np.arange(0.0, t_max + 1e-12, dt)
    nt = len(t_grid)
    B_mid = [3, 4, 5]
    C_ex_s = np.zeros((n_samples, nt))
    C_hp_s = np.zeros((n_samples, nt))
    C_tt_s = np.zeros((n_samples, nt))

    for s in range(n_samples):
        psi = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
        psi /= np.linalg.norm(psi)
        jex_all = apply_J_ex(psi, kind, L, J)
        jhp_all = apply_J_hop(psi, kind, L, 1.0, lam3_coeff)
        psis = cheb_evolve_grid(mv, psi, t_grid, Emin, Emax)
        pexs = cheb_evolve_grid(mv, jex_all, t_grid, Emin, Emax) if J != 0 else [np.zeros_like(psi)] * nt
        phps = cheb_evolve_grid(mv, jhp_all, t_grid, Emin, Emax) if kind != "clean" else [np.zeros_like(psi)] * nt
        for ti in range(nt):
            jm_ex = apply_J_ex(psis[ti], kind, L, J, B_mid) / len(B_mid)
            jm_hp = apply_J_hop(psis[ti], kind, L, 1.0, lam3_coeff, B_mid) / len(B_mid)
            ptot = pexs[ti] + phps[ti]
            C_ex_s[s, ti] = np.vdot(jm_ex, pexs[ti]).real
            C_hp_s[s, ti] = np.vdot(jm_hp, phps[ti]).real
            C_tt_s[s, ti] = np.vdot(jm_ex + jm_hp, ptot).real

    def trapz_cum(arr):
        out = np.zeros_like(arr)
        out[:, 1:] = np.cumsum(0.5 * (arr[:, :-1] + arr[:, 1:]) * dt, axis=1)
        return out

    sig_ex, sig_hp, sig_tt = trapz_cum(C_ex_s), trapz_cum(C_hp_s), trapz_cum(C_tt_s)
    report_t = [2.0, 4.0, 6.0, 8.0, 10.0]
    idxs = [int(round(t / dt)) for t in report_t]
    def stats(A):
        return (A[:, idxs].mean(axis=0).tolist(),
                (A[:, idxs].std(axis=0, ddof=1) / np.sqrt(n_samples)).tolist())
    se_m, se_e = stats(sig_ex); sh_m, sh_e = stats(sig_hp); st_m, st_e = stats(sig_tt)
    return dict(
        L=L, J=J, lam3_coeff=lam3_coeff, n_samples=n_samples, chi_q=chi_q,
        bonds_mid=B_mid, t_report=report_t,
        sigma_ex_mid=se_m, sigma_ex_mid_se=se_e,
        sigma_hop_mid=sh_m, sigma_hop_mid_se=sh_e,
        sigma_tot_mid=st_m, sigma_tot_mid_se=st_e,
        D_tot_mid=[x / chi_q for x in st_m], D_tot_mid_se=[x / chi_q for x in st_e],
        elapsed_s=time.time() - t0,
    )

def run_section_E2():
    print("\n" + "=" * 82)
    print("SECTION E2: EXACT MATRIX-FREE OPEN-CHAIN L=10 SU(3) DYNAMICS (ZERO WRAP-AROUND)")
    print("=" * 82)
    t0 = time.time()
    # 1. Exact L=5 continuity & Hermiticity checks
    rng_t = np.random.default_rng(1)
    cont_checks = {}
    for kind, shape, lam3 in [
        ("clean", (3**5,), 0.0),
        ("hole", (5, 3**4), 0.0),
        ("doublon_min", (5, 3, 3**4), 0.0),
        ("doublon_lam3", (5, 3, 3**4), -0.15),
    ]:
        k0 = "doublon" if kind.startswith("doublon") else kind
        psi = rng_t.standard_normal(shape) + 1j * rng_t.standard_normal(shape)
        psi /= np.linalg.norm(psi)
        mv = (lambda v: apply_H_clean(v, 5, 0.2)) if k0 == "clean" else (
             (lambda v: apply_H_hole(v, 5, 0.2)) if k0 == "hole" else (
             (lambda v: apply_H_doublon(v, 5, 0.2, lam3_coeff=lam3))))
        comm = 1j * (mv(apply_X_op(psi, k0, 5)) - apply_X_op(mv(psi), k0, 5))
        jtot = apply_J_ex(psi, k0, 5, 0.2) + apply_J_hop(psi, k0, 5, 1.0, lam3_coeff=lam3)
        err = float(np.linalg.norm(comm - jtot))
        assert err < 1e-13
        cont_checks[kind] = err
    print("  L=5 continuity checks ||i[H,X] - J_tot||:", {k: f"{v:.2e}" for k, v in cont_checks.items()})

    # 2. Suite A: Open-chain L=10 Domain-Wall Quench
    print("  E2A. Open-chain L=10 Domain-Wall Quench (t = 1, 2, 3, 4, 6):")
    t_dw = [1.0, 2.0, 3.0, 4.0, 6.0]
    dw_res = {}
    for label, kind, Jv, ns, lam3 in [
        ("L10_clean_J=0.2",        "clean",   0.2, 16,  0.0),
        ("L10_hole_J=0.0",         "hole",    0.0, 16,  0.0),
        ("L10_hole_J=0.2",         "hole",    0.2, 16,  0.0),
        ("L10_doublon_J=0.0",      "doublon", 0.0,  6,  0.0),
        ("L10_doublon_J=0.2",      "doublon", 0.2,  6,  0.0),
        ("L10_doublon_J=0.2_lam3", "doublon", 0.2,  6, -0.75 * 0.2),
    ]:
        r = run_dw_L10(kind, Jv, t_dw, n_samples=ns, seed=2025, lam3_coeff=lam3)
        dw_res[label] = r
        print(f"    {label:24s} ({r['elapsed_s']:4.1f}s) | P/q0(1,2,4,6)=({r['P_over_q0'][0]:.4f}, "
              f"{r['P_over_q0'][1]:.4f}±{r['P_over_q0_se'][1]:.4f}, "
              f"{r['P_over_q0'][3]:.4f}±{r['P_over_q0_se'][3]:.4f}, "
              f"{r['P_over_q0'][4]:.4f}±{r['P_over_q0_se'][4]:.4f})")
        print(f"       q(t=4) = {np.round(r['q_profile_t4'], 3)}")

    # 3. Suite B: Open-chain L=10 Central-Bond Bulk Conductivity (ZERO wrap-around)
    print("  E2B. Open-chain L=10 Central-Bond Bulk Conductivity (J/t=0.2, B={3,4,5}, ZERO wrap-around):")
    gk_res = {}
    for label, kind, Jv, ns, lam3 in [
        ("L10_clean_J=0.2",        "clean",   0.2, 16,  0.0),
        ("L10_hole_J=0.2",         "hole",    0.2, 12,  0.0),
        ("L10_doublon_J=0.2",      "doublon", 0.2,  4,  0.0),
        ("L10_doublon_J=0.2_lam3", "doublon", 0.2,  4, -0.75 * 0.2),
    ]:
        r = run_open_gk_L10(kind, Jv, t_max=10.0, dt=0.25, n_samples=ns, seed=3035, lam3_coeff=lam3)
        gk_res[label] = r
        print(f"    {label:24s} ({r['elapsed_s']:4.1f}s) | D_tot_mid(2,4,6,10)=({r['D_tot_mid'][0]:.4f}, "
              f"{r['D_tot_mid'][1]:.4f}, {r['D_tot_mid'][2]:.4f}, {r['D_tot_mid'][4]:.4f}) | "
              f"sig_ex_mid(4,10)=({r['sigma_ex_mid'][1]:.4f}±{r['sigma_ex_mid_se'][1]:.4f}, "
              f"{r['sigma_ex_mid'][4]:.4f}±{r['sigma_ex_mid_se'][4]:.4f}) | "
              f"sig_hop_mid(4,10)=({r['sigma_hop_mid'][1]:.4f}, {r['sigma_hop_mid'][4]:.4f})")

    cl = gk_res["L10_clean_J=0.2"]["sigma_ex_mid"]
    hl = gk_res["L10_hole_J=0.2"]["sigma_ex_mid"]
    db = gk_res["L10_doublon_J=0.2"]["sigma_ex_mid"]
    dl = gk_res["L10_doublon_J=0.2_lam3"]["sigma_ex_mid"]
    damping_summary = []
    for i, tv in enumerate([2.0, 4.0, 6.0, 8.0, 10.0]):
        b80 = 0.8 * cl[i]
        damping_summary.append(dict(
            t=tv, bench_08_clean=b80, hole=hl[i], doublon=db[i], doublon_lam3=dl[i],
            hole_vs_bench_pct=(hl[i] / b80 - 1.0) * 100.0,
            doublon_vs_bench_pct=(db[i] / b80 - 1.0) * 100.0,
            doublon_vs_hole_pct=(db[i] / hl[i] - 1.0) * 100.0,
            doublon_lam3_vs_hole_pct=(dl[i] / hl[i] - 1.0) * 100.0,
        ))
        print(f"    t={tv:4.1f}: 0.8*clean={b80:.4f} | hole={hl[i]:.4f} ({(hl[i]/b80-1)*100:+.1f}%) | "
              f"doub={db[i]:.4f} ({(db[i]/b80-1)*100:+.1f}%, vs hole {(db[i]/hl[i]-1)*100:+.1f}%) | "
              f"doub+lam3={dl[i]:.4f} (vs hole {(dl[i]/hl[i]-1)*100:+.1f}%)")

    return dict(L5_continuity_checks=cont_checks, open_L10_dw=dw_res,
                open_L10_central_gk=gk_res, damping_summary=damping_summary,
                elapsed_s=time.time() - t0)

def main():
    t_start = time.time()
    e1 = run_section_E1()
    e2 = run_section_E2()
    total = time.time() - t_start
    payload = dict(sectionE1_finiteJ_fullSW_smatrix=e1,
                   sectionE2_open_chain_L10_dynamics=e2,
                   total_runtime_s=total)
    with open(OUT_JSON, "w") as f:
        json.dump(payload, f, indent=2)
    print(f"\nALL EXTENSION SECTIONS COMPLETE in {total:.1f}s. Saved {OUT_JSON} ({os.path.getsize(OUT_JSON)/1024:.1f} KB).")

if __name__ == "__main__":
    main()
