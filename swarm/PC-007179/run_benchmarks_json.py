"""Run unit checks, exact limiting-case tests, 6D quadrature checks, and literature benchmarks.

Saves structured JSON to submission/PC-007179/data/benchmarks.json.
Note: 199Hg control (Benchmark 3) is run inside xe129_analysis.py to avoid duplicating W_ex.
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import sph_harm_y
from sympy import Rational
from sympy.physics.wigner import clebsch_gordan

from skyrme_hf import HBARC_MEV_FM, SKYRME_FORCES, SPState, solve_spherical_hf
from skyrme_rpa import (
    M_N_MEV,
    MU_PI_FM,
    build_1m_pairs,
    build_rpa_matrices,
    compute_isgdr_ivgdr,
    solve_rpa_full,
)
from vpt_operator import (
    VPT_PREF_MEV_FM2,
    _sigma_grad_state,
    _yukawa_apply,
    compute_core_weak_potential_me,
    compute_diagram_B_vectors,
    compute_vpt_pair_vectors,
    red_sigma_dot_rhat,
)


def _Y_ljm(l: int, j2: int, m2: int, th: np.ndarray, ph: np.ndarray) -> np.ndarray:
    out = np.zeros((2,) + np.shape(th), dtype=complex)
    for ms2, si in ((1, 0), (-1, 1)):
        ml2 = m2 - ms2
        if abs(ml2) > 2 * l:
            continue
        cg = float(clebsch_gordan(l, Rational(1, 2), Rational(j2, 2), ml2 // 2, Rational(ms2, 2), Rational(m2, 2)))
        out[si] += cg * sph_harm_y(l, ml2 // 2, th, ph)
    return out


def _spinor_dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.conj(a[0]) * b[0] + np.conj(a[1]) * b[1]


def _make_ho_state(q: int, n: int, l: int, j2: int, r: np.ndarray, h: float, b: float = 2.0, eps: float = 0.0, occ: float = 0.0) -> SPState:
    if n == 0:
        u = (r ** (l + 1)) * np.exp(-0.5 * (r / b) ** 2)
    else:
        x2 = (r / b) ** 2
        u = (r ** (l + 1)) * (1.0 - x2 / (l + 1.5)) * np.exp(-0.5 * x2)
    u /= math.sqrt(float(np.sum(u * u * h)))
    return SPState(q=q, n=n, l=l, j2=j2, eps=eps, u=u, occ=occ, u_bcs=1.0 if occ < 0.5 else 0.0, v_bcs=1.0 if occ > 0.5 else 0.0)


def _quad_6d_vpt(
    sa: SPState, sk: SPState, sl: SPState, r: np.ndarray, h: float, mu: float = MU_PI_FM,
    n_r: int = 12, r_max: float = 6.0, n_th: int = 10, n_ph: int = 10,
    mode: str = "ex",
) -> float:
    """Direct 6D Gauss-Legendre quadrature of <(a k) | V_PT_base | (l a)> (or Fock) in (r1,th1,ph1,r2,th2,ph2).

    Uses V_PT_base = VPT_PREF * (sigma_1 - sigma_2) . grad_1 (e^{-mu r_12} / r_12)
    with soft regularization? Here uses exact analytical gradient with tiny eps = 1e-4 fm.
    For mode="ex": computes -sum_m (-1)^{j_l-m} <j_k m j_l -m | 1 0> <a k | V_PT_base | l a>
    (times ph_kl = (-1)^{j_k-j_l} to match our pair-basis convention).
    Wait: since we compare directly against our vpt_operator.py ex_base (which already multiplies by ph_kl),
    we include ph_kl here directly!
    """
    xg, wg = leggauss(n_r)
    rg = 0.5 * r_max * (xg + 1.0)
    wrg = 0.5 * r_max * wg
    xt, wt = leggauss(n_th)
    thg = np.arccos(xt)
    wtg = wt
    phg = np.linspace(0.0, 2.0 * math.pi, n_ph, endpoint=False)
    wpg = np.full(n_ph, 2.0 * math.pi / n_ph)

    # Interpolate radial functions R(r) = u(r)/r
    def interp_R(st: SPState) -> np.ndarray:
        return np.interp(rg, r, st.u / r)

    Ra, Rk, Rl = interp_R(sa), interp_R(sk), interp_R(sl)

    # Build flat 3D grid (M = n_r * n_th * n_ph)
    RR, TT, PP = np.meshgrid(rg, thg, phg, indexing="ij")
    WR, WT, WP = np.meshgrid(wrg, wtg, wpg, indexing="ij")
    W3 = (WR * WT * WP * RR * RR).ravel()
    X = (RR * np.sin(TT) * np.cos(PP)).ravel()
    Y = (RR * np.sin(TT) * np.sin(PP)).ravel()
    Z = (RR * np.cos(TT)).ravel()
    TH = TT.ravel()
    PH = PP.ravel()
    idx_r = np.broadcast_to(np.arange(n_r)[:, None, None], RR.shape).ravel()

    # Exact (sigma_1 - sigma_2) . grad_1 Y_mu(r12) = - (mu + 1/r12) e^{-mu r12}/r12 * (sigma_1 - sigma_2) . (r1-r2)/r12
    # Wait: use exact radial kernel K(d) = -VPT_PREF * (mu * d + 1) * exp(-mu * d) / d^3 (acts on vector d = r1 - r2)!
    # Check: d/dx (e^{-mu d}/d) = -(mu d + 1) e^{-mu d} / d^3 * (x1 - x2)!
    # Avoid d=0 diagonal with smooth midpoint offset (exact on non-coincident grid points + exclude d < 1e-6).
    sig = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)

    def build_pair_density_and_spin(s_bra, mb2, s_ket, mk2, R_bra, R_ket):
        yb = _Y_ljm(s_bra.l, s_bra.j2, mb2, TH, PH)
        yk = _Y_ljm(s_ket.l, s_ket.j2, mk2, TH, PH)
        rr = R_bra[idx_r] * R_ket[idx_r] * W3
        rho = rr * _spinor_dot(yb, yk)
        svec = np.array([rr * _spinor_dot(yb, sig[c] @ yk) for c in range(3)])
        return rho, svec

    # Compute kernel contraction sum_{1,2} K(r1-r2) (r1-r2)_c [ s1_c(1) rho2(2) - rho1(1) s2_c(2) ]
    # Build K_{c}(i, j) for M x M grid (M = 1200 -> 1.44M floats = 11 MB, very fast!)
    dx = X[:, None] - X[None, :]
    dy = Y[:, None] - Y[None, :]
    dz = Z[:, None] - Z[None, :]
    d2 = dx * dx + dy * dy + dz * dz
    d = np.sqrt(np.maximum(d2, 1e-12))
    d_safe = np.where(d > 1e-4, d, 1.0)
    ker = np.where(d > 1e-4, -VPT_PREF_MEV_FM2 * (mu * d_safe + 1.0) * np.exp(-mu * d_safe) / (d_safe ** 3), 0.0)
    Kx, Ky, Kz = ker * dx, ker * dy, ker * dz

    def eval_me(s1, m1, s2, m2, s3, m3, s4, m4, R1, R2, R3, R4, which: str = "both"):
        rho1, s1v = build_pair_density_and_spin(s1, m1, s3, m3, R1, R3)
        rho2, s2v = build_pair_density_and_spin(s2, m2, s4, m4, R2, R4)
        t1 = (s1v[0] @ (Kx @ rho2)) + (s1v[1] @ (Ky @ rho2)) + (s1v[2] @ (Kz @ rho2)) if which in ("both", "s1") else 0.0
        t2 = (rho1 @ (Kx @ s2v[0])) + (rho1 @ (Ky @ s2v[1])) + (rho1 @ (Kz @ s2v[2])) if which in ("both", "s2") else 0.0
        return complex(t1 - t2)

    ma_2 = sa.j2
    if mode in ("ex", "ex_s1", "ex_s2"):
        # Exact pair convention in skyrme_rpa._ph_y1_coeff:
        #   <(k l) 1 0 | O | 0> = sum_m (-1)^{j_l - m} <j_k m j_l -m | 1 0> <k m | O | l m>
        # So the exchange term is simply -sum_m (-1)^{j_l - m} <j_k m j_l -m | 1 0> <a k | V | l a>
        # (NO extra ph_kl factor — vpt_operator.py multiplies by ph_kl because its angular sum omits it!)
        wh = "both" if mode == "ex" else ("s1" if mode == "ex_s1" else "s2")
        total = 0.0j
        for m2 in range(-min(sk.j2, sl.j2), min(sk.j2, sl.j2) + 1, 2):
            cg = float(clebsch_gordan(Rational(sk.j2, 2), Rational(sl.j2, 2), 1, Rational(m2, 2), Rational(-m2, 2), 0))
            if abs(cg) < 1e-12:
                continue
            ph_m = (-1.0) ** ((sl.j2 - m2) // 2)
            me = eval_me(sa, ma_2, sk, m2, sl, m2, sa, ma_2, Ra, Rk, Rl, Ra, which=wh)
            total += ph_m * cg * (-me)
        return float(total.real)
    elif mode == "dir":
        total = 0.0j
        for m2 in range(-min(sk.j2, sl.j2), min(sk.j2, sl.j2) + 1, 2):
            cg = float(clebsch_gordan(Rational(sk.j2, 2), Rational(sl.j2, 2), 1, Rational(m2, 2), Rational(-m2, 2), 0))
            if abs(cg) < 1e-12:
                continue
            ph_m = (-1.0) ** ((sl.j2 - m2) // 2)
            me = eval_me(sk, m2, sa, ma_2, sl, m2, sa, ma_2, Rk, Ra, Rl, Ra)
            total += ph_m * cg * me
        return float(total.real)
    else:
        # Fock exchange: -sum_{m_h} <i m_a, h m_h | V | h m_h, a m_a> (here sk=i, sl=h)
        total = 0.0j
        for mh2 in range(-sl.j2, sl.j2 + 1, 2):
            me = eval_me(sk, ma_2, sl, mh2, sl, mh2, sa, ma_2, Rk, Rl, Rl, Ra)
            total += -me
        return float(total.real)


def run_unit_tests() -> Dict[str, object]:
    print("=== UNIT & LIMITING-CASE TESTS ===")
    res: Dict[str, object] = {}
    h = 0.2
    r = (np.arange(120) + 0.5) * h
    mu = MU_PI_FM

    # 1. Yukawa ell=0
    src = np.exp(-0.3 * r * r)
    y0 = _yukawa_apply(src, r, h, ell=0, mu=mu)
    r0 = r[10]
    exact = float(np.sum(r * r * h * src * (np.exp(-mu * np.abs(r0 - r)) - np.exp(-mu * (r0 + r))) / (2.0 * mu * r0 * r)))
    yuk_err = abs(y0[10] - exact) / abs(exact)
    res["yukawa_ell0"] = {"r_fm": float(r0), "approx": float(y0[10]), "exact": exact, "rel_err": yuk_err}
    print(f"  Yukawa ell=0: rel_err = {yuk_err:.2e}")

    # 2. sigma.grad vs 3D Cartesian finite diff & sigma.rhat
    sig = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)
    th0, ph0, rr0 = 0.7, 1.1, 1.9
    x0 = rr0 * math.sin(th0) * math.cos(ph0)
    y0c = rr0 * math.sin(th0) * math.sin(ph0)
    z0 = rr0 * math.cos(th0)
    eps = 1e-6
    sg_tests = []
    sr_tests = []
    for l, j2 in ((0, 1), (1, 1), (1, 3), (2, 3), (2, 5)):
        u = (r ** (l + 1)) * np.exp(-0.2 * r * r)
        norm = math.sqrt(float(np.sum(u * u * h)))
        u /= norm
        st = SPState(q=1, n=0, l=l, j2=j2, eps=0.0, u=u)
        lt, _, v = _sigma_grad_state(st, r, h)

        def psi(xx, yy, zz):
            rr = math.sqrt(xx * xx + yy * yy + zz * zz)
            tt = math.acos(zz / rr)
            pp = math.atan2(yy, xx)
            return ((rr ** l) * math.exp(-0.2 * rr * rr) / norm) * _Y_ljm(l, j2, 1, tt, pp)

        gx = (psi(x0 + eps, y0c, z0) - psi(x0 - eps, y0c, z0)) / (2 * eps)
        gy = (psi(x0, y0c + eps, z0) - psi(x0, y0c - eps, z0)) / (2 * eps)
        gz = (psi(x0, y0c, z0 + eps) - psi(x0, y0c, z0 - eps)) / (2 * eps)
        num = sig[0] @ gx + sig[1] @ gy + sig[2] @ gz
        v0 = float(np.interp(rr0, r, v))
        an = (v0 / rr0) * _Y_ljm(lt, j2, 1, th0, ph0)
        rat = complex(np.vdot(an, num) / np.vdot(an, an))
        sg_tests.append({"orb": f"({l},{j2}/2)->({lt},{j2}/2)", "num_over_an_real": rat.real, "num_over_an_imag": rat.imag})

        sr_f = red_sigma_dot_rhat(lt, j2, l, j2) / math.sqrt(j2 + 1)
        rhat = np.array([math.sin(th0) * math.cos(ph0), math.sin(th0) * math.sin(ph0), math.cos(th0)])
        y1 = _Y_ljm(l, j2, 1, th0, ph0)
        y2 = _Y_ljm(lt, j2, 1, th0, ph0)
        sry1 = (rhat[0] * sig[0] + rhat[1] * sig[1] + rhat[2] * sig[2]) @ y1
        sr_d = float((np.vdot(y2, sry1) / np.vdot(y2, y2)).real)
        sr_tests.append({"orb": f"({l},{j2}/2)", "direct": sr_d, "formula": sr_f})
    res["sigma_grad_3d"] = sg_tests
    res["sigma_rhat"] = sr_tests
    print(f"  sigma.grad max |ratio-1| = {max(abs(x['num_over_an_real']-1) for x in sg_tests):.2e}")

    # 3. 4-state exact diagonalization check of Diagrams B1 + B2 + B3 = 4 / (E d)
    # Hamiltonian: H0 = diag(0, d, E, E+d) on {|0>, |i>, |lam>, |i,lam>}; perturbation lam_S * S (|0><lam| + h.c.)
    # and V (|i><lam| + |0><i,lam| + h.c.), observable W (|0><i| + |lam><i,lam| + h.c.)
    d_e, E_l, V_c, W_c, S_c = 12.0, 15.0, 0.3, 0.2, 0.5
    H0 = np.diag([0.0, d_e, E_l, E_l + d_e])
    HS = np.zeros((4, 4))
    HS[0, 2] = HS[2, 0] = S_c
    HS[1, 3] = HS[3, 1] = S_c
    HV = np.zeros((4, 4))
    HV[1, 2] = HV[2, 1] = V_c
    HV[0, 3] = HV[3, 0] = V_c
    HW = np.zeros((4, 4))
    HW[0, 1] = HW[1, 0] = W_c
    HW[2, 3] = HW[3, 2] = W_c
    eps_w = 1e-4
    # Exact coefficient of W*S*V in d^2 E_0 / (d lam_S d lam_W) -> <HW> / lam_S
    def gs_W(lam_s):
        _, ev = np.linalg.eigh(H0 + lam_s * HS + HV)
        psi = ev[:, 0]
        return float(psi @ HW @ psi)
    # Subtract pure HV=0 part and divide by V_c * S_c * 2*eps_w
    def gs_W_linV(lam_s, lam_v):
        _, ev = np.linalg.eigh(H0 + lam_s * HS + lam_v * HV)
        psi = ev[:, 0]
        return float(psi @ HW @ psi)
    dv = 1e-3
    num_d = (gs_W_linV(eps_w, dv) - gs_W_linV(-eps_w, dv) - gs_W_linV(eps_w, -dv) + gs_W_linV(-eps_w, -dv)) / (4.0 * eps_w * dv)
    b123_exact = 2.0 / (E_l * d_e) + 2.0 / (d_e * (E_l + d_e)) + 2.0 / (E_l * (E_l + d_e))
    res["diagram_B_4state_check"] = {
        "exact_diag_d2W": num_d / (W_c * V_c * S_c),
        "B1_plus_B2_plus_B3_over_WVS": b123_exact,
        "rel_err": abs(num_d / (W_c * V_c * S_c) - b123_exact) / b123_exact,
    }
    print(f"  4-state B1+B2+B3: num={num_d/(W_c*V_c*S_c):.8f} analytic={b123_exact:.8f} rel_err={res['diagram_B_4state_check']['rel_err']:.2e}")

    # 4. 6D direct numerical quadrature of V_PT (ex & dir) and Fock W_ex on toy HO orbitals!
    from skyrme_rpa import TwoQPPair, _ph_y1_coeff
    r_q = (np.arange(80) + 0.5) * 0.1
    h_q = 0.1
    sa0 = _make_ho_state(1, 0, 0, 1, r_q, h_q, b=1.8, eps=-5.0, occ=0.0)   # 0s1/2 (l_a=0)
    sa1 = _make_ho_state(1, 0, 1, 1, r_q, h_q, b=1.8, eps=-5.0, occ=0.0)   # 0p1/2 (l_a=1)
    sk_p1 = _make_ho_state(0, 0, 1, 1, r_q, h_q, b=1.8, eps=5.0, occ=0.0)  # p 0p1/2
    sk_p3 = _make_ho_state(0, 0, 1, 3, r_q, h_q, b=1.8, eps=5.0, occ=0.0)  # p 0p3/2
    sl_s1 = _make_ho_state(0, 0, 0, 1, r_q, h_q, b=1.8, eps=-15.0, occ=1.0) # p 0s1/2
    sh_p3 = _make_ho_state(0, 0, 1, 3, r_q, h_q, b=1.8, eps=-15.0, occ=1.0) # p 0p3/2 (for Fock)

    class _FakeHF:
        pass
    fhf = _FakeHF()
    fhf.r = r_q
    fhf.h = h_q
    fhf.rho = np.zeros((2, len(r_q)))
    fhf.states = [sa0, sa1, sk_p1, sk_p3, sl_s1]
    fhf.params = SKYRME_FORCES["SkM*"]

    # Build 2 toy pairs: (p1/2)-(s1/2) [j_k=j_l] and (p3/2)-(s1/2) [j_k!=j_l]
    def mk_pair(i1, i2):
        s1, s2 = fhf.states[i1], fhf.states[i2]
        yr = _ph_y1_coeff(s1, s2)
        rho_tr = yr * (s1.u * s2.u) / (r_q * r_q)
        z0 = np.zeros_like(r_q)
        return TwoQPPair(
            q=0, i1=i1, i2=i2, e2qp=20.0, fac=1.0, y1_red=yr,
            rho_tr=rho_tr, tau_tr=z0, divJ_tr=z0, Jr_tr=z0,
            S_me=0.0, S1_me=0.0, S2_me=0.0, D_is_me=0.0, D_iv_me=0.0, P_me=0.0,
        )

    q6d_checks = []
    pairs_toy = [mk_pair(2, 4), mk_pair(3, 4)]  # (p1/2,s1/2), (p3/2,s1/2)
    for tag, sa_t in (("la=0(0s1/2)", sa0), ("la=1(0p1/2)", sa1)):
        vpt_t = compute_vpt_pair_vectors(fhf, pairs_toy, sa_t, zero_range=False, include_exchange=True)
        for idx_p, (ptag, sk_t) in enumerate((("p1/2-s1/2", sk_p1), ("p3/2-s1/2", sk_p3))):
            # q=0: ex_0 = 2 * ex_base, dir_0 = -dir_base
            an_ex = float(vpt_t["ex_0"][idx_p] / 2.0)
            q_ex = _quad_6d_vpt(sa_t, sk_t, sl_s1, r_q, h_q, mode="ex", n_r=10, r_max=6.5, n_th=10, n_ph=10)
            ratio = q_ex / an_ex if abs(an_ex) > 1e-10 else float("nan")
            q6d_checks.append({"case": f"{tag} {ptag} ex_base", "code": an_ex, "quad6d": q_ex, "ratio": ratio})
            print(f"  6D V_PT ex {tag} {ptag}: code={an_ex:+.4e} 6D={q_ex:+.4e} ratio={ratio:+.4f}")

        # Compare la=1 (p1/2) p1/2-s1/2 separately for s1 and s2 to avoid masking ~95% cancellation
        if tag == "la=1(0p1/2)":
            q_s1 = _quad_6d_vpt(sa_t, sk_p1, sl_s1, r_q, h_q, mode="ex_s1", n_r=10, r_max=6.5, n_th=10, n_ph=10)
            q_s2 = _quad_6d_vpt(sa_t, sk_p1, sl_s1, r_q, h_q, mode="ex_s2", n_r=10, r_max=6.5, n_th=10, n_ph=10)
            q6d_checks.append({"case": f"{tag} p1/2-s1/2 ex_s1_only", "quad6d": q_s1})
            q6d_checks.append({"case": f"{tag} p1/2-s1/2 ex_s2_only", "quad6d": q_s2})
            print(f"    (split cancellation check: s1={q_s1:+.4e}, s2={q_s2:+.4e}, sum={q_s1+q_s2:+.4e})")
    # 6D check of Fock W_ex for h=0s1/2 (must be ~0) and h=0p3/2 (nonzero)
    fhf_f = _FakeHF()
    fhf_f.r = r_q
    fhf_f.h = h_q
    fhf_f.rho = np.zeros((2, len(r_q)))
    fhf_f.params = SKYRME_FORCES["SkM*"]
    fock_checks = []
    for htag, sh_t in (("h=0s1/2", sl_s1), ("h=0p3/2", sh_p3)):
        # i = p:0p1/2? No, valence neutron a = 0s1/2 (q=1), intermediate i = 0p1/2 (q=1), core h (q=0, occ=1)
        si_n = _make_ho_state(1, 0, 1, 1, r_q, h_q, b=1.8, eps=5.0, occ=0.0)
        sa_n = _make_ho_state(1, 0, 0, 1, r_q, h_q, b=1.8, eps=-5.0, occ=0.0)
        fhf_f.states = [sa_n, si_n, sh_t]
        _, W_tot = compute_core_weak_potential_me(fhf_f, sa_n, zero_range=False, include_exchange=True)
        # Since rho=0, W_dir=0 and W_tot[0] = 2 * ex_p!
        an_f = float(W_tot[0][0] / 2.0)
        q_f = _quad_6d_vpt(sa_n, si_n, sh_t, r_q, h_q, mode="fock", n_r=10, r_max=6.5, n_th=10, n_ph=10)
        rat = q_f / an_f if abs(an_f) > 1e-6 else None
        fock_checks.append({"case": f"Fock W_ex {htag}", "code": an_f, "quad6d": q_f, "ratio": rat})
        print(f"  6D Fock {htag}: code={an_f:+.4e} 6D={q_f:+.4e} ratio={rat}")
    res["quad_6d_vpt_ex"] = q6d_checks
    res["quad_6d_fock"] = fock_checks

    # 5. Galilean invariance (m1_is) & exact TRK kappa & translational Ward identity (A+B=0) on 208Pb SkM*
    hf208 = solve_spherical_hf(82, 126, SKYRME_FORCES["SkM*"], R_box=20.0, h=0.2, l_max=8, max_iter=400, mix=0.22)
    pairs = build_1m_pairs(hf208, e2qp_cut=100.0, use_bcs=False)
    ApB, AmB = build_rpa_matrices(hf208, pairs, include_coulomb=True, include_J2=True, include_current=True)
    en, Zp, _ = solve_rpa_full(ApB, AmB)
    rpa208 = compute_isgdr_ivgdr(hf208, pairs, en, Zp)
    # Isoscalar m1(sum z_i) check: P_me is r Y_10 = sqrt(3/(4pi)) z!
    f_P = np.array([math.sqrt(4.0 * math.pi / 3.0) * p.P_me for p in pairs])
    B_P = (f_P @ Zp) ** 2
    m1_is = float(np.sum(en * B_P))
    A = 208
    m1_0 = hf208.params.hbar2_2m * A
    # Analytical Skyrme TRK enhancement kappa = (2m/hbar^2) (C0_tau - C1_tau) int(rho_n rho_p) / (NZ/A)
    c = hf208.params.couplings()
    vol = 4.0 * math.pi * hf208.r * hf208.r * hf208.h
    int_np = float(np.sum(vol * hf208.rho[0] * hf208.rho[1]))
    # Note: m1_trk_0 in skyrme_rpa.py uses bare hbar2_2m while HF has (1-1/A) recoil factor for theta_cm == 0
    kappa_an_bare = (c["C0_tau"] - c["C1_tau"]) * int_np / (hf208.params.hbar2_2m * hf208.Z * hf208.N / A)
    kappa_an_eff = kappa_an_bare - 1.0 / A
    res["galilean_and_trk_208pb_SkM*"] = {
        "m1_is_over_m1_0": m1_is / m1_0,
        "exact_1_minus_1_over_A": 1.0 - 1.0 / A,
        "trk_kappa_rpa": float(rpa208["trk_kappa"]),
        "trk_kappa_analytic_bare_minus_1_over_A": kappa_an_eff,
        "trk_kappa_analytic_bare": kappa_an_bare,
        "E_spur": float(rpa208["E_spur"]),
        "B_P_spur_frac": float(rpa208["B_P_spur_frac"]),
    }
    print(f"  208Pb SkM* Galilean: m1_is/m1_0 = {m1_is/m1_0:.5f} (exact {1-1/A:.5f})")
    print(f"  208Pb SkM* TRK kappa: RPA={rpa208['trk_kappa']:+.4f} vs analytic={kappa_an_eff:+.4f} (bare {kappa_an_bare:+.4f})")

    # Translational Ward identity & Diagram-B V_mat verification:
    # Under rigid core shift dz_core induced by Z_core = sum z_i, <i|V_mat @ (2 x_core)|a> must equal -dz_core*(eps_i - eps_a)*<i|d/dz|a>
    # and static B1+B2+B3 must equal 2*B1 = -4 W V S / (de * E) identically!
    val2s = [s for s in hf208.states if s.label == "n:2s1/2"][0]
    from skyrme_rpa import _ph_y1_coeff
    from skyrme_hf import d1 as _d1
    from sympy.physics.wigner import wigner_3j
    cand, W11_dir = compute_core_weak_potential_me(hf208, val2s, zero_range=False, include_exchange=False)
    vpt_fr = compute_vpt_pair_vectors(hf208, pairs, val2s, zero_range=False, include_exchange=False)
    c1_f = math.sqrt(4.0 * math.pi / 3.0)
    f_Z = np.array([c1_f * p.P_me for p in pairs])
    x_core = np.linalg.solve(ApB, -f_Z)
    term_A = float(2.0 * np.dot(vpt_fr["dir_1"], x_core))
    dz_core = float(2.0 * np.dot(f_Z, x_core) / A)
    w_ma = math.sqrt(3.0) * float(wigner_3j(Rational(1, 2), 1, Rational(1, 2), Rational(-1, 2), 0, Rational(1, 2)))
    dRa = _d1(val2s.u, hf208.h, parity_even=(val2s.l % 2 == 1)) - val2s.u / hf208.r
    orig_S = [p.S_me for p in pairs]
    for p, fz in zip(pairs, f_Z):
        p.S_me = float(fz)
    b_ward = compute_diagram_B_vectors(hf208, pairs, val2s, cand, W11_dir, en, Zp, spur_cut=-100.0, use_bcs=False)
    B1, B2, B3, Btot = b_ward[1]["B1"], b_ward[1]["B2"], b_ward[1]["B3"], b_ward[1]["B_tot"]
    vmat_checks = []
    for lbl in ("n:3p1/2", "n:4p1/2", "n:5p1/2"):
        k = [kk for kk, ii in enumerate(cand) if hf208.states[ii].label == lbl][0]
        si = hf208.states[cand[k]]
        de = val2s.eps - si.eps
        ang = w_ma * _ph_y1_coeff(si, val2s) * c1_f
        me_comm = -dz_core * de * ang * float(np.sum(si.u * dRa * hf208.h))
        w_one = {0: np.zeros(len(cand)), 1: np.zeros(len(cand)), 2: np.zeros(len(cand))}
        w_one[1][k] = 1.0
        bk = compute_diagram_B_vectors(hf208, pairs, val2s, cand, w_one, en, Zp, spur_cut=-100.0, use_bcs=False)
        me_code = bk[1]["B_tot"] * de / 2.0
        vmat_checks.append({"state": lbl, "exact_comm": me_comm, "code_Vmat": me_code, "ratio": me_code / me_comm})
    for p, s0 in zip(pairs, orig_S):
        p.S_me = s0
    tB_all_comm = 0.0
    for k, idx in enumerate(cand):
        si = hf208.states[idx]
        de = val2s.eps - si.eps
        if abs(de) < 1e-6:
            continue
        ang = w_ma * _ph_y1_coeff(si, val2s) * c1_f
        tB_all_comm += 2.0 * W11_dir[1][k] * (-dz_core * de * ang * float(np.sum(si.u * dRa * hf208.h))) / de
    # Check Ward identity & static B1+B2+B3 == 2*B1 in BOTH particle (u2) and hole (v2) channels,
    # on 208Pb + nu 2s1/2, 129Xe SkM*, and 199Hg SkM*!
    def _ward_check(hf_w, val_w, pairs_w, ApB_w, en_w, Zp_w, use_bcs_w):
        cand_w, W11_w = compute_core_weak_potential_me(hf_w, val_w, zero_range=False, include_exchange=False)
        vpt_w = compute_vpt_pair_vectors(hf_w, pairs_w, val_w, zero_range=False, include_exchange=False)
        f_Zw = np.array([c1_f * p.P_me for p in pairs_w])
        x_cw = np.linalg.solve(ApB_w, -f_Zw)
        tA = float(2.0 * np.dot(vpt_w["dir_1"], x_cw))
        orig_Sw = [p.S_me for p in pairs_w]
        for p, fz in zip(pairs_w, f_Zw):
            p.S_me = float(fz)
        bu = compute_diagram_B_vectors(hf_w, pairs_w, val_w, cand_w, W11_w, en_w, Zp_w, spur_cut=-100.0, use_bcs=use_bcs_w, bcs_weight_mode="u2")
        bv = compute_diagram_B_vectors(hf_w, pairs_w, val_w, cand_w, W11_w, en_w, Zp_w, spur_cut=-100.0, use_bcs=use_bcs_w, bcs_weight_mode="v2")
        bt = compute_diagram_B_vectors(hf_w, pairs_w, val_w, cand_w, W11_w, en_w, Zp_w, spur_cut=-100.0, use_bcs=use_bcs_w, bcs_weight_mode="both")
        for p, s0 in zip(pairs_w, orig_Sw):
            p.S_me = s0
        return {
            "term_A_static": tA,
            "B_u2": float(bu[1]["B_tot"]), "B_u2_2B1": float(2.0 * bu[1]["B1"]),
            "B_u2_static_rel_err": abs(bu[1]["B_tot"] - 2.0 * bu[1]["B1"]) / max(1e-12, abs(2.0 * bu[1]["B1"])),
            "B_v2": float(bv[1]["B_tot"]), "B_v2_2B1": float(2.0 * bv[1]["B1"]),
            "B_v2_static_rel_err": abs(bv[1]["B_tot"] - 2.0 * bv[1]["B1"]) / max(1e-12, abs(2.0 * bv[1]["B1"])),
            "B_tot": float(bt[1]["B_tot"]),
            "ward_ratio_B_over_minus_A": float(bt[1]["B_tot"] / (-tA)),
        }

    w_pb = _ward_check(hf208, val2s, pairs, ApB, en, Zp, use_bcs_w=False)
    w_pb["dz_core_fm"] = dz_core
    w_pb["term_B_all_exact_comm"] = tB_all_comm
    w_pb["vmat_vs_commutator"] = vmat_checks
    hf_xe = solve_spherical_hf(54, 74, SKYRME_FORCES["SkM*"], R_box=20.0, h=0.2, l_max=8, max_iter=400, mix=0.20, Vp=340.0, Vn=340.0, pairing_type="mixed")
    val_xe = [s for s in hf_xe.states if s.label == "n:2s1/2"][0]
    pr_xe = build_1m_pairs(hf_xe, e2qp_cut=100.0, use_bcs=True)
    ApB_xe, AmB_xe = build_rpa_matrices(hf_xe, pr_xe, include_coulomb=True, include_J2=True, include_current=True)
    en_xe, Zp_xe, _ = solve_rpa_full(ApB_xe, AmB_xe)
    w_xe = _ward_check(hf_xe, val_xe, pr_xe, ApB_xe, en_xe, Zp_xe, use_bcs_w=True)
    hf_hg = solve_spherical_hf(80, 118, SKYRME_FORCES["SkM*"], R_box=20.0, h=0.2, l_max=8, max_iter=400, mix=0.20, Vp=350.0, Vn=350.0, pairing_type="mixed")
    val_hg = [s for s in hf_hg.states if s.label == "n:2p1/2"][0]
    pr_hg = build_1m_pairs(hf_hg, e2qp_cut=100.0, use_bcs=True)
    ApB_hg, AmB_hg = build_rpa_matrices(hf_hg, pr_hg, include_coulomb=True, include_J2=True, include_current=True)
    en_hg, Zp_hg, _ = solve_rpa_full(ApB_hg, AmB_hg)
    w_hg = _ward_check(hf_hg, val_hg, pr_hg, ApB_hg, en_hg, Zp_hg, use_bcs_w=True)
    res["ward_identity_208pb_2s12_T1"] = w_pb
    res["ward_identity_129xe_SkMstar_T1"] = w_xe
    res["ward_identity_199hg_SkMstar_T1"] = w_hg
    for tag_w, ww in (("208Pb+2s1/2", w_pb), ("129Xe SkM*", w_xe), ("199Hg SkM*", w_hg)):
        print(f"  Ward ({tag_w}): A={ww['term_A_static']:+.4f} B(u2)={ww['B_u2']:+.4f} B(v2)={ww['B_v2']:+.4f} sum={ww['B_tot']:+.4f} ratio={ww['ward_ratio_B_over_minus_A']:.4f} (err u2={ww['B_u2_static_rel_err']:.1e}, v2={ww['B_v2_static_rel_err']:.1e})")
    for vc in vmat_checks:
        print(f"    V_mat {vc['state']}: ratio={vc['ratio']:+.4f}")
    return res


def run_bench_208pb_5forces() -> Dict[str, object]:
    print("\n=== BENCHMARK 1: 208Pb ISGDR / IVGDR / SPURIOUS 1- / TRK (5 FORCES) ===")
    pub = {
        "SkM*": (11.0, 25.3),
        "SkP": (10.0, 23.4),
        "SIII": (11.6, 28.3),
        "SLy4": (11.4, 26.4),
        "SkO'": (10.3, 24.8),
    }
    out = {}
    for name in ("SkM*", "SLy4", "SkP", "SIII", "SkO'"):
        t0 = time.time()
        mix = 0.12 if name == "SkP" else 0.22
        mit = 800 if name == "SkP" else 400
        hf = solve_spherical_hf(82, 126, SKYRME_FORCES[name], R_box=20.0, h=0.2, l_max=8, max_iter=mit, mix=mix)
        pairs = build_1m_pairs(hf, e2qp_cut=100.0, use_bcs=False)
        ApB, AmB = build_rpa_matrices(hf, pairs, include_coulomb=True, include_J2=True, include_current=True)
        en, Zp, _ = solve_rpa_full(ApB, AmB)
        r = compute_isgdr_ivgdr(hf, pairs, en, Zp)
        dt = time.time() - t0
        plo, phi = pub[name]
        out[name] = {
            "converged": hf.converged, "n_iter": hf.n_iter,
            "E_tot": float(hf.E_tot), "rms_p": float(hf.rms_p), "rms_n": float(hf.rms_n), "rms_ch": float(hf.rms_ch),
            "n_pairs": len(pairs),
            "E_spur": float(r["E_spur"]), "B_P_spur_frac": float(r["B_P_spur_frac"]),
            "isgdr_low": float(r["isgdr_low"]), "isgdr_high": float(r["isgdr_high"]),
            "pub_isgdr_low": plo, "pub_isgdr_high": phi,
            "ivgdr_cent": float(r["ivgdr_cent"]), "trk_kappa": float(r["trk_kappa"]),
        }
        print(
            f"  {name:4s} ({dt:.1f}s, cv={hf.converged}, N={len(pairs):4d}) E={hf.E_tot:.2f} r_ch={hf.rms_ch:.3f} "
            f"Esp={r['E_spur']:+.2f}({r['B_P_spur_frac']:.3f}) | ISGDR={r['isgdr_low']:.2f}/{r['isgdr_high']:.2f} "
            f"(pub {plo:.1f}/{phi:.1f}) | IVGDR={r['ivgdr_cent']:.2f} kappa={r['trk_kappa']:+.3f}"
        )
    return out


def run_bench_ban2010() -> Dict[str, object]:
    print("\n=== BENCHMARK 2: Ban et al. (2010) Table I (SkM*, weak-valence-field, zr, dir) ===")
    out = {}
    for tag, Z, N, val_lbl, pub_a0, pub_a1, l_max, ecut in (
        ("57Ni", 28, 28, "n:1p3/2", -0.0226, -0.0529, 7, 100.0),
        ("209Pb", 82, 126, "n:1g9/2", -0.0507, -0.1048, 8, 100.0),
    ):
        hf = solve_spherical_hf(Z, N, SKYRME_FORCES["SkM*"], R_box=20.0, h=0.2, l_max=l_max, max_iter=400, mix=0.25)
        val = [s for s in hf.states if s.label == val_lbl][0]
        pairs = build_1m_pairs(hf, e2qp_cut=ecut, use_bcs=False)
        ApB, AmB = build_rpa_matrices(hf, pairs, include_coulomb=True, include_J2=True, include_current=True)
        en, Zp, _ = solve_rpa_full(ApB, AmB)
        vpt_zr = compute_vpt_pair_vectors(hf, pairs, val, zero_range=True, include_exchange=False)
        vpt_fr = compute_vpt_pair_vectors(hf, pairs, val, zero_range=False, include_exchange=True)
        f_S = np.array([p.S_me for p in pairs])
        f_P = np.array([p.P_me for p in pairs])
        B_P = (f_P @ Zp) ** 2
        i_sp = int(np.argmax(B_P[:min(6, len(B_P))]))
        mask = np.ones(len(en), dtype=bool)
        mask[i_sp] = False
        S_lam = f_S @ Zp
        e_unp = np.array([p.e2qp for p in pairs])
        ipm_zr = [-2.0 * float(np.sum(f_S * vpt_zr[f"dir_{T}"] / e_unp)) for T in (0, 1, 2)]
        rpa_zr = [-2.0 * float(np.sum(S_lam[mask] * (vpt_zr[f"dir_{T}"] @ Zp)[mask] / en[mask])) for T in (0, 1, 2)]
        ipm_fr = [-2.0 * float(np.sum(f_S * vpt_fr[f"tot_{T}"] / e_unp)) for T in (0, 1, 2)]
        rpa_fr = [-2.0 * float(np.sum(S_lam[mask] * (vpt_fr[f"tot_{T}"] @ Zp)[mask] / en[mask])) for T in (0, 1, 2)]
        out[tag] = {
            "val_label": val_lbl, "val_eps": float(val.eps), "n_pairs": len(pairs),
            "E_spur": float(en[i_sp]), "B_P_spur_frac": float(B_P[i_sp] / np.sum(B_P)),
            "IPM_zr_dir": ipm_zr, "RPA_zr_dir": rpa_zr,
            "pub_RPA_zr_dir": [pub_a0, pub_a1, 2.0 * pub_a0],
            "IPM_fr_tot": ipm_fr, "RPA_fr_tot": rpa_fr,
        }
        print(f"  {tag}: RPA_zr_dir=({rpa_zr[0]:+.4f}, {rpa_zr[1]:+.4f}, {rpa_zr[2]:+.4f}) vs pub ({pub_a0:+.4f}, {pub_a1:+.4f}, {2*pub_a0:+.4f})")
    return out


def main() -> None:
    t0 = time.time()
    out_dir = Path("submission/PC-007179/data")
    out_dir.mkdir(parents=True, exist_ok=True)
    data = {
        "unit_tests": run_unit_tests(),
        "bench_208pb_5forces": run_bench_208pb_5forces(),
        "bench_ban2010_table1": run_bench_ban2010(),
    }
    p = out_dir / "benchmarks.json"
    with open(p, "w") as f:
        json.dump(data, f, indent=2)
    print(f"\nSaved {p} ({p.stat().st_size} bytes) in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
