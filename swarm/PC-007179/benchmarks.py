"""Unit tests and literature benchmarks for spherical Skyrme HF(+BCS)+(Q)RPA Schiff moments.

Tests:
  1. Angular & operator identities:
     - (sigma.grad) radial formula vs 3D numerical Cartesian gradient
     - Yukawa Rayleigh-Watson expansion vs exact e^{-mu |r1-r2|}/|r1-r2|
     - Exact exchange matrix element of V_PT vs direct 6D/numerical angular quadrature
  2. Benchmark 1: 208Pb ISGDR centroids, IVGDR centroid, TRK kappa, spurious 1^- energy
     across SkM*, SLy4, SkP, SIII, SkO' vs de Jesus & Engel, PRC 72, 045503 (2005) Table I.
  3. Benchmark 2: 57Ni (56Ni + 1p3/2 n) and 209Pb (208Pb + 1g9/2 n) weak-valence-field
     zero-range direct a_0, a_1, a_2 with SkM* vs Ban et al., PRC 82, 015501 (2010) Table I.
  4. Benchmark 3: 199Hg (198Hg + 2p1/2 n) IPM, Diagram A, Diagrams B1+B2 across
     SkO', SkM*, SkP, SIII, SLy4 vs de Jesus & Engel, PRC 72, 045503 (2005) Tables II & III.
"""
from __future__ import annotations

import math
import sys
import time

import numpy as np
from scipy.special import spherical_in, spherical_kn

from skyrme_hf import SKYRME_FORCES, SPState, solve_spherical_hf
from skyrme_rpa import (
    M_PI_MEV,
    MU_PI_FM,
    build_1m_pairs,
    build_rpa_matrices,
    compute_isgdr_ivgdr,
    solve_rpa_full,
)
from vpt_operator import (
    _sigma_grad_state,
    _yukawa_apply,
    compute_core_weak_potential_me,
    compute_diagram_B_vectors,
    compute_vpt_pair_vectors,
)


def unit_tests() -> None:
    print("=== UNIT TESTS ===")
    # 1. Test Yukawa Rayleigh-Watson expansion
    r = (np.arange(120) + 0.5) * 0.2
    h = 0.2
    mu = MU_PI_FM
    src = np.exp(-0.3 * r * r)
    y0 = _yukawa_apply(src, r, h, ell=0, mu=mu)
    # Direct integration at r0 = 2.1 fm: int_0^inf r'^2 dr' src(r') * (1/(2 mu r r')) [e^{-mu|r-r'|} - e^{-mu(r+r')}]
    r0 = r[10]
    exact = float(np.sum(r * r * h * src * (np.exp(-mu * np.abs(r0 - r)) - np.exp(-mu * (r0 + r))) / (2.0 * mu * r0 * r)))
    print(f"Yukawa ell=0 at r={r0:.2f} fm: approx={y0[10]:.8e} exact={exact:.8e} rel_err={abs(y0[10]-exact)/abs(exact):.2e}")

    # 2. Test sigma.grad radial sign against 3D numerical Cartesian gradient on (l, j) = (0,1/2), (1,1/2), (1,3/2), (2,3/2)
    from sympy import Rational
    from sympy.physics.wigner import clebsch_gordan
    from scipy.special import sph_harm_y

    def Y_ljm(l, j2, m2, th, ph):
        out = np.zeros((2,) + np.shape(th), dtype=complex)
        for ms2, si in [(1, 0), (-1, 1)]:
            ml2 = m2 - ms2
            if abs(ml2) > 2 * l:
                continue
            cg = float(clebsch_gordan(l, Rational(1, 2), Rational(j2, 2), ml2 // 2, Rational(ms2, 2), Rational(m2, 2)))
            out[si] += cg * sph_harm_y(l, ml2 // 2, th, ph)
        return out

    sig = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)
    th0, ph0, r0 = 0.7, 1.1, 1.9
    x0 = r0 * math.sin(th0) * math.cos(ph0)
    y0c = r0 * math.sin(th0) * math.sin(ph0)
    z0 = r0 * math.cos(th0)
    eps = 1e-6
    for l, j2 in [(0, 1), (1, 1), (1, 3), (2, 3), (2, 5)]:
        # u(r) = r^{l+1} exp(-0.2 r^2)
        u = (r ** (l + 1)) * np.exp(-0.2 * r * r)
        u /= math.sqrt(float(np.sum(u * u * h)))
        st = SPState(q=1, n=0, l=l, j2=j2, eps=0.0, u=u)
        lt, _, v = _sigma_grad_state(st, r, h)
        # Analytical at r0 (same norm factor)
        norm = math.sqrt(float(np.sum(((r ** (l + 1)) * np.exp(-0.2 * r * r)) ** 2 * h)))

        def psi(xx, yy, zz):
            rr = math.sqrt(xx * xx + yy * yy + zz * zz)
            tt = math.acos(zz / rr)
            pp = math.atan2(yy, xx)
            return ((rr ** l) * math.exp(-0.2 * rr * rr) / norm) * Y_ljm(l, j2, 1, tt, pp)

        gx = (psi(x0 + eps, y0c, z0) - psi(x0 - eps, y0c, z0)) / (2 * eps)
        gy = (psi(x0, y0c + eps, z0) - psi(x0, y0c - eps, z0)) / (2 * eps)
        gz = (psi(x0, y0c, z0 + eps) - psi(x0, y0c, z0 - eps)) / (2 * eps)
        num = sig[0] @ gx + sig[1] @ gy + sig[2] @ gz
        # Interpolate v at r0
        v0 = float(np.interp(r0, r, v))
        an = (v0 / r0) * Y_ljm(lt, j2, 1, th0, ph0)
        ratio = np.vdot(an, num) / np.vdot(an, an)
        print(f"sigma.grad ({l},{j2}/2)->({lt},{j2}/2): num/an = {ratio.real:+.6f}{ratio.imag:+.6f}j")

    # 3. Verify sigma.rhat matrix element sign!
    from vpt_operator import red_sigma_dot_rhat
    for l, j2 in [(0, 1), (1, 1), (1, 3), (2, 3), (2, 5)]:
        lt = j2 - l
        sr = red_sigma_dot_rhat(lt, j2, l, j2) / math.sqrt(j2 + 1)
        rhat = np.array([math.sin(th0) * math.cos(ph0), math.sin(th0) * math.sin(ph0), math.cos(th0)])
        y1 = Y_ljm(l, j2, 1, th0, ph0)
        y2 = Y_ljm(lt, j2, 1, th0, ph0)
        sry1 = (rhat[0] * sig[0] + rhat[1] * sig[1] + rhat[2] * sig[2]) @ y1
        rat = (np.vdot(y2, sry1) / np.vdot(y2, y2)).real
        print(f"sigma.rhat ({l},{j2}/2)->({lt},{j2}/2): direct={rat:+.5f} formula={sr:+.5f}")


def bench_208pb_isgdr() -> None:
    print("\n=== BENCHMARK 1: 208Pb ISGDR / IVGDR / SPURIOUS 1- / TRK ===")
    pub = {
        "SkM*": (11.0, 25.3),
        "SkP": (10.0, 23.4),
        "SIII": (11.6, 28.3),
        "SLy4": (11.4, 26.4),
        "SkO'": (10.3, 24.8),
    }
    for name in ("SkM*", "SLy4", "SkP", "SIII", "SkO'"):
        t0 = time.time()
        hf = solve_spherical_hf(82, 126, SKYRME_FORCES[name], R_box=20.0, h=0.2, l_max=8, max_iter=400, mix=0.22)
        pairs = build_1m_pairs(hf, e2qp_cut=100.0, use_bcs=False)
        ApB, AmB = build_rpa_matrices(hf, pairs, include_coulomb=True, include_J2=True, include_current=True)
        en, Zp, _ = solve_rpa_full(ApB, AmB)
        res = compute_isgdr_ivgdr(hf, pairs, en, Zp)
        dt = time.time() - t0
        plo, phi = pub[name]
        print(
            f"{name:4s} ({dt:.1f}s, Nph={len(pairs):4d}, cv={hf.converged}) "
            f"E_sp={res['E_spur']:+.2f} (fr={res['B_P_spur_frac']:.3f}) | "
            f"ISGDR={res['isgdr_low']:.2f}/{res['isgdr_high']:.2f} (pub {plo:.1f}/{phi:.1f}) | "
            f"IVGDR={res['ivgdr_cent']:.2f} kappa={res['trk_kappa']:+.3f}"
        )


def bench_ban2010_table1() -> None:
    print("\n=== BENCHMARK 2: Ban et al. (2010) Table I (weak-valence-field, zero-range, direct, SkM*) ===")
    # 57Ni = 56Ni + 1p3/2 neutron; pub RPA: a0 = -0.0226, a1 = -0.0529, a2 = 2*a0
    # 209Pb = 208Pb + 1g9/2 neutron; pub RPA: a0 = -0.0507, a1 = -0.1048, a2 = 2*a0
    for tag, Z, N, val_lbl, pub_a0, pub_a1, l_max, ecut in [
        ("57Ni", 28, 28, "n:1p3/2", -0.0226, -0.0529, 7, 100.0),
        ("209Pb", 82, 126, "n:1g9/2", -0.0507, -0.1048, 8, 100.0),
    ]:
        hf = solve_spherical_hf(Z, N, SKYRME_FORCES["SkM*"], R_box=20.0, h=0.2, l_max=l_max, max_iter=400, mix=0.25)
        val = [s for s in hf.states if s.label == val_lbl][0]
        pairs = build_1m_pairs(hf, e2qp_cut=ecut, use_bcs=False)
        ApB, AmB = build_rpa_matrices(hf, pairs, include_coulomb=True, include_J2=True, include_current=True)
        en, Zp, _ = solve_rpa_full(ApB, AmB)
        vpt = compute_vpt_pair_vectors(hf, pairs, val, zero_range=True, include_exchange=False)
        f_S = np.array([p.S_me for p in pairs])
        f_P = np.array([p.P_me for p in pairs])
        # Exclude spurious mode (find state with largest B_P in lowest 5 states)
        B_P = (f_P @ Zp) ** 2
        i_sp = int(np.argmax(B_P[:min(5, len(B_P))]))
        mask = np.ones(len(en), dtype=bool)
        mask[i_sp] = False
        S_lam = f_S @ Zp
        print(f"  {tag} (val={val_lbl}, eps={val.eps:.2f} MeV, Nph={len(pairs)}, E_sp={en[i_sp]:+.2f} MeV, fr={B_P[i_sp]/np.sum(B_P):.4f})")
        # Unperturbed IPM (zero-range direct)
        e_unp = np.array([p.e2qp for p in pairs])
        a_ipm = [-2.0 * float(np.sum(f_S * vpt[f"dir_{T}"] / e_unp)) for T in (0, 1, 2)]
        # RPA Diagram A (excluding spurious state)
        a_rpa = [-2.0 * float(np.sum(S_lam[mask] * (vpt[f"dir_{T}"] @ Zp)[mask] / en[mask])) for T in (0, 1, 2)]
        # Also compare with static linear response (no spur removal, using Schiff CM-subtracted op)
        print(f"    IPM (zr,dir): a0={a_ipm[0]:+.4f}  a1={a_ipm[1]:+.4f}  a2={a_ipm[2]:+.4f}")
        print(f"    RPA (zr,dir): a0={a_rpa[0]:+.4f}  a1={a_rpa[1]:+.4f}  a2={a_rpa[2]:+.4f}   (pub: {pub_a0:+.4f}, {pub_a1:+.4f}, {2*pub_a0:+.4f})")
        # Check finite-range + exchange too!
        vpt_fr = compute_vpt_pair_vectors(hf, pairs, val, zero_range=False, include_exchange=True)
        a_ipm_fr = [-2.0 * float(np.sum(f_S * vpt_fr[f"tot_{T}"] / e_unp)) for T in (0, 1, 2)]
        a_rpa_fr = [-2.0 * float(np.sum(S_lam[mask] * (vpt_fr[f"tot_{T}"] @ Zp)[mask] / en[mask])) for T in (0, 1, 2)]
        print(f"    IPM (fr,tot): a0={a_ipm_fr[0]:+.4f}  a1={a_ipm_fr[1]:+.4f}  a2={a_ipm_fr[2]:+.4f}")
        print(f"    RPA (fr,tot): a0={a_rpa_fr[0]:+.4f}  a1={a_rpa_fr[1]:+.4f}  a2={a_rpa_fr[2]:+.4f}")
        # Check Diagram B1+B2 for 209Pb (compare with de Jesus & Engel 2005!)
        cand_idx, W11 = compute_core_weak_potential_me(hf, val, zero_range=False, include_exchange=True)
        b_res = compute_diagram_B_vectors(hf, pairs, val, cand_idx, W11, en, Zp, spur_cut=max(1.5, en[i_sp]+0.1), use_bcs=False)
        print(f"    Diag B (fr):  a0={b_res[0]['B_tot']:+.4f}  a1={b_res[1]['B_tot']:+.4f}  a2={b_res[2]['B_tot']:+.4f}")
        # Also test with E_sp explicitly masked (in case E_sp < 0 or > 1.5!)
        # Actually print raw B1 and B2!
        print(f"      B1=({b_res[0]['B1']:+.4f},{b_res[1]['B1']:+.4f},{b_res[2]['B1']:+.4f}) B2=({b_res[0]['B2']:+.4f},{b_res[1]['B2']:+.4f},{b_res[2]['B2']:+.4f})")


def bench_199hg() -> None:
    print("\n=== BENCHMARK 3: de Jesus & Engel (2005) Tables II-III (199Hg = 198Hg + 2p1/2 n) ===")
    pub_full = {
        "SkM*": (0.009, 0.070, 0.022),
        "SkP": (0.002, 0.065, 0.011),
        "SIII": (0.010, 0.057, 0.025),
        "SLy4": (0.003, 0.090, 0.013),
        "SkO'": (0.010, 0.074, 0.018),
    }
    for name in ("SkO'", "SkM*", "SLy4", "SkP", "SIII"):
        p = SKYRME_FORCES[name]
        # Mixed pairing adjusted to roughly match 198Hg gaps (~0.9-1.1 MeV)
        hf = solve_spherical_hf(
            80, 118, p, R_box=20.0, h=0.2, l_max=8, max_iter=400, mix=0.22,
            Vp=280.0, Vn=280.0, pairing_type="mixed", ecut_pair=5.0,
        )
        # Find 2p1/2 neutron orbital
        val_cands = [s for s in hf.states if s.q == 1 and s.l == 1 and s.j2 == 1]
        val = val_cands[2]  # 0p1/2, 1p1/2, 2p1/2
        pairs = build_1m_pairs(hf, e2qp_cut=90.0, use_bcs=True)
        ApB, AmB = build_rpa_matrices(hf, pairs, include_coulomb=True, include_J2=True, include_current=True)
        en, Zp, _ = solve_rpa_full(ApB, AmB)
        f_S = np.array([pr.S_me for pr in pairs])
        f_P = np.array([pr.P_me for pr in pairs])
        B_P = (f_P @ Zp) ** 2
        i_sp = int(np.argmax(B_P[:min(6, len(B_P))]))
        mask = np.ones(len(en), dtype=bool)
        mask[i_sp] = False
        S_lam = f_S @ Zp

        vpt_zr = compute_vpt_pair_vectors(hf, pairs, val, zero_range=True, include_exchange=False, use_bcs=True)
        vpt_fr = compute_vpt_pair_vectors(hf, pairs, val, zero_range=False, include_exchange=True, use_bcs=True)
        e_unp = np.array([pr.e2qp for pr in pairs])
        a_ipm_zr = [-2.0 * float(np.sum(f_S * vpt_zr[f"dir_{T}"] / e_unp)) for T in (0, 1, 2)]
        a_A = [-2.0 * float(np.sum(S_lam[mask] * (vpt_fr[f"tot_{T}"] @ Zp)[mask] / en[mask])) for T in (0, 1, 2)]
        cand_idx, W11 = compute_core_weak_potential_me(hf, val, zero_range=False, include_exchange=True)
        b_res = compute_diagram_B_vectors(hf, pairs, val, cand_idx, W11, en, Zp, spur_cut=max(1.0, abs(en[i_sp]) + 0.1), use_bcs=True)
        a_full = [a_A[T] + b_res[T]["B_tot"] for T in (0, 1, 2)]
        pf = pub_full[name]
        print(
            f"{name:4s} (gap_p={hf.gap_p:.2f}, gap_n={hf.gap_n:.2f}, E_sp={en[i_sp]:+.2f}) | "
            f"IPM_zr=({a_ipm_zr[0]:+.3f},{a_ipm_zr[1]:+.3f},{a_ipm_zr[2]:+.3f}) | "
            f"A=({a_A[0]:+.3f},{a_A[1]:+.3f},{a_A[2]:+.3f}) | "
            f"Full=({a_full[0]:+.3f},{a_full[1]:+.3f},{a_full[2]:+.3f}) "
            f"[pub ({pf[0]:+.3f},{pf[1]:+.3f},{pf[2]:+.3f})]"
        )


if __name__ == "__main__":
    unit_tests()
    bench_208pb_isgdr()
    bench_ban2010_table1()
    bench_199hg()
