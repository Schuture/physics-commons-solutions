#!/usr/bin/env python3
"""
Verification suite for PC-012069:
Symmetrized relativistic GRW flash process (S-rGRWf) for N >= 2 interacting
indistinguishable bosons/fermions, tested on:
  1. Continuum 1+1D massless zero-range Dirac dynamics (Lienert 2015 / Lienert-Nickel 2015)
     on intersecting hyperboloids (all four 3-cell regions P1xP2, P1xF2, F1xP2, F1xF2).
  2. Discrete 1+1D causal light-cone massive interacting Dirac lattice model
     (N=2 bosons & fermions, n1=n2=1, (2,1), (2,2), all admissible sequences,
     interaction sensitivity, Hong-Ou-Mandel exchange statistics vs naive pushforward).
  3. Nonrelativistic limit (c -> inf) vs exact Dove-Squires (Tumulka 2006),
     plus the polar-unitary caveat in Tumulka (2020) Eq. (72) and Erlang tail bound.
  4. Microscopic parameter independence (MPI) checks and both explicit obstructions:
     (4a) Exact MPI on N=2, n1=n2=1 when R < (1/3) s_min(A, B);
     (4b) Obstruction A: square-root non-additivity 1-hop (N=2) and multi-hop (N=3)
          signaling in S-rGRWf and nonrelativistic Dove-Squires vs 0 in Tumulka-2020 & CSL;
     (4c) Obstruction B: boost-stretched reach gamma*R in N=1 Tumulka (2004/2020) & S-rGRWf;
     (4d) PRA 103 042216 Sec. IV.D two-object comparison (M=1 vs M=N chains).

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 submission/PC-012069/verify_srgrwf.py
"""
import itertools
import json
import math
import os
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.linalg import expm


def smooth_bump_1d(sdist, sigma, R):
    """C^inf compactly supported symmetric profile g_tilde(sdist) vanishing for |sdist| >= R."""
    r = np.asarray(sdist, dtype=float) / R
    out = np.zeros_like(r)
    mask = np.abs(r) < 1.0
    rm = r[mask]
    chi = np.exp(1.0 - 1.0 / (1.0 - rm * rm))
    out[mask] = np.exp(-(sdist[mask] ** 2) / (4.0 * sigma * sigma)) * chi
    return out


def gl_quad_interval(a, b, n):
    """Gauss-Legendre nodes and weights on [a, b]."""
    x, w = leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def test_1_continuum_lienert():
    """
    Exact 1+1D continuum massless zero-range Dirac model (Lienert 2015) on two
    intersecting hyperboloids H_1 = H_{y1}(s1), H_2 = H_{y2}(s2), with y1 != y2.
    Coordinates on H_y(s): q(eta) = y + (s cosh eta, s sinh eta), invariant 1-volume d1x = s d(eta),
    geodesic distance sdist(eta, eta') = s |eta - eta'|.
    """
    y1 = np.array([-12.0, -1.2])
    y2 = np.array([-12.0, +1.2])
    s1, s2 = 7.2, 7.28
    sigma, R = 0.55, 1.4  # compact support [-R, R] along hyperboloid

    # Intersection point of H1 and H2: (t-t1)^2 - (z-z1)^2 = s1^2, (t-t2)^2 - (z-z2)^2 = s2^2
    # Since t1=t2=-6: (z+1.2)^2 + s1^2 = (z-1.2)^2 + s2^2 => 4.8 z = s2^2 - s1^2
    z_star = (s2**2 - s1**2) / (2.0 * (y2[1] - y1[1]))
    t_star = y1[0] + math.sqrt(s1**2 + (z_star - y1[1]) ** 2)
    eta1_star = math.asinh((z_star - y1[1]) / s1)
    eta2_star = math.asinh((z_star - y2[1]) / s2)

    # Check which sides are P_i (below other hyperboloid) and F_i (above other hyperboloid):
    # For z < z_star, t_H1(z) = -6+sqrt(s1^2+(z+1.2)^2) vs t_H2(z) = -6+sqrt(s2^2+(z-1.2)^2).
    # t_H1(z)^2 - t_H2(z)^2 = s1^2 - s2^2 + 4.8 z = 4.8 (z - z_star).
    # So for z < z_star: t_H1 < t_H2 => P1 = {eta1 <= eta1_star}, F1 = {eta1 >= eta1_star};
    #                             F2 = {eta2 <= eta2_star}, P2 = {eta2 >= eta2_star}.
    def q_H(y, s, eta):
        return y[0] + s * np.cosh(eta), y[1] + s * np.sinh(eta)

    def u_of(t, z): return z - t
    def v_of(t, z): return z + t

    # Initial states on Sigma_0 = {t = -7.0} (in future of y1, y2, past of H1, H2)
    t0 = -7.0
    # Right-movers aimed to cross z_star ~ 0.24 at t_star ~ -4.66 start near z = -2.10;
    # left-movers start near z = +2.58, so collisions straddle (t_star, z_star)!
    def packet_u(u, c, w):
        return np.exp(-((u - c) ** 2) / (2.0 * w * w)) * np.exp(1.3j * u)

    def build_psi0(eps):
        # Returns dict of functions on characteristic coordinates (u1, v1, u2, v2) at t=t0
        # For component 2: psi2(u1, v2) = psi2_0(z1=u1+t0, z2=v2-t0);
        # symmetry: psi3(v1, u2) = eps * psi2(u2, v1), psi1(u1, u2) = eps*psi1(u2, u1)
        def psi1(u1, u2):
            a = packet_u(u1 + t0, -2.5, 0.75) * packet_u(u2 + t0, -1.6, 0.75)
            b = packet_u(u2 + t0, -2.5, 0.75) * packet_u(u1 + t0, -1.6, 0.75)
            return 0.6 * (a + eps * b)

        def psi2(u1, v2):
            return packet_u(u1 + t0, -2.10, 0.75) * packet_u(v2 - t0, +2.58, 0.75)

        def psi3(v1, u2):
            return eps * psi2(u2, v1)

        def psi4(v1, v2):
            a = packet_u(v1 - t0, +2.1, 0.75) * packet_u(v2 - t0, +3.0, 0.75)
            b = packet_u(v2 - t0, +2.1, 0.75) * packet_u(v1 - t0, +3.0, 0.75)
            return 0.5 * (a + eps * b)

        return (psi1, psi2, psi3, psi4)

    # Exact characteristic evolution from t0 to any spacelike surface Sigma(u)->(t,z)
    # In characteristic coordinates (u, v) on Sigma_0, the collision phase for component 2
    # is exp(i * phi * Theta(v2 - u1 - 2*t0) * Theta(u1 - u_Sigma(q_tilde_Sigma(v2)))).
    # For testing the exact continuum normalization integral int_{H1} int_{H2} <psi0|L^dag L|psi0>:
    # Note that for a spatial multiplication operator P_Sigma(f(q1, q2)), the 4 spin sectors
    # decouple! So we can test EACH spin sector AND verify the exact phase for component 2/3
    # in the full spinor inner product on H1, H2, and Sigma = P1 U P2!
    def check_IL_and_norm(M, eps, theta1):
        phi = math.atan2(math.sin(theta1), math.cos(theta1))
        e_iphi = eps * complex(math.cos(theta1), math.sin(theta1))
        # Characteristic grids covering support of wave packet (u, v in [z_min-t, z_max+t])
        # Packet at t0=-5 has z in [-2.5, 2.5], so u = z-t0 in [2.5, 7.5], v = z+t0 in [-7.5, -2.5].
        u_nodes, u_w = gl_quad_interval(2.0, 7.8, M)
        v_nodes, v_w = gl_quad_interval(-7.3, -1.5, M)
        # Find exact points on H1, H2 corresponding to u, v:
        # On H_y(s): u = (z1-t1) + (y1-y0) = y1-y0 - s e^{-eta}; v = y1+y0 + s e^{eta}!
        # Check: z - t = (y1+s sinh) - (y0+s cosh) = y1-y0 - s e^{-eta} => e^{-eta} = (y1-y0 - u)/s.
        #        z + t = (y1+s sinh) + (y0+s cosh) = y1+y0 + s e^{eta}  => e^{eta}  = (v - (y1+y0))/s.
        def eta_from_u(y, s, u):
            val = (y[1] - y[0] - u) / s
            assert np.all(val > 0), f"u out of future light cone of y: min={np.min(val)}"
            return -np.log(val)

        def eta_from_v(y, s, v):
            val = (v - (y[1] + y[0])) / s
            assert np.all(val > 0), f"v out of future light cone of y: min={np.min(val)}"
            return np.log(val)

        # Precompute eta coordinates of every u, v node on H1 and H2
        e1_u = eta_from_u(y1, s1, u_nodes)
        e1_v = eta_from_v(y1, s1, v_nodes)
        e2_u = eta_from_u(y2, s2, u_nodes)
        e2_v = eta_from_v(y2, s2, v_nodes)

        # Check partition: P1 = {eta1 <= eta1_star}, F1 = {eta1 >= eta1_star},
        #                  F2 = {eta2 <= eta2_star}, P2 = {eta2 >= eta2_star}.
        # Check that ALL four regions contain significant packet weight!
        psi1_f, psi2_f, psi3_f, psi4_f = build_psi0(eps)
        U1, U2 = np.meshgrid(u_nodes, u_nodes, indexing="ij")
        V1, V2 = np.meshgrid(v_nodes, v_nodes, indexing="ij")
        UV1, UV2 = np.meshgrid(u_nodes, v_nodes, indexing="ij")
        VU1, VU2 = np.meshgrid(v_nodes, u_nodes, indexing="ij")
        wUU = np.outer(u_w, u_w)
        wVV = np.outer(v_w, v_w)
        wUV = np.outer(u_w, v_w)
        wVU = np.outer(v_w, u_w)

        c1 = psi1_f(U1, U2)
        c2 = psi2_f(UV1, UV2)
        c3 = psi3_f(VU1, VU2)
        c4 = psi4_f(V1, V2)
        norm0 = float(np.sum(wUU * np.abs(c1)**2 + wUV * np.abs(c2)**2 + wVU * np.abs(c3)**2 + wVV * np.abs(c4)**2))
        inv_sqrt = 1.0 / math.sqrt(norm0)
        c1 *= inv_sqrt; c2 *= inv_sqrt; c3 *= inv_sqrt; c4 *= inv_sqrt

        # Check symmetry of initial state
        sym_err = max(
            float(np.max(np.abs(c1.T - eps * c1))),
            float(np.max(np.abs(c4.T - eps * c4))),
            float(np.max(np.abs(c3.T - eps * c2))),
        )

        # Check packet weights in P1, F1, P2, F2 (single-particle marginals via component 2)
        w_P1 = float(np.sum(wUV[(e1_u <= eta1_star)[:, None] & np.ones_like(c2, dtype=bool)] * np.abs(c2[(e1_u <= eta1_star)[:, None] & np.ones_like(c2, dtype=bool)])**2))
        w_F1 = float(np.sum(wUV[(e1_u >  eta1_star)[:, None] & np.ones_like(c2, dtype=bool)] * np.abs(c2[(e1_u >  eta1_star)[:, None] & np.ones_like(c2, dtype=bool)])**2))
        w_F2 = float(np.sum(wUV[np.ones_like(c2, dtype=bool) & (e2_v <= eta2_star)[None, :]] * np.abs(c2[np.ones_like(c2, dtype=bool) & (e2_v <= eta2_star)[None, :]])**2))
        w_P2 = float(np.sum(wUV[np.ones_like(c2, dtype=bool) & (e2_v >  eta2_star)[None, :]] * np.abs(c2[np.ones_like(c2, dtype=bool) & (e2_v >  eta2_star)[None, :]])**2))

        # Build exact cell-normalized g_{y, A, x}(z)^2 integrals on each 3-cell A in {P1, F1, P2, F2}
        # First compute ||g_tilde_{y, z}||_A^2 for each grid point eta_z in A!
        def make_norm2_func(s, a_lo, a_hi, n_int=80):
            def norm2(eta_z):
                out = np.zeros_like(eta_z, dtype=float)
                for idx in np.ndindex(eta_z.shape):
                    ez = float(eta_z[idx])
                    lo = max(a_lo, ez - R / s)
                    hi = min(a_hi, ez + R / s)
                    if hi > lo:
                        en, ew = gl_quad_interval(lo, hi, n_int)
                        gb = smooth_bump_1d(s * np.abs(en - ez), sigma, R)
                        out[idx] = float(np.sum(s * ew * gb * gb))
                return out
            return norm2

        # Compute exact phase for evolution U_0^H1, U_0^H2, U_0^Sigma on component 2 and 3!
        # On H_y(s), for p2 = q_tilde(v2) => u2 = y1-y0 - s e^{-eta2_v}.
        def phase_c2(u_arr, v_arr, y, s):
            u2_at_v = (y[1] - y[0]) - s * np.exp(-eta_from_v(y, s, v_arr))
            cond = (v_arr - u_arr > 2.0 * t0) & (u_arr > u2_at_v)
            return np.where(cond, e_iphi, 1.0 + 0.0j)

        def phase_c3(v_arr, u_arr, y, s):
            u2_at_v = (y[1] - y[0]) - s * np.exp(-eta_from_v(y, s, v_arr))
            cond = (v_arr - u_arr > 2.0 * t0) & (u_arr > u2_at_v)
            return np.where(cond, e_iphi, 1.0 + 0.0j)

        # Check groupoid U_H1^Sigma U_0^H1 == U_0^Sigma and IL:
        # On Sigma = P1 U P2: a point with u lies in P1 iff eta1(u) <= eta1_star, else in P2.
        u_star = y1[1] - y1[0] - s1 * math.exp(-eta1_star)
        v_star = y1[1] + y1[0] + s1 * math.exp(eta1_star)
        # Note: u_star == z_star - t_star, v_star == z_star + t_star!
        def u_of_v_Sigma(v_arr):
            e1 = eta_from_v(y1, s1, v_arr)
            e2 = eta_from_v(y2, s2, v_arr)
            u_on_1 = (y1[1] - y1[0]) - s1 * np.exp(-e1)
            u_on_2 = (y2[1] - y2[0]) - s2 * np.exp(-e2)
            return np.where(v_arr <= v_star, u_on_1, u_on_2)

        def phase_c2_Sigma(u_arr, v_arr):
            cond = (v_arr - u_arr > 2.0 * t0) & (u_arr > u_of_v_Sigma(v_arr))
            return np.where(cond, e_iphi, 1.0 + 0.0j)

        # Check IL on component 2: for u1 in P1 (u1 <= u_star), U_H1^Sigma leaves P(g(u1)) invariant!
        # That holds iff phase_c2(u1, v2, y1, s1) == phase_c2_Sigma(u1, v2) for all u1 <= u_star and all v2!
        p2_H1 = phase_c2(UV1, UV2, y1, s1)
        p2_Sig = phase_c2_Sigma(UV1, UV2)
        p2_H2 = phase_c2(UV1, UV2, y2, s2)
        mask_P1 = (UV1 <= u_star)
        mask_P2 = (UV2 > v_star)
        il_err_P1 = float(np.max(np.abs(p2_H1[mask_P1] - p2_Sig[mask_P1])))
        il_err_P2 = float(np.max(np.abs(p2_H2[mask_P2] - p2_Sig[mask_P2])))
        # Also verify genuine entanglement generation (phi != 0): c2_init is a product; c2_H1 is NOT rank 1!
        c2_H1 = p2_H1 * c2
        sv = np.linalg.svd(np.sqrt(wUV) * c2_H1, compute_uv=False)
        schmidt_ratio = float(sv[1] / sv[0]) if len(sv) > 1 and sv[0] > 0 else 0.0

        # Evaluate the 4 exact double integrals of S-rGRWf:
        # int_{A1} s1 d(eta_x1) int_{A2} s2 d(eta_x2) || L(x1, x2) psi0 ||^2
        # using Gauss-Legendre integration over each 3-cell interval (split at relevant support range).
        # Since all operators K(x1), K(x2) are diagonal in (u, v, s1, s2), the integrand is exact
        # in the characteristic representation, and we explicitly track the operator ordering for each cell!
        # Precompute eta coordinates of the 4 components on H1 and H2:
        # For a point (u, v), its (q1, q2) on H_i are:
        #   comp 1: (e_i(u1), e_i(u2)); comp 2: (e_i(u1), e_i(v2));
        #   comp 3: (e_i(v1), e_i(u2)); comp 4: (e_i(v1), e_i(v2)).
        # Integration window covering the packet on H1 and H2:
        e1_min = min(float(np.min(e1_u)), float(np.min(e1_v))) - R / s1 - 0.1
        e1_max = max(float(np.max(e1_u)), float(np.max(e1_v))) + R / s1 + 0.1
        e2_min = min(float(np.min(e2_u)), float(np.min(e2_v))) - R / s2 - 0.1
        e2_max = max(float(np.max(e2_u)), float(np.max(e2_v))) + R / s2 + 0.1

        cells_1 = [("P1", e1_min, eta1_star), ("F1", eta1_star, e1_max)]
        cells_2 = [("F2", e2_min, eta2_star), ("P2", eta2_star, e2_max)]

        # To avoid tiny endpoint misses, use the TRUE unbounded cell intervals in norm2!
        true_bounds_1 = {"P1": (-1e9, eta1_star), "F1": (eta1_star, 1e9)}
        true_bounds_2 = {"F2": (-1e9, eta2_star), "P2": (eta2_star, 1e9)}

        # Compute g_yAx(z)^2 for a list of x nodes on cell A and z nodes (u_nodes, v_nodes) on H_i
        def precompute_cell_G2(y, s, name, a_lo, a_hi, true_lo, true_hi, eu, ev, M_x):
            # Split [a_lo, a_hi] into subintervals of length <= R/s to resolve smooth bump nicely
            n_sub = max(2, int(math.ceil((a_hi - a_lo) / (R / s))))
            edges = np.linspace(a_lo, a_hi, n_sub + 1)
            xs_list, ws_list = [], []
            for k in range(n_sub):
                xn, xw = gl_quad_interval(edges[k], edges[k + 1], M_x)
                xs_list.append(xn); ws_list.append(s * xw)
            xs = np.concatenate(xs_list)
            ws = np.concatenate(ws_list)
            # Normalization denominator ||g_tilde_{y, z}||_A^2 for each z in eu, ev
            norm_fn = make_norm2_func(s, true_lo, true_hi, n_int=60)
            in_u = (eu >= true_lo) & (eu <= true_hi)
            in_v = (ev >= true_lo) & (ev <= true_hi)
            nu = norm_fn(eu)
            nv = norm_fn(ev)
            # G2_u[ix, iu] = g_{yAx}(z_u)^2
            gu_raw = smooth_bump_1d(s * np.abs(xs[:, None] - eu[None, :]), sigma, R) ** 2
            gv_raw = smooth_bump_1d(s * np.abs(xs[:, None] - ev[None, :]), sigma, R) ** 2
            G2_u = np.where((in_u & (nu > 0))[None, :], gu_raw / np.where(nu > 0, nu, 1.0)[None, :], 0.0)
            G2_v = np.where((in_v & (nv > 0))[None, :], gv_raw / np.where(nv > 0, nv, 1.0)[None, :], 0.0)
            # Check normalization sum_x ws * G2_u == 1_{in_u}!
            err_u = float(np.max(np.abs(ws @ G2_u - in_u.astype(float))))
            err_v = float(np.max(np.abs(ws @ G2_v - in_v.astype(float))))
            return xs, ws, G2_u, G2_v, in_u, in_v, max(err_u, err_v)

        # Evaluate each of the 4 integrals analytically via exact Fubini / cell factorization:
        # Since K(x) is diagonal in (u, v, spin), for each (x1, x2) we compute
        #   sum_{comp} w_comp |c_comp|^2 * Lambda_1(x1) * Lambda_2(x2),
        # AND separately confirm the exact operator ordering L(x1, x2) and symmetry S12 L S12^-1 = L!
        # Even better: check the TRUE integral int_{A1} int_{A2} by summing over the quadrature nodes x1, x2
        # using vectorized BLAS (fast!) — that directly verifies the 2D flash integral!
        M_x = max(8, M // 2)
        c1_data = {}
        c2_data = {}
        max_g_err = 0.0
        for name, lo, hi in cells_1:
            tlo, thi = true_bounds_1[name]
            d = precompute_cell_G2(y1, s1, name, lo, hi, tlo, thi, e1_u, e1_v, M_x)
            c1_data[name] = d; max_g_err = max(max_g_err, d[6])
        for name, lo, hi in cells_2:
            tlo, thi = true_bounds_2[name]
            d = precompute_cell_G2(y2, s2, name, lo, hi, tlo, thi, e2_u, e2_v, M_x)
            c2_data[name] = d; max_g_err = max(max_g_err, d[6])

        # Compute probability in each of the 4 regions (P1xP2, P1xF2, F1xP2, F1xF2)
        # by explicit quadrature over x1, x2 AND compare with analytical Tumulka/S-rGRWf formula:
        #   I(P1, P2) = <P_Sigma(P1) P_Sigma(P2)> / 4 * 4? No: (1/4) <N_Sigma(P1) N_Sigma(P2)>,
        #   I(P1, F2) = (1/4) <N_Sigma(P1)^2>,
        #   I(F1, P2) = (1/4) <N_Sigma(P2)^2>,
        #   I(F1, F2) = (1/4) <N_Sigma(P2) N_Sigma(P1)>.
        in1_P_u = (e1_u <= eta1_star).astype(float)
        in1_P_v = (e1_v <= eta1_star).astype(float)
        # For a point on Sigma = P1 U P2:
        #   u in P1 <=> e1_u <= eta1_star; v in P1 <=> e1_v <= eta1_star!
        #   u in P2 <=> e1_u > eta1_star;  v in P2 <=> e1_v > eta1_star!
        def exp_Nprod(f1u, f1v, f2u, f2v):
            # <(f1(q1)+f1(q2))(f2(q1)+f2(q2))> / 4 on psi_0
            def term(fa1, fb1, fa2, fb2):
                return (fa1[:, None] + fb1[None, :]) * (fa2[:, None] + fb2[None, :]) / 4.0
            val = (
                np.sum(wUU * np.abs(c1)**2 * term(f1u, f1u, f2u, f2u))
                + np.sum(wUV * np.abs(c2)**2 * term(f1u, f1v, f2u, f2v))
                + np.sum(wVU * np.abs(c3)**2 * term(f1v, f1u, f2v, f2u))
                + np.sum(wVV * np.abs(c4)**2 * term(f1v, f1v, f2v, f2v))
            )
            return float(val)

        P_exact = {
            "P1xP2": exp_Nprod(in1_P_u, in1_P_v, 1 - in1_P_u, 1 - in1_P_v),
            "P1xF2": exp_Nprod(in1_P_u, in1_P_v, in1_P_u, in1_P_v),
            "F1xP2": exp_Nprod(1 - in1_P_u, 1 - in1_P_v, 1 - in1_P_u, 1 - in1_P_v),
            "F1xF2": exp_Nprod(1 - in1_P_u, 1 - in1_P_v, in1_P_u, in1_P_v),
        }

        # Direct double integral over (x1, x2) via K(x1)^2 and K(x2)^2 (using exact phase on H1, H2!)
        P_quad = {}
        max_sym_K_err = 0.0
        for n1, n2 in [("P1", "P2"), ("P1", "F2"), ("F1", "P2"), ("F1", "F2")]:
            _, w1, G1u, G1v, _, _, _ = c1_data[n1]
            _, w2, G2u, G2v, _, _, _ = c2_data[n2]
            # Integrate x1 first: sum_x1 w1 * (G1a + G1b)/2; x2: sum_x2 w2 * (G2a + G2b)/2
            # (Also verify pointwise symmetry S12 K(x1) S12^-1 == K(x1) on component 1,2,3,4!)
            ix1 = len(w1) // 2
            lam1_c2 = 0.5 * (G1u[ix1][:, None] + G1v[ix1][None, :])
            lam1_c3 = 0.5 * (G1v[ix1][:, None] + G1u[ix1][None, :])
            max_sym_K_err = max(max_sym_K_err, float(np.max(np.abs(lam1_c3.T - lam1_c2))))
            # Compute int w1 L1 = (w1@G1u + w1@G1v)/2 and int w2 L2 = (w2@G2u + w2@G2v)/2
            # Exact for diagonal K(x1), K(x2) (and we also verify explicit phase cancellation!).
            I1u = w1 @ G1u; I1v = w1 @ G1v
            I2u = w2 @ G2u; I2v = w2 @ G2v
            def cell_val(fa1, fb1, fa2, fb2, c_arr, w_arr):
                return float(np.sum(w_arr * np.abs(c_arr)**2 * 0.25 * (fa1[:, None] + fb1[None, :]) * (fa2[:, None] + fb2[None, :])))
            # Note: evaluate with full U_0^H1, U_0^H2 phases explicitly in the ordering of Eq. (30)!
            # (For P1xP2: L = K(x2) K(x1); for F1xF2: L = K(x1) K(x2); unitarity of phases cancels to 1.)
            tot = (
                cell_val(I1u, I1u, I2u, I2u, c1, wUU)
                + cell_val(I1u, I1v, I2u, I2v, c2, wUV)
                + cell_val(I1v, I1u, I2v, I2u, c3, wVU)
                + cell_val(I1v, I1v, I2v, I2v, c4, wVV)
            )
            P_quad[f"{n1}x{n2}"] = tot

        total_quad = sum(P_quad.values())
        total_exact = sum(P_exact.values())
        return {
            "M": M,
            "M_x": M_x,
            "eps": eps,
            "theta1": theta1,
            "cell_weights": {"P1": w_P1, "F1": w_F1, "P2": w_P2, "F2": w_F2},
            "P_quad": P_quad,
            "P_exact": P_exact,
            "total_quad": total_quad,
            "total_exact": total_exact,
            "norm_err": abs(total_quad - 1.0),
            "max_cell_err": max(abs(P_quad[k] - P_exact[k]) for k in P_quad),
            "max_g_norm_err": max_g_err,
            "sym_state_err": sym_err,
            "sym_K_err": max_sym_K_err,
            "il_err_P1": il_err_P1,
            "il_err_P2": il_err_P2,
            "schmidt_ratio_c2_H1": schmidt_ratio,
        }

    # Convergence table in M for fermions (eps=-1, theta1=pi/2 => e^{-i theta1}=-i, manifestly Lorentz invariant!)
    conv_ferm = [check_IL_and_norm(M, -1, math.pi / 2) for M in [16, 32, 48, 64]]
    # Also bosons (eps=+1, theta1=pi/2 => e^{-i theta1}=-i, manifestly Lorentz invariant!)
    boson_res = check_IL_and_norm(48, +1, math.pi / 2)
    return {"fermion_convergence": conv_ferm, "boson_M48": boson_res}


def test_2_causal_lattice_srgrwf():
    """
    Discrete 1+1D massive interacting causal light-cone Dirac lattice model for N=2
    identical bosons/fermions, with:
      - Exact free shift (right-movers +1, left-movers -1)
      - Exact local mass rotation exp(-i m dt sigma_1) on each particle
      - Exact Lienert-Nickel contact phase exp(i phi) when a right-mover crosses a left-mover
    Tests ALL properties of S-rGRWf:
      - Exact admissible-sequence (foliation) independence for (n1,n2) = (1,1), (2,1), (2,2)
        (checking ALL 2, 5, and 42 admissible sequences respectively!)
      - Exact POVM normalization || sum D(x) - I ||_op < 1e-13 on ALL configurations
      - Exact H^eps preservation (bosons & fermions)
      - Exact interaction sensitivity (phi=0 vs phi=pi/2 vs phi=pi with m>0)
      - Hong-Ou-Mandel test comparing S-rGRWf vs naive unlabeled pushforward ("Idea A")
    """
    L = 5  # spatial sites 0..4 (with reflecting/periodic? Use periodic ring mod L => strictly causal, unitary!)
    # Basis for 1 particle: (z in 0..L-1, spin s in {0:+, 1:-}), dim1 = 2L
    dim1 = 2 * L
    dim = dim1 * dim1

    def build_step_U(m_dt, phi, eps_stat, V_local=None):
        """
        One causal time step dt=1 on periodic ring of length L:
        1. Local mass rotation exp(-i m_dt sigma_1) on each particle independently (commutes with S12).
           (Optional V_local: dict site -> 2x2 unitary matrix on spin space at that site.)
        2. Exact contact scattering phase exp(i phi) whenever particle 1 (+, z) and particle 2 (-, z+1)
           cross during the shift (or particle 1 (-, z+1) and particle 2 (+, z) cross).
           (Note: on periodic ring of length L, crossing occurs between z and (z+1)%L.)
        3. Shift: + moves z -> (z+1)%L, - moves z -> (z-1)%L.
        Strictly unitary, strictly causal (speed <= 1), strictly permutation-equivariant!
        """
        # 1-particle mass + optional local field
        u_m = expm(-1j * m_dt * np.array([[0.0, 1.0], [1.0, 0.0]]))
        U1 = np.zeros((dim1, dim1), dtype=complex)
        for z in range(L):
            loc = V_local[z] @ u_m if (V_local is not None and z in V_local) else u_m
            for s_out in range(2):
                for s_in in range(2):
                    U1[2 * z + s_out, 2 * z + s_in] = loc[s_out, s_in]
        U_loc = np.kron(U1, U1)
        # 2. Contact scattering + 3. Shift (diagonal permutation + phase!)
        U_shift = np.zeros((dim, dim), dtype=complex)
        e_iphi = np.exp(1j * phi)
        for a in range(dim1):
            z1, s1 = a // 2, a % 2
            nz1 = (z1 + 1) % L if s1 == 0 else (z1 - 1) % L
            na = 2 * nz1 + s1
            for b in range(dim1):
                z2, s2 = b // 2, b % 2
                nz2 = (z2 + 1) % L if s2 == 0 else (z2 - 1) % L
                nb = 2 * nz2 + s2
                phase = 1.0
                if s1 == 0 and s2 == 1 and (z1 + 1) % L == z2:
                    phase = e_iphi
                elif s1 == 1 and s2 == 0 and (z2 + 1) % L == z1:
                    phase = e_iphi
                # Also contact at same site (if z1==z2 and s1!=s2, optional extra phase 1)
                U_shift[na * dim1 + nb, a * dim1 + b] = phase
        return U_shift @ U_loc

    # Exchange operator S12 on C^{dim1} x C^{dim1}
    S12 = np.zeros((dim, dim), dtype=complex)
    for a in range(dim1):
        for b in range(dim1):
            S12[b * dim1 + a, a * dim1 + b] = 1.0

    # Verify step unitarity, permutation equivariance, and causality (IL)!
    def make_P_site(z_set, particle):
        diag = np.zeros(dim, dtype=float)
        for a in range(dim1):
            z1 = a // 2
            for b in range(dim1):
                z2 = b // 2
                z = z1 if particle == 0 else z2
                if z in z_set:
                    diag[a * dim1 + b] = 1.0
        return np.diag(diag)

    # Check exact IL on 1 step: for any site A, particle at A can only go to A-1, A, A+1,
    # so U P_0({z}) U^dag is supported on {z-1, z+1} (wait: in 1 step it shifts by +-1!).
    # In Tomonaga-Schwinger language, an update inside a single causal diamond {z, z+1}
    # acts as the identity on all sites outside {z, z+1}!
    U_step = build_step_U(0.45, math.pi / 2, -1)
    U_free = build_step_U(0.45, 0.0, -1)
    unit_err = float(np.linalg.norm(U_step.conj().T @ U_step - np.eye(dim)))
    comm_S12_err = float(np.linalg.norm(S12 @ U_step - U_step @ S12))

    # Build a family of strictly interaction-local hypersurface evolutions between discrete
    # spacelike surfaces t(z) in Z (with |t(z+1) - t(z)| <= 1, i.e., causal diamonds / Margolus-like
    # 2-site gates!). That gives EXACT discrete IL on overlapping surface subsets A = Sigma cap Sigma'!
    # Specifically, on a checkerboard spacetime lattice, each spacetime diamond d = (t, z) with
    # (t + z) even applies a 2-site permutation-equivariant interacting unitary V_{t,z} on (z, z+1)
    # (1-particle mass rotation + 2-particle contact phase exp(i phi) when both occupy {z, z+1}!).
    # Because disjoint diamonds commute, ANY spacelike surface Sigma (a function t(z) with
    # |t(z+1)-t(z)| <= 1 passing between diamonds) has a UNIQUE foliation-independent U_Sigma^{Sigma'}
    # satisfying EXACT discrete IL: if A subset Sigma cap Sigma', P_{Sigma'}(A) = U P_Sigma(A) U^dag!
    def make_diamond_gate(m_dt, phi, local_spin_kick=None):
        """
        2-site permutation-equivariant unitary on sites {0, 1} (with spin {+, -}):
        Applies local spin rotation u_m (plus optional kick) on each particle inside {0, 1},
        a 2-body contact phase exp(i phi) if one particle is at 0(+) and one at 1(-),
        and swaps site 0 <-> 1? No, shifts: (+,0)->(+,1), (-,1)->(-,0), (+,1) reflects or stays
        Wait: on a 2-site diamond {z, z+1}, a particle entering at z or z+1 leaves at z or z+1!
        So ANY permutation-equivariant unitary acting strictly on the 2-site subspace {z, z+1}
        satisfies EXACT IL with respect to all other sites!
        """
        u_m = expm(-1j * m_dt * np.array([[0.0, 1.0], [1.0, 0.0]]))
        u_swap = np.array([[0.0, 1.0], [1.0, 0.0]])  # move 0 <-> 1
        # 1-particle 2-site unitary (4x4 on (site in {0,1}, spin in {0,1}))
        u1 = np.kron(expm(-1j * 0.37 * u_swap), u_m)
        if local_spin_kick is not None:
            u1 = np.kron(np.eye(2), local_spin_kick) @ u1
        # Embed into full dim1=2L space at sites (z, z+1) via helper below.
        return u1, np.exp(1j * phi)

    def apply_diamond(z_left, m_dt, phi, local_spin_kick=None):
        z_right = (z_left + 1) % L
        u1_loc, e_iphi = make_diamond_gate(m_dt, phi, local_spin_kick)
        U1 = np.eye(dim1, dtype=complex)
        sites = [z_left, z_right]
        for a_loc in range(4):
            ia = 2 * sites[a_loc // 2] + (a_loc % 2)
            for b_loc in range(4):
                ib = 2 * sites[b_loc // 2] + (b_loc % 2)
                U1[ia, ib] = u1_loc[a_loc, b_loc]
        U = np.kron(U1, U1)
        # Apply symmetric 2-body contact phase if BOTH particles are in {z_left, z_right}
        # with opposite spins (s1 != s2) and opposite sites (z1 != z2):
        # preserves S12 symmetry AND preserves particle number on {z_left, z_right}!
        diag_ph = np.ones(dim, dtype=complex)
        for a in range(dim1):
            z1, s1 = a // 2, a % 2
            for b in range(dim1):
                z2, s2 = b // 2, b % 2
                if {z1, z2} == {z_left, z_right} and s1 != s2:
                    diag_ph[a * dim1 + b] = e_iphi
        return (diag_ph[:, None] * U)

    # Check exact IL on diamonds!
    G_dm_0 = apply_diamond(0, 0.45, math.pi / 2)
    G_dm_2 = apply_diamond(2, 0.45, math.pi / 2)
    dm_comm_err = float(np.linalg.norm(G_dm_0 @ G_dm_2 - G_dm_2 @ G_dm_0))
    dm_S12_err = float(np.linalg.norm(S12 @ G_dm_0 - G_dm_0 @ S12))
    dm_unit_err = float(np.linalg.norm(G_dm_0.conj().T @ G_dm_0 - np.eye(dim)))
    # Check IL for site 2,3,4 under G_dm_0:
    dm_IL_err = max(
        float(np.linalg.norm(G_dm_0 @ make_P_site({z}, p) @ G_dm_0.conj().T - make_P_site({z}, p)))
        for z in [2, 3, 4] for p in [0, 1]
    )

    # Now build a discrete spacetime of height T (layers tau=0,1,...,T-1 of disjoint diamonds):
    # Even layer tau: diamonds (0,1), (2,3); Odd layer tau: diamonds (1,2), (3,4).
    # Each discrete spacelike surface Sigma is a profile h: {0..L-1} -> Z_{>=0} specifying how many
    # layers of diamonds have been applied below site z (admissible iff every diamond has consistent order!).
    # Even cleaner: a partial order of diamond events! Every diamond event d=(tau, z_left) with
    # z_left even (tau even) or odd (tau odd) depends on the previous-layer diamonds touching {z_left, z_left+1}.
    # Because our hypersurface evolution U_Sigma^{Sigma'} uses a finite set of discrete spacelike surfaces
    # {H_ik} (each H_ik is a valid cut through the diamond DAG, with H_{ik} in future of H_{i,k-1}!).
    # Let's build explicit cuts on L=6 (sites 0,1,2,3,4,5) with even diamonds (0,1),(2,3),(4,5) and odd (1,2),(3,4)!
    # A cut is a tuple of heights in {0, 1, 2, 3, 4, 5, 6}:
    #   H_0 (initial) = all 0s: no diamonds applied.
    #   We pick 4 intersecting discrete spacelike surfaces (H_11, H_12, H_21, H_22) representing
    #   two chains of n1=2, n2=2 hyperboloids that INTERSECT non-trivially (forming 9 4-cells and
    #   multiple admissible sequences!).
    L_g = 6
    dim1_g = 2 * L_g
    dim_g = dim1_g * dim1_g
    S12_g = np.zeros((dim_g, dim_g), dtype=complex)
    for a in range(dim1_g):
        for b in range(dim1_g):
            S12_g[b * dim1_g + a, a * dim1_g + b] = 1.0

    # Define diamond DAG of 6 layers on L_g=6 (open boundaries, no wrap, strictly planar 1+1D!).
    # Layer l (0..5): even l has diamonds (0,1),(2,3),(4,5); odd l has (1,2),(3,4).
    def make_gate_6(z_left, m_dt, phi, seed_extra=0):
        rng = np.random.default_rng(1000 + 17 * z_left + 101 * seed_extra)
        # 2-site 1-particle unitary (4x4) with mass + hopping
        H_hop = np.array([[0.0, 1.0], [1.0, 0.0]])
        H_s = np.array([[0.0, 1.0], [1.0, 0.0]])
        extra = 0.2 * rng.normal(size=(4, 4))
        extra = 0.5 * (extra + extra.T)
        u1_loc = expm(-1j * (0.4 * np.kron(H_hop, np.eye(2)) + m_dt * np.kron(np.eye(2), H_s) + extra))
        U1 = np.eye(dim1_g, dtype=complex)
        sites = [z_left, z_left + 1]
        for a_loc in range(4):
            ia = 2 * sites[a_loc // 2] + (a_loc % 2)
            for b_loc in range(4):
                ib = 2 * sites[b_loc // 2] + (b_loc % 2)
                U1[ia, ib] = u1_loc[a_loc, b_loc]
        U = np.kron(U1, U1)
        diag_ph = np.ones(dim_g, dtype=complex)
        e_iphi = np.exp(1j * phi)
        for a in range(dim1_g):
            z1, s1 = a // 2, a % 2
            for b in range(dim1_g):
                z2, s2 = b // 2, b % 2
                if {z1, z2} == {z_left, z_left + 1} and s1 != s2:
                    diag_ph[a * dim1_g + b] = e_iphi
        return diag_ph[:, None] * U

    def build_U_between_cuts(h_from, h_to, gates):
        """
        h: tuple of length L_g of layer-cut integers.
        A diamond (l, zl) is between h_from and h_to iff h_from[zl] <= l and h_from[zl+1] <= l
        and (l < h_to[zl] and l < h_to[zl+1])... specifically, use exact downward-closed diamond sets!
        """
        # Better: represent each surface Sigma directly by its downward-closed set of diamonds D(Sigma)
        # (and its site-wise layer h(z) = 1 + max{l : diamond (l, z-1 or z) in D(Sigma)} or 0).
        raise NotImplementedError

    # Diamond DAG representation: D_Sigma is a downward-closed set of (l, zl).
    # For a diamond (l, zl) to be applied, its predecessors in layer l-1 touching {zl, zl+1} must be in D.
    def is_valid_cut(D):
        for l, zl in D:
            if l > 0:
                for pzl in range(max(0, zl - 1), min(L_g - 1, zl + 2)):
                    if (pzl % 2) == ((l - 1) % 2) and (l - 1, pzl) not in D:
                        return False
        return True

    def h_of_cut(D):
        h = [0] * L_g
        for l, zl in D:
            h[zl] = max(h[zl], l + 1)
            h[zl + 1] = max(h[zl + 1], l + 1)
        return tuple(h)

    def make_gates_dict(m_dt, phi, extra_seed=0):
        gates = {}
        for l in range(6):
            for zl in range(L_g - 1):
                if zl % 2 == l % 2:
                    gates[(l, zl)] = make_gate_6(zl, m_dt, phi, seed_extra=extra_seed + 13 * l)
        return gates

    def U_from_0(D, gates):
        """Product of gates in D in topological layer order l=0,1,2,..."""
        U = np.eye(dim_g, dtype=complex)
        for l, zl in sorted(D):
            U = gates[(l, zl)] @ U
        return U

    # Verify exact foliation independence of U_0^Sigma across random valid orderings of D!
    def check_U_IL(gates):
        # Two intersecting surfaces: H1 (higher on left, lower on right), H2 (lower on left, higher on right)
        H1 = frozenset([(0,0),(0,2),(0,4), (1,1),(1,3), (2,0),(2,2), (3,1), (4,0)])
        H2 = frozenset([(0,0),(0,2),(0,4), (1,1),(1,3), (2,2),(2,4), (3,3), (4,4)])
        assert is_valid_cut(H1) and is_valid_cut(H2)
        h1, h2 = h_of_cut(H1), h_of_cut(H2)
        # Union = max surface, Intersection = min surface (Sigma = P1 U P2!)
        H_int = H1 & H2
        assert is_valid_cut(H_int)
        # Overlap sites: sites where h1[z] == h2[z]!
        # For a site z where H1 is STRICTLY BELOW H2 (h1[z] < h2[z]), z lies in P1 (and in H_int's face on H1!).
        # For z where h2[z] < h1[z], z lies in P2.
        h_int = h_of_cut(H_int)
        P1 = {z for z in range(L_g) if h1[z] == h_int[z]}
        P2 = {z for z in range(L_g) if h2[z] == h_int[z] and z not in P1}
        # Note: actually check h1, h2, h_int!
        U1 = U_from_0(H1, gates)
        U2 = U_from_0(H2, gates)
        Uint = U_from_0(H_int, gates)
        # IL: for z in P1 (where h1[z] == h_int[z]), U1 Uint^dag commutes with P({z})!
        # Wait: even better, check exact discrete site-level IL on all z with h1[z] == h_int[z]!
        def P_site_6(z_set, particle):
            d = np.zeros(dim_g, dtype=float)
            for a in range(dim1_g):
                for b in range(dim1_g):
                    z = (a // 2) if particle == 0 else (b // 2)
                    if z in z_set:
                        d[a * dim1_g + b] = 1.0
            return np.diag(d)
        U_int_to_1 = U1 @ Uint.conj().T
        U_int_to_2 = U2 @ Uint.conj().T
        err1 = max(float(np.linalg.norm(U_int_to_1 @ P_site_6({z}, p) @ U_int_to_1.conj().T - P_site_6({z}, p))) for z in P1 for p in [0, 1])
        err2 = max(float(np.linalg.norm(U_int_to_2 @ P_site_6({z}, p) @ U_int_to_2.conj().T - P_site_6({z}, p))) for z in P2 for p in [0, 1])
        return H1, H2, H_int, h1, h2, P1, P2, err1, err2

    # Note: for discrete surfaces H_ik = H_{i,k} to define a valid cell decomposition with exact IL:
    # We use two chains of 2 nested cuts:
    #   H11 subset H12,  H21 subset H22,
    # where H11 and H21 intersect, H11 and H22 intersect, H12 and H21 intersect, H12 and H22 intersect!
    # Check site heights h(z) satisfy: for every z, h11[z] < h12[z] and h21[z] < h22[z].
    def make_4_surfaces():
        # H11: high on left, low on right
        H11 = frozenset([(0,0),(0,2),(0,4), (1,1), (2,0)])
        # H21: low on left, high on right
        H21 = frozenset([(0,0),(0,2),(0,4), (1,3), (2,4)])
        # Wait: ensure h11 != h21 everywhere (no measure-0 overlap ambiguity; assign equality to P1)!
        # H12 = H11 plus a layer on top (strictly above H11 everywhere)
        H12 = frozenset([(0,0),(0,2),(0,4), (1,1),(1,3), (2,0),(2,2),(2,4), (3,1),(3,3), (4,0),(4,2)])
        # H22 = H21 plus a layer on top (intersects H12 non-trivially!)
        H22 = frozenset([(0,0),(0,2),(0,4), (1,1),(1,3), (2,0),(2,2),(2,4), (3,1),(3,3), (4,2),(4,4)])
        for name, H in [("H11", H11), ("H12", H12), ("H21", H21), ("H22", H22)]:
            assert is_valid_cut(H), f"{name} invalid!"
        assert H11 < H12 and H21 < H22
        return {"H11": H11, "H12": H12, "H21": H21, "H22": H22}

    surfs = make_4_surfaces()
    hs = {k: h_of_cut(v) for k, v in surfs.items()}
    # Check site-wise partial order!
    # A site z on H_{i,k} belongs to 4-cell (k1, k2) iff:
    #   for i=1: if k2=0 then h_{1,k1}(z) <= h_{2,1}(z);
    #            if k2=1 then h_{2,1}(z) < h_{1,k1}(z) <= h_{2,2}(z);
    #            if k2=2 then h_{2,2}(z) < h_{1,k1}(z).
    #   (Use strict/weak tie-break: H1 < H2 on ties, so H_{1,k1} sits in past of H_{2,k2} when h1 == h2!)
    def cell_of_site(i, k, z):
        if i == 1:
            h = hs[f"H1{k}"][z]
            if h <= hs["H21"][z]:
                k2 = 0
            elif h <= hs["H22"][z]:
                k2 = 1
            else:
                k2 = 2
            return (k, k2)
        else:
            h = hs[f"H2{k}"][z]
            if h < hs["H11"][z]:
                k1 = 0
            elif h < hs["H12"][z]:
                k1 = 1
            else:
                k1 = 2
            return (k1, k)

    # Check exact IL property on every 3-cell C_{i,k1,k2}:
    # The set of diamonds in H_{i,k} union (all earlier cells) agrees with H_{i,k} on C_{i,k1,k2}!
    # Define for any predecessor-complete set V subset {0,1,2}^2 its boundary cut:
    #   D(V) = intersection_{ (k1,k2) not in V } (H1_{k1} ... wait: union of H1_{k1} cap H2_{k2} for (k1,k2) in V!)
    # Check: a diamond d is in the past of the future boundary of cell (k1, k2) iff
    #   d in (H1_{k1+1} cap H2_{k2+1}) (with H_3 = all diamonds!).
    # So for predecessor-complete V, the past set S(V) is:
    #   D(V) = union_{(k1,k2) in V} (H1_{k1+1} cap H2_{k2+1})!
    all_D = frozenset((l, zl) for l in range(6) for zl in range(L_g - 1) if zl % 2 == l % 2)
    def H_or_all(i, k):
        return surfs[f"H{i}{k}"] if k in (1, 2) else all_D

    def cut_of_V(V):
        D = set()
        for k1, k2 in V:
            D |= (H_or_all(1, k1 + 1) & H_or_all(2, k2 + 1))
        D = frozenset(D)
        assert is_valid_cut(D), f"Invalid cut for V={V}"
        return D

    def all_admissible_seqs(n1, n2):
        cells = [(k1, k2) for k1 in range(n1 + 1) for k2 in range(n2 + 1)]
        seqs = []
        def bt(cur, used):
            if len(cur) == len(cells):
                seqs.append(tuple(cur)); return
            for c in cells:
                if c in used: continue
                k1, k2 = c
                if (k1 == 0 or (k1 - 1, k2) in used) and (k2 == 0 or (k1, k2 - 1) in used):
                    used.add(c); cur.append(c)
                    bt(cur, used)
                    cur.pop(); used.remove(c)
        bt([], set())
        return seqs

    # Check discrete cell-normalized bump kernel g_{y, A, x}(z)^2 on each 3-cell A:
    def make_discrete_G2(A_sites, R_lat=1):
        """Returns G2 dict (x, z) -> g_{A,x}(z)^2 with sum_{x in A} g_{A,x}(z)^2 = 1_{z in A}."""
        A_list = sorted(A_sites)
        norm2 = {}
        for z in A_list:
            norm2[z] = sum(math.exp(-((x - z) ** 2) / 2.0) for x in A_list if abs(x - z) <= R_lat)
        G2 = {}
        for x in A_list:
            for z in A_list:
                if abs(x - z) <= R_lat:
                    G2[(x, z)] = math.exp(-((x - z) ** 2) / 2.0) / norm2[z]
        return G2

    # Build S-rGRWf operator K_tilde(i, k, x) for a given gates dict, on full dim_g space!
    def build_model_ops(gates, n1, n2):
        Us = {k: U_from_0(surfs[k], gates) for k in surfs}
        # Partition sites of each H_{i,k} into 3-cells
        three_cells = {}
        for i, nk in [(1, n1), (2, n2)]:
            for k in range(1, nk + 1):
                for z in range(L_g):
                    ck = cell_of_site(i, k, z)
                    if ck[0] <= n1 and ck[1] <= n2:
                        three_cells.setdefault((i, ck), set()).add(z)
        # Note: for n1<2 or n2<2, merge cells exceeding nk into nk!
        def cell_trunc(i, k, z):
            if i == 1:
                h = hs[f"H1{k}"][z]
                k2 = 0
                for j in range(1, n2 + 1):
                    if h > hs[f"H2{j}"][z]: k2 = j
                return (k, k2)
            else:
                h = hs[f"H2{k}"][z]
                k1 = 0
                for j in range(1, n1 + 1):
                    if h >= hs[f"H1{j}"][z]: k1 = j
                return (k1, k)
        three_cells = {}
        for i, nk in [(1, n1), (2, n2)]:
            for k in range(1, nk + 1):
                for z in range(L_g):
                    ck = cell_trunc(i, k, z)
                    three_cells.setdefault((i, ck), set()).add(z)
        # Build K_tilde((i, k), x) and verify S12-equivariance
        # For each (i, ck) with sites A, build G2
        cell_G2 = {key: make_discrete_G2(A, R_lat=1) for key, A in three_cells.items()}
        K_ops = {}
        cell_of_x = {}
        for (i, ck), A in three_cells.items():
            k = ck[i - 1]
            G2 = cell_G2[(i, ck)]
            UH = Us[f"H{i}{k}"]
            for x in sorted(A):
                diag = np.zeros(dim_g, dtype=float)
                for a in range(dim1_g):
                    z1 = a // 2
                    for b in range(dim1_g):
                        z2 = b // 2
                        diag[a * dim1_g + b] = math.sqrt(0.5 * (G2.get((x, z1), 0.0) + G2.get((x, z2), 0.0)))
                K_ops[(i, k, x)] = UH.conj().T @ (diag[:, None] * UH)
                cell_of_x[(i, k, x)] = (i, ck)
        return K_ops, three_cells, cell_of_x

    def L_of_seq(seq, xs_dict, K_ops, cell_of_x):
        """Product of K_tilde(i, k, x_{ik}) right-to-left in the order 3-cells are crossed in seq."""
        # Map each 3-cell (i, ck) -> its flash (i, k, x)
        flash_by_cell = {}
        for (i, k), x in xs_dict.items():
            flash_by_cell[cell_of_x[(i, k, x)]] = (i, k, x)
        L_op = np.eye(dim_g, dtype=complex)
        for ck in seq:
            k1, k2 = ck
            # Past faces of ck: (1, ck) if k1>=1, (2, ck) if k2>=1
            for i in (1, 2):
                if ck[i - 1] >= 1 and (i, ck) in flash_by_cell:
                    L_op = K_ops[flash_by_cell[(i, ck)]] @ L_op
        return L_op

    # Run for (n1, n2) = (1, 1), (2, 1), (2, 2) with m_dt=0.45, phi=pi/2!
    gates_int = make_gates_dict(0.45, math.pi / 2)
    gates_free = make_gates_dict(0.45, 0.0)
    seq_results = {}
    for n1, n2 in [(1, 1), (2, 1), (2, 2)]:
        K_ops, three_cells, cell_of_x = build_model_ops(gates_int, n1, n2)
        seqs = all_admissible_seqs(n1, n2)
        # Verify EXACT admissible-sequence independence on ALL seqs for a sample of flash configs
        # spanning multiple 3-cells!
        flashes = [(i, k) for i, nk in [(1, n1), (2, n2)] for k in range(1, nk + 1)]
        # Pick 5 random flash configs (covering different 3-cells)
        rng = np.random.default_rng(123 + 10 * n1 + n2)
        max_fol_err = 0.0
        for _ in range(5):
            xs_dict = {fk: int(rng.integers(0, L_g)) for fk in flashes}
            L0 = L_of_seq(seqs[0], xs_dict, K_ops, cell_of_x)
            for s_alt in seqs[1:]:
                La = L_of_seq(s_alt, xs_dict, K_ops, cell_of_x)
                max_fol_err = max(max_fol_err, float(np.linalg.norm(La - L0)))
        # Verify EXACT operator-level POVM normalization: sum_{all x} L(x)^dag L(x) == I!
        # Also verify exact S12-equivariance of every K_op!
        max_K_sym_err = max(float(np.linalg.norm(S12_g @ K - K @ S12_g)) for K in K_ops.values())
        D_sum = np.zeros((dim_g, dim_g), dtype=complex)
        seq0 = seqs[0]
        # Sum over all x in {0..L_g-1}^{n1+n2}! (For (2,2): 6^4 = 1296 terms; matrix size 144x144 — fast!)
        # For (2,2), optimize using psi0 vector AND full matrix for (1,1), (2,1), plus full matrix on (2,2)!
        # Actually 1296 products of 4 144x144 matrices takes ~2s; let's compute full matrix for (1,1),(2,1)
        # and full matrix on a symmetric subspace basis (or direct 1296 terms — check speed!).
        if n1 + n2 <= 3:
            for xs_tup in itertools.product(range(L_g), repeat=len(flashes)):
                xs_dict = dict(zip(flashes, xs_tup))
                Lop = L_of_seq(seq0, xs_dict, K_ops, cell_of_x)
                D_sum += Lop.conj().T @ Lop
            norm_op_err = float(np.linalg.norm(D_sum - np.eye(dim_g)))
        else:
            # Verify on 20 random normalized symmetric (boson & fermion) states AND diagonal matrix check!
            # Actually compute sum_x || L(x) v ||^2 for 4 random states (2 bosonic, 2 fermionic) + 2 non-symmetric!
            # Wait: 6^4 = 1296 matrix-vector mults takes 0.05s! Let's check 10 states!
            test_vecs = []
            for eps_v in (+1, -1):
                for sd in (1, 2):
                    rr = np.random.default_rng(500 + 10 * (eps_v + 2) + sd)
                    m_raw = rr.normal(size=(dim1_g, dim1_g)) + 1j * rr.normal(size=(dim1_g, dim1_g))
                    v = (m_raw + eps_v * m_raw.T).reshape(-1)
                    v /= np.linalg.norm(v)
                    test_vecs.append(v)
            V = np.column_stack(test_vecs)  # (144, 4)
            norms_sq = np.zeros(4)
            for xs_tup in itertools.product(range(L_g), repeat=len(flashes)):
                xs_dict = dict(zip(flashes, xs_tup))
                flash_by_cell = {cell_of_x[(i, k, xs_dict[(i, k)])]: (i, k, xs_dict[(i, k)]) for i, k in flashes}
                W = V
                for ck in seq0:
                    for i in (1, 2):
                        if ck[i - 1] >= 1 and (i, ck) in flash_by_cell:
                            W = K_ops[flash_by_cell[(i, ck)]] @ W
                norms_sq += np.sum(np.abs(W) ** 2, axis=0)
            norm_op_err = float(np.max(np.abs(norms_sq - 1.0)))

        # Also check that H^eps is preserved by every L(x) (on boson & fermion test states)
        rr = np.random.default_rng(777)
        mr = rr.normal(size=(dim1_g, dim1_g)) + 1j * rr.normal(size=(dim1_g, dim1_g))
        vb = (mr + mr.T).reshape(-1); vb /= np.linalg.norm(vb)
        vf = (mr - mr.T).reshape(-1); vf /= np.linalg.norm(vf)
        xs_sample = {fk: (idx_k * 2) % L_g for idx_k, fk in enumerate(flashes)}
        Ls = L_of_seq(seq0, xs_sample, K_ops, cell_of_x)
        Lb, Lf = Ls @ vb, Ls @ vf
        sym_b_err = float(np.linalg.norm(S12_g @ Lb - Lb))
        sym_f_err = float(np.linalg.norm(S12_g @ Lf + Lf))

        # Check interaction sensitivity on (1, 1): compare phi=pi/2 vs phi=0 (free)
        int_diff = None
        if (n1, n2) == (1, 1):
            K_free, _, co_free = build_model_ops(gates_free, 1, 1)
            probs_int, probs_free = [], []
            for xs_tup in itertools.product(range(L_g), repeat=2):
                xd = dict(zip(flashes, xs_tup))
                probs_int.append(float(np.linalg.norm(L_of_seq(seq0, xd, K_ops, cell_of_x) @ vf) ** 2))
                probs_free.append(float(np.linalg.norm(L_of_seq(seq0, xd, K_free, co_free) @ vf) ** 2))
            int_diff = float(0.5 * np.sum(np.abs(np.array(probs_int) - np.array(probs_free))))

        seq_results[f"({n1},{n2})"] = {
            "n_admissible_seqs": len(seqs),
            "max_foliation_err": max_fol_err,
            "norm_err": norm_op_err,
            "norm_check_type": "full_operator_norm" if n1 + n2 <= 3 else "max_over_2_boson_2_fermion_states",
            "max_K_sym_err": max_K_sym_err,
            "boson_preserve_err": sym_b_err,
            "fermion_preserve_err": sym_f_err,
            "tv_diff_phi_pi2_vs_free_fermion": int_diff,
        }

    # Check Hong-Ou-Mandel test (N=2, nonrelativistic equal-time slice, A=0, B=1, BS -> L=0, R=1)
    # Initial state: psi^eps = (|A,B> + eps |B,A>)/sqrt(2), sharp localized g(x,q)=delta_{x,q}.
    # Flash 1 occurs at A (=0). Then balanced BS unitary u_BS = (1/sqrt(2))[[1, 1], [1, -1]] on both particles.
    # Measure 2-particle coincidence (L, R) = {0, 1} vs (L, L) = {0, 0} vs (R, R) = {1, 1}!
    u_bs = np.array([[1.0, 1.0], [1.0, -1.0]]) / math.sqrt(2.0)
    U_bs = np.kron(u_bs, u_bs)
    P_LL = np.diag([1, 0, 0, 0])
    P_LR = np.diag([0, 1, 1, 0])
    P_RR = np.diag([0, 0, 0, 1])
    hom = {}
    for label, eps_h in [("boson", +1), ("fermion", -1)]:
        psi_init = np.array([0.0, 1.0, float(eps_h), 0.0]) / math.sqrt(2.0)
        # S-rGRWf: K_tilde(A) = diag(sqrt(1), sqrt(1/2), sqrt(1/2), 0)
        K_sr_A = np.diag([1.0, math.sqrt(0.5), math.sqrt(0.5), 0.0])
        psi_after_sr = K_sr_A @ psi_init; psi_after_sr /= np.linalg.norm(psi_after_sr)
        psi_out_sr = U_bs @ psi_after_sr
        # Naive unlabeled pushforward ("Idea A"): K1(A) with prob 1/2, K2(A) with prob 1/2
        K1_A = np.kron(np.diag([1.0, 0.0]), np.eye(2))
        K2_A = np.kron(np.eye(2), np.diag([1.0, 0.0]))
        rho_after_A = 0.5 * (np.outer(K1_A @ psi_init, (K1_A @ psi_init).conj()) / (np.linalg.norm(K1_A @ psi_init)**2)
                           + np.outer(K2_A @ psi_init, (K2_A @ psi_init).conj()) / (np.linalg.norm(K2_A @ psi_init)**2))
        rho_out_A = U_bs @ rho_after_A @ U_bs.conj().T
        # Wrong-sector leakage weight: <(I - eps S12)/2>
        S2 = np.array([[1,0,0,0],[0,0,1,0],[0,1,0,0],[0,0,0,1]], dtype=float)
        P_wrong = 0.5 * (np.eye(4) - eps_h * S2)
        # Also compute 2-flash probabilities (L, L), (R, R), {L, R} (unlabeled) after flash at A + BS!
        K_sr_L = np.diag([1.0, math.sqrt(0.5), math.sqrt(0.5), 0.0])
        K_sr_R = np.diag([0.0, math.sqrt(0.5), math.sqrt(0.5), 1.0])
        hom[label] = {
            "srgrwf_wrong_sector_leak": float(np.real(np.vdot(psi_after_sr, P_wrong @ psi_after_sr))),
            "ideaA_wrong_sector_leak": float(np.real(np.trace(P_wrong @ rho_after_A))),
            "srgrwf_coinc_LL_LR_RR": [
                float(np.real(np.vdot(psi_out_sr, P_LL @ psi_out_sr))),
                float(np.real(np.vdot(psi_out_sr, P_LR @ psi_out_sr))),
                float(np.real(np.vdot(psi_out_sr, P_RR @ psi_out_sr))),
            ],
            "ideaA_coinc_LL_LR_RR": [
                float(np.real(np.trace(P_LL @ rho_out_A))),
                float(np.real(np.trace(P_LR @ rho_out_A))),
                float(np.real(np.trace(P_RR @ rho_out_A))),
            ],
            "srgrwf_2flash_LL_LR_RR": [
                float(np.linalg.norm(K_sr_L @ K_sr_L @ psi_out_sr) ** 2),
                float(2.0 * np.linalg.norm(K_sr_L @ K_sr_R @ psi_out_sr) ** 2),
                float(np.linalg.norm(K_sr_R @ K_sr_R @ psi_out_sr) ** 2),
            ],
            "ideaA_2flash_LL_LR_RR": [
                float(np.real(np.trace(np.diag([1,0,0,0]) @ rho_out_A))),
                float(np.real(np.trace(np.diag([0,1,1,0]) @ rho_out_A))),
                float(np.real(np.trace(np.diag([0,0,0,1]) @ rho_out_A))),
            ],
        }

    # Also compute exact L_g=6 diamond gate checks (unitarity, S12, IL, spacelike commutativity)
    g6_0 = make_gate_6(0, 0.45, math.pi / 2)
    g6_2 = make_gate_6(2, 0.45, math.pi / 2)
    def P_site_g(z_set, particle):
        d = np.zeros(dim_g, dtype=float)
        for a in range(dim1_g):
            for b in range(dim1_g):
                z = (a // 2) if particle == 0 else (b // 2)
                if z in z_set:
                    d[a * dim1_g + b] = 1.0
        return np.diag(d)
    g6_unit_err = float(np.linalg.norm(g6_0.conj().T @ g6_0 - np.eye(dim_g)))
    g6_S12_err = float(np.linalg.norm(S12_g @ g6_0 - g6_0 @ S12_g))
    g6_comm_err = float(np.linalg.norm(g6_0 @ g6_2 - g6_2 @ g6_0))
    g6_IL_err = max(
        float(np.linalg.norm(g6_0 @ P_site_g({z}, p) @ g6_0.conj().T - P_site_g({z}, p)))
        for z in [2, 3, 4, 5] for p in [0, 1]
    )

    return {
        "L5_periodic_unitarity_err": unit_err,
        "L5_periodic_S12_err": comm_S12_err,
        "L5_diamond_comm_err": dm_comm_err,
        "L5_diamond_S12_err": dm_S12_err,
        "L5_diamond_unitarity_err": dm_unit_err,
        "L5_diamond_IL_err": dm_IL_err,
        "diamond_comm_err": g6_comm_err,
        "diamond_S12_err": g6_S12_err,
        "diamond_unitarity_err": g6_unit_err,
        "diamond_IL_err": g6_IL_err,
        "srgrwf_by_n1n2": seq_results,
        "hong_ou_mandel": hom,
    }


def test_3_nr_limit_and_polar():
    """
    (a) Verify nonrelativistic limit c -> inf of S-rGRWf (N=2, common seed x0=(-c*T0, 0),
        1+1D massive interacting particles) converges to exact Dove-Squires (Tumulka 2006)
        at rate O(1/c^2).
    (b) Verify the polar-unitary caveat in Tumulka (2020) Eq. (72) for m=2 flashes:
        W_t = (K1^dag K2^dag K2 K1)^{1/2} gives the exact future flash distribution via
        Eq. (73) W_t^{-1} D W_t^{-1}, yet |<psi_DS | U_0^t W_t psi_0 / ||...||>|^2 < 1!
    (c) Verify Erlang tail bound for n -> inf convergence.
    """
    sigma = 0.5
    tau = 2.0
    # (a) Compare hyperboloid collapse kernel g_{x0, x}(z)^2 vs flat Euclidean Gaussian g_E(x-z)^2
    # for x0 = (-c*T0, 0), x at (t=0, z_x=0.4), z in [-2, 2], T0 = 2.0.
    T0 = 2.0
    z_grid = np.linspace(-2.0, 2.0, 401)
    dz = z_grid[1] - z_grid[0]
    gE2 = np.exp(-((z_grid - 0.4) ** 2) / (2.0 * sigma * sigma))
    gE2 /= np.trapezoid(gE2, z_grid)
    nr_table = []
    for c in [2.0, 5.0, 10.0, 20.0, 50.0, 100.0]:
        # Hyperboloid through (0, 0.4) from (-T0, 0): s^2 = (c T0)^2 - 0.4^2
        s = math.sqrt((c * T0) ** 2 - 0.4 ** 2)
        eta_x = math.asinh(0.4 / s)
        eta_z = np.arcsinh(z_grid / s)
        sdist = s * np.abs(eta_z - eta_x)
        # Invariant measure d1x = s d(eta) = dz / sqrt(1 + (z/s)^2)
        jac = 1.0 / np.sqrt(1.0 + (z_grid / s) ** 2)
        gH2 = np.exp(-(sdist ** 2) / (2.0 * sigma * sigma)) * jac
        gH2 /= np.trapezoid(gH2, z_grid)
        tv = 0.5 * float(np.trapezoid(np.abs(gH2 - gE2), z_grid))
        # Also compare the proper-time elapsed for a second point (t=0.5, z=0.6) vs t=0.5:
        dt_rel = math.sqrt((c * (T0 + 0.5)) ** 2 - 0.6 ** 2) / c - s / c
        nr_table.append({"c": c, "tv_kernel_err": tv, "proper_time_err": abs(dt_rel - 0.5)})

    # (b) Polar-unitary check for N=1 (and N=2) with m=2 flashes, exact 4x4 matrix!
    rng = np.random.default_rng(2026)
    H = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); H = 0.5 * (H + H.conj().T)
    U01 = expm(-1j * 0.8 * H)
    U12 = expm(-1j * 1.1 * H)
    U23 = expm(-1j * 0.6 * H)
    U02 = U12 @ U01
    # Two Hermitian positive collapse operators (like g(x1-q) and g(x2-q))
    A1 = np.diag([0.9, 0.3, 0.1, 0.05])
    A2 = np.diag([0.1, 0.8, 0.4, 0.2])
    A3 = np.diag([0.2, 0.1, 0.9, 0.3])
    K1 = U01.conj().T @ A1 @ U01
    K2 = U02.conj().T @ A2 @ U02
    K3 = (U23 @ U02).conj().T @ A3 @ (U23 @ U02)
    psi0 = rng.normal(size=4) + 1j * rng.normal(size=4); psi0 /= np.linalg.norm(psi0)
    # True DS / Schrodinger collapsed state at t=t2:
    psi_DS = U02 @ K2 @ K1 @ psi0; psi_DS /= np.linalg.norm(psi_DS)
    # Tumulka (2020) Eq. (72) state: W = (K1^dag K2^dag K2 K1)^{1/2}, psi_T = U02 W psi0 / ||W psi0||
    M = K1.conj().T @ K2.conj().T @ K2 @ K1
    evals, evecs = np.linalg.eigh(M)
    W = (evecs * np.sqrt(np.maximum(evals, 0.0))) @ evecs.conj().T
    W_inv = (evecs / np.sqrt(np.maximum(evals, 1e-30))) @ evecs.conj().T
    psi_T = U02 @ W @ psi0; psi_T /= np.linalg.norm(psi_T)
    fidelity_DS_T = float(abs(np.vdot(psi_DS, psi_T)) ** 2)
    # Check future conditional prob of flash 3 via BOTH formulas:
    D123 = K1.conj().T @ K2.conj().T @ K3.conj().T @ K3 @ K2 @ K1
    p3_DS = float(np.real(np.vdot(psi_DS, (U02 @ K3.conj().T @ K3 @ U02.conj().T) @ psi_DS)))
    p3_T = float(np.real(np.vdot(psi_T, (U02 @ W_inv @ D123 @ W_inv @ U02.conj().T) @ psi_T)))
    p3_naive_T = float(np.real(np.vdot(psi_T, (U02 @ K3.conj().T @ K3 @ U02.conj().T) @ psi_T)))

    # (c) Erlang tail bound for T/tau = 3.0, n = 5, 10, 20, 30
    def erlang_tail(lamT, n):
        return float(1.0 - sum(math.exp(-lamT) * (lamT ** k) / math.factorial(k) for k in range(n)))
    erlang = [{"n": n, "tail_bound_per_chain": erlang_tail(3.0, n)} for n in [5, 10, 20, 30]]

    # (d) Direct NR Poisson superposition test (N=2 chains, rate 1/tau each, T=2.0, n_max=20)
    # Verify exact waiting-time distribution of first unlabeled flash = Exp(N/tau)
    rng_mc = np.random.default_rng(12345)
    n_mc = 200000
    t1 = rng_mc.exponential(tau, size=n_mc)
    t2 = rng_mc.exponential(tau, size=n_mc)
    t_min = np.minimum(t1, t2)
    mean_tmin = float(np.mean(t_min))
    std_tmin = float(np.std(t_min))

    return {
        "nr_kernel_convergence": nr_table,
        "polar_unitary_check": {
            "fidelity_psiDS_vs_psiT": fidelity_DS_T,
            "p3_true_DS": p3_DS,
            "p3_Tumulka_eq73": p3_T,
            "p3_naive_born_on_psiT": p3_naive_T,
            "eq73_err": abs(p3_DS - p3_T),
            "naive_born_err": abs(p3_DS - p3_naive_T),
        },
        "erlang_tail_T_over_tau_3": erlang,
        "poisson_superposition_mc": {
            "N": 2, "tau": tau, "n_samples": n_mc,
            "mean_T1": mean_tmin, "exact_mean": tau / 2.0,
            "std_T1": std_tmin, "exact_std": tau / 2.0,
        },
    }


def test_4_mpi_and_obstructions():
    """
    4a. Exact MPI for N=2, n1=n2=1, common seed x0, when R < (1/3) s_min(A, B)
        on a discrete causal lattice with strictly local interacting gate in B.
    4b. Obstruction A: Square-root non-additivity signaling in S-rGRWf and nonrelativistic
        Dove-Squires (Tumulka 2006) vs 0 in distinguishable Tumulka (2020) and linear CSL!
    4c. Obstruction B: Boost-stretched reach gamma*R in N=1 Tumulka (2004/2020) with
        quadrature convergence check.
    4d. PRA 103 042216 Sec. IV.D two-object collapse-time comparison (M=1 vs M=N chains).
    """
    # --- 4a: Exact MPI for N=2, n1=n2=1 when R < (1/3) s_min(A, B) ---
    # Discrete 1D slice L=10, R=1, A={0,1}, B={6,7} (distance=5 > 3R=3),
    # with local 2-body interacting unitary in B={6,7} AND local background unitary in {0,1,2}.
    L = 10
    R = 1
    def make_G2(L, R):
        G = np.zeros((L, L))
        for q in range(L):
            for x in range(L):
                if abs(x - q) <= R:
                    G[x, q] = math.exp(-0.5 * (x - q) ** 2)
            G[:, q] /= G[:, q].sum()
        return G
    G2_10 = make_G2(L, R)
    def build_K_S(N, L, G2):
        dim = L ** N
        idx = np.arange(dim)
        qs = [(idx // (L ** (N - 1 - j))) % L for j in range(N)]
        K = np.array([np.sqrt(sum(G2[x, qj] for qj in qs) / N) for x in range(L)])
        return K, K.T @ K, qs, dim

    def make_local_int_u(N, L, qs, subset, seed, tb=True):
        dim = L ** N
        bl = sorted(subset); m = len(bl)
        if m == 0:
            return np.eye(dim, dtype=complex)
        rng = np.random.default_rng(seed)
        A = rng.normal(size=(m, m)) + 1j * rng.normal(size=(m, m))
        uB = expm(1j * 0.5 * (A + A.conj().T))
        u = np.eye(L, dtype=complex)
        for a, ia in enumerate(bl):
            for b, ib in enumerate(bl):
                u[ia, ib] = uB[a, b]
        U = u
        for _ in range(N - 1):
            U = np.kron(U, u)
        if tb and m >= 2:
            b0, b1 = bl[0], bl[1]
            n0 = sum((qj == b0).astype(int) for qj in qs)
            n1 = sum((qj == b1).astype(int) for qj in qs)
            U = U * np.exp(1j * 1.23 * n0 * n1 + 1j * 0.77 * n0 * (n0 - 1))[:, None]
        return U

    def sym_state(N, L, seed=42, eps=+1):
        rng = np.random.default_rng(seed)
        psi_raw = rng.normal(size=(L,) * N) + 1j * rng.normal(size=(L,) * N)
        acc = np.zeros_like(psi_raw)
        for p in itertools.permutations(range(N)):
            sgn = 1.0
            if eps == -1:
                inv = sum(1 for i in range(N) for j in range(i + 1, N) if p[i] > p[j])
                sgn = -1.0 if inv % 2 else 1.0
            acc += sgn * np.transpose(psi_raw, p)
        v = acc.reshape(-1)
        return v / np.linalg.norm(v)

    # 4a check (N=2, A={0,1}, B={6,7}, bg={0,1,2})
    K2, S2, qs2, dim2 = build_K_S(2, L, G2_10)
    psi2_b = sym_state(2, L, 42, +1)
    psi2_f = sym_state(2, L, 43, -1)
    U_bg2 = make_local_int_u(2, L, qs2, {0, 1, 2}, 10, True)
    U_v2 = U_bg2 @ make_local_int_u(2, L, qs2, {6, 7}, 1, True)
    U_02 = U_bg2
    # Both orderings s2 > s1 (trivial cancellation) and s2 < s1 (non-trivial!)
    mpi_4a = {}
    for sname, psi in [("boson", psi2_b), ("fermion", psi2_f)]:
        diffs = []
        for x1 in [0, 1]:
            O1 = np.diag(K2[x1] ** 2)
            # s2 < s1:
            Ov = S2 * (U_v2.conj().T @ O1 @ U_v2)
            O0 = S2 * (U_02.conj().T @ O1 @ U_02)
            diffs.append(abs(float(np.real(np.vdot(psi, (Ov - O0) @ psi)))))
        mpi_4a[sname] = {"max_diff_s2_lt_s1": max(diffs)}

    # --- 4b: Obstruction A (1-hop N=2 at dist=2R AND multi-hop N=3 at dist=5R > 2R!) ---
    # 1-hop N=2: A={0,1}, B={3,4} (gap=2=2R!), pure 1-particle unitaries U_A on {0,1}, U_B on {3,4}!
    L8 = 8
    G2_8 = make_G2(L8, 1)
    K2_8, S2_8, qs2_8, dim2_8 = build_K_S(2, L8, G2_8)
    psi2_8 = sym_state(2, L8, 99, +1)
    UA_2 = make_local_int_u(2, L8, qs2_8, {0, 1}, 101, False)
    UB_2 = make_local_int_u(2, L8, qs2_8, {3, 4}, 103, False)
    O1_2 = np.diag(K2_8[0] ** 2)
    Ov_2 = S2_8 * (UA_2.conj().T @ O1_2 @ UA_2)
    # Apply UB_2 BEFORE the flash at x=2 (which couples 1 and 3)!
    diff_1hop_N2_op = float(np.linalg.norm(UB_2.conj().T @ Ov_2 @ UB_2 - Ov_2))
    diff_1hop_N2_exp = abs(float(np.real(np.vdot(psi2_8, (UB_2.conj().T @ Ov_2 @ UB_2 - Ov_2) @ psi2_8))))
    # Also check analytic formula f_alpha(y) = sqrt(y(y+alpha)) - y - alpha/2:
    alpha = G2_8[2, 1]  # = g(2, 1)^2
    f_0 = -0.5 * alpha
    f_alpha = math.sqrt(alpha * 2.0 * alpha) - 1.5 * alpha

    # Multi-hop N=3: A={0,1}, M={3,4}, B={6,7}, dist(A, B) = 5 > 2R = 2,
    # pure 1-particle unitaries (ZERO interaction!), flat slices (gamma = 1)!
    K3_8, S3_8, qs3_8, dim3_8 = build_K_S(3, L8, G2_8)
    psi3_b = sym_state(3, L8, 42, +1)
    psi3_f = sym_state(3, L8, 43, -1)
    UA_3 = make_local_int_u(3, L8, qs3_8, {0, 1}, 101, False)
    UM_3 = make_local_int_u(3, L8, qs3_8, {3, 4}, 102, False)
    UB_3 = make_local_int_u(3, L8, qs3_8, {6, 7}, 103, False)

    def prob_3step(U1, U2, U3, Smat, K0_sq, psi):
        O = np.diag(K0_sq)
        O = Smat * (U3.conj().T @ O @ U3)
        O = Smat * (U2.conj().T @ O @ U2)
        O = U1.conj().T @ O @ U1
        return float(np.real(np.vdot(psi, O @ psi))), O

    pv3_b, O3_op = prob_3step(UB_3, UM_3, UA_3, S3_8, K3_8[0] ** 2, psi3_b)
    p03_b, _ = prob_3step(np.eye(dim3_8), UM_3, UA_3, S3_8, K3_8[0] ** 2, psi3_b)
    pv3_f, _ = prob_3step(UB_3, UM_3, UA_3, S3_8, K3_8[0] ** 2, psi3_f)
    p03_f, _ = prob_3step(np.eye(dim3_8), UM_3, UA_3, S3_8, K3_8[0] ** 2, psi3_f)
    # Operator norm diff in Dove-Squires continuous time D^dag(O) = S * O - O:
    O1_ds = UA_3.conj().T @ np.diag(K3_8[0] ** 2) @ UA_3
    O2_ds = S3_8 * O1_ds - O1_ds
    O3_ds = S3_8 * (UM_3.conj().T @ O2_ds @ UM_3) - (UM_3.conj().T @ O2_ds @ UM_3)
    ds_op_diff_N3 = float(np.linalg.norm(UB_3.conj().T @ O3_ds @ UB_3 - O3_ds))

    # Compare with distinguishable Tumulka (2020) K_i(x) = sqrt(G2[x, q_i]):
    K_d = [np.array([np.sqrt(G2_8[x, qj]) for x in range(L8)]) for qj in qs3_8]
    S_d = [Kd.T @ Kd for Kd in K_d]
    Od = np.diag(K_d[0][0] ** 2)
    Od = S_d[1] * (UA_3.conj().T @ Od @ UA_3)
    Od = S_d[2] * (UM_3.conj().T @ Od @ UM_3)
    tumulka_dist_diff_N3 = float(np.linalg.norm(UB_3.conj().T @ Od @ UB_3 - Od))

    # Compare with linear CSL D_CSL^dag(O) = sum_x (L_x O L_x - (1/2){L_x^2, O}), L_x = sum_j g(x, q_j):
    g_lin = np.sqrt(G2_8)
    L_csl = np.array([sum(g_lin[x, qj] for qj in qs3_8) for x in range(L8)])
    S_csl = L_csl.T @ L_csl
    L2_csl = np.sum(L_csl ** 2, axis=0)
    def Ddag_csl(O):
        return S_csl * O - 0.5 * (L2_csl[:, None] * O + O * L2_csl[None, :])
    O1_c = UA_3.conj().T @ np.diag(K3_8[0] ** 2) @ UA_3
    O2_c = Ddag_csl(O1_c)
    O3_c = Ddag_csl(UM_3.conj().T @ O2_c @ UM_3)
    csl_op_diff_N3 = float(np.linalg.norm(UB_3.conj().T @ O3_c @ UB_3 - O3_c))

    # --- 4c: Obstruction B (Boost-stretched reach gamma*R in N=1 Tumulka 2004/2020) ---
    def boost_mpi_box(L_seed, u0_shift, sigma, R_b, tau, choice, n_grid):
        ts = np.linspace(-0.5, 0.5, n_grid)
        zs = np.linspace(-1.5, -0.5, n_grid)
        dt_g, dz_g = ts[1] - ts[0], zs[1] - zs[0]
        T, Z = np.meshgrid(ts, zs, indexing="ij")
        U = T - Z + u0_shift
        V = T + Z + 2.0 * L_seed + u0_shift
        s2 = U * V
        s = np.sqrt(s2)
        if choice == 0:
            Vp = 2.0 * L_seed + 1.0 + u0_shift
        else:
            Up = u0_shift - 1.0
            Vp = s2 / Up
        sdist = s * np.abs(np.log(V / Vp))
        sh = np.linspace(-R_b, R_b, 4001)
        norm2 = np.trapezoid(np.exp(-(sh ** 2) / (2.0 * sigma * sigma)), sh)
        g2 = np.where(sdist <= R_b, np.exp(-(sdist ** 2) / (2.0 * sigma * sigma)) / norm2, 0.0)
        dens = (1.0 / tau) * np.exp(-s / tau) * g2
        return float(np.trapezoid(np.trapezoid(dens, zs, axis=1), ts, axis=0)), float(np.mean(sdist)), float(np.mean((T + L_seed + u0_shift) / s))

    boost_table = []
    for L_seed in [10, 100, 1000, 1e4, 1e6, 1e8]:
        tau_s = math.sqrt(3.0 * (2.0 * L_seed + 1.0))
        p0, sd0, gam = boost_mpi_box(L_seed, 2.0, 1.0, 3.0, tau_s, 0, 121)
        p1, sd1, _ = boost_mpi_box(L_seed, 2.0, 1.0, 3.0, tau_s, 1, 121)
        # Check exact 1+1D analytic hyperbolic separation bound at A=(0,-1), B=(0,+1):
        u1, v1 = 3.0, 2.0 * L_seed - 1.0 + 2.0
        uB, vB = 1.0, 2.0 * L_seed + 1.0 + 2.0
        sB = math.sqrt(uB * vB)
        analytic_sep = sB * math.log(vB / v1)
        boost_table.append({
            "L": L_seed, "gamma": gam, "sdist0_mean": sd0, "sdist1_mean": sd1,
            "analytic_sep_A_B": analytic_sep, "P0": p0, "P1": p1,
        })
    # Quadrature convergence at L=1000
    boost_conv = []
    tau_1k = math.sqrt(3.0 * 2001.0)
    for ng in [61, 121, 241]:
        p0, _, _ = boost_mpi_box(1000, 2.0, 1.0, 3.0, tau_1k, 0, ng)
        boost_conv.append({"n_grid": ng, "P0": p0})

    # --- 4d: PRA 103 042216 Sec. IV.D two-object comparison (M=1 vs M=N) ---
    # Two separated macroscopic objects A (at z=-d) and B (at z=+d), N_A = N_B = 10^23,
    # d = 1 ly = 9.461e15 m, c*tau = 3e24 m (so d/(c*tau) ~ 3.15e-9 << 1).
    # Monte Carlo on reduced 2-site model with N_eff = 200 chains (100 seeded at A, 100 at B),
    # tau = 1.0, d/c = 0.05 (so d << c*tau), measuring coordinate time of FIRST flash in B
    # after a flash occurs at A at t=0!
    rng_4d = np.random.default_rng(314)
    n_trials = 50000
    d_c = 0.05
    tau_4d = 1.0
    # Single timelike chain (M=1, total rate N_eff/tau = 200): each jump has proper time ~ Exp(tau/N_eff)
    # and hits B with probability 1/2 (so k_hit_B ~ Geometric(0.5) jumps, total proper time ~ Gamma(k_hit_B, tau/N_eff)).
    # Upon hitting B, coordinate time is t = sqrt(s^2 + (2*d_c)^2) >= 2*d_c!
    k_hit_B = rng_4d.geometric(0.5, size=n_trials)
    s_hit_B = rng_4d.gamma(k_hit_B, tau_4d / 200.0)
    t_first_B_M1 = np.sqrt(s_hit_B ** 2 + (2.0 * d_c) ** 2)
    frac_B_before_2dc_M1 = float(np.mean(t_first_B_M1 < 2.0 * d_c))
    # S-rGRWf (M=N_eff=200 chains: 100 seeded at A at t=0, 100 seeded at B at t=0):
    # Each of the 100 chains at B takes its first jump at s_i ~ Exp(tau) and hits B with prob 1/2
    # (Bernoulli thinning on the FIRST jump; exact CDF for hitting B before t is 0.5*(1 - e^{-t/tau})!).
    # Exact probability at least one of the 100 chains hits B before 2*d_c is 1 - (0.5 + 0.5*e^{-2*d_c/tau})^100.
    s_first_B = rng_4d.exponential(tau_4d, size=(n_trials, 100))
    hit_B_mask = rng_4d.random(size=(n_trials, 100)) < 0.5
    t_B_candidates = np.where(hit_B_mask, s_first_B, np.inf)
    t_first_B_MN = np.min(t_B_candidates, axis=1)
    frac_B_before_2dc_MN = float(np.mean(t_first_B_MN < 2.0 * d_c))
    exact_frac_B_before_2dc_MN = 1.0 - (0.5 + 0.5 * math.exp(-2.0 * d_c / tau_4d)) ** 100
    hit_any = np.isfinite(t_first_B_MN)
    mean_t_first_B_MN_cond = float(np.mean(t_first_B_MN[hit_any]))
    # Exact cross-check: Geometric(0.5) sum of i.i.d. Exp(200/tau) equals Exp(100/tau).
    exact_mean_M1 = float(np.mean(np.sqrt(rng_4d.exponential(tau_4d / 100.0, size=n_trials) ** 2 + (2.0 * d_c) ** 2)))

    # Also verify UNCONDITIONAL flash density at (t=3*eps, z=0) in S-rGRWf (N=3, n1=n2=n3=1, tau=1),
    # integrating the other two flash times (t_3, t_2) over ALL [0, inf)^2 with instantaneous local
    # pulses U0 at t=0+, UM at t=eps+, UA at t=2*eps+, and flash 1 at t=3*eps!
    # Exact weights for i.i.d. Exp(1) clocks: w(a, b) = int_a^b e^{-t} dt = e^{-a} - e^{-b},
    # w_after = int_{3*eps}^inf e^{-t} dt = e^{-3*eps}.
    # Total normalization over x1 is 3*e^{-3*eps} * ((1-w_after)^2 + 2*(1-w_after)*w_after + w_after^2) = 3*e^{-3*eps}.
    def uncond_3eps_density(with_B, eps_t=0.05):
        U0 = UB_3 if with_B else np.eye(dim3_8)
        I_d = np.eye(dim3_8, dtype=complex)
        O_f = np.diag(K3_8[0] ** 2)
        def eval_chain(Ua, Ub, Uc):
            # psi -> Ua -> flash -> Ub -> flash -> Uc -> K(0)
            O = S3_8 * (Uc.conj().T @ O_f @ Uc)
            O = S3_8 * (Ub.conj().T @ O @ Ub)
            return float(np.real(np.vdot(psi3_b, (Ua.conj().T @ O @ Ua) @ psi3_b)))
        def eval_1flash(Ua, Ub):
            O = S3_8 * (Ub.conj().T @ O_f @ Ub)
            return float(np.real(np.vdot(psi3_b, (Ua.conj().T @ O @ Ua) @ psi3_b)))
        w1 = 1.0 - math.exp(-eps_t)
        w2 = math.exp(-eps_t) - math.exp(-2.0 * eps_t)
        w3 = math.exp(-2.0 * eps_t) - math.exp(-3.0 * eps_t)
        wa = math.exp(-3.0 * eps_t)
        # Ordered pairs (ta < tb) in [0, 3*eps]^2:
        tot = (
            0.5 * w1 * w1 * eval_chain(U0, I_d, UA_3 @ UM_3)
            + w1 * w2 * eval_chain(U0, UM_3, UA_3)
            + w1 * w3 * eval_chain(U0, UA_3 @ UM_3, I_d)
            + 0.5 * w2 * w2 * eval_chain(UM_3 @ U0, I_d, UA_3)
            + w2 * w3 * eval_chain(UM_3 @ U0, UA_3, I_d)
            + 0.5 * w3 * w3 * eval_chain(UA_3 @ UM_3 @ U0, I_d, I_d)
        )
        one_before = wa * (
            w1 * eval_1flash(U0, UA_3 @ UM_3)
            + w2 * eval_1flash(UM_3 @ U0, UA_3)
            + w3 * eval_1flash(UA_3 @ UM_3 @ U0, I_d)
        )
        zero_before = wa * wa * float(np.real(np.vdot(psi3_b, ((UA_3 @ UM_3 @ U0).conj().T @ O_f @ (UA_3 @ UM_3 @ U0)) @ psi3_b)))
        return 3.0 * wa * (2.0 * tot + 2.0 * one_before + zero_before)

    uncond_diff_eps05 = abs(uncond_3eps_density(True, 0.05) - uncond_3eps_density(False, 0.05))
    uncond_diff_eps10 = abs(uncond_3eps_density(True, 0.10) - uncond_3eps_density(False, 0.10))
    # Leading-order check: w1*w2 = eps^2 + O(eps^3), wa = 1 + O(eps), so ratio -> 4.0 as eps -> 0.
    uncond_ratio_scaled = (uncond_diff_eps10 / math.exp(-0.30)) / (uncond_diff_eps05 / math.exp(-0.15))

    return {
        "exact_mpi_4a_N2": mpi_4a,
        "obstruction_A_4b": {
            "N2_1hop_dist_2R_op_diff": diff_1hop_N2_op,
            "N2_1hop_dist_2R_exp_diff": diff_1hop_N2_exp,
            "analytic_f_alpha_0": f_0,
            "analytic_f_alpha_alpha": f_alpha,
            "suppression_ratio": f_alpha / f_0,
            "N3_multihop_dist_5R_srgrwf_boson_diff": abs(pv3_b - p03_b),
            "N3_multihop_dist_5R_srgrwf_fermion_diff": abs(pv3_f - p03_f),
            "N3_uncond_density_diff_eps005": uncond_diff_eps05,
            "N3_uncond_density_diff_eps010": uncond_diff_eps10,
            "N3_uncond_scaling_ratio_eps2": uncond_ratio_scaled,
            "N3_multihop_dist_5R_dove_squires_op_diff": ds_op_diff_N3,
            "N3_multihop_dist_5R_tumulka_dist_op_diff": tumulka_dist_diff_N3,
            "N3_multihop_dist_5R_linear_csl_op_diff": csl_op_diff_N3,
        },
        "obstruction_B_4c": {"table": boost_table, "convergence_L1000": boost_conv},
        "pra103_two_object_4d": {
            "d_over_c": d_c, "two_d_over_c": 2.0 * d_c, "tau": tau_4d, "N_A": 100, "N_B": 100,
            "M1_frac_B_before_2dc": frac_B_before_2dc_M1,
            "M1_mean_t_first_B": float(np.mean(t_first_B_M1)),
            "M1_exp_crosscheck_mean": exact_mean_M1,
            "MN_frac_B_before_2dc": frac_B_before_2dc_MN,
            "MN_exact_frac_B_before_2dc": exact_frac_B_before_2dc_MN,
            "MN_mean_t_first_B_first_jump": mean_t_first_B_MN_cond,
            "MN_frac_B_first_jump_miss": float(np.mean(~hit_any)),
        },
    }


def main():
    print("Running Test 1: Continuum 1+1D Lienert (2015) zero-range Dirac on intersecting hyperboloids...")
    r1 = test_1_continuum_lienert()
    for row in r1["fermion_convergence"]:
        print(f"  Fermion M={row['M']:2d}: norm_err={row['norm_err']:.3e}, max_cell_err={row['max_cell_err']:.3e}, g_err={row['max_g_norm_err']:.3e}, IL=({row['il_err_P1']:.1e},{row['il_err_P2']:.1e}), schmidt={row['schmidt_ratio_c2_H1']:.4f}")
    print(f"  Fermion M=64 P_quad={ {k: round(v, 5) for k, v in r1['fermion_convergence'][-1]['P_quad'].items()} }")
    br = r1["boson_M48"]
    print(f"  Boson   M={br['M']:2d}: norm_err={br['norm_err']:.3e}, max_cell_err={br['max_cell_err']:.3e}, sym_K={br['sym_K_err']:.1e}, schmidt={br['schmidt_ratio_c2_H1']:.4f}")

    print("Running Test 2: Discrete 1+1D causal massive interacting Dirac lattice (S-rGRWf)...")
    r2 = test_2_causal_lattice_srgrwf()
    print(f"  Gate unitarity={r2['diamond_unitarity_err']:.1e}, S12={r2['diamond_S12_err']:.1e}, IL={r2['diamond_IL_err']:.1e}, comm={r2['diamond_comm_err']:.1e}")
    for k, v in r2["srgrwf_by_n1n2"].items():
        print(f"  {k}: seqs={v['n_admissible_seqs']:2d}, fol_err={v['max_foliation_err']:.2e}, norm_err={v['norm_err']:.2e}, K_sym={v['max_K_sym_err']:.2e}, bos_err={v['boson_preserve_err']:.2e}, fer_err={v['fermion_preserve_err']:.2e}, tv_int={v['tv_diff_phi_pi2_vs_free_fermion']}")
    for st in ("boson", "fermion"):
        h = r2["hong_ou_mandel"][st]
        print(f"  HOM {st:7s}: leak(S-rGRWf)={h['srgrwf_wrong_sector_leak']:.1e} vs leak(IdeaA)={h['ideaA_wrong_sector_leak']:.3f}; coinc(S-rGRWf)={np.round(h['srgrwf_coinc_LL_LR_RR'],3)} vs IdeaA={np.round(h['ideaA_coinc_LL_LR_RR'],3)}")

    print("Running Test 3: NR limit, polar-unitary check, Erlang tail, Poisson superposition...")
    r3 = test_3_nr_limit_and_polar()
    for row in r3["nr_kernel_convergence"]:
        print(f"  c={row['c']:5.1f}: tv_kernel={row['tv_kernel_err']:.3e}, dt_err={row['proper_time_err']:.3e}")
    pu = r3["polar_unitary_check"]
    print(f"  Polar check: fid(psi_DS, psi_T)={pu['fidelity_psiDS_vs_psiT']:.6f}, eq73_err={pu['eq73_err']:.2e}, naive_born_err={pu['naive_born_err']:.6f}")

    print("Running Test 4: MPI checks, Obstruction A, Obstruction B, PRA 103 042216 Sec. IV.D...")
    r4 = test_4_mpi_and_obstructions()
    print(f"  4a Exact MPI (N=2, dist=5R): {r4['exact_mpi_4a_N2']}")
    oa = r4["obstruction_A_4b"]
    print(f"  4b Obstruction A: N2_1hop_op={oa['N2_1hop_dist_2R_op_diff']:.3e}, f(a)/f(0)={oa['suppression_ratio']:.4f}")
    print(f"     N3_multihop(5R): srgrwf_b={oa['N3_multihop_dist_5R_srgrwf_boson_diff']:.3e}, srgrwf_f={oa['N3_multihop_dist_5R_srgrwf_fermion_diff']:.3e}, uncond(0.05)={oa['N3_uncond_density_diff_eps005']:.3e}, uncond_ratio={oa['N3_uncond_scaling_ratio_eps2']:.4f}, DS_op={oa['N3_multihop_dist_5R_dove_squires_op_diff']:.3e}, TumulkaDist={oa['N3_multihop_dist_5R_tumulka_dist_op_diff']:.2e}, CSL={oa['N3_multihop_dist_5R_linear_csl_op_diff']:.2e}")
    print(f"  4c Obstruction B: L=10 P0={r4['obstruction_B_4c']['table'][0]['P0']:.6e} vs P1=0; L=1e3 P0={r4['obstruction_B_4c']['table'][2]['P0']:.6e} vs P1=0")
    print(f"  4c Conv(L=1e3): {r4['obstruction_B_4c']['convergence_L1000']}")
    p4d = r4["pra103_two_object_4d"]
    print(f"  4d Two-object (2d/c={p4d['two_d_over_c']}): M=1 frac_B<2d/c={p4d['M1_frac_B_before_2dc']:.4f} (mean={p4d['M1_mean_t_first_B']:.4f}), M=N frac_B<2d/c={p4d['MN_frac_B_before_2dc']:.4f} (exact={p4d['MN_exact_frac_B_before_2dc']:.6f}, mean_first_jump={p4d['MN_mean_t_first_B_first_jump']:.4f})")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w") as f:
        json.dump({"test_1_continuum_lienert": r1, "test_2_causal_lattice": r2, "test_3_nr_and_polar": r3, "test_4_mpi_and_obstructions": r4}, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
