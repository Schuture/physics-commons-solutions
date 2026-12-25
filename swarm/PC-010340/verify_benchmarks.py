"""Benchmark reproduction of arXiv:2606.19420 + first ERBL contour-arc test."""

from __future__ import annotations

import math
import time
import numpy as np

from bootstrap_core import (
    build_null_basis_conditioned,
    erbl_contour_integral,
    erbl_delta_b_k,
    erbl_delta_b_k_coeffs,
    erbl_delta_b_k_fixed_log,
    pi_uv_a_k,
    solve_dual_adaptive,
)


def benchmark_1_b2_tilde():
    """2606.19420 eq. (56): |b~_2| <= 1.246334... at n_max=8 (28 null constraints)."""
    print("=== BENCHMARK 1: Rigorous |b~_2| bound (2606.19420 eq. (56)) ===")
    # Here a_1 = 1, g_{1,0} = 1, K_a=[1], K_b=[2], x_L=0 (Lambda->infty), no high-m split needed
    for n_max in [0, 3, 5, 8, 9, 10]:
        t0 = time.time()
        res = solve_dual_adaptive(
            K_a=[1], K_b=[2], n_max=n_max,
            a_rhs=[1.0], b_rhs=[0.0], g_rhs=1.0,
            x_L=0.0, objective_mode="upper_bound_b", target_var=("b", 0),
            include_high_m=False,
        )
        print(f"  n_max={n_max:2d}: b~_2 <= {res.objective_value:.9f} (status={res.status}, it={res.n_iter}, "
              f"min_in={res.min_j1_in_eig:.2e}, min_oth={res.min_other_J:.2e}, dt={time.time()-t0:.1f}s)")
    exact = math.sqrt((2 * math.log(512) - 12) / (1 - math.log(2)))
    print(f"  su-pole exact eq. (61): {exact:.9f} (2606.19420 eq. (56): 1.246334...)")


def benchmark_2_fpi_and_Lambda():
    """2606.19420 eq. (74)-(78) & Fig. 11: upper bound on b~_0^SVZ and lower bound on Lambda/m_rho."""
    print("\n=== BENCHMARK 2: SVZ bound on b~_0^SVZ and f_pi/(m_rho sqrt(N)) (2606.19420 eqs. (75)-(78)) ===")
    # With N=1, M=1: a_{-1} = Lambda^2 / (24 pi^2), g_{1,0} = 1/(2 f^2), set a_{-1}=1, g_{1,0}=1
    # so b~_0^SVZ = b_0 / sqrt(a_{-1} g_{1,0}) = max b_0!
    f_lat = 0.0713
    for n_max in [0, 5, 8, 9]:
        bc = build_null_basis_conditioned(n_max)
        # Bisect Lambda/M where upper bound on f_pi/(M sqrt(N)) crosses f_lat = 0.0713
        # f_pi/(M sqrt(N)) = b~_0^SVZ * (Lambda/M) / (4 sqrt(3) pi)
        # At 1-loop:
        lo, hi = 1.01, 1.60
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            x_L = 1.0 / (mid * mid)
            res = solve_dual_adaptive(
                K_a=[-1], K_b=[0], n_max=n_max,
                a_rhs=[1.0], b_rhs=[0.0], g_rhs=1.0,
                x_L=x_L, objective_mode="upper_bound_b", target_var=("b", 0),
                basis_cache=bc,
            )
            f_max = res.objective_value * mid / (4.0 * math.sqrt(3.0) * math.pi)
            if f_max < f_lat:
                lo = mid
            else:
                hi = mid
        # Also report b~_0^SVZ at Lambda/M = 1.24, 1.5, 2.0
        vals = []
        for lam_M in [1.24, 1.5, 2.0]:
            res = solve_dual_adaptive(
                K_a=[-1], K_b=[0], n_max=n_max,
                a_rhs=[1.0], b_rhs=[0.0], g_rhs=1.0,
                x_L=1.0 / (lam_M * lam_M), objective_mode="upper_bound_b", target_var=("b", 0),
                basis_cache=bc,
            )
            vals.append(f"L={lam_M}: {res.objective_value:.6f}")
        print(f"  n_max={n_max:2d}: Lambda_min/m_rho = {0.5*(lo+hi):.4f} (paper eq.(78): 1.24+/-0.06) | " + ", ".join(vals))


def benchmark_3_charge_radius():
    """2606.19420 eq. (86)-(87): bound on charge radius with lattice f_pi."""
    print("\n=== BENCHMARK 3: Charge radius bound (2606.19420 eqs. (85)-(87)) ===")
    # b_0 = 1, a_{-1} = N/(24 pi^2) Lambda^2, g_{1,0} = 1/(2 f_pi^2)
    # Use units M = m_rho = 1, N = 1 (f_pi -> f_over_sqN = 0.0713)
    f_lat = 0.0713
    r2_exp = 6.703  # <r_pi^2> m_rho^2
    b1_exp = r2_exp / 6.0
    bc = build_null_basis_conditioned(8)
    for lam_M in [1.5, 1.6, 1.7, 1.8, 2.0, 2.5]:
        a_m1 = pi_uv_a_k(-1, lam_M, N=1.0, two_loop=False)
        g_10 = 1.0 / (2.0 * f_lat * f_lat)
        res = solve_dual_adaptive(
            K_a=[-1], K_b=[0, 1], n_max=8,
            a_rhs=[a_m1], b_rhs=[1.0, 0.0], g_rhs=g_10,
            x_L=1.0 / (lam_M * lam_M), objective_mode="upper_bound_b", target_var=("b", 1),
            basis_cache=bc,
        )
        r2_max = 6.0 * res.objective_value
        b1_tilde = res.objective_value / math.sqrt(a_m1 * g_10)
        print(f"  Lambda/M={lam_M:.2f}: r2_max={r2_max:.4f} (exp={r2_exp:.3f}), b~_1^SVZ={b1_tilde:.5f} (status={res.status})")


def explore_erbl_contour():
    """Verify ERBL contour integral signs and first scan of phi_2(mu_0^2)."""
    print("\n=== EXPLORE ERBL CONTOUR INTEGRALS ===")
    f_lat = 0.0713
    mu_B = 0.30
    mu_0 = 2.58  # ~ 2.0 GeV / 0.775 GeV
    print("Check I_{k+1}(gamma=0, Lambda=2) [exact: delta_{k,-1} * (-1)^k]:")
    for k in [-2, -1, 0, 1]:
        print(f"  k={k:2d}: {erbl_contour_integral(k, 0.0, 2.0, mu_B):.6e}")
    print("\nERBL Delta b_k^{UV}(phi_2=0) and coeffs (d0, d1, d2) at Lambda/M = 2.58 (~2.0 GeV), mu_0 = 2.58:")
    for k in [-2, -1, 0, 1]:
        d0, d1, d2 = erbl_delta_b_k_coeffs(k, 2.58, mu_B, f_lat, mu_0=mu_0)
        print(f"  k={k:2d}: d0={d0:+.6e}, d1={d1:+.6e}, d2={d2:+.6e} | -d0 (RHS shift)={-d0:+.6e}")

    # Test sign of k=-2 on a pole-free toy function F(s) = 1/((1-s)*(ln(-s/mu_B^2 + 10)))
    import mpmath as mp
    mp.mp.dps = 30
    Lam = mp.mpf("2.58")
    mB = mp.mpf("0.30")
    c = mp.mpf("10.0")
    # True residue of F(s) at s=1 is -1/ln(-1/mB^2+c)? Wait: at s=1, -s=-1 so add c big enough that 10-1/mB^2 > 0 -> use c = 30
    c = mp.mpf("30.0")
    def Ftoy(s): return 1 / ((1 - s) * mp.log(-s / mB**2 + c))
    res_s1 = 1 / mp.log(-1 / mB**2 + c)
    print(f"\nToy analytic check (no Landau pole, F(s)=1/((1-s)ln(-s/mB^2+{c}))):")
    for k in [-2, -1, 0]:
        # b_k = F^{(k)}(0)/k! (0 for k<0)
        bk = mp.mpf(0) if k < 0 else mp.diff(Ftoy, 0, k) / mp.factorial(k)
        # (1/(2pi i)) oint_{|s|=Lam^2} F(s)/s^{k+1} ds
        arc = mp.quad(lambda th: Ftoy(Lam**2 * mp.exp(1j*th)) / (Lam**2 * mp.exp(1j*th))**k, [0, 2*mp.pi]) / (2*mp.pi)
        lhs = bk - arc
        rhs = res_s1 * (1 ** (-k))
        print(f"  k={k:2d}: b_k - arc = {mp.nstr(mp.re(lhs), 10)} vs exact pole contrib = {mp.nstr(rhs, 10)} (diff={mp.nstr(abs(lhs-rhs),3)})")


if __name__ == "__main__":
    benchmark_1_b2_tilde()
    benchmark_2_fpi_and_Lambda()
    benchmark_3_charge_radius()
    explore_erbl_contour()
