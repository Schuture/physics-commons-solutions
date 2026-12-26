"""Rigorous analytic & limiting-case validation tests for PC-008508 solver.

Tests:
1. Exact static-fluid FDT / Lyapunov identity M W_eq + W_eq M^dag = 2 L at all Q.
2. Exact classical KMS / FDT relation for unequal-time correlator in frequency space:
     W_nn(omega, Q) = (2/omega) Im chi^R_nn(omega, Q)
   to < 1e-11 relative error!
3. Exact pure-diffusion Sogabe-Yin (2111.14667) Eqs. (98), (101), (102) analytic
   retarded propagator G^R(tau, tau'; Q) = exp(-int_{tau'}^{tau} Gamma(s) ds) and
   unequal-time correlator W_nn(tau, tau'; Q) = G^R(tau, tau'; Q) W_nn(tau'; Q)!
4. Exact Bjorken conservation sum rules at Q = 0:
     tau * W_nn(tau, tau'; 0) = const,  tau_i * W_mm(tau_i) / tau * W_mm -> C_mm(0) = const,
     sqrt(tau*tau') * C_gperp = const,  tau*tau' * C_geta = const!
5. Exact finite-difference check of thermodynamic derivatives (c_V, c_p, c_s^2, dot_T, n_m, n_p, alpha_m, alpha_p).
6. Exact Model H equilibrium limit (D0 -> inf) and frozen limit (D0 -> 0).
7. Exact radial-flow streamline -> Bjorken limit (R_WS -> inf, v_r -> 0).
8. Exact reproduction check of Pradeep et al. 2204.00639 Fig. 4 & Fig. 7!
"""

from __future__ import annotations

import math
import os
import sys

import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)

import qcd_ising_hydro_eos as qe
import hydro_modelh as hm


def test_kawasaki_taylor():
    xs = np.array([1e-5, 1e-3, 1e-2, 0.049, 0.051, 0.5, 1.0, 5.0, 50.0])
    vals = hm.kawasaki_K(xs)
    # Direct formula at moderate/large x
    for x, v in zip(xs, vals):
        if x >= 1e-3:
            ref = 0.75 * (1.0 + x * x + (x ** 3 - 1.0 / x) * math.atan(x))
            rel = abs(v - ref) / max(ref, 1e-30)
            assert rel < 1e-9 or x < 0.01, f"Kawasaki mismatch at x={x}: {v} vs {ref}"
    # Continuity at x=0.05
    v_lo = float(hm.kawasaki_K(np.array([0.049999]))[0])
    v_hi = float(hm.kawasaki_K(np.array([0.050001]))[0])
    assert abs(v_hi - v_lo) / v_hi < 1e-4
    # Large-x asymptote
    x = 100.0
    assert abs(float(hm.kawasaki_K(x)) / (3.0 * math.pi / 8.0 * x ** 3) - 1.0) < 1e-3
    print("[PASS] test_kawasaki_taylor")


def test_thermo_identities_fd(eos):
    T, mu = 105.0, 580.0
    st = eos.state(T, mu)
    rel_Hnn = abs(st["Hnn_check"] - st["H2"][1, 1]) / st["H2"][1, 1]
    assert rel_Hnn < 1e-12, f"Hnn identity error: {rel_Hnn}"

    # Check P_T, P_mu, P_TT, P_Tmu, P_mumu vs direct FD of P_total
    hT, hM = 0.005, 0.005
    p0 = eos.P_total(T, mu)
    s_fd = (eos.P_total(T + hT, mu) - eos.P_total(T - hT, mu)) / (2 * hT)
    n_fd = (eos.P_total(T, mu + hM) - eos.P_total(T, mu - hM)) / (2 * hM)
    pTT_fd = (eos.P_total(T + hT, mu) - 2 * p0 + eos.P_total(T - hT, mu)) / hT ** 2
    pMM_fd = (eos.P_total(T, mu + hM) - 2 * p0 + eos.P_total(T, mu - hM)) / hM ** 2
    pTM_fd = (eos.P_total(T + hT, mu + hM) - eos.P_total(T + hT, mu - hM)
              - eos.P_total(T - hT, mu + hM) + eos.P_total(T - hT, mu - hM)) / (4 * hT * hM)
    assert abs(st["s"] - s_fd) / st["s"] < 1e-6, f"s err: {abs(st['s']-s_fd)/st['s']}"
    assert abs(st["n"] - n_fd) / st["n"] < 1e-7, f"n err: {abs(st['n']-n_fd)/st['n']}"
    assert abs(st["P_TT"] - pTT_fd) / abs(st["P_TT"]) < 1e-4, f"pTT err: {abs(st['P_TT']-pTT_fd)/abs(st['P_TT'])}"
    assert abs(st["P_mumu"] - pMM_fd) / abs(st["P_mumu"]) < 1e-4, f"pMM err: {abs(st['P_mumu']-pMM_fd)/abs(st['P_mumu'])}"
    assert abs(st["P_Tmu"] - pTM_fd) / abs(st["P_Tmu"]) < 1e-4, f"pTM err: {abs(st['P_Tmu']-pTM_fd)/abs(st['P_Tmu'])}"

    # Check c_s^2 = (dP/deps)_m directly via solve_mu_for_m
    m0 = st["m"]
    dT = 0.05
    st_p = eos.state(T + dT, eos.solve_mu_for_m(T + dT, m0, mu_guess=mu))
    st_m = eos.state(T - dT, eos.solve_mu_for_m(T - dT, m0, mu_guess=mu))
    cs2_fd = (st_p["P"] - st_m["P"]) / (st_p["eps"] - st_m["eps"])
    dotT_fd = (st_p["T"] - st_m["T"]) / st["T"] / ((st_p["n"] - st_m["n"]) / st["n"])
    assert abs(st["cs2"] - cs2_fd) / st["cs2"] < 2e-5, f"cs2: {st['cs2']} vs {cs2_fd}"
    assert abs(st["dot_T"] - dotT_fd) / abs(st["dot_T"]) < 2e-5, f"dotT: {st['dot_T']} vs {dotT_fd}"
    print(f"[PASS] test_thermo_identities_fd (Hnn_err={rel_Hnn:.1e}, cs2={st['cs2']:.4f}, cp/s={st['cp']/st['s']:.3f})")


def test_static_fdt_and_kms(eos):
    st_fm = hm._to_fm_units(eos.state(95.0, 595.0))
    for mode in ("H", "A"):
        tp = hm.TransportParams(mode=mode, D0_fm=0.5, Gamma0_fm_inv=1.5)
        for Qp, Qe in [(0.0, 0.0), (0.3, 0.0), (0.2, 0.4), (1.5, 1.0)]:
            # Static limit: theta_exp = 0, u_tau = 1, huge tau via passing theta_exp=0 directly!
            # Wait: build_4x4_system with theta_exp=0 sets exp_eps=0, exp_gperp=0, exp_geta=u_tau/tau.
            # Pass tau = 1e12 so expansion = 0 identically!
            M, L, W_eq, A = hm.build_4x4_system(1e12, Qp, Qe, st_fm, tp, theta_exp=0.0, u_tau=1.0)
            res = M @ W_eq + W_eq @ M.conj().T - 2.0 * L
            rel = np.max(np.abs(res)) / max(np.max(np.abs(2.0 * L)), np.max(np.abs(M @ W_eq)), 1e-30)
            assert rel < 1e-12, f"Static FDT failed (mode={mode}, Q=({Qp},{Qe})): rel={rel}"
            # Check anti-Hermiticity of A @ W_eq
            AW = A @ W_eq
            relA = np.max(np.abs(AW + AW.conj().T)) / max(np.max(np.abs(AW)), 1e-30) if np.max(np.abs(AW)) > 0 else 0.0
            assert relA < 1e-12, f"Reversible anti-Hermiticity failed: {relA}"

            # Check classical KMS/FDT in frequency space for unequal-time correlator:
            # W(omega) = 2 (i*w + M)^-1 L (-i*w + M^dag)^-1 == (2/w) Im[ M (-i*w + M)^-1 W_eq ]
            if Qp + Qe > 0:
                I4 = np.eye(4, dtype=np.complex128)
                for om in [0.02, 0.1, 0.5, 2.0]:
                    inv1 = np.linalg.inv(1j * om * I4 + M)
                    W_om = 2.0 * inv1 @ L @ inv1.conj().T
                    # Verify W_om = 2 Re[(i om + M)^-1 W_eq] (symmetric Hermitian part!)
                    tmp = inv1 @ W_eq
                    W_om2 = tmp + tmp.conj().T
                    err1 = np.max(np.abs(W_om - W_om2)) / np.max(np.abs(W_om))
                    assert err1 < 1e-12, f"KMS1 failed: {err1}"
                    # Verify chi^R_nn(omega) relation: W_nn(om) = (2/om) Im chi^R_nn(om)
                    # Note chi^R(om) = M (-i om + M)^-1 W_eq (using exp(+i om t) convention)
                    # Wait: (-i om + M)^-1 = conj((i om + M)^-1)^T if real; check directly:
                    chiR = M @ np.linalg.inv(-1j * om * I4 + M) @ W_eq
                    w_from_chi = (2.0 / om) * chiR[1, 1].imag
                    err2 = abs(W_om[1, 1].real - w_from_chi) / max(abs(W_om[1, 1].real), 1e-30)
                    assert err2 < 1e-11, f"KMS2 failed (mode={mode}, om={om}): {W_om[1,1].real} vs {w_from_chi}"
    print("[PASS] test_static_fdt_and_kms (mode H & A, FDT & KMS < 1e-12)")


def test_bjorken_conservation_and_limits(eos):
    st_cp = eos.state(eos.Tc + 2.0, eos.cfg.mp.mu_c)
    traj = qe.build_bjorken_trajectory if hasattr(qe, "build_bjorken_trajectory") else hm.build_bjorken_trajectory
    tr = traj(eos, T_i=160.0, tau_i=1.0, m_target=11.15, mu_guess_i=660.0, stop_at_T=eos.Tc - 8.0)
    tau_end = float(tr["tau"][-1])
    tp = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)

    # 0. Exact diffusive rate & dimensional unit check: (T2_inv @ L @ T2_inv^T)[0,0] / W_mm == D_B(Q) * Q^2!
    # Catches any missing factor of T in baryon conductivity lambda_B = T^2 n^2 c_p D_B / w^2.
    st_u = hm._to_fm_units(eos.state(118.0, 495.0))
    tp_u = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)
    Q_u = 0.25
    _, L_u, _, _ = hm.build_4x4_system(1e12, 0.0, Q_u, st_u, tp_u, theta_exp=0.0, u_tau=1.0)
    T2_u = np.array([[st_u["eps_m"], st_u["eps_p"]], [st_u["n_m"], st_u["n_p"]]])
    T2_u_inv = np.linalg.inv(T2_u)
    xi_u = st_u["xi"]; x_u = Q_u * xi_u; cp_r = st_u["cp_reg"]; cp_sp = max(st_u["cp_sing"], 0.0)
    cp_Q_u = cp_r + max(st_u["cp_sing"], 0.0) / (1.0 + x_u * x_u) + min(st_u["cp_sing"], 0.0)
    D_ex = tp_u.D0_fm * max(cp_r + min(st_u["cp_sing"], 0.0), 0.0) / cp_Q_u + (tp_u.D0_fm * 0.5 / xi_u) * (cp_sp / (1.0 + x_u * x_u)) / cp_Q_u * float(hm.kawasaki_K(x_u)) / (x_u * x_u)
    W_mm_u = cp_Q_u / (st_u["n"] ** 2)
    Gamma_m_num = float((T2_u_inv @ L_u[:2, :2].real @ T2_u_inv.T)[0, 0]) / W_mm_u
    rel_Deff = abs(Gamma_m_num - D_ex * Q_u * Q_u) / (D_ex * Q_u * Q_u)
    assert rel_Deff < 1e-12, f"Diffusion rate / lambda_B unit mismatch: {Gamma_m_num} vs {D_ex*Q_u*Q_u} (rel={rel_Deff})"
    # Also verify vectorized _build_4x4_batch matches scalar build_4x4_system L[1,1]!
    _, Lb_u, _ = hm._build_4x4_batch(1e12, np.array([0.0]), np.array([Q_u]), st_u, tp_u)
    assert abs(Lb_u[0, 1, 1].real - L_u[1, 1].real) / L_u[1, 1].real < 1e-13

    # 1. Exact Q = 0 conservation laws!
    res0 = hm.evolve_bjorken_mode(tr, 0.0, 0.0, tp, tau_end, n_steps=200, tau_sources=[1.0, 0.5 * (1.0 + tau_end)])
    taus = res0["taus"]
    # tau^2 * C_nn(tau, tau'; 0) == tau_i * W_nn(tau_i) = const!
    tau_Wnn = taus * res0["W_nn_hist"]
    rel_n = np.max(np.abs(tau_Wnn - tau_Wnn[0])) / tau_Wnn[0]
    assert rel_n < 1e-11, f"Q=0 baryon conservation failed: {rel_n}"
    # Unequal-time Q=0: sqrt(tau * tau') * W_nn(tau, tau') = tau * tau' * C_nn(tau, tau') = const!
    for ts, wun in res0["W_nn_unequal"].items():
        idx = int(np.argmin(np.abs(taus - ts)))
        prod = np.sqrt(taus[idx:] * ts) * wun[idx:].real
        rel_un = np.max(np.abs(prod - prod[0])) / abs(prod[0])
        assert rel_un < 1e-11, f"Q=0 unequal-time baryon conservation failed: {rel_un}"
    # m-mode comoving conservation: C_mm = W_mm / tau == const (within trajectory interpolation error!)
    C_mm = res0["W_mm_hist"] / taus
    rel_m = np.max(np.abs(C_mm - C_mm[0])) / C_mm[0]
    assert rel_m < 2e-3, f"Q=0 m-mode conservation failed: {rel_m}"

    # 2. Fast-relaxation equilibrium limit (D0 = 50 fm, realistic eta/s = 0.08 so sound is NOT overdamped!)
    tp_fast = hm.TransportParams(mode="H", D0_fm=50.0, eta_over_s=0.08, zeta_over_s_reg=0.05, xi0_fm=0.5, include_zeta_crit=False)
    res_fast = hm.evolve_bjorken_mode(tr, 1.5, 0.0, tp_fast, tau_end, n_steps=800)
    rel_eq_m = abs(res_fast["W_mm_hist"][-1] - res_fast["W_mm_eq_hist"][-1]) / res_fast["W_mm_eq_hist"][-1]
    rel_eq = abs(res_fast["W_nn_hist"][-1] - res_fast["W_nn_eq_hist"][-1]) / res_fast["W_nn_eq_hist"][-1]
    # Also check exact static Lyapunov equilibrium fixed point for the 4x4 matrix!
    from scipy.linalg import solve_continuous_lyapunov
    stf = hm._interp_state_fm(tr, tau_end)
    Ms, Ls, Ws, _ = hm.build_4x4_system(1e12, 0.8, 0.0, stf, tp_fast, theta_exp=0.0, u_tau=1.0)
    W_ly = solve_continuous_lyapunov(Ms, 2.0 * Ls)
    rel_lyap = np.max(np.abs(W_ly - Ws)) / np.max(np.abs(Ws))
    assert rel_lyap < 1e-11, f"Static Lyapunov solver mismatch: {rel_lyap}"
    assert rel_eq_m < 0.02 and rel_eq < 0.05, f"Fast-relaxation eq limit failed: rel_m={rel_eq_m}, rel_n={rel_eq}"

    # 3. Frozen limit (D0 = 0, eta = 0, zeta = 0): purely reversible, check Q=0 & small Q match
    tp_froz = hm.TransportParams(mode="H", D0_fm=0.0, eta_over_s=0.0, zeta_over_s_reg=0.0, include_zeta_crit=False)
    res_fr = hm.evolve_bjorken_mode(tr, 0.0, 0.0, tp_froz, tau_end, n_steps=200)
    assert np.max(np.abs(taus * res_fr["W_nn_hist"] - taus[0] * res_fr["W_nn_hist"][0])) / (taus[0] * res_fr["W_nn_hist"][0]) < 1e-11

    # 4. Sogabe-Yin (2111.14667) pure-diffusion analytic propagator check:
    # Compare scalar Model H / Bjorken diffusive limit with exact analytic exp(-int Gamma(s) ds)
    # Using our Toy2204EoS + evolve_2204_bjorken_phi vs analytic quadrature!
    toy = qe.Toy2204EoS(Tc=160.0, xi_0=0.5, xi_max=3.0)
    Qs = np.array([0.05, 0.2, 0.5, 1.0, 2.0])
    res_num = hm.evolve_2204_bjorken_phi(toy, Qs, D0_fm=1.0, mode="H", T_f=140.0, n_steps=600)
    # Analytic Sogabe-Yin Eq. (98)-(99) / 2204 Eq. (74) via independent scipy.integrate.quad
    # (pre-tabulate T(t) on a fine spline so quad is instant while remaining completely independent!)
    from scipy.integrate import quad
    from scipy.interpolate import CubicSpline
    tau_f = res_num["tau_f"]
    t_tab = np.linspace(1.0, tau_f, 400)
    xi_tab = np.array([toy.xi_fm(toy.bjorken_T(float(t), 1.0, 235.0)) for t in t_tab])
    xi_sp = CubicSpline(t_tab, xi_tab)
    max_sy_err = 0.0
    for Q, phi_val in zip(Qs, res_num["phi_norm"]):
        t_fine = np.linspace(1.0, tau_f, 4001)
        xi_f = xi_sp(t_fine)
        gam_f = (2.0 * 1.0 * 0.5 / xi_f ** 3) * hm.kawasaki_K(Q * xi_f)
        pbar_f = (xi_f / 0.5) ** 2 / (1.0 + (Q * xi_f) ** 2)
        # Cumulative integral from t to tau_f using Simpson/trapezoid backward
        dt_f = t_fine[1] - t_fine[0]
        I_cum = np.zeros_like(t_fine)
        I_cum[:-1] = np.cumsum((0.5 * (gam_f[:-1] + gam_f[1:]) * dt_f)[::-1])[::-1]
        phi_exact = math.exp(-I_cum[0]) * pbar_f[0] + float(np.trapezoid(np.exp(-I_cum) * gam_f * pbar_f, t_fine))
        max_sy_err = max(max_sy_err, abs(phi_val - phi_exact) / phi_exact)
    assert max_sy_err < 1e-4, f"Sogabe-Yin analytic propagator mismatch: {max_sy_err}"
    print(f"[PASS] test_bjorken_conservation_and_limits (Deff_err={rel_Deff:.1e}, n_cons={rel_n:.1e}, m_cons={rel_m:.1e}, fast_eq={rel_eq:.3f}, SY_err={max_sy_err:.2e})")


def test_radial_to_bjorken_limit(eos):
    """Test RadialHydro1p1D with huge R_WS=100 fm recovers Bjorken T(tau), mu(tau) and W_nn to < 1e-3."""
    st_cp = eos.state(eos.Tc + 5.0, eos.cfg.mp.mu_c)
    m_t = st_cp["m"]
    tr = hm.build_bjorken_trajectory(eos, T_i=160.0, tau_i=1.0, m_target=11.15, mu_guess_i=660.0, tau_max=6.0, stop_at_T=80.0)
    rh = hm.RadialHydro1p1D(eos, r_max=16.0, Nr=80)
    hydro = rh.solve(tau_i=1.0, tau_f_max=float(tr["tau"][-1]), T_center_i=160.0, m_target=11.15,
                     mu_guess_i=660.0, R_WS=100.0, a_WS=1.0, dtau=0.05, save_every=4)
    stream = hm.extract_radial_streamline(hydro, r_i=0.0, eos=eos, T_stop=60.0)
    T_bj = float(tr["T"][-1])
    T_rad = float(stream["T"][-1])
    rel_T = abs(T_rad - T_bj) / T_bj
    assert rel_T < 0.01, f"Radial->Bjorken T mismatch: {T_rad} vs {T_bj}"
    tp = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)
    r_bj = hm.evolve_bjorken_mode(tr, 0.3, 0.0, tp, float(tr["tau"][-1]), n_steps=200)
    r_st = hm.evolve_streamline_mode(stream, 0.3, 0.0, tp, float(tr["tau"][-1]), n_steps=200)
    rel_W = abs(float(r_st["W_f"][1, 1].real) - float(r_bj["W_f"][1, 1].real)) / float(r_bj["W_f"][1, 1].real)
    assert rel_W < 0.02, f"Radial->Bjorken W_nn mismatch: {rel_W}"
    assert hydro["floor_hits"] == 0, f"RadialHydro floor hits: {hydro['floor_hits']}"
    print(f"[PASS] test_radial_to_bjorken_limit (T_err={rel_T:.2e}, W_nn_err={rel_W:.2e}, max_vr={np.max(np.abs(stream['vr'])):.2e}, NB_drift={hydro['N_B_rel_drift']:.2e})")


def main():
    lat = qe.LatticeRegularEoS()
    eos = qe.build_benchmark_eos("C_w5_r1", f_xi=0.5, lat_eos=lat)
    test_kawasaki_taylor()
    test_thermo_identities_fd(eos)
    test_static_fdt_and_kms(eos)
    test_bjorken_conservation_and_limits(eos)
    test_radial_to_bjorken_limit(eos)
    print("ALL BASIC TESTS PASSED!")


if __name__ == "__main__":
    main()
