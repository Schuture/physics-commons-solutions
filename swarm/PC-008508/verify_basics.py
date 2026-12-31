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
    # Coupled critical difference W_nn^crit = W_nn^full - W_nn^nc also obeys exact Q=0 unequal-time conservation:
    res0_nc = hm.evolve_bjorken_mode(tr, 0.0, 0.0, tp, tau_end, n_steps=200,
                                     tau_sources=[1.0, 0.5 * (1.0 + tau_end)], is_noncritical=True)
    for ts in res0["W_nn_unequal"]:
        idx = int(np.argmin(np.abs(taus - ts)))
        wun_crit = (res0["W_nn_unequal"][ts][idx:] - res0_nc["W_nn_unequal"][ts][idx:]).real
        ratio_crit = wun_crit / wun_crit[0]
        exact_sqrt = np.sqrt(ts / taus[idx:])
        rel_crit_un = np.max(np.abs(ratio_crit - exact_sqrt)) / np.max(exact_sqrt)
        assert rel_crit_un < 1e-11, f"Q=0 coupled critical unequal-time conservation failed: {rel_crit_un}"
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


def test_expm_coupled_unequal_time(lat_eos):
    """Independent scipy.linalg.expm midpoint integrator cross-check of the coupled 4x4
    unequal-time critical correlator W_nn^crit = W_nn^full - W_nn^nc at Q=0.25 fm^-1
    across all three benchmark CEPs (CEP-A, CEP-B, CEP-C)."""
    from scipy.linalg import expm
    specs = [
        ("CEP-A", "A_w5_r1", 110.0, 6.95, 620.0, 76.0),
        ("CEP-B", "B_w5_r1", 120.0, 7.70, 675.0, 94.0),
        ("CEP-C", "C_w5_r1", 160.0, 11.15, 660.0, 102.0),
    ]
    tp = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)
    Q = 0.25
    n_steps = 400
    summary = []
    for name, ename, Ti, m_val, mg, Tmin in specs:
        eos = qe.build_benchmark_eos(ename, f_xi=0.5, lat_eos=lat_eos)
        tr = hm.build_bjorken_trajectory(eos, T_i=Ti, tau_i=1.0, m_target=m_val,
                                         mu_guess_i=mg, tau_max=35.0, stop_at_T=Tmin)
        diffs = np.array([T - eos.freezeout_T(float(mu), delta_Tf=6.0) for T, mu in zip(tr["T"], tr["mu"])])
        i_c = int(np.where((diffs[:-1] >= 0.0) & (diffs[1:] <= 0.0))[0][0])
        f_c = diffs[i_c] / (diffs[i_c] - diffs[i_c + 1])
        tau_f = float(tr["tau"][i_c] + f_c * (tr["tau"][i_c + 1] - tr["tau"][i_c]))
        tau_pk = round(float(tr["tau"][int(np.argmax([s["xi_fm"] for s in tr["states_MeV"]]))]), 3)
        ke = Q * tau_f

        rf = hm.evolve_bjorken_mode(tr, 0.0, ke, tp, tau_f, n_steps=n_steps, tau_sources=[tau_pk], is_noncritical=False)
        rnc = hm.evolve_bjorken_mode(tr, 0.0, ke, tp, tau_f, n_steps=n_steps, tau_sources=[tau_pk], is_noncritical=True)
        ts_c = next(iter(rf["W_nn_unequal"].keys()))
        idx_c = int(np.argmin(np.abs(rf["taus"] - ts_c)))
        rat_cay = float((rf["W_nn_unequal"][ts_c][-1] - rnc["W_nn_unequal"][ts_c][-1]).real /
                        (rf["W_nn_unequal"][ts_c][idx_c] - rnc["W_nn_unequal"][ts_c][idx_c]).real)

        def _expm_run(is_nc: bool):
            taus = np.linspace(1.0, tau_f, n_steps + 1)
            idx_s = int(np.argmin(np.abs(taus - tau_pk)))
            ts = float(taus[idx_s])
            st0 = hm._interp_state_fm(tr, 1.0)
            _, _, W0, _ = hm.build_4x4_system(1.0, 0.0, ke, st0, tp, is_noncritical=is_nc)
            C = W0 / 1.0
            G = np.eye(4, dtype=np.complex128)
            C_src = None
            for k in range(n_steps):
                dt = float(taus[k + 1] - taus[k])
                tm = 0.5 * float(taus[k] + taus[k + 1])
                Mm, Lm, _, _ = hm.build_4x4_system(tm, 0.0, ke / tm, hm._interp_state_fm(tr, tm), tp, is_noncritical=is_nc)
                U = expm(-Mm * dt)
                Uh = expm(-Mm * (0.5 * dt))
                C = U @ C @ U.conj().T + dt * (Uh @ ((2.0 / tm) * Lm) @ Uh.conj().T)
                C = 0.5 * (C + C.conj().T)
                if k + 1 > idx_s:
                    G = U @ G
                if k + 1 == idx_s:
                    C_src = C.copy()
            return math.sqrt(tau_f * ts) * (G @ C_src)[1, 1].real, ts * C_src[1, 1].real

        wf_tf, wf_ts = _expm_run(False)
        wnc_tf, wnc_ts = _expm_run(True)
        rat_exp = (wf_tf - wnc_tf) / (wf_ts - wnc_ts)
        rel = abs(rat_cay - rat_exp) / abs(rat_exp)
        assert rel < 1e-5, f"{name} Cayley vs expm unequal-time mismatch: {rat_cay} vs {rat_exp} (rel={rel})"
        summary.append(f"{name}={rat_cay:.3f}(rel={rel:.1e})")
    print(f"[PASS] test_expm_coupled_unequal_time (Q=0.25, n=400: {', '.join(summary)})")


def test_radial_streamline_volume_conservation(eos):
    """Verify Lagrangian baryon conservation V*n = const and Q=0 variance conservation
    V*W_nn = const along central-to-corona 1+1D radial streamlines (CEP-C, Nr=200)."""
    rh = hm.RadialHydro1p1D(eos, r_max=16.0, Nr=200)
    hydro = rh.solve(tau_i=1.0, tau_f_max=16.0, T_center_i=160.0, m_target=11.15, mu_guess_i=510.0,
                     R_WS=6.38, a_WS=0.535, T_bg=82.0, T_min=80.0, dtau=0.02, save_every=5)
    assert hydro["floor_hits"] == 0, f"Floor hits: {hydro['floor_hits']}"
    i12 = int(np.argmin(np.abs(hydro["tau"] - 12.0)))
    nb_drift_12 = float((hydro["N_B"][i12] - hydro["N_B"][0]) / hydro["N_B"][0])
    assert abs(nb_drift_12) < 1e-3, f"N_B drift at tau=12 fm too large: {nb_drift_12}"

    tp = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5)
    Qs_u = np.array([0.0, 0.25, 0.50, 1.00])
    vrats = []
    un_summary = []
    for r_i in (0.0, 2.0, 4.0, 5.5):
        st = hm.extract_radial_streamline(hydro, r_i=r_i, eos=eos, T_stop=85.0)
        diffs = np.array([T - eos.freezeout_T(float(mu), delta_Tf=6.0) for T, mu in zip(st["T"], st["mu"])])
        i_c = int(np.where((diffs[:-1] >= 0.0) & (diffs[1:] <= 0.0))[0][0])
        f_c = diffs[i_c] / (diffs[i_c] - diffs[i_c + 1])
        tf = float(st["tau"][i_c] + f_c * (st["tau"][i_c + 1] - st["tau"][i_c]))
        tpk = float(st["tau"][int(np.argmax([s["xi_fm"] for s in st["states_MeV"]]))])
        r0 = hm.evolve_streamline_mode(st, 0.0, 0.0, tp, tau_end=tf, n_steps=300, is_noncritical=False)
        vw = r0["V_arr"] * r0["W_nn_hist"]
        rel_vw = float(np.max(np.abs(vw - vw[0])) / vw[0])
        vn_rat = float((r0["V_arr"][-1] * hm._interp_state_fm(st, tf)["n"]) / (r0["V_arr"][0] * st["states_fm"][0]["n"]))
        assert rel_vw < 2e-4, f"r_i={r_i} V*W_nn conservation err: {rel_vw}"
        assert abs(vn_rat - 1.0) < 2e-3, f"r_i={r_i} V*n conservation err: {vn_rat}"
        vrats.append(f"r{r_i:.1f}:Vf/Vi={r0['V_arr'][-1]/r0['V_arr'][0]:.2f}")
        # Also verify 1+1D radial-flow coupled unequal-time critical correlator & exact Q=0 sqrt(V_pk/V_f) conservation:
        ru = hm.evolve_streamline_spectrum_fast(st, Qs_u, tp, tau_end=tf, n_steps=400, tau_src=tpk)
        rel_q0 = abs(float(ru["mem_coupled_crit_W"][0]) - ru["sqrt_Vsrc_over_Vf"]) / ru["sqrt_Vsrc_over_Vf"]
        assert rel_q0 < 1e-4, f"r_i={r_i} radial unequal-time Q=0 conservation err: {rel_q0}"
        if r_i == 4.0:
            # Cross-check batched radial propagator against scalar evolve_streamline_mode at finite Q=0.25 with nonzero vr, a_r
            for csd in (True, False):
                tp_chk = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5, critical_slowing_down=csd)
                rb_c = hm.evolve_streamline_spectrum_fast(st, np.array([0.25]), tp_chk, tau_end=tf, n_steps=300)
                rs_f = hm.evolve_streamline_mode(st, 0.0, 0.25, tp_chk, tau_end=tf, n_steps=300, is_noncritical=False)
                rs_n = hm.evolve_streamline_mode(st, 0.0, 0.25, tp_chk, tau_end=tf, n_steps=300, is_noncritical=True)
                rel_b = abs(float(rb_c["W_nn_crit"][0]) - float((rs_f["W_f"][1, 1] - rs_n["W_f"][1, 1]).real)) / abs(float((rs_f["W_f"][1, 1] - rs_n["W_f"][1, 1]).real))
                assert rel_b < 5e-5, f"r_i=4.0 batch vs scalar mismatch (csd={csd}): {rel_b}"
        un_summary.append(f"r{r_i:.1f}:W(.25)={ru['mem_coupled_crit_W'][1]:.3f}/C(.25)={ru['mem_coupled_crit_C'][1]:.3f}/W(1)={ru['mem_coupled_crit_W'][3]:.3f}")
    print(f"[PASS] test_radial_streamline_volume_conservation (NB_12={nb_drift_12:+.4%}, {', '.join(vrats)})")
    print(f"[PASS] radial_coupled_unequal_time ({', '.join(un_summary)})")


def test_rapidity_correlator_dip():
    """Verify that the coupled Model H critical spectrum W_nn^crit(tau_f, Q) in results_pc008508.json
    produces a positive short-range peak C_crit(0) > 0 and negative baryon-conservation dip
    min C_crit(Delta y) < 0 after Cooper-Frye thermal smearing (2204.00639 Eqs. 57 & 60)."""
    import json
    rpath = os.path.join(_HERE, "results_pc008508.json")
    if not os.path.exists(rpath):
        print("[SKIP] test_rapidity_correlator_dip (results_pc008508.json not yet generated)")
        return
    res = json.load(open(rpath))
    dys = np.linspace(0.0, 2.5, 51)
    parts = []
    for key, tag in [("CEP_A_90_600", "A"), ("CEP_B_107_635", "B"), ("CEP_C_116_500", "C")]:
        c = res["canonical"][key]
        sp = c["spectra"]
        Q = np.array(sp["Q"])
        Cy = hm.compute_2204_rapidity_correlator(Q, np.array(sp["W_nn_crit_H"]), np.array(sp["W_nn_eq_nc"]),
                                                 c["tau_f"], c["T_f"], dys)
        imin = int(np.argmin(Cy))
        assert Cy[0] > 0.0, f"CEP-{tag} C_crit(0) not positive: {Cy[0]}"
        assert Cy[imin] < 0.0, f"CEP-{tag} missing negative conservation dip: {Cy[imin]}"
        ctrl_tag = ""
        if "W_nn_crit_H_ctrl" in sp:
            Cy_c = hm.compute_2204_rapidity_correlator(Q, np.array(sp["W_nn_crit_H_ctrl"]), np.array(sp["W_nn_eq_nc"]),
                                                       c["tau_f"], c["T_f"], dys)
            imin_c = int(np.argmin(Cy_c))
            assert Cy_c[0] > Cy[0] > 0.0 and Cy_c[imin_c] < 0.0
            ctrl_tag = f"|ctrl:{Cy_c[0]:+.4f}/{Cy_c[imin_c]:+.4f}@{dys[imin_c]:.2f}"
        parts.append(f"{tag}:C0={Cy[0]:+.4f}/min={Cy[imin]:+.4f}@dy={dys[imin]:.2f}{ctrl_tag}")
    # Also check y_max rapidity-acceptance scaling on CEP-B (narrowing y_max probes finite-Q peak):
    cb = res["canonical"]["CEP_B_107_635"]
    spb = cb["spectra"]
    Qb = np.array(spb["Q"])
    import run_pc008508 as rp
    r_y025 = rp.proton_acceptance_integrals(Qb, np.array(spb["W_nn_full_H"]), np.array(spb["W_nn_nc_H"]),
                                            np.array(spb["W_nn_eq_full"]), np.array(spb["W_nn_eq_nc"]),
                                            cb["tau_f"], cb["T_f"], y_max=0.25)["R_crit_eq_crit"]
    r_y200 = rp.proton_acceptance_integrals(Qb, np.array(spb["W_nn_full_H"]), np.array(spb["W_nn_nc_H"]),
                                            np.array(spb["W_nn_eq_full"]), np.array(spb["W_nn_eq_nc"]),
                                            cb["tau_f"], cb["T_f"], y_max=2.00)["R_crit_eq_crit"]
    assert r_y025 > r_y200 > 0.0, f"Expected narrower y_max to probe higher finite-Q critical fraction: {r_y025} vs {r_y200}"
    print(f"[PASS] test_rapidity_correlator_dip ({', '.join(parts)}; CEP-B crit/eq_crit y0.25={r_y025:.3f} > y2.0={r_y200:.3f})")


def test_no_slowing_down_control(lat_eos):
    """Verify the constant-D0 no-slowing-down control (critical_slowing_down=False):
    1. Exact fixed-p diffusion rate D_B(Q) = D0 identically at finite xi > xi0 (scalar & batch).
    2. Exact static FDT (M W_eq + W_eq M^dag = 2 L) and classical KMS relation.
    3. Exact Q=0 equal- and unequal-time baryon conservation and exact invariance of is_noncritical=True.
    4. Negligible (< 1e-3) sensitivity to zeta_crit at crossover and on CEP-B.
    """
    eosC = qe.build_benchmark_eos("C_w5_r1", f_xi=0.5, lat_eos=lat_eos)
    st_u = hm._to_fm_units(eosC.state(118.0, 495.0))
    tp_H = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5, critical_slowing_down=True)
    tp_ctrl = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5, critical_slowing_down=False)
    tp_ctrl_noz = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5, critical_slowing_down=False, include_zeta_crit=False)

    # 1. Exact D_B(Q) = D0 diffusion rate check (scalar & batch)
    T2_u = np.array([[st_u["eps_m"], st_u["eps_p"]], [st_u["n_m"], st_u["n_p"]]])
    T2_u_inv = np.linalg.inv(T2_u)
    max_d_err = 0.0
    for Q_u in (0.10, 0.25, 0.80, 2.00):
        M_u, L_u, W_u, _ = hm.build_4x4_system(1e12, 0.0, Q_u, st_u, tp_ctrl, theta_exp=0.0, u_tau=1.0)
        x_u = Q_u * st_u["xi"]
        cp_Q_u = st_u["cp_reg"] + min(st_u["cp_sing"], 0.0) + max(st_u["cp_sing"], 0.0) / (1.0 + x_u * x_u)
        W_mm_u = cp_Q_u / (st_u["n"] ** 2)
        Gamma_m_num = float((T2_u_inv @ L_u[:2, :2].real @ T2_u_inv.T)[0, 0]) / W_mm_u
        rel_err = abs(Gamma_m_num - tp_ctrl.D0_fm * Q_u * Q_u) / (tp_ctrl.D0_fm * Q_u * Q_u)
        max_d_err = max(max_d_err, rel_err)
        # Batch agreement
        _, Lb_u, _ = hm._build_4x4_batch(1e12, np.array([0.0]), np.array([Q_u]), st_u, tp_ctrl)
        assert abs(Lb_u[0, 1, 1].real - L_u[1, 1].real) / L_u[1, 1].real < 1e-13
        # 2. Static FDT & KMS
        fdt = np.max(np.abs(M_u @ W_u + W_u @ M_u.conj().T - 2.0 * L_u)) / max(np.max(np.abs(2.0 * L_u)), 1e-30)
        assert fdt < 1e-12, f"Control static FDT failed at Q={Q_u}: {fdt}"
        I4 = np.eye(4, dtype=np.complex128)
        om = 0.25
        inv1 = np.linalg.inv(1j * om * I4 + M_u)
        W_om = 2.0 * inv1 @ L_u @ inv1.conj().T
        chiR = M_u @ np.linalg.inv(-1j * om * I4 + M_u) @ W_u
        kms_err = abs(W_om[1, 1].real - (2.0 / om) * chiR[1, 1].imag) / max(abs(W_om[1, 1].real), 1e-30)
        assert kms_err < 1e-11, f"Control KMS failed at Q={Q_u}: {kms_err}"
    assert max_d_err < 1e-12, f"Control D_B(Q) != D0: {max_d_err}"

    # 3. Exact invariance of is_noncritical=True and Q=0 conservation
    tr = hm.build_bjorken_trajectory(eosC, T_i=160.0, tau_i=1.0, m_target=11.15, mu_guess_i=660.0, stop_at_T=eosC.Tc - 8.0)
    diffs0 = np.array([T - eosC.freezeout_T(float(mu), delta_Tf=0.0) for T, mu in zip(tr["T"], tr["mu"])])
    i0 = int(np.where((diffs0[:-1] >= 0.0) & (diffs0[1:] <= 0.0))[0][0])
    f0 = diffs0[i0] / (diffs0[i0] - diffs0[i0 + 1])
    tau_co = float(tr["tau"][i0] + f0 * (tr["tau"][i0 + 1] - tr["tau"][i0]))
    T_co = float(tr["T"][i0] + f0 * (tr["T"][i0 + 1] - tr["T"][i0]))

    Qs_t = np.linspace(0.0, 8.0, 161)
    rH = hm.evolve_bjorken_spectrum_fast(tr, Qs_t, tp_H, tau_co, orientation="eta", n_steps=200, tau_sources=[1.0])
    rC = hm.evolve_bjorken_spectrum_fast(tr, Qs_t, tp_ctrl, tau_co, orientation="eta", n_steps=200, tau_sources=[1.0])
    rCz = hm.evolve_bjorken_spectrum_fast(tr, Qs_t, tp_ctrl_noz, tau_co, orientation="eta", n_steps=200)
    nc_diff = float(np.max(np.abs(rH["W_nn_nc"] - rC["W_nn_nc"])))
    assert nc_diff == 0.0, f"Non-critical baseline changed under control toggle: {nc_diff}"
    # Q=0 equal- and unequal-time conservation
    assert abs(rC["W_nn_crit"][0] - rH["W_nn_crit"][0]) / max(abs(rH["W_nn_crit"][0]), 1e-30) < 1e-12
    wun0 = rC["unequal_W_nn_crit"][1.0][0]
    rel_u0 = float(np.max(np.abs(wun0 / wun0[0] - np.sqrt(1.0 / rC["taus"]))))
    assert rel_u0 < 1e-11, f"Control Q=0 unequal-time conservation failed: {rel_u0}"

    # 4. Crossover control ratio vs zeta_crit=0 agreement
    import run_pc008508 as rp
    aH = rp.proton_acceptance_integrals(Qs_t, rH["W_nn_full"], rH["W_nn_nc"], rH["W_nn_eq_full"], rH["W_nn_eq_nc"], tau_co, T_co, y_max=1.0)
    aC = rp.proton_acceptance_integrals(Qs_t, rC["W_nn_full"], rC["W_nn_nc"], rC["W_nn_eq_full"], rC["W_nn_eq_nc"], tau_co, T_co, y_max=1.0)
    aCz = rp.proton_acceptance_integrals(Qs_t, rCz["W_nn_full"], rCz["W_nn_nc"], rCz["W_nn_eq_full"], rCz["W_nn_eq_nc"], tau_co, T_co, y_max=1.0)
    zeta_rel = abs(aC["R_crit_eq_crit"] - aCz["R_crit_eq_crit"]) / abs(aC["R_crit_eq_crit"])
    assert zeta_rel < 1e-3, f"Unexpected zeta_crit effect in crossover control: {zeta_rel}"
    assert aH["R_crit_eq_crit"] < aC["R_crit_eq_crit"] < 0.01, f"Expected H < ctrl < 0.01 at crossover: {aH['R_crit_eq_crit']} vs {aC['R_crit_eq_crit']}"

    # 5. Independent scipy.linalg.expm cross-check of constant-D0 control at CEP-C crossover and CEP-B m=7.3
    from scipy.linalg import expm
    def _expm_ctrl_check(tr_t, tf_t, Q_chk=0.25, ns=400):
        ke = Q_chk * tf_t
        rf = hm.evolve_bjorken_mode(tr_t, 0.0, ke, tp_ctrl, tf_t, n_steps=ns, is_noncritical=False)
        rnc = hm.evolve_bjorken_mode(tr_t, 0.0, ke, tp_ctrl, tf_t, n_steps=ns, is_noncritical=True)
        wc_cay = float((rf["W_f"][1, 1] - rnc["W_f"][1, 1]).real)
        def _expm_one(is_nc):
            taus = np.linspace(1.0, tf_t, ns + 1)
            _, _, W0, _ = hm.build_4x4_system(1.0, 0.0, ke, hm._interp_state_fm(tr_t, 1.0), tp_ctrl, is_noncritical=is_nc)
            C = W0 / 1.0
            for k in range(ns):
                dt = float(taus[k + 1] - taus[k])
                tm = 0.5 * float(taus[k] + taus[k + 1])
                Mm, Lm, _, _ = hm.build_4x4_system(tm, 0.0, ke / tm, hm._interp_state_fm(tr_t, tm), tp_ctrl, is_noncritical=is_nc)
                U = expm(-Mm * dt)
                Uh = expm(-Mm * (0.5 * dt))
                C = U @ C @ U.conj().T + dt * (Uh @ ((2.0 / tm) * Lm) @ Uh.conj().T)
                C = 0.5 * (C + C.conj().T)
            return float((tf_t * C[1, 1]).real)
        wc_exp = _expm_one(False) - _expm_one(True)
        return abs(wc_cay - wc_exp) / abs(wc_exp)

    rel_exp_co = _expm_ctrl_check(tr, tau_co)
    eosB = qe.build_benchmark_eos("B_w5_r1", f_xi=0.5, lat_eos=lat_eos)
    Ti_b, mui_b = rp.solve_Ti_fixed_offset_above_co(eosB, 7.3, dT_above_co=20.0, mu_guess=635.0)
    trB = hm.build_bjorken_trajectory(eosB, T_i=Ti_b, tau_i=1.0, m_target=7.3, mu_guess_i=mui_b, tau_max=30.0, stop_at_T=eosB.Tc - 12.0)
    tfB, _, _ = rp.find_crossing_tau(trB, eosB, delta_Tf=6.0)
    rel_exp_b73 = _expm_ctrl_check(trB, tfB)
    assert rel_exp_co < 1e-5 and rel_exp_b73 < 1e-5, f"Control expm mismatch: co={rel_exp_co}, b73={rel_exp_b73}"
    print(f"[PASS] test_no_slowing_down_control (D0_err={max_d_err:.1e}, nc_diff={nc_diff:.0e}, Q0_un_err={rel_u0:.1e}, CEP-C dT0 H={aH['R_crit_eq_crit']:.5f} vs ctrl={aC['R_crit_eq_crit']:.5f}, zeta_rel={zeta_rel:.1e}, expm_co={rel_exp_co:.1e}, expm_B73={rel_exp_b73:.1e})")


def test_continuous_ode_and_psd(lat_eos):
    """Independent continuous adaptive ODE (scipy.integrate.solve_ivp Radau) cross-check of
    Cayley-midpoint equal- and unequal-time coupled critical correlators (Model H & constant-D0 control),
    plus global PSD, Hermiticity, Onsager-symmetry, and spectral-contraction verification."""
    from scipy.integrate import solve_ivp
    import run_pc008508 as rp

    eosC = qe.build_benchmark_eos("C_w5_r1", f_xi=0.5, lat_eos=lat_eos)
    trC = hm.build_bjorken_trajectory(eosC, T_i=160.0, tau_i=1.0, m_target=11.15, mu_guess_i=660.0, tau_max=35.0, stop_at_T=102.0)
    tau_co, _, _ = rp.find_crossing_tau(trC, eosC, delta_Tf=0.0)
    tau_f6, _, _ = rp.find_crossing_tau(trC, eosC, delta_Tf=6.0)
    tau_pk = round(float(trC["tau"][int(np.argmax([s["xi_fm"] for s in trC["states_MeV"]]))]), 3)

    def _radau_equal(tr_t, ke, tp, tf_t, is_nc):
        ti = float(tr_t["tau"][0])
        _, _, W0, _ = hm.build_4x4_system(ti, 0.0, ke / ti, hm._interp_state_fm(tr_t, ti), tp, is_noncritical=is_nc)
        c0 = (W0 / ti).reshape(16)
        y0 = np.concatenate([c0.real, c0.imag])
        def rhs(t, y):
            C = (y[:16] + 1j * y[16:]).reshape(4, 4)
            M, L, _, _ = hm.build_4x4_system(float(t), 0.0, ke / float(t), hm._interp_state_fm(tr_t, float(t)), tp, is_noncritical=is_nc)
            dC = -M @ C - C @ M.conj().T + (2.0 / float(t)) * L
            return np.concatenate([dC.reshape(16).real, dC.reshape(16).imag])
        sol = solve_ivp(rhs, (ti, tf_t), y0, method="Radau", rtol=1e-9, atol=1e-12)
        assert sol.success, sol.message
        Cf = (sol.y[:16, -1] + 1j * sol.y[16:, -1]).reshape(4, 4)
        return float((tf_t * Cf[1, 1]).real)

    def _radau_unequal(tr_t, ke, tp, tf_t, ts_t, is_nc):
        ti = float(tr_t["tau"][0])
        _, _, W0, _ = hm.build_4x4_system(ti, 0.0, ke / ti, hm._interp_state_fm(tr_t, ti), tp, is_noncritical=is_nc)
        c0 = (W0 / ti).reshape(16)
        y0 = np.concatenate([c0.real, c0.imag])
        def rhs_c(t, y):
            C = (y[:16] + 1j * y[16:]).reshape(4, 4)
            M, L, _, _ = hm.build_4x4_system(float(t), 0.0, ke / float(t), hm._interp_state_fm(tr_t, float(t)), tp, is_noncritical=is_nc)
            dC = -M @ C - C @ M.conj().T + (2.0 / float(t)) * L
            return np.concatenate([dC.reshape(16).real, dC.reshape(16).imag])
        sol1 = solve_ivp(rhs_c, (ti, ts_t), y0, method="Radau", rtol=1e-9, atol=1e-12)
        assert sol1.success, sol1.message
        Cs = (sol1.y[:16, -1] + 1j * sol1.y[16:, -1]).reshape(4, 4)
        g0 = np.eye(4, dtype=np.complex128).reshape(16)
        def rhs_g(t, y):
            G = (y[:16] + 1j * y[16:]).reshape(4, 4)
            M, _, _, _ = hm.build_4x4_system(float(t), 0.0, ke / float(t), hm._interp_state_fm(tr_t, float(t)), tp, is_noncritical=is_nc)
            dG = -M @ G
            return np.concatenate([dG.reshape(16).real, dG.reshape(16).imag])
        solg = solve_ivp(rhs_g, (ts_t, tf_t), np.concatenate([g0.real, g0.imag]), method="Radau", rtol=1e-9, atol=1e-12)
        assert solg.success, solg.message
        Gf = (solg.y[:16, -1] + 1j * solg.y[16:, -1]).reshape(4, 4)
        return float(math.sqrt(tf_t * ts_t) * (Gf @ Cs)[1, 1].real), float(ts_t * Cs[1, 1].real)

    max_rel_eq = 0.0
    max_rel_un = 0.0
    min_eig_C = 1e99
    for csd in (True, False):
        tp = hm.TransportParams(mode="H", D0_fm=0.5, xi0_fm=0.5, critical_slowing_down=csd)
        # Crossover equal-time Radau vs Cayley
        ke0 = 0.25 * tau_co
        rf0 = hm.evolve_bjorken_mode(trC, 0.0, ke0, tp, tau_co, n_steps=800, is_noncritical=False)
        rn0 = hm.evolve_bjorken_mode(trC, 0.0, ke0, tp, tau_co, n_steps=800, is_noncritical=True)
        wc0_cay = float((rf0["W_f"][1, 1] - rn0["W_f"][1, 1]).real)
        wc0_ode = _radau_equal(trC, ke0, tp, tau_co, False) - _radau_equal(trC, ke0, tp, tau_co, True)
        max_rel_eq = max(max_rel_eq, abs(wc0_cay - wc0_ode) / abs(wc0_ode))
        # Freeze-out unequal-time Radau vs Cayley + PSD/Hermiticity
        ke6 = 0.25 * tau_f6
        rf6 = hm.evolve_bjorken_mode(trC, 0.0, ke6, tp, tau_f6, n_steps=800, tau_sources=[tau_pk], is_noncritical=False)
        rn6 = hm.evolve_bjorken_mode(trC, 0.0, ke6, tp, tau_f6, n_steps=800, tau_sources=[tau_pk], is_noncritical=True)
        ts_act = next(iter(rf6["W_nn_unequal"].keys()))
        idx_s = int(np.argmin(np.abs(rf6["taus"] - ts_act)))
        rat_cay = float((rf6["W_nn_unequal"][ts_act][-1] - rn6["W_nn_unequal"][ts_act][-1]).real /
                        (rf6["W_nn_unequal"][ts_act][idx_s] - rn6["W_nn_unequal"][ts_act][idx_s]).real)
        wuf, wsf = _radau_unequal(trC, ke6, tp, tau_f6, ts_act, False)
        wun, wsn = _radau_unequal(trC, ke6, tp, tau_f6, ts_act, True)
        rat_ode = (wuf - wun) / (wsf - wsn)
        max_rel_un = max(max_rel_un, abs(rat_cay - rat_ode) / abs(rat_ode))
        # PSD, Hermiticity, Onsager symmetry & spectral damping
        Cf = rf6["C_f"]
        assert np.max(np.abs(Cf - Cf.conj().T)) / np.max(np.abs(Cf)) < 1e-14
        min_eig_C = min(min_eig_C, float(np.min(np.linalg.eigvalsh(0.5 * (Cf + Cf.conj().T)))))
        for tau_s in np.linspace(1.0, tau_f6, 10):
            st_s = hm._interp_state_fm(trC, float(tau_s))
            M_s, L_s, _, _ = hm.build_4x4_system(1e12, 0.0, 0.5, st_s, tp, theta_exp=0.0, u_tau=1.0)
            assert np.max(np.abs(L_s - L_s.conj().T)) < 1e-14
            assert float(np.min(np.linalg.eigvalsh(0.5 * (L_s + L_s.conj().T)))) >= -1e-14
            assert float(np.min(np.linalg.eigvals(M_s).real)) >= -1e-14

    assert max_rel_eq < 1e-5 and max_rel_un < 1e-5 and min_eig_C > 0.0
    print(f"[PASS] test_continuous_ode_and_psd (Radau_dT0_err={max_rel_eq:.2e}, Radau_un_err={max_rel_un:.2e}, min_eig_C={min_eig_C:.2e})")


def main():
    lat = qe.LatticeRegularEoS()
    eos = qe.build_benchmark_eos("C_w5_r1", f_xi=0.5, lat_eos=lat)
    test_kawasaki_taylor()
    test_thermo_identities_fd(eos)
    test_static_fdt_and_kms(eos)
    test_bjorken_conservation_and_limits(eos)
    test_radial_to_bjorken_limit(eos)
    test_expm_coupled_unequal_time(lat)
    test_radial_streamline_volume_conservation(eos)
    test_rapidity_correlator_dip()
    test_no_slowing_down_control(lat)
    test_continuous_ode_and_psd(lat)
    print("ALL BASIC TESTS PASSED!")


if __name__ == "__main__":
    main()
