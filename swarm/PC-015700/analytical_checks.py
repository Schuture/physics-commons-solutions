#!/usr/bin/env python3
"""
Experiment 0: Exact verification of analytical results for PC-015700.
  (0a) Exact algebraic identities for WWW and WWS interaction coefficients
       (energy, total pseudomomentum, P_+, P_-, P_m, Greenspan property at k=q).
  (0b) Exact uniform-shear Kelvin shearing-wave ODE:
         d^2 b / dtau^2 + Ri / (1 + tau^2) * b = 0,
       comparing reversible adiabatic dressing |P_-|/P_+ vs sin^2(theta)/(16*Ri)
       and irreversible asymptotic mode conversion |P_-(+inf)|/P_+(-inf) vs Ri.
  (0c) Exact resonant (+, +, -) PSI triad in full nonlinear dynamics:
       demonstrating that pure W-W-W transfers P_+ <-> P_- at O(Fr * N)
       while conserving P_+ + P_- identically, and checking growth rate vs theory.
  (0d) Exact inviscid unforced DNS conservation test (E and P_tot) with dt convergence.
"""
import json
import os
import numpy as np
from scipy.integrate import solve_ivp


def check_algebraic_identities():
    rng = np.random.default_rng(42)
    # 1. WWW triad: k1 + k2 + k3 = 0, all kx != 0
    max_e_err = 0.0
    max_p_err = 0.0
    max_mr_err = 0.0
    for _ in range(200):
        k1 = np.array([int(rng.integers(1, 10)), int(rng.integers(-10, 11))], dtype=float)
        k2 = np.array([int(rng.integers(-10, 10)), int(rng.integers(-10, 11))], dtype=float)
        if k2[0] == 0:
            k2[0] = 1.0
        k3 = -(k1 + k2)
        if k3[0] == 0:
            continue
        ks = [k1, k2, k3]
        kmags = [np.linalg.norm(k) for k in ks]
        sigs = [int(rng.choice([-1, 1])) for _ in range(3)]
        N = 7.3
        # Cyclic cross product k2 x k3 = k3 x k1 = k1 x k2
        cross = k2[0] * k3[1] - k2[1] * k3[0]
        Sigma = sum(s * km for s, km in zip(sigs, kmags))
        Vs = []
        for j in range(3):
            l, m = (j + 1) % 3, (j + 2) % 3
            Vj = cross / (4.0 * np.sqrt(2.0) * kmags[0] * kmags[1] * kmags[2]) * (
                sigs[m] * kmags[m] - sigs[l] * kmags[l]
            ) * Sigma
            Vs.append(Vj)
        e_res = abs(sum(Vs)) / (sum(abs(v) for v in Vs) + 1e-30)
        p_res = abs(sum(s * km * v for s, km, v in zip(sigs, kmags, Vs))) / (
            sum(km * abs(v) for km, v in zip(kmags, Vs)) + 1e-30
        )
        max_e_err = max(max_e_err, e_res)
        max_p_err = max(max_p_err, p_res)

    # Check Manley-Rowe on an exact resonant (+, +, -) triad
    # Find (k1, k2, k3) with k1 + k2 + k3 = 0 and w1 + w2 + w3 = 0 for (+, +, -)
    # Take k1 = (1, 1), k2 = (-3, kz2), k3 = (2, -1-kz2), solve cos1 + cos2 - cos3 = 0
    k1 = np.array([1.0, 1.0])
    from scipy.optimize import brentq
    def res_fn(kz2):
        k2 = np.array([-3.0, kz2])
        k3 = -(k1 + k2)
        return (k1[0] / np.linalg.norm(k1)
                + k2[0] / np.linalg.norm(k2)
                - k3[0] / np.linalg.norm(k3))
    kz2_root = brentq(res_fn, 0.5, 20.0)
    k2 = np.array([-3.0, kz2_root])
    k3 = -(k1 + k2)
    N = 10.0
    sigs = [1, 1, -1]
    kmags = [np.linalg.norm(k) for k in [k1, k2, k3]]
    ws = [s * N * k[0] / km for s, k, km in zip(sigs, [k1, k2, k3], kmags)]
    cross = k2[0] * k3[1] - k2[1] * k3[0]
    Sigma = sum(s * km for s, km in zip(sigs, kmags))
    Vs = [
        cross / (4.0 * np.sqrt(2.0) * kmags[0] * kmags[1] * kmags[2]) * (
            sigs[(j + 2) % 3] * kmags[(j + 2) % 3] - sigs[(j + 1) % 3] * kmags[(j + 1) % 3]
        ) * Sigma
        for j in range(3)
    ]
    ratios = [v / w for v, w in zip(Vs, ws)]
    max_mr_err = max(abs(r - ratios[0]) / abs(ratios[0]) for r in ratios)

    # Check exact WWS identities (same-sign and opposite-sign, U and B)
    max_wws_p_same_err = 0.0
    max_wws_p_opp_err = 0.0
    max_wws_b_same_err = 0.0
    for _ in range(100):
        kx = float(rng.integers(1, 12))
        kz = float(rng.integers(-12, 13))
        m = float(rng.integers(-6, 7))
        if m == 0:
            m = 1.0
        k = np.hypot(kx, kz)
        q = np.hypot(kx, kz - m)
        N = 5.0
        for sig in (+1, -1):
            # Same-sign U
            W_kq = -0.5j * kx * ((q**2 - m**2) / (k * q) + 1.0)
            W_qk = -0.5j * kx * ((k**2 - m**2) / (k * q) + 1.0)
            lhs = (sig / N) * (k * W_kq + q * np.conj(W_qk))
            wq = sig * N * kx / q
            wk = sig * N * kx / k
            rhs = 0.5j * m**2 / N**2 * (wq - wk)
            max_wws_p_same_err = max(max_wws_p_same_err, abs(lhs - rhs) / (abs(W_kq) * k / N + 1e-30))

            # Opposite-sign U
            W_kq_o = -0.5j * kx * ((q**2 - m**2) / (k * q) - 1.0)
            W_qk_o = -0.5j * kx * ((k**2 - m**2) / (k * q) - 1.0)
            lhs_o = (sig / N) * (k * W_kq_o - q * np.conj(W_qk_o))
            rhs_o = 0.5j * sig * kx * m**2 / N * (1.0 / q + 1.0 / k)
            max_wws_p_opp_err = max(max_wws_p_opp_err, abs(lhs_o - rhs_o) / (abs(W_kq_o) * k / N + 1e-30))

            # Same-sign B
            WB_kq = -0.5j * kx / q * sig
            WB_qk = -0.5j * kx / k * sig
            lhs_b = (sig / N) * (k * WB_kq + q * np.conj(WB_qk))
            rhs_b = 0.5j * kx * (q**2 - k**2) / (N * k * q)
            max_wws_b_same_err = max(max_wws_b_same_err, abs(lhs_b - rhs_b) / (abs(WB_kq) * k / N + 1e-30))

    # Greenspan analogue at q = k (m = 2*kz)
    kx, kz = 3.0, 5.0
    m = 2.0 * kz
    k = np.hypot(kx, kz)
    q = np.hypot(kx, kz - m)
    W_kq = -0.5j * kx * ((q**2 - m**2) / (k * q) + 1.0)
    W_qk = -0.5j * kx * ((k**2 - m**2) / (k * q) + 1.0)
    greenspan_U = abs(W_kq + np.conj(W_qk))
    WB_kq = -0.5j * kx / q
    WB_qk = -0.5j * kx / k
    greenspan_B = abs(WB_kq + np.conj(WB_qk))

    return {
        "max_www_energy_rel_err": float(max_e_err),
        "max_www_pseudomomentum_rel_err": float(max_p_err),
        "resonant_ppm_triad": {
            "k1": k1.tolist(), "k2": k2.tolist(), "k3": k3.tolist(),
            "freqs_over_N": [w / N for w in ws],
            "Vs": [float(v) for v in Vs],
            "manley_rowe_rel_err": float(max_mr_err),
        },
        "max_wws_p_same_U_rel_err": float(max_wws_p_same_err),
        "max_wws_p_opp_U_rel_err": float(max_wws_p_opp_err),
        "max_wws_p_same_B_rel_err": float(max_wws_b_same_err),
        "greenspan_U_at_q_eq_k": float(greenspan_U),
        "greenspan_B_at_q_eq_k": float(greenspan_B),
    }


def uniform_shear_scattering():
    """
    Solve the exact Kelvin shearing-wave system in uniform shear U(z) = S z, B = 0:
      d a_+ / dtau = -i * sqrt(Ri / (1+tau^2)) * a_+ + beta * (a_+ + a_-)
      d a_- / dtau = +i * sqrt(Ri / (1+tau^2)) * a_- + beta * (a_+ + a_-)
    where tau = S*t - kz0/kx = -kz(t)/kx, beta = -tau / (2*(1+tau^2)).
    Equivalently, buoyancy satisfies the exact Legendre ODE at imaginary argument:
      d/dtau [ (1 + tau^2) db/dtau ] + Ri * b = 0,
    whose exact branch-conversion (over-reflection) law across tau = -inf -> +inf is:
      |P_-(+inf)| / P_+(-inf) = 1 / sinh^2(pi * mu),   P_+(+inf) / P_+(-inf) = coth^2(pi * mu),
      mu = sqrt(Ri - 1/4)   (for Ri > 1/4).
    Also verify exact conservation of P_+ + P_- = const and reversible resting-frame
    adiabatic dressing |P_-|/P_+ ~ sin^2(theta)/(16*Ri) = tau^2/(16*Ri*(1+tau^2)).
    """
    results = []
    tau_max = 150.0
    for Ri in [0.5, 1.0, 2.0, 4.0, 6.25, 9.0, 12.25, 16.0]:
        mu = np.sqrt(Ri - 0.25)
        N = np.sqrt(Ri)

        def rhs(tau, y):
            ap = y[0] + 1j * y[1]
            am = y[2] + 1j * y[3]
            w = np.sqrt(Ri / (1.0 + tau**2))
            beta = -tau / (2.0 * (1.0 + tau**2))
            dap = -1j * w * ap + beta * (ap + am)
            dam = +1j * w * am + beta * (ap + am)
            return [dap.real, dap.imag, dam.real, dam.imag]

        def frob_b(s, alpha):
            # Exact asymptotic series for (1+s^2) b'' + 2s b' + Ri b = 0
            c = [1.0 + 0j]
            for n in range(1, 20):
                a = alpha - 2 * n
                ap_prev = a + 2
                c.append(-ap_prev * (ap_prev - 1) * c[-1] / (a * (a + 1) + Ri))
            bv = sum(cn * s**(-2 * n) for n, cn in enumerate(c)) * s**alpha
            db_ds = sum(cn * (alpha - 2 * n) * s**(-2 * n - 1) for n, cn in enumerate(c)) * s**alpha
            return bv, db_ds

        def vec_from_b(tau, bv, db_dtau):
            k = np.sqrt(1.0 + tau**2)
            # d_tau b = -i * kx * N^2 * psi (with kx=1, S=1, N=sqrt(Ri)) => psi = i * d_tau b / N^2
            psi_w = 1j * db_dtau / (N**2)
            return np.array([(k * psi_w + bv / N) / np.sqrt(2.0),
                             (k * psi_w - bv / N) / np.sqrt(2.0)], dtype=complex)

        # Incoming pure + branch at tau = -tau_max (s = +tau_max, alpha = -0.5 + i*mu => d/dtau ~ -i*w)
        bv0, db0_s = frob_b(tau_max, -0.5 + 1j * mu)
        v0 = vec_from_b(-tau_max, bv0, -db0_s)
        k_over_N_0 = np.sqrt(1.0 + tau_max**2) / N
        P0_val = 0.5 * k_over_N_0 * (abs(v0[0])**2 - abs(v0[1])**2)
        v0 = v0 / np.sqrt(P0_val)

        taus_eval = np.linspace(-tau_max, tau_max, 3001)
        sol = solve_ivp(rhs, (-tau_max, tau_max), [v0[0].real, v0[0].imag, v0[1].real, v0[1].imag],
                        t_eval=taus_eval, method="DOP853", rtol=1e-13, atol=1e-15)
        ap = sol.y[0] + 1j * sol.y[1]
        am = sol.y[2] + 1j * sol.y[3]
        k_over_N = np.sqrt(1.0 + taus_eval**2) / N
        Pp = 0.5 * k_over_N * np.abs(ap)**2
        Pm = -0.5 * k_over_N * np.abs(am)**2
        max_p_drift = float(np.max(np.abs((Pp + Pm) - 1.0)))

        # Outgoing exact Frobenius decomposition at tau = +tau_max
        bp, dbp = frob_b(tau_max, -0.5 - 1j * mu)
        bm, dbm = frob_b(tau_max, -0.5 + 1j * mu)
        vp_out = vec_from_b(+tau_max, bp, dbp)
        vm_out = vec_from_b(+tau_max, bm, dbm)
        coeffs = np.linalg.solve(np.column_stack([vp_out, vm_out]), np.array([ap[-1], am[-1]]))
        Pp_n = 0.5 * k_over_N[-1] * (abs(vp_out[0])**2 - abs(vp_out[1])**2)
        Pm_n = 0.5 * k_over_N[-1] * (abs(vm_out[0])**2 - abs(vm_out[1])**2)
        Pp_out_irrev = float(abs(coeffs[0])**2 * Pp_n)
        Pm_out_irrev = float(abs(coeffs[1])**2 * Pm_n)

        csch2 = float(1.0 / np.sinh(np.pi * mu)**2)
        coth2 = float(1.0 / np.tanh(np.pi * mu)**2)
        Pm_dress_end = float(abs(Pm[-1]))
        pred_dress = 1.0 / (16.0 * Ri)

        results.append({
            "Ri": Ri,
            "mu": float(mu),
            "S_over_N": float(1.0 / np.sqrt(Ri)),
            "max_P_drift": max_p_drift,
            "abs_Pm_end_restframe": Pm_dress_end,
            "pred_dressing_1_over_16Ri": pred_dress,
            "dressing_ratio": Pm_dress_end / pred_dress,
            "abs_Pm_irrev_out": abs(Pm_out_irrev),
            "Pp_irrev_out": Pp_out_irrev,
            "exact_csch2_pi_mu": csch2,
            "exact_coth2_pi_mu": coth2,
            "irrev_ratio_to_csch2": float(abs(Pm_out_irrev) / csch2),
            "log_ratio_to_exp_minus_2pi_mu": float(np.log(max(abs(Pm_out_irrev), 1e-300)) + 2.0 * np.pi * mu),
        })
    return results


def exact_psi_triad_test():
    """
    Integrate the full 2D Boussinesq pseudospectral equations initialized with
    an exact resonant (+, +, -) triad (pump + small seeds) to show that pure
    W-W-W exchanges P_+ <-> P_- while conserving P_+ + P_- and E!
    Use a periodic lattice box [0, Lx] x [0, Lz] where we find an exact (or near-exact)
    integer triad (k1, k2, k3) with k1+k2+k3=0 and w1+w2+w3 ~ 0 for (+, +, -)!
    Wait: use aspect ratio Lz = Lx / gamma_z to hit EXACT resonance on integer indices!
    """
    from scipy.optimize import brentq
    # Integer mode indices: k1=(1,1), k2=(-3,2), k3=(2,-3), physical kz = m / aspect
    # Wait: test (+, +, -) resonance: kx1/k1 + kx2/k2 - kx3/k3 = 0
    # k1 = (1, 1*a), k2 = (-3, 2*a), k3 = (2, -3*a)
    def res_fn(a):
        return (1.0 / np.hypot(1.0, 1.0 * a)
                - 3.0 / np.hypot(-3.0, 2.0 * a)
                - 2.0 / np.hypot(2.0, -3.0 * a))
    # Check signs: a=0: 1 - 1 - 1 = -1. Need |kx2|/k2 + |kx3|/k3 = kx1/k1? No, that's impossible if kx1=1!
    # We need kx1/k1 + kx2/k2 - kx3/k3 = 0 with kx1>0, kx2<0, kx3>0
    # So kx1/k1 = |kx2|/k2 + kx3/k3 => |kx2| > kx1! Take k1=(2, 1*a), k2=(-3, 3*a), k3=(1, -4*a)
    def res_fn2(a):
        return (2.0 / np.hypot(2.0, 1.0 * a)
                - 3.0 / np.hypot(-3.0, 3.0 * a)
                - 1.0 / np.hypot(1.0, -4.0 * a))
    # At a=0: 1 - 1 - 1 = -1. At a=10: 2/10.2 - 3/30.1 - 1/40.0 > 0!
    a_res = brentq(res_fn2, 0.5, 10.0)
    k1 = np.array([2.0, 1.0 * a_res])
    k2 = np.array([-3.0, 3.0 * a_res])
    k3 = np.array([1.0, -4.0 * a_res])
    sigs = [1, 1, -1]
    N = 10.0
    kmags = [np.linalg.norm(k) for k in [k1, k2, k3]]
    ws = [s * N * k[0] / km for s, k, km in zip(sigs, [k1, k2, k3], kmags)]
    cross = k2[0] * k3[1] - k2[1] * k3[0]
    Sigma = sum(s * km for s, km in zip(sigs, kmags))
    Vs = [
        cross / (4.0 * np.sqrt(2.0) * kmags[0] * kmags[1] * kmags[2]) * (
            sigs[(j + 2) % 3] * kmags[(j + 2) % 3] - sigs[(j + 1) % 3] * kmags[(j + 1) % 3]
        ) * Sigma
        for j in range(3)
    ]
    # Note: in our Fourier convention a_k + a_{-k}:
    # d/dt a_1* = V1 * 2 * a2 * a3? Let's check factor of 2 by direct 3-mode ODE vs full Boussinesq DNS!
    # In exact 2D Boussinesq sum_{p+q=k} C_{k,p,q} a_p a_q, for k = -k1 = k2 + k3, BOTH (k2,k3) and (k3,k2) appear,
    # and C is symmetrized (we had 1/2 in front of sum, so 2*(1/2) = 1 => coefficient IS 2*Vj or Vj!).
    # We'll measure directly using the EXACT 2D pseudospectral DNS!
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from dns_2d_boussinesq import Boussinesq2D

    # Exact aspect ratio Lz = 2*pi / a_res, Lx = 2*pi
    sim = Boussinesq2D(Nx=32, Nz=32, Lx=2*np.pi, Lz=2*np.pi / a_res, N=N,
                       r=0.0, rm=0.0, nu4=0.0, dealias=True, mode="NL")
    # Initialize pump k1 (+ branch) with energy E1 = 1e-3, tiny seeds in k2 (+) and k3 (-)
    E1 = 1e-3
    ap = np.zeros((sim.Nz, sim.Nx // 2 + 1), dtype=complex)
    am = np.zeros((sim.Nz, sim.Nx // 2 + 1), dtype=complex)
    # Note: in rfft2, kx >= 0; mode k1=(2, 1) -> ix=2, iz=1
    # -k2 = (3, -3) -> ix=3, iz=-3 (since a_k2^+ = (a_{-k2}^+)*)
    # k3 = (1, -4) -> ix=1, iz=-4 (branch -)
    # Energy of mode kx>0 is |a_k|^2 (counting +k and -k, each 0.5*|a_k|^2)!
    amp1 = np.sqrt(E1)
    ap[1, 2] = amp1
    ap[-3, 3] = 1e-4 * amp1
    am[-4, 1] = 1e-4 * amp1
    sim.set_wave_amplitudes(ap, am, np.zeros(sim.Nz, dtype=complex), np.zeros(sim.Nz, dtype=complex))

    # Predicted linear growth rate: d(a2*)/dt = 2*V2*a1*a3, d(a3)/dt = 2*V3*a1* * a2*
    gamma_th = 2.0 * np.sqrt(Vs[1] * Vs[2]) * amp1
    dt = 0.02
    t_end = 260.0
    nsteps = int(np.ceil(t_end / dt))
    ts, Pps, Pms, Pms_mean, Es = [], [], [], [], []
    for step in range(nsteps + 1):
        if step % max(1, nsteps // 100) == 0:
            d = sim.diagnostics()
            ts.append(sim.t)
            Pps.append(d["P_plus"])
            Pms.append(d["P_minus"])
            Pms_mean.append(d["P_mean"])
            Es.append(d["E_tot"])
        if step < nsteps:
            sim.step_ifrk4(dt, forcing=None)

    ts = np.array(ts)
    Pps = np.array(Pps)
    Pms = np.array(Pms)
    Es = np.array(Es)
    Ptot = Pps + Pms + np.array(Pms_mean)
    # Fit growth rate of |P_-(t)| during pure linear exponential growth phase
    abs_pm = np.abs(Pms)
    mask = (ts >= 40.0) & (ts <= 200.0)
    if mask.sum() >= 5:
        slope = np.polyfit(ts[mask], np.log(abs_pm[mask]), 1)[0]
        gamma_meas = 0.5 * slope  # since P_- ~ |a_3|^2 ~ exp(2*gamma*t)
    else:
        gamma_meas = float("nan")
    # Also check ratio Delta P_+ / Delta P_-
    dPp = Pps[-1] - Pps[0]
    dPm = Pms[-1] - Pms[0]
    return {
        "aspect_a_res": float(a_res),
        "k1": k1.tolist(), "k2": k2.tolist(), "k3": k3.tolist(),
        "resonance_mismatch_over_N": float(sum(ws) / N),
        "Vs": [float(v) for v in Vs],
        "V2_times_V3_positive": bool(Vs[1] * Vs[2] > 0),
        "E1_init": E1,
        "Fr_pump": float(np.sqrt(2.0 * E1) * kmags[0] / N),
        "gamma_theory_2sqrtV2V3_a1": float(gamma_th),
        "gamma_measured_dns": float(gamma_meas),
        "gamma_ratio_meas_over_2sqrtV2V3": float(gamma_meas / gamma_th),
        "P_plus_init": float(Pps[0]),
        "P_plus_final": float(Pps[-1]),
        "P_minus_init": float(Pms[0]),
        "P_minus_final": float(Pms[-1]),
        "Delta_Pp_over_Delta_Pm": float(dPp / dPm) if abs(dPm) > 0 else float("nan"),
        "max_E_rel_drift": float(np.max(np.abs(Es - Es[0])) / Es[0]),
        "max_Ptot_rel_drift": float(np.max(np.abs(Ptot - Ptot[0])) / abs(Ptot[0])),
        "max_Pmean_over_Pp0": float(np.max(np.abs(Pms_mean)) / Pps[0]),
        "t_final": float(ts[-1]),
    }


def inviscid_conservation_test():
    """Verify exact inviscid conservation of E and P_tot in full 2D DNS across dt and resolution."""
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from dns_2d_boussinesq import Boussinesq2D

    rng = np.random.default_rng(123)
    table = []
    # Random smooth initial condition in modes |k| <= 6, including shear + buoyancy + waves
    for res in [32, 64, 96]:
        for dt in [0.04, 0.02, 0.01]:
            if res == 96 and dt == 0.04:
                continue
            sim = Boussinesq2D(Nx=res, Nz=res, Lx=2*np.pi, Lz=2*np.pi, N=10.0,
                               r=0.0, rm=0.0, nu4=0.0, dealias=True, mode="NL")
            rng_local = np.random.default_rng(123)
            ap = np.zeros((res, res // 2 + 1), dtype=complex)
            am = np.zeros((res, res // 2 + 1), dtype=complex)
            for ix in range(1, 6):
                for iz in range(-5, 6):
                    if np.hypot(ix, iz) <= 5.5:
                        ap[iz % res, ix] = 0.05 * (rng_local.standard_normal() + 1j * rng_local.standard_normal())
                        am[iz % res, ix] = 0.03 * (rng_local.standard_normal() + 1j * rng_local.standard_normal())
            U_hat = np.zeros(res, dtype=complex)
            B_hat = np.zeros(res, dtype=complex)
            U_hat[1] = 0.15 + 0.05j
            U_hat[-1] = np.conj(U_hat[1])
            U_hat[2] = -0.05 + 0.03j
            U_hat[-2] = np.conj(U_hat[2])
            B_hat[2] = 0.4 + 0.2j
            B_hat[-2] = np.conj(B_hat[2])
            sim.set_wave_amplitudes(ap, am, U_hat, B_hat)
            d0 = sim.diagnostics()
            t_end = 4.0
            nsteps = int(round(t_end / dt))
            max_e = 0.0
            max_p = 0.0
            for _ in range(nsteps):
                sim.step_rk4(dt, forcing=None)
                d = sim.diagnostics()
                max_e = max(max_e, abs(d["E_tot"] - d0["E_tot"]) / d0["E_tot"])
                max_p = max(max_p, abs(d["P_tot"] - d0["P_tot"]) / abs(d0["P_tot"]))
            # Also verify exact budget sum vs finite-difference RHS at t_end
            b = sim.compute_budgets()
            table.append({
                "res": res,
                "dt": dt,
                "E0": float(d0["E_tot"]),
                "P0": float(d0["P_tot"]),
                "max_E_rel_err": float(max_e),
                "max_P_rel_err": float(max_p),
                "P_plus_rel_change": float((d["P_plus"] - d0["P_plus"]) / abs(d0["P_plus"])),
                "P_minus_rel_change": float((d["P_minus"] - d0["P_minus"]) / abs(d0["P_plus"])),
                "budget_E_tot_sum": float(b["dE_tot_sum"]),
                "budget_P_tot_sum": float(b["dP_tot_sum"]),
                "budget_dPp_residual": float(b["dPp_residual"]),
                "budget_dPm_residual": float(b["dPm_residual"]),
                "budget_dEU_residual": float(b["dEU_residual"]),
                "budget_dEB_residual": float(b["dEB_residual"]),
            })
    return table


def main():
    out = {}
    out["algebraic_identities"] = check_algebraic_identities()
    print("=== (0a) Algebraic Identities ===")
    print(json.dumps(out["algebraic_identities"], indent=2))

    out["uniform_shear_scattering"] = uniform_shear_scattering()
    print("\n=== (0b) Uniform-Shear Kelvin Wave Scattering ===")
    for row in out["uniform_shear_scattering"]:
        print(f"Ri={row['Ri']:5.2f} S/N={row['S_over_N']:.3f} | "
              f"|Pm_end|/pred={row['dressing_ratio']:.4f} | "
              f"|Pm_irrev|={row['abs_Pm_irrev_out']:.3e} | "
              f"|Pm_irrev|*sinh^2(pi*mu)={row['irrev_ratio_to_csch2']:.8f} | "
              f"Pdrift={row['max_P_drift']:.2e}")

    out["resonant_psi_triad"] = exact_psi_triad_test()
    print("\n=== (0c) Resonant (+,+,-) PSI Triad in Full 2D DNS ===")
    print(json.dumps(out["resonant_psi_triad"], indent=2))

    out["inviscid_conservation"] = inviscid_conservation_test()
    print("\n=== (0d) Inviscid Conservation Table ===")
    for row in out["inviscid_conservation"]:
        print(f"N={row['res']:2d} dt={row['dt']:.3f} | "
              f"dE/E={row['max_E_rel_err']:.2e} dP/P={row['max_P_rel_err']:.2e} | "
              f"sum(dE)={row['budget_E_tot_sum']:+.2e} sum(dP)={row['budget_P_tot_sum']:+.2e} | "
              f"res(dPp,dPm,dEU,dEB)=({row['budget_dPp_residual']:.1e},{row['budget_dPm_residual']:.1e},"
              f"{row['budget_dEU_residual']:.1e},{row['budget_dEB_residual']:.1e})")

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_analytical_checks.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
