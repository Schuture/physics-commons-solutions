"""Numerical diagnostics for the magnetic Bloch and Harper-Hofstadter examples.

The finite-pulse convergence in Sec. 3 is to each filling's own Landau current.
Raw windowed harmonics include that linear signal. See Sec. 1 and Eq. (8) for
a sufficient condition on the difference between fillings.
See verify_pulse_windows.py for the two-filling, two-parameter window tests.
The stack and potential calculations also use raw finite-pulse amplitudes.
"""

from __future__ import annotations

import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hhg_solver as hs


def main() -> None:
    t_start = time.time()
    out: dict = {"units": "hbar = e = m* = omega_c = ell_B = 1 (electron charge -e)"}

    # 1. Test the discrete Hofstadter Heisenberg identity and operator inequalities
    heis_checks = []
    for q in [6, 10, 16, 24]:
        for sgn_B in [1, -1]:
            aq, tq, phi = hs.hofstadter_params(q, sgn_B)
            H, vx, vy = hs.hofstadter_bloch(q, 0.23, -0.41, sgn_B=sgn_B)
            Tx = np.zeros((q, q), dtype=np.complex128)
            for m in range(q):
                Tx[(m + 1) % q, m] = np.exp(1.0j * 0.23 * aq)
            Ty = np.diag(np.exp(1.0j * (-0.41 * aq - np.arange(q) * phi)))
            Cx = 0.5 * (Tx + Tx.conj().T)
            Cy = 0.5 * (Ty + Ty.conj().T)
            fac = np.tan(phi / 2.0) / (phi / 2.0)
            lhs_x = -1.0j * (vx @ H - H @ vx)
            rhs_x = -sgn_B * fac * 0.5 * (Cx @ vy + vy @ Cx)
            lhs_y = -1.0j * (vy @ H - H @ vy)
            rhs_y = +sgn_B * fac * 0.5 * (Cy @ vx + vx @ Cy)
            A = 2.0 * tq * (np.eye(q) - Cx)
            B = 2.0 * tq * (np.eye(q) - Cy)
            min_gap_v = float(np.min(np.linalg.eigvalsh(2.0 * H - vx @ vx - vy @ vy)))
            min_gap_AB = float(np.min(np.linalg.eigvalsh(H @ H + 0.5 * H + 0.125 * np.eye(q) - A @ A - B @ B)))
            # Positive semidefinite difference in Eq. (6), Delta=1.
            heis_checks.append({
                "q": q,
                "sgn_B": sgn_B,
                "heis_x_err": float(np.linalg.norm(lhs_x - rhs_x)),
                "heis_y_err": float(np.linalg.norm(lhs_y - rhs_y)),
                "min_eig_2H_minus_v2": min_gap_v,
                "min_eig_H2_bound_minus_A2B2": min_gap_AB,
                "tan_ratio": float(fac),
            })
    out["hofstadter_operator_checks"] = heis_checks
    print("1. Heisenberg checks max err:", max(c["heis_x_err"] for c in heis_checks),
          "min_eig(H2+H/2+1/8-A2-B2):", min(c["min_eig_H2_bound_minus_A2B2"] for c in heis_checks))

    # 2. Verify continuum Kohn ODE vs exact analytic sigma_LL(omega) for steady-state & pulse
    omega = 0.37
    E0 = 1.0
    eps = 0.5
    n_cyc = 10
    A_func, E_func, T = hs.make_smooth_pulse(E0, omega, eps, n_cyc)
    Nt = 800
    ts = np.linspace(0.0, T, Nt, endpoint=False)
    Jx_k, Jy_k = hs.solve_kohn_ode(E_func, ts, nu=2, sgn_B=1)
    # Static/adiabatic check: constant E_x -> steady J_y = (nu / 2pi) E_x (with damping)
    # Use analytic harmonic test: E(t) = (cos(w t), 0) on exact formula
    sig_xx_w = (2.0 / (2.0 * np.pi)) * (-1.0j * omega) / (1.0 - omega**2)
    sig_yx_w = (2.0 / (2.0 * np.pi)) * (1.0) / (1.0 - omega**2)
    # Check pulse harmonic components of Kohn ODE (including the free cyclotron motion)
    orders, spec_kx = hs.harmonic_spectrum(ts, Jx_k, omega, window="hann")
    _, spec_ky = hs.harmonic_spectrum(ts, Jy_k, omega, window="hann")
    target_ns = [1, 2, 3, 4, 5, 7]
    kohn_tail = {
        str(n): float(np.hypot(abs(hs.sample_harmonics(orders, spec_kx, [n])[n]),
                               abs(hs.sample_harmonics(orders, spec_ky, [n])[n])))
        for n in target_ns
    }
    # Verify exact linearity J_kohn(nu=2, E0=2.0) == 2 * J_kohn(nu=2, E0=1.0) and == 2 * J_kohn(nu=1, E0=2.0)
    _, E_func_2, _ = hs.make_smooth_pulse(2.0 * E0, omega, eps, n_cyc)
    Jx_k2, Jy_k2 = hs.solve_kohn_ode(E_func_2, ts, nu=2, sgn_B=1)
    Jx_k1, Jy_k1 = hs.solve_kohn_ode(E_func, ts, nu=1, sgn_B=1)
    lin_err_E = float(max(np.max(np.abs(Jx_k2 - 2.0 * Jx_k)), np.max(np.abs(Jy_k2 - 2.0 * Jy_k))))
    lin_err_nu = float(max(np.max(np.abs(Jx_k - 2.0 * Jx_k1)), np.max(np.abs(Jy_k - 2.0 * Jy_k1))))
    # Verify analytic steady-state response with small gamma = 0.05 vs ODE
    gamma = 0.05
    def run_damped_kohn_check():
        # dJ/dt = n_nu E + (Omega_c - gamma I) J with E = (cos wt, 0)
        # Exact analytic J(w) = n_nu * ((gamma - i w)I - Omega_c)^{-1} (1, 0)
        Mmat = np.array([[gamma - 1j * omega, 1.0], [-1.0, gamma - 1j * omega]])
        Jv = (2.0 / (2.0 * np.pi)) * np.linalg.solve(Mmat, np.array([1.0, 0.0]))
        T_ss = 200.0
        N_ss = 20000
        t_ss = np.linspace(0.0, T_ss, N_ss, endpoint=False)
        dt_ss = t_ss[1] - t_ss[0]
        y = np.zeros(2)
        def rhs_d(t, yv):
            return np.array([(2.0 / (2.0 * np.pi)) * np.cos(omega * t) - yv[1] - gamma * yv[0],
                             yv[0] - gamma * yv[1]])
        # RK4
        Jy_arr = np.zeros(N_ss)
        Jx_arr = np.zeros(N_ss)
        for m in range(N_ss):
            Jx_arr[m], Jy_arr[m] = y[0], y[1]
            t = t_ss[m]
            k1 = rhs_d(t, y)
            k2 = rhs_d(t + 0.5 * dt_ss, y + 0.5 * dt_ss * k1)
            k3 = rhs_d(t + 0.5 * dt_ss, y + 0.5 * dt_ss * k2)
            k4 = rhs_d(t + dt_ss, y + dt_ss * k3)
            y = y + (dt_ss / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        # Compare the last 4000 time samples against Re[Jv * e^{-i w t}] (check sign!)
        sl = slice(N_ss - 4000, N_ss)
        Jx_an = np.real(Jv[0] * np.exp(-1j * omega * t_ss[sl]))
        Jy_an = np.real(Jv[1] * np.exp(-1j * omega * t_ss[sl]))
        return float(max(np.max(np.abs(Jx_arr[sl] - Jx_an)), np.max(np.abs(Jy_arr[sl] - Jy_an))))

    kohn_an_err = run_damped_kohn_check()
    # Also check exact zero-frequency static Hall limit sigma_yx(0) = +nu/(2pi)
    M0 = np.array([[1e-6, 1.0], [-1.0, 1e-6]])
    Jv0 = (2.0 / (2.0 * np.pi)) * np.linalg.solve(M0, np.array([1.0, 0.0]))
    out["kohn_checks"] = {
        "linear_err_E": lin_err_E,
        "linear_err_nu": lin_err_nu,
        "damped_analytic_err": kohn_an_err,
        "sigma_yx_static_nu2": float(Jv0[1].real),
        "expected_2_over_2pi": float(2.0 / (2.0 * np.pi)),
        "pulse_harmonics_nu2": kohn_tail,
        "analytic_sig_yx_w_nu2": float(sig_yx_w),
        "analytic_sig_xx_w_nu2_imag": float(sig_xx_w.imag),
    }
    print(f"2. Kohn checks: lin_E={lin_err_E:.1e}, damped_err={kohn_an_err:.2e}, sigma_yx(0)={Jv0[1].real:.6f} (expect {2/(2*np.pi):.6f})")
    print("   Kohn pulse harmonics (nu=2):", {k: f"{v:.2e}" for k, v in kohn_tail.items()})

    # 3. Harper-Hofstadter convergence to Kohn limit as q -> inf for nu = 1, 2, 3, -2
    # Strong-field elliptical drive: E0 = 1.0, omega = 0.37 (A0 = 2.70 >> 1), eps = 0.5, 10 cycles
    qs = [6, 8, 12, 16, 24, 32]
    hof_runs = []
    fixed_currents = {}
    gapless = []
    Nk_hof = 6  # Coarse grid. See also the independent reduced-zone check.
    Nt_hof = 600
    ts_hof = np.linspace(0.0, T, Nt_hof, endpoint=False)
    for q in qs:
        aq, tq, _ = hs.hofstadter_params(q, 1)
        # FHS Chern numbers on 8x8 grid
        kxs = np.linspace(0.0, 2.0 * np.pi / (q * aq), 8, endpoint=False)
        kys = np.linspace(0.0, 2.0 * np.pi / aq, 8, endpoint=False)
        KX, KY = np.meshgrid(kxs, kys, indexing="ij")
        gx = np.exp(1.0j * 2.0 * np.pi * np.arange(q) / q)
        H_pos, _, _ = hs.hofstadter_bloch(q, KX, KY, sgn_B=1)
        H_neg, _, _ = hs.hofstadter_bloch(q, KX, KY, sgn_B=-1)
        for nu in [1, 2, 3, -2]:
            sgn_B = 1 if nu > 0 else -1
            n_occ = abs(nu)
            H_chk = H_pos if sgn_B == 1 else H_neg
            if q == 6 and nu == 3:
                # A gapless subspace does not have a well-defined FHS Chern number.
                eigs = np.linalg.eigvalsh(H_chk)
                g = float(np.min(eigs[..., n_occ] - eigs[..., n_occ-1]))
                assert g < 1e-12
                gapless.append({"q": q, "nu": nu, "gap": g})
                continue
            C_fhs, gap_fhs, bw_fhs = hs.fhs_chern_number(H_chk, n_occ, gluing_x=gx)
            Jx, Jy, max_E, init_gap = hs.propagate_hofstadter_current(
                q, n_occ, A_func, ts_hof, Nk=Nk_hof, sgn_B=sgn_B
            )
            fixed_currents[q, nu] = (Jx, Jy)
            Jxk, Jyk = hs.solve_kohn_ode(E_func, ts_hof, nu=nu, sgn_B=sgn_B)
            time_err = float(np.max(np.hypot(Jx - Jxk, Jy - Jyk)))
            ords, sx = hs.harmonic_spectrum(ts_hof, Jx, omega, window="hann")
            _, sy = hs.harmonic_spectrum(ts_hof, Jy, omega, window="hann")
            _, sxk = hs.harmonic_spectrum(ts_hof, Jxk, omega, window="hann")
            _, syk = hs.harmonic_spectrum(ts_hof, Jyk, omega, window="hann")
            harms = {}
            diff_harms = {}
            for n in [1, 2, 3, 5, 7]:
                hx = hs.sample_harmonics(ords, sx, [n])[n]
                hy = hs.sample_harmonics(ords, sy, [n])[n]
                hxk = hs.sample_harmonics(ords, sxk, [n])[n]
                hyk = hs.sample_harmonics(ords, syk, [n])[n]
                harms[str(n)] = float(np.hypot(abs(hx), abs(hy)))
                diff_harms[str(n)] = float(np.hypot(abs(hx - hxk), abs(hy - hyk)))
            hof_runs.append({
                "q": q,
                "nu": nu,
                "C_fhs": C_fhs,
                "gap": gap_fhs,
                "bandwidth": bw_fhs,
                "max_E_per_e": max_E,
                "time_err_vs_kohn": time_err,
                "harmonics": harms,
                "diff_harmonics_vs_kohn": diff_harms,
            })
            if nu in [2, -2] or q in [6, 16, 32]:
                print(f"   q={q:2d}, nu={nu:+d}: C={C_fhs:+.4f}, gap={gap_fhs:.3f}, err_t={time_err:.3e}, "
                      f"H1={harms['1']:.4f}, H3={harms['3']:.3e}, H5={harms['5']:.3e}, H7={harms['7']:.3e}")
    out["hofstadter_q_scaling"] = {
        "drive": {"E0": E0, "omega": omega, "eps": eps, "n_cyc": n_cyc, "A0_scale": E0 / omega},
        "Nk": Nk_hof,
        "Nt": Nt_hof,
        "runs": hof_runs,
        "excluded_gapless": gapless,
    }

    # Finite-range slopes for a time error and two *raw* bins.
    slopes = {}
    for nu in [1, 2, 3, -2]:
        sub = [r for r in hof_runs if r["nu"] == nu and r["q"] >= 8]
        lq = np.log([r["q"] for r in sub])
        lt = np.log([r["time_err_vs_kohn"] for r in sub])
        l3 = np.log([max(r["harmonics"]["3"], 1e-30) for r in sub])
        l5 = np.log([max(r["harmonics"]["5"], 1e-30) for r in sub])
        slopes[str(nu)] = {
            "slope_time_err": float(np.polyfit(lq, lt, 1)[0]),
            "slope_H3": float(np.polyfit(lq, l3, 1)[0]),
            "slope_H5": float(np.polyfit(lq, l5, 1)[0]),
        }
    out["hofstadter_loglog_slopes"] = slopes
    print("3. Log-log slopes vs q (q>=8):", slopes)

    # 3b. Two-parameter scan (eps, E0) at q = 8 vs q = 32 for nu = 2
    scan_2d = []
    for eps_s, E0_s in [(0.0, 1.0), (0.0, 1.5), (1.0, 1.0), (1.0, 1.5), (0.5, 1.5)]:
        Af, Ef, Ts = hs.make_smooth_pulse(E0_s, omega, eps_s, n_cyc)
        ts_s = np.linspace(0.0, Ts, 600, endpoint=False)
        row = {"eps": eps_s, "E0": E0_s, "A0": E0_s / omega}
        for q in [8, 16, 32]:
            Jx, Jy, _, _ = hs.propagate_hofstadter_current(q, 2, Af, ts_s, Nk=6, sgn_B=1)
            ords, sx = hs.harmonic_spectrum(ts_s, Jx, omega, window="hann")
            _, sy = hs.harmonic_spectrum(ts_s, Jy, omega, window="hann")
            Jxk, Jyk = hs.solve_kohn_ode(Ef, ts_s, nu=2, sgn_B=1)
            row[f"q{q}_time_err"] = float(np.max(np.hypot(Jx - Jxk, Jy - Jyk)))
            row[f"q{q}_H1"] = float(np.hypot(abs(hs.sample_harmonics(ords, sx, [1])[1]),
                                             abs(hs.sample_harmonics(ords, sy, [1])[1])))
            row[f"q{q}_H3"] = float(np.hypot(abs(hs.sample_harmonics(ords, sx, [3])[3]),
                                             abs(hs.sample_harmonics(ords, sy, [3])[3])))
            row[f"q{q}_H5"] = float(np.hypot(abs(hs.sample_harmonics(ords, sx, [5])[5]),
                                             abs(hs.sample_harmonics(ords, sy, [5])[5])))
        scan_2d.append(row)
    out["hofstadter_2param_scan_nu2"] = scan_2d
    print("3b. 2-param scan (eps, E0) q=32 H3:", [(r["eps"], r["E0"], f"{r['q32_H3']:.2e}") for r in scan_2d])

    # 3c. Convergence check (Nk and Nt) at q = 16, nu = 2
    conv = {}
    for Nk_c, Nt_c in [(4, 600), (6, 600), (10, 600), (6, 1200)]:
        ts_c = np.linspace(0.0, T, Nt_c, endpoint=False)
        if (Nk_c, Nt_c) == (Nk_hof, Nt_hof):
            Jx, Jy = fixed_currents[16, 2]
        else:
            Jx, Jy, _, _ = hs.propagate_hofstadter_current(16, 2, A_func, ts_c, Nk=Nk_c, sgn_B=1)
        ords, sx = hs.harmonic_spectrum(ts_c, Jx, omega, window="hann")
        _, sy = hs.harmonic_spectrum(ts_c, Jy, omega, window="hann")
        conv[f"Nk{Nk_c}_Nt{Nt_c}"] = {
            "H1": float(np.hypot(abs(hs.sample_harmonics(ords, sx, [1])[1]), abs(hs.sample_harmonics(ords, sy, [1])[1]))),
            "H3": float(np.hypot(abs(hs.sample_harmonics(ords, sx, [3])[3]), abs(hs.sample_harmonics(ords, sy, [3])[3]))),
            "H5": float(np.hypot(abs(hs.sample_harmonics(ords, sx, [5])[5]), abs(hs.sample_harmonics(ords, sy, [5])[5]))),
        }
    out["hofstadter_convergence_q16_nu2"] = conv
    print("3c. Convergence q=16, nu=2:", conv)

    # 4. Decoupled stack H_0 (+) H_LL^(q, nu) with H_0 = H_2 slice (C_0 = -2)
    # Each added block approaches its own linear signal in the window.
    H0_fn, V0_fn = hs.make_H2_slice(M0=2.0, kz=0.0)
    s_grid = np.linspace(-np.pi, np.pi, 40, endpoint=False)
    KX0, KY0 = np.meshgrid(s_grid, s_grid, indexing="ij")
    C0, gap0, bw0 = hs.fhs_chern_number(H0_fn(KX0, KY0), 1)
    # Express H0 in dimensionless momentum a0*k.  The current per area has
    # prefactor a0/a0**2, and the vector potential is a0*A in these units.
    # q=8 and 32 have a0/a_q=1 and 2, respectively, so the cells are compatible.
    a0 = np.sqrt(np.pi)/2
    def A_base(t):
        ax, ay = A_func(t)
        return a0*ax, a0*ay
    Jx0, Jy0 = hs.propagate_2band_current(H0_fn, V0_fn, A_base, ts_hof, Nk=40, area_factor=1/a0)
    ords0, sx0 = hs.harmonic_spectrum(ts_hof, Jx0, omega, window="hann")
    _, sy0 = hs.harmonic_spectrum(ts_hof, Jy0, omega, window="hann")
    base_h = {
        str(n): float(np.hypot(abs(hs.sample_harmonics(ords0, sx0, [n])[n]),
                               abs(hs.sample_harmonics(ords0, sy0, [n])[n])))
        for n in [1, 3, 5, 7]
    }
    stack_rows = []
    for nu in [-2, 0, 1, 2, 3]:
        for q in [8, 32]:
            if nu == 0:
                Jx_s, Jy_s = Jx0, Jy0
            else:
                Jxh, Jyh = fixed_currents[q, nu]
                Jx_s, Jy_s = Jx0 + Jxh, Jy0 + Jyh
            ords, sx = hs.harmonic_spectrum(ts_hof, Jx_s, omega, window="hann")
            _, sy = hs.harmonic_spectrum(ts_hof, Jy_s, omega, window="hann")
            rel_diff = {}
            for n in [1, 3, 5, 7]:
                dx = hs.sample_harmonics(ords, sx, [n])[n] - hs.sample_harmonics(ords0, sx0, [n])[n]
                dy = hs.sample_harmonics(ords, sy, [n])[n] - hs.sample_harmonics(ords0, sy0, [n])[n]
                rel_diff[str(n)] = float(np.hypot(abs(dx), abs(dy)) / base_h[str(n)])
            stack_rows.append({"nu": nu, "C_total": int(round(C0)) + nu, "q": q, "rel_diff_vs_H0": rel_diff})
    out["decoupled_stack"] = {
        "H0": "H2_slice (arXiv:2612.36038 Eq. 18), M0=2, kz=0, t=txy=1",
        "C0": C0,
        "a0": float(a0),
        "gap0": gap0,
        "bandwidth0": bw0,
        "H0_harmonics": base_h,
        "rows": stack_rows,
    }
    print("4. Decoupled stack H0 harmonics:", {k: f"{v:.3e}" for k, v in base_h.items()})
    for r in stack_rows:
        if r["q"] == 32 or (r["nu"] == 3):
            print(f"   nu={r['nu']:+d}, C_tot={r['C_total']:+d}, q={r['q']:2d}: rel_diff={ {k: f'{v:.2e}' for k, v in r['rel_diff_vs_H0'].items()} }")

    # 5. Periodic scalar potential perturbation V(x) = lambda * (cos(2pi m/q) + 0.5 sin(4pi m/q))
    # Probe a perturbation of the lattice block at fixed filling.
    pot_rows = []
    q_pot = 20
    aq, _, _ = hs.hofstadter_params(q_pot, 1)
    kxs = np.linspace(0.0, 2.0 * np.pi / (q_pot * aq), 8, endpoint=False)
    kys = np.linspace(0.0, 2.0 * np.pi / aq, 8, endpoint=False)
    KXp, KYp = np.meshgrid(kxs, kys, indexing="ij")
    gxp = np.exp(1.0j * 2.0 * np.pi * np.arange(q_pot) / q_pot)
    Jxk_p, Jyk_p = hs.solve_kohn_ode(E_func, ts_hof, nu=2, sgn_B=1)
    for lam in [0.0, 0.01, 0.02, 0.05, 0.1, 0.2]:
        Hp, _, _ = hs.hofstadter_bloch(q_pot, KXp, KYp, sgn_B=1, pot_lambda=lam, pot_asym=0.5)
        Cp, gp, _ = hs.fhs_chern_number(Hp, 2, gluing_x=gxp)
        Jxp, Jyp, _, _ = hs.propagate_hofstadter_current(
            q_pot, 2, A_func, ts_hof, Nk=6, sgn_B=1, pot_lambda=lam, pot_asym=0.5
        )
        # Raw harmonics include both linear and nonlinear contributions.
        ords, sx = hs.harmonic_spectrum(ts_hof, Jxp, omega, window="hann")
        _, sy = hs.harmonic_spectrum(ts_hof, Jyp, omega, window="hann")
        harms = {
            str(n): float(np.hypot(abs(hs.sample_harmonics(ords, sx, [n])[n]),
                                   abs(hs.sample_harmonics(ords, sy, [n])[n])))
            for n in [1, 2, 3, 4, 5]
        }
        pot_rows.append({
            "lambda": lam,
            "C_fhs": Cp,
            "gap": gp,
            "time_err_vs_kohn": float(np.max(np.hypot(Jxp - Jxk_p, Jyp - Jyk_p))),
            "harmonics": harms,
        })
        print(f"5. q={q_pot}, lam={lam:.2f}: C={Cp:+.4f}, gap={gp:.3f}, H2={harms['2']:.3e}, H3={harms['3']:.3e}, H4={harms['4']:.3e}")
    out["periodic_potential_perturbation"] = {
        "q": q_pot,
        "nu": 2,
        "pot_asym": 0.5,
        "rows": pot_rows,
        "note": "Raw harmonics at one filling. For complex differences at fixed filling see theorem1_2_supp.json.",
    }
    # Slope of H2 vs lam for lam in [0.01, 0.02, 0.05, 0.1, 0.2]
    sub_pot = [r for r in pot_rows if r["lambda"] >= 0.02]
    out["periodic_potential_H2_slope"] = float(np.polyfit(
        np.log([r["lambda"] for r in sub_pot]),
        np.log([r["harmonics"]["2"] for r in sub_pot]),
        1,
    )[0])

    out_path = os.path.join(HERE, "theorem1_2_data.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved {out_path} in {time.time()-t_start:.1f}s")


if __name__ == "__main__":
    main()
