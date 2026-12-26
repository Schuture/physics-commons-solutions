"""Reference checks and convergence tests for PC-003452.
The dilute diffusivity, sharp front and long-time decay tests compare
finite-rate calculations with limiting solutions. Radau shares the spatial
operator but integrates the full system without the Schur reduction.
"""

import os, json, time
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.optimize import minimize_scalar
from mf_solver import (
    R_GAS, solve_mf, solve_mf_radau_independent,
    fick_slab_exact, stefan_profile_exact, Eb_buf_exact, tau_tail_exact,
    two_mode_closed_optimum, closed_eq_cL
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def run_all():
    t0 = time.time()
    L = 1e-3
    DL = 1.27e-8
    tau_D = L**2 / DL
    NL = 8.46e28
    C_env = 2.66e22
    NT = 1.0e24
    T = 300.0
    VH = 2.0e-6
    results = {}

    # 1. Trap-free Fickian slab
    res1 = solve_mf(L=L, N=200, DL=DL, NL=NL, traps=[], C_env=C_env,
                    t_end=0.5 * tau_D, n_steps=400, scheme="trbdf2")
    exact1 = fick_slab_exact(res1["x"], 0.5 * tau_D, L, DL, C_env)
    err1 = float(np.max(np.abs(res1["cL"][-1] - exact1)) / C_env)
    results["check1_fick_slab_rel_Linf"] = err1
    print(f"[1] Fickian slab (N=200, n=400, TR-BDF2): rel Linf = {err1:.3e}")

    # 2. Dilute Oriani limit (Eb=20 kJ/mol, KT*theta_L << 1)
    Eb2 = 20e3
    KT2 = np.exp(Eb2 / (R_GAS * T))
    Deff2 = DL / (1.0 + KT2 * NT / NL)
    res2 = solve_mf(L=L, N=200, DL=DL, NL=NL,
                    traps=[{"NT": NT, "Eb_J": Eb2, "kappa0": 1e12, "Et_J": 4.5e3}],
                    C_env=C_env, t_end=0.5 * tau_D, n_steps=400, scheme="trbdf2")
    exact2 = fick_slab_exact(res2["x"], 0.5 * tau_D, L, Deff2, C_env)
    err2 = float(np.max(np.abs(res2["cL"][-1] - exact2)) / C_env)
    err2_oriani = float(np.max(np.abs(
        res2["theta"][0][-1] - KT2 * res2["cL"][-1] / (NL + (KT2 - 1.0) * res2["cL"][-1])
    )))
    results["check2_dilute_oriani_rel_Linf"] = err2
    results["check2_oriani_theta_residual"] = err2_oriani
    print(f"[2] Dilute Oriani (Eb=20 kJ/mol): rel Linf = {err2:.3e}, theta eq res = {err2_oriani:.3e}")

    # 3. Exact Stefan sharp-front similarity solution (Eb=100 kJ/mol, pre-wall t=2*tau_D, xf ~ 0.32L)
    # Use semi-infinite domain L=2e-3, t=2*tau_D(1mm) so back wall plays zero role
    L3 = 2e-3
    t3 = 2.0 * tau_D
    res3 = solve_mf(L=L3, N=400, DL=DL, NL=NL,
                    traps=[{"NT": NT, "Eb_J": 100e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                    C_env=C_env, t_end=t3, n_steps=400, scheme="trbdf2")
    exact3, xf3, xi3 = stefan_profile_exact(res3["x"], t3, DL, C_env, NT)
    err3 = float(np.max(np.abs(res3["cL"][-1] - exact3)) / C_env)
    err3_L1 = float(np.mean(np.abs(res3["cL"][-1] - exact3)) / C_env)
    # Compare numerical front position (where theta_T = 0.5)
    idx_f = np.argmin(np.abs(res3["theta"][0][-1] - 0.5))
    xf_num = float(res3["x"][idx_f])
    results["check3_stefan_xi_exact"] = float(xi3)
    results["check3_stefan_xf_exact_m"] = float(xf3)
    results["check3_stefan_xf_num_m"] = xf_num
    results["check3_stefan_xf_rel_err"] = abs(xf_num - xf3) / xf3
    results["check3_stefan_Linf"] = err3
    results["check3_stefan_L1"] = err3_L1
    print(f"[3] Stefan sharp front (Eb=100): xi={xi3:.6f}, xf={xf3*1e3:.4f} mm vs num {xf_num*1e3:.4f} mm "
          f"(rel={abs(xf_num-xf3)/xf3:.3e}), L1={err3_L1:.3e}, Linf={err3:.3e}")

    # 4. Exact late-time exponential relaxation tail timescale tau_tail(Eb)
    tail_rows = []
    for Eb_kJ in [20.0, 30.0, 37.35, 45.0, 60.0, 80.0]:
        tau_ex = tau_tail_exact(L, DL, NT, C_env, NL, Eb_kJ * 1e3, T)
        t_wall = 0.5 * (NT / C_env) * tau_D
        t_base = (t_wall + 5.0 * tau_ex) if Eb_kJ > 50.0 else 5.0 * tau_ex
        if Eb_kJ in (30.0, 37.35, 45.0):
            t_base = max(t_base, 25.0 * tau_D if Eb_kJ == 45.0 else 10.0 * tau_ex)
        if Eb_kJ == 20.0:
            t_base = 6.0 * tau_ex
        if Eb_kJ == 30.0:
            t_base = 10.0 * tau_ex
        if Eb_kJ == 37.35:
            t_base = 6.0 * tau_ex
        if Eb_kJ == 45.0:
            t_base = 25.0 * tau_D
        if Eb_kJ in (60.0, 80.0):
            t_base = t_wall + 1.5 * tau_ex
        t_stop = t_base + 5.0 * tau_ex
        t_grid = np.concatenate([
            [0.0],
            np.geomspace(1e-5 * tau_D, t_base, 250),
            np.linspace(t_base, t_stop, 120)[1:]
        ])
        res4 = solve_mf(L=L, N=120, DL=DL, NL=NL,
                        traps=[{"NT": NT, "Eb_J": Eb_kJ * 1e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                        C_env=C_env, t_grid=t_grid, scheme="trbdf2")
        err_all = 1.0 - res4["cL"][:, -1] / C_env
        mask = (res4["t"] >= t_base) & (err_all > 1e-10) & (err_all < 0.05)
        err_t = 1.0 - res4["cL"][mask, -1] / C_env
        if np.sum(mask) >= 10:
            slope, _ = np.polyfit(res4["t"][mask], np.log(err_t), 1)
            tau_num = -1.0 / slope
            rel_err = abs(tau_num - tau_ex) / tau_ex
        else:
            tau_num, rel_err = np.nan, np.nan
        tail_rows.append({
            "Eb_kJ": Eb_kJ, "tau_exact_s": float(tau_ex),
            "tau_num_s": float(tau_num), "rel_err": float(rel_err),
            "tau_over_tauD_bare": float(tau_ex / (4.0 * tau_D / np.pi**2))
        })
        print(f"[4] Tail Eb={Eb_kJ:5.2f}: tau_ex={tau_ex:8.2f} s, tau_num={tau_num:8.2f} s, "
              f"rel_err={rel_err:.3e}, slowdown={tau_ex/(4*tau_D/np.pi**2):.3f}x")
    results["check4_tail_eigenvalue"] = tail_rows
    results["Eb_buf_exact_kJ"] = float(Eb_buf_exact(T, NL, C_env) / 1e3)

    # 5. Exact closed-system mass conservation & stress redistribution
    C_tot0 = 4.96e24  # 42CrMo4 pre-charged 1.06 wt ppm
    sig_prof = lambda r: 1.8e9 * np.exp(-r / 2e-4)  # smooth stress gradient
    res5 = solve_mf(L=L, N=120, DL=1.3e-9, NL=NL,
                    traps=[{"NT": 5.06e25, "Eb_J": 24.7e3, "kappa0": 1e12, "Et_J": 4.5e3},
                           {"NT": 3.61e23, "Eb_J": 55.0e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                    bc_left="closed", bc_right="zero_flux", C_tot0=C_tot0,
                    sigma_h=sig_prof, VH=VH, t_end=1e4, n_steps=200, scheme="trbdf2")
    M_t = np.sum(res5["w_vol"][None, :] * (
        res5["cL"] + 5.06e25 * res5["theta"][0] + 3.61e23 * res5["theta"][1]
    ), axis=1)
    mass_drift = float(np.max(np.abs(M_t - M_t[0])) / M_t[0])
    # Also check chemical potential uniformity at long time: cL * exp(-VH*sig/RT) = const!
    res5_ss = solve_mf(L=L, N=120, DL=1.3e-9, NL=NL,
                       traps=[{"NT": 5.06e25, "Eb_J": 24.7e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                       bc_left="closed", bc_right="zero_flux", C_tot0=C_tot0,
                       sigma_h=sig_prof, VH=VH, t_end=1e6, n_steps=200, scheme="trbdf2")
    mu_fac = res5_ss["cL"][-1] * np.exp(-VH * res5_ss["sigma_h"] / (R_GAS * T))
    mu_rel_var = float((np.max(mu_fac) - np.min(mu_fac)) / np.mean(mu_fac))
    results["check5_closed_mass_drift"] = mass_drift
    results["check5_closed_mu_uniformity"] = mu_rel_var
    print(f"[5] Closed 2-trap mass drift = {mass_drift:.3e}, stress-eq mu uniformity = {mu_rel_var:.3e}")

    # 6. Open stress-assisted steady state (exact Boltzmann profile)
    res6 = solve_mf(L=L, N=120, DL=DL, NL=NL,
                    traps=[{"NT": NT, "Eb_J": 45e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                    C_env=C_env, bc_left="open", sigma_h=sig_prof, VH=VH,
                    t_end=500.0 * tau_D, n_steps=300, scheme="trbdf2")
    exact6 = C_env * np.exp(VH * res6["sigma_h"] / (R_GAS * T))
    err6 = float(np.max(np.abs(res6["cL"][-1] - exact6) / exact6))
    results["check6_open_stress_ss_rel_Linf"] = err6
    print(f"[6] Open stress-assisted SS vs Boltzmann exp(VH*sig/RT): rel Linf = {err6:.3e}")

    # 7. Independent cross-check: Schur-complement TR-BDF2 vs scipy Radau coupled 2N-ODE
    # Test finite kinetic rate (kappa = 1.68e8 s^-1, Et=0, Martinez-Paneda/Diaz 2025) AND Eb=45, 65 kJ/mol
    radau_checks = []
    for Eb_kJ, t_fac in [(45.0, 20.0), (65.0, 5.0), (65.0, 20.0)]:
        N_c = 80
        t_end = t_fac * tau_D
        x_r, _, cL_r, th_r = solve_mf_radau_independent(
            L=L, N=N_c, DL=DL, NL=NL,
            traps=[{"NT": NT, "Eb_J": Eb_kJ * 1e3, "kappa0": 1.68e8, "Et_J": 0.0}],
            C_env=C_env, t_end=t_end, rtol=1e-9, atol=1e-12
        )
        res_s = solve_mf(
            L=L, N=N_c, DL=DL, NL=NL,
            traps=[{"NT": NT, "Eb_J": Eb_kJ * 1e3, "kappa0": 1.68e8, "Et_J": 0.0}],
            C_env=C_env, t_end=t_end, n_steps=600, scheme="trbdf2"
        )
        diff_cL = float(np.max(np.abs(res_s["cL"][-1] - cL_r)) / C_env)
        diff_th = float(np.max(np.abs(res_s["theta"][0][-1] - th_r)))
        radau_checks.append({
            "Eb_kJ": Eb_kJ, "t_over_tauD": t_fac,
            "max_diff_cL_over_Cenv": diff_cL, "max_diff_theta": diff_th
        })
        print(f"[7] Independent Radau vs TR-BDF2 (Eb={Eb_kJ}, t={t_fac} tauD, kappa=1.68e8): "
              f"dCL={diff_cL:.3e}, dth={diff_th:.3e}")
    results["check7_radau_vs_trbdf2"] = radau_checks

    # 8. Minimise the closed objective independently, without centring a grid on the answer.
    ex_int, Eb_ex, cLs, cTs = two_mode_closed_optimum(C_tot0, 1e25, NL, 2e24, 5e24, T)
    def two_mode_damage(ek):
        KT = np.exp(ek * 1e3 / (R_GAS * T))
        cL_v = closed_eq_cL(C_tot0, NL, [{"nt": np.array([1e25]), "KT": KT}], np.array([1.0]))
        cT_v = C_tot0 - cL_v
        return max(cL_v / 2e24, cT_v / 5e24)
    minimum = minimize_scalar(two_mode_damage, bounds=(0, 100), method="bounded",
                              options={"xatol": 1e-10})
    Eb_num_2m = float(minimum.x)
    assert ex_int and minimum.success and abs(Eb_num_2m - Eb_ex/1e3) < 1e-5
    # Verify both inequalities in proof.md §4. In these scaled tests
    # the unconstrained crossing lies outside the attainable range.
    interior, e, u, q = two_mode_closed_optimum(1.0, 10.0, 100.0, 2.0, 0.01, T)
    assert not interior and e == 0.0
    assert abs(u - 10/11) < 1e-14 and abs(q - 1/11) < 1e-14
    interior, e, u, q = two_mode_closed_optimum(1.0, 0.25, 100.0, 1.0, 1.0, T)
    assert not interior and e == np.inf and u == 0.75 and q == 0.25
    results["check8_two_mode_formula_kJ"] = float(Eb_ex / 1e3)
    results["check8_two_mode_num_kJ"] = Eb_num_2m
    print(f"[8] Two-mode closed optimum: exact={Eb_ex/1e3:.4f} kJ/mol vs num={Eb_num_2m:.4f} kJ/mol")

    # 9. Convergence tables for the flagship interior-minimum observables:
    # (a) Purely benign buffering minimum at t=20*tau_D, x=0.5L, NT=1e24, Eb sweep
    # (b) Deep traps at t=5*tau_D, x=0.5L
    # (c) Capture-barrier alpha_t=0.3 at t=5*tau_D, x=0.5L, Eb=60 kJ/mol
    conv_spatial = []
    for N_g in [60, 120, 240, 480, 960]:
        row = {"N": N_g}
        for label, Eb_kJ, tfac, alpha_t in [
            ("buf_Eb46_t20", 46.0, 20.0, 0.0),
            ("deep_Eb100_t20", 100.0, 20.0, 0.0),
            ("deep_Eb100_t5", 100.0, 5.0, 0.0),
            ("cap_Eb60_t5", 60.0, 5.0, 0.3),
        ]:
            rs = solve_mf(
                L=L, N=N_g, DL=DL, NL=NL,
                traps=[{"NT": NT, "Eb_J": Eb_kJ * 1e3, "kappa0": 1e12, "Et_J": 4.5e3, "alpha_t": alpha_t}],
                C_env=C_env, t_end=tfac * tau_D, n_steps=400, scheme="trbdf2",
                store_history=False
            )
            # Interpolate linearly at exact x = 0.5*L
            c_mid = float(np.interp(0.5 * L, rs["x"], rs["cL"]) / C_env)
            th_mid = float(np.interp(0.5 * L, rs["x"], rs["theta"][0]))
            row[label + "_cL"] = c_mid
            row[label + "_th"] = th_mid
        conv_spatial.append(row)
        print(f"[conv-N] N={N_g:4d}: buf46={row['buf_Eb46_t20_cL']:.7f}, deep100_t20={row['deep_Eb100_t20_cL']:.7f}, "
              f"deep100_t5={row['deep_Eb100_t5_cL']:.7f}, cap60={row['cap_Eb60_t5_cL']:.7f}")

    conv_temporal = []
    for scheme in ["be", "trbdf2"]:
        for ns in [50, 100, 200, 400, 800, 1600]:
            rs = solve_mf(
                L=L, N=240, DL=DL, NL=NL,
                traps=[{"NT": NT, "Eb_J": 46e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                C_env=C_env, t_end=20.0 * tau_D, n_steps=ns, scheme=scheme,
                store_history=False
            )
            c_mid = float(np.interp(0.5 * L, rs["x"], rs["cL"]) / C_env)
            rs_d = solve_mf(
                L=L, N=240, DL=DL, NL=NL,
                traps=[{"NT": NT, "Eb_J": 100e3, "kappa0": 1e12, "Et_J": 4.5e3}],
                C_env=C_env, t_end=20.0 * tau_D, n_steps=ns, scheme=scheme,
                store_history=False
            )
            c_deep = float(np.interp(0.5 * L, rs_d["x"], rs_d["cL"]) / C_env)
            conv_temporal.append({"scheme": scheme, "n_steps": ns, "buf46_cL": c_mid, "deep100_cL": c_deep})
            print(f"[conv-t] {scheme:6s} n={ns:4d}: buf46={c_mid:.8f}, deep100={c_deep:.8f}")

    # Check Newton tolerance sensitivity
    conv_tol = []
    for tol in [1e-6, 1e-9, 1e-12, 1e-14]:
        rs = solve_mf(
            L=L, N=240, DL=DL, NL=NL,
            traps=[{"NT": NT, "Eb_J": 46e3, "kappa0": 1e12, "Et_J": 4.5e3}],
            C_env=C_env, t_end=20.0 * tau_D, n_steps=400, scheme="trbdf2",
            newton_tol=tol, store_history=False
        )
        conv_tol.append({"newton_tol": tol, "buf46_cL": float(np.interp(0.5 * L, rs["x"], rs["cL"]) / C_env)})

    with open(os.path.join(OUT_DIR, "verification_tables.json"), "w") as f:
        json.dump(results, f, indent=2, allow_nan=False)
    with open(os.path.join(OUT_DIR, "convergence_tables.json"), "w") as f:
        json.dump({"spatial": conv_spatial, "temporal": conv_temporal, "newton_tol": conv_tol}, f, indent=2, allow_nan=False)
    print(f"Done in {time.time()-t0:.2f} s")


if __name__ == "__main__":
    run_all()
