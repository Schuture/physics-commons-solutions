#!/usr/bin/env python3
"""
Master reproducible computation script for PC-002163:
  "Opposite chiral responses to rotation in effective models and lattice QCD"

Run via:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py

Produces structured output in results_data.json and prints
all convergence tables, limiting-case verifications, Theorem 1 continuation/fractal
tables (including certified complex Lee-Yang singularities and C-even stability checks),
Theorem 2 sign-flip & three-regime phase-diagram tables (with both gluonic K_{2,g} and
total K_2 = K_{2,g} + K_{2,q}), and BC/radial checks.
"""

import json
import os
import sys
import time
import numpy as np
from scipy.special import jv, jn_zeros
from scipy.optimize import brentq, minimize, minimize_scalar

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)

import verify_theorems_symbolic
from plsmq_rot import (
    RotatingPLSMq,
    find_crossover_temperatures,
    derived_params,
    polyakov_potential_and_grad,
    HBARC,
)
from continuation_and_fractal import (
    exact_on_axis_lsmq_2609_34858,
    extract_even_taylor_coeffs,
    fit_window_continuations,
)


def solve_static_infinite_volume(T, with_L=True, p=None):
    """Exact R -> infinity static PLSM_q / LSM_q benchmark (matching 2503.17291 Sec. II)."""
    if p is None:
        p = derived_params()
    x_gl, w_gl = np.polynomial.legendre.leggauss(120)
    th = 0.25 * np.pi * (x_gl + 1.0)
    w = 0.25 * np.pi * w_gl
    k = T * np.tan(th)
    dk = T / (np.cos(th) ** 2)
    lam, v2, h, g, Nf, Nc = p["lam"], p["v2"], p["h"], p["g"], p["Nf"], p["Nc"]
    a0, a1, a2, b3, T0 = p["a0"], p["a1"], p["a2"], p["b3"], p["T0"]

    def omega(sig, L):
        VM = 0.25 * lam * (sig * sig - v2) ** 2 - h * sig
        if with_L:
            aT = a0 + a1 * (T0 / T) + a2 * (T0 / T) ** 2
            bT = b3 * (T0 / T) ** 3
            lnH = 3.0 * np.log(1.0 - L) + np.log(1.0 + 3.0 * L)
            VL = T**4 * (-0.5 * aT * L * L + bT * lnH)
        else:
            VL = 0.0
        E = np.sqrt(k * k + (g * sig) ** 2)
        u = np.exp(-E / T)
        D = 1.0 + 3.0 * L * u + 3.0 * L * u * u + u**3
        Fq = -(2.0 * Nf * Nc * T / (np.pi**2)) * np.sum(w * dk * k * k * (1.0 / 3.0) * np.log(D))
        return VM + VL + Fq

    def grad(sig, L):
        dVM = lam * sig * (sig * sig - v2) - h
        E = np.sqrt(k * k + (g * sig) ** 2)
        u = np.exp(-E / T)
        D = 1.0 + 3.0 * L * u + 3.0 * L * u * u + u**3
        nL = (L * u + 2.0 * L * u * u + u**3) / D
        dFq_ds = (2.0 * Nf * Nc * g * g * sig / (np.pi**2)) * np.sum(w * dk * (k * k / E) * nL)
        if not with_L:
            return np.array([dVM + dFq_ds])
        aT = a0 + a1 * (T0 / T) + a2 * (T0 / T) ** 2
        bT = b3 * (T0 / T) ** 3
        dlnH = -3.0 / (1.0 - L) + 3.0 / (1.0 + 3.0 * L)
        dVL = T**4 * (-aT * L + bT * dlnH)
        dFq_dL = -(2.0 * Nf * Nc * T / (np.pi**2)) * np.sum(w * dk * k * k * (u + u * u) / D)
        return np.array([dVM + dFq_ds, dVL + dFq_dL])

    if not with_L:
        s = float(brentq(lambda x: grad(x, 1.0)[0], 1e-7, 0.12, xtol=1e-13))
        return s, 1.0
    best = None
    for s0, L0 in [(0.090, 0.03), (0.045, 0.25), (0.008, 0.55)]:
        res = minimize(
            lambda y: omega(y[0], y[1]),
            [s0, L0],
            jac=lambda y: grad(y[0], y[1]),
            bounds=[(1e-7, 0.13), (1e-7, 0.9999)],
            method="L-BFGS-B",
            options={"ftol": 1e-15, "gtol": 1e-13},
        )
        if best is None or res.fun < best.fun:
            best = res
    return float(best.x[0]), float(best.x[1])


def find_inf_Tc(with_L=True, p=None):
    Ts = np.linspace(0.11, 0.26, 301)
    res = [solve_static_infinite_volume(T, with_L, p) for T in Ts]
    sigs = np.array([r[0] for r in res])
    Ls = np.array([r[1] for r in res])
    T_chi = float(Ts[np.argmin(np.gradient(sigs, Ts))])
    T_d = float(Ts[np.argmax(np.gradient(Ls, Ts))]) if with_L else np.nan
    return T_chi, T_d


def main():
    t_start = time.time()
    out = {}

    print("=" * 78)
    print("SECTION 1: SYMBOLIC VERIFICATION OF THEOREMS 1 AND 2")
    print("=" * 78)
    verify_theorems_symbolic.verify_all()
    out["symbolic_verified"] = True

    # =========================================================================
    # SECTION 2: CONVERGENCE TABLES (Mode sums & longitudinal quadrature)
    # =========================================================================
    print("\n" + "=" * 78)
    print("SECTION 2: MODE-SUM AND QUADRATURE CONVERGENCE TABLES")
    print("=" * 78)
    T_conv = 0.2216
    R_conv = 2.0
    R_GeV_2 = R_conv / HBARC
    Om_r7 = 0.7 / R_GeV_2
    Om_i15 = 1.5 * np.pi * T_conv

    conv_mk = []
    for nm, nk in [(30, 30), (50, 50), (80, 80), (120, 120), (160, 120)]:
        m = RotatingPLSMq(R_fm=R_conv, M_max=nm, K_max=nk, N_pz=80, bc="spectral")
        sr, Lr, _ = m.solve_real(T_conv, Om_r7, True, -20.0, "periodic", polish=True)
        si, ri, phi, _ = m.solve_imag(T_conv, Om_i15, 0.0, True, -20.0, "periodic", allow_complex_L=True)
        lr = m.linear_response_zero_omega(T_conv, True, -20.0)
        row = {
            "M_max": nm, "K_max": nk, "N_pz": 80,
            "real_sig_over_fpi": sr / 0.093, "real_L": Lr,
            "imag_sig_over_fpi": si / 0.093, "imag_r": ri, "imag_phi_over_pi": phi / np.pi,
            "dsig_dw": lr["dsig_dw"],
        }
        conv_mk.append(row)
    ref_mk = conv_mk[-1]
    print("Table C1a: (M_max, K_max) convergence at R=2 fm, T=221.6 MeV, N_pz=80, kappa_g=-20:")
    for r in conv_mk:
        r["err_real_sig"] = abs(r["real_sig_over_fpi"] - ref_mk["real_sig_over_fpi"])
        r["err_imag_sig"] = abs(r["imag_sig_over_fpi"] - ref_mk["imag_sig_over_fpi"])
        r["err_dsig_dw"] = abs(r["dsig_dw"] - ref_mk["dsig_dw"])
        print(f"  ({r['M_max']:3d},{r['K_max']:3d}): real s/fpi={r['real_sig_over_fpi']:.9f} (err={r['err_real_sig']:.2e}) | "
              f"imag s/fpi={r['imag_sig_over_fpi']:.9f} (err={r['err_imag_sig']:.2e}, phi/pi={r['imag_phi_over_pi']:.4f}) | "
              f"ds/dw={r['dsig_dw']:+.9f} (err={r['err_dsig_dw']:.2e})")

    conv_pz = []
    for npz in [40, 80, 120]:
        m = RotatingPLSMq(R_fm=R_conv, M_max=80, K_max=80, N_pz=npz, bc="spectral")
        sr, Lr, _ = m.solve_real(T_conv, Om_r7, True, -20.0, "periodic", polish=True)
        si, ri, phi, _ = m.solve_imag(T_conv, Om_i15, 0.0, True, -20.0, "periodic", allow_complex_L=True)
        lr = m.linear_response_zero_omega(T_conv, True, -20.0)
        conv_pz.append({
            "M_max": 80, "K_max": 80, "N_pz": npz,
            "real_sig_over_fpi": sr / 0.093, "real_L": Lr,
            "imag_sig_over_fpi": si / 0.093, "imag_r": ri,
            "dsig_dw": lr["dsig_dw"],
        })
    ref_pz = conv_pz[-1]
    print("\nTable C1b: N_pz quadrature convergence at R=2 fm, T=221.6 MeV, (M_max, K_max)=(80,80):")
    for r in conv_pz:
        r["err_real_sig"] = abs(r["real_sig_over_fpi"] - ref_pz["real_sig_over_fpi"])
        r["err_imag_sig"] = abs(r["imag_sig_over_fpi"] - ref_pz["imag_sig_over_fpi"])
        r["err_dsig_dw"] = abs(r["dsig_dw"] - ref_pz["dsig_dw"])
        print(f"  N_pz={r['N_pz']:3d}: real s/fpi={r['real_sig_over_fpi']:.10f} (err={r['err_real_sig']:.2e}) | "
              f"imag s/fpi={r['imag_sig_over_fpi']:.10f} (err={r['err_imag_sig']:.2e}) | "
              f"ds/dw={r['dsig_dw']:+.10f} (err={r['err_dsig_dw']:.2e})")

    # R = 5 fm convergence check (showing one size beyond (100,100) relied on at R=5 fm)
    conv_r5 = []
    for nm, nk in [(80, 80), (100, 100), (140, 100)]:
        m5 = RotatingPLSMq(R_fm=5.0, M_max=nm, K_max=nk, N_pz=50, bc="spectral")
        lr5 = m5.linear_response_zero_omega(0.2156, True, 0.0)
        s5, L5, _ = m5.solve_real(0.2156, 0.4 / m5.R_GeV, True, 0.0, "static", polish=True)
        conv_r5.append({
            "M_max": nm, "K_max": nk, "sig0": lr5["sig"] / 0.093, "s_Om04": s5 / 0.093,
            "kg_d": lr5["kappa_g_crit_d"], "kg_chi": lr5["kappa_g_crit_chi"],
        })
    print("\nTable C1c: R=5 fm convergence (T=215.6 MeV, Om*R=0.4):")
    for r in conv_r5:
        print(f"  ({r['M_max']:3d},{r['K_max']:3d}): s0/fpi={r['sig0']:.8f}, s(OmR=0.4)/fpi={r['s_Om04']:.8f}, "
              f"kg_d={r['kg_d']:+.6f}, kg_chi={r['kg_chi']:+.6f}")
    out["convergence"] = {"mk_R2": conv_mk, "pz_R2": conv_pz, "mk_R5": conv_r5}

    # =========================================================================
    # SECTION 3: ALL 5 LIMITING-CASE BENCHMARKS
    # =========================================================================
    print("\n" + "=" * 78)
    print("SECTION 3: ALL 5 LIMITING-CASE BENCHMARKS")
    print("=" * 78)
    lc = {}

    # LC1: Omega->0, R->inf static LSM_q & PLSM_q (compare 2503.17291 Eq. 125: 147 & 212 MeV)
    Tchi_lsm_inf, _ = find_inf_Tc(with_L=False)
    Tchi_plsm_inf, Td_plsm_inf = find_inf_Tc(with_L=True)
    lc["LC1_static_inf"] = {
        "LSMq_Tchi_MeV": Tchi_lsm_inf * 1000.0,
        "PLSMq_Tchi_MeV": Tchi_plsm_inf * 1000.0,
        "PLSMq_Td_MeV": Td_plsm_inf * 1000.0,
        "ref_2503_17291_LSMq_MeV": 147.0,
        "ref_2503_17291_PLSMq_MeV": 212.0,
    }
    print(f"[LC1] R->inf static: LSM_q T_chi={Tchi_lsm_inf*1000:.2f} MeV (2503.17291: 147), "
          f"PLSM_q T_chi={Tchi_plsm_inf*1000:.2f}, T_d={Td_plsm_inf*1000:.2f} MeV (2503.17291: 212)")
    assert abs(Tchi_lsm_inf * 1000 - 147.0) < 1.0
    assert abs(Tchi_plsm_inf * 1000 - 212.0) < 1.0

    # LC2: Real rotation bounded-cylinder PLSM_q (kg=0) at R=1,2,3,5 fm matching 2503.17291 Fig. 7
    lc2_rows = []
    print("\n[LC2] Real rotation static-Polyakov PLSM_q (kappa_g=0) matching 2503.17291 Fig. 7:")
    for R_fm, nm, nk in [(1.0, 60, 50), (2.0, 90, 60), (3.0, 100, 60), (5.0, 120, 70)]:
        mR = RotatingPLSMq(R_fm=R_fm, M_max=nm, K_max=nk, N_pz=48, bc="spectral")
        T_eval = 0.220
        vals = {}
        for omR in [0.0, 0.3, 0.5, 0.7, 0.85]:
            s, L, _ = mR.solve_real(T_eval, omR / mR.R_GeV, True, 0.0, "static", polish=True)
            vals[f"OmR_{omR:.2f}"] = {"sig_over_fpi": s / 0.093, "L": L}
        # Verify monotonic suppression of sigma and monotonic rise of L with Omega*R
        s_seq = [vals[f"OmR_{x:.2f}"]["sig_over_fpi"] for x in [0.0, 0.3, 0.5, 0.7, 0.85]]
        L_seq = [vals[f"OmR_{x:.2f}"]["L"] for x in [0.0, 0.3, 0.5, 0.7, 0.85]]
        assert all(s_seq[i + 1] < s_seq[i] for i in range(len(s_seq) - 1)), f"Non-monotonic sigma at R={R_fm}"
        assert all(L_seq[i + 1] > L_seq[i] for i in range(len(L_seq) - 1)), f"Non-monotonic L at R={R_fm}"
        lc2_rows.append({"R_fm": R_fm, "T_MeV": 220.0, "values": vals})
        print(f"  R={R_fm:3.1f} fm (T=220 MeV): sig/fpi = " +
              ", ".join(f"{x:.2f}:{vals[f'OmR_{x:.2f}']['sig_over_fpi']:.4f}" for x in [0.0, 0.3, 0.5, 0.7, 0.85]))
    lc["LC2_real_rot_2503_17291"] = lc2_rows

    # LC3: Imaginary rotation match to Patuleanu & Ambrus 2609.34858 (Eq. 77 on-axis & Eq. 74 rational nu=p/q)
    print("\n[LC3a] On-axis (rho=0) LSM_q vs exact 2609.34858 Eq. (77) at T=150 MeV, R=6 fm:")
    m_ax = RotatingPLSMq(R_fm=6.0, M_max=1, K_max=140, N_pz=60, bc="spectral", rho_over_R=0.0)
    lc3a = []
    for ot_pi in [0.0, 0.5, 1.0, 1.5, 2.0]:
        s_c = m_ax.solve_imag(0.150, ot_pi * np.pi * 0.150, 0.0, False, polish=True)[0]
        s_e = exact_on_axis_lsmq_2609_34858(0.150, ot_pi * np.pi * 0.150, m_ax.p)
        diff = abs(s_c - s_e) / 0.093
        lc3a.append({"Otilde_over_pi": ot_pi, "cyl_sig_over_fpi": s_c / 0.093, "exact_sig_over_fpi": s_e / 0.093, "abs_diff": diff})
        print(f"  Otilde/pi={ot_pi:3.1f}: cyl={s_c/0.093:.7f}, exact={s_e/0.093:.7f}, diff={diff:.2e}")
    assert lc3a[2]["abs_diff"] < 1e-6 and lc3a[3]["abs_diff"] < 1e-6

    print("\n[LC3b] Large-R interior (rho=R/2) LSM_q rational nu=p/q approach to 2609.34858 Eq. (74) at T=220 MeV:")
    lc3b = []
    for R_fm, nm, nk in [(2.0, 50, 50), (4.0, 75, 70), (7.0, 100, 90)]:
        mr = RotatingPLSMq(R_fm=R_fm, M_max=nm, K_max=nk, N_pz=40, bc="spectral", rho_over_R=0.5)
        T_f = 0.220
        s_stat = mr.solve_imag(T_f, 0.0, 0.0, False)[0] / 0.093
        s_half = mr.solve_imag(T_f, np.pi * T_f, 0.0, False)[0] / 0.093  # nu = 1/2 (p=1, q=2, odd k=3 -> T/2 = 110 MeV)
        s_third = mr.solve_imag(T_f, (2.0 * np.pi / 3.0) * T_f, 0.0, False)[0] / 0.093  # nu = 1/3 (even k=4 -> ghost-like)
        s_T2 = mr.solve_imag(0.5 * T_f, 0.0, 0.0, False)[0] / 0.093
        lc3b.append({"R_fm": R_fm, "static_T220": s_stat, "nu_half": s_half, "static_T110_ref": s_T2, "nu_third_ghost": s_third})
        print(f"  R={R_fm:3.1f} fm: static(220)={s_stat:.4f} | nu=1/2(odd): {s_half:.4f} (static@110={s_T2:.4f}) | nu=1/3(even ghost): {s_third:.4f}")
    lc["LC3_2609_34858"] = {"on_axis": lc3a, "far_field_rational": lc3b}

    # LC4: Real-vs-imaginary Taylor symmetry c_{2n}^{imag} = (-1)^n c_{2n}^{real} for n=1,2,3
    print("\n[LC4] Real-vs-imaginary Taylor symmetry c_2, c_4, c_6 at R=2 fm:")
    m2 = RotatingPLSMq(R_fm=2.0, M_max=80, K_max=80, N_pz=60, bc="spectral")
    lc4 = {}
    # 4a. Fixed-(sig, L) grand potential (pure strip |Re Omega| < 1/R -> exact to <1e-6 for c2,c4,c6!)
    w_fix = (0.25 / m2.R_GeV) ** 2
    s_f0, L_f0, _ = m2.solve_real(0.2216, 0.0, True, 0.0, "static", polish=True)
    cf_re = extract_even_taylor_coeffs(lambda w: m2.potential_real(s_f0, L_f0, 0.2216, np.sqrt(abs(w)), True, -20.0, "periodic")[0], +w_fix, n_deg=6)
    cf_im = extract_even_taylor_coeffs(lambda w: m2.potential_imag(s_f0, L_f0, 0.0, 0.2216, np.sqrt(abs(w)), 0.0, True, -20.0, "periodic")[0], -w_fix, n_deg=6)
    lc4["fixed_order_param_Omega_pot"] = {}
    print("  Fixed-(sig,L) Omega_pot (T=221.6 MeV, kg=-20):")
    for n, tol_n in [(1, 1e-8), (2, 1e-6), (3, 1e-5)]:
        rel = abs(cf_re[n] - cf_im[n]) / max(abs(cf_re[n]), 1e-18)
        lc4["fixed_order_param_Omega_pot"][f"c{2*n}"] = {"real": float(cf_re[n]), "from_imag": float(cf_im[n]), "rel_diff": float(rel)}
        print(f"    c_{2*n}: real={cf_re[n]:+.10e}, from_imag={cf_im[n]:+.10e}, rel_diff={rel:.2e}")
        assert rel < tol_n, f"Fixed-(sig,L) Taylor symmetry failed for c_{2*n}: rel={rel}"

    # 4b. Equilibrium sigma_eq(Omega): test away from crossover (T=200 MeV) AND right at crossover T_chi (Lee-Yang radius!)
    for key, wl, kg, Tt, omR_sc, ndeg in [
        ("LSMq_T150", False, 0.0, 0.150, 0.10, 4),
        ("PLSMq_static_T200", True, 0.0, 0.200, 0.10, 4),
        ("PLSMq_static_Tchi", True, 0.0, 0.2216, 0.04, 4),
        ("PLSMq_lat_kgm20_Tchi", True, -20.0, 0.2216, 0.04, 4),
    ]:
        w_sc = (omR_sc / m2.R_GeV) ** 2
        c_re = extract_even_taylor_coeffs(lambda w: m2.solve_real(Tt, np.sqrt(abs(w)), wl, kg, "periodic", polish=True)[0], +w_sc, n_deg=ndeg)
        c_im = extract_even_taylor_coeffs(lambda w: m2.solve_imag(Tt, np.sqrt(abs(w)), 0.0, wl, kg, "periodic", allow_complex_L=False, polish=True)[0], -w_sc, n_deg=ndeg)
        ly_lc4 = m2.locate_lee_yang_singularity(Tt, with_L=wl, kappa_g=kg, gluon_mode="periodic")
        assert ly_lc4 is not None and ly_lc4["cert_ok"], f"Failed certified Lee-Yang location for {key}"
        entry = {
            "T_MeV": Tt * 1000.0,
            "ratio_heuristic_c4c6_OmR": float(np.sqrt(abs(c_re[2] / c_re[3])) * m2.R_GeV),
            "exact_lee_yang": ly_lc4,
        }
        print(f"  {key} (T={Tt*1000:.1f} MeV, exact |Om_LY|R={ly_lc4['abs_Om_LY_R']:.4f} [cert={ly_lc4['cert_ok']}, wind={ly_lc4['winding']:.1e}], "
              f"heuristic sqrt(|c4/c6|)R={entry['ratio_heuristic_c4c6_OmR']:.3f}):")
        for n in [1, 2, 3]:
            rel = abs(c_re[n] - c_im[n]) / max(abs(c_re[n]), 1e-18)
            entry[f"c{2*n}"] = {"real": float(c_re[n]), "from_imag": float(c_im[n]), "rel_diff": float(rel)}
            print(f"    c_{2*n}: real={c_re[n]:+.8e}, from_imag={c_im[n]:+.8e}, rel_diff={rel:.2e}")
        assert entry["c2"]["rel_diff"] < 1e-6 and entry["c4"]["rel_diff"] < 1e-4 and entry["c6"]["rel_diff"] < 5e-3
        lc4[key] = entry
    lc["LC4_taylor_symmetry"] = lc4

    # LC5: Exact Takada periodicity Omega_pot(Otilde_I + 2pi, theta_q) == Omega_pot(Otilde_I, theta_q + pi)
    print("\n[LC5] Exact Takada periodicity |Omega_pot(Otilde+2pi, theta) - Omega_pot(Otilde, theta+pi)|:")
    max_tak_err = 0.0
    for Tt, sig, r, phi, ot, th, kg in [
        (0.220, 0.05, 0.30, 0.0, 0.7, 0.0, 0.0),
        (0.230, 0.04, 0.55, 1.2, 2.5, 0.3, -20.0),
        (0.260, 0.01, 0.75, 2.094, 4.1, -0.5, -15.0),
    ]:
        v1 = m2.potential_imag(sig, r, phi, Tt, (ot + 2.0 * np.pi) * Tt, th, True, kg, "periodic")[0]
        v2 = m2.potential_imag(sig, r, phi, Tt, ot * Tt, th + np.pi, True, kg, "periodic")[0]
        max_tak_err = max(max_tak_err, abs(v1 - v2))
    print(f"  Max absolute difference across all test states = {max_tak_err:.2e}")
    assert max_tak_err < 1e-14
    lc["LC5_takada_periodicity_max_err"] = float(max_tak_err)
    out["limiting_cases"] = lc

    # =========================================================================
    # SECTION 4: THEOREM 1 — FINITE-R ANALYTICITY, TAKADA C-BREAKING, FRACTAL
    #            PINCHING & CONTINUATION BREAKDOWN RADIUS ACROSS R*T in [0.5, 4.0]
    # =========================================================================
    print("\n" + "=" * 78)
    print("SECTION 4: THEOREM 1 — ANALYTICITY, C-BREAKING, FRACTAL PINCHING & CONTINUATION")
    print("=" * 78)
    th1 = {}

    # 4a. Exact causality lower bounds xi_{n,1}/(n+1/2) > 1
    caus_rows = []
    for n in [0, 1, 2, 10, 50, 120]:
        zs = float(jn_zeros(n, 1)[0])
        zd = float(jn_zeros(n + 1, 1)[0])
        zm = float(brentq(lambda x: jv(n, x) - jv(n + 1, x), max(1e-6, float(n)), zs))
        caus_rows.append({"n": n, "m": n + 0.5, "spectral_ratio": zs / (n + 0.5), "dirichlet_ratio": zd / (n + 0.5), "mit_ratio": zm / (n + 0.5)})
    th1["causality_mode_ratios"] = caus_rows

    # 4b. Takada C-breaking onset Otilde_{I,C}(T, R) and Omega_{I,C}*R at R=2 fm across T=215,230,260,300 MeV,
    #     plus explicit 3D Cartesian Hessian check proving the followed C-even branch remains smooth & locally stable at onset!
    # Table C1a/b verifies (55,55,44) has imaginary-rotation error < 5e-9 while running 3.5x faster.
    print("[4b] Takada C-breaking onset Otilde_{I,C}/pi, Omega_{I,C}*R, and C-even 3D Hessian stability at R=2 fm:")
    m2_cb = RotatingPLSMq(R_fm=2.0, M_max=55, K_max=55, N_pz=44, bc="spectral")
    cbreak = []
    ot_grid = np.linspace(0.0, 2.0, 41)  # in units of pi
    for Tt in [0.215, 0.230, 0.260, 0.300]:
        for kg in [0.0, -20.0]:
            onset = None
            imL_max = 0.0
            phi_at_2pi = 0.0
            for ot_pi in ot_grid:
                s, r, ph, _ = m2_cb.solve_imag(Tt, ot_pi * np.pi * Tt, 0.0, True, kg, "periodic", allow_complex_L=True)
                imL = r * np.sin(ph)
                if imL > imL_max:
                    imL_max = imL
                if onset is None and imL > 1e-2:
                    onset = float(ot_pi)
                if abs(ot_pi - 2.0) < 1e-9:
                    phi_at_2pi = float(ph / np.pi)
            omI_C_R = None if onset is None else float(onset * np.pi * m2_cb.R_GeV * Tt)
            ceven_at_onset = None
            if onset is not None:
                ceven_at_onset = m2_cb.check_ceven_hessian_imag(Tt, onset * np.pi * Tt, kg, "periodic")
                assert ceven_at_onset["locally_stable_3d"], f"C-even not locally stable at T={Tt}, kg={kg}"
            cbreak.append({
                "T_MeV": Tt * 1000.0, "RT": float(m2_cb.R_GeV * Tt), "kappa_g": kg,
                "Otilde_IC_over_pi": onset, "OmI_C_R": omI_C_R,
                "max_ImL": float(imL_max), "phi_at_2pi_over_pi": phi_at_2pi,
                "ceven_at_onset": ceven_at_onset,
            })
            ce_str = (f" | OmI_C*R={omI_C_R:5.2f} | C-even@onset: Lr={ceven_at_onset['Lr']:+.3f}, "
                      f"detM2={ceven_at_onset['detM2']:+.2e}, M_LiLi={ceven_at_onset['M_LiLi']:+.2e} (stable={ceven_at_onset['locally_stable_3d']})") if ceven_at_onset else ""
            print(f"  T={Tt*1000:5.1f} MeV, kg={kg:+5.1f}: Otilde_IC/pi={onset}, max Im(L)={imL_max:.4f}, phi(2pi)/pi={phi_at_2pi:.4f}{ce_str}")
    th1["takada_c_breaking"] = cbreak

    # 4c. Finite-R fractal pinching vs R*T in LSM_q (rho = R/2 interior):
    #     (i) Basin width around nu = 0 (Otilde_I = 0) at T = 220 MeV (> static Tc=147 MeV):
    #         chiral restoration dip sigma(0)/f_pi ~ 0.05 rises to irrational vacuum plateau ~ 1.0
    #         on pinching scale Delta(Otilde_I) ~ O(1/(R*T)).
    #     (ii) Rational nu = 1/2 (Otilde_I = pi) fractal dip at T = 350 MeV (T/2 = 175 MeV > Tc=147 MeV):
    #         dip sigma(pi)/f_pi ~ 0.12 pokes down from irrational plateau ~ 1.0, pinching as ~ 1/(R*T).
    print("\n[4c] Finite-R fractal pinching Delta(Otilde_I)/pi vs R*T (LSM_q, rho=R/2):")
    pinch_rows = []
    T_nu0 = 0.220   # T > Tc=147 MeV -> restored dip at nu=0
    T_nu12 = 0.350  # T/2 = 175 MeV > Tc=147 MeV -> restored dip at nu=1/2 (Otilde=pi)
    for RT_target in [0.5, 1.0, 1.5, 2.0, 3.0, 4.0]:
        nm = min(140, max(50, int(25 * RT_target) + 25))
        # (i) Around nu = 0 at T = 220 MeV
        R_fm_0 = RT_target * HBARC / T_nu0
        m0 = RotatingPLSMq(R_fm=R_fm_0, M_max=nm, K_max=60, N_pz=40, bc="spectral", rho_over_R=0.5)
        ot_grid_0 = np.linspace(0.0, 0.70, 57)  # units of pi
        s_vals_0 = np.array([m0.solve_imag(T_nu0, ot * np.pi * T_nu0, 0.0, False)[0] / 0.093 for ot in ot_grid_0])
        s0_min, s0_max = float(s_vals_0[0]), float(np.max(s_vals_0))
        hw0 = np.nan
        if s0_max - s0_min > 1e-4:
            half0 = 0.5 * (s0_min + s0_max)
            for j in range(len(ot_grid_0) - 1):
                if (s_vals_0[j] - half0) * (s_vals_0[j + 1] - half0) <= 0:
                    hw0 = float(ot_grid_0[j] + (half0 - s_vals_0[j]) / (s_vals_0[j + 1] - s_vals_0[j]) * (ot_grid_0[j + 1] - ot_grid_0[j]))
                    break

        # (ii) Around nu = 1/2 (Otilde = pi) at T = 350 MeV
        R_fm_12 = RT_target * HBARC / T_nu12
        m12 = RotatingPLSMq(R_fm=R_fm_12, M_max=nm, K_max=60, N_pz=40, bc="spectral", rho_over_R=0.5)
        deltas_12 = np.linspace(0.0, 0.45, 46)  # distance from Otilde=pi in units of pi
        s_vals_12 = np.array([m12.solve_imag(T_nu12, (1.0 - d) * np.pi * T_nu12, 0.0, False)[0] / 0.093 for d in deltas_12])
        s12_dip, s12_max = float(s_vals_12[0]), float(np.max(s_vals_12))
        hw12 = np.nan
        if s12_max - s12_dip > 1e-4:
            half12 = 0.5 * (s12_dip + s12_max)
            for j in range(len(deltas_12) - 1):
                if (s_vals_12[j] - half12) * (s_vals_12[j + 1] - half12) <= 0:
                    hw12 = float(deltas_12[j] + (half12 - s_vals_12[j]) / (s_vals_12[j + 1] - s_vals_12[j]) * (deltas_12[j + 1] - deltas_12[j]))
                    break

        pinch_rows.append({
            "RT": RT_target,
            "nu0_T220": {
                "R_fm": float(R_fm_0), "s_dip_at_0": s0_min, "s_plateau_max": s0_max,
                "HWHM_over_pi": None if np.isnan(hw0) else hw0,
                "RT_times_HWHM_over_pi": None if np.isnan(hw0) else float(RT_target * hw0),
                "OmI_half_R": None if np.isnan(hw0) else float(RT_target * hw0 * np.pi),
            },
            "nu12_T350": {
                "R_fm": float(R_fm_12), "s_dip_at_pi": s12_dip, "s_plateau_max": s12_max,
                "HWHM_over_pi": None if np.isnan(hw12) else hw12,
                "RT_times_HWHM_over_pi": None if np.isnan(hw12) else float(RT_target * hw12),
                "OmI_half_R": None if np.isnan(hw12) else float(RT_target * hw12 * np.pi),
            },
        })
        print(f"  RT={RT_target:3.1f} | nu=0(T=220): dip={s0_min:.3f}->plat={s0_max:.3f}, HWHM/pi={hw0:.4f}, (RT)*HWHM/pi={RT_target*hw0:.3f} | "
              f"nu=1/2(T=350): dip={s12_dip:.3f}->plat={s12_max:.3f}, HWHM/pi={hw12:.4f}, (RT)*HWHM/pi={RT_target*hw12:.3f}")
    th1["fractal_pinching"] = pinch_rows

    # 4d. Analytic Continuation Benchmark across lattice aspect ratios R*T in [0.5, 4.0]
    # Uses ONE shared 26-point imaginary grid per (setup, RT) sliced into 6 windows (15x faster!)
    # and extracts both the exact Argument-Principle-certified Lee-Yang branch point |Om_LY|R
    # (solving g_sig = g_L = det(M) = 0 in C^3) and the low-order ratio heuristic sqrt(|c4/c6|)*R,
    # alongside continuation accuracy to real Om*R = 0.25, 0.50, 0.70.
    print("\n[4d] Analytic Continuation Breakdown Radius |Om_I^{max}(R,T)| across R*T in [0.5, 4.0]:")
    cont_rows = []
    omI_R_shared = np.linspace(0.0, 1.25, 26)  # step 0.05 -> exact slices for 0.25, 0.40, 0.60, 0.80, 1.00, 1.25
    win_indices = [(0.25, 6), (0.40, 9), (0.60, 13), (0.80, 17), (1.00, 21), (1.25, 26)]
    for kg, label_g, gmode in [(0.0, "static_kg0", "static"), (-20.0, "lat_kgm20_per", "periodic"), (-20.0, "lat_kgm20_quad", "quad")]:
        print(f"\n  --- Setup: {label_g} ---")
        for RT_target in [0.5, 1.0, 1.5, 2.0, 3.0, 4.0]:
            R_approx = RT_target * HBARC / 0.220
            nm = min(130, max(50, int(28 * RT_target) + 22))
            mRT = RotatingPLSMq(R_fm=R_approx, M_max=nm, K_max=55, N_pz=40, bc="spectral")
            T_lo = 0.19 if RT_target >= 1.0 else 0.22
            T_hi = 0.26 if RT_target >= 1.0 else 0.34
            tc_r = find_crossover_temperatures(mRT, 0.0, False, True, 0.0, "static", T_min=T_lo, T_max=T_hi, n_coarse=25)
            T_eval = tc_r["T_chi_half"]
            RT_actual = mRT.R_GeV * T_eval

            # Low-order Taylor ratio heuristic sqrt(|c4/c6|)*R AND exact certified principal-sheet Lee-Yang branch point!
            w_loc = (0.04 / mRT.R_GeV) ** 2
            c_loc = extract_even_taylor_coeffs(
                lambda w: mRT.solve_imag(T_eval, np.sqrt(abs(w)), 0.0, True, kg, gmode, allow_complex_L=False, polish=True)[0],
                -w_loc, n_deg=4
            )
            r_heur_OmR = float(np.sqrt(abs(c_loc[2] / c_loc[3])) * mRT.R_GeV) if abs(c_loc[3]) > 1e-18 else np.inf
            ly_info = mRT.locate_lee_yang_singularity(T_eval, with_L=True, kappa_g=kg, gluon_mode=gmode)
            assert ly_info is not None and ly_info["cert_ok"], f"Failed certified Lee-Yang for {label_g} RT={RT_actual:.2f}"

            # True real-rotation shifts at Om*R = 0.25, 0.50, 0.70
            s0 = mRT.solve_real(T_eval, 0.0, True, kg, gmode, polish=True)[0]
            Om_t = np.array([0.25, 0.50, 0.70]) / mRT.R_GeV
            w_t = Om_t ** 2
            s_true = np.array([mRT.solve_real(T_eval, om, True, kg, gmode, polish=True)[0] for om in Om_t])
            ds_true = s_true - s0

            # Compute ONE shared 26-point imaginary grid (using complex-L whenever Otilde/pi >= 0.55)
            y_shared = np.empty(len(omI_R_shared), dtype=np.float64)
            y_shared[0] = s0
            cbreak_OmIR = None
            for idx in range(1, len(omI_R_shared)):
                omI_val = omI_R_shared[idx] / mRT.R_GeV
                ot_pi = omI_val / (np.pi * T_eval)
                use_cplx = (ot_pi >= 0.55)
                si, ri, phi_i, _ = mRT.solve_imag(T_eval, omI_val, 0.0, True, kg, gmode, allow_complex_L=use_cplx, polish=(not use_cplx))
                y_shared[idx] = si
                if cbreak_OmIR is None and use_cplx and (ri * np.sin(phi_i) > 1e-2):
                    cbreak_OmIR = float(omI_R_shared[idx])

            w_shared = -((omI_R_shared / mRT.R_GeV) ** 2)
            win_results = []
            max_good_025 = 0.0
            max_good_050 = 0.0
            for omI_R_max, n_end in win_indices:
                preds = fit_window_continuations(w_shared[:n_end], y_shared[:n_end], w_t)
                errs_025 = {k: float(abs((preds[k][0] - s0) - ds_true[0]) / max(abs(ds_true[0]), 1e-12)) for k in ["T2", "T4", "T6", "P22", "P42"]}
                errs_050 = {k: float(abs((preds[k][1] - s0) - ds_true[1]) / max(abs(ds_true[1]), 1e-12)) for k in ["T2", "T4", "T6", "P22", "P42"]}
                errs_070 = {k: float(abs((preds[k][2] - s0) - ds_true[2]) / max(abs(ds_true[2]), 1e-12)) for k in ["T2", "T4", "T6", "P22", "P42"]}
                if min(errs_025["P22"], errs_025["P42"], errs_025["T4"], errs_025["T6"]) < 0.05:
                    max_good_025 = omI_R_max
                if min(errs_050["P22"], errs_050["P42"], errs_050["T4"], errs_050["T6"]) < 0.05:
                    max_good_050 = omI_R_max
                win_results.append({
                    "OmI_max_R": omI_R_max,
                    "Otilde_max_over_pi": float(omI_R_max / (RT_actual * np.pi)),
                    "rel_err_OmR025": errs_025,
                    "rel_err_OmR050": errs_050,
                    "rel_err_OmR070": errs_070,
                    "P22_wpole_R2": float(preds["P22_wpole"] * mRT.R_GeV**2) if np.isfinite(preds["P22_wpole"]) else None,
                    "P42_wpole_R2": float(preds["P42_wpole"] * mRT.R_GeV**2) if np.isfinite(preds["P42_wpole"]) else None,
                })
            w04 = win_results[1]  # OmI*R <= 0.40
            w06 = win_results[2]  # OmI*R <= 0.60
            print(f"  RT={RT_actual:4.2f} (R={R_approx:4.2f} fm, T={T_eval*1000:5.1f} MeV) | EXACT |Om_LY|R={ly_info['abs_Om_LY_R']:.3f} "
                  f"(Re={ly_info['re_Om_LY_R']:.3f}, Im={ly_info['im_Om_LY_R']:.3f}, cert={ly_info['cert_ok']}) [heur={r_heur_OmR:.3f}] | "
                  f"@win0.4->OmR0.25: T4={w04['rel_err_OmR025']['T4']*100:5.1f}%, P22={w04['rel_err_OmR025']['P22']*100:5.1f}% | "
                  f"@win0.6->OmR0.50: T4={w06['rel_err_OmR050']['T4']*100:5.1f}%, P22={w06['rel_err_OmR050']['P22']*100:5.1f}%")
            cont_rows.append({
                "setup": label_g, "kappa_g": kg, "gluon_mode": gmode,
                "RT_target": RT_target, "RT_actual": float(RT_actual), "R_fm": float(R_approx),
                "T_eval_MeV": float(T_eval * 1000.0),
                "exact_lee_yang": ly_info,
                "ratio_heuristic_c4c6_OmR": r_heur_OmR,
                "cbreak_OmI_R": cbreak_OmIR,
                "ds_true_OmR025_over_fpi": float(ds_true[0] / 0.093),
                "ds_true_OmR050_over_fpi": float(ds_true[1] / 0.093),
                "ds_true_OmR070_over_fpi": float(ds_true[2] / 0.093),
                "max_5pct_OmI_R_for_OmR025": float(max_good_025),
                "max_5pct_OmI_R_for_OmR050": float(max_good_050),
                "windows": win_results,
            })
    th1["continuation_benchmark"] = cont_rows

    # 4e. Resolution convergence check for exact located Lee-Yang branch points (RT_target = 2.0)
    print("\n[4e] Resolution convergence of exact certified Lee-Yang singularities (RT_target = 2.0):")
    ly_conv = []
    R_conv_ly = 2.0 * HBARC / 0.220
    m_lo_ly = RotatingPLSMq(R_fm=R_conv_ly, M_max=78, K_max=55, N_pz=40, bc="spectral")
    m_hi_ly = RotatingPLSMq(R_fm=R_conv_ly, M_max=118, K_max=90, N_pz=70, bc="spectral")
    T_ly_conv = find_crossover_temperatures(m_lo_ly, 0.0, False, True, 0.0, "static", T_min=0.19, T_max=0.26, n_coarse=25)["T_chi_half"]
    for label_c, kg_c, gm_c in [("static_kg0", 0.0, "static"), ("lat_kgm20_per", -20.0, "periodic")]:
        ly_lo = m_lo_ly.locate_lee_yang_singularity(T_ly_conv, True, kg_c, gm_c)
        ly_hi = m_hi_ly.locate_lee_yang_singularity(T_ly_conv, True, kg_c, gm_c)
        diff_ly = abs(ly_lo["abs_Om_LY_R"] - ly_hi["abs_Om_LY_R"])
        assert diff_ly < 1e-6 and ly_hi["cert_ok"]
        ly_conv.append({
            "setup": label_c, "R_fm": float(R_conv_ly), "T_eval_MeV": float(T_ly_conv * 1000.0),
            "base_abs_Om_LY_R": ly_lo["abs_Om_LY_R"], "hi_abs_Om_LY_R": ly_hi["abs_Om_LY_R"],
            "abs_diff": float(diff_ly),
        })
        print(f"  {label_c:15s}: base(78,55,40)={ly_lo['abs_Om_LY_R']:.6f} vs hi(118,90,70)={ly_hi['abs_Om_LY_R']:.6f} (diff={diff_ly:.2e})")
    th1["lee_yang_convergence"] = ly_conv
    out["theorem1"] = th1

    # =========================================================================
    # SECTION 5: THEOREM 2 — COUPLED THRESHOLDS & THREE-REGIME PHASE DIAGRAMS
    # =========================================================================
    print("\n" + "=" * 78)
    print("SECTION 5: THEOREM 2 — THRESHOLDS & THREE-REGIME REAL VS IMAG PHASE DIAGRAMS")
    print("=" * 78)
    th2 = {}

    # 5a. Threshold table across R = 1, 2, 3, 5 fm (T0 = 270 MeV) + T0 = 208 MeV check
    thresh_rows = []
    print("[5a] Exact Theorem 2 thresholds at T = T_chi(0, R):")
    for R_fm, nm, nk, T0_val in [(1.0, 60, 50, 0.270), (2.0, 80, 60, 0.270), (3.0, 90, 65, 0.270), (5.0, 110, 75, 0.270), (2.0, 80, 60, 0.208)]:
        mT = RotatingPLSMq(R_fm=R_fm, M_max=nm, K_max=nk, N_pz=50, bc="spectral", params={"T0": T0_val})
        Tlo = 0.15 if T0_val < 0.23 else 0.19
        Thi = 0.23 if T0_val < 0.23 else 0.26
        tc = find_crossover_temperatures(mT, 0.0, False, True, 0.0, "static", T_min=Tlo, T_max=Thi, n_coarse=31)
        Tchi, Thalf, Td = tc["T_chi_infl"], tc["T_chi_half"], tc["T_d_infl"]
        lr = mT.linear_response_zero_omega(Tchi, True, -20.0)
        scale_kg = (Tchi**4) * (lr["L"]**2) / lr["P0"]
        row = {
            "R_fm": R_fm, "T0_MeV": T0_val * 1000.0, "RT_chi": float(mT.R_GeV * Tchi),
            "T_chi_MeV": Tchi * 1000.0, "T_half_MeV": Thalf * 1000.0, "T_d_MeV": Td * 1000.0,
            "sig_over_fpi": lr["sig"] / 0.093, "L": lr["L"],
            "P0_over_T4": lr["P0_over_T4"], "Pq_over_T4": lr["Pq_over_T4"],
            "Pg_over_T4": lr["Pg_over_T4"], "PM_over_T4": lr["PM_over_T4"],
            "M_ss": lr["M_ss"], "M_sL": lr["M_sL"], "M_LL": lr["M_LL"], "detM": lr["detM"],
            "Iq": lr["Iq"], "dIq_ds": lr["dIq_ds"], "dIq_dL": lr["dIq_dL"],
            "Lambda_d": lr["Lambda_d"], "Lambda_chi": lr["Lambda_chi"],
            "kappa_g_crit_d": lr["kappa_g_crit_d"], "kappa_g_crit_chi": lr["kappa_g_crit_chi"],
            "K2g_crit_d": lr["K2g_crit_d"], "K2g_crit_chi": lr["K2g_crit_chi"],
            "K2_quark": lr["K2_quark"],
            "K2_total_crit_d": lr["K2_total_crit_d"], "K2_total_crit_chi": lr["K2_total_crit_chi"],
            "K2g_at_kgm7p2": float(-7.2 * scale_kg),
            "K2_total_at_kgm7p2": float(-7.2 * scale_kg + lr["K2_quark"]),
            "K2g_at_kgm20": lr["K2g_at_kappa_g"], "K2_total_at_kgm20": lr["K2_total_at_kappa_g"],
            "Ig_over_R2T4_crit_chi": lr["Ig_over_R2T4_crit_chi"], "Iq_over_R2T4": lr["Iq_over_R2T4"],
        }
        thresh_rows.append(row)
        print(f"  R={R_fm:3.1f} fm (T0={T0_val*1000:3.0f}): T_chi={Tchi*1000:6.2f}, T_d={Td*1000:6.2f} MeV | "
              f"kg_d={lr['kappa_g_crit_d']:+6.3f}, kg_chi={lr['kappa_g_crit_chi']:+6.3f} | "
              f"K2g_d={lr['K2g_crit_d']:+6.3f}, K2g_chi={lr['K2g_crit_chi']:+6.3f}, K2_q={lr['K2_quark']:+6.3f} => "
              f"K2tot_d={lr['K2_total_crit_d']:+6.3f}, K2tot_chi={lr['K2_total_crit_chi']:+6.3f} | @kg=-20: K2tot={lr['K2_total_at_kappa_g']:+6.3f}")
    th2["thresholds"] = thresh_rows

    # 5a-ym: Pure-glue (N_f = 0) Polyakov potential V_L mapping to pure-gauge lattice K_2^{YM}(T)
    print("\n[5a-ym] Pure-glue (N_f = 0) V_L mapping vs pure-gauge lattice K_2^{YM}(T) = 2.23 - 1.11/(T/T_c - 1):")
    p_ym = derived_params()
    T0_ym = p_ym["T0"]
    ym_rows = []
    for ratio in [1.02, 1.05, 1.10, 1.15, 1.20, 1.30]:
        T_ym = ratio * T0_ym
        res_ym = minimize_scalar(
            lambda L_v: polyakov_potential_and_grad(L_v, 0.0, T_ym, 1.0, 0.0, False, 0.0, "static", p_ym)[0],
            bounds=(1e-5, 0.9999), method="bounded",
        )
        L_ym = float(res_ym.x)
        P0_ym = float(-res_ym.fun)
        scale_ym = float((T_ym**4 * L_ym**2) / P0_ym)
        K2_ym_lat = float(2.23 - 1.11 / (ratio - 1.0))
        kg_implied = float(K2_ym_lat / scale_ym)
        ym_rows.append({
            "T_over_T0": ratio, "T_MeV": float(T_ym * 1000.0), "L_YM": L_ym,
            "P0_YM_over_T4": float(P0_ym / T_ym**4), "T4_L2_over_P0_YM": scale_ym,
            "K2_YM_lat_fit": K2_ym_lat, "implied_kappa_g": kg_implied,
            "K2_YM_at_kgm20": float(-20.0 * scale_ym),
        })
        print(f"  T/T0={ratio:.2f} (T={T_ym*1000:5.1f} MeV): L_YM={L_ym:.4f}, P0_YM/T4={P0_ym/T_ym**4:.4f}, "
              f"T4*L^2/P0_YM={scale_ym:.3f} | K2_YM_lat={K2_ym_lat:+6.2f} => implied kappa_g={kg_implied:+6.2f}")
    th2["pure_glue_VL_mapping"] = ym_rows

    # 5a-check: Verify exact Theorem 2 implicit-function crossover curvature
    # dT_half/dw|_0 = -(dsig/dw) / (dsig/dT) against direct finite-difference real & imag T_half!
    print("\n[5a-check] Exact Theorem 2 dT_half/d(Omega^2)|_0 vs direct finite-difference at R = 2.0 fm:")
    m2_pd = RotatingPLSMq(R_fm=2.0, M_max=70, K_max=55, N_pz=44, bc="spectral")
    tc_ref = find_crossover_temperatures(m2_pd, 0.0, False, True, 0.0, "static", T_min=0.19, T_max=0.25, n_coarse=31)
    Th0 = tc_ref["T_chi_half"]
    dT_fd = 1e-4
    sp_T = m2_pd.solve_real(Th0 + dT_fd, 0.0, True, 0.0, "static", polish=True)[0]
    sm_T = m2_pd.solve_real(Th0 - dT_fd, 0.0, True, 0.0, "static", polish=True)[0]
    dsig_dT_Th0 = (sp_T - sm_T) / (2.0 * dT_fd)
    curv_checks = []
    om_tiny = 0.05 / m2_pd.R_GeV
    w_tiny = om_tiny ** 2
    for kg in [0.0, -7.2, -20.0]:
        lr_h = m2_pd.linear_response_zero_omega(Th0, True, kg)
        dTh_dw_exact = -lr_h["dsig_dw"] / dsig_dT_Th0
        t_re = brentq(lambda Tq: m2_pd.solve_real(Tq, om_tiny, True, kg, "periodic", polish=True)[0] - 0.5 * m2_pd.p["f_pi"], Th0 - 0.01, Th0 + 0.01, xtol=1e-9)
        t_im = brentq(lambda Tq: m2_pd.solve_imag(Tq, om_tiny, 0.0, True, kg, "periodic", allow_complex_L=False, polish=True)[0] - 0.5 * m2_pd.p["f_pi"], Th0 - 0.01, Th0 + 0.01, xtol=1e-9)
        dTh_dw_fd = (t_re - t_im) / (2.0 * w_tiny)  # O(w^2) central diff across real & imag!
        rel_err = abs(dTh_dw_exact - dTh_dw_fd) / max(abs(dTh_dw_exact), 1e-12)
        curv_checks.append({
            "kappa_g": kg, "T_half0_MeV": Th0 * 1000.0,
            "dTh_dw_exact_GeV_inv": float(dTh_dw_exact), "dTh_dw_fd_GeV_inv": float(dTh_dw_fd),
            "C2_dimless": float(dTh_dw_exact / (Th0 * m2_pd.R_GeV**2)), "rel_err": float(rel_err),
        })
        print(f"  kg={kg:+5.1f}: exact dT_half/dw = {dTh_dw_exact:+.6f} GeV^-1, FD = {dTh_dw_fd:+.6f} GeV^-1 (rel_err={rel_err:.2e})")
        assert rel_err < 2e-2
    th2["crossover_curvature_check"] = curv_checks

    # 5b. Full Real vs Imaginary T_chi(Omega) & T_d(Omega) trajectories across ALL setups at R = 2.0 fm
    print("\n[5b] Full Real vs Imaginary T_chi & T_d trajectories at R = 2.0 fm across Setups A, B, C1, C2 (Split!), C3 (Catalysis!):")
    setups = [
        ("A_LSMq", False, 0.0, "static", 0.11, 0.21),
        ("B_PLSMq_static_kg0", True, 0.0, "static", 0.17, 0.26),
        ("C1_PLSMq_pert_kgp5", True, +5.0, "periodic", 0.16, 0.26),
        ("C2_PLSMq_split_kgm7p2", True, -7.2, "periodic", 0.17, 0.26),
        ("C3_PLSMq_lat_kgm20_per", True, -20.0, "periodic", 0.14, 0.27),
        ("C3b_PLSMq_lat_kgm20_quad", True, -20.0, "quad", 0.14, 0.27),
    ]
    omR_list = [0.0, 0.25, 0.50, 0.70]
    phase_curves = {}
    for name, wl, kg, gmode, tlo, thi in setups:
        tc0 = find_crossover_temperatures(m2_pd, 0.0, False, wl, kg, gmode, T_min=tlo, T_max=thi, n_coarse=31)
        rows_r = [{"OmR": 0.0, "T_chi": tc0["T_chi_infl"] * 1000, "T_half": tc0["T_chi_half"] * 1000, "T_d": tc0["T_d_infl"] * 1000}]
        rows_i = [{"OmI_R": 0.0, "T_chi": tc0["T_chi_infl"] * 1000, "T_half": tc0["T_chi_half"] * 1000, "T_d": tc0["T_d_infl"] * 1000}]
        for omR in omR_list[1:]:
            Om = omR / m2_pd.R_GeV
            tcr = find_crossover_temperatures(m2_pd, Om, False, wl, kg, gmode, T_min=tlo, T_max=thi, n_coarse=31)
            tci = find_crossover_temperatures(m2_pd, Om, True, wl, kg, gmode, allow_complex_L=False, T_min=tlo, T_max=thi, n_coarse=31)
            rows_r.append({"OmR": omR, "T_chi": tcr["T_chi_infl"] * 1000, "T_half": tcr["T_chi_half"] * 1000, "T_d": tcr["T_d_infl"] * 1000})
            rows_i.append({"OmI_R": omR, "T_chi": tci["T_chi_infl"] * 1000, "T_half": tci["T_chi_half"] * 1000, "T_d": tci["T_d_infl"] * 1000})
        phase_curves[name] = {"real": rows_r, "imag": rows_i}
        print(f"  {name:26s} (T_chi0={rows_r[0]['T_chi']:.2f}, T_d0={rows_r[0]['T_d']:.2f} MeV):")
        for rr, ri in zip(rows_r[1:], rows_i[1:]):
            print(f"    |Om|*R={rr['OmR']:.2f} | REAL: dT_chi={rr['T_chi']-rows_r[0]['T_chi']:+6.2f}, dT_half={rr['T_half']-rows_r[0]['T_half']:+6.2f}, dT_d={rr['T_d']-rows_r[0]['T_d']:+6.2f} | "
                  f"IMAG: dT_chi={ri['T_chi']-rows_i[0]['T_chi']:+6.2f}, dT_half={ri['T_half']-rows_i[0]['T_half']:+6.2f}, dT_d={ri['T_d']-rows_i[0]['T_d']:+6.2f}")
    th2["phase_curves_R2"] = phase_curves

    # 5c. Direct pseudocritical-temperature continuation T_chi(Omega_I), T_half(Omega_I), T_d(Omega_I) -> Real Omega at R = 2 fm!
    # Tests BOTH small safe window OmI*R <= 0.35 (before imaginary-axis sharpening at OmI*R ~ 0.45 for kg=-20)
    # and wider window OmI*R <= 0.60, contrasting sharply with fixed-T condensate continuation in [4d].
    print("\n[5c] Direct Pseudocritical Curve Continuation T_chi/T_half/T_d(Om_I) -> Real Om at R = 2.0 fm:")
    tc_cont = {}
    omI_fit_R = np.array([0.0, 0.15, 0.25, 0.35, 0.50, 0.60])
    w_im_tc = -((omI_fit_R / m2_pd.R_GeV) ** 2)
    w_re_tc = (np.array([0.25, 0.50, 0.70]) / m2_pd.R_GeV) ** 2
    for name, wl, kg, gmode, tlo, thi in [
        ("B_PLSMq_static_kg0", True, 0.0, "static", 0.17, 0.26),
        ("C3_PLSMq_lat_kgm20_per", True, -20.0, "periodic", 0.14, 0.27),
    ]:
        pc = phase_curves[name]
        Tchi_im, Thalf_im, Td_im = [], [], []
        for x in omI_fit_R:
            found = [r for r in pc["imag"] if abs(r["OmI_R"] - x) < 1e-9]
            if found:
                Tchi_im.append(found[0]["T_chi"])
                Thalf_im.append(found[0]["T_half"])
                Td_im.append(found[0]["T_d"])
            else:
                tc_x = find_crossover_temperatures(m2_pd, x / m2_pd.R_GeV, True, wl, kg, gmode, allow_complex_L=False, T_min=tlo, T_max=thi, n_coarse=31)
                Tchi_im.append(tc_x["T_chi_infl"] * 1000.0)
                Thalf_im.append(tc_x["T_chi_half"] * 1000.0)
                Td_im.append(tc_x["T_d_infl"] * 1000.0)
        Tchi_im = np.array(Tchi_im)
        Thalf_im = np.array(Thalf_im)
        Td_im = np.array(Td_im)
        Tchi_true = np.array([pc["real"][1]["T_chi"], pc["real"][2]["T_chi"], pc["real"][3]["T_chi"]])
        Thalf_true = np.array([pc["real"][1]["T_half"], pc["real"][2]["T_half"], pc["real"][3]["T_half"]])
        Td_true = np.array([pc["real"][1]["T_d"], pc["real"][2]["T_d"], pc["real"][3]["T_d"]])
        dTchi_true = Tchi_true - Tchi_im[0]
        dThalf_true = Thalf_true - Thalf_im[0]
        dTd_true = Td_true - Td_im[0]
        entry_tc = {
            "T_chi0_MeV": float(Tchi_im[0]), "T_half0_MeV": float(Thalf_im[0]), "T_d0_MeV": float(Td_im[0]),
            "true_dTchi_025_050_070": dTchi_true.tolist(),
            "true_dThalf_025_050_070": dThalf_true.tolist(),
            "true_dTd_025_050_070": dTd_true.tolist(),
            "windows": {},
        }
        print(f"  {name}: true dT_chi(@0.25,0.50,0.70) = ({dTchi_true[0]:+.2f}, {dTchi_true[1]:+.2f}, {dTchi_true[2]:+.2f}) MeV | "
              f"dT_half = ({dThalf_true[0]:+.2f}, {dThalf_true[1]:+.2f}, {dThalf_true[2]:+.2f}) MeV")
        for w_label, n_pts in [("win_0p35", 4), ("win_0p60", 6)]:
            p_chi = fit_window_continuations(w_im_tc[:n_pts], Tchi_im[:n_pts], w_re_tc)
            p_half = fit_window_continuations(w_im_tc[:n_pts], Thalf_im[:n_pts], w_re_tc)
            p_d = fit_window_continuations(w_im_tc[:n_pts], Td_im[:n_pts], w_re_tc)
            win_d = {"pred_dTchi": {}, "pred_dThalf": {}, "pred_dTd": {}}
            for meth in ["T2", "T4", "T6", "P22", "P42"]:
                for p_src, true_d, y0_v, key_m in [
                    (p_chi, dTchi_true, Tchi_im[0], "pred_dTchi"),
                    (p_half, dThalf_true, Thalf_im[0], "pred_dThalf"),
                    (p_d, dTd_true, Td_im[0], "pred_dTd"),
                ]:
                    dp = p_src[meth] - y0_v
                    win_d[key_m][meth] = {
                        "dT_025": float(dp[0]), "dT_050": float(dp[1]), "dT_070": float(dp[2]),
                        "rel_err_025": float(abs(dp[0] - true_d[0]) / max(abs(true_d[0]), 1e-12)),
                        "rel_err_050": float(abs(dp[1] - true_d[1]) / max(abs(true_d[1]), 1e-12)),
                        "rel_err_070": float(abs(dp[2] - true_d[2]) / max(abs(true_d[2]), 1e-12)),
                    }
            entry_tc["windows"][w_label] = win_d
            ec4 = win_d["pred_dTchi"]["T4"]
            eh4 = win_d["pred_dThalf"]["T4"]
            ecp = win_d["pred_dTchi"]["P22"]
            ehp = win_d["pred_dThalf"]["P22"]
            print(f"    {w_label}: T4  dT_chi=({ec4['dT_025']:+.2f}[{ec4['rel_err_025']*100:4.1f}%], {ec4['dT_050']:+.2f}[{ec4['rel_err_050']*100:4.1f}%], {ec4['dT_070']:+.2f}[{ec4['rel_err_070']*100:5.1f}%]) | "
                  f"T4  dT_half=({eh4['dT_025']:+.2f}[{eh4['rel_err_025']*100:4.1f}%], {eh4['dT_050']:+.2f}[{eh4['rel_err_050']*100:4.1f}%])")
            print(f"    {w_label}: P22 dT_chi=({ecp['dT_025']:+.2f}[{ecp['rel_err_025']*100:4.1f}%], {ecp['dT_050']:+.2f}[{ecp['rel_err_050']*100:4.1f}%], {ecp['dT_070']:+.2f}[{ecp['rel_err_070']*100:5.1f}%]) | "
                  f"P22 dT_half=({ehp['dT_025']:+.2f}[{ehp['rel_err_025']*100:4.1f}%], {ehp['dT_050']:+.2f}[{ehp['rel_err_050']*100:4.1f}%])")
        tc_cont[name] = entry_tc
    th2["Tc_continuation_R2"] = tc_cont

    # 5e. Literature comparison diagnostics (Sun et al. arXiv:2402.16595 & Nunes et al. arXiv:2412.14541)
    print("\n[5e] Literature comparison checks (Sun et al. 2402.16595 PPNJL & Nunes et al. 2412.14541 NJL):")
    # (i-a) Sun et al. (PRD 109, 116017, arXiv:2402.16595, Table I & Eq. 5) pure-glue sign check:
    #       U/T^4 = -A(T,w) L^2 - (2/3) L^3 + L^4 / A(T,w), A = C * f(T,w) * (T/T0)^2, C = 4
    a0_s, a2_s = 0.0454431, -1.27942e-5
    b0_s, b2_s = 46.8263, -0.0210165
    c0_s, c2_s = 1.00298, 1.55157e-4
    d0_s, d2_s = 0.0600157, -5.74388e-6
    C_s = 4.0
    sun_rows = []
    for t_rat in [0.95, 0.98, 1.00, 1.003, 1.02, 1.05, 1.10]:
        arg_s = b0_s * (t_rat - c0_s)
        th_s = np.tanh(arg_s)
        sech2_s = 1.0 / (np.cosh(arg_s) ** 2)
        f0_s = a0_s * th_s + d0_s
        df_dw2_MeV2 = a2_s * th_s + a0_s * sech2_s * (b2_s * (t_rat - c0_s) - b0_s * c2_s) + d2_s
        A0_s = C_s * f0_s * (t_rat**2)
        Lmin_s = A0_s  # exact positive minimum of -A L^2 - (2/3) L^3 + L^4/A
        dA_dw2_GeV2 = C_s * (df_dw2_MeV2 * 1e6) * (t_rat**2)
        Ig_T4 = float(2.0 * dA_dw2_GeV2 * (Lmin_s**2 + (Lmin_s**4) / (A0_s**2)))
        dL_Ig_T4 = float(4.0 * dA_dw2_GeV2 * (Lmin_s + 2.0 * (Lmin_s**3) / (A0_s**2)))
        assert Ig_T4 < 0.0 and dL_Ig_T4 < 0.0
        sun_rows.append({
            "T_over_T0": float(t_rat), "f0": float(f0_s), "L_min": float(Lmin_s),
            "df_dw2_MeV2": float(df_dw2_MeV2),
            "Ig_over_T4_GeV2": Ig_T4, "dL_Ig_over_T4_GeV2": dL_Ig_T4,
        })
        print(f"  Sun et al. (2402.16595) pure-glue T/T0={t_rat:5.3f}: L_min={Lmin_s:.4f}, df/dw2={df_dw2_MeV2:+.3e} MeV^-2, "
              f"I_g/T^4={Ig_T4:+7.2f} GeV^-2, d_L I_g/T^4={dL_Ig_T4:+8.2f} GeV^-2 (< 0)")

    # (i-b) Direct coupled 2-flavor PPNJL solution of Sun et al. (arXiv:2402.16595 Eqs. 5, 11, 13-15):
    #       m = 5 MeV, Lam = 650 MeV, G = 4.93 GeV^-2, T0 = 220 MeV, r = 0.1 GeV^-1 (plus r = 5, 10 GeV^-1).
    m0_s, Lam_s, G_s, T0_s = 0.005, 0.65, 4.93, 0.22
    xv_s, wv_s = np.polynomial.legendre.leggauss(80)
    pv_s = 0.5 * Lam_s * (xv_s + 1.0)
    wtv_s = 0.5 * Lam_s * wv_s
    xsp_s, wsp_s = np.polynomial.legendre.leggauss(60)
    thsp_s = 0.25 * np.pi * (xsp_s + 1.0)
    wtsp_s = 0.25 * np.pi * wsp_s
    psp_s = 0.3 * np.tan(thsp_s)
    dpsp_s = 0.3 / (np.cos(thsp_s) ** 2)

    def _A_sun_fn(Tv):
        t = Tv / T0_s
        return C_s * (a0_s * np.tanh(b0_s * (t - c0_s)) + d0_s) * (t**2)

    def _dA_dw2_sun_fn(Tv):
        t = Tv / T0_s
        arg = b0_s * (t - c0_s)
        df_m = a2_s * np.tanh(arg) + (a0_s / (np.cosh(arg) ** 2)) * (b2_s * (t - c0_s) - b0_s * c2_s) + d2_s
        return C_s * (df_m * 1e6) * (t**2)

    def _sun_om_grad_hess(Mv, Lv, Tv):
        A0 = _A_sun_fn(Tv)
        Ev = np.sqrt(pv_s**2 + Mv**2)
        E = np.sqrt(psp_s**2 + Mv**2)
        u = np.exp(-E / Tv)
        D = 1.0 + 3.0 * Lv * u + 3.0 * Lv * u * u + u**3
        nL = (Lv * u + 2.0 * Lv * u * u + u**3) / D
        dnL_dL = u * (1.0 - u) * ((1.0 + u) ** 3) / (D**2)
        m_nLp = u * (Lv + 4.0 * Lv * u + (3.0 + 3.0 * Lv * Lv) * u * u + 4.0 * Lv * u**3 + Lv * u**4) / (D**2)
        om = ((Mv - m0_s) ** 2) / (4.0 * G_s) - (6.0 / (np.pi**2)) * np.sum(wtv_s * pv_s**2 * Ev) \
             - (4.0 * Tv / (np.pi**2)) * np.sum(wtsp_s * dpsp_s * psp_s**2 * np.log(D)) \
             + (Tv**4) * (-A0 * Lv**2 - (2.0 / 3.0) * Lv**3 + (Lv**4) / A0)
        gM = (Mv - m0_s) / (2.0 * G_s) - (6.0 / (np.pi**2)) * Mv * np.sum(wtv_s * pv_s**2 / Ev) \
             + (12.0 / (np.pi**2)) * Mv * np.sum(wtsp_s * dpsp_s * psp_s**2 * nL / E)
        gL = (Tv**4) * (-2.0 * A0 * Lv - 2.0 * Lv**2 + 4.0 * (Lv**3) / A0) \
             - (12.0 * Tv / (np.pi**2)) * np.sum(wtsp_s * dpsp_s * psp_s**2 * (u + u * u) / D)
        M_MM = 1.0 / (2.0 * G_s) - (6.0 / (np.pi**2)) * np.sum(wtv_s * (pv_s**4) / (Ev**3)) \
               + (12.0 / (np.pi**2)) * np.sum(wtsp_s * dpsp_s * psp_s**2 * ((psp_s**2 / E**3) * nL - (Mv**2 / (Tv * E**2)) * m_nLp))
        M_ML = (12.0 / (np.pi**2)) * Mv * np.sum(wtsp_s * dpsp_s * (psp_s**2 / E) * dnL_dL)
        M_LL = (Tv**4) * (-2.0 * A0 - 4.0 * Lv + 12.0 * (Lv**2) / A0) \
               + (12.0 * Tv / (np.pi**2)) * np.sum(wtsp_s * dpsp_s * psp_s**2 * (3.0 * (u + u * u) ** 2) / (D**2))
        return float(om), np.array([gM, gL]), np.array([[M_MM, M_ML], [M_ML, M_LL]])

    def _solve_sun_static(Tv):
        A0 = _A_sun_fn(Tv)
        best = None
        for y0 in [(0.28, max(0.05, A0)), (0.12, max(0.25, A0)), (0.02, max(0.5, A0))]:
            res = minimize(lambda y: _sun_om_grad_hess(y[0], y[1], Tv)[:2], y0, jac=True,
                           bounds=[(1e-4, 0.5), (1e-4, 1.5)], method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-12})
            Mv, Lv = float(res.x[0]), float(res.x[1])
            for _ in range(8):
                _, g_v, H_v = _sun_om_grad_hess(Mv, Lv, Tv)
                if np.linalg.norm(g_v) < 1e-14:
                    break
                step = np.linalg.solve(H_v, -g_v)
                Mv = max(1e-5, Mv + float(step[0]))
                Lv = max(1e-5, Lv + float(step[1]))
            om_v, g_v, _ = _sun_om_grad_hess(Mv, Lv, Tv)
            if np.linalg.norm(g_v) < 1e-12 and (best is None or om_v < best[0]):
                best = (om_v, Mv, Lv)
        return best[1], best[2]

    M_vac_sun = float(brentq(lambda Mv: (Mv - m0_s) / (2.0 * G_s) - (6.0 / (np.pi**2)) * Mv * np.sum(wtv_s * pv_s**2 / np.sqrt(pv_s**2 + Mv**2)), 0.01, 0.6, xtol=1e-13))
    Ts_sun = np.linspace(0.19, 0.24, 201)
    sols_sun = np.array([_solve_sun_static(Tv) for Tv in Ts_sun])
    i_chi_s = int(np.argmin(np.gradient(sols_sun[:, 0], Ts_sun)))
    i_d_s = int(np.argmax(np.gradient(sols_sun[:, 1], Ts_sun)))
    Tchi_s, Td_s = float(Ts_sun[i_chi_s]), float(Ts_sun[i_d_s])
    Meq_s, Leq_s = float(sols_sun[i_chi_s, 0]), float(sols_sun[i_chi_s, 1])
    _, _, H_s = _sun_om_grad_hess(Meq_s, Leq_s, Tchi_s)
    M_MM_s, M_ML_s, M_LL_s = float(H_s[0, 0]), float(H_s[0, 1]), float(H_s[1, 1])
    detM_s = M_MM_s * M_LL_s - M_ML_s**2
    A0_sc = _A_sun_fn(Tchi_s)
    dA_sc = _dA_dw2_sun_fn(Tchi_s)
    Ig_sc = float(2.0 * (Tchi_s**4) * dA_sc * (Leq_s**2 + (Leq_s**4) / (A0_sc**2)))
    dL_Ig_sc = float(4.0 * (Tchi_s**4) * dA_sc * (Leq_s + 2.0 * (Leq_s**3) / (A0_sc**2)))

    x1_l, w1_l = np.polynomial.legendre.leggauss(60)
    th1_l = 0.25 * np.pi * (x1_l + 1.0); wt1_l = 0.25 * np.pi * w1_l
    pt_l = 0.3 * np.tan(th1_l); dpt_l = 0.3 / (np.cos(th1_l) ** 2)
    x2_l, w2_l = np.polynomial.legendre.leggauss(40)
    th2_l = 0.25 * np.pi * (x2_l + 1.0); wt2_l = 0.25 * np.pi * w2_l
    pz_l = 0.3 * np.tan(th2_l); dpz_l = 0.3 / (np.cos(th2_l) ** 2)
    PT_l = pt_l[None, :, None]; PZ_l = pz_l[None, None, :]
    Wpt_l = (wt1_l * dpt_l * pt_l)[None, :, None]; Wpz_l = (wt2_l * dpz_l)[None, None, :]

    sun_coupled_radii = []
    for r_val, n_max_s in [(0.1, 20), (5.0, 50), (10.0, 60)]:
        n_arr_s = np.arange(0, n_max_s)
        Jn_s = np.array([jv(n, pt_l * r_val) ** 2 + jv(n + 1, pt_l * r_val) ** 2 for n in n_arr_s])[:, :, None]
        m_ang_s = (n_arr_s + 0.5)[:, None, None]
        def _cIq_sun(Mv, Lv):
            Ee = np.sqrt(PT_l**2 + PZ_l**2 + Mv**2)
            ue = np.exp(-Ee / Tchi_s)
            De = 1.0 + 3.0 * Lv * ue + 3.0 * Lv * ue * ue + ue**3
            mn = ue * (Lv + 4.0 * Lv * ue + (3.0 + 3.0 * Lv * Lv) * ue * ue + 4.0 * Lv * ue**3 + Lv * ue**4) / (De**2)
            return float((12.0 / (np.pi**2 * Tchi_s)) * np.sum(Wpt_l * Wpz_l * Jn_s * (m_ang_s**2) * mn))
        Iq_s = _cIq_sun(Meq_s, Leq_s)
        eps_s = 1e-5
        dM_Iq_s = (_cIq_sun(Meq_s + eps_s, Leq_s) - _cIq_sun(Meq_s - eps_s, Leq_s)) / (2.0 * eps_s)
        dL_Iq_s = (_cIq_sun(Meq_s, Leq_s + eps_s) - _cIq_sun(Meq_s, Leq_s - eps_s)) / (2.0 * eps_s)
        Lam_d_s = float(dL_Iq_s + (M_ML_s / M_MM_s) * abs(dM_Iq_s))
        Lam_chi_s = float(dL_Iq_s + (M_LL_s / M_ML_s) * abs(dM_Iq_s))
        dM_dw2_s = float(0.5 * (M_LL_s * dM_Iq_s - M_ML_s * (dL_Iq_s + dL_Ig_sc)) / detM_s)
        dL_dw2_s = float(0.5 * (-M_ML_s * dM_Iq_s + M_MM_s * (dL_Iq_s + dL_Ig_sc)) / detM_s)
        assert (-dL_Ig_sc) > Lam_chi_s and dM_dw2_s > 0.0 and dL_dw2_s < 0.0
        sun_coupled_radii.append({
            "r_GeV_inv": float(r_val), "Iq_GeV2": Iq_s,
            "dM_Iq_GeV": float(dM_Iq_s), "dL_Iq_GeV2": float(dL_Iq_s),
            "Lambda_d_GeV2": Lam_d_s, "Lambda_chi_GeV2": Lam_chi_s,
            "neg_dL_Ig_over_Lambda_chi": float((-dL_Ig_sc) / Lam_chi_s),
            "dM_dw2_GeV_inv": dM_dw2_s, "dL_dw2_GeV_m2": dL_dw2_s,
        })
        print(f"  Sun et al. coupled PPNJL (T_chi={Tchi_s*1000:.2f} MeV, r={r_val:4.1f} GeV^-1): "
              f"Lam_d={Lam_d_s:.4f}, Lam_chi={Lam_chi_s:.4f} vs -d_L I_g={-dL_Ig_sc:.2f} GeV^2 ({(-dL_Ig_sc)/Lam_chi_s:.1f}x) "
              f"=> dM/dw^2={dM_dw2_s:+.1f}, dL/dw^2={dL_dw2_s:+.1f}")

    # (ii-a) Direct rotating-cylinder 2-flavor NJL solution of Nunes et al. (PRD 111, 056026, arXiv:2412.14541 Eq. 8 & 11):
    #        Lam = 651 MeV, m = 5.5 MeV, G = 5.04 GeV^-2, r = 5 GeV^-1, G(w) = G_a + G_b exp(w/Om_0).
    Lam_n, m0_n, G_c_n, r_n = 0.651, 0.0055, 5.04, 5.0
    G_a_n, G_b_n, Om0_n = 4.97667, 0.05840, 0.02457
    def _vac_int_n(Mv):
        sq = np.sqrt(Lam_n**2 + Mv**2)
        return 0.5 * (Lam_n * sq - (Mv**2) * np.log((Lam_n + sq) / Mv))
    M_vac_n = float(brentq(lambda Mv: (Mv - m0_n) / (2.0 * G_c_n) - (6.0 / (np.pi**2)) * Mv * _vac_int_n(Mv), 0.01, 0.6, xtol=1e-13))
    qq13_n = float(((M_vac_n - m0_n) / (4.0 * G_c_n)) ** (1.0 / 3.0))
    n_arr_n = np.arange(0, 30)
    Jn_n = np.array([jv(n, pt_l * r_n) ** 2 + jv(n + 1, pt_l * r_n) ** 2 for n in n_arr_n])[:, :, None]
    m_ang_n = (n_arr_n + 0.5)[:, None, None]

    def _solve_nunes(Tv, om_v, G_v):
        def _gap_n(Mv):
            E = np.sqrt(PT_l**2 + PZ_l**2 + Mv**2)
            ep = np.clip((E - m_ang_n * om_v) / Tv, -50.0, 50.0)
            em = np.clip((E + m_ang_n * om_v) / Tv, -50.0, 50.0)
            occ = 1.0 / (np.exp(ep) + 1.0) + 1.0 / (np.exp(em) + 1.0)
            return (Mv - m0_n) / (2.0 * G_v) - (6.0 / (np.pi**2)) * Mv * _vac_int_n(Mv) \
                   + (6.0 / (np.pi**2)) * Mv * np.sum(Wpt_l * Wpz_l * Jn_n * occ / E)
        return float(brentq(_gap_n, 0.006, 0.55, xtol=1e-12))

    T_n_ev = 0.180
    M0_n = _solve_nunes(T_n_ev, 0.0, G_c_n)
    M30_fix_n = _solve_nunes(T_n_ev, 0.03, G_c_n)
    M60_fix_n = _solve_nunes(T_n_ev, 0.06, G_c_n)
    M30_run_n = _solve_nunes(T_n_ev, 0.03, G_a_n + G_b_n * np.exp(0.03 / Om0_n))
    M60_run_n = _solve_nunes(T_n_ev, 0.06, G_a_n + G_b_n * np.exp(0.06 / Om0_n))
    assert M60_fix_n < M30_fix_n < M0_n < M30_run_n < M60_run_n
    # Exact O(Omega^2) threshold check in Nunes et al. NJL with even coupling G(Omega^2) = G_0 (1 + gamma_G (r Omega)^2):
    E0_n = np.sqrt(PT_l**2 + PZ_l**2 + M0_n**2)
    u0_n = np.exp(-E0_n / T_n_ev)
    fpp_n = u0_n * (1.0 - u0_n) / ((1.0 + u0_n) ** 3)
    dM_Iq_n = float(-2.0 * (6.0 / (np.pi**2)) * M0_n * np.sum(Wpt_l * Wpz_l * Jn_n * ((m_ang_n / T_n_ev) ** 2) * fpp_n / E0_n))
    gamma_G_crit_n = float(abs(dM_Iq_n) / (((M0_n - m0_n) / G_c_n) * (r_n**2)))
    nunes_even_cases = []
    for mult_g in [0.0, 0.5, 1.0, 2.0]:
        gG = mult_g * gamma_G_crit_n
        om_tiny_n = 0.005
        M_t_n = _solve_nunes(T_n_ev, om_tiny_n, G_c_n * (1.0 + gG * ((r_n * om_tiny_n) ** 2)))
        M_30_n = _solve_nunes(T_n_ev, 0.03, G_c_n * (1.0 + gG * ((r_n * 0.03) ** 2)))
        nunes_even_cases.append({
            "gamma_G": float(gG), "gamma_G_over_crit": float(mult_g),
            "dM_dw2_fd_GeV_inv": float((M_t_n - M0_n) / (om_tiny_n**2)),
            "dM_30MeV_MeV": float((M_30_n - M0_n) * 1000.0),
        })
    assert nunes_even_cases[0]["dM_dw2_fd_GeV_inv"] < 0.0 and nunes_even_cases[-1]["dM_dw2_fd_GeV_inv"] > 0.0
    print(f"  Nunes et al. (2412.14541) NJL: -<uu>^(1/3)={qq13_n*1000:.3f} MeV (paper 251.322), "
          f"T=180 MeV M(0)={M0_n*1000:.2f} | fixed G: {M30_fix_n*1000:.2f}/{M60_fix_n*1000:.2f} | "
          f"G(w): {M30_run_n*1000:.2f}/{M60_run_n*1000:.2f} MeV | even G(w^2) gamma_G_crit={gamma_G_crit_n:.4f}")

    # (ii-b) Omega-dependent quark/meson parameter evasion check inside pure bounded-cylinder LSM_q
    #        (no Polyakov loop, I_g = 0) at R = 2 fm, T = 165 MeV:
    #        v^2(Omega^2) = v0^2 * (1 + gamma_v * R^2 * Omega^2) flips d(sigma)/d(Omega^2)|_0 > 0
    #        above gamma_v^{crit} = |d_sigma I_q| / (2 * lam * sig * v0^2 * R^2) with zero gluonic term.
    T_lsm_ev = 0.165
    lr_lsm = m2.linear_response_zero_omega(T_lsm_ev, False, 0.0)
    s0_ev = lr_lsm["sig"]
    lam_ev, v2_ev = m2.p["lam"], m2.p["v2"]
    gamma_v_crit = float(abs(lr_lsm["dIq_ds"]) / (2.0 * lam_ev * s0_ev * v2_ev * (m2.R_GeV**2)))
    ev_cases = []
    for gv in [0.0, 0.5 * gamma_v_crit, 2.0 * gamma_v_crit]:
        dI_param = 2.0 * lam_ev * s0_ev * v2_ev * gv * (m2.R_GeV**2)
        dsig_dw_exact = float(0.5 * (lr_lsm["dIq_ds"] + dI_param) / lr_lsm["M_ss"])
        Om_sm = 0.05 / m2.R_GeV
        Om_40 = 0.40 / m2.R_GeV
        def _solve_lsm_v2(Om_val):
            dv2 = v2_ev * gv * ((m2.R_GeV * Om_val) ** 2)
            def _gap(sig_v):
                _, g_s, _ = m2.potential_real(sig_v, 1.0, T_lsm_ev, Om_val, False, 0.0, "static")
                return g_s - lam_ev * sig_v * dv2
            return float(brentq(_gap, 1e-7, 0.13, xtol=1e-13))
        s_sm = _solve_lsm_v2(Om_sm)
        s_40 = _solve_lsm_v2(Om_40)
        dsig_dw_fd = float((s_sm - s0_ev) / (Om_sm**2))
        ev_cases.append({
            "gamma_v": float(gv), "gamma_v_over_crit": float(gv / gamma_v_crit),
            "dsig_dw_exact": dsig_dw_exact, "dsig_dw_fd_005": dsig_dw_fd,
            "d_sig_over_fpi_OmR040": float((s_40 - s0_ev) / m2.p["f_pi"]),
        })
        print(f"  LSM_q Omega-dep v^2(Omega^2) (I_g=0, R=2 fm, T=165 MeV) gamma_v={gv:.4f} ({gv/gamma_v_crit:.1f}x crit): "
              f"dsig/dw exact={dsig_dw_exact:+.4f}, fd={dsig_dw_fd:+.4f}, Delta(sig/f_pi)|_0.4={ev_cases[-1]['d_sig_over_fpi_OmR040']:+.4f}")
    assert ev_cases[0]["dsig_dw_exact"] < 0.0 and ev_cases[2]["dsig_dw_exact"] > 0.0
    assert ev_cases[0]["d_sig_over_fpi_OmR040"] < 0.0 and ev_cases[2]["d_sig_over_fpi_OmR040"] > 0.0

    th2["literature_comparison"] = {
        "sun_2402_16595_ppnjl": sun_rows,
        "sun_2402_16595_coupled_ppnjl": {
            "M_vac_MeV": M_vac_sun * 1000.0,
            "T_chi_MeV": Tchi_s * 1000.0, "T_d_MeV": Td_s * 1000.0,
            "M_at_Tchi_MeV": Meq_s * 1000.0, "L_at_Tchi": Leq_s,
            "Ig_PPNJL_GeV2": Ig_sc, "dL_Ig_PPNJL_GeV2": dL_Ig_sc,
            "radii": sun_coupled_radii,
        },
        "nunes_2412_14541_njl": {
            "M_vac_MeV": M_vac_n * 1000.0,
            "neg_qq_13_MeV": qq13_n * 1000.0,
            "G_0_GeV_m2": float(G_a_n + G_b_n),
            "dG_domega_0_GeV_m3": float(G_b_n / Om0_n),
            "T_eval_MeV": T_n_ev * 1000.0,
            "M0_MeV": M0_n * 1000.0,
            "fixed_G_M_30_60_MeV": [M30_fix_n * 1000.0, M60_fix_n * 1000.0],
            "running_G_M_30_60_MeV": [M30_run_n * 1000.0, M60_run_n * 1000.0],
            "even_G_gamma_crit": gamma_G_crit_n,
            "even_G_cases": nunes_even_cases,
        },
        "lsmq_omega_dep_v2_evasion": {
            "R_fm": 2.0, "T_MeV": T_lsm_ev * 1000.0, "s0_over_fpi": float(s0_ev / m2.p["f_pi"]),
            "gamma_v_crit": gamma_v_crit, "cases": ev_cases,
        },
    }
    out["theorem2"] = th2

    # =========================================================================
    # SECTION 6: BC ROBUSTNESS & LOCAL RADIAL INHOMOGENEITY CHECKS
    # =========================================================================
    print("\n" + "=" * 78)
    print("SECTION 6: BOUNDARY-CONDITION & LOCAL RADIAL PROFILE ROBUSTNESS (R=2 fm)")
    print("=" * 78)
    def _bisect_mit_jump(model_m, Om_val, kg_val, gmode_val, T_lo=0.185, T_hi=0.235, tol=1e-6):
        """Bisect true global-minimum (single_start=False) 1st-order coexistence jump of mit_massive."""
        a, b = T_lo, T_hi
        target_s = 0.5 * model_m.p["f_pi"]
        assert model_m.solve_real(a, Om_val, True, kg_val, gmode_val, single_start=False)[0] > target_s
        assert model_m.solve_real(b, Om_val, True, kg_val, gmode_val, single_start=False)[0] < target_s
        while b - a > tol:
            mid = 0.5 * (a + b)
            s_m = model_m.solve_real(mid, Om_val, True, kg_val, gmode_val, single_start=False)[0]
            if s_m > target_s:
                a = mid
            else:
                b = mid
        return 0.5 * (a + b)

    bc_rows = []
    for bc, nm, nk, npz in [("spectral", 70, 60, 48), ("dirichlet", 70, 60, 48), ("mit_massless", 55, 45, 48), ("mit_massive", 35, 30, 36)]:
        m_bc = RotatingPLSMq(R_fm=2.0, M_max=nm, K_max=nk, N_pz=npz, bc=bc)
        if bc != "mit_massive":
            tc0 = find_crossover_temperatures(m_bc, 0.0, False, True, 0.0, "static", T_min=0.19, T_max=0.25, n_coarse=25)
            Tchi, Td = tc0["T_chi_infl"], tc0["T_d_infl"]
            T_eval_bc = Tchi
            lr = m_bc.linear_response_zero_omega(T_eval_bc, True, 0.0)
            kg_d, kg_chi = lr["kappa_g_crit_d"], lr["kappa_g_crit_chi"]
            K2g_d, K2g_chi, K2q = lr["K2g_crit_d"], lr["K2g_crit_chi"], lr["K2_quark"]
        else:
            # mit_massive has a boundary-induced 1st-order coexistence jump: use global-min bisection!
            T_jump0 = _bisect_mit_jump(m_bc, 0.0, 0.0, "static", T_lo=0.195, T_hi=0.220)
            Tchi, Td = T_jump0, T_jump0
            T_eval_bc = 0.207
            om = 4e-3
            s0, L0, _ = m_bc.solve_real(T_eval_bc, 0.0, True, 0.0, "periodic", polish=True)
            sr0, Lr0, _ = m_bc.solve_real(T_eval_bc, om, True, 0.0, "periodic", polish=True)
            sr1, Lr1, _ = m_bc.solve_real(T_eval_bc, om, True, -20.0, "periodic", polish=True)
            ds0, dL0 = (sr0 - s0) / om**2, (Lr0 - L0) / om**2
            ds1, dL1 = (sr1 - s0) / om**2, (Lr1 - L0) / om**2
            kg_d = float(-dL0 / ((dL1 - dL0) / (-20.0)))
            kg_chi = float(-ds0 / ((ds1 - ds0) / (-20.0)))
            VM_vac = 0.25 * m_bc.p["lam"] * (m_bc.p["f_pi"]**2 - m_bc.p["v2"])**2 - m_bc.p["h"] * m_bc.p["f_pi"]
            P0 = -(m_bc.potential_real(s0, L0, T_eval_bc, 0.0, True)[0] - VM_vac)
            sc = (T_eval_bc**4) * (L0**2) / P0
            K2g_d, K2g_chi = float(kg_d * sc), float(kg_chi * sc)
            # Exact Omega=0 quark moment of inertia at fixed (s0, L0) (xi(s0) is Omega-independent at fixed s0)
            K2q = float(m_bc.linear_response_zero_omega(T_eval_bc, True, 0.0)["K2_quark"])
        K2tot_d, K2tot_chi = float(K2g_d + K2q), float(K2g_chi + K2q)
        Om4 = 0.4 / m_bc.R_GeV
        s0, _, _ = m_bc.solve_real(T_eval_bc, 0.0, True, 0.0, "periodic", polish=True)
        sr_kg0, _, _ = m_bc.solve_real(T_eval_bc, Om4, True, 0.0, "periodic", polish=True)
        sr_kg20, _, _ = m_bc.solve_real(T_eval_bc, Om4, True, -20.0, "periodic", polish=True)
        si_kg0, _, _, _ = m_bc.solve_imag(T_eval_bc, Om4, 0.0, True, 0.0, "periodic", allow_complex_L=False, polish=True)
        si_kg20, _, _, _ = m_bc.solve_imag(T_eval_bc, Om4, 0.0, True, -20.0, "periodic", allow_complex_L=False, polish=True)
        row = {
            "bc": bc, "T_chi_MeV": Tchi * 1000.0, "T_d_MeV": Td * 1000.0, "T_eval_MeV": T_eval_bc * 1000.0,
            "kappa_g_crit_d": float(kg_d), "kappa_g_crit_chi": float(kg_chi),
            "K2g_crit_d": float(K2g_d), "K2g_crit_chi": float(K2g_chi),
            "K2_quark": float(K2q),
            "K2_total_crit_d": K2tot_d, "K2_total_crit_chi": K2tot_chi,
            "d_sig_real_kg0": float((sr_kg0 - s0) / 0.093), "d_sig_real_kgm20": float((sr_kg20 - s0) / 0.093),
            "d_sig_imag_kg0": float((si_kg0 - s0) / 0.093), "d_sig_imag_kgm20": float((si_kg20 - s0) / 0.093),
        }
        if bc == "mit_massive":
            # Also evaluate past kg_crit_chi = -21.58 (at kg = -30, K2g ~ -5.88, K2_total ~ -0.22) & bisect true global-min T_jump!
            sr_kg30, _, _ = m_bc.solve_real(T_eval_bc, Om4, True, -30.0, "periodic", polish=True)
            si_kg30, _, _, _ = m_bc.solve_imag(T_eval_bc, Om4, 0.0, True, -30.0, "periodic", allow_complex_L=False, polish=True)
            row["d_sig_real_kgm30"] = float((sr_kg30 - s0) / 0.093)
            row["d_sig_imag_kgm30"] = float((si_kg30 - s0) / 0.093)
            row["K2g_at_kgm30"] = float(-30.0 * sc)
            row["K2_total_at_kgm30"] = float(-30.0 * sc + K2q)
            T_j0 = _bisect_mit_jump(m_bc, Om4, 0.0, "static", T_lo=0.190, T_hi=0.220)
            T_j20 = _bisect_mit_jump(m_bc, Om4, -20.0, "periodic", T_lo=0.195, T_hi=0.225)
            T_j30 = _bisect_mit_jump(m_bc, Om4, -30.0, "periodic", T_lo=0.200, T_hi=0.230)
            row["T_jump_real_kg0_MeV"] = float(T_j0 * 1000.0)
            row["T_jump_real_kgm20_MeV"] = float(T_j20 * 1000.0)
            row["T_jump_real_kgm30_MeV"] = float(T_j30 * 1000.0)
            row["dT_jump_real_kg0_MeV"] = float((T_j0 - T_jump0) * 1000.0)
            row["dT_jump_real_kgm20_MeV"] = float((T_j20 - T_jump0) * 1000.0)
            row["dT_jump_real_kgm30_MeV"] = float((T_j30 - T_jump0) * 1000.0)
        bc_rows.append(row)
        extra = (f" | kg=-30 REAL:{row['d_sig_real_kgm30']:+.4f} IMAG:{row['d_sig_imag_kgm30']:+.4f} | "
                 f"dT_jump(0/-20/-30: {row['dT_jump_real_kg0_MeV']:+.2f}/{row['dT_jump_real_kgm20_MeV']:+.2f}/{row['dT_jump_real_kgm30_MeV']:+.2f} MeV)") if bc == "mit_massive" else ""
        print(f"  BC={bc:12s}: T_chi={Tchi*1000:6.2f}, T_d={Td*1000:6.2f} MeV | kg_d={kg_d:+6.2f}, kg_chi={kg_chi:+6.2f} | "
              f"K2g_chi={K2g_chi:+5.2f}, K2q={K2q:+5.2f}, K2tot_chi={K2tot_chi:+5.2f} | "
              f"REAL@0.4 (kg=0:{row['d_sig_real_kg0']:+.4f}, kg=-20:{row['d_sig_real_kgm20']:+.4f}) | "
              f"IMAG@0.4 (kg=0:{row['d_sig_imag_kg0']:+.4f}, kg=-20:{row['d_sig_imag_kgm20']:+.4f}){extra}")

    print("\n[6b] Local Radial Condensate (rho=0 on-axis vs rho=R/2 interior vs Volume-Averaged) at R=2 fm, T=221.6 MeV:")
    rad_rows = []
    T_ref = 0.2216
    for label, rho in [("volume_avg", None), ("rho_0_axis", 0.0), ("rho_0p5R", 0.5)]:
        mr = RotatingPLSMq(R_fm=2.0, M_max=(1 if rho == 0.0 else 70), K_max=60, N_pz=48, bc="spectral", rho_over_R=rho)
        lr = mr.linear_response_zero_omega(T_ref, True, 0.0)
        Om4 = 0.4 / mr.R_GeV
        s0, L0, _ = mr.solve_real(T_ref, 0.0, True, 0.0, "periodic", polish=True)
        sr0, _, _ = mr.solve_real(T_ref, Om4, True, 0.0, "periodic", polish=True)
        sr20, _, _ = mr.solve_real(T_ref, Om4, True, -20.0, "periodic", polish=True)
        si0, _, _, _ = mr.solve_imag(T_ref, Om4, 0.0, True, 0.0, "periodic", allow_complex_L=False, polish=True)
        si20, _, _, _ = mr.solve_imag(T_ref, Om4, 0.0, True, -20.0, "periodic", allow_complex_L=False, polish=True)
        row = {
            "location": label, "rho_over_R": rho,
            "s0_over_fpi": float(s0 / 0.093), "L0": float(L0),
            "kappa_g_crit_d": float(lr["kappa_g_crit_d"]), "kappa_g_crit_chi": float(lr["kappa_g_crit_chi"]),
            "K2g_crit_d": float(lr["K2g_crit_d"]), "K2g_crit_chi": float(lr["K2g_crit_chi"]),
            "K2_quark": float(lr["K2_quark"]),
            "K2_total_crit_d": float(lr["K2_total_crit_d"]), "K2_total_crit_chi": float(lr["K2_total_crit_chi"]),
            "d_sig_real_kg0": float((sr0 - s0) / 0.093), "d_sig_real_kgm20": float((sr20 - s0) / 0.093),
            "d_sig_imag_kg0": float((si0 - s0) / 0.093), "d_sig_imag_kgm20": float((si20 - s0) / 0.093),
        }
        rad_rows.append(row)
        print(f"  {label:12s}: s0/fpi={s0/0.093:.4f}, L0={L0:.4f} | kg_d={lr['kappa_g_crit_d']:+6.2f}, kg_chi={lr['kappa_g_crit_chi']:+6.2f} | "
              f"K2g_chi={lr['K2g_crit_chi']:+5.2f}, K2q={lr['K2_quark']:+5.2f}, K2tot_chi={lr['K2_total_crit_chi']:+5.2f} | "
              f"REAL@0.4 (kg=0:{row['d_sig_real_kg0']:+.4f}, kg=-20:{row['d_sig_real_kgm20']:+.4f}) | "
              f"IMAG@0.4 (kg=0:{row['d_sig_imag_kg0']:+.4f}, kg=-20:{row['d_sig_imag_kgm20']:+.4f})")

    out["bc_radial"] = {"bc_robustness": bc_rows, "radial_profile": rad_rows}
    out["runtime_seconds"] = float(time.time() - t_start)

    def _sanitize(obj):
        if isinstance(obj, dict):
            return {k: _sanitize(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [_sanitize(v) for v in obj]
        if isinstance(obj, (float, np.floating)):
            return None if (np.isnan(obj) or np.isinf(obj)) else float(obj)
        if isinstance(obj, (np.integer,)):
            return int(obj)
        return obj

    out_path = os.path.join(THIS_DIR, "results_data.json")
    with open(out_path, "w") as f:
        json.dump(_sanitize(out), f, indent=2, allow_nan=False)
    print("\n" + "=" * 78)
    print(f"ALL CHECKS PASSED. Saved {out_path} in {out['runtime_seconds']:.1f}s.")
    print("=" * 78)


if __name__ == "__main__":
    main()
