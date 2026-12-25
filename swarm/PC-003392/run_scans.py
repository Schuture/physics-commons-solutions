#!/usr/bin/env python3
"""
Master scan and convergence suite for PC-003392:
Second-order transport of near-resonant mixing fermions in electroweak baryogenesis.

Runs using <= 2 CPU cores (OMP_NUM_THREADS=1) and writes compact CSV/JSON
data files into submission/PC-003392/data/.
"""

import csv
import json
import os
import sys
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)
sys.path.insert(0, HERE)

import ctp_resummed_solver as ctp
import kinetic_bvp_solver as bvp


# ---------------------------------------------------------------------------
# Benchmark mass matrices (T = 1.0 units; physical ref T = 100 GeV)
# ---------------------------------------------------------------------------
def tanh_f_and_derivs(z: float, Lw: float):
    t = np.tanh(z / Lw)
    s2 = 1.0 - t * t
    return 0.5 * (1.0 + t), 0.5 * s2 / Lw, -t * s2 / (Lw * Lw)


def make_m_bench_A(Delta: float, Lw: float, M1: float = 1.0, phi: float = np.pi / 3.0):
    """Benchmark A: Yukawa/chargino physical mass-splitting scan (Delta m ~ Delta in [1e-4, 10])."""
    y1, y2 = 0.3 * Delta, 0.6 * Delta
    def m_func(z):
        f, _, _ = tanh_f_and_derivs(z, Lw)
        return np.array([[M1, y2 * f * np.exp(1j * phi)], [y1 * f, M1 + Delta]], dtype=complex)
    def m_derivs_z0():
        f, f1, f2 = tanh_f_and_derivs(0.0, Lw)
        m0 = np.array([[M1, y2 * f * np.exp(1j * phi)], [y1 * f, M1 + Delta]], dtype=complex)
        m1 = np.array([[0.0, y2 * f1 * np.exp(1j * phi)], [y1 * f1, 0.0]], dtype=complex)
        m2 = np.array([[0.0, y2 * f2 * np.exp(1j * phi)], [y1 * f2, 0.0]], dtype=complex)
        return m0, m1, m2
    return m_func, m_derivs_z0


def make_m_bench_B(dM: float, Lw: float, M1: float = 1.5, phi: float = np.pi / 3.0):
    """Benchmark B: KPSS chargino avoided-crossing scan (fixed off-diagonal y1=0.3, y2=0.6)."""
    y1, y2 = 0.3, 0.6
    def m_func(z):
        f, _, _ = tanh_f_and_derivs(z, Lw)
        return np.array([[M1, y2 * f * np.exp(1j * phi)], [y1 * f, M1 + dM]], dtype=complex)
    def m_derivs_z0(z=0.0):
        f, f1, f2 = tanh_f_and_derivs(z, Lw)
        m0 = np.array([[M1, y2 * f * np.exp(1j * phi)], [y1 * f, M1 + dM]], dtype=complex)
        m1 = np.array([[0.0, y2 * f1 * np.exp(1j * phi)], [y1 * f1, 0.0]], dtype=complex)
        m2 = np.array([[0.0, y2 * f2 * np.exp(1j * phi)], [y1 * f2, 0.0]], dtype=complex)
        return m0, m1, m2
    return m_func, m_derivs_z0


def make_m_bench_C(Delta: float, Lw: float, m0_base: float = 1.0,
                   thL_max: float = 0.25, thR_max: float = 0.15,
                   alpha0: float = 0.0, phi: float = np.pi / 3.0):
    """
    Benchmark C: Exact-eigenvalue resonant flavor rotation m(z) = U_L^dag(z) diag(m1, m2) U_R(z).
    Physical mass splitting m2 - m1 = Delta EXACTLY everywhere across the wall, while
    mixing-angle gradients thL', thR' stay fixed (isolating the L_osc ~ L_w resonance and
    the width-broadened overlapping-pole transition!).
    Optional chiral phase alpha0 * f(z) connects smoothly to 2611.38991 Sec. 4 when thL=thR=0.
    """
    md = np.diag([m0_base, m0_base + Delta]).astype(complex)
    def m_func(z):
        f, _, _ = tanh_f_and_derivs(z, Lw)
        tL, tR = thL_max * f, thR_max * f
        al = alpha0 * f
        cL, sL = np.cos(tL), np.sin(tL)
        cR, sR = np.cos(tR), np.sin(tR)
        UL = np.array([[cL, -sL * np.exp(-1j * phi)], [sL * np.exp(1j * phi), cL]], dtype=complex)
        UR = np.array([[cR, -sR], [sR, cR]], dtype=complex)
        Ph = np.diag([np.exp(-1j * al), np.exp(+1j * al)])
        return UL.conj().T @ Ph @ md @ UR
    def m_derivs_z0(z=0.0):
        h = 1e-4 * Lw
        m0 = m_func(z)
        m1 = (-m_func(z + 2*h) + 8*m_func(z + h) - 8*m_func(z - h) + m_func(z - 2*h)) / (12.0 * h)
        m2 = (-m_func(z + 2*h) + 16*m_func(z + h) - 30*m0 + 16*m_func(z - h) - m_func(z - 2*h)) / (12.0 * h * h)
        return m0, m1, m2
    return m_func, m_derivs_z0


def write_csv(filename: str, rows: list):
    if not rows:
        return
    path = os.path.join(DATA_DIR, filename)
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    print(f"  wrote {path} ({len(rows)} rows)")


def save_json(filename: str, obj):
    path = os.path.join(DATA_DIR, filename)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    print(f"  wrote {path}")


# ---------------------------------------------------------------------------
# 1. Exact limits, continuity, symmetries, gamma -> 0, and HTL check
# ---------------------------------------------------------------------------
def run_exact_limits_and_continuity():
    print("[1/6] Exact limits, continuity, symmetries, gamma->0, HTL...")
    out = {}
    T = 1.0
    vw = 0.1

    # (a) Exact 2-flavor continuity (sigma=0 and sigma=3 separately, a_I != 0, b_I != 0, unequal G_L1..G_R2)
    m0 = np.array([[0.8, 0.3 * np.exp(1.1j)], [0.2, 1.1]], dtype=complex)
    m1 = np.array([[0.0, 0.04 * np.exp(1.1j)], [0.025, 0.0]], dtype=complex)
    m2 = np.array([[0.0, -0.005 * np.exp(1.1j)], [-0.003, 0.0]], dtype=complex)
    se2 = ctp.SelfEnergyParams(
        aL=np.array([0.08, -0.04]), aR=np.array([-0.03, 0.05]),
        bL=np.array([0.3, 0.5]), bR=np.array([0.2, 0.45]),
        GL=np.array([0.08, 0.16]), GR=np.array([0.13, 0.06]), T=T
    )
    # Full (vac+thermal) for sigma=0 (no UV log!) and thermal_only=True for sigma=3 (no UV log!)
    r_full = ctp.eval_local_resummed_3d(
        m0, m1, m2, se2, vw=vw, n_kperp=12, n_kz=18, n_k0=36, kmax=10.0, k0_max=36.0, thermal_only=False
    )
    r_th = ctp.eval_local_resummed_3d(
        m0, m1, m2, se2, vw=vw, n_kperp=12, n_kz=18, n_k0=36, kmax=10.0, k0_max=24.0, thermal_only=True
    )
    cont = {"sigma0_full_vac_plus_th": {}, "sigma3_thermal_only": {}}
    for a in ("L1", "L2", "L", "R", "V"):
        lhs0 = r_full["sigma0"]["dJ1_pt"][a]
        rhs0 = r_full["sigma0"]["S_mix"][a] + r_full["sigma0"]["S_sigH"][a] + r_full["sigma0"]["S_d"][a]
        cont["sigma0_full_vac_plus_th"][a] = {
            "dJ1_pt": lhs0, "S_mix": r_full["sigma0"]["S_mix"][a],
            "S_sigH": r_full["sigma0"]["S_sigH"][a], "S_d": r_full["sigma0"]["S_d"][a],
            "rel_err": abs(lhs0 - rhs0) / max(abs(lhs0), abs(rhs0), 1e-18),
        }
        lhs3 = r_th["sigma3"]["dJ1_pt"][a]
        rhs3 = r_th["sigma3"]["S_mix"][a] + r_th["sigma3"]["S_sigH"][a] + r_th["sigma3"]["S_d"][a]
        cont["sigma3_thermal_only"][a] = {
            "dJ1_pt": lhs3, "S_mix": r_th["sigma3"]["S_mix"][a],
            "S_sigH": r_th["sigma3"]["S_sigH"][a], "S_d": r_th["sigma3"]["S_d"][a],
            "rel_err": abs(lhs3 - rhs3) / max(abs(lhs3), abs(rhs3), 1e-18),
        }
    out["continuity_2flavor_general_se"] = cont

    # Also test single-(kp, kz) exact sigma=0 continuity with thermal_only=False (should be ~1e-8)
    rp0 = ctp.eval_local_resummed_point(0.3, 0.6, m0, m1, m2, se2, vw=vw, n_k0=64, k0_max=60.0, thermal_only=False)
    out["continuity_sigma0_single_mode"] = {
        a: {
            "dJ1_pt": rp0["sigma0"]["dJ1_pt"][a],
            "RHS": rp0["sigma0"]["S_mix"][a] + rp0["sigma0"]["S_sigH"][a] + rp0["sigma0"]["S_d"][a],
            "rel_err": abs(rp0["sigma0"]["dJ1_pt"][a] - (rp0["sigma0"]["S_mix"][a] + rp0["sigma0"]["S_sigH"][a] + rp0["sigma0"]["S_d"][a])) / max(abs(rp0["sigma0"]["dJ1_pt"][a]), 1e-18),
        }
        for a in ("L1", "L2", "R", "V")
    }

    # (b) Exact M_12 -> 0 limit vs Ning (2611.38991) Eqs. (4.14)-(4.15) & Appendix E
    mD, mDp, mDpp = 0.7, 0.04, -0.008
    al, a1, a2 = 0.2, 0.015, -0.003
    e = np.exp(-1j * al)
    md0 = np.diag([mD * e, 0.0])
    md1 = np.diag([(mDp - 1j * mD * a1) * e, 0.0])
    md2 = np.diag([(mDpp - 2j * mDp * a1 - 1j * mD * a2 - mD * a1**2) * e, 0.0])
    GL0, GR0 = 0.09, 0.17
    ref = ctp.eval_2611_analytic_single_dirac(mD, mDp, a1, a2, GL0, GR0, T=T, vw=vw, kmax=14.0, n_k=128)
    limit_2611 = []
    for sc in (1.0, 0.3, 0.1, 0.04):
        se1 = ctp.SelfEnergyParams(
            np.zeros(2), np.zeros(2), np.zeros(2), np.zeros(2),
            np.array([GL0 * sc, GL0 * sc]), np.array([GR0 * sc, GR0 * sc]), T=T
        )
        r1 = ctp.eval_local_resummed_3d(
            md0, md1, md2, se1, vw=vw, n_kperp=18, n_kz=24, n_k0=32, kmax=12.0, k0_max=20.0,
            thermal_only=True, proj_keys=("L1",), fast_mode=True
        )
        nL = r1["sigma0"]["J1"]["L1"]
        jLz = r1["sigma3"]["J1"]["L1"]
        dtn = r1["sigma0"]["dJ1"]["L1"]
        dzj = r1["sigma3"]["dJ1"]["L1"]
        limit_2611.append({
            "width_scale": sc,
            "GL": GL0 * sc, "GR": GR0 * sc,
            "nL": nL, "nL_ref": ref["nL"], "nL_rel_err": abs(nL - ref["nL"]) / abs(ref["nL"]),
            "jLz": jLz, "jLz_ref": ref["jLz"], "jLz_rel_err": abs(jLz - ref["jLz"]) / abs(ref["jLz"]),
            "dt_nL": dtn, "dt_nL_ref": ref["Sm_0"] + ref["Sd_0"],
            "dz_jLz": dzj, "dz_jLz_ref": ref["Sm_3"] + ref["Sd_3"],
            "dz_jLz_rel_err": abs(dzj - (ref["Sm_3"] + ref["Sd_3"])) / abs(ref["Sm_3"] + ref["Sd_3"]),
        })
    out["limit_2611_M12_zero"] = limit_2611

    # (c) Exact 2607.28321 check with Hermitian shifts (a_c, b_c) in single-flavor limit.
    # Separates CP-odd part 0.5*(O(+alpha) - O(-alpha)) from the C-breaking CP-even shift induced
    # by constant (even-in-k0) b_c (as in 2611.38991 Eq. 4.10), and verifies cp_symmetric_b=True
    # (odd-in-k0 b_c, matching HTL parity) eliminates the C-breaking shift identically!
    lim_2607 = []
    def mk_single(sgn_a):
        ev = np.exp(-1j * sgn_a * al)
        return (np.diag([mD * ev, 0.0]),
                np.diag([(mDp - 1j * sgn_a * mD * a1) * ev, 0.0]),
                np.diag([(mDpp - 2j * sgn_a * mDp * a1 - 1j * sgn_a * mD * a2 - mD * a1**2) * ev, 0.0]))
    mdp_s, mdn_s = mk_single(+1.0), mk_single(-1.0)
    for a_c, b_c in [(0.0, 0.0), (0.0, 0.4), (0.1, 0.0), (0.1, 0.4)]:
        se_h = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.01, T=T, cp_symmetric_b=False)
        r_hp = ctp.eval_local_resummed_3d(*mdp_s, se_h, vw=vw, n_kperp=14, n_kz=20, n_k0=28, kmax=12.0, k0_max=20.0, thermal_only=True, proj_keys=("L1",), fast_mode=True)
        r_hn = ctp.eval_local_resummed_3d(*mdn_s, se_h, vw=vw, n_kperp=14, n_kz=20, n_k0=28, kmax=12.0, k0_max=20.0, thermal_only=True, proj_keys=("L1",), fast_mode=True)
        nL_odd = 0.5 * (r_hp["sigma0"]["J1"]["L1"] - r_hn["sigma0"]["J1"]["L1"])
        nL_even = 0.5 * (r_hp["sigma0"]["J1"]["L1"] + r_hn["sigma0"]["J1"]["L1"])
        jLz_odd = 0.5 * (r_hp["sigma3"]["J1"]["L1"] - r_hn["sigma3"]["J1"]["L1"])
        dzj_odd = 0.5 * (r_hp["sigma3"]["dJ1"]["L1"] - r_hn["sigma3"]["dJ1"]["L1"])
        ref_h = ctp.eval_2607_semiclassical_force_single(mD, mDp, a1, a2, a_c=a_c, b_c=b_c, T=T, vw=vw, kmax=14.0, n_k=128)
        se_sym = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.01, T=T, cp_symmetric_b=True)
        r_sp = ctp.eval_local_resummed_3d(*mdp_s, se_sym, vw=vw, n_kperp=12, n_kz=16, n_k0=24, kmax=11.0, k0_max=20.0, thermal_only=True, proj_keys=("L1",), fast_mode=True)
        r_sn = ctp.eval_local_resummed_3d(*mdn_s, se_sym, vw=vw, n_kperp=12, n_kz=16, n_k0=24, kmax=11.0, k0_max=20.0, thermal_only=True, proj_keys=("L1",), fast_mode=True)
        lim_2607.append({
            "a_c": a_c, "b_c": b_c,
            "nL_CPodd_const_b": nL_odd, "nL_CPeven_const_b_Cbreaking": nL_even,
            "nL_2607": ref_h["nL"],
            "nL_rel_err": abs(nL_odd - ref_h["nL"]) / max(abs(ref_h["nL"]), 1e-18),
            "jLz_CPodd": jLz_odd, "jLz_2607": ref_h["jLz"],
            "jLz_rel_err": abs(jLz_odd - ref_h["jLz"]) / max(abs(ref_h["jLz"]), 1e-18),
            "dz_jLz_CPodd": dzj_odd, "dz_jLz_2607": ref_h["dz_jLz"],
            "dz_jLz_rel_err": abs(dzj_odd - ref_h["dz_jLz"]) / max(abs(ref_h["dz_jLz"]), 1e-18),
            "nL_CPeven_sym_b": 0.5 * (r_sp["sigma0"]["J1"]["L1"] + r_sn["sigma0"]["J1"]["L1"]),
            "nL_CPodd_sym_b": 0.5 * (r_sp["sigma0"]["J1"]["L1"] - r_sn["sigma0"]["J1"]["L1"]),
        })
    out["limit_2607_with_SigmaH"] = lim_2607

    # (d) Symmetry checks: CP-even vs CP-odd separation (unequal widths!), constant wall, real wall, static wall
    def m_phi(phi):
        f, f1, f2 = tanh_f_and_derivs(0.0, 20.0)
        return (
            np.array([[1.0, 0.3 * f * np.exp(1j * phi)], [0.2 * f, 1.05]], dtype=complex),
            np.array([[0.0, 0.3 * f1 * np.exp(1j * phi)], [0.2 * f1, 0.0]], dtype=complex),
            np.array([[0.0, 0.3 * f2 * np.exp(1j * phi)], [0.2 * f2, 0.0]], dtype=complex),
        )
    mp_pos = m_phi(+np.pi / 3.0)
    mp_neg = m_phi(-np.pi / 3.0)
    mp_zer = m_phi(0.0)
    r_pos = ctp.eval_local_resummed_3d(*mp_pos, se2, vw=vw, n_kperp=12, n_kz=16, n_k0=24, kmax=9.0, k0_max=18.0, fast_mode=True)
    r_neg = ctp.eval_local_resummed_3d(*mp_neg, se2, vw=vw, n_kperp=12, n_kz=16, n_k0=24, kmax=9.0, k0_max=18.0, fast_mode=True)
    r_zer = ctp.eval_local_resummed_3d(*mp_zer, se2, vw=vw, n_kperp=12, n_kz=16, n_k0=24, kmax=9.0, k0_max=18.0, fast_mode=True)
    r_cst = ctp.eval_local_resummed_3d(mp_pos[0], np.zeros((2, 2)), np.zeros((2, 2)), se2, vw=vw, n_kperp=8, n_kz=10, n_k0=16, kmax=8.0, k0_max=16.0, fast_mode=True)
    se_eq = ctp.SelfEnergyParams.from_uniform(0.0, 0.0, 0.2, T)
    r_zer_eq = ctp.eval_local_resummed_3d(*mp_zer, se_eq, vw=vw, n_kperp=10, n_kz=12, n_k0=20, kmax=8.0, k0_max=16.0, fast_mode=True)
    r_vw0 = ctp.eval_local_resummed_3d(*mp_pos, se_eq, vw=0.0, n_kperp=10, n_kz=12, n_k0=20, kmax=8.0, k0_max=16.0, fast_mode=True)
    out["symmetries"] = {
        "const_wall_max_J1": max(abs(r_cst[s]["J1"][a]) for s in ("sigma0", "sigma3") for a in ("L1", "L2", "L", "R", "V")),
        "real_wall_equal_widths_max_J1": max(abs(r_zer_eq[s]["J1"][a]) for s in ("sigma0", "sigma3") for a in ("L1", "L2", "L", "R", "V")),
        "static_wall_vw0_nL": r_vw0["sigma0"]["J1"]["L"],
        "static_wall_vw0_jLz": r_vw0["sigma3"]["J1"]["L"],
        "unequal_widths_real_wall_nL_CPeven": r_zer["sigma0"]["J1"]["L"],
        "unequal_widths_real_wall_nV_CPeven": r_zer["sigma0"]["J1"]["V"],
        "unequal_widths_CPodd_nL_sigma0": 0.5 * (r_pos["sigma0"]["J1"]["L"] - r_neg["sigma0"]["J1"]["L"]),
        "unequal_widths_CPeven_nL_sigma0": 0.5 * (r_pos["sigma0"]["J1"]["L"] + r_neg["sigma0"]["J1"]["L"]),
        "unequal_widths_CPodd_nL_sigma3_jLz": 0.5 * (r_pos["sigma3"]["J1"]["L"] - r_neg["sigma3"]["J1"]["L"]),
    }

    # (e) gamma -> 0 finiteness test at fixed Delta m = 0.05 (avoided crossing & exact chiral Dirac)
    g_test = []
    mf_c, md_c = make_m_bench_C(0.05, Lw=20.0)
    m0c, m1c, m2c = md_c(0.0)
    for gval in (0.20, 0.10, 0.05, 0.02, 0.01):
        seg = ctp.SelfEnergyParams.from_uniform(0.0, 0.0, gval, T)
        rg = ctp.eval_local_resummed_3d(m0c, m1c, m2c, seg, vw=vw, n_kperp=12, n_kz=16, n_k0=28, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        # Also test equal-width single chiral Dirac
        se1g = ctp.SelfEnergyParams.from_uniform(0.0, 0.0, gval, T)
        r1g = ctp.eval_local_resummed_3d(md0, md1, md2, se1g, vw=vw, n_kperp=12, n_kz=16, n_k0=28, kmax=9.0, k0_max=16.0, proj_keys=("L1",), fast_mode=True)
        g_test.append({
            "gamma": gval,
            "benchC_nL_tot": rg["sigma0"]["J1"]["L"],
            "benchC_nL_3": rg["sigma0"]["J1"]["L3"],
            "benchC_dtnL_tot": rg["sigma0"]["dJ1"]["L"],
            "benchC_dzjLz_tot": rg["sigma3"]["dJ1"]["L"],
            "benchC_dzjLz_3": rg["sigma3"]["dJ1"]["L3"],
            "chiral1_nL": r1g["sigma0"]["J1"]["L1"],
            "chiral1_dzjLz": r1g["sigma3"]["dJ1"]["L1"],
        })
    out["gamma_to_zero_finiteness"] = g_test

    save_json("exact_limits_and_continuity.json", out)
    return out


# ---------------------------------------------------------------------------
# 2. Scan C: Exact-eigenvalue resonant flavor rotation, Delta m/T in [1e-4, 10]
# ---------------------------------------------------------------------------
def run_scan_C():
    print("[2/6] Scan C: Exact-eigenvalue resonant flavor rotation (Delta m/T in [1e-4, 10])...")
    T = 1.0
    vw = 0.1
    Lw = 20.0
    z_grid = np.linspace(-6.0 * Lw, 6.0 * Lw, 181)
    iz0 = len(z_grid) // 2
    deltas = np.logspace(-4, 1, 16)

    rows = []
    # Self-energy cases:
    #  - small gamma = 0.01 T (< L_w^{-1} = 0.05 T): resolves sharp L_osc ~ L_w resonance in Solver B!
    #  - finite gamma = 0.08 T (> L_w^{-1}): width-broadened overlapping-pole regime (Solver A & B)!
    #  - unequal widths gamma_1 = 0.04, gamma_2 = 0.16, with chiral asymmetry & HTL-like (a, b)!
    a_c, b_c = 0.05, 0.35
    Z = 1.0 - a_c
    se_A_eq = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.08, T=T, cp_symmetric_b=True)
    se_A_kps = ctp.SelfEnergyParams.from_uniform(a=0.0, b=0.0, gamma=0.08, T=T, cp_symmetric_b=True)
    se_A_uneq = ctp.SelfEnergyParams(
        aL=np.array([a_c, a_c]), aR=np.array([a_c, a_c]),
        bL=np.array([b_c, b_c]), bR=np.array([b_c, b_c]),
        GL=np.array([0.02 * Z, 0.08 * Z]), GR=np.array([0.03 * Z, 0.06 * Z]), cp_symmetric_b=True, T=T
    )
    se_A_nw = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.015, T=T, cp_symmetric_b=True)

    for dm in deltas:
        mf_p, md_p = make_m_bench_C(float(dm), Lw=Lw, phi=np.pi / 3.0)
        mf_n, md_n = make_m_bench_C(float(dm), Lw=Lw, phi=-np.pi / 3.0)
        geom = bvp.build_profile_geometry(mf_p, z_grid)
        # Note: extract CP-odd via 0.5*(O(+phi) - O(-phi)) for Solver A (removes any CP-even unequal-width term!)
        m0p, m1p, m2p = md_p(0.0)
        m0n, m1n, m2n = md_n(0.0)

        def eval_cp_odd_A(se):
            rp = ctp.eval_local_resummed_3d(m0p, m1p, m2p, se, vw=vw, n_kperp=10, n_kz=14, n_k0=16, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
            rn = ctp.eval_local_resummed_3d(m0n, m1n, m2n, se, vw=vw, n_kperp=10, n_kz=14, n_k0=16, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
            return {
                "nL": 0.5 * (rp["sigma0"]["J1"]["L"] - rn["sigma0"]["J1"]["L"]),
                "nL3": 0.5 * (rp["sigma0"]["J1"]["L3"] - rn["sigma0"]["J1"]["L3"]),
                "jLz3": 0.5 * (rp["sigma3"]["J1"]["L3"] - rn["sigma3"]["J1"]["L3"]),
                "S0_L": 0.5 * (rp["sigma0"]["dJ1"]["L"] - rn["sigma0"]["dJ1"]["L"]),
                "S3_L": 0.5 * (rp["sigma3"]["dJ1"]["L"] - rn["sigma3"]["dJ1"]["L"]),
                "S0_L3": 0.5 * (rp["sigma0"]["dJ1"]["L3"] - rn["sigma0"]["dJ1"]["L3"]),
                "S3_L3": 0.5 * (rp["sigma3"]["dJ1"]["L3"] - rn["sigma3"]["dJ1"]["L3"]),
            }

        # Note: for equal widths, m(+phi) and m(-phi) give exact opposite CP-odd, so 1 eval suffices!
        def eval_eq_A(se):
            rp = ctp.eval_local_resummed_3d(m0p, m1p, m2p, se, vw=vw, n_kperp=10, n_kz=14, n_k0=16, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
            return {
                "nL": rp["sigma0"]["J1"]["L"], "nL3": rp["sigma0"]["J1"]["L3"],
                "jLz3": rp["sigma3"]["J1"]["L3"],
                "S0_L": rp["sigma0"]["dJ1"]["L"], "S3_L": rp["sigma3"]["dJ1"]["L"],
                "S0_L3": rp["sigma0"]["dJ1"]["L3"], "S3_L3": rp["sigma3"]["dJ1"]["L3"],
            }

        A_eq = eval_eq_A(se_A_eq)
        A_kps = eval_eq_A(se_A_kps)
        A_uneq = eval_cp_odd_A(se_A_uneq)
        A_nw = eval_eq_A(se_A_nw)

        # Solver B (resums L_osc / L_w to all orders!)
        GL_s = np.array([0.005 * Z, 0.005 * Z]); GR_s = np.array([0.005 * Z, 0.005 * Z])  # gamma = 0.01 T < 1/Lw = 0.05 T!
        GL_f = np.array([0.04 * Z, 0.04 * Z]); GR_f = np.array([0.04 * Z, 0.04 * Z])    # gamma = 0.08 T
        GL_u = np.array([0.02 * Z, 0.08 * Z]); GR_u = np.array([0.03 * Z, 0.06 * Z])    # unequal!

        b_full_s = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_s, GR_s, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="full")
        b_loc_s = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_s, GR_s, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="local_o1")
        b_kps_s = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_s, GR_s, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="kps_tree")
        b_full_f = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_f, GR_f, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="full")
        b_uneq_f = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_u, GR_u, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="full")
        b_diag_f = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_f, GR_f, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="diagonal")

        rows.append({
            "Delta_m_over_T": float(dm),
            "A_eq_nL": A_eq["nL"], "A_eq_S0_L": A_eq["S0_L"], "A_eq_S3_L": A_eq["S3_L"],
            "A_eq_nL3": A_eq["nL3"], "A_eq_jLz3": A_eq["jLz3"], "A_eq_S0_L3": A_eq["S0_L3"], "A_eq_S3_L3": A_eq["S3_L3"],
            "A_kps_S3_L": A_kps["S3_L"], "A_kps_jLz3": A_kps["jLz3"], "A_kps_S3_L3": A_kps["S3_L3"],
            "A_uneq_S0_L": A_uneq["S0_L"], "A_uneq_S3_L": A_uneq["S3_L"], "A_uneq_jLz3": A_uneq["jLz3"], "A_uneq_S3_L3": A_uneq["S3_L3"],
            "A_nw_jLz3": A_nw["jLz3"], "A_nw_S3_L": A_nw["S3_L"], "A_nw_S3_L3": A_nw["S3_L3"],
            "B_sm_full_jLz3_peak": float(np.max(np.abs(b_full_s["jLz_3"]))),
            "B_sm_full_jLz3_z0": float(b_full_s["jLz_3"][iz0]),
            "B_sm_full_S3_peak": float(np.max(np.abs(b_full_s["S_3"]))),
            "B_sm_local_jLz3_peak": float(np.max(np.abs(b_loc_s["jLz_3"]))),
            "B_sm_kps_jLz3_peak": float(np.max(np.abs(b_kps_s["jLz_3"]))),
            "B_fn_full_jLz3_peak": float(np.max(np.abs(b_full_f["jLz_3"]))),
            "B_fn_full_jLz3_z0": float(b_full_f["jLz_3"][iz0]),
            "B_fn_full_S3_peak": float(np.max(np.abs(b_full_f["S_3"]))),
            "B_fn_uneq_jLz_peak": float(np.max(np.abs(b_uneq_f["jLz_tot"]))),
            "B_fn_uneq_jLz3_peak": float(np.max(np.abs(b_uneq_f["jLz_3"]))),
            "B_fn_diag_jLz_peak": float(np.max(np.abs(b_diag_f["jLz_tot"]))),
            "B_fn_full_offdiag_peak": float(np.max(np.abs(b_full_f["nL_offdiag_mag"]))),
        })
    write_csv("scan_C_resonant_rotation.csv", rows)
    return rows


# ---------------------------------------------------------------------------
# 3. Scan A: Physical Yukawa/chargino splitting Delta m/T in [1e-4, 10]
#    (joins smoothly onto flavor-diagonal 2607.28321 semiclassical force!)
# ---------------------------------------------------------------------------
def run_scan_A():
    print("[3/6] Scan A: Physical Yukawa/chargino splitting (Delta m/T in [1e-4, 10])...")
    T = 1.0
    vw = 0.1
    Lw = 20.0
    z_grid = np.linspace(-6.0 * Lw, 6.0 * Lw, 181)
    deltas = np.logspace(-4, 1, 16)
    a_c, b_c = 0.05, 0.35
    Z = 1.0 - a_c
    se_full = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.08, T=T, cp_symmetric_b=True)
    se_kps = ctp.SelfEnergyParams.from_uniform(a=0.0, b=0.0, gamma=0.08, T=T, cp_symmetric_b=True)
    se_uneq = ctp.SelfEnergyParams(
        aL=np.array([a_c, a_c]), aR=np.array([a_c, a_c]),
        bL=np.array([b_c, b_c]), bR=np.array([b_c, b_c]),
        GL=np.array([0.02 * Z, 0.08 * Z]), GR=np.array([0.03 * Z, 0.06 * Z]), cp_symmetric_b=True, T=T
    )
    GL_f = np.array([0.04 * Z, 0.04 * Z]); GR_f = np.array([0.04 * Z, 0.04 * Z])
    rows = []

    for dm in deltas:
        mf_p, md_p = make_m_bench_A(float(dm), Lw=Lw, phi=np.pi / 3.0)
        mf_n, md_n = make_m_bench_A(float(dm), Lw=Lw, phi=-np.pi / 3.0)
        m0, m1, m2 = md_p()
        m0n, m1n, m2n = md_n()
        svals = np.sort(np.linalg.svd(m0, compute_uv=False))
        dm_phys = float(svals[1] - svals[0])

        rf = ctp.eval_local_resummed_3d(m0, m1, m2, se_full, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        rk = ctp.eval_local_resummed_3d(m0, m1, m2, se_kps, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        rup = ctp.eval_local_resummed_3d(m0, m1, m2, se_uneq, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        run = ctp.eval_local_resummed_3d(m0n, m1n, m2n, se_uneq, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)

        # Exact 2607.28321 flavor-diagonal semiclassical force prediction evaluated from local mass-basis
        # eigenvalues m_i(z) and gauge-invariant phase derivatives theta_i'(z), theta_i''(z)!
        geom = bvp.build_profile_geometry(mf_p, z_grid)
        iz0 = len(z_grid) // 2
        dz = z_grid[1] - z_grid[0]
        s_i = geom["s"][iz0]
        sp_i = (geom["s"][iz0 + 1] - geom["s"][iz0 - 1]) / (2.0 * dz)
        thp_i = geom["theta_p"][iz0]
        thpp_i = (geom["theta_p"][iz0 + 1] - geom["theta_p"][iz0 - 1]) / (2.0 * dz)
        sc_2607_tot = {"nL": 0.0, "jLz": 0.0, "dt_nL": 0.0, "dz_jLz": 0.0, "S_spin_force_vw": 0.0}
        sc_2607_const = {"dz_jLz": 0.0}
        sc_2607_bare = {"nL": 0.0, "jLz": 0.0, "dt_nL": 0.0, "dz_jLz": 0.0, "S_spin_force_vw": 0.0}
        for i in range(2):
            # Note: theta_p from build_profile_geometry uses m_d = U m V^dag; check sign matching alpha = -theta!
            r2607 = ctp.eval_2607_semiclassical_force_single(
                float(s_i[i]), float(sp_i[i]), float(-thp_i[i]), float(-thpp_i[i]),
                a_c=a_c, b_c=b_c, T=T, vw=vw, kmax=14.0, n_k=96, cp_symmetric_b=True
            )
            r2607_c = ctp.eval_2607_semiclassical_force_single(
                float(s_i[i]), float(sp_i[i]), float(-thp_i[i]), float(-thpp_i[i]),
                a_c=a_c, b_c=b_c, T=T, vw=vw, kmax=14.0, n_k=96, cp_symmetric_b=False
            )
            r2607_0 = ctp.eval_2607_semiclassical_force_single(
                float(s_i[i]), float(sp_i[i]), float(-thp_i[i]), float(-thpp_i[i]),
                a_c=0.0, b_c=0.0, T=T, vw=vw, kmax=14.0, n_k=96
            )
            sc_2607_const["dz_jLz"] += r2607_c["dz_jLz"]
            for k in sc_2607_tot:
                sc_2607_tot[k] += r2607[k]
                sc_2607_bare[k] += r2607_0[k]

        # Solver B (full vs diagonal)
        bf = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_f, GR_f, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="full")
        bd = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_f, GR_f, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="diagonal")

        rows.append({
            "Delta_over_T": float(dm),
            "Delta_m_phys_z0": dm_phys,
            "m1_z0": float(svals[0]), "m2_z0": float(svals[1]),
            "A_full_nL": rf["sigma0"]["J1"]["L"],
            "A_full_jLz": rf["sigma3"]["J1"]["L"],
            "A_full_S0_L": rf["sigma0"]["dJ1"]["L"],
            "A_full_S3_L": rf["sigma3"]["dJ1"]["L"],
            "A_full_S3_L3": rf["sigma3"]["dJ1"]["L3"],
            "A_kps_S3_L": rk["sigma3"]["dJ1"]["L"],
            "A_uneq_S0_L": 0.5 * (rup["sigma0"]["dJ1"]["L"] - run["sigma0"]["dJ1"]["L"]),
            "A_uneq_S3_L": 0.5 * (rup["sigma3"]["dJ1"]["L"] - run["sigma3"]["dJ1"]["L"]),
            "SC2607_nL": sc_2607_tot["nL"],
            "SC2607_S0_L": sc_2607_tot["dt_nL"],
            "SC2607_S3_L": sc_2607_tot["dz_jLz"],
            "SC2607_const_S3_L": sc_2607_const["dz_jLz"],
            "SC2607_bare_S3_L": sc_2607_bare["dz_jLz"],
            "SC2607_force_vw": sc_2607_tot["S_spin_force_vw"],
            "B_full_jLz_peak": float(np.max(np.abs(bf["jLz_tot"]))),
            "B_full_jLz3_peak": float(np.max(np.abs(bf["jLz_3"]))),
            "B_diag_jLz_peak": float(np.max(np.abs(bd["jLz_tot"]))),
            "B_full_S_peak": float(np.max(np.abs(bf["S_tot"]))),
            "B_full_offdiag_peak": float(np.max(np.abs(bf["nL_offdiag_mag"]))),
        })
    write_csv("scan_A_physical_splitting.csv", rows)
    return rows


# ---------------------------------------------------------------------------
# 4. Scan B: KPSS chargino avoided-crossing scan (fixed off-diagonal y1, y2)
# ---------------------------------------------------------------------------
def run_scan_B():
    print("[4/6] Scan B: KPSS chargino avoided-crossing scan...")
    T = 1.0
    vw = 0.1
    Lw = 20.0
    z_grid = np.linspace(-6.0 * Lw, 6.0 * Lw, 181)
    iz0 = len(z_grid) // 2
    dMs = np.array([-0.8, -0.4, -0.2, -0.05, 0.0, 0.05, 0.2, 0.5, 1.0, 2.0, 4.0, 7.0, 10.0])
    a_c, b_c = 0.05, 0.35
    Z = 1.0 - a_c
    se_f = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.10, T=T, cp_symmetric_b=True)
    se_nw = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.02, T=T, cp_symmetric_b=True)
    se_kps = ctp.SelfEnergyParams.from_uniform(a=0.0, b=0.0, gamma=0.10, T=T, cp_symmetric_b=True)
    se_u = ctp.SelfEnergyParams(
        aL=np.array([a_c, a_c]), aR=np.array([a_c, a_c]),
        bL=np.array([b_c, b_c]), bR=np.array([b_c, b_c]),
        GL=np.array([0.02 * Z, 0.08 * Z]), GR=np.array([0.02 * Z, 0.08 * Z]), cp_symmetric_b=True, T=T
    )
    rows = []
    for dM in dMs:
        mf_p, md_p = make_m_bench_B(float(dM), Lw=Lw, phi=np.pi / 3.0)
        mf_n, md_n = make_m_bench_B(float(dM), Lw=Lw, phi=-np.pi / 3.0)
        m0, m1, m2 = md_p(0.0)
        m0n, m1n, m2n = md_n(0.0)
        svals = np.sort(np.linalg.svd(m0, compute_uv=False))
        rf = ctp.eval_local_resummed_3d(m0, m1, m2, se_f, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        rnw = ctp.eval_local_resummed_3d(m0, m1, m2, se_nw, vw=vw, n_kperp=10, n_kz=14, n_k0=28, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        rk = ctp.eval_local_resummed_3d(m0, m1, m2, se_kps, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        rup = ctp.eval_local_resummed_3d(m0, m1, m2, se_u, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        run = ctp.eval_local_resummed_3d(m0n, m1n, m2n, se_u, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)

        geom = bvp.build_profile_geometry(mf_p, z_grid)
        dz = z_grid[1] - z_grid[0]
        s_i = geom["s"][iz0]; sp_i = (geom["s"][iz0 + 1] - geom["s"][iz0 - 1]) / (2.0 * dz)
        thp_i = geom["theta_p"][iz0]; thpp_i = (geom["theta_p"][iz0 + 1] - geom["theta_p"][iz0 - 1]) / (2.0 * dz)
        sc_S3 = 0.0; sc_S3_const = 0.0
        for i in range(2):
            r2607 = ctp.eval_2607_semiclassical_force_single(
                float(s_i[i]), float(sp_i[i]), float(-thp_i[i]), float(-thpp_i[i]),
                a_c=a_c, b_c=b_c, T=T, vw=vw, kmax=14.0, n_k=96, cp_symmetric_b=True
            )
            r2607_c = ctp.eval_2607_semiclassical_force_single(
                float(s_i[i]), float(sp_i[i]), float(-thp_i[i]), float(-thpp_i[i]),
                a_c=a_c, b_c=b_c, T=T, vw=vw, kmax=14.0, n_k=96, cp_symmetric_b=False
            )
            sc_S3 += r2607["dz_jLz"]
            sc_S3_const += r2607_c["dz_jLz"]

        rows.append({
            "delta_M_over_T": float(dM),
            "Delta_m_phys_z0": float(svals[1] - svals[0]),
            "A_full_S0_L": rf["sigma0"]["dJ1"]["L"], "A_full_S3_L": rf["sigma3"]["dJ1"]["L"],
            "A_full_S3_L3": rf["sigma3"]["dJ1"]["L3"],
            "A_nw_S3_L": rnw["sigma3"]["dJ1"]["L"], "A_nw_S3_L3": rnw["sigma3"]["dJ1"]["L3"],
            "A_kps_S3_L": rk["sigma3"]["dJ1"]["L"], "A_kps_S3_L3": rk["sigma3"]["dJ1"]["L3"],
            "A_uneq_S3_L": 0.5 * (rup["sigma3"]["dJ1"]["L"] - run["sigma3"]["dJ1"]["L"]),
            "A_uneq_S3_L3": 0.5 * (rup["sigma3"]["dJ1"]["L3"] - run["sigma3"]["dJ1"]["L3"]),
            "SC2607_S3_L": sc_S3,
            "SC2607_const_S3_L": sc_S3_const,
        })
    write_csv("scan_B_avoided_crossing.csv", rows)
    return rows


# ---------------------------------------------------------------------------
# 5. Wall-thickness scaling L_w T in {5, 10, 20, 40}, overlap check, and HTL
# ---------------------------------------------------------------------------
def run_scaling_and_htl():
    print("[5/6] Wall-thickness scaling, Solver A vs B overlap, unequal widths, HTL...")
    T = 1.0
    vw = 0.1
    a_c, b_c = 0.05, 0.35
    Z = 1.0 - a_c
    se_f = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.10, T=T, cp_symmetric_b=True)
    GL_f = np.array([0.05 * Z, 0.05 * Z]); GR_f = np.array([0.05 * Z, 0.05 * Z])

    w_rows = []
    for label, dm in [("near_deg", 1e-3), ("resonant", 0.08), ("hierarchical", 5.0)]:
        for Lw in (5.0, 10.0, 20.0, 40.0):
            mf, md = make_m_bench_C(dm, Lw=Lw, phi=np.pi / 3.0)
            m0, m1, m2 = md(0.0)
            rA = ctp.eval_local_resummed_3d(m0, m1, m2, se_f, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
            z_g = np.linspace(-6.0 * Lw, 6.0 * Lw, 241)
            geom = bvp.build_profile_geometry(mf, z_g)
            rB = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_f, GR_f, T=T, vw=vw, n_kperp=7, n_kz=10, kmax=8.5, order_mode="full")
            iz0 = len(z_g) // 2
            w_rows.append({
                "regime": label, "Delta_m": dm, "Lw_T": Lw,
                "A_nL3": rA["sigma0"]["J1"]["L3"],
                "A_jLz3": rA["sigma3"]["J1"]["L3"],
                "A_S0_L": rA["sigma0"]["dJ1"]["L"], "A_S3_L": rA["sigma3"]["dJ1"]["L"],
                "A_S3_L3": rA["sigma3"]["dJ1"]["L3"],
                "A_Lw_jLz3": Lw * rA["sigma3"]["J1"]["L3"],
                "A_Lw2_S3_L3": Lw * Lw * rA["sigma3"]["dJ1"]["L3"],
                "B_jLz3_peak": float(np.max(np.abs(rB["jLz_3"]))),
                "B_jLz3_z0": float(rB["jLz_3"][iz0]),
                "B_Lw_jLz3_peak": float(Lw * np.max(np.abs(rB["jLz_3"]))),
                "B_S3_peak": float(np.max(np.abs(rB["S_3"]))),
                "B_Lw2_S3_peak": float(Lw * Lw * np.max(np.abs(rB["S_3"]))),
            })
    write_csv("wall_thickness_scaling.csv", w_rows)

    # Unequal-width ratio scan gamma_2 / gamma_1 in {0.25, 0.5, 1.0, 2.0, 4.0} & HTL comparison
    h_rows = []
    mf_p, md_p = make_m_bench_C(0.08, Lw=20.0, phi=np.pi / 3.0)
    mf_n, md_n = make_m_bench_C(0.08, Lw=20.0, phi=-np.pi / 3.0)
    m0p, m1p, m2p = md_p(0.0); m0n, m1n, m2n = md_n(0.0)
    g1 = 0.08
    for ratio in (0.25, 0.5, 1.0, 2.0, 4.0):
        g2 = g1 * ratio
        se_r = ctp.SelfEnergyParams(
            aL=np.array([a_c, a_c]), aR=np.array([a_c, a_c]),
            bL=np.array([b_c, b_c]), bR=np.array([b_c, b_c]),
            GL=np.array([0.5 * g1 * Z, 0.5 * g2 * Z]), GR=np.array([0.5 * g1 * Z, 0.5 * g2 * Z]), cp_symmetric_b=True, T=T
        )
        rp = ctp.eval_local_resummed_3d(m0p, m1p, m2p, se_r, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        rn = ctp.eval_local_resummed_3d(m0n, m1n, m2n, se_r, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        # HTL self-energy with matching thermal mass m_T = 0.55 T (and same widths!)
        se_htl = ctp.SelfEnergyParams(
            aL=np.zeros(2), aR=np.zeros(2), bL=np.zeros(2), bR=np.zeros(2),
            GL=np.array([0.5 * g1, 0.5 * g2]), GR=np.array([0.5 * g1, 0.5 * g2]),
            use_htl=True, mTL=np.array([0.55, 0.65]), mTR=np.array([0.45, 0.55]),
            htl_eps=0.05, T=T
        )
        rph = ctp.eval_local_resummed_3d(m0p, m1p, m2p, se_htl, vw=vw, n_kperp=12, n_kz=16, n_k0=24, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        rnh = ctp.eval_local_resummed_3d(m0n, m1n, m2n, se_htl, vw=vw, n_kperp=12, n_kz=16, n_k0=24, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        h_rows.append({
            "gamma2_over_gamma1": ratio, "gamma1": g1, "gamma2": g2,
            "const_nL_CPodd": 0.5 * (rp["sigma0"]["J1"]["L"] - rn["sigma0"]["J1"]["L"]),
            "const_nL3_CPodd": 0.5 * (rp["sigma0"]["J1"]["L3"] - rn["sigma0"]["J1"]["L3"]),
            "const_S0_L_CPodd": 0.5 * (rp["sigma0"]["dJ1"]["L"] - rn["sigma0"]["dJ1"]["L"]),
            "const_S3_L_CPodd": 0.5 * (rp["sigma3"]["dJ1"]["L"] - rn["sigma3"]["dJ1"]["L"]),
            "const_S3_L3_CPodd": 0.5 * (rp["sigma3"]["dJ1"]["L3"] - rn["sigma3"]["dJ1"]["L3"]),
            "const_nL_CPeven": 0.5 * (rp["sigma0"]["J1"]["L"] + rn["sigma0"]["J1"]["L"]),
            "htl_nL_CPodd": 0.5 * (rph["sigma0"]["J1"]["L"] - rnh["sigma0"]["J1"]["L"]),
            "htl_nL3_CPodd": 0.5 * (rph["sigma0"]["J1"]["L3"] - rnh["sigma0"]["J1"]["L3"]),
            "htl_S3_L_CPodd": 0.5 * (rph["sigma3"]["dJ1"]["L"] - rnh["sigma3"]["dJ1"]["L"]),
            "htl_S3_L3_CPodd": 0.5 * (rph["sigma3"]["dJ1"]["L3"] - rnh["sigma3"]["dJ1"]["L3"]),
        })
    write_csv("overlap_and_htl_comparison.csv", h_rows)


# ---------------------------------------------------------------------------
# 6. Full convergence tables (one size beyond what we rely on!)
# ---------------------------------------------------------------------------
def run_convergence():
    print("[6/6] Convergence tables for Solver A & Solver B...")
    T = 1.0
    vw = 0.1
    Lw = 20.0
    a_c, b_c = 0.05, 0.35
    Z = 1.0 - a_c
    se = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.08, T=T, cp_symmetric_b=True)
    mf, md = make_m_bench_C(0.08, Lw=Lw, phi=np.pi / 3.0)
    m0, m1, m2 = md(0.0)

    # Solver A grid convergence (including one size beyond relied-on (10,14,22), kmax=9, k0_max=16)
    conv_A = []
    for label, nkp, nkz, nk0, kmax, k0max in [
        ("coarse", 6, 10, 12, 7.0, 12.0),
        ("prod", 10, 14, 16, 9.0, 16.0),
        ("fine", 13, 18, 20, 11.0, 20.0),
        ("extra_fine", 16, 22, 24, 13.0, 24.0),
        ("kmax_only_11", 10, 14, 16, 11.0, 16.0),
        ("kmax_only_14", 10, 14, 16, 14.0, 16.0),
        ("k0max_only_24", 10, 14, 16, 9.0, 24.0),
    ]:
        r = ctp.eval_local_resummed_3d(m0, m1, m2, se, vw=vw, n_kperp=nkp, n_kz=nkz, n_k0=nk0, kmax=kmax, k0_max=k0max, proj_keys=("L", "L3"), fast_mode=True)
        conv_A.append({
            "config": label, "n_kperp": nkp, "n_kz": nkz, "n_k0": nk0,
            "kmax": kmax, "k0_max": k0max,
            "nL": r["sigma0"]["J1"]["L"], "nL3": r["sigma0"]["J1"]["L3"],
            "S0_L": r["sigma0"]["dJ1"]["L"], "S3_L": r["sigma3"]["dJ1"]["L"],
            "S3_L3": r["sigma3"]["dJ1"]["L3"],
        })
    refA = conv_A[3]  # extra_fine
    for row in conv_A:
        row["rel_err_vs_extra_fine_S3_L3"] = abs(row["S3_L3"] - refA["S3_L3"]) / max(abs(refA["S3_L3"]), 1e-18)
        row["rel_err_vs_extra_fine_nL3"] = abs(row["nL3"] - refA["nL3"]) / max(abs(refA["nL3"]), 1e-18)

    # Solver B convergence (Nz, domain [-L, L], momentum grid, kmax; both small gamma=0.01 and finite gamma=0.08)
    GL_s = np.array([0.005 * Z, 0.005 * Z]); GR_s = np.array([0.005 * Z, 0.005 * Z])
    conv_B = []
    for label, Nz, L_mult, nkp, nkz, kmax in [
        ("coarse", 121, 4.0, 6, 8, 7.0),
        ("prod", 181, 6.0, 7, 10, 8.5),
        ("fine", 321, 8.0, 10, 14, 11.0),
        ("extra_fine", 481, 10.0, 12, 18, 13.0),
        ("Nz_481_only", 481, 6.0, 8, 12, 8.5),
        ("L_10_only", 241, 10.0, 8, 12, 8.5),
        ("kmax_12_only", 241, 6.0, 8, 12, 12.0),
    ]:
        z_g = np.linspace(-L_mult * Lw, L_mult * Lw, Nz)
        geom = bvp.build_profile_geometry(mf, z_g)
        r = bvp.integrate_bvp_cp_odd_observables(geom, a_c, b_c, GL_s, GR_s, T=T, vw=vw, n_kperp=nkp, n_kz=nkz, kmax=kmax, order_mode="full")
        iz0 = Nz // 2
        conv_B.append({
            "config": label, "Nz": Nz, "L_over_Lw": L_mult, "n_kperp": nkp, "n_kz": nkz, "kmax": kmax,
            "jLz3_peak": float(np.max(np.abs(r["jLz_3"]))),
            "jLz3_z0": float(r["jLz_3"][iz0]),
            "S3_peak": float(np.max(np.abs(r["S_3"]))),
        })
    refB = conv_B[3]  # extra_fine
    for row in conv_B:
        row["rel_err_vs_extra_fine_jLz3_peak"] = abs(row["jLz3_peak"] - refB["jLz3_peak"]) / max(abs(refB["jLz3_peak"]), 1e-18)
        row["rel_err_vs_extra_fine_jLz3_z0"] = abs(row["jLz3_z0"] - refB["jLz3_z0"]) / max(abs(refB["jLz3_z0"]), 1e-18)
        row["rel_err_vs_extra_fine_S3_peak"] = abs(row["S3_peak"] - refB["S3_peak"]) / max(abs(refB["S3_peak"]), 1e-18)

    # Also test Solver B O(partial^2) vs O(partial^1) + Solver A finite-diff check of dJ1 vs (J1(z+h)-J1(z-h))/(2h)
    h_fd = 1e-3 * Lw
    _, md_p = make_m_bench_C(0.08, Lw=Lw, phi=np.pi / 3.0)
    rp_z = ctp.eval_local_resummed_3d(*md_p(+h_fd), se, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
    rm_z = ctp.eval_local_resummed_3d(*md_p(-h_fd), se, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
    r0_z = ctp.eval_local_resummed_3d(*md_p(0.0), se, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
    fd_check = {
        "dt_nL_analytic": r0_z["sigma0"]["dJ1"]["L3"],
        "dt_nL_fd": vw * (rp_z["sigma0"]["J1"]["L3"] - rm_z["sigma0"]["J1"]["L3"]) / (2.0 * h_fd),
        "dz_jLz_analytic": r0_z["sigma3"]["dJ1"]["L3"],
        "dz_jLz_fd": (rp_z["sigma3"]["J1"]["L3"] - rm_z["sigma3"]["J1"]["L3"]) / (2.0 * h_fd),
    }
    fd_check["dt_nL_rel_err"] = abs(fd_check["dt_nL_analytic"] - fd_check["dt_nL_fd"]) / max(abs(fd_check["dt_nL_fd"]), 1e-18)
    fd_check["dz_jLz_rel_err"] = abs(fd_check["dz_jLz_analytic"] - fd_check["dz_jLz_fd"]) / max(abs(fd_check["dz_jLz_fd"]), 1e-18)

    out = {"solver_A": conv_A, "solver_B": conv_B, "solver_A_fd_derivative_check": fd_check}
    save_json("convergence_tables.json", out)
    return out


# ---------------------------------------------------------------------------
# 7. Exact Degenerate U(2) Theorem, Solver A vs B cross-check, & HTL conv
# ---------------------------------------------------------------------------
def run_u2_and_ab_crosscheck():
    print("[7/7] Degenerate U(2) theorem, Solver A vs B cross-check, HTL conv...")
    T = 1.0
    vw = 0.1
    out = {}

    # (a) Exact U(2) chiral-phase theorem at Delta m = 0 (m = m0 U_L^dag U_R)
    _, md0 = make_m_bench_C(0.0, Lw=20.0, m0_base=1.0, thL_max=0.25, thR_max=0.15, phi=np.pi / 3.0)
    m0, m1, m2 = md0(0.0)
    A_L = 1j * (m1 @ m0.conj().T - m0 @ m1.conj().T) / (2.0 * 1.0**2)
    aL_eff = float(np.real(A_L[0, 0]))
    md_1 = (np.diag([1.0, 0.0]), np.diag([-1j * aL_eff, 0.0]), np.diag([-aL_eff**2, 0.0]))
    u2_rows = []
    for gam in (0.04, 0.08, 0.20, 0.50):
        se = ctp.SelfEnergyParams.from_uniform(0.0, 0.0, gam, T)
        r2 = ctp.eval_local_resummed_3d(m0, m1, m2, se, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L3",), fast_mode=True)
        r1 = ctp.eval_local_resummed_3d(*md_1, se, vw=vw, n_kperp=10, n_kz=14, n_k0=22, kmax=9.0, k0_max=16.0, proj_keys=("L1",), fast_mode=True)
        pred = 2.0 * r1["sigma3"]["J1"]["L1"]
        u2_rows.append({
            "gamma": gam, "aL_eff": aL_eff,
            "jLz3_2flav": r2["sigma3"]["J1"]["L3"],
            "jLz3_U2_exact": pred,
            "ratio": r2["sigma3"]["J1"]["L3"] / pred,
        })
    out["degenerate_U2_theorem"] = u2_rows

    # (b) Solver A (exact 8x8 CTP) vs Solver B (KPS on-shell nonlocal BVP) across dm & gamma at Lw=40, a=b=0
    ab_rows = []
    for dm, gam in [(0.08, 0.04), (0.08, 0.08), (0.08, 0.20), (0.5, 0.02), (2.0, 0.02), (2.0, 0.08), (5.0, 0.02)]:
        mf, md = make_m_bench_C(dm, Lw=40.0, phi=np.pi / 3.0)
        se = ctp.SelfEnergyParams.from_uniform(0.0, 0.0, gam, T)
        rA = ctp.eval_local_resummed_3d(*md(0.0), se, vw=0.0, n_kperp=10, n_kz=14, n_k0=24, kmax=9.0, k0_max=16.0, proj_keys=("L3",), fast_mode=True)
        z_g = np.linspace(-6.0 * 40.0, 6.0 * 40.0, 241)
        geom = bvp.build_profile_geometry(mf, z_g)
        GL = np.array([0.5 * gam, 0.5 * gam]); GR = GL.copy()
        rB_loc = bvp.integrate_bvp_cp_odd_observables(geom, 0.0, 0.0, GL, GR, T=T, vw=0.0, n_kperp=8, n_kz=12, kmax=9.0, order_mode="local_o1")
        rB_f = bvp.integrate_bvp_cp_odd_observables(geom, 0.0, 0.0, GL, GR, T=T, vw=0.0, n_kperp=8, n_kz=12, kmax=9.0, order_mode="full")
        iz0 = len(z_g) // 2
        ab_rows.append({
            "Delta_m": dm, "gamma": gam, "Lw_T": 40.0,
            "A_jLz3": rA["sigma3"]["J1"]["L3"],
            "B_local_jLz3_z0": float(rB_loc["jLz_3"][iz0]),
            "B_full_jLz3_z0": float(rB_f["jLz_3"][iz0]),
            "B_full_jLz3_peak": float(np.max(np.abs(rB_f["jLz_3"]))),
            "ratio_A_over_B_local": rA["sigma3"]["J1"]["L3"] / rB_loc["jLz_3"][iz0],
            "ratio_A_over_B_full": rA["sigma3"]["J1"]["L3"] / rB_f["jLz_3"][iz0],
        })
    out["solver_A_vs_B_crosscheck"] = ab_rows

    # (c) HTL light-cone convergence check at r=0.5 (gamma1=0.08, gamma2=0.04, htl_eps=0.05)
    _, md_p = make_m_bench_C(0.08, Lw=20.0, phi=np.pi / 3.0)
    _, md_n = make_m_bench_C(0.08, Lw=20.0, phi=-np.pi / 3.0)
    se_htl = ctp.SelfEnergyParams(
        np.zeros(2), np.zeros(2), np.zeros(2), np.zeros(2),
        np.array([0.04, 0.02]), np.array([0.04, 0.02]),
        use_htl=True, mTL=np.array([0.55, 0.65]), mTR=np.array([0.45, 0.55]),
        htl_eps=0.05, T=T
    )
    htl_conv = []
    for label, nkp, nkz, nk0 in [("coarse", 8, 12, 18), ("prod", 12, 16, 24), ("fine", 15, 20, 28)]:
        rp = ctp.eval_local_resummed_3d(*md_p(0.0), se_htl, vw=vw, n_kperp=nkp, n_kz=nkz, n_k0=nk0, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        rn = ctp.eval_local_resummed_3d(*md_n(0.0), se_htl, vw=vw, n_kperp=nkp, n_kz=nkz, n_k0=nk0, kmax=9.0, k0_max=16.0, proj_keys=("L", "L3"), fast_mode=True)
        htl_conv.append({
            "config": label, "n_kperp": nkp, "n_kz": nkz, "n_k0": nk0,
            "nL_CPodd": 0.5 * (rp["sigma0"]["J1"]["L"] - rn["sigma0"]["J1"]["L"]),
            "nL3_CPodd": 0.5 * (rp["sigma0"]["J1"]["L3"] - rn["sigma0"]["J1"]["L3"]),
            "S3_L_CPodd": 0.5 * (rp["sigma3"]["dJ1"]["L"] - rn["sigma3"]["dJ1"]["L"]),
            "S3_L3_CPodd": 0.5 * (rp["sigma3"]["dJ1"]["L3"] - rn["sigma3"]["dJ1"]["L3"]),
        })
    out["htl_r05_convergence"] = htl_conv

    # (d) Exact apples-to-apples 2607.28321 check with cp_symmetric_b=True
    mD, mDp, mDpp, al, a1, a2 = 0.7, 0.04, -0.008, 0.2, 0.015, -0.003
    lim_sym = []
    def mk_single(sgn_a):
        ev = np.exp(-1j * sgn_a * al)
        return (np.diag([mD * ev, 0.0]),
                np.diag([(mDp - 1j * sgn_a * mD * a1) * ev, 0.0]),
                np.diag([(mDpp - 2j * sgn_a * mDp * a1 - 1j * sgn_a * mD * a2 - mD * a1**2) * ev, 0.0]))
    mdp_s, mdn_s = mk_single(+1.0), mk_single(-1.0)
    for a_c, b_c in [(0.0, 0.4), (0.1, 0.4)]:
        se_sym = ctp.SelfEnergyParams.from_uniform(a=a_c, b=b_c, gamma=0.01, T=T, cp_symmetric_b=True)
        rsp = ctp.eval_local_resummed_3d(*mdp_s, se_sym, vw=vw, n_kperp=14, n_kz=20, n_k0=28, kmax=12.0, k0_max=20.0, proj_keys=("L1",), fast_mode=True)
        rsn = ctp.eval_local_resummed_3d(*mdn_s, se_sym, vw=vw, n_kperp=14, n_kz=20, n_k0=28, kmax=12.0, k0_max=20.0, proj_keys=("L1",), fast_mode=True)
        ref_sym = ctp.eval_2607_semiclassical_force_single(mD, mDp, a1, a2, a_c=a_c, b_c=b_c, T=T, vw=vw, kmax=14.0, n_k=128, cp_symmetric_b=True)
        nL_o = 0.5 * (rsp["sigma0"]["J1"]["L1"] - rsn["sigma0"]["J1"]["L1"])
        jL_o = 0.5 * (rsp["sigma3"]["J1"]["L1"] - rsn["sigma3"]["J1"]["L1"])
        dz_o = 0.5 * (rsp["sigma3"]["dJ1"]["L1"] - rsn["sigma3"]["dJ1"]["L1"])
        lim_sym.append({
            "a_c": a_c, "b_c": b_c,
            "nL_sym_b": nL_o, "nL_2607_sym_b": ref_sym["nL"], "nL_rel_err": abs(nL_o - ref_sym["nL"]) / abs(ref_sym["nL"]),
            "jLz_sym_b": jL_o, "jLz_2607_sym_b": ref_sym["jLz"], "jLz_rel_err": abs(jL_o - ref_sym["jLz"]) / abs(ref_sym["jLz"]),
            "dzjLz_sym_b": dz_o, "dzjLz_2607_sym_b": ref_sym["dz_jLz"], "dzjLz_rel_err": abs(dz_o - ref_sym["dz_jLz"]) / abs(ref_sym["dz_jLz"]),
            "nL_CPeven": 0.5 * (rsp["sigma0"]["J1"]["L1"] + rsn["sigma0"]["J1"]["L1"]),
        })
    out["limit_2607_sym_b"] = lim_sym

    save_json("u2_and_ab_crosscheck.json", out)
    return out


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--stages", type=str, default="1,2,3,4,5,6,7")
    args = ap.parse_args()
    stages = {int(s.strip()) for s in args.stages.split(",") if s.strip()}
    t0 = time.time()
    dispatch = [
        (1, run_exact_limits_and_continuity),
        (2, run_scan_C),
        (3, run_scan_A),
        (4, run_scan_B),
        (5, run_scaling_and_htl),
        (6, run_convergence),
        (7, run_u2_and_ab_crosscheck),
    ]
    for s, fn in dispatch:
        if s in stages:
            ts = time.time()
            fn()
            print(f"  -> stage {s} done in {time.time() - ts:.1f}s", flush=True)
    print(f"Stages {sorted(stages)} completed in {time.time() - t0:.1f}s.", flush=True)


if __name__ == "__main__":
    main()
