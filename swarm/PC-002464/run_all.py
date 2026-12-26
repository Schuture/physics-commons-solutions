#!/usr/bin/env python3
"""
Master reproducible driver for PC-002464:
Observational Implications of Kerr Quasinormal-Mode Spectral Instability.

Executes all 6 experiments using <=3 CPU cores (with BLAS threads pinned to 1)
and saves all structured results to submission/PC-002464/data/*.json.

Reproduction command:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-002464/run_all.py
"""

import os
import sys
import json
import time
from concurrent.futures import ProcessPoolExecutor

# Ensure single-threaded BLAS before importing numpy/scipy
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import numpy as np
import scipy.linalg as la

import kerr_hyperboloidal as kh
import sasaki_nakamura as sn
import ringdown_analysis as ra

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)


def save_json(name, obj):
    path = os.path.join(DATA_DIR, f"{name}.json")
    with open(path, "w") as f:
        json.dump(obj, f, indent=2)
    print(f"  [saved] {path}", flush=True)


def c2list(z):
    return [float(np.real(z)), float(np.imag(z))]


def subgrid_peak_time(u, h):
    """Sub-grid parabolic peak interpolation of |h(u)| eliminating +/- du/2 window jitter."""
    amp = np.abs(h)
    idx = int(np.argmax(amp))
    if 0 < idx < len(u) - 1:
        y0, y1, y2 = amp[idx - 1], amp[idx], amp[idx + 1]
        denom = y0 - 2.0 * y1 + y2
        if abs(denom) > 1e-30:
            delta = 0.5 * (y0 - y2) / denom
            delta = float(np.clip(delta, -0.5, 0.5))
            return float(u[idx] + delta * (u[1] - u[0]))
    return float(u[idx])


# ---------------------------------------------------------------------------
# Experiment 1: Vacuum Kerr QNM Validation (Mandatory Hook #1) + H^2 Cond Nums
# ---------------------------------------------------------------------------

def run_exp1_vacuum_benchmark(a_grid, qnm_tab):
    print("\n=== EXP 1: Vacuum Kerr s=-2 QNM Benchmark (Leaver vs 2+1D Teukolsky vs Hyperboloidal SN) ===", flush=True)
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)
    spins = [0.0, 0.5, 0.7, 0.9, 0.95]
    rows = []
    cond_rows = []

    for a_spin in spins:
        Nsig_t, Nx_t = (34, 10)
        sig_t, x_t, L_t, _, mu_t = kh.build_kerr_operator(a_spin, Nsig_t, Nx_t, env=None)
        evals_t = la.eigvals(L_t) * mu_t
        hsn = sn.HyperboloidalSN(a_spin, Nsig=60)

        for n in [0, 1, 2]:
            w_seed = spec.omega(2, 2, n, a_spin)
            w_L = kh.leaver_kerr_qnm(a_spin, l=2, m=2, s=-2, n=n, w_init=w_seed)
            w_T = evals_t[np.argmin(np.abs(evals_t - w_L))]
            w_SN, smin_r = hsn.find_qnm(w_L, env=None)
            row = {
                "a_spin": a_spin,
                "n": n,
                "w_leaver": c2list(w_L),
                "w_teuk_2d": c2list(w_T),
                "w_sn": c2list(w_SN),
                "rel_err_teuk": float(abs(w_T - w_L) / abs(w_L)),
                "rel_err_sn": float(abs(w_SN - w_L) / abs(w_L)),
                "sn_smin_ratio": smin_r,
            }
            rows.append(row)
            print(
                f"  a={a_spin:.2f} n={n}: Leaver={w_L.real:.8f}{w_L.imag:+.8f}j | "
                f"err_Teuk={row['rel_err_teuk']:.2e} | err_SN={row['rel_err_sn']:.2e}",
                flush=True,
            )

        # Exact 2D Teukolsky-Starobinsky L^2, H^1, H^2 condition numbers at N=(24, 8) (matching 2610.06954 scale)
        _, _, L24, _, mu24 = kh.build_kerr_operator(a_spin, 24, 8, env=None)
        R_L2 = kh.gram_cholesky(kh.build_sobolev_gram(24, 8, k_order=0))
        R_H1 = kh.gram_cholesky(kh.build_sobolev_gram(24, 8, k_order=1))
        R_H2 = kh.gram_cholesky(kh.build_sobolev_gram(24, 8, k_order=2))
        for n in [0, 1]:
            w_code = spec.omega(2, 2, n, a_spin) / mu24
            _, k_L2 = kh.qnm_condition_number_gram(L24, w_code, R_L2)
            _, k_H1 = kh.qnm_condition_number_gram(L24, w_code, R_H1)
            _, k_H2 = kh.qnm_condition_number_gram(L24, w_code, R_H2)
            cond_rows.append({"a_spin": a_spin, "n": n, "kappa_L2": k_L2, "kappa_H1": k_H1, "kappa_H2": k_H2})
            print(f"    cond(a={a_spin:.2f}, n={n}): L2={k_L2:.2e}, H1={k_H1:.2e}, H2={k_H2:.2e}", flush=True)

    # Exact a=0 SN vs Regge-Wheeler potential check
    r_chk = np.array([2.5, 3.0, 5.0, 10.0, 50.0])
    w_chk = 0.3736716844 - 0.0889623157j
    F0, U0, _ = sn.sn_potentials(r_chk, 0.0, w_chk)
    V_rw = (1.0 - 2.0 / r_chk) * (6.0 / r_chk ** 2 - 6.0 / r_chk ** 3)
    rw_identity_err = float(np.max(np.abs((U0 + w_chk ** 2) - V_rw)))

    out = {"qnm_validation": rows, "teukolsky_condition_numbers": cond_rows, "sn_rw_a0_max_err": rw_identity_err}
    save_json("exp1_vacuum_benchmark", out)
    return out


# ---------------------------------------------------------------------------
# Experiment 2: Nonspinning (a=0) Hernquist & Oscillatory Benchmark (Hook #2)
# ---------------------------------------------------------------------------

def run_exp2_a0_benchmarks(a_grid, qnm_tab):
    print("\n=== EXP 2: Nonspinning (a=0) Hernquist Halo & Oscillatory Benchmarks (2611.33295 & 2409.05950) ===", flush=True)
    # 2A: Exact Table I comparison against Destounis & Pezzella (arXiv:2611.33295)
    dp_refs = [
        (1.0, 10.0, 0, 0.345958641 - 0.080996630j),
        (1.0, 10.0, 1, 0.320890 - 0.249249j),
        (1.0, 10.0, 2, 0.277730 - 0.435327j),
        (10.0, 100.0, 0, 0.338084002 - 0.080249999j),
        (10.0, 100.0, 1, 0.313590 - 0.247123j),
    ]
    dp_rows = []
    hsn0_a10 = sn.HyperboloidalSN(0.0, Nsig=80)
    hsn0_a100 = sn.HyperboloidalSN(0.0, Nsig=120)
    for MH, aH, n, w_ref in dp_refs:
        # Resolve the sigma = r_+/aH boundary layer cleanly (Nsig=48 for aH=10 avoids D_s^2 roundoff on n=2)
        N_rw = 48 if aH <= 20.0 else 104
        _, L_ex, _, mu_ex = kh.build_exact_schw_hernquist(MH, aH, ell=2, Nsig=N_rw)
        ev_ex = la.eigvals(L_ex) * mu_ex
        w_ex = ev_ex[np.argmin(np.abs(ev_ex - w_ref))]
        hsn_cur = hsn0_a10 if aH <= 20.0 else hsn0_a100
        w_sn, _ = hsn_cur.find_qnm(w_ref, env={"type": "hernquist", "MH": MH, "aH": aH})
        dp_rows.append({
            "MH": MH, "aH": aH, "C": MH / aH, "n": n,
            "ref_2611_33295": c2list(w_ref),
            "exact_rw_hyp": c2list(w_ex),
            "sn_hernquist_a0": c2list(w_sn),
            "rel_err_exact_rw": float(abs(w_ex - w_ref) / abs(w_ref)),
            "rel_err_sn": float(abs(w_sn - w_ref) / abs(w_ref)),
        })
        print(
            f"  2611.33295 MH={MH:4.1f} aH={aH:5.1f} n={n}: "
            f"RW_err={dp_rows[-1]['rel_err_exact_rw']:.2e}, SN_err={dp_rows[-1]['rel_err_sn']:.2e}",
            flush=True,
        )

    # 2B: Spieksma et al. (PRL 134 081402 / 2409.05950) compactness scan at a=0 (MH=0.3, 1.0)
    hsn = sn.HyperboloidalSN(0.0, Nsig=68)
    u_v, h_v, _ = hsn.synthesize_waveform(env=None, excitation="gaussian")
    pk_v = subgrid_peak_time(u_v, h_v)
    u_rel_v = u_v - pk_v

    spieksma_rows = []
    for MH in [0.3, 1.0]:
        for C in [1e-3, 3e-3, 1e-2, 3e-2, 5e-2, 1e-1]:
            aH = MH / C
            if aH > 150.0:
                continue  # keep well-resolved halo scale aH <= 150M on Nsig=68
            env = {"type": "hernquist", "MH": MH, "aH": aH}
            u_e, h_e, _ = hsn.synthesize_waveform(env=env, excitation="gaussian")
            pk_e = subgrid_peak_time(u_e, h_e)
            # Exact horizon lapse Zh
            Z_arr, _, _, _ = kh.hernquist_profile_1d(np.array([1.0]), 0.0, MH, aH)
            Zh = float(Z_arr[0])
            # Faithfulness vs vacuum (both un-redshifted and mass-redshifted, LISA)
            f_fix = ra.waveform_faithfulness(u_e - pk_e, h_e, u_rel_v, h_v, 10.0, 95.0, detector="lisa", allow_mass_stretch=False)
            f_str = ra.waveform_faithfulness(u_e - pk_e, h_e, u_rel_v, h_v, 10.0, 95.0, detector="lisa", allow_mass_stretch=True)
            snr_fix = float(np.sqrt(10.0 / (2.0 * max(f_fix["mismatch"], 1e-16))))
            snr_str = float(np.sqrt(10.0 / (2.0 * max(f_str["mismatch"], 1e-16))))
            row = {
                "MH": MH, "aH": aH, "C": C, "Zh_exact": Zh,
                "M_lisa_unredshifted": f_fix["mismatch"],
                "M_lisa_redshifted": f_str["mismatch"],
                "alpha_z_opt": f_str["redshift_alpha_opt"],
                "dM_over_M_opt": f_str["delta_M_over_M"],
                "snr_D10_unredshifted": snr_fix,
                "snr_D10_redshifted": snr_str,
                "C_times_snr_unred": C * snr_fix,
            }
            spieksma_rows.append(row)
            print(
                f"  Spieksma a=0 MH={MH:.1f} C={C:.0e} (aH={aH:5.1f}): Zh={Zh:.5f}, az={f_str['redshift_alpha_opt']:.5f} | "
                f"M_fix={f_fix['mismatch']:.2e} (SNR10={snr_fix:.1f}), M_str={f_str['mismatch']:.2e} (SNR10={snr_str:.1f})",
                flush=True,
            )

    # 2C: Spieksma et al. Eq. (12) high-k oscillatory scaling M ~ eps^2 across a=0, 0.7, 0.9!
    osc_rows = []
    for a_spin in [0.0, 0.7, 0.9]:
        hs = sn.HyperboloidalSN(a_spin, Nsig=64)
        u0, hv0, _ = hs.synthesize_waveform(env=None, excitation="gaussian")
        pk0 = subgrid_peak_time(u0, hv0)
        ur0 = u0 - pk0
        for k_osc in [6.0, 10.0]:
            for eps in [1e-4, 1e-3, 1e-2, 5e-2]:
                env = {"type": "osc", "eps": eps, "k": k_osc}
                ue_o, he, _ = hs.synthesize_waveform(env=env, excitation="gaussian")
                ur_o = ue_o - subgrid_peak_time(ue_o, he)
                m_win = (ur0 >= 10.0) & (ur0 <= 100.0)
                m_white = float(1.0 - abs(np.vdot(hv0[m_win], he[m_win])) / (la.norm(hv0[m_win]) * la.norm(he[m_win])))
                f_lisa = ra.waveform_faithfulness(ur_o, he, ur0, hv0, 10.0, 100.0, detector="lisa", allow_mass_stretch=False)
                osc_rows.append({
                    "a_spin": a_spin, "k": k_osc, "eps": eps,
                    "M_white": m_white, "M_white_over_eps2": m_white / (eps ** 2),
                    "M_lisa": f_lisa["mismatch"], "M_lisa_over_eps2": f_lisa["mismatch"] / (eps ** 2),
                })
                if eps in (1e-3, 1e-2):
                    print(
                        f"  Osc a={a_spin:.1f} k={k_osc:.0f} eps={eps:.0e}: "
                        f"M_white={m_white:.3e} (M/eps^2={m_white/eps**2:.3e}), M_lisa={f_lisa['mismatch']:.3e}",
                        flush=True,
                    )

    out = {"destounis_pezzella_table1": dp_rows, "spieksma_a0_halo_scan": spieksma_rows, "osc_eps2_scaling": osc_rows}
    save_json("exp2_a0_benchmarks", out)
    return out


# ---------------------------------------------------------------------------
# Experiment 3: Frequency-Domain Kerr Spectral Instability Classification
#               + Teukolsky Long-Range Amplification Trap
# ---------------------------------------------------------------------------

def _exp3_spin_worker(args):
    a_spin, qnm_seeds = args
    hsn = sn.HyperboloidalSN(a_spin, Nsig=64)
    w0_v, _ = hsn.find_qnm(qnm_seeds[0], env=None)
    w1_v, _ = hsn.find_qnm(qnm_seeds[1], env=None)
    w2_v, _ = hsn.find_qnm(qnm_seeds[2], env=None)

    cases = [
        ("A_halo_C0.01", {"type": "hernquist", "MH": 1.0, "aH": 100.0}),
        ("A_halo_C0.05", {"type": "hernquist", "MH": 1.0, "aH": 20.0}),
        ("A_halo_C0.10", {"type": "hernquist", "MH": 1.0, "aH": 10.0}),
        ("B1_sph_rB6_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 6.0, "w": 2.0}),
        ("B1_sph_rB12_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 12.0, "w": 2.0}),
        ("B1_sph_rB20_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 20.0, "w": 2.0}),
        ("B1_sph_rB28_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 28.0, "w": 2.0}),
        ("B1_sph_rB15_e1e-4", {"type": "bump_sph", "eps": 1e-4, "rB": 15.0, "w": 2.0}),
        ("B1_sph_rB15_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
        ("B1_sph_rB15_e1e-2", {"type": "bump_sph", "eps": 1e-2, "rB": 15.0, "w": 2.0}),
        ("B2_eq_rB12_e1e-3", {"type": "bump_eq", "eps": 1e-3, "rB": 12.0, "w": 2.0}),
        ("B2_eq_rB15_e1e-3", {"type": "bump_eq", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
        ("B2_eq_rB20_e1e-3", {"type": "bump_eq", "eps": 1e-3, "rB": 20.0, "w": 2.0}),
        ("C_osc_k6_e1e-2", {"type": "osc", "eps": 1e-2, "k": 6.0}),
        ("C_osc_k10_e1e-2", {"type": "osc", "eps": 1e-2, "k": 10.0}),
    ]

    rows = []
    for label, env in cases:
        norms = hsn.operator_norms(env, w0_v)
        # Track n=0, n=1, n=2 cleanly via homotopy
        n_hom = 10 if ("rB20" in label or "rB28" in label or "e1e-2" in label or "k10" in label) else 5
        w0_e, sr0 = hsn.track_qnm_homotopy(w0_v, env, n_steps=n_hom)
        w1_e, sr1 = hsn.track_qnm_homotopy(w1_v, env, n_steps=n_hom)
        w2_e, sr2 = hsn.track_qnm_homotopy(w2_v, env, n_steps=n_hom)

        dw0 = abs(w0_e - w0_v)
        dw1 = abs(w1_e - w1_v)
        dw2 = abs(w2_e - w2_v)
        # Quality factor shift dQ/Q for fundamental mode: Q = -Re(w)/(2 Im(w))
        Q_v = -w0_v.real / (2.0 * w0_v.imag)
        Q_e = -w0_e.real / (2.0 * w0_e.imag)
        dQ_rel = (Q_e - Q_v) / Q_v
        # Non-redshift overtone dispersion: |(w1_e/w0_e) - (w1_v/w0_v)| / |w1_v/w0_v|
        disp_10 = abs((w1_e / w0_e) - (w1_v / w0_v)) / abs(w1_v / w0_v)

        rows.append({
            "a_spin": a_spin,
            "label": label,
            "env": env,
            "w0_vac": c2list(w0_v), "w0_env": c2list(w0_e), "dw0": float(dw0), "dw0_rel": float(dw0 / abs(w0_v)),
            "w1_vac": c2list(w1_v), "w1_env": c2list(w1_e), "dw1": float(dw1), "dw1_rel": float(dw1 / abs(w1_v)),
            "w2_vac": c2list(w2_v), "w2_env": c2list(w2_e), "dw2": float(dw2), "dw2_rel": float(dw2 / abs(w2_v)),
            "dQ0_rel": float(dQ_rel),
            "overtone_dispersion_10": float(disp_10),
            "norms": norms,
            "S0_H1": float(dw0 / max(norms["dV_H1"], 1e-30)),
            "S1_H1": float(dw1 / max(norms["dV_H1"], 1e-30)),
            "S2_H1": float(dw2 / max(norms["dV_H1"], 1e-30)),
            "S0_dM_H1": float(dw0 / max(norms["dM_H1"], 1e-30)),
            "S1_dM_H1": float(dw1 / max(norms["dM_H1"], 1e-30)),
            "smin_ratios": [sr0, sr1, sr2],
        })
    return rows


def run_exp3_spectral_instability(a_grid, qnm_tab):
    print("\n=== EXP 3: Kerr Frequency-Domain Spectral Instability Classification & Teukolsky Trap ===", flush=True)
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)
    spins = [0.0, 0.5, 0.7, 0.9, 0.95]
    tasks = [(a, [spec.omega(2, 2, 0, a), spec.omega(2, 2, 1, a), spec.omega(2, 2, 2, a)]) for a in spins]

    all_rows = []
    with ProcessPoolExecutor(max_workers=3) as ex:
        for res in ex.map(_exp3_spin_worker, tasks):
            all_rows.extend(res)

    for r in all_rows:
        if r["a_spin"] in (0.0, 0.7, 0.95) and r["label"] in (
            "A_halo_C0.05", "B1_sph_rB12_e1e-3", "B1_sph_rB20_e1e-3", "B2_eq_rB15_e1e-3", "C_osc_k10_e1e-2"
        ):
            print(
                f"  a={r['a_spin']:.2f} {r['label']:18s}: |dw0|={r['dw0']:.2e} (S0={r['S0_H1']:.2e}), "
                f"|dw1|={r['dw1']:.2e} (S1={r['S1_H1']:.2e}), dQ/Q={r['dQ0_rel']:+.2e}, disp10={r['overtone_dispersion_10']:.2e}",
                flush=True,
            )

    # Methodological Theorem/Trap: Direct comparison of naive Teukolsky s=-2 bump vs unitary SN bump vs r_B!
    trap_rows = []
    a_t = 0.7
    hsn_t = sn.HyperboloidalSN(a_t, Nsig=60)
    u_sn_v, h_sn_v, _ = hsn_t.synthesize_waveform(env=None, excitation="gaussian")
    pk_sn = u_sn_v[np.argmax(np.abs(h_sn_v))]
    sig_t, x_t, Lt_v, Mt_v, mu_t = kh.build_kerr_operator(a_t, 40, 8, env=None)
    u_tk_v, p4_tk_v, _, _, _ = kh.evolve_gaussian_expm(Mt_v, sig_t, x_t, mu_t, a_spin=a_t, u_max=160.0, dt_M=0.05)

    for rB in [5.0, 10.0, 15.0, 20.0]:
        env = {"type": "bump_sph", "eps": 1e-4, "rB": rB, "w": 2.0}
        # Unitary SN
        _, h_sn_e, _ = hsn_t.synthesize_waveform(env=env, excitation="gaussian")
        m_sn = (u_sn_v - pk_sn >= 10.0) & (u_sn_v - pk_sn <= 100.0)
        M_sn = float(1.0 - abs(np.vdot(h_sn_v[m_sn], h_sn_e[m_sn])) / (la.norm(h_sn_v[m_sn]) * la.norm(h_sn_e[m_sn])))
        # Naive raw Teukolsky s=-2
        _, _, Lt_e, Mt_e, _ = kh.build_kerr_operator(a_t, 40, 8, env=env)
        _, p4_tk_e, _, _, _ = kh.evolve_gaussian_expm(Mt_e, sig_t, x_t, mu_t, a_spin=a_t, u_max=160.0, dt_M=0.05)
        m_tk = (u_tk_v >= 35.0) & (u_tk_v <= 125.0)
        M_tk = float(1.0 - abs(np.vdot(p4_tk_v[m_tk], p4_tk_e[m_tk])) / (la.norm(p4_tk_v[m_tk]) * la.norm(p4_tk_e[m_tk])))
        trap_rows.append({
            "a_spin": a_t, "rB": rB, "eps": 1e-4,
            "M_unitary_SN": M_sn, "M_naive_Teukolsky": M_tk,
            "inflation_ratio": float(M_tk / max(M_sn, 1e-30)),
        })
        print(f"  [Teukolsky Trap a=0.7 rB={rB:4.1f} eps=1e-4] M_SN={M_sn:.3e} vs M_Teuk={M_tk:.3e} (ratio={M_tk/max(M_sn,1e-30):.1f}x)", flush=True)

    out = {"spectral_classification": all_rows, "teukolsky_amplification_trap": trap_rows}
    save_json("exp3_spectral_instability", out)
    return out


# ---------------------------------------------------------------------------
# Experiments 4 & 5: Time-Domain Evolution (E1 Gaussian + E2 Plunge),
#                    Detector Mismatch (White/A+/ET-D/LISA), Vacuum-Kerr Biases & SNR_crit
# ---------------------------------------------------------------------------

def _exp45_spin_worker(args):
    a_spin, a_grid, qnm_tab = args
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)
    hsn = sn.HyperboloidalSN(a_spin, Nsig=60)
    w0_seed = spec.omega(2, 2, 0, a_spin).real

    # Synthesize vacuum baselines for E1 (gaussian) and E2 (plunge)
    u_g, hv_g, h32_vg = hsn.synthesize_waveform(env=None, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_seed)
    pk_vg = subgrid_peak_time(u_g, hv_g)
    ur_vg = u_g - pk_vg

    u_p, hv_p, h32_vp = hsn.synthesize_waveform(env=None, excitation="plunge", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_seed)
    pk_vp = subgrid_peak_time(u_p, hv_p)
    ur_vp = u_p - pk_vp

    # Vacuum baseline template calibration fits (so we know exact numerical floor!)
    # Use u0_1m = 25M for a <= 0.7 and 35M for a >= 0.9 (where overtones decay more slowly)
    u0_1m = 25.0 if a_spin <= 0.75 else 38.0
    u0_2m = 10.0 if a_spin <= 0.75 else 16.0
    vac_cal = {}
    for det in ["white", "ligo_aplus", "et_d", "lisa"]:
        vac_cal[det] = {
            "1m_E1": spec.fit_kerr_template(ur_vg, hv_g, u0_1m, 110.0, a_spin, n_overtones=0, detector=det, fix_spin=False),
            "2m_E1": spec.fit_kerr_template(ur_vg, hv_g, u0_2m, 110.0, a_spin, n_overtones=1, detector=det, fix_spin=False),
            "1m_E2": spec.fit_kerr_template(ur_vp, hv_p, u0_1m, 110.0, a_spin, n_overtones=0, detector=det, fix_spin=False),
        }

    # Environmental cases to evolve in time domain & analyze across detectors
    env_cases = [
        ("A_halo_C0.01", {"type": "hernquist", "MH": 1.0, "aH": 100.0}),
        ("A_halo_C0.05", {"type": "hernquist", "MH": 1.0, "aH": 20.0}),
        ("A_halo_C0.10", {"type": "hernquist", "MH": 1.0, "aH": 10.0}),
        ("B1_sph_rB12_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 12.0, "w": 2.0}),
        ("B1_sph_rB15_e1e-4", {"type": "bump_sph", "eps": 1e-4, "rB": 15.0, "w": 2.0}),
        ("B1_sph_rB15_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
        ("B1_sph_rB15_e1e-2", {"type": "bump_sph", "eps": 1e-2, "rB": 15.0, "w": 2.0}),
        ("B1_sph_rB25_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 25.0, "w": 2.0}),
        ("B2_eq_rB15_e1e-3", {"type": "bump_eq", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
        ("B2_eq_rB15_e1e-2", {"type": "bump_eq", "eps": 1e-2, "rB": 15.0, "w": 2.0}),
        ("C_osc_k6_e1e-2", {"type": "osc", "eps": 1e-2, "k": 6.0}),
        ("C_osc_k10_e1e-2", {"type": "osc", "eps": 1e-2, "k": 10.0}),
    ]

    results = []
    for label, env in env_cases:
        # E1 (Gaussian)
        ue, he_g, h32_eg = hsn.synthesize_waveform(env=env, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_seed)
        pk_eg = subgrid_peak_time(ue, he_g)
        ur_eg = ue - pk_eg

        # Measure time-domain waveform diagnostics: echo excess, (3,2)/(2,2) mixing, late-time tail enhancement
        diff_g = np.abs(he_g - hv_g) / np.max(np.abs(hv_g))
        # Echo / residual peak time after prompt peak (ur > 12M)
        m_post = (ur_vg >= 12.0) & (ur_vg <= 150.0)
        u_echo_peak = float(ur_vg[m_post][np.argmax(diff_g[m_post])])
        amp_echo_peak = float(np.max(diff_g[m_post]))
        # Late-time tail amplitude ratio in u_rel in [140, 220]M
        m_tail = (ur_vg >= 140.0) & (ur_vg <= 220.0)
        tail_ratio = float(np.sqrt(np.mean(np.abs(he_g[m_tail]) ** 2)) / max(np.sqrt(np.mean(np.abs(hv_g[m_tail]) ** 2)), 1e-30))
        # (3,2)/(2,2) multipole mixing ratio on ringdown [10, 80]M
        m_ring = (ur_eg >= 10.0) & (ur_eg <= 80.0)
        mix32_env = float(la.norm(h32_eg[m_ring]) / max(la.norm(he_g[m_ring]), 1e-30))
        mix32_vac = float(la.norm(h32_vg[m_ring]) / max(la.norm(hv_g[m_ring]), 1e-30))

        # Detector-weighted faithfulness vs exact vacuum waveform (unredshifted & mass-redshifted)
        det_faith = {}
        det_fits = {}
        for det in ["white", "ligo_aplus", "et_d", "lisa"]:
            ff_fix = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, 10.0, 110.0, detector=det, allow_mass_stretch=False)
            ff_str = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, 10.0, 110.0, detector=det, allow_mass_stretch=True)
            # Also window BEFORE vs AFTER echo ([8, 26]M), clean post-prompt ([30, 110]M), and extended ([10, 160]M)
            ff_pre = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, 8.0, 26.0, detector=det, allow_mass_stretch=False)
            ff_post = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, 30.0, 110.0, detector=det, allow_mass_stretch=True)
            ff_ext = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, 10.0, 160.0, detector=det, allow_mass_stretch=False)
            det_faith[det] = {
                "M_fix_10_110": ff_fix["mismatch"],
                "SNR_D10_fix": float(np.sqrt(10.0 / (2.0 * max(ff_fix["mismatch"], 1e-16)))),
                "SNR_D1_fix": float(np.sqrt(1.0 / (2.0 * max(ff_fix["mismatch"], 1e-16)))),
                "M_stretch_10_110": ff_str["mismatch"],
                "alpha_z_opt": ff_str["redshift_alpha_opt"],
                "dM_stretch": ff_str["delta_M_over_M"],
                "SNR_D10_stretch": float(np.sqrt(10.0 / (2.0 * max(ff_str["mismatch"], 1e-16)))),
                "M_pre_echo_8_26": ff_pre["mismatch"],
                "M_post_stretch_30_110": ff_post["mismatch"],
                "SNR_D10_post_30_110": float(np.sqrt(10.0 / (2.0 * max(ff_post["mismatch"], 1e-16)))),
                "M_ext_10_160": ff_ext["mismatch"],
            }

            # Vacuum-Kerr QNM Template Spectroscopy Fits (1m fix-a vs 1m free-a vs 2m overtone)
            f1_fix = spec.fit_kerr_template(ur_eg, he_g, u0_1m, 110.0, a_spin, n_overtones=0, detector=det, fix_spin=True)
            f1_free = spec.fit_kerr_template(ur_eg, he_g, u0_1m, 110.0, a_spin, n_overtones=0, detector=det, fix_spin=False)
            f2_free = spec.fit_kerr_template(ur_eg, he_g, u0_2m, 110.0, a_spin, n_overtones=1, detector=det, fix_spin=False)
            # Differential biases relative to exact vacuum calibration fit (eliminates any finite-u0 prompt residual!)
            vc1 = vac_cal[det]["1m_E1"]
            vc2 = vac_cal[det]["2m_E1"]
            det_fits[det] = {
                "1m_fix_a": {
                    "dM_over_M": f1_fix["dM_over_M"],
                    "mismatch": f1_fix["mismatch"],
                    "snr_crit_D": f1_fix["snr_crit_D"],
                    "snr_crit_D10": f1_fix["snr_crit_D10"],
                },
                "1m_free_a": {
                    "dM_over_M": f1_free["dM_over_M"],
                    "da": f1_free["da"],
                    "dM_env_diff": f1_free["dM_over_M"] - vc1["dM_over_M"],
                    "da_env_diff": f1_free["da"] - vc1["da"],
                    "mismatch": f1_free["mismatch"],
                    "snr_crit_D": f1_free["snr_crit_D"],
                    "snr_crit_D10": f1_free["snr_crit_D10"],
                },
                "2m_free_a": {
                    "dM_over_M": f2_free["dM_over_M"],
                    "da": f2_free["da"],
                    "dM_env_diff": f2_free["dM_over_M"] - vc2["dM_over_M"],
                    "da_env_diff": f2_free["da"] - vc2["da"],
                    "mismatch": f2_free["mismatch"],
                    "snr_crit_D": f2_free["snr_crit_D"],
                    "snr_crit_D10": f2_free["snr_crit_D10"],
                },
            }

        # Overtone agnostic bias & 2-multipole (2,2,0)+(3,2,0) fit in LISA
        ov_vac = spec.fit_overtone_deviation(ur_vg, hv_g, u0_2m, 110.0, 1.0, a_spin, detector="lisa")
        ov_env = spec.fit_overtone_deviation(ur_eg, he_g, u0_2m, 110.0, det_fits["lisa"]["1m_free_a"]["dM_over_M"] + 1.0,
                                             np.clip(a_spin + det_fits["lisa"]["1m_free_a"]["da"], 0.0, 0.97), detector="lisa")
        m2_lisa = spec.fit_two_multipole_kerr(ur_eg, he_g, h32_eg, u0_1m, 110.0, a_spin, detector="lisa")

        # E2 (Plunging Source — coupled excitation + propagation!) on key representative cases
        plunge_summary = None
        if label in ("A_halo_C0.01", "A_halo_C0.05", "A_halo_C0.10", "B1_sph_rB15_e1e-3", "B1_sph_rB15_e1e-2", "B2_eq_rB15_e1e-3", "C_osc_k10_e1e-2"):
            up_e, he_p, h32_ep = hsn.synthesize_waveform(env=env, excitation="plunge", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_seed)
            pk_ep = subgrid_peak_time(up_e, he_p)
            ur_ep = up_e - pk_ep
            fp_fix = ra.waveform_faithfulness(ur_ep, he_p, ur_vp, hv_p, 10.0, 110.0, detector="lisa", allow_mass_stretch=False)
            fp_str = ra.waveform_faithfulness(ur_ep, he_p, ur_vp, hv_p, 10.0, 110.0, detector="lisa", allow_mass_stretch=True)
            fp_et  = ra.waveform_faithfulness(ur_ep, he_p, ur_vp, hv_p, 10.0, 110.0, detector="et_d", allow_mass_stretch=True)
            f1p = spec.fit_kerr_template(ur_ep, he_p, u0_1m, 110.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
            plunge_summary = {
                "peak_shift_M": pk_ep - pk_vp,
                "amp_peak_ratio": float(np.max(np.abs(he_p)) / np.max(np.abs(hv_p))),
                "M_lisa_fix": fp_fix["mismatch"],
                "SNR_D10_lisa_fix": float(np.sqrt(10.0 / (2.0 * max(fp_fix["mismatch"], 1e-16)))),
                "M_lisa_stretch": fp_str["mismatch"],
                "SNR_D10_lisa_stretch": float(np.sqrt(10.0 / (2.0 * max(fp_str["mismatch"], 1e-16)))),
                "alpha_z_opt": fp_str["redshift_alpha_opt"],
                "M_etd_stretch": fp_et["mismatch"],
                "dM_1m_diff": f1p["dM_over_M"] - vac_cal["lisa"]["1m_E2"]["dM_over_M"],
                "da_1m_diff": f1p["da"] - vac_cal["lisa"]["1m_E2"]["da"],
            }

        # Start-time u0 scan for a=0.7 & a=0.9 on key cases
        u0_scan = None
        if a_spin in (0.7, 0.9) and label in ("A_halo_C0.05", "B1_sph_rB15_e1e-3", "B1_sph_rB15_e1e-2", "B2_eq_rB15_e1e-3"):
            u0_scan = []
            for u0_val in [5.0, 10.0, 15.0, 25.0, 40.0]:
                fv = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, u0_val, 120.0, detector="lisa", allow_mass_stretch=True)
                ft1 = spec.fit_kerr_template(ur_eg, he_g, u0_val, 120.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
                ft1_v = spec.fit_kerr_template(ur_vg, hv_g, u0_val, 120.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
                u0_scan.append({
                    "u0": u0_val,
                    "M_vac_stretch": fv["mismatch"],
                    "SNR_D10_stretch": float(np.sqrt(10.0 / (2.0 * max(fv["mismatch"], 1e-16)))),
                    "dM_env_diff": ft1["dM_over_M"] - ft1_v["dM_over_M"],
                    "da_env_diff": ft1["da"] - ft1_v["da"],
                })

        results.append({
            "a_spin": a_spin, "label": label, "env": env,
            "td_diagnostics": {
                "u_echo_peak_M": u_echo_peak,
                "amp_echo_peak": amp_echo_peak,
                "tail_rms_ratio": tail_ratio,
                "mix32_env": mix32_env,
                "mix32_vac": mix32_vac,
                "mix32_enhancement": float(mix32_env / mix32_vac) if mix32_vac > 1e-12 else None,
            },
            "faithfulness": det_faith,
            "template_fits": det_fits,
            "overtone_bias_lisa": {
                "df1_rel_diff": ov_env["df1_rel"] - ov_vac["df1_rel"],
                "dgamma1_rel_diff": ov_env["dgamma1_rel"] - ov_vac["dgamma1_rel"],
                "amp_ratio_env": ov_env["amp_ratio_A1_A0"],
                "amp_ratio_vac": ov_vac["amp_ratio_A1_A0"],
            },
            "two_multipole_lisa": m2_lisa,
            "plunge_E2": plunge_summary,
            "u0_scan": u0_scan,
        })

    # Clean vacuum cal for json serialization (remove complex amplitude lists)
    vac_cal_clean = {}
    for det, d in vac_cal.items():
        vac_cal_clean[det] = {k: {kk: vv for kk, vv in v.items() if kk != "amplitudes"} for k, v in d.items()}
    return {"a_spin": a_spin, "u0_1m": u0_1m, "u0_2m": u0_2m, "vac_calibration": vac_cal_clean, "cases": results}


def run_exp45_td_and_observational(a_grid, qnm_tab):
    print("\n=== EXP 4 & 5: Time-Domain Strain, Detector Mismatch, Biases & SNR_crit across Spins ===", flush=True)
    spins = [0.0, 0.5, 0.7, 0.9, 0.95]
    tasks = [(a, a_grid, qnm_tab) for a in spins]
    spin_blocks = []
    with ProcessPoolExecutor(max_workers=3) as ex:
        for blk in ex.map(_exp45_spin_worker, tasks):
            spin_blocks.append(blk)
            a_s = blk["a_spin"]
            print(f"  [completed spin a/M = {a_s:.2f}]", flush=True)
            for c in blk["cases"]:
                if c["label"] in ("A_halo_C0.05", "B1_sph_rB15_e1e-3", "B1_sph_rB15_e1e-2", "B2_eq_rB15_e1e-3", "C_osc_k10_e1e-2"):
                    fl = c["faithfulness"]["lisa"]
                    tl = c["template_fits"]["lisa"]["1m_free_a"]
                    print(
                        f"    {c['label']:18s} | LISA M_fix={fl['M_fix_10_110']:.2e} (SNR10={fl['SNR_D10_fix']:6.1f}) "
                        f"| M_str={fl['M_stretch_10_110']:.2e} (SNR10={fl['SNR_D10_stretch']:7.1f}) "
                        f"| dM={tl['dM_env_diff']:+.4f} da={tl['da_env_diff']:+.4f} | tail_x={c['td_diagnostics']['tail_rms_ratio']:.2f}",
                        flush=True,
                    )

    save_json("exp45_observational_implications", {"spins": spin_blocks})
    return spin_blocks


# ---------------------------------------------------------------------------
# Experiment 6: Full Convergence Tables (Mandatory Hook #3 — Beyond Production!)
# ---------------------------------------------------------------------------

def run_exp6_convergence(a_grid, qnm_tab):
    print("\n=== EXP 6: Full Spectral, Temporal & Observational Convergence Tables (Strictly Beyond Production) ===", flush=True)
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)

    # 6A: 2+1D Hyperboloidal Kerr Teukolsky (Nsig, Nx) convergence at a=0.7 & a=0.9 (production (34,10), beyond (42,12))
    teuk_conv = []
    for a_spin in [0.7, 0.9]:
        w0_L = kh.leaver_kerr_qnm(a_spin, l=2, m=2, s=-2, n=0, w_init=spec.omega(2, 2, 0, a_spin))
        w1_L = kh.leaver_kerr_qnm(a_spin, l=2, m=2, s=-2, n=1, w_init=spec.omega(2, 2, 1, a_spin))
        w2_L = kh.leaver_kerr_qnm(a_spin, l=2, m=2, s=-2, n=2, w_init=spec.omega(2, 2, 2, a_spin))
        for Nsig, Nx in [(20, 6), (26, 8), (34, 10), (42, 12)]:
            _, _, L, _, mu = kh.build_kerr_operator(a_spin, Nsig, Nx, env=None)
            ev = la.eigvals(L) * mu
            e0 = float(abs(ev[np.argmin(np.abs(ev - w0_L))] - w0_L) / abs(w0_L))
            e1 = float(abs(ev[np.argmin(np.abs(ev - w1_L))] - w1_L) / abs(w1_L))
            e2 = float(abs(ev[np.argmin(np.abs(ev - w2_L))] - w2_L) / abs(w2_L))
            teuk_conv.append({"a_spin": a_spin, "Nsig": Nsig, "Nx": Nx, "rel_err_n0": e0, "rel_err_n1": e1, "rel_err_n2": e2})
            print(f"  6A Teuk a={a_spin:.1f} ({Nsig:2d}x{Nx:2d}): err0={e0:.2e}, err1={e1:.2e}, err2={e2:.2e}", flush=True)

    # 6B: Hyperboloidal SN frequency-domain convergence on perturbed environments (Nsig = 36, 48, 60 [prod], 76 [beyond])
    sn_freq_conv = []
    for a_spin, label, env in [
        (0.7, "A_halo_C0.05", {"type": "hernquist", "MH": 1.0, "aH": 20.0}),
        (0.7, "B1_sph_rB12_e1e-4", {"type": "bump_sph", "eps": 1e-4, "rB": 12.0, "w": 2.0}),
        (0.7, "B1_sph_rB15_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
        (0.9, "B1_sph_rB15_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
        (0.7, "B2_eq_rB15_e1e-3", {"type": "bump_eq", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
    ]:
        w0_v = spec.omega(2, 2, 0, a_spin)
        w1_v = spec.omega(2, 2, 1, a_spin)
        for Nsig in [36, 48, 60, 76]:
            hsn = sn.HyperboloidalSN(a_spin, Nsig=Nsig)
            w0_e, _ = hsn.track_qnm_homotopy(w0_v, env, n_steps=10)
            w1_e, _ = hsn.track_qnm_homotopy(w1_v, env, n_steps=10)
            norms = hsn.operator_norms(env, w0_v)
            sn_freq_conv.append({
                "a_spin": a_spin, "label": label, "Nsig": Nsig,
                "w0": c2list(w0_e), "w1": c2list(w1_e), "dV_H1": norms["dV_H1"],
            })
            print(f"  6B SN-freq a={a_spin:.1f} {label:18s} N={Nsig:2d}: w0={w0_e.real:.9f}{w0_e.imag:+.9f}j, w1={w1_e.real:.7f}{w1_e.imag:+.7f}j", flush=True)

    # 6C: Time-domain mismatch, bias & SNR_crit convergence (production=(60, 2048, 440M), strictly beyond=(76, 3072, 520M))
    td_conv = []
    for a_spin, label, env in [
        (0.7, "A_halo_C0.05", {"type": "hernquist", "MH": 1.0, "aH": 20.0}),
        (0.9, "A_halo_C0.05", {"type": "hernquist", "MH": 1.0, "aH": 20.0}),
        (0.7, "B1_sph_rB15_e1e-2", {"type": "bump_sph", "eps": 1e-2, "rB": 15.0, "w": 2.0}),
        (0.9, "B1_sph_rB15_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
    ]:
        w0_seed = spec.omega(2, 2, 0, a_spin).real
        u0_1m = 25.0 if a_spin <= 0.75 else 38.0
        for Nsig, N_freq, T_obs in [(40, 1024, 320.0), (52, 1536, 400.0), (60, 2048, 440.0), (76, 3072, 520.0)]:
            hsn = sn.HyperboloidalSN(a_spin, Nsig=Nsig)
            uv, hv, _ = hsn.synthesize_waveform(env=None, excitation="gaussian", T_obs=T_obs, N_freq=N_freq, w_qnm_seed=w0_seed)
            ue, he, _ = hsn.synthesize_waveform(env=env, excitation="gaussian", T_obs=T_obs, N_freq=N_freq, w_qnm_seed=w0_seed)
            pkv = subgrid_peak_time(uv, hv)
            pke = subgrid_peak_time(ue, he)
            ff_fix = ra.waveform_faithfulness(ue - pke, he, uv - pkv, hv, 10.0, 110.0, detector="lisa", allow_mass_stretch=False)
            ff_str = ra.waveform_faithfulness(ue - pke, he, uv - pkv, hv, 10.0, 110.0, detector="lisa", allow_mass_stretch=True)
            ft_e = spec.fit_kerr_template(ue - pke, he, u0_1m, 110.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
            ft_v = spec.fit_kerr_template(uv - pkv, hv, u0_1m, 110.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
            row = {
                "a_spin": a_spin, "label": label, "Nsig": Nsig, "N_freq": N_freq, "T_obs": T_obs,
                "du_M": T_obs / N_freq,
                "M_lisa_fix": ff_fix["mismatch"],
                "M_lisa_stretch": ff_str["mismatch"],
                "SNR_D10_stretch": float(np.sqrt(10.0 / (2.0 * max(ff_str["mismatch"], 1e-16)))),
                "dM_env_diff": ft_e["dM_over_M"] - ft_v["dM_over_M"],
                "da_env_diff": ft_e["da"] - ft_v["da"],
            }
            td_conv.append(row)
            print(
                f"  6C TD-conv a={a_spin:.1f} {label:18s} ({Nsig},{N_freq},{T_obs:.0f}): "
                f"M_fix={row['M_lisa_fix']:.5e}, M_str={row['M_lisa_stretch']:.5e}, dM={row['dM_env_diff']:+.5f}, da={row['da_env_diff']:+.5f}",
                flush=True,
            )

    # 6D: Independent 2+1D SDIRK3 time-step dt convergence check at a=0.7 (dt_M = 0.2, 0.1, 0.05 [prod], 0.025 [beyond])
    sdirk_conv = []
    sig_s, x_s, _, Mv_s, mu_s = kh.build_kerr_operator(0.7, 32, 8, env=None)
    u_ref, p4_ref, _, _, _ = kh.evolve_gaussian_expm(Mv_s, sig_s, x_s, mu_s, a_spin=0.7, u_max=100.0, dt_M=0.025)
    for dt_M in [0.2, 0.1, 0.05, 0.025]:
        u_d, p4_d, _, _, _ = kh.evolve_sdirk3(Mv_s, sig_s, x_s, mu_s, a_spin=0.7, u_max=100.0, dt_M=dt_M, excitation="gaussian")
        stride = int(round(dt_M / 0.025))
        rel_l2 = float(la.norm(p4_d - p4_ref[::stride]) / la.norm(p4_ref[::stride]))
        sdirk_conv.append({"dt_M": dt_M, "rel_L2_err_vs_expm": rel_l2})
        print(f"  6D SDIRK3 dt={dt_M:.3f}M: rel_L2_err vs exact expm = {rel_l2:.3e}", flush=True)

    out = {"teukolsky_2d": teuk_conv, "sn_frequency": sn_freq_conv, "sn_timedomain_obs": td_conv, "sdirk3_dt": sdirk_conv}
    save_json("exp6_convergence", out)
    return out


# ---------------------------------------------------------------------------
# Main Entrypoint
# ---------------------------------------------------------------------------

def main():
    t_start = time.time()
    print("Building exact Leaver Kerr QNM interpolator (a/M in [0, 0.98], 99 grid points)...", flush=True)
    a_grid, qnm_tab = kh.build_kerr_qnm_interpolator(a_max=0.98, n_grid=99)
    print(f"Leaver QNM table ready in {time.time() - t_start:.2f}s.", flush=True)

    run_exp1_vacuum_benchmark(a_grid, qnm_tab)
    run_exp2_a0_benchmarks(a_grid, qnm_tab)
    run_exp3_spectral_instability(a_grid, qnm_tab)
    run_exp45_td_and_observational(a_grid, qnm_tab)
    run_exp6_convergence(a_grid, qnm_tab)

    print(f"\nALL 6 EXPERIMENTS COMPLETED CLEANLY IN {time.time() - t_start:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
