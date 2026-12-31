#!/usr/bin/env python3
"""
Master reproducible driver for PC-002464:
Observational Implications of Kerr Quasinormal-Mode Spectral Instability.

Executes all 6 experiments using <=2 CPU cores (with BLAS threads pinned to 1)
and saves all structured results to data/*.json.

Key revision upgrades:
- Uniform globally pole-free Darboux shift g_0 = 2.0M across all spins a/M in [0, 0.95]
  (eliminating the discontinuous g_0 switch at a/M = 0.60), plus explicit g_0-sensitivity
  audit across g_0 in {0.0, 2a, 2.0M, 3.0M} and legacy-source cross-check.
- Strictly g_0-independent Teukolsky-level excitation sources (E1 Gaussian and E2 Plunge)
  mapped via exact analytical Darboux source transformation S_SN[T, T'; g_0].
- Full 4-parameter vacuum-Kerr waveform refitting (M_f, a_f, t_c, phi_c) via a 121-spin
  carrier-demodulated vacuum bank spanning signed spins a_f/M in [-0.95, 0.975] (retrograde
  a_f < 0 through prograde a_f > 0, verified to < 2e-11 off-grid mismatch), removing any
  artificial a_f >= 0 boundary on a = 0 fits.
- Peak-referenced total post-peak ringdown SNR_crit = R_{pk/win} * SNR_{crit, win}
  placing all distinguishability thresholds on the same footing as astrophysical SNR ranges.

Reproduction command (from submission directory, <=2 CPU cores):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 run_all.py && python3 make_figures.py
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
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

import kerr_hyperboloidal as kh
import sasaki_nakamura as sn
import ringdown_analysis as ra

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
os.makedirs(DATA_DIR, exist_ok=True)

DEFAULT_G0 = 2.0
MAX_WORKERS = 2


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


def snr_from_mismatch(mismatch, D=10.0):
    return float(np.sqrt(D / (2.0 * max(float(mismatch), 1e-16))))


# ---------------------------------------------------------------------------
# Vacuum Bank Builder (parallelized over <=2 cores)
# ---------------------------------------------------------------------------

def _bank_spin_worker(args):
    af, w0_r, excitation, u_std, g0, source_mode = args
    hs = sn.HyperboloidalSN(af, Nsig=60, g0=g0)
    uv, hv, _ = hs.synthesize_waveform(
        env=None, excitation=excitation, T_obs=440.0, N_freq=2048,
        w_qnm_seed=w0_r, source_mode=source_mode,
    )
    ur = uv - subgrid_peak_time(uv, hv)
    h0_val = np.interp(0.0, ur, hv.real) + 1j * np.interp(0.0, ur, hv.imag)
    hv_al = hv * np.exp(-1j * np.angle(h0_val)) / max(abs(h0_val), 1e-30)
    h_u = CubicSpline(ur, hv_al.real)(u_std) + 1j * CubicSpline(ur, hv_al.imag)(u_std)
    return h_u * np.exp(1j * w0_r * u_std)


def build_vacuum_bank(spec, excitation="gaussian", n_cheb=121, a_min=-0.95, a_max=0.975, g0=DEFAULT_G0, source_mode="teukolsky"):
    """
    Build Chebyshev-Lobatto carrier-demodulated vacuum bank across signed spins
    a_f/M in [a_min, a_max] (negative = retrograde m=+2, positive = prograde m=+2),
    including exact production spin knots.
    """
    k = np.arange(n_cheb)
    cheb_nodes = 0.5 * (a_max + a_min) - 0.5 * (a_max - a_min) * np.cos(np.pi * k / (n_cheb - 1))
    extra = np.array([-0.5, 0.0, 0.5, 0.7, 0.9, 0.95])
    # Merge ensuring minimum spacing >= 2e-3 so CubicSpline stays well-conditioned
    a_all = np.sort(cheb_nodes)
    for ae in extra:
        if ae < a_min - 1e-9 or ae > a_max + 1e-9:
            continue
        if np.min(np.abs(a_all - ae)) > 2e-3:
            a_all = np.sort(np.append(a_all, ae))
        else:
            idx_near = int(np.argmin(np.abs(a_all - ae)))
            a_all[idx_near] = ae
    u_std = np.arange(-12.0, 200.0 + 1e-9, 0.1)
    tasks = [(float(af), spec.omega(2, 2, 0, float(af)).real, excitation, u_std, g0, source_mode) for af in a_all]
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        rows = list(ex.map(_bank_spin_worker, tasks))
    H_demod = np.vstack(rows)
    return ra.VacuumWaveformBank(a_all, u_std, H_demod, spec)


# ---------------------------------------------------------------------------
# Experiment 1: Vacuum Kerr QNM Validation (Hook #1), Pole-Free Bounds,
#               Exact g0-Invariance Verification & 2D Sobolev Condition Numbers
# ---------------------------------------------------------------------------

def run_exp1_vacuum_benchmark(a_grid, qnm_tab):
    print("\n=== EXP 1: Vacuum Kerr s=-2 QNM Benchmark, Uniform g0=2.0M Pole-Free Bounds & g0-Invariance ===", flush=True)
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)
    spins = [0.0, 0.5, 0.7, 0.9, 0.95]
    rows = []
    cond_rows = []

    for a_spin in spins:
        Nsig_t, Nx_t = (34, 10)
        _, _, L_t, _, mu_t = kh.build_kerr_operator(a_spin, Nsig_t, Nx_t, env=None)
        evals_t = la.eigvals(L_t) * mu_t
        hsn = sn.HyperboloidalSN(a_spin, Nsig=60, g0=DEFAULT_G0)

        for n in [0, 1, 2]:
            w_seed = spec.omega(2, 2, n, a_spin)
            w_L = kh.leaver_kerr_qnm(a_spin, l=2, m=2, s=-2, n=n, w_init=w_seed)
            w_T = evals_t[np.argmin(np.abs(evals_t - w_L))]
            w_SN, smin_r = hsn.find_qnm(w_L, env=None)
            row = {
                "a_spin": a_spin, "n": n, "g0": DEFAULT_G0,
                "w_leaver": c2list(w_L), "w_teuk_2d": c2list(w_T), "w_sn": c2list(w_SN),
                "rel_err_teuk": float(abs(w_T - w_L) / abs(w_L)),
                "rel_err_sn": float(abs(w_SN - w_L) / abs(w_L)),
                "sn_smin_ratio": smin_r,
            }
            rows.append(row)
            print(
                f"  a={a_spin:.2f} n={n}: Leaver={w_L.real:.8f}{w_L.imag:+.8f}j | "
                f"err_Teuk={row['rel_err_teuk']:.2e} | err_SN(g0=2)={row['rel_err_sn']:.2e}",
                flush=True,
            )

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

    # Exact a=0 Regge-Wheeler identity check at g0 = 0.0
    r_chk = np.array([2.5, 3.0, 5.0, 10.0, 50.0])
    w_chk = 0.3736716844 - 0.0889623157j
    _, U0, _ = sn.sn_potentials(r_chk, 0.0, w_chk, g0=0.0)
    V_rw = (1.0 - 2.0 / r_chk) * (6.0 / r_chk ** 2 - 6.0 / r_chk ** 3)
    rw_identity_err = float(np.max(np.abs((U0 + w_chk ** 2) - V_rw)))

    # Continuum pole-free bounds verification for uniform g0 = 2.0M (l=2 and l=3, both prograde and signed)
    # and standard g0 = 0.0 (l=2)
    a_scan_pos = np.linspace(0.0, 0.95, 20)
    a_scan_neg = np.linspace(-0.95, 0.0, 20)
    w_scan = np.linspace(0.05, 1.80, 36)
    pole_bounds = {}
    for key, l_val, g0_v, a_arr in [
        ("l2_g0_2.0", 2, 2.0, a_scan_pos),
        ("l3_g0_2.0", 3, 2.0, a_scan_pos),
        ("l2_g0_3.0", 2, 3.0, a_scan_pos),
        ("l2_g0_0.0", 2, 0.0, a_scan_pos),
        ("l2_g0_2.0_neg", 2, 2.0, a_scan_neg),
        ("l3_g0_2.0_neg", 3, 2.0, a_scan_neg),
    ]:
        min_eta, min_c0, max_F = 1e9, 1e9, 0.0
        worst = [0.0, 0.0, 0.0]
        for a_v in a_arr:
            _, _, rp = kh.spin_alpha_mu(a_v)
            r_g = rp + np.geomspace(1e-3, 200.0, 80)
            for w_v in w_scan:
                F_a, _, c0_a, _, _, _, _, eta_a = sn.sn_potentials(r_g, a_v, w_v, l=l_val, m=2, g0=g0_v, return_aux=True)
                me = float(np.min(np.abs(eta_a)))
                mc = float(abs(c0_a))
                mf = float(np.max(np.abs(F_a)))
                if me < min_eta:
                    min_eta = me
                    worst = [float(a_v), float(w_v), float(r_g[int(np.argmin(np.abs(eta_a)))])]
                if mc < min_c0:
                    min_c0 = mc
                if mf > max_F:
                    max_F = mf
        pole_bounds[key] = {"min_abs_eta": min_eta, "min_abs_c0": min_c0, "max_abs_F": max_F, "worst_a_w_r": worst}
        print(f"  Pole-free {key:14s}: min|eta|={min_eta:.3f}, min|c0|={min_c0:.3f}, max|F|={max_F:.3f}", flush=True)

    # Retrograde (negative-spin) Leaver vs SN QNM + g0-invariance validation
    neg_spin_val = []
    for a_neg in [-0.30, -0.50, -0.90]:
        hsn_n = sn.HyperboloidalSN(a_neg, Nsig=60, g0=DEFAULT_G0)
        w_L = kh.leaver_kerr_qnm(a_neg, l=2, m=2, s=-2, n=0, w_init=spec.omega(2, 2, 0, a_neg))
        w_SN, sr_n = hsn_n.find_qnm(w_L, env=None)
        row_n = {
            "a_spin": a_neg, "w_leaver": c2list(w_L), "w_sn": c2list(w_SN),
            "rel_err_sn": float(abs(w_SN - w_L) / abs(w_L)), "smin_ratio": sr_n,
        }
        if abs(a_neg + 0.30) < 1e-6:
            h_n0 = sn.HyperboloidalSN(a_neg, Nsig=60, g0=0.0).synthesize_waveform(env=None, excitation="gaussian", w_qnm_seed=w_L.real)[1]
            h_n2 = hsn_n.synthesize_waveform(env=None, excitation="gaussian", w_qnm_seed=w_L.real)[1]
            row_n["g0_invariance_0_vs_2"] = float(la.norm(h_n2 - h_n0) / la.norm(h_n0))
        neg_spin_val.append(row_n)
        print(f"  Neg-spin QNM a={a_neg:+.2f}: Leaver={w_L.real:.8f}{w_L.imag:+.8f}j | err_SN={row_n['rel_err_sn']:.2e}", flush=True)

    # Exact g0-invariance verification of Teukolsky-mapped E1 & E2 vacuum waveforms at a = 0.7
    g0_inv_check = {}
    w0_07 = spec.omega(2, 2, 0, 0.7).real
    for exc in ["gaussian", "plunge"]:
        h_ref = sn.HyperboloidalSN(0.7, Nsig=60, g0=0.0).synthesize_waveform(
            env=None, excitation=exc, w_qnm_seed=w0_07, source_mode="teukolsky"
        )[1]
        diffs = {}
        for g0_t in [1.4, 2.0, 3.0]:
            h_t = sn.HyperboloidalSN(0.7, Nsig=60, g0=g0_t).synthesize_waveform(
                env=None, excitation=exc, w_qnm_seed=w0_07, source_mode="teukolsky"
            )[1]
            diffs[f"g0_{g0_t:.1f}"] = float(la.norm(h_t - h_ref) / la.norm(h_ref))
        # Also verify spectral convergence of g0-invariance at Nsig=80 for E1
        if exc == "gaussian":
            h_ref80 = sn.HyperboloidalSN(0.7, Nsig=80, g0=0.0).synthesize_waveform(
                env=None, excitation=exc, w_qnm_seed=w0_07, source_mode="teukolsky"
            )[1]
            h_t80 = sn.HyperboloidalSN(0.7, Nsig=80, g0=2.0).synthesize_waveform(
                env=None, excitation=exc, w_qnm_seed=w0_07, source_mode="teukolsky"
            )[1]
            diffs["g0_2.0_Nsig80"] = float(la.norm(h_t80 - h_ref80) / la.norm(h_ref80))
        g0_inv_check[exc] = diffs
        print(f"  g0-invariance ({exc:8s}, a=0.7): " + ", ".join(f"{k}={v:.2e}" for k, v in diffs.items()), flush=True)

    # Independent 2+1D minimal-gauge hyperboloidal Teukolsky PDE cross-check of R_{pk/win}
    # (completely independent of Sasaki-Nakamura, g_0, and Fourier synthesis)
    teuk_2d_peak_ratios = []
    for a in spins:
        sig_2d, x_2d, _, M_ev_2d, mu_2d = kh.build_kerr_operator(a, Nsig=26, Nx=8)
        w0_r = kh.leaver_kerr_qnm(a, l=2, m=2, s=-2, n=0).real
        u_pde, _, _, h22_pde, _ = kh.evolve_gaussian_expm(
            M_ev_2d, sig_2d, x_2d, mu_2d, a_spin=a, u_max=160.0, dt_M=0.1, w_seed=w0_r
        )
        u_al = u_pde - subgrid_peak_time(u_pde, h22_pde)
        row_2d = {
            "a_spin": a,
            "R_10_110_lisa": ra.peak_to_window_norm_ratio(u_al, h22_pde, 10.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0),
            "R_30_110_lisa": ra.peak_to_window_norm_ratio(u_al, h22_pde, 30.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0),
            "R_30_110_lisa_tapered": ra.peak_to_window_norm_ratio(u_al, h22_pde, 30.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=1.5),
            "R_30_110_white": ra.peak_to_window_norm_ratio(u_al, h22_pde, 30.0, 110.0, detector="white", u_peak_end=110.0, tap_start_peak=0.0),
        }
        teuk_2d_peak_ratios.append(row_2d)
        print(
            f"  2+1D Teukolsky PDE R_pk (a={a:.2f}): LISA [10,110]={row_2d['R_10_110_lisa']:.2f}, "
            f"[30,110]={row_2d['R_30_110_lisa']:.2f} (tap={row_2d['R_30_110_lisa_tapered']:.2f})",
            flush=True,
        )

    # Local Wronskian-flux bump normalization check: |eta(r_B, w; 0)| / |eta(r_B, w; g0)|
    # Demonstrates why raw SN bumps vary 1.3-2.6x across g0 in {0/2a, 2M, 3M} and collapse to ~1.13-1.34x
    wronskian_flux_bump = []
    env_b1 = {"type": "bump_sph", "rB": 15.0, "w": 2.0, "eps": 1e-3}
    for a in spins:
        w0_r = kh.leaver_kerr_qnm(a, l=2, m=2, s=-2, n=0).real
        g0_list = [0.0, 2.0, 3.0] if a <= 0.5 else [2.0 * a, 2.0, 3.0]
        raw_snrs, norm_snrs = {}, {}
        for g0_t in g0_list:
            gkey = "g0_0" if g0_t == 0.0 else ("g0_2a" if abs(g0_t - 2.0 * a) < 1e-9 and a > 0.5 else f"g0_{g0_t:.1f}")
            hsn_t = sn.HyperboloidalSN(a, Nsig=60, g0=g0_t)
            uv, hv, _ = hsn_t.synthesize_waveform(env=None, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_r)
            uv_al = uv - subgrid_peak_time(uv, hv)
            r10 = ra.peak_to_window_norm_ratio(uv_al, hv, 10.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0)
            ue_r, he_r, _ = hsn_t.synthesize_waveform(env=env_b1, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_r, flux_norm_bump=False)
            ue_n, he_n, _ = hsn_t.synthesize_waveform(env=env_b1, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_r, flux_norm_bump=True)
            fr = ra.waveform_faithfulness(ue_r - subgrid_peak_time(ue_r, he_r), he_r, uv_al, hv, 10.0, 110.0, detector="lisa", allow_mass_stretch=True)
            fn = ra.waveform_faithfulness(ue_n - subgrid_peak_time(ue_n, he_n), he_n, uv_al, hv, 10.0, 110.0, detector="lisa", allow_mass_stretch=True)
            raw_snrs[gkey] = float(r10 * snr_from_mismatch(fr["mismatch"], 10.0))
            norm_snrs[gkey] = float(r10 * snr_from_mismatch(fn["mismatch"], 10.0))
        rec_wf = {
            "a_spin": a,
            "raw_SNR10_peak": raw_snrs,
            "flux_norm_SNR10_peak": norm_snrs,
            "raw_spread": float(max(raw_snrs.values()) / min(raw_snrs.values())),
            "flux_norm_spread": float(max(norm_snrs.values()) / min(norm_snrs.values())),
        }
        wronskian_flux_bump.append(rec_wf)
        print(
            f"  Wronskian-flux bump check (a={a:.2f}): raw spread={rec_wf['raw_spread']:.3f}x -> "
            f"flux-norm spread={rec_wf['flux_norm_spread']:.3f}x ({norm_snrs})",
            flush=True,
        )

    out = {
        "qnm_validation": rows,
        "negative_spin_validation": neg_spin_val,
        "teukolsky_condition_numbers": cond_rows,
        "sn_rw_a0_max_err": rw_identity_err,
        "pole_free_bounds": pole_bounds,
        "vacuum_source_g0_invariance": g0_inv_check,
        "teukolsky_2d_peak_ratios": teuk_2d_peak_ratios,
        "wronskian_flux_bump_check": wronskian_flux_bump,
    }
    save_json("exp1_vacuum_benchmark", out)
    return out


# ---------------------------------------------------------------------------
# Experiment 2: Nonspinning (a=0) Hernquist & Oscillatory Benchmarks (Hook #2)
# ---------------------------------------------------------------------------

def run_exp2_a0_benchmarks(a_grid, qnm_tab):
    print("\n=== EXP 2: Nonspinning (a=0) Hernquist Halo & Oscillatory Benchmarks (2611.33295 & 2409.05950) ===", flush=True)
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)
    dp_refs = [
        (1.0, 10.0, 0, 0.345958641 - 0.080996630j),
        (1.0, 10.0, 1, 0.320890 - 0.249249j),
        (1.0, 10.0, 2, 0.277730 - 0.435327j),
        (10.0, 100.0, 0, 0.338084002 - 0.080249999j),
        (10.0, 100.0, 1, 0.313590 - 0.247123j),
    ]
    dp_rows = []
    hsn0_a10_rw = sn.HyperboloidalSN(0.0, Nsig=80, g0=0.0)
    hsn0_a100_rw = sn.HyperboloidalSN(0.0, Nsig=120, g0=0.0)
    hsn0_a10_g2 = sn.HyperboloidalSN(0.0, Nsig=80, g0=DEFAULT_G0)
    hsn0_a100_g2 = sn.HyperboloidalSN(0.0, Nsig=120, g0=DEFAULT_G0)

    for MH, aH, n, w_ref in dp_refs:
        N_rw = 48 if aH <= 20.0 else 104
        _, L_ex, _, mu_ex = kh.build_exact_schw_hernquist(MH, aH, ell=2, Nsig=N_rw)
        ev_ex = la.eigvals(L_ex) * mu_ex
        w_ex = ev_ex[np.argmin(np.abs(ev_ex - w_ref))]
        env_dp = {"type": "hernquist", "MH": MH, "aH": aH}
        w_sn_rw, _ = (hsn0_a10_rw if aH <= 20.0 else hsn0_a100_rw).find_qnm(w_ref, env=env_dp)
        w_sn_g2, _ = (hsn0_a10_g2 if aH <= 20.0 else hsn0_a100_g2).find_qnm(w_ref, env=env_dp)
        dp_rows.append({
            "MH": MH, "aH": aH, "C": MH / aH, "n": n,
            "ref_2611_33295": c2list(w_ref),
            "exact_rw_hyp": c2list(w_ex),
            "sn_hernquist_a0_g0_0": c2list(w_sn_rw),
            "sn_hernquist_a0_g0_2": c2list(w_sn_g2),
            "rel_err_exact_rw": float(abs(w_ex - w_ref) / abs(w_ref)),
            "rel_err_sn_g0_0": float(abs(w_sn_rw - w_ref) / abs(w_ref)),
            "rel_err_sn_g0_2": float(abs(w_sn_g2 - w_ref) / abs(w_ref)),
        })
        print(
            f"  2611.33295 MH={MH:4.1f} aH={aH:5.1f} n={n}: "
            f"RW_err={dp_rows[-1]['rel_err_exact_rw']:.2e}, SN(g0=0)={dp_rows[-1]['rel_err_sn_g0_0']:.2e}, "
            f"SN(g0=2)={dp_rows[-1]['rel_err_sn_g0_2']:.2e}",
            flush=True,
        )

    # 2B: Spieksma et al. (PRL 134 081402 / 2409.05950) compactness scan at a=0 (exact RW g0=0 & uniform g0=2)
    w0_0 = spec.omega(2, 2, 0, 0.0).real
    hsn_rw = sn.HyperboloidalSN(0.0, Nsig=68, g0=0.0)
    hsn_g2 = sn.HyperboloidalSN(0.0, Nsig=68, g0=DEFAULT_G0)
    u_v, h_v, _ = hsn_rw.synthesize_waveform(env=None, excitation="gaussian", w_qnm_seed=w0_0)
    u_rel_v = u_v - subgrid_peak_time(u_v, h_v)
    r_pk_10_95 = ra.peak_to_window_norm_ratio(u_rel_v, h_v, 10.0, 95.0, detector="lisa", u_peak_end=95.0)

    spieksma_rows = []
    for MH in [0.3, 1.0]:
        for C in [1e-3, 3e-3, 1e-2, 3e-2, 5e-2, 1e-1]:
            aH = MH / C
            if aH > 150.0:
                continue
            env = {"type": "hernquist", "MH": MH, "aH": aH}
            u_e, h_e, _ = hsn_rw.synthesize_waveform(env=env, excitation="gaussian", w_qnm_seed=w0_0)
            ur_e = u_e - subgrid_peak_time(u_e, h_e)
            Z_arr, _, _, _ = kh.hernquist_profile_1d(np.array([1.0]), 0.0, MH, aH)
            Zh = float(Z_arr[0])
            f_fix = ra.waveform_faithfulness(ur_e, h_e, u_rel_v, h_v, 10.0, 95.0, detector="lisa", allow_mass_stretch=False)
            f_str = ra.waveform_faithfulness(ur_e, h_e, u_rel_v, h_v, 10.0, 95.0, detector="lisa", allow_mass_stretch=True)
            snr_fix = snr_from_mismatch(f_fix["mismatch"])
            snr_str = snr_from_mismatch(f_str["mismatch"])
            # Also check uniform g0 = 2.0 at MH = 1.0 for direct gauge comparison
            snr_str_g2 = None
            if abs(MH - 1.0) < 1e-9:
                u_eg2, h_eg2, _ = hsn_g2.synthesize_waveform(env=env, excitation="gaussian", w_qnm_seed=w0_0)
                f_str_g2 = ra.waveform_faithfulness(
                    u_eg2 - subgrid_peak_time(u_eg2, h_eg2), h_eg2, u_rel_v, h_v, 10.0, 95.0,
                    detector="lisa", allow_mass_stretch=True,
                )
                snr_str_g2 = snr_from_mismatch(f_str_g2["mismatch"])
            row = {
                "MH": MH, "aH": aH, "C": C, "Zh_exact": Zh,
                "R_pk_win_10_95": r_pk_10_95,
                "M_lisa_unredshifted": f_fix["mismatch"],
                "M_lisa_redshifted": f_str["mismatch"],
                "alpha_z_opt": f_str["redshift_alpha_opt"],
                "dM_over_M_opt": f_str["delta_M_over_M"],
                "snr_D10_unredshifted_win": snr_fix,
                "snr_D10_unredshifted_peak": snr_fix * r_pk_10_95,
                "snr_D10_redshifted_win": snr_str,
                "snr_D10_redshifted_peak": snr_str * r_pk_10_95,
                "snr_D10_redshifted_win_g0_2": snr_str_g2,
                "C_times_snr_unred_win": C * snr_fix,
                "C_times_snr_unred_peak": C * snr_fix * r_pk_10_95,
            }
            spieksma_rows.append(row)
            print(
                f"  Spieksma a=0 MH={MH:.1f} C={C:.0e} (aH={aH:5.1f}): Zh={Zh:.5f}, az={f_str['redshift_alpha_opt']:.5f} | "
                f"M_fix={f_fix['mismatch']:.2e} (SNR_win={snr_fix:.1f}, pk={snr_fix*r_pk_10_95:.1f}), "
                f"M_str={f_str['mismatch']:.2e} (SNR_win={snr_str:.1f}, pk={snr_str*r_pk_10_95:.1f})",
                flush=True,
            )

    # 2C: High-k oscillatory scaling M ~ eps^2 across a=0, 0.7, 0.9 at uniform g0 = 2.0M
    osc_rows = []
    for a_spin in [0.0, 0.7, 0.9]:
        hs = sn.HyperboloidalSN(a_spin, Nsig=64, g0=DEFAULT_G0)
        w0_s = spec.omega(2, 2, 0, a_spin).real
        u0, hv0, _ = hs.synthesize_waveform(env=None, excitation="gaussian", w_qnm_seed=w0_s)
        ur0 = u0 - subgrid_peak_time(u0, hv0)
        for k_osc in [6.0, 10.0]:
            for eps in [1e-4, 1e-3, 1e-2, 5e-2]:
                env = {"type": "osc", "eps": eps, "k": k_osc}
                ue_o, he, _ = hs.synthesize_waveform(env=env, excitation="gaussian", w_qnm_seed=w0_s)
                ur_o = ue_o - subgrid_peak_time(ue_o, he)
                f_white = ra.waveform_faithfulness(ur_o, he, ur0, hv0, 10.0, 100.0, detector="white", allow_mass_stretch=False)
                f_lisa = ra.waveform_faithfulness(ur_o, he, ur0, hv0, 10.0, 100.0, detector="lisa", allow_mass_stretch=False)
                osc_rows.append({
                    "a_spin": a_spin, "k": k_osc, "eps": eps, "g0": DEFAULT_G0,
                    "M_white": f_white["mismatch"], "M_white_over_eps2": f_white["mismatch"] / (eps ** 2),
                    "M_lisa": f_lisa["mismatch"], "M_lisa_over_eps2": f_lisa["mismatch"] / (eps ** 2),
                })
                if eps in (1e-3, 1e-2):
                    print(
                        f"  Osc a={a_spin:.1f} k={k_osc:.0f} eps={eps:.0e}: "
                        f"M_white/eps^2={f_white['mismatch']/eps**2:.3e}, M_lisa/eps^2={f_lisa['mismatch']/eps**2:.3e}",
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
    hsn = sn.HyperboloidalSN(a_spin, Nsig=64, g0=DEFAULT_G0)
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
        n_hom = 10 if ("rB20" in label or "rB28" in label or "e1e-2" in label or "k10" in label) else 5
        w0_e, sr0 = hsn.track_qnm_homotopy(w0_v, env, n_steps=n_hom)
        w1_e, sr1 = hsn.track_qnm_homotopy(w1_v, env, n_steps=n_hom)
        w2_e, sr2 = hsn.track_qnm_homotopy(w2_v, env, n_steps=n_hom)

        dw0 = abs(w0_e - w0_v)
        dw1 = abs(w1_e - w1_v)
        dw2 = abs(w2_e - w2_v)
        Q_v = -w0_v.real / (2.0 * w0_v.imag)
        Q_e = -w0_e.real / (2.0 * w0_e.imag)
        dQ_rel = (Q_e - Q_v) / Q_v
        disp_10 = abs((w1_e / w0_e) - (w1_v / w0_v)) / abs(w1_v / w0_v)

        rows.append({
            "a_spin": a_spin, "g0": DEFAULT_G0, "label": label, "env": env,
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
    print("\n=== EXP 3: Kerr Frequency-Domain Spectral Instability Classification (g0=2.0M) & Teukolsky Trap ===", flush=True)
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)
    spins = [0.0, 0.5, 0.7, 0.9, 0.95]
    tasks = [(a, [spec.omega(2, 2, 0, a), spec.omega(2, 2, 1, a), spec.omega(2, 2, 2, a)]) for a in spins]

    all_rows = []
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for res in ex.map(_exp3_spin_worker, tasks):
            all_rows.extend(res)

    for r in all_rows:
        if r["a_spin"] in (0.0, 0.7, 0.95) and r["label"] in (
            "A_halo_C0.05", "B1_sph_rB15_e1e-3", "B2_eq_rB15_e1e-3", "C_osc_k10_e1e-2"
        ):
            print(
                f"  a={r['a_spin']:.2f} {r['label']:18s}: |dw0|={r['dw0']:.2e} (S0={r['S0_H1']:.2e}), "
                f"|dw1|={r['dw1']:.2e} (S1={r['S1_H1']:.2e}), dQ/Q={r['dQ0_rel']:+.2e}, disp10={r['overtone_dispersion_10']:.2e}",
                flush=True,
            )

    # Teukolsky Long-Range Amplification Trap (a=0.7, eps=1e-4)
    trap_rows = []
    a_t = 0.7
    w0_07 = spec.omega(2, 2, 0, a_t).real
    hsn_t = sn.HyperboloidalSN(a_t, Nsig=60, g0=DEFAULT_G0)
    u_sn_v, h_sn_v, _ = hsn_t.synthesize_waveform(env=None, excitation="gaussian", w_qnm_seed=w0_07)
    pk_sn = subgrid_peak_time(u_sn_v, h_sn_v)
    sig_t, x_t, _, Mt_v, mu_t = kh.build_kerr_operator(a_t, 40, 8, env=None)
    u_tk_v, p4_tk_v, _, _, _ = kh.evolve_gaussian_expm(Mt_v, sig_t, x_t, mu_t, a_spin=a_t, u_max=160.0, dt_M=0.05)

    for rB in [5.0, 10.0, 15.0, 20.0]:
        env = {"type": "bump_sph", "eps": 1e-4, "rB": rB, "w": 2.0}
        _, h_sn_e, _ = hsn_t.synthesize_waveform(env=env, excitation="gaussian", w_qnm_seed=w0_07)
        m_sn = (u_sn_v - pk_sn >= 10.0) & (u_sn_v - pk_sn <= 100.0)
        M_sn = float(1.0 - abs(np.vdot(h_sn_v[m_sn], h_sn_e[m_sn])) / (la.norm(h_sn_v[m_sn]) * la.norm(h_sn_e[m_sn])))
        _, _, _, Mt_e, _ = kh.build_kerr_operator(a_t, 40, 8, env=env)
        _, p4_tk_e, _, _, _ = kh.evolve_gaussian_expm(Mt_e, sig_t, x_t, mu_t, a_spin=a_t, u_max=160.0, dt_M=0.05)
        m_tk = (u_tk_v >= 35.0) & (u_tk_v <= 125.0)
        M_tk = float(1.0 - abs(np.vdot(p4_tk_v[m_tk], p4_tk_e[m_tk])) / (la.norm(p4_tk_v[m_tk]) * la.norm(p4_tk_e[m_tk])))
        trap_rows.append({
            "a_spin": a_t, "rB": rB, "eps": 1e-4, "g0": DEFAULT_G0,
            "M_unitary_SN": M_sn, "M_naive_Teukolsky": M_tk,
            "inflation_ratio": float(M_tk / max(M_sn, 1e-30)),
        })
        print(f"  [Teukolsky Trap a=0.7 rB={rB:4.1f} eps=1e-4] M_SN={M_sn:.3e} vs M_Teuk={M_tk:.3e} (ratio={M_tk/max(M_sn,1e-30):.1f}x)", flush=True)

    out = {"spectral_classification": all_rows, "teukolsky_amplification_trap": trap_rows}
    save_json("exp3_spectral_instability", out)
    return out


# ---------------------------------------------------------------------------
# Experiments 4 & 5: Time-Domain Strain, Spin+Mass Refitted & Peak-Referenced
#                    Detector Mismatch, Biases, SNR_crit, E2 Plunge, u0 Scan,
#                    and Complete g_0 Sensitivity + Legacy Audit
# ---------------------------------------------------------------------------

def _exp45_spin_worker(args):
    a_spin, a_grid, qnm_tab, vac_bank_E1, vac_bank_E2 = args
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)
    hsn = sn.HyperboloidalSN(a_spin, Nsig=60, g0=DEFAULT_G0)
    w0_seed = spec.omega(2, 2, 0, a_spin).real

    # Synthesize vacuum baselines for E1 (gaussian) and E2 (plunge)
    u_g, hv_g, h32_vg = hsn.synthesize_waveform(env=None, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_seed)
    pk_vg = subgrid_peak_time(u_g, hv_g)
    ur_vg = u_g - pk_vg

    u_p, hv_p, h32_vp = hsn.synthesize_waveform(env=None, excitation="plunge", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_seed)
    pk_vp = subgrid_peak_time(u_p, hv_p)
    ur_vp = u_p - pk_vp

    # Peak-to-window norm conversion ratios R_{pk/win} = ||h_vac||_{[0, u_end]} / ||h_vac||_{[u0, u_end]}
    norm_ratios_E1 = {}
    norm_ratios_E2 = {}
    for det in ["white", "ligo_aplus", "et_d", "lisa"]:
        norm_ratios_E1[det] = {
            "R_10_110": ra.peak_to_window_norm_ratio(ur_vg, hv_g, 10.0, 110.0, detector=det, u_peak_end=110.0, tap_start_peak=0.0),
            "R_10_110_tapered_pk": ra.peak_to_window_norm_ratio(ur_vg, hv_g, 10.0, 110.0, detector=det, u_peak_end=110.0, tap_start_peak=1.5),
            "R_30_110": ra.peak_to_window_norm_ratio(ur_vg, hv_g, 30.0, 110.0, detector=det, u_peak_end=110.0, tap_start_peak=0.0),
            "R_30_110_tapered_pk": ra.peak_to_window_norm_ratio(ur_vg, hv_g, 30.0, 110.0, detector=det, u_peak_end=110.0, tap_start_peak=1.5),
        }
        norm_ratios_E2[det] = {
            "R_10_110": ra.peak_to_window_norm_ratio(ur_vp, hv_p, 10.0, 110.0, detector=det, u_peak_end=110.0, tap_start_peak=0.0),
            "R_30_110": ra.peak_to_window_norm_ratio(ur_vp, hv_p, 30.0, 110.0, detector=det, u_peak_end=110.0, tap_start_peak=0.0),
        }

    # Vacuum baseline VARPRO template calibration fits
    u0_1m = 25.0 if a_spin <= 0.75 else 38.0
    u0_2m = 10.0 if a_spin <= 0.75 else 16.0
    vac_cal = {}
    for det in ["white", "ligo_aplus", "et_d", "lisa"]:
        vac_cal[det] = {
            "1m_E1": spec.fit_kerr_template(ur_vg, hv_g, u0_1m, 110.0, a_spin, n_overtones=0, detector=det, fix_spin=False),
            "2m_E1": spec.fit_kerr_template(ur_vg, hv_g, u0_2m, 110.0, a_spin, n_overtones=1, detector=det, fix_spin=False),
            "1m_E2": spec.fit_kerr_template(ur_vp, hv_p, u0_1m, 110.0, a_spin, n_overtones=0, detector=det, fix_spin=False),
        }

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
        ue, he_g, h32_eg = hsn.synthesize_waveform(env=env, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_seed)
        pk_eg = subgrid_peak_time(ue, he_g)
        ur_eg = ue - pk_eg

        diff_g = np.abs(he_g - hv_g) / np.max(np.abs(hv_g))
        m_post = (ur_vg >= 12.0) & (ur_vg <= 150.0)
        u_echo_peak = float(ur_vg[m_post][np.argmax(diff_g[m_post])])
        amp_echo_peak = float(np.max(diff_g[m_post]))
        m_tail = (ur_vg >= 140.0) & (ur_vg <= 220.0)
        tail_ratio = float(np.sqrt(np.mean(np.abs(he_g[m_tail]) ** 2)) / max(np.sqrt(np.mean(np.abs(hv_g[m_tail]) ** 2)), 1e-30))
        m_ring = (ur_eg >= 10.0) & (ur_eg <= 80.0)
        mix32_env = float(la.norm(h32_eg[m_ring]) / max(la.norm(he_g[m_ring]), 1e-30))
        mix32_vac = float(la.norm(h32_vg[m_ring]) / max(la.norm(hv_g[m_ring]), 1e-30))

        a_hw = 0.95 if ("e1e-2" in label) else (0.20 if "C0.10" in label else 0.12)

        det_faith = {}
        det_fits = {}
        for det in ["white", "ligo_aplus", "et_d", "lisa"]:
            r10 = norm_ratios_E1[det]["R_10_110"]
            r30 = norm_ratios_E1[det]["R_30_110"]
            ff_fix = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, 10.0, 110.0, detector=det, allow_mass_stretch=False)
            ff_pre = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, 8.0, 26.0, detector=det, allow_mass_stretch=False)
            ff_ext = ra.waveform_faithfulness(ur_eg, he_g, ur_vg, hv_g, 10.0, 160.0, detector=det, allow_mass_stretch=False)

            # Full 4-parameter (M_f, a_f, t_c, phi_c) refitting on [10,110]M and [30,110]M
            # (also returns exact fixed-spin mass-stretch mismatch_fix_a!)
            fa_10 = ra.waveform_faithfulness_free_spin(
                ur_eg, he_g, vac_bank_E1, 10.0, 110.0, a_spin, detector=det, a_halfwidth=a_hw
            )
            fa_30 = ra.waveform_faithfulness_free_spin(
                ur_eg, he_g, vac_bank_E1, 30.0, 110.0, a_spin, detector=det, a_halfwidth=a_hw
            )

            s_fix_10 = snr_from_mismatch(ff_fix["mismatch"])
            s_str_10 = snr_from_mismatch(fa_10["mismatch_fix_a"])
            s_free_10 = snr_from_mismatch(fa_10["mismatch"])
            s_str_30 = snr_from_mismatch(fa_30["mismatch_fix_a"])
            s_free_30 = snr_from_mismatch(fa_30["mismatch"])

            det_faith[det] = {
                "R_pk_10_110": r10,
                "R_pk_30_110": r30,
                "M_fix_10_110": ff_fix["mismatch"],
                "SNR_D10_fix_win": s_fix_10,
                "SNR_D10_fix_peak": s_fix_10 * r10,
                # Fixed-spin mass-redshift (for direct comparison)
                "M_stretch_10_110": fa_10["mismatch_fix_a"],
                "dM_stretch_fix_a": fa_10["delta_M_over_M_fix_a"],
                "SNR_D10_stretch_win": s_str_10,
                "SNR_D10_stretch_peak": s_str_10 * r10,
                "M_post_stretch_30_110": fa_30["mismatch_fix_a"],
                "SNR_D10_post_30_110_win": s_str_30,
                "SNR_D10_post_30_110_peak": s_str_30 * r30,
                # Full 4-parameter (M_f, a_f, t_c, phi_c) refit (HEADLINE!)
                "M_free_a_10_110": fa_10["mismatch"],
                "dM_free_a_10_110": fa_10["delta_M_over_M"],
                "da_free_a_10_110": fa_10["da"],
                "SNR_D10_free_a_10_110_win": s_free_10,
                "SNR_D10_free_a_10_110_peak": s_free_10 * r10,
                "M_post_free_a_30_110": fa_30["mismatch"],
                "dM_post_free_a_30_110": fa_30["delta_M_over_M"],
                "da_post_free_a_30_110": fa_30["da"],
                "SNR_D10_post_free_a_30_110_win": s_free_30,
                "SNR_D10_post_free_a_30_110_peak": s_free_30 * r30,
                "M_pre_echo_8_26": ff_pre["mismatch"],
                "M_ext_10_160": ff_ext["mismatch"],
            }

            # VARPRO Vacuum-Kerr QNM template spectroscopy
            f1_fix = spec.fit_kerr_template(ur_eg, he_g, u0_1m, 110.0, a_spin, n_overtones=0, detector=det, fix_spin=True)
            f1_free = spec.fit_kerr_template(ur_eg, he_g, u0_1m, 110.0, a_spin, n_overtones=0, detector=det, fix_spin=False)
            f2_free = spec.fit_kerr_template(ur_eg, he_g, u0_2m, 110.0, a_spin, n_overtones=1, detector=det, fix_spin=False)
            vc1 = vac_cal[det]["1m_E1"]
            vc2 = vac_cal[det]["2m_E1"]
            det_fits[det] = {
                "1m_fix_a": {
                    "dM_over_M": f1_fix["dM_over_M"], "mismatch": f1_fix["mismatch"],
                    "snr_crit_D": f1_fix["snr_crit_D"], "snr_crit_D10": f1_fix["snr_crit_D10"],
                },
                "1m_free_a": {
                    "dM_over_M": f1_free["dM_over_M"], "da": f1_free["da"],
                    "dM_env_diff": f1_free["dM_over_M"] - vc1["dM_over_M"],
                    "da_env_diff": f1_free["da"] - vc1["da"],
                    "mismatch": f1_free["mismatch"],
                    "snr_crit_D": f1_free["snr_crit_D"], "snr_crit_D10": f1_free["snr_crit_D10"],
                },
                "2m_free_a": {
                    "dM_over_M": f2_free["dM_over_M"], "da": f2_free["da"],
                    "dM_env_diff": f2_free["dM_over_M"] - vc2["dM_over_M"],
                    "da_env_diff": f2_free["da"] - vc2["da"],
                    "mismatch": f2_free["mismatch"],
                    "snr_crit_D": f2_free["snr_crit_D"], "snr_crit_D10": f2_free["snr_crit_D10"],
                },
            }

        ov_vac = spec.fit_overtone_deviation(ur_vg, hv_g, u0_2m, 110.0, 1.0, a_spin, detector="lisa")
        ov_env = spec.fit_overtone_deviation(
            ur_eg, he_g, u0_2m, 110.0,
            det_fits["lisa"]["1m_free_a"]["dM_over_M"] + 1.0,
            np.clip(a_spin + det_fits["lisa"]["1m_free_a"]["da"], spec.a_grid[0], 0.97),
            detector="lisa",
        )
        m2_lisa = spec.fit_two_multipole_kerr(ur_eg, he_g, h32_eg, u0_1m, 110.0, a_spin, detector="lisa")

        # For a=0 cases where unconstrained signed-spin fits enter a_f < 0, also record the
        # prograde-only prior (a_f >= 0) reference thresholds for transparent comparison.
        prograde_prior = None
        if abs(a_spin) < 1e-12 and label in ("B1_sph_rB15_e1e-3", "B1_sph_rB15_e1e-2", "B2_eq_rB15_e1e-3", "C_osc_k6_e1e-2"):
            prograde_prior = {}
            for det_p in ["lisa", "et_d", "ligo_aplus"]:
                r10_p0 = norm_ratios_E1[det_p]["R_10_110"]
                r30_p0 = norm_ratios_E1[det_p]["R_30_110"]
                fp10 = ra.waveform_faithfulness_free_spin(ur_eg, he_g, vac_bank_E1, 10.0, 110.0, a_spin, detector=det_p, a_halfwidth=a_hw, a_min_bound=0.0)
                fp30 = ra.waveform_faithfulness_free_spin(ur_eg, he_g, vac_bank_E1, 30.0, 110.0, a_spin, detector=det_p, a_halfwidth=a_hw, a_min_bound=0.0)
                prograde_prior[det_p] = {
                    "SNR_D10_10_110_win": snr_from_mismatch(fp10["mismatch"]),
                    "SNR_D10_10_110_peak": snr_from_mismatch(fp10["mismatch"]) * r10_p0,
                    "a_f_10_110": fp10["a_f"],
                    "SNR_D10_30_110_win": snr_from_mismatch(fp30["mismatch"]),
                    "SNR_D10_30_110_peak": snr_from_mismatch(fp30["mismatch"]) * r30_p0,
                    "a_f_30_110": fp30["a_f"],
                }

        # Excitation E2 (Plunge — coupled excitation + propagation) with full spin+mass refit & peak-referenced SNR
        plunge_summary = None
        if label in ("A_halo_C0.01", "A_halo_C0.05", "A_halo_C0.10", "B1_sph_rB15_e1e-3", "B1_sph_rB15_e1e-2", "B2_eq_rB15_e1e-3", "C_osc_k10_e1e-2"):
            up_e, he_p, _ = hsn.synthesize_waveform(env=env, excitation="plunge", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_seed)
            pk_ep = subgrid_peak_time(up_e, he_p)
            ur_ep = up_e - pk_ep
            r10_p = norm_ratios_E2["lisa"]["R_10_110"]
            r30_p = norm_ratios_E2["lisa"]["R_30_110"]
            r10_p_et = norm_ratios_E2["et_d"]["R_10_110"]
            fp_fix = ra.waveform_faithfulness(ur_ep, he_p, ur_vp, hv_p, 10.0, 110.0, detector="lisa", allow_mass_stretch=False)
            fp_10 = ra.waveform_faithfulness_free_spin(ur_ep, he_p, vac_bank_E2, 10.0, 110.0, a_spin, detector="lisa", a_halfwidth=a_hw)
            fp_30 = ra.waveform_faithfulness_free_spin(ur_ep, he_p, vac_bank_E2, 30.0, 110.0, a_spin, detector="lisa", a_halfwidth=a_hw)
            fp_10_et = ra.waveform_faithfulness_free_spin(ur_ep, he_p, vac_bank_E2, 10.0, 110.0, a_spin, detector="et_d", a_halfwidth=a_hw)
            f1p = spec.fit_kerr_template(ur_ep, he_p, u0_1m, 110.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
            s_p10_str = snr_from_mismatch(fp_10["mismatch_fix_a"])
            s_p10_free = snr_from_mismatch(fp_10["mismatch"])
            s_p30_str = snr_from_mismatch(fp_30["mismatch_fix_a"])
            s_p30_free = snr_from_mismatch(fp_30["mismatch"])
            s_p10_et_free = snr_from_mismatch(fp_10_et["mismatch"])
            plunge_summary = {
                "peak_shift_M": pk_ep - pk_vp,
                "amp_peak_ratio": float(np.max(np.abs(he_p)) / np.max(np.abs(hv_p))),
                "R_pk_10_110_lisa": r10_p,
                "R_pk_30_110_lisa": r30_p,
                "M_lisa_fix": fp_fix["mismatch"],
                "SNR_D10_lisa_fix_win": snr_from_mismatch(fp_fix["mismatch"]),
                "M_lisa_stretch_10_110": fp_10["mismatch_fix_a"],
                "SNR_D10_lisa_stretch_win": s_p10_str,
                "SNR_D10_lisa_stretch_peak": s_p10_str * r10_p,
                "M_lisa_free_a_10_110": fp_10["mismatch"],
                "SNR_D10_lisa_free_a_10_110_win": s_p10_free,
                "SNR_D10_lisa_free_a_10_110_peak": s_p10_free * r10_p,
                "dM_free_a_10_110": fp_10["delta_M_over_M"],
                "da_free_a_10_110": fp_10["da"],
                "M_lisa_free_a_30_110": fp_30["mismatch"],
                "SNR_D10_lisa_stretch_30_110_win": s_p30_str,
                "SNR_D10_lisa_free_a_30_110_win": s_p30_free,
                "SNR_D10_lisa_free_a_30_110_peak": s_p30_free * r30_p,
                "SNR_D10_etd_free_a_10_110_peak": s_p10_et_free * r10_p_et,
                "dM_1m_diff": f1p["dM_over_M"] - vac_cal["lisa"]["1m_E2"]["dM_over_M"],
                "da_1m_diff": f1p["da"] - vac_cal["lisa"]["1m_E2"]["da"],
            }

        # Start-time u0 scan for a=0.7 & a=0.9 on key cases (with free-a + peak-referenced SNR!)
        u0_scan = None
        if a_spin in (0.7, 0.9) and label in ("A_halo_C0.05", "B1_sph_rB15_e1e-3", "B1_sph_rB15_e1e-2", "B2_eq_rB15_e1e-3"):
            u0_scan = []
            for u0_val in [5.0, 10.0, 15.0, 25.0, 40.0]:
                r_u0 = ra.peak_to_window_norm_ratio(ur_vg, hv_g, u0_val, 120.0, detector="lisa", u_peak_end=120.0, tap_start_peak=0.0)
                fa_u0 = ra.waveform_faithfulness_free_spin(ur_eg, he_g, vac_bank_E1, u0_val, 120.0, a_spin, detector="lisa", a_halfwidth=a_hw)
                ft1 = spec.fit_kerr_template(ur_eg, he_g, u0_val, 120.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
                ft1_v = spec.fit_kerr_template(ur_vg, hv_g, u0_val, 120.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
                s_str_u = snr_from_mismatch(fa_u0["mismatch_fix_a"])
                s_free_u = snr_from_mismatch(fa_u0["mismatch"])
                u0_scan.append({
                    "u0": u0_val,
                    "R_pk_win": r_u0,
                    "M_vac_stretch": fa_u0["mismatch_fix_a"],
                    "SNR_D10_stretch_win": s_str_u,
                    "SNR_D10_stretch_peak": s_str_u * r_u0,
                    "M_vac_free_a": fa_u0["mismatch"],
                    "SNR_D10_free_a_win": s_free_u,
                    "SNR_D10_free_a_peak": s_free_u * r_u0,
                    "dM_free_a": fa_u0["delta_M_over_M"],
                    "da_free_a": fa_u0["da"],
                    "dM_env_diff": ft1["dM_over_M"] - ft1_v["dM_over_M"],
                    "da_env_diff": ft1["da"] - ft1_v["da"],
                })

        results.append({
            "a_spin": a_spin, "g0": DEFAULT_G0, "label": label, "env": env,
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
            "prograde_prior_a_ge_0": prograde_prior,
            "plunge_E2": plunge_summary,
            "u0_scan": u0_scan,
        })

    vac_cal_clean = {}
    for det, d in vac_cal.items():
        vac_cal_clean[det] = {k: {kk: vv for kk, vv in v.items() if kk != "amplitudes"} for k, v in d.items()}
    return {
        "a_spin": a_spin, "g0": DEFAULT_G0, "u0_1m": u0_1m, "u0_2m": u0_2m,
        "norm_ratios_E1": norm_ratios_E1, "norm_ratios_E2": norm_ratios_E2,
        "vac_calibration": vac_cal_clean, "cases": results,
    }


def _g0_audit_worker(args):
    """Evaluate g0-sensitivity across g0 in {0.0, 2a, 2.0, 3.0} for one spin using shared Teukolsky vac bank."""
    a_spin, a_grid, qnm_tab, vac_bank_E1 = args
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)
    w0 = spec.omega(2, 2, 0, a_spin)
    u_v, h_v = vac_bank_E1.evaluate(a_spin)
    r10 = ra.peak_to_window_norm_ratio(u_v, h_v, 10.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0)
    r30 = ra.peak_to_window_norm_ratio(u_v, h_v, 30.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0)

    # Pole-free g0 choices for this spin (include g0=0 for a<=0.7 to explicitly show its approaching singularity!)
    g0_list = []
    if a_spin <= 0.75:
        g0_list.append(("g0_0", 0.0))
    if a_spin >= 0.65:
        g0_list.append(("g0_2a", 2.0 * a_spin))
    g0_list.append(("g0_2.0", 2.0))
    g0_list.append(("g0_3.0", 3.0))

    envs = [
        ("A_halo_C0.05", {"type": "hernquist", "MH": 1.0, "aH": 20.0}),
        ("B1_sph_rB15_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
        ("C_osc_k10_e1e-2", {"type": "osc", "eps": 1e-2, "k": 10.0}),
    ]
    rows = []
    for g0_lbl, g0_val in g0_list:
        hs = sn.HyperboloidalSN(a_spin, Nsig=60, g0=g0_val)
        for lbl, env in envs:
            w0_e, _ = hs.track_qnm_homotopy(w0, env, n_steps=5)
            Qv = -w0.real / (2.0 * w0.imag)
            Qe = -w0_e.real / (2.0 * w0_e.imag)
            ue, he, _ = hs.synthesize_waveform(env=env, excitation="gaussian", w_qnm_seed=w0.real, source_mode="teukolsky")
            ur_e = ue - subgrid_peak_time(ue, he)
            fa10 = ra.waveform_faithfulness_free_spin(ur_e, he, vac_bank_E1, 10.0, 110.0, a_spin, detector="lisa", a_halfwidth=0.12)
            fa30 = ra.waveform_faithfulness_free_spin(ur_e, he, vac_bank_E1, 30.0, 110.0, a_spin, detector="lisa", a_halfwidth=0.12)
            rows.append({
                "a_spin": a_spin, "g0_label": g0_lbl, "g0_val": float(g0_val), "label": lbl,
                "dQ0_rel": float((Qe - Qv) / Qv),
                "SNR10_fix_a_10_110_win": snr_from_mismatch(fa10["mismatch_fix_a"]),
                "SNR10_free_a_10_110_win": snr_from_mismatch(fa10["mismatch"]),
                "SNR10_free_a_10_110_peak": snr_from_mismatch(fa10["mismatch"]) * r10,
                "da_10_110": fa10["da"],
                "SNR10_fix_a_30_110_win": snr_from_mismatch(fa30["mismatch_fix_a"]),
                "SNR10_free_a_30_110_win": snr_from_mismatch(fa30["mismatch"]),
                "SNR10_free_a_30_110_peak": snr_from_mismatch(fa30["mismatch"]) * r30,
                "da_30_110": fa30["da"],
            })
    return rows


def run_legacy_crosscheck(spec):
    """
    Reproduce the legacy piecewise (g0=0 for a<=0.6, 2a for a>0.6) + direct SN source check
    for Halo C=0.05 on [30, 110]M across all 5 spins (both fix-a and free-a, plus peak-referenced
    and g0=0 vs 2a at a=0.7) to reconcile reviewer checks directly.
    """
    print("  Running legacy piecewise + sn_direct cross-check (reconciling reviewer checks)...", flush=True)
    env_h05 = {"type": "hernquist", "MH": 1.0, "aH": 20.0}
    rows = []
    for a_spin in [0.0, 0.5, 0.7, 0.9, 0.95]:
        g0_def = 0.0 if a_spin <= 0.60 else 2.0 * a_spin
        g0_list = [g0_def] if abs(a_spin - 0.7) > 1e-6 else [0.0, 2.0 * a_spin]
        for g0_v in g0_list:
            hs = sn.HyperboloidalSN(a_spin, Nsig=60, g0=g0_v)
            w0 = spec.omega(2, 2, 0, a_spin).real
            uv, hv, _ = hs.synthesize_waveform(env=None, excitation="gaussian", w_qnm_seed=w0, source_mode="sn_direct")
            ue, he, _ = hs.synthesize_waveform(env=env_h05, excitation="gaussian", w_qnm_seed=w0, source_mode="sn_direct")
            ur_v = uv - subgrid_peak_time(uv, hv)
            ur_e = ue - subgrid_peak_time(ue, he)
            r30_nt = ra.peak_to_window_norm_ratio(ur_v, hv, 30.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0)
            r30_t = ra.peak_to_window_norm_ratio(ur_v, hv, 30.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=1.5)
            ff_fix = ra.waveform_faithfulness(ur_e, he, ur_v, hv, 30.0, 110.0, detector="lisa", allow_mass_stretch=True)

            # Free-spin refit in the same legacy solver
            cache = {}
            def eval_af(af):
                af_r = round(float(af), 6)
                if af_r not in cache:
                    g0_f = (0.0 if g0_v == 0.0 else 2.0 * af_r) if abs(a_spin - 0.7) < 1e-6 else (0.0 if af_r <= 0.60 else 2.0 * af_r)
                    hs_f = sn.HyperboloidalSN(af_r, Nsig=60, g0=g0_f)
                    w0_f = spec.omega(2, 2, 0, af_r).real
                    uv_f, hv_f, _ = hs_f.synthesize_waveform(env=None, excitation="gaussian", w_qnm_seed=w0_f, source_mode="sn_direct")
                    cache[af_r] = (uv_f - subgrid_peak_time(uv_f, hv_f), hv_f)
                ur_vf, hv_f = cache[af_r]
                return ra.waveform_faithfulness(ur_e, he, ur_vf, hv_f, 30.0, 110.0, detector="lisa", allow_mass_stretch=True)["mismatch"]

            res = minimize_scalar(eval_af, bounds=(max(-0.20, a_spin - 0.04), min(0.975, a_spin + 0.04)),
                                  method="bounded", options={"xatol": 1e-4, "maxiter": 22})
            m_free = min(eval_af(res.x), ff_fix["mismatch"])
            s_fix = snr_from_mismatch(ff_fix["mismatch"])
            s_free = snr_from_mismatch(m_free)
            rows.append({
                "a_spin": a_spin, "g0_val": float(g0_v),
                "R_pk_30_110_untapered": r30_nt, "R_pk_30_110_tapered": r30_t,
                "SNR10_fix_a_30_110_win": s_fix, "SNR10_free_a_30_110_win": s_free,
                "SNR10_free_a_30_110_peak": s_free * r30_nt, "da_free_a": float(res.x - a_spin),
            })
            print(
                f"    Legacy a={a_spin:.2f} (g0={g0_v:.2f}): fix-a={s_fix:6.1f} -> free-a={s_free:7.1f} "
                f"(R_pk={r30_nt:5.2f} -> pk_free={s_free*r30_nt:8.0f})",
                flush=True,
            )
    return rows


def run_exp45_td_and_observational(a_grid, qnm_tab):
    print("\n=== EXP 4 & 5: Time-Domain Strain, Full (M_f, a_f, t_c, phi_c) Refit & Peak-Referenced SNR ===", flush=True)
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)

    t0 = time.time()
    print("  Building 121-spin Chebyshev carrier-demodulated vacuum banks (a_f in [-0.95, 0.975], E1 & E2, g0=2.0M)...", flush=True)
    vac_bank_E1 = build_vacuum_bank(spec, excitation="gaussian", n_cheb=121, a_min=-0.95, a_max=0.975, g0=DEFAULT_G0, source_mode="teukolsky")
    vac_bank_E2 = build_vacuum_bank(spec, excitation="plunge", n_cheb=121, a_min=-0.95, a_max=0.975, g0=DEFAULT_G0, source_mode="teukolsky")
    print(f"  Vacuum banks ready in {time.time() - t0:.1f}s.", flush=True)

    # Verify E1 vacuum bank interpolation accuracy at both negative and positive off-grid test spins
    bank_err = []
    for a_chk in [-0.713, -0.312, -0.042, 0.005, 0.312, 0.703, 0.904, 0.952]:
        w0_c = spec.omega(2, 2, 0, a_chk).real
        uv, hv, _ = sn.HyperboloidalSN(a_chk, Nsig=60, g0=DEFAULT_G0).synthesize_waveform(
            env=None, excitation="gaussian", w_qnm_seed=w0_c
        )
        ur = uv - subgrid_peak_time(uv, hv)
        ub, hb = vac_bank_E1.evaluate(a_chk)
        m10 = ra.waveform_faithfulness(ur, hv, ub, hb, 10.0, 110.0, detector="lisa", allow_mass_stretch=False)["mismatch"]
        m30 = ra.waveform_faithfulness(ur, hv, ub, hb, 30.0, 110.0, detector="lisa", allow_mass_stretch=False)["mismatch"]
        bank_err.append({"a_chk": a_chk, "mismatch_10_110": m10, "mismatch_30_110": m30})
    print("  E1 bank max off-grid mismatch: "
          f"[10,110]={max(r['mismatch_10_110'] for r in bank_err):.2e}, "
          f"[30,110]={max(r['mismatch_30_110'] for r in bank_err):.2e}", flush=True)

    spins = [0.0, 0.5, 0.7, 0.9, 0.95]
    tasks = [(a, a_grid, qnm_tab, vac_bank_E1, vac_bank_E2) for a in spins]
    spin_blocks = []
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for blk in ex.map(_exp45_spin_worker, tasks):
            spin_blocks.append(blk)
            a_s = blk["a_spin"]
            r10 = blk["norm_ratios_E1"]["lisa"]["R_10_110"]
            r30 = blk["norm_ratios_E1"]["lisa"]["R_30_110"]
            print(f"  [completed spin a/M = {a_s:.2f} | LISA R_pk([10,110])={r10:.2f}, R_pk([30,110])={r30:.2f}]", flush=True)
            for c in blk["cases"]:
                if c["label"] in ("A_halo_C0.05", "B1_sph_rB15_e1e-3", "B1_sph_rB15_e1e-2", "C_osc_k10_e1e-2"):
                    fl = c["faithfulness"]["lisa"]
                    print(
                        f"    {c['label']:18s} | [10,110] free-a win={fl['SNR_D10_free_a_10_110_win']:7.1f} (pk={fl['SNR_D10_free_a_10_110_peak']:8.1f}) "
                        f"| [30,110] fix-a={fl['SNR_D10_post_30_110_win']:6.1f} -> free-a win={fl['SNR_D10_post_free_a_30_110_win']:8.1f} "
                        f"(pk={fl['SNR_D10_post_free_a_30_110_peak']:9.1f}, da={fl['da_post_free_a_30_110']:+.4f})",
                        flush=True,
                    )

    print("\n  Running explicit g0-sensitivity audit across g0 in {0.0, 2a, 2.0M, 3.0M}...", flush=True)
    audit_tasks = [(a, a_grid, qnm_tab, vac_bank_E1) for a in spins]
    g0_audit_rows = []
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for rows in ex.map(_g0_audit_worker, audit_tasks):
            g0_audit_rows.extend(rows)
    for r in g0_audit_rows:
        if r["label"] == "A_halo_C0.05":
            print(
                f"    g0-audit Halo a={r['a_spin']:.2f} {r['g0_label']:6s}: dQ/Q={r['dQ0_rel']:+.3e} | "
                f"[30,110] fix-a={r['SNR10_fix_a_30_110_win']:6.1f} -> free-a={r['SNR10_free_a_30_110_win']:8.1f} (pk={r['SNR10_free_a_30_110_peak']:9.0f})",
                flush=True,
            )

    # Free-spin Wronskian-flux bump normalization check across all 5 spins (including signed spin at a=0)
    flux_norm_free_a = []
    env_b1 = {"type": "bump_sph", "rB": 15.0, "w": 2.0, "eps": 1e-3}
    for a_s in spins:
        w0_r = spec.omega(2, 2, 0, a_s).real
        u_v, h_v = vac_bank_E1.evaluate(a_s)
        r10 = ra.peak_to_window_norm_ratio(u_v, h_v, 10.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0)
        g0_list = [0.0, 2.0, 3.0] if a_s <= 0.5 else [2.0 * a_s, 2.0, 3.0]
        raw_snrs, norm_snrs = {}, {}
        for g0_t in g0_list:
            gkey = "g0_0" if g0_t == 0.0 else ("g0_2a" if abs(g0_t - 2.0 * a_s) < 1e-9 and a_s > 0.5 else f"g0_{g0_t:.1f}")
            hsn_t = sn.HyperboloidalSN(a_s, Nsig=60, g0=g0_t)
            ue_r, he_r, _ = hsn_t.synthesize_waveform(env=env_b1, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_r, flux_norm_bump=False)
            ue_n, he_n, _ = hsn_t.synthesize_waveform(env=env_b1, excitation="gaussian", T_obs=440.0, N_freq=2048, w_qnm_seed=w0_r, flux_norm_bump=True)
            fr = ra.waveform_faithfulness_free_spin(ue_r - subgrid_peak_time(ue_r, he_r), he_r, vac_bank_E1, 10.0, 110.0, a_s, detector="lisa", a_halfwidth=0.15)
            fn = ra.waveform_faithfulness_free_spin(ue_n - subgrid_peak_time(ue_n, he_n), he_n, vac_bank_E1, 10.0, 110.0, a_s, detector="lisa", a_halfwidth=0.15)
            raw_snrs[gkey] = float(r10 * snr_from_mismatch(fr["mismatch"], 10.0))
            norm_snrs[gkey] = float(r10 * snr_from_mismatch(fn["mismatch"], 10.0))
        flux_norm_free_a.append({
            "a_spin": a_s,
            "raw_free_a_SNR10_peak": raw_snrs,
            "flux_norm_free_a_SNR10_peak": norm_snrs,
            "raw_spread": float(max(raw_snrs.values()) / min(raw_snrs.values())),
            "flux_norm_spread": float(max(norm_snrs.values()) / min(norm_snrs.values())),
        })
        print(
            f"    Free-a Wronskian-flux bump (a={a_s:.2f}): raw={flux_norm_free_a[-1]['raw_spread']:.3f}x -> "
            f"flux-norm={flux_norm_free_a[-1]['flux_norm_spread']:.3f}x ({norm_snrs})",
            flush=True,
        )

    legacy_rows = run_legacy_crosscheck(spec)

    save_json("exp45_observational_implications", {
        "default_g0": DEFAULT_G0,
        "source_mode": "teukolsky",
        "bank_verification": bank_err,
        "spins": spin_blocks,
        "g0_sensitivity_audit": g0_audit_rows,
        "wronskian_flux_bump_free_a": flux_norm_free_a,
        "legacy_piecewise_crosscheck": legacy_rows,
    })
    return spin_blocks, vac_bank_E1


# ---------------------------------------------------------------------------
# Experiment 6: Full Convergence Tables Strictly Beyond Production (Hook #3)
# ---------------------------------------------------------------------------

def run_exp6_convergence(a_grid, qnm_tab, vac_bank_E1):
    print("\n=== EXP 6: Full Spectral, Temporal & Observational Convergence Tables (Strictly Beyond Production) ===", flush=True)
    spec = ra.VacuumKerrSpectroscopy(a_grid, qnm_tab)

    # 6A: 2+1D Hyperboloidal Kerr Teukolsky (Nsig, Nx) convergence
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

    # 6B: Hyperboloidal SN frequency-domain convergence (uniform g0=2.0M, production Nsig=60, beyond Nsig=76)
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
            hsn = sn.HyperboloidalSN(a_spin, Nsig=Nsig, g0=DEFAULT_G0)
            w0_e, _ = hsn.track_qnm_homotopy(w0_v, env, n_steps=10)
            w1_e, _ = hsn.track_qnm_homotopy(w1_v, env, n_steps=10)
            norms = hsn.operator_norms(env, w0_v)
            sn_freq_conv.append({
                "a_spin": a_spin, "g0": DEFAULT_G0, "label": label, "Nsig": Nsig,
                "w0": c2list(w0_e), "w1": c2list(w1_e), "dV_H1": norms["dV_H1"],
            })
            print(f"  6B SN-freq a={a_spin:.1f} {label:18s} N={Nsig:2d}: w0={w0_e.real:.9f}{w0_e.imag:+.9f}j, w1={w1_e.real:.7f}{w1_e.imag:+.7f}j", flush=True)

    # 6C: Time-domain convergence including fix-a, free-a (signed spin), and peak-referenced SNR
    #     (prod=(60,2048,440), beyond=(76,3072,520))
    td_conv = []
    for a_spin, label, env in [
        (0.0, "B1_sph_rB15_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
        (0.7, "A_halo_C0.05", {"type": "hernquist", "MH": 1.0, "aH": 20.0}),
        (0.9, "A_halo_C0.05", {"type": "hernquist", "MH": 1.0, "aH": 20.0}),
        (0.7, "B1_sph_rB15_e1e-2", {"type": "bump_sph", "eps": 1e-2, "rB": 15.0, "w": 2.0}),
        (0.9, "B1_sph_rB15_e1e-3", {"type": "bump_sph", "eps": 1e-3, "rB": 15.0, "w": 2.0}),
    ]:
        w0_seed = spec.omega(2, 2, 0, a_spin).real
        u0_1m = 25.0 if a_spin <= 0.75 else 38.0
        a_hw = 0.20 if "e1e-2" in label else 0.08
        for Nsig, N_freq, T_obs in [(40, 1024, 320.0), (52, 1536, 400.0), (60, 2048, 440.0), (76, 3072, 520.0)]:
            hsn = sn.HyperboloidalSN(a_spin, Nsig=Nsig, g0=DEFAULT_G0)
            uv, hv, _ = hsn.synthesize_waveform(env=None, excitation="gaussian", T_obs=T_obs, N_freq=N_freq, w_qnm_seed=w0_seed)
            ue, he, _ = hsn.synthesize_waveform(env=env, excitation="gaussian", T_obs=T_obs, N_freq=N_freq, w_qnm_seed=w0_seed)
            ur_v = uv - subgrid_peak_time(uv, hv)
            ur_e = ue - subgrid_peak_time(ue, he)
            r10 = ra.peak_to_window_norm_ratio(ur_v, hv, 10.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0)
            r30 = ra.peak_to_window_norm_ratio(ur_v, hv, 30.0, 110.0, detector="lisa", u_peak_end=110.0, tap_start_peak=0.0)
            ff_fix = ra.waveform_faithfulness(ur_e, he, ur_v, hv, 10.0, 110.0, detector="lisa", allow_mass_stretch=False)
            ff_str = ra.waveform_faithfulness(ur_e, he, ur_v, hv, 10.0, 110.0, detector="lisa", allow_mass_stretch=True)
            fa_10 = ra.waveform_faithfulness_free_spin(ur_e, he, vac_bank_E1, 10.0, 110.0, a_spin, detector="lisa", a_halfwidth=a_hw)
            fa_30 = ra.waveform_faithfulness_free_spin(ur_e, he, vac_bank_E1, 30.0, 110.0, a_spin, detector="lisa", a_halfwidth=a_hw)
            ft_e = spec.fit_kerr_template(ur_e, he, u0_1m, 110.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
            ft_v = spec.fit_kerr_template(ur_v, hv, u0_1m, 110.0, a_spin, n_overtones=0, detector="lisa", fix_spin=False)
            row = {
                "a_spin": a_spin, "g0": DEFAULT_G0, "label": label, "Nsig": Nsig, "N_freq": N_freq, "T_obs": T_obs,
                "du_M": T_obs / N_freq,
                "R_pk_10_110": r10, "R_pk_30_110": r30,
                "M_lisa_fix": ff_fix["mismatch"],
                "M_lisa_stretch": ff_str["mismatch"],
                "SNR_D10_stretch_win": snr_from_mismatch(ff_str["mismatch"]),
                "M_lisa_free_a_10_110": fa_10["mismatch"],
                "SNR_D10_free_a_10_110_peak": snr_from_mismatch(fa_10["mismatch"]) * r10,
                "M_lisa_free_a_30_110": fa_30["mismatch"],
                "SNR_D10_free_a_30_110_win": snr_from_mismatch(fa_30["mismatch"]),
                "SNR_D10_free_a_30_110_peak": snr_from_mismatch(fa_30["mismatch"]) * r30,
                "dM_env_diff": ft_e["dM_over_M"] - ft_v["dM_over_M"],
                "da_env_diff": ft_e["da"] - ft_v["da"],
            }
            td_conv.append(row)
            print(
                f"  6C TD-conv a={a_spin:.1f} {label:18s} ({Nsig},{N_freq},{T_obs:.0f}): "
                f"M_fix={row['M_lisa_fix']:.5e}, M_str={row['M_lisa_stretch']:.5e}, "
                f"SNR30_free_pk={row['SNR_D10_free_a_30_110_peak']:.1f}, dM={row['dM_env_diff']:+.5f}, da={row['da_env_diff']:+.5f}",
                flush=True,
            )

    # 6D: 2+1D SDIRK3 dt convergence check at a=0.7
    sdirk_conv = []
    sig_s, x_s, _, Mv_s, mu_s = kh.build_kerr_operator(0.7, 32, 8, env=None)
    u_ref, p4_ref, _, _, _ = kh.evolve_gaussian_expm(Mv_s, sig_s, x_s, mu_s, a_spin=0.7, u_max=100.0, dt_M=0.025)
    for dt_M in [0.2, 0.1, 0.05, 0.025]:
        _, p4_d, _, _, _ = kh.evolve_sdirk3(Mv_s, sig_s, x_s, mu_s, a_spin=0.7, u_max=100.0, dt_M=dt_M, excitation="gaussian")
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
    print("Building exact Leaver Kerr QNM interpolator (signed a/M in [-0.95, 0.98], 194 grid points)...", flush=True)
    a_grid, qnm_tab = kh.build_kerr_qnm_interpolator(a_min=-0.95, a_max=0.98, n_grid=194)
    print(f"Leaver QNM table ready in {time.time() - t_start:.2f}s.", flush=True)

    run_exp1_vacuum_benchmark(a_grid, qnm_tab)
    run_exp2_a0_benchmarks(a_grid, qnm_tab)
    run_exp3_spectral_instability(a_grid, qnm_tab)
    _, vac_bank_E1 = run_exp45_td_and_observational(a_grid, qnm_tab)
    run_exp6_convergence(a_grid, qnm_tab, vac_bank_E1)

    print(f"\nALL 6 EXPERIMENTS COMPLETED CLEANLY IN {time.time() - t_start:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
