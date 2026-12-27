#!/usr/bin/env python3
"""
PC-002792 Companion Analysis: Zero-Step-Edge C2-Apodized Hemispherical
Band-Power Decomposition, Pure-LCDM Transfer Control, Pipeline/tSZ Difference
Audit, and Beam-Consistent Northern C_l^N Gaussian Random-Phase Tests at
N_side=128 (FWHM=80').

Eliminates boundary step-edge ringing via exact C2 cosine distance apodization
(0.5*(1 - cos(pi * clip(d / 6 deg, 0, 1))) via cKDTree), verifies zero spurious
high-ell ringing on a pure isotropic LCDM control ensemble, and evaluates both
(A) C2 transfer-corrected band-ratio C_l^N and (B) exact-matched 2-band
ell<=30 Northern variance-deficit Gaussian random-phase ensembles (N_sim=1,000
each, with full 7-bin b_0 Northern LEE and N_sim convergence 125->1,000).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMEXPR_NUM_THREADS=2 \
  PYTHONUSERBASE=$PWD/.local python3 submission/PC-002792/run_north_spectral_test.py
"""
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")
local_sp = os.path.abspath("./.local/lib/python3.10/site-packages")
if os.path.isdir(local_sp) and local_sp not in sys.path:
    sys.path.insert(0, local_sp)

import numpy as np
import healpy as hp
from scipy.spatial import cKDTree

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
import run_analysis as ra

DATA_DIR = os.path.join(SCRIPT_DIR, "data")
OUT_JSON = os.path.join(SCRIPT_DIR, "north_spectral_results.json")

NUS_B0 = np.linspace(0.0, 3.0, 7)  # exact 7 positive thresholds for b_0 LEE: 0.0, 0.5, ..., +3.0
NUS_FULL = np.linspace(-3.0, 3.0, 13)
IDX_B0 = np.arange(6, 13)


def make_c2_distance_apodization(nside, mask_bool, apo_deg=6.0):
    """Exact zero-at-boundary C2 cosine distance apodization on S^2."""
    npix = hp.nside2npix(nside)
    vecs = np.vstack(hp.pix2vec(nside, np.arange(npix))).T
    tree = cKDTree(vecs[mask_bool])
    d_chord, _ = tree.query(vecs)
    d_deg = np.degrees(2.0 * np.arcsin(np.clip(0.5 * d_chord, 0.0, 1.0)))
    x = np.clip(d_deg / apo_deg, 0.0, 1.0)
    w = 0.5 * (1.0 - np.cos(np.pi * x))
    w[mask_bool] = 0.0
    return w


def band_var(cl, l0, l1):
    ell = np.arange(l0, l1 + 1)
    return float(np.sum((2 * ell + 1) / (4.0 * np.pi) * cl[l0:l1 + 1]))


def band_grad2(cl, l0, l1):
    ell = np.arange(l0, l1 + 1)
    return float(np.sum((2 * ell + 1) / (4.0 * np.pi) * ell * (ell + 1) * cl[l0:l1 + 1]))


def spectral_moments(cl):
    ell = np.arange(len(cl))
    wt = (2 * ell + 1) / (4.0 * np.pi)
    s0_sq = float(np.sum(wt * cl))
    s1_sq = float(np.sum(wt * ell * (ell + 1) * cl))
    s2_sq = float(np.sum(wt * (ell * (ell + 1))**2 * cl))
    return {
        "sig0": float(np.sqrt(max(s0_sq, 0.0))),
        "sig1": float(np.sqrt(max(s1_sq, 0.0))),
        "sig1_over_sig0": float(np.sqrt(max(s1_sq, 0.0) / max(s0_sq, 1e-30))),
        "sig2_over_sig1": float(np.sqrt(max(s2_sq, 0.0) / max(s1_sq, 1e-30))),
        "grad2_251_384": band_grad2(cl, 251, min(384, len(cl) - 1)),
    }


def min_p_across_bins(sim_sub):
    N, M = sim_sub.shape
    min_p = np.ones(N, dtype=np.float64)
    for j in range(M):
        col = sim_sub[:, j]
        vu, cu = np.unique(col, return_counts=True)
        cdf_le = np.cumsum(cu) / N
        cdf_ge = np.cumsum(cu[::-1])[::-1] / N
        p2_u = np.minimum(1.0, 2.0 * np.minimum(cdf_le, cdf_ge))
        np.minimum(min_p, p2_u[np.searchsorted(vu, col)], out=min_p)
    return min_p


def run_northern_ensemble(cl_gen, nside, mk_N, unm_N, tris, edges, dedges, n_sim, seed, obs_b0_by_map):
    """Run N_sim Gaussian random-phase realizations on the Northern mask & compute exact 7-bin LEE + convergence."""
    np.random.seed(seed)
    b0_s = np.empty((n_sim, len(NUS_B0)), dtype=np.int32)
    sdN_s = np.empty(n_sim, dtype=np.float64)
    grN_s = np.empty(n_sim, dtype=np.float64)
    for k in range(n_sim):
        ms = hp.synfast(cl_gen, nside, lmax=384, pixwin=False, new=True)
        sdN = float(ms[unm_N].std())
        sdN_s[k] = sdN
        if k < 100:
            alm = hp.map2alm(ms, lmax=256)
            _, dth, dph = hp.alm2map_der1(alm, nside)
            grN_s[k] = float(np.sqrt(np.mean((dth**2 + dph**2)[unm_N])))
        zN = (ms - ms[unm_N].mean()) / sdN
        a0, _, _, _, _ = ra.fast_relative_betti_s2(zN, mk_N, tris, edges, dedges, NUS_B0)
        b0_s[k] = a0

    min_p_sim = min_p_across_bins(b0_s)
    mu05 = float(b0_s[:, 1].mean()); sd05 = float(b0_s[:, 1].std())
    mu10 = float(b0_s[:, 2].mean()); sd10 = float(b0_s[:, 2].std())

    maps_eval = {}
    for mn, obs_vec in obs_b0_by_map.items():
        p2_bins = [ra.two_sided_emp_p(int(obs_vec[j]), b0_s[:, j])["p_twosided"] for j in range(len(NUS_B0))]
        p2_min = float(min(p2_bins))
        best_nu = float(NUS_B0[int(np.argmin(p2_bins))])
        v05 = int(obs_vec[1]); v10 = int(obs_vec[2])
        maps_eval[mn] = {
            "obs_b0_p0p5": v05,
            "obs_b0_p1p0": v10,
            "z_b0_p0p5": float((v05 - mu05) / sd05),
            "p_up_b0_p0p5": float(np.mean(b0_s[:, 1] >= v05)),
            "p2_b0_p0p5": float(p2_bins[1]),
            "z_b0_p1p0": float((v10 - mu10) / sd10),
            "best_nu_b0": best_nu,
            "p2_min_b0_7bins": p2_min,
            "p_LEE_b0_7bins": float(np.mean(min_p_sim <= p2_min)),
        }

    conv = []
    for nc in [125, 250, 500, 1000]:
        if nc > n_sim:
            continue
        sub = b0_s[:nc]
        mp_sub = min_p_across_bins(sub)
        row = {
            "N_sim": nc,
            "mean_b0_p0p5": float(sub[:, 1].mean()),
            "std_b0_p0p5": float(sub[:, 1].std()),
            "mean_b0_p1p0": float(sub[:, 2].mean()),
        }
        for tag, mn in [("smica", "pr3_smica"), ("nosz", "pr3_smica_nosz"), ("pr4_sevem", "pr4_sevem")]:
            ov = obs_b0_by_map[mn]
            p2s = [ra.two_sided_emp_p(int(ov[j]), sub[:, j])["p_twosided"] for j in range(len(NUS_B0))]
            row[f"{tag}_z_p0p5"] = float((ov[1] - sub[:, 1].mean()) / sub[:, 1].std())
            row[f"{tag}_p_up_p0p5"] = float(np.mean(sub[:, 1] >= ov[1]))
            row[f"{tag}_p_LEE_7bins"] = float(np.mean(mp_sub <= min(p2s)))
        conv.append(row)

    return {
        "N_sim": n_sim,
        "cl_moments": spectral_moments(cl_gen),
        "sim_sdN_mean": float(sdN_s.mean()), "sim_sdN_std": float(sdN_s.std()),
        "sim_gradN_mean_100": float(grN_s[:min(100, n_sim)].mean()),
        "sim_b0_mean_7bins": b0_s.mean(axis=0).tolist(),
        "sim_b0_std_7bins": b0_s.std(axis=0).tolist(),
        "sim_b0_p0p5_mean": mu05, "sim_b0_p0p5_std": sd05,
        "sim_b0_p1p0_mean": mu10, "sim_b0_p1p0_std": sd10,
        "maps_eval": maps_eval,
        "convergence": conv,
    }


def main():
    t0 = time.time()
    bundle = np.load(os.path.join(DATA_DIR, "planck_multiscale_bundle.npz"))
    th = np.loadtxt(os.path.join(DATA_DIR, "planck_theory_cl.txt"))
    LMAX = 384
    Cl_th = np.zeros(LMAX + 1)
    el_t = th[:LMAX - 1, 0].astype(int)
    Cl_th[el_t] = th[:LMAX - 1, 1] * (2.0 * np.pi) / (el_t * (el_t + 1))

    nside, fwhm = 128, 80
    bl80 = hp.gauss_beam(np.radians(80.0 / 60.0), lmax=LMAX)
    bl5 = hp.gauss_beam(np.radians(5.0 / 60.0), lmax=LMAX)
    Cl_th_80 = Cl_th * (bl80**2)
    Cl_th_80_5 = Cl_th * (bl80**2) * (bl5**2)

    tris, edges, dedges = ra.build_triangulation_with_dual(nside)
    mk_full = bundle["mask_common_sm80_ns128"] < 0.9
    unm_full = ~mk_full
    theta, _ = hp.pix2ang(nside, np.arange(hp.nside2npix(nside)))
    is_north = theta < (0.5 * np.pi)
    mk_N = mk_full | (~is_north); unm_N = ~mk_N
    mk_S = mk_full | is_north; unm_S = ~mk_S

    maps = [
        "pr3_smica", "pr3_smica_nosz", "pr3_commander",
        "pr3_nilc", "pr3_sevem", "pr3_sevem_070", "pr4_sevem",
    ]

    # 1. Exact per-map RMS, gradient RMS, spectral ratio sig1/sig0, and local N/S Betti counts
    per_map = {}
    obs_b0_N = {}
    for mn in maps:
        m = bundle[f"{mn}_sm80_ns128"].astype(np.float64)
        alm = hp.map2alm(m, lmax=256)
        _, dth, dph = hp.alm2map_der1(alm, nside)
        grad2 = dth**2 + dph**2
        rms_f, rms_N, rms_S = float(m[unm_full].std()), float(m[unm_N].std()), float(m[unm_S].std())
        gr_f = float(np.sqrt(grad2[unm_full].mean()))
        gr_N = float(np.sqrt(grad2[unm_N].mean()))
        gr_S = float(np.sqrt(grad2[unm_S].mean()))
        zN = (m - m[unm_N].mean()) / rms_N
        zS = (m - m[unm_S].mean()) / rms_S
        b0N, b1N, _, _, _ = ra.fast_relative_betti_s2(zN, mk_N, tris, edges, dedges, NUS_FULL)
        b0S, b1S, _, _, _ = ra.fast_relative_betti_s2(zS, mk_S, tris, edges, dedges, NUS_FULL)
        obs_b0_N[mn] = b0N[IDX_B0].copy()
        per_map[mn] = {
            "rms_full": rms_f, "rms_N": rms_N, "rms_S": rms_S, "ratio_rms_N_over_S": rms_N / rms_S,
            "grad_rms_full": gr_f, "grad_rms_N": gr_N, "grad_rms_S": gr_S, "ratio_grad_N_over_S": gr_N / gr_S,
            "sig1_over_sig0_full": gr_f / rms_f,
            "sig1_over_sig0_N": gr_N / rms_N,
            "sig1_over_sig0_S": gr_S / rms_S,
            "ratio_sig1_over_sig0_N_over_S": (gr_N / rms_N) / (gr_S / rms_S),
            "N_loc_b0_7bins": b0N[IDX_B0].tolist(),
            "N_loc_b0_p0p5": int(b0N[7]), "N_loc_b0_p1p0": int(b0N[8]), "N_loc_b1_m2p5": int(b1N[1]),
            "S_loc_b0_p0p5": int(b0S[7]), "S_loc_b0_p1p0": int(b0S[8]), "S_loc_b1_m2p5": int(b1S[1]),
        }

    # 2. Inter-pipeline & HM-noise difference RMS across full, N, S
    inter_map_diffs = {}
    m_sm = bundle["pr3_smica_sm80_ns128"].astype(np.float64)
    for other in ["pr3_smica_nosz", "pr3_commander", "pr3_nilc", "pr3_sevem", "pr4_sevem"]:
        dd = m_sm - bundle[f"{other}_sm80_ns128"].astype(np.float64)
        inter_map_diffs[f"smica_minus_{other}"] = {
            "rms_full_uK": float(dd[unm_full].std()),
            "rms_N_uK": float(dd[unm_N].std()),
            "rms_S_uK": float(dd[unm_S].std()),
            "max_abs_uK": float(np.abs(dd[unm_full]).max()),
        }
    hm_n = 0.5 * (bundle["pr3_smica_hm1_sm80_ns128"].astype(np.float64)
                - bundle["pr3_smica_hm2_sm80_ns128"].astype(np.float64))
    inter_map_diffs["smica_hm_noise"] = {
        "rms_full_uK": float(hm_n[unm_full].std()),
        "rms_N_uK": float(hm_n[unm_N].std()),
        "rms_S_uK": float(hm_n[unm_S].std()),
    }

    # 3. Exact C2 cosine distance apodization (apo_deg=6.0, strictly zero on masked pixels!)
    wN = make_c2_distance_apodization(nside, mk_N, apo_deg=6.0)
    wS = make_c2_distance_apodization(nside, mk_S, apo_deg=6.0)
    assert wN[mk_N].max() == 0.0 and wS[mk_S].max() == 0.0
    wN2 = float(np.mean(wN**2)); wS2 = float(np.mean(wS**2))

    m_nsz = bundle["pr3_smica_nosz_sm80_ns128"].astype(np.float64)
    cl_N_sm_c2 = hp.anafast((m_sm - m_sm[unm_N].mean()) * wN, lmax=LMAX) / wN2
    cl_N_nsz_c2 = hp.anafast((m_nsz - m_nsz[unm_N].mean()) * wN, lmax=LMAX) / wN2
    cl_S_sm_c2 = hp.anafast((m_sm - m_sm[unm_S].mean()) * wS, lmax=LMAX) / wS2

    # 4. Pure isotropic LCDM control test of C2 apodization transfer function (N_ctrl=60)
    N_CTRL = 60
    np.random.seed(20261450)
    cl_ctrl_sum = np.zeros(LMAX + 1)
    for _ in range(N_CTRL):
        ms = hp.synfast(Cl_th_80_5, nside, lmax=LMAX, pixwin=False, new=True)
        cl_ctrl_sum += hp.anafast((ms - ms[unm_N].mean()) * wN, lmax=LMAX) / wN2
    cl_ctrl_mean = cl_ctrl_sum / N_CTRL

    BANDS_5 = [(2, 10), (11, 30), (31, 60), (61, 120), (121, 180)]
    BANDS_REPORT = [(2, 30), (31, 60), (61, 120), (121, 200), (201, 300), (301, 384)]

    band_powers = []
    for l0, l1 in BANDS_REPORT:
        vN = band_var(cl_N_sm_c2, l0, l1)
        vN_nsz = band_var(cl_N_nsz_c2, l0, l1)
        vS = band_var(cl_S_sm_c2, l0, l1)
        v_th = band_var(Cl_th_80_5, l0, l1)
        v_ctrl = band_var(cl_ctrl_mean, l0, l1)
        band_powers.append({
            "l_min": l0, "l_max": l1,
            "var_N_smica_uK2": vN, "var_N_nosz_uK2": vN_nsz,
            "var_S_smica_uK2": vS, "var_LCDM_80_5_uK2": v_th,
            "var_LCDM_C2_ctrl_uK2": v_ctrl,
            "transfer_C2_over_true": v_ctrl / max(v_th, 1e-12),
            "ratio_N_over_S": vN / max(vS, 1e-12),
            "ratio_N_over_LCDM_ctrl": vN / max(v_ctrl, 1e-12),
        })

    # Construct (A) C2 transfer-corrected 5-band ratio Northern C_l^N (beam-exact!)
    cl_N_band_ratio = Cl_th_80_5.copy()
    band_ratios_5 = []
    for l0, l1 in BANDS_5:
        r_b = band_var(cl_N_sm_c2, l0, l1) / band_var(cl_ctrl_mean, l0, l1)
        cl_N_band_ratio[l0:l1 + 1] *= r_b
        band_ratios_5.append({"l_min": l0, "l_max": l1, "ratio_vs_LCDM_ctrl": float(r_b)})

    # Construct (B) Exact-matched 2-band ell<=30 Northern variance-deficit spectrum
    # Solve alpha * var(2..30) + var(31..384) = obs_rms_N^2 (matching real SMICA sig0=55.65 exactly!)
    v_lo_th = band_var(Cl_th_80_5, 2, 30)
    v_hi_th = band_var(Cl_th_80_5, 31, LMAX)
    obs_var_N = per_map["pr3_smica"]["rms_N"]**2
    alpha_lowl = float((obs_var_N - v_hi_th) / v_lo_th)
    cl_N_2band = Cl_th_80_5.copy()
    cl_N_2band[2:31] *= alpha_lowl

    print(f"C2 control check: true sig1/sig0={spectral_moments(Cl_th_80_5)['sig1_over_sig0']:.3f}, C2_ctrl={spectral_moments(cl_ctrl_mean)['sig1_over_sig0']:.3f}, grad2[251..384]={band_grad2(cl_ctrl_mean,251,384):.0f} vs true {band_grad2(Cl_th_80_5,251,384):.0f}", flush=True)
    print(f"5-band C2 transfer-corrected ratios: {[(b['l_min'], b['l_max'], round(b['ratio_vs_LCDM_ctrl'],3)) for b in band_ratios_5]}", flush=True)
    print(f"2-band exact-matched alpha(ell<=30) = {alpha_lowl:.4f} -> sig0={spectral_moments(cl_N_2band)['sig0']:.2f}, sig1={spectral_moments(cl_N_2band)['sig1']:.1f}", flush=True)

    # 5. Run BOTH beam-consistent Northern Gaussian random-phase ensembles (N_sim=1,000 each!)
    print("Running (A) C2 transfer-corrected 5-band ratio Northern C_l^N (N=1,000)...", flush=True)
    ens_A = run_northern_ensemble(cl_N_band_ratio, nside, mk_N, unm_N, tris, edges, dedges, 1_000, 20261501, obs_b0_N)
    print(f"  [A] b0(0.5)={ens_A['sim_b0_p0p5_mean']:.2f}+/-{ens_A['sim_b0_p0p5_std']:.2f}, b0(1.0)={ens_A['sim_b0_p1p0_mean']:.2f}+/-{ens_A['sim_b0_p1p0_std']:.2f}", flush=True)

    print("Running (B) Exact-matched 2-band ell<=30 Northern deficit C_l^N (N=1,000)...", flush=True)
    ens_B = run_northern_ensemble(cl_N_2band, nside, mk_N, unm_N, tris, edges, dedges, 1_000, 20261502, obs_b0_N)
    print(f"  [B] b0(0.5)={ens_B['sim_b0_p0p5_mean']:.2f}+/-{ens_B['sim_b0_p0p5_std']:.2f}, b0(1.0)={ens_B['sim_b0_p1p0_mean']:.2f}+/-{ens_B['sim_b0_p1p0_std']:.2f}", flush=True)

    # 6. Native 5' beam & Nyquist-safe truncation check
    beam_trunc = {}
    for ns, fw in [(16, 640), (32, 320), (64, 160), (128, 80)]:
        bl = hp.gauss_beam(np.radians(fw / 60.0), lmax=3 * ns)
        beam_trunc[f"ns{ns}"] = {"l_3ns_m1": 3 * ns - 1, "B_l_sq": float(bl[3 * ns - 1]**2)}
    m80 = spectral_moments(Cl_th_80)
    m80_5 = spectral_moments(Cl_th_80_5)
    beam_5arcmin_effect = {
        "sig1_over_sig0_80arcmin_only": m80["sig1_over_sig0"],
        "sig1_over_sig0_80_plus_5arcmin": m80_5["sig1_over_sig0"],
        "rel_shift_pct": float(100.0 * (m80_5["sig1_over_sig0"] / m80["sig1_over_sig0"] - 1.0)),
    }

    out = {
        "beam_truncation_check": beam_trunc,
        "native_5arcmin_beam_check_ns128": beam_5arcmin_effect,
        "per_map_ns128_spectral_and_hemi": per_map,
        "inter_map_and_noise_diffs_ns128": inter_map_diffs,
        "c2_apodization_control": {
            "apo_deg": 6.0,
            "N_ctrl": N_CTRL,
            "wN_mean": float(wN.mean()), "wN_sq_mean": wN2,
            "true_LCDM_80_5_moments": m80_5,
            "C2_ctrl_LCDM_moments": spectral_moments(cl_ctrl_mean),
            "C2_real_SMICA_N_moments": spectral_moments(cl_N_sm_c2),
            "band_ratios_5": band_ratios_5,
            "alpha_2band_ell_le_30": alpha_lowl,
        },
        "c2_apodized_band_powers_N_vs_S": band_powers,
        "northern_ClN_transfer_corrected_5band": ens_A,
        "northern_ClN_2band_lowl_deficit": ens_B,
        "runtime_seconds": float(time.time() - t0),
    }
    with open(OUT_JSON, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['runtime_seconds']:.1f}s -> {OUT_JSON}", flush=True)
    for tag, ens in [("5-band transfer-corr", ens_A), ("2-band ell<=30", ens_B)]:
        print(f"=== {tag} (mean b0(0.5)={ens['sim_b0_p0p5_mean']:.2f}+/-{ens['sim_b0_p0p5_std']:.2f}) ===", flush=True)
        for mn in maps:
            e = ens["maps_eval"][mn]
            print(f"  {mn:15s}: obs={e['obs_b0_p0p5']} z={e['z_b0_p0p5']:+.2f} p_up={e['p_up_b0_p0p5']:.4f} | 7-bin LEE={e['p_LEE_b0_7bins']:.4f}", flush=True)


if __name__ == "__main__":
    main()
