"""End-to-end reproducible experiment runner for PC-001770.

Stages:
  verify   : Exact Betti vs gudhi, exact foreground-wedge invariance,
             grid-resolution, box-size, and lightcone-node convergence tables.
  generate : Independent semi-numerical 3D EoR lightcone suites (Gen A,
             OOD Gen B1, OOD Gen B2) + phase-randomized Gaussian surrogates
             across matched SKA1-Low observing regimes (saves compact summary
             vectors only in .tmp/PC-001770/cache/).
  train    : Strictly leak-free SBI (FullCovMDN ensemble + RealNVP cross-check),
             full summary ablations, TARP/SBC calibration, paired bootstrap
             tests, training-size & ensemble convergence, fixed-f_ion subset,
             phase-randomization null test, and OOD Generator B1/B2 stress tests.
  plots    : Generate all 6 publication-quality figures in figures/.

Usage (strict single-core):
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  PYTHONPATH=submission/PC-001770/code:.tmp/PC-001770/pydeps \\
    python3 submission/PC-001770/code/run_experiments.py --stage all
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from cosmology_eor import Cosmology, EoRSimulator, sample_prior_params
from instrument_summaries import InstrumentConfig, InterferometerModel, build_feature_matrix
from plotting import (
    make_fig1_lightcone_and_wedge,
    make_fig2_targets_vs_fion,
    make_fig3_ablation_comparison,
    make_fig4_pred_vs_true,
    make_fig5_calibration,
    make_fig6_convergence_and_controls,
)
from sbi_pipeline import (
    compute_posterior_metrics,
    paired_bootstrap_delta,
    train_mdn_ensemble,
    train_realnvp_check,
)
from targets_topology import (
    TARGET_NAMES,
    compute_mask_targets,
    exact_cubical_betti_3d,
    exact_cubical_betti_3d_gudhi,
)

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "figures"
CACHE_DIR = DATA_DIR / "cache"

SUMMARY_KEYS = ["PS1D", "PS2D", "PS2Dz", "PDF", "Betti", "MF", "EDTproxy", "BandWST"]

FEATURE_SETS: Dict[str, List[str]] = {
    "PS1D": ["PS1D"],
    "PS2D": ["PS2D"],
    "PS2Dz": ["PS2Dz"],
    "PDF": ["PDF"],
    "Betti": ["Betti"],
    "MF": ["MF"],
    "EDTproxy": ["EDTproxy"],
    "BandWST": ["BandWST"],
    "PS2D+Betti": ["PS2D", "Betti"],
    "PS2D+MF": ["PS2D", "MF"],
    "PS2D+EDTproxy": ["PS2D", "EDTproxy"],
    "PS2D+BandWST": ["PS2D", "BandWST"],
    "MNG_only": ["PDF", "Betti", "MF", "EDTproxy", "BandWST"],
    "PS2D+MNG": ["PS2D", "PDF", "Betti", "MF", "EDTproxy", "BandWST"],
}


def ensure_dirs() -> None:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    CACHE_DIR.mkdir(parents=True, exist_ok=True)


def run_verify() -> dict:
    """Verify exact homology, foreground invariance, noise specs, and numerical convergence."""
    print("=== STAGE: verify ===", flush=True)
    cosmo = Cosmology()
    out: Dict[str, object] = {
        "cosmology_z7p5": {
            "D_c_cMpc": round(cosmo.comoving_distance(7.5), 3),
            "H_km_s_Mpc": round(cosmo.H(7.5), 3),
            "D_growth": round(cosmo.growth_factor(7.5), 5),
            "f_growth": round(cosmo.growth_rate(7.5), 5),
            "T0_mK": round(cosmo.t0_21cm_mK(7.5), 3),
            "m_horizon": round(cosmo.horizon_wedge_slope(7.5, 1.0), 4),
            "m_fov_sin0p2": round(cosmo.horizon_wedge_slope(7.5, 0.2), 4),
        }
    }

    # 1) Exact cubical Betti verification vs gudhi
    shapes = {}
    m = np.zeros((7, 7, 7), dtype=bool); m[2:5, 2:5, 2:5] = True
    shapes["solid_cube"] = (m, (1, 0, 0))
    m = np.zeros((7, 7, 7), dtype=bool); m[1:6, 1:6, 1:6] = True; m[2:5, 2:5, 2:5] = False
    shapes["hollow_shell"] = (m, (1, 0, 1))
    m = np.zeros((7, 7, 7), dtype=bool); m[1:6, 1:6, 3] = True; m[2:5, 2:5, 3] = False
    shapes["single_torus"] = (m, (1, 1, 0))
    m = np.zeros((9, 7, 5), dtype=bool); m[1:8, 1:6, 2] = True; m[2:4, 2:5, 2] = False; m[5:7, 2:5, 2] = False
    shapes["figure_eight"] = (m, (1, 2, 0))

    betti_checks = []
    for name, (arr, expect) in shapes.items():
        bf = exact_cubical_betti_3d(arr)
        bg = exact_cubical_betti_3d_gudhi(arr)
        assert bf[:3] == expect == bg, f"{name}: {bf} vs {bg} vs {expect}"
        betti_checks.append({"case": name, "fast": list(bf), "gudhi": list(bg), "match": True})

    rng = np.random.default_rng(42)
    for p in (0.15, 0.35, 0.50, 0.70):
        arr = rng.random((18, 18, 18)) < p
        bf = exact_cubical_betti_3d(arr)
        bg = exact_cubical_betti_3d_gudhi(arr)
        assert bf[:3] == bg, f"bernoulli p={p}: {bf} vs {bg}"
        betti_checks.append({"case": f"bernoulli_{p:.2f}", "fast": list(bf), "gudhi": list(bg), "match": True})

    sim64 = EoRSimulator(n_grid=64, box_len=192.0, z_center=7.5)
    p_mid = {"zeta": 35.0, "t_vir": 5.0e4, "r_mfp": 28.0}
    lc64 = sim64.generate_lightcone(np.random.default_rng(1001), p_mid, generator="A", n_nodes=4)
    bf_eor = exact_cubical_betti_3d(lc64["x_hii"] > 0.5)
    bg_eor = exact_cubical_betti_3d_gudhi(lc64["x_hii"] > 0.5)
    assert bf_eor[:3] == bg_eor
    betti_checks.append({"case": "eor_lightcone_64", "fast": list(bf_eor), "gudhi": list(bg_eor), "match": True})
    out["betti_verification"] = betti_checks
    print("  Betti vs gudhi: ALL PASS (0 integer error)", flush=True)

    # 2) Exact foreground-wedge invariance test + interferometer summary table
    regimes = {
        "none_1000h": InstrumentConfig(wedge_mode="none", t_int_hours=1000.0),
        "moderate_1000h": InstrumentConfig(wedge_mode="moderate", t_int_hours=1000.0),
        "horizon_1000h": InstrumentConfig(wedge_mode="horizon", t_int_hours=1000.0),
        "moderate_100h": InstrumentConfig(wedge_mode="moderate", t_int_hours=100.0),
    }
    inst_table = {}
    for rname, cfg in regimes.items():
        inst = InterferometerModel(64, 192.0, cfg)
        r1, k1 = inst.observe(lc64["t_b"], np.random.default_rng(55))
        fg = np.where(~inst.window_mask, 1.0e6 * (1.0 + 1.0j), 0.0)
        r2, k2 = inst.observe(lc64["t_b"], np.random.default_rng(55), extra_foreground_k=fg)
        s1 = inst.extract_all_summaries(r1, k1)
        s2 = inst.extract_all_summaries(r2, k2)
        md = max(float(np.max(np.abs(s1[k] - s2[k]))) for k in s1)
        assert md < 1e-10, f"Wedge leak in {rname}: {md}"
        # Wiener SNR on sample mid-EoR cube
        _, sk = InterferometerModel(64, 192.0, InstrumentConfig(wedge_mode=cfg.wedge_mode, t_int_hours=cfg.t_int_hours, noise_scale=0.0)).observe(lc64["t_b"], np.random.default_rng(1))
        sw = np.fft.irfftn(sk * inst.wiener_k, s=(64, 64, 64), axes=(0, 1, 2))
        tw = np.fft.irfftn(k1 * inst.wiener_k, s=(64, 64, 64), axes=(0, 1, 2))
        snr_w = float(sw.std() / max((tw - sw).std(), 1e-9))
        inst_table[rname] = {
            "wedge_m": round(inst.wedge_m, 4),
            "wedge_b_cmpc_inv": round(inst.wedge_b, 4),
            "surviving_mode_frac": round(inst.surviving_frac, 4),
            "sigma_perp_cmpc": round(inst.sigma_perp_cmpc, 3),
            "sigma_par_cmpc": round(inst.sigma_par_cmpc, 3),
            "noise_rms_core_mK": round(inst.noise_rms_core_mK, 2),
            "noise_rms_beam_win_mK": round(inst.noise_rms_beam_window_mK, 2),
            "wiener_snr_sample": round(snr_w, 3),
            "wedge_invariance_max_diff": md,
            "feature_dims": {k: int(len(s1[k])) for k in SUMMARY_KEYS},
        }
        print(f"  Instrument {rname}: surv={inst.surviving_frac:.3f}, N_core={inst.noise_rms_core_mK:.1f}mK, SNR_W={snr_w:.2f}, max_diff={md:.1e}", flush=True)
    out["instruments"] = inst_table

    # 3) Grid-resolution convergence at fixed physical L=192 cMpc (same downsampled large-scale modes via fixed seed)
    # Note: compare physical smoothed mask (Gaussian R_phys=3.0 cMpc) AND raw voxel mask across N = 32, 48, 64, 96, 128!
    from scipy.ndimage import gaussian_filter

    grid_conv = []
    # Draw one high-res 128^3 Gaussian delta_k0 and restrict modes to match lower N fairly
    sim128 = EoRSimulator(n_grid=128, box_len=192.0, z_center=7.5)
    # Generate low-frequency shared white field by upsampling/restricting in Fourier space
    dk_full_128 = sim128._sample_gaussian_field_k(np.random.default_rng(202601))
    for n_g in (32, 48, 64, 96, 128):
        sim_g = EoRSimulator(n_grid=n_g, box_len=192.0, z_center=7.5)
        # Extract shared Fourier modes from dk_full_128 so it is the SAME cosmic structure!
        dk_g = np.zeros((n_g, n_g, n_g // 2 + 1), dtype=np.complex128)
        nh = n_g // 2
        if n_g == 128:
            dk_g[:] = dk_full_128
        else:
            scale = (n_g / 128.0) ** 3
            dk_g[:nh, :nh, :nh + 1] = dk_full_128[:nh, :nh, :nh + 1] * scale
            dk_g[-nh:, :nh, :nh + 1] = dk_full_128[-nh:, :nh, :nh + 1] * scale
            dk_g[:nh, -nh:, :nh + 1] = dk_full_128[:nh, -nh:, :nh + 1] * scale
            dk_g[-nh:, -nh:, :nh + 1] = dk_full_128[-nh:, -nh:, :nh + 1] * scale
        # Generate coeval-centered ionization & brightness using shared IC
        rho_g, dvdz_g = sim_g._zeldovich_density_and_dvdz(dk_g, 7.5)
        xh_g = sim_g._excursion_set_coeval(dk_g, 7.5, zeta=p_mid["zeta"], t_vir_k=p_mid["t_vir"], r_mfp=p_mid["r_mfp"])
        tg_raw = compute_mask_targets(xh_g, sim_g.dx)
        xh_sm = gaussian_filter(xh_g, sigma=3.0 / sim_g.dx, mode="wrap")
        tg_sm = compute_mask_targets(xh_sm, sim_g.dx)
        row = {
            "n_grid": n_g,
            "dx_cmpc": round(sim_g.dx, 3),
            "raw_f_ion": round(tg_raw["f_ion"], 4),
            "raw_edt_mean": round(tg_raw["edt_mean"], 3),
            "raw_edt_q90": round(tg_raw["edt_q90"], 3),
            "raw_b0_dens": round(tg_raw["b0_dens"], 2),
            "raw_b1_dens": round(tg_raw["b1_dens"], 2),
            "sm3_f_ion": round(tg_sm["f_ion"], 4),
            "sm3_edt_mean": round(tg_sm["edt_mean"], 3),
            "sm3_edt_q90": round(tg_sm["edt_q90"], 3),
            "sm3_b0_dens": round(tg_sm["b0_dens"], 2),
            "sm3_b1_dens": round(tg_sm["b1_dens"], 2),
        }
        grid_conv.append(row)
        print(f"  Grid N={n_g:3d} (dx={sim_g.dx:.2f}): raw f={row['raw_f_ion']:.3f} edt={row['raw_edt_mean']:.2f} b0={row['raw_b0_dens']:.1f} b1={row['raw_b1_dens']:.1f} | sm3 edt={row['sm3_edt_mean']:.2f} b0={row['sm3_b0_dens']:.1f} b1={row['sm3_b1_dens']:.1f}", flush=True)
    out["grid_convergence"] = grid_conv

    # 4) Box-size convergence at fixed resolution dx = 3.0 cMpc (4 independent seeds averaged)
    box_conv = []
    for n_g in (48, 64, 80, 96):
        L = 3.0 * n_g
        sim_b = EoRSimulator(n_grid=n_g, box_len=L, z_center=7.5)
        vals = []
        for s_idx in range(4):
            lc_b = sim_b.generate_lightcone(np.random.default_rng(7000 + s_idx), p_mid, generator="A", n_nodes=4)
            tg_b = compute_mask_targets(lc_b["x_hii"], sim_b.dx)
            vals.append([tg_b["f_ion"], tg_b["edt_mean"], tg_b["edt_q90"], tg_b["b0_dens"], tg_b["b1_dens"]])
        arr_v = np.mean(vals, axis=0)
        std_v = np.std(vals, axis=0)
        row = {
            "box_len_cmpc": L,
            "n_grid": n_g,
            "f_ion_mean": round(float(arr_v[0]), 4),
            "edt_mean": round(float(arr_v[1]), 3),
            "edt_mean_se": round(float(std_v[1] / 2.0), 3),
            "edt_q90": round(float(arr_v[2]), 3),
            "b0_dens": round(float(arr_v[3]), 2),
            "b1_dens": round(float(arr_v[4]), 2),
        }
        box_conv.append(row)
        print(f"  Box L={L:.0f} (N={n_g}): f={row['f_ion_mean']:.3f} edt={row['edt_mean']:.2f}+-{row['edt_mean_se']:.2f} q90={row['edt_q90']:.2f} b0={row['b0_dens']:.1f} b1={row['b1_dens']:.1f}", flush=True)
    out["box_convergence"] = box_conv

    # 5) Lightcone redshift-node convergence
    node_conv = []
    for nn in (3, 4, 5, 7):
        lc_n = sim64.generate_lightcone(np.random.default_rng(1001), p_mid, generator="A", n_nodes=nn)
        tg_n = compute_mask_targets(lc_n["x_hii"], sim64.dx)
        node_conv.append({
            "n_nodes": nn,
            "f_ion": round(tg_n["f_ion"], 4),
            "edt_mean": round(tg_n["edt_mean"], 3),
            "edt_q90": round(tg_n["edt_q90"], 3),
            "b0": tg_n["beta0"],
            "b1": tg_n["beta1"],
        })
    out["node_convergence"] = node_conv

    (DATA_DIR / "verification_checks.json").write_text(json.dumps(out, indent=2))
    return out


def _generate_split(
    sim: EoRSimulator,
    inst_dict: Dict[str, InterferometerModel],
    n_accept: int,
    generator: str,
    seed: int,
    also_surrogate_regimes: List[str] | None = None,
    label: str = "A",
) -> Dict[str, object]:
    from scipy.ndimage import gaussian_filter

    rng_param = np.random.default_rng(seed)
    rng_ic = np.random.default_rng(seed + 100000)
    rng_noise = np.random.default_rng(seed + 200000)
    rng_sur = np.random.default_rng(seed + 300000)

    ys: List[np.ndarray] = []
    ys_sm3: List[np.ndarray] = []
    f_ions: List[float] = []
    f_ions_sm3: List[float] = []
    xh_means: List[float] = []
    params_list: List[List[float]] = []
    edt_hists: List[np.ndarray] = []
    summs: Dict[str, Dict[str, List[np.ndarray]]] = {
        r: {k: [] for k in SUMMARY_KEYS} for r in inst_dict
    }
    sur_summs: Dict[str, Dict[str, List[np.ndarray]]] = {
        r: {k: [] for k in SUMMARY_KEYS} for r in (also_surrogate_regimes or [])
    }

    tries = 0
    t0 = time.time()
    while len(ys) < n_accept:
        tries += 1
        p = sample_prior_params(rng_param, generator)
        if generator == "A":
            # Sample IC once; reject out-of-range ionization fraction at z_center before 3-node Zel'dovich
            dk0 = sim._sample_gaussian_field_k(rng_ic)
            xh_mid = sim._excursion_set_coeval(dk0, sim.z_center, zeta=p["zeta"], t_vir_k=p["t_vir"], r_mfp=p["r_mfp"])
            f_mid = float((xh_mid > 0.5).mean())
            if not (0.06 <= f_mid <= 0.94):
                continue
            lc = sim.generate_lightcone(rng_ic, p, generator=generator, n_nodes=3, delta_k0_precomputed=dk0)
        else:
            lc = sim.generate_lightcone(rng_ic, p, generator=generator, n_nodes=3)
        tg = compute_mask_targets(lc["x_hii"], sim.dx)
        if not (0.10 <= tg["f_ion"] <= 0.90):
            continue

        xh_sm = gaussian_filter(lc["x_hii"], sigma=3.0 / sim.dx, mode="wrap")
        tg_sm = compute_mask_targets(xh_sm, sim.dx)
        ys.append(tg["vector"])
        ys_sm3.append(tg_sm["vector"])
        f_ions.append(tg["f_ion"])
        f_ions_sm3.append(tg_sm["f_ion"])
        xh_means.append(tg["x_hii_mean"])
        edt_hists.append(tg["edt_hist"])
        if generator in ("A", "B1"):
            params_list.append([p["zeta"], p["t_vir"], p["r_mfp"]])
        else:
            params_list.append([p["zeta_eff"], p["alpha_r"], p["r_max"], p["bias"]])

        tb = lc["t_b"]
        for rname, inst in inst_dict.items():
            obs_r, obs_k = inst.observe(tb, rng_noise)
            feats = inst.extract_all_summaries(obs_r, obs_k)
            for k in SUMMARY_KEYS:
                summs[rname][k].append(feats[k])
            if rname in sur_summs:
                sur_w = rng_sur.standard_normal(tb.shape).astype(np.float32)
                sw_k = np.fft.rfftn(sur_w)
                ph = sw_k / np.maximum(np.abs(sw_k), 1e-12)
                sur_k = np.where(inst.window_mask, np.abs(obs_k) * ph, np.complex64(0.0)).astype(np.complex64)
                sur_r = np.fft.irfftn(sur_k, s=tb.shape, axes=(0, 1, 2)).astype(np.float32)
                sfeats = inst.extract_all_summaries(sur_r, sur_k)
                for k in SUMMARY_KEYS:
                    sur_summs[rname][k].append(sfeats[k])

        if len(ys) % 50 == 0 or len(ys) == n_accept:
            dt = time.time() - t0
            print(f"  [{label}] {len(ys)}/{n_accept} (tries={tries}, acc={len(ys)/tries:.2f}) in {dt:.1f}s ({dt/len(ys):.2f}s/lc)", flush=True)

    pack: Dict[str, object] = {
        "Y": np.array(ys, dtype=np.float64),
        "Y_sm3": np.array(ys_sm3, dtype=np.float64),
        "f_ion": np.array(f_ions, dtype=np.float64),
        "f_ion_sm3": np.array(f_ions_sm3, dtype=np.float64),
        "x_hii_mean": np.array(xh_means, dtype=np.float64),
        "params": np.array(params_list, dtype=np.float64),
        "edt_hist": np.array(edt_hists, dtype=np.float64),
        "tries": tries,
        "accept_rate": len(ys) / max(1, tries),
        "summaries": {r: {k: np.array(summs[r][k], dtype=np.float32) for k in SUMMARY_KEYS} for r in inst_dict},
        "surrogates": {r: {k: np.array(sur_summs[r][k], dtype=np.float32) for k in SUMMARY_KEYS} for r in sur_summs},
    }
    return pack


def _save_pack(path: Path, pack: Dict[str, object]) -> None:
    arrs: Dict[str, np.ndarray] = {
        "Y": pack["Y"],
        "Y_sm3": pack["Y_sm3"],
        "f_ion": pack["f_ion"],
        "f_ion_sm3": pack["f_ion_sm3"],
        "x_hii_mean": pack["x_hii_mean"],
        "params": pack["params"],
        "edt_hist": pack["edt_hist"],
        "meta": np.array([pack["tries"], pack["accept_rate"]], dtype=np.float64),
    }
    for r, d in pack["summaries"].items():
        for k, v in d.items():
            arrs[f"s__{r}__{k}"] = v
    for r, d in pack["surrogates"].items():
        for k, v in d.items():
            arrs[f"sur__{r}__{k}"] = v
    np.savez_compressed(path, **arrs)


def _load_pack(path: Path) -> Dict[str, object]:
    z = np.load(path)
    summaries: Dict[str, Dict[str, np.ndarray]] = {}
    surrogates: Dict[str, Dict[str, np.ndarray]] = {}
    for key in z.files:
        if key.startswith("s__"):
            _, r, k = key.split("__")
            summaries.setdefault(r, {})[k] = z[key]
        elif key.startswith("sur__"):
            _, r, k = key.split("__")
            surrogates.setdefault(r, {})[k] = z[key]
    return {
        "Y": z["Y"],
        "Y_sm3": z["Y_sm3"],
        "f_ion": z["f_ion"],
        "f_ion_sm3": z["f_ion_sm3"],
        "x_hii_mean": z["x_hii_mean"],
        "params": z["params"],
        "edt_hist": z["edt_hist"],
        "tries": int(z["meta"][0]),
        "accept_rate": float(z["meta"][1]),
        "summaries": summaries,
        "surrogates": surrogates,
    }


def run_generate(n_train: int = 720, n_val: int = 150, n_test: int = 250, n_ood: int = 160) -> None:
    print(f"=== STAGE: generate (A={n_train}+{n_val}+{n_test}, B1={n_ood}, B2={n_ood}) ===", flush=True)
    sim = EoRSimulator(n_grid=64, box_len=192.0, z_center=7.5)
    inst_primary = {
        "moderate_1000h": InterferometerModel(64, 192.0, InstrumentConfig(wedge_mode="moderate", t_int_hours=1000.0)),
        "horizon_1000h": InterferometerModel(64, 192.0, InstrumentConfig(wedge_mode="horizon", t_int_hours=1000.0)),
        "moderate_100h": InterferometerModel(64, 192.0, InstrumentConfig(wedge_mode="moderate", t_int_hours=100.0)),
        "none_1000h": InterferometerModel(64, 192.0, InstrumentConfig(wedge_mode="none", t_int_hours=1000.0)),
    }
    inst_ood = {
        "moderate_1000h": inst_primary["moderate_1000h"],
        "horizon_1000h": inst_primary["horizon_1000h"],
    }

    # Primary Gen A splits (strictly disjoint seeds! All 4 regimes on identical lightcones!)
    jobs = [
        ("genA_train.npz", inst_primary, n_train, "A", 10001, ["moderate_1000h"], "A_train"),
        ("genA_val.npz", inst_primary, n_val, "A", 20001, ["moderate_1000h"], "A_val"),
        ("genA_test.npz", inst_primary, n_test, "A", 30001, ["moderate_1000h"], "A_test"),
        ("genB1_ood.npz", inst_ood, n_ood, "B1", 40001, None, "B1_ood"),
        ("genB2_ood.npz", inst_ood, n_ood, "B2", 50001, None, "B2_ood"),
    ]
    for fname, idict, n_acc, gen, sd, sur_r, lbl in jobs:
        out_p = CACHE_DIR / fname
        if out_p.exists():
            print(f"  [{lbl}] skipping existing {out_p.name}", flush=True)
            continue
        pack = _generate_split(sim, idict, n_acc, gen, seed=sd, also_surrogate_regimes=sur_r, label=lbl)
        _save_pack(out_p, pack)

    print("  Saved all cached summary packs to", CACHE_DIR, flush=True)


def _compact_metrics(m: dict) -> dict:
    drop = {"pred_mean", "pred_sig68", "per_sample_nll"}
    return {k: v for k, v in m.items() if k not in drop}


def run_train() -> dict:
    print("=== STAGE: train ===", flush=True)
    p_tr = _load_pack(CACHE_DIR / "genA_train.npz")
    p_va = _load_pack(CACHE_DIR / "genA_val.npz")
    p_te = _load_pack(CACHE_DIR / "genA_test.npz")
    p_b1 = _load_pack(CACHE_DIR / "genB1_ood.npz")
    p_b2 = _load_pack(CACHE_DIR / "genB2_ood.npz")

    Y_tr, Y_va, Y_te = p_tr["Y"], p_va["Y"], p_te["Y"]
    Y_b1, Y_b2 = p_b1["Y"], p_b2["Y"]

    # Record dataset summary statistics
    ds_stats = {
        "n_train": int(len(Y_tr)),
        "n_val": int(len(Y_va)),
        "n_test": int(len(Y_te)),
        "n_ood_B1": int(len(Y_b1)),
        "n_ood_B2": int(len(Y_b2)),
        "accept_rate_A_train": round(p_tr["accept_rate"], 4),
        "accept_rate_B1": round(p_b1["accept_rate"], 4),
        "accept_rate_B2": round(p_b2["accept_rate"], 4),
        "target_names": TARGET_NAMES,
        "A_test_target_mean": [round(float(x), 4) for x in Y_te.mean(axis=0)],
        "A_test_target_std": [round(float(x), 4) for x in Y_te.std(axis=0)],
        "A_test_fion_range": [round(float(p_te["f_ion"].min()), 4), round(float(p_te["f_ion"].max()), 4)],
        "B1_fion_range": [round(float(p_b1["f_ion"].min()), 4), round(float(p_b1["f_ion"].max()), 4)],
        "B2_fion_range": [round(float(p_b2["f_ion"].min()), 4), round(float(p_b2["f_ion"].max()), 4)],
    }

    regimes = ["moderate_1000h", "horizon_1000h", "moderate_100h"]
    full_results: Dict[str, Dict[str, dict]] = {}
    paired_tests: Dict[str, dict] = {}
    mid_eor_mask = (p_te["f_ion"] >= 0.30) & (p_te["f_ion"] <= 0.70)
    ds_stats["n_test_mid_eor"] = int(mid_eor_mask.sum())

    # Cache raw prediction arrays for fig4
    fig4_cache = {}

    for reg in regimes:
        print(f"\n--- Regime: {reg} ---", flush=True)
        full_results[reg] = {}
        extra_map = {}
        if reg in p_b1["summaries"]:
            extra_map["B1_ood"] = (p_b1["summaries"][reg], Y_b1)
            extra_map["B2_ood"] = (p_b2["summaries"][reg], Y_b2)
        if reg in p_te["surrogates"]:
            extra_map["surrogate_test"] = (p_te["surrogates"][reg], Y_te)

        raw_nll_map = {}
        raw_sqerr_map = {}

        for fname, keys in FEATURE_SETS.items():
            X_tr = build_feature_matrix(p_tr["summaries"][reg], keys)
            X_va = build_feature_matrix(p_va["summaries"][reg], keys)
            X_te = build_feature_matrix(p_te["summaries"][reg], keys)
            ex_built = {ek: (build_feature_matrix(es, keys), ey) for ek, (es, ey) in extra_map.items()}
            res = train_mdn_ensemble(
                X_tr, Y_tr, X_va, Y_va, X_te, Y_te,
                n_ens=5, hidden=128, n_comp=6, dropout=0.22,
                weight_decay=2e-3, lr=2e-3, batch_size=64,
                max_epochs=180, patience=24, pca_var=0.998, max_pca=48,
                seed0=100, extra_eval=ex_built,
            )
            tr_m = res["test_raw"]
            tc_m = res["test_tcal"]
            raw_nll_map[fname] = tr_m["per_sample_nll"]
            y_sd = np.maximum(Y_te.std(axis=0), 1e-8)
            raw_sqerr_map[fname] = np.mean(((tr_m["pred_mean"] - Y_te) / y_sd) ** 2, axis=1)

            # Fixed-f_ion mid-EoR subset accuracy (check degeneracy breaking!)
            mid_err = tr_m["pred_mean"][mid_eor_mask] - Y_te[mid_eor_mask]
            mid_std = np.maximum(Y_te[mid_eor_mask].std(axis=0), 1e-8)
            mid_nrmse = np.sqrt(np.mean(mid_err ** 2, axis=0)) / mid_std

            compact = {
                "n_feat_in": res["n_feat_in"],
                "n_feat_pca": res["n_feat_pca"],
                "val_temp": round(res["val_temp"], 4),
                "test_raw": _compact_metrics(tr_m),
                "test_tcal": _compact_metrics(tc_m),
                "mid_eor_nrmse": [round(float(x), 4) for x in mid_nrmse],
                "mid_eor_mean_nrmse": round(float(np.mean(mid_nrmse)), 4),
                "extra": {ek: _compact_metrics(ev) for ek, ev in res["extra"].items()},
            }
            full_results[reg][fname] = compact
            print(f"  {fname:14s} (d={res['n_feat_in']:3d}->{res['n_feat_pca']:2d}): nRMSE={tr_m['mean_nrmse']:.3f} R2={tr_m['mean_r2']:.3f} NLL={tr_m['nll_phys']:.2f} TARP_C={tr_m['tarp_c']:.3f} mid={compact['mid_eor_mean_nrmse']:.3f}", flush=True)

            if reg == "moderate_1000h" and fname in ("PS2D", "PS2D+MNG"):
                fig4_cache[fname] = tr_m

        # Paired bootstrap significance tests: PS2D+MNG vs PS2D and vs PS2Dz
        paired_tests[reg] = {
            "MNG_vs_PS2D_dNLL": paired_bootstrap_delta(raw_nll_map["PS2D+MNG"], raw_nll_map["PS2D"]),
            "MNG_vs_PS2Dz_dNLL": paired_bootstrap_delta(raw_nll_map["PS2D+MNG"], raw_nll_map["PS2Dz"]),
            "MNG_vs_PS2D_dnMSE": paired_bootstrap_delta(raw_sqerr_map["PS2D+MNG"], raw_sqerr_map["PS2D"]),
            "MNG_vs_PS2Dz_dnMSE": paired_bootstrap_delta(raw_sqerr_map["PS2D+MNG"], raw_sqerr_map["PS2Dz"]),
            "Betti_vs_PS2D_dNLL": paired_bootstrap_delta(raw_nll_map["PS2D+Betti"], raw_nll_map["PS2D"]),
        }

    # No-wedge (1000h) scaling diagnostic (same exact lightcones as primary regimes!)
    print("\n--- Regime: none_1000h ---", flush=True)
    full_results["none_1000h"] = {}
    for fname in ("PS1D", "PS2D", "PS2Dz", "Betti", "EDTproxy", "BandWST", "PS2D+MNG"):
        keys = FEATURE_SETS[fname]
        res = train_mdn_ensemble(
            build_feature_matrix(p_tr["summaries"]["none_1000h"], keys), Y_tr,
            build_feature_matrix(p_va["summaries"]["none_1000h"], keys), Y_va,
            build_feature_matrix(p_te["summaries"]["none_1000h"], keys), Y_te,
            n_ens=5, hidden=128, n_comp=6, dropout=0.22,
            weight_decay=2e-3, lr=2e-3, batch_size=64,
            max_epochs=180, patience=24, pca_var=0.998, max_pca=48, seed0=100,
        )
        full_results["none_1000h"][fname] = {
            "n_feat_in": res["n_feat_in"],
            "n_feat_pca": res["n_feat_pca"],
            "test_raw": _compact_metrics(res["test_raw"]),
            "test_tcal": _compact_metrics(res["test_tcal"]),
        }
        tr_m = res["test_raw"]
        print(f"  {fname:14s}: nRMSE={tr_m['mean_nrmse']:.3f} R2={tr_m['mean_r2']:.3f} NLL={tr_m['nll_phys']:.2f} TARP_C={tr_m['tarp_c']:.3f}", flush=True)

    # Phase-randomized Gaussian surrogate null test (TRAINED directly on surrogates!)
    print("\n--- Control: Trained on Phase-Randomized Gaussian Surrogates (moderate_1000h) ---", flush=True)
    sur_trained = {}
    for fname in ("PS2D", "PS2D+MNG"):
        keys = FEATURE_SETS[fname]
        res = train_mdn_ensemble(
            build_feature_matrix(p_tr["surrogates"]["moderate_1000h"], keys), Y_tr,
            build_feature_matrix(p_va["surrogates"]["moderate_1000h"], keys), Y_va,
            build_feature_matrix(p_te["surrogates"]["moderate_1000h"], keys), Y_te,
            n_ens=5, hidden=128, n_comp=6, dropout=0.22,
            weight_decay=2e-3, lr=2e-3, batch_size=64,
            max_epochs=180, patience=24, pca_var=0.998, max_pca=48, seed0=300,
        )
        sur_trained[fname] = _compact_metrics(res["test_raw"])
        print(f"  SUR {fname:10s}: nRMSE={res['test_raw']['mean_nrmse']:.3f} NLL={res['test_raw']['nll_phys']:.2f} TARP_C={res['test_raw']['tarp_c']:.3f}", flush=True)

    # Single-target global f_ion comparison (direct bridge to Cerardi et al. 2026)
    print("\n--- 1D Diagnostic: global f_ion (moderate_1000h & horizon_1000h) ---", flush=True)
    fion_diag = {}
    for reg in ("moderate_1000h", "horizon_1000h"):
        fion_diag[reg] = {}
        for fname in ("PS2D", "Betti", "PS2D+MNG"):
            keys = FEATURE_SETS[fname]
            res = train_mdn_ensemble(
                build_feature_matrix(p_tr["summaries"][reg], keys), p_tr["f_ion"][:, None],
                build_feature_matrix(p_va["summaries"][reg], keys), p_va["f_ion"][:, None],
                build_feature_matrix(p_te["summaries"][reg], keys), p_te["f_ion"][:, None],
                n_ens=5, hidden=96, n_comp=4, dropout=0.20,
                weight_decay=2e-3, lr=2e-3, batch_size=64,
                max_epochs=160, patience=20, pca_var=0.998, max_pca=48, seed0=400,
            )
            fion_diag[reg][fname] = _compact_metrics(res["test_raw"])
            print(f"  f_ion {reg} {fname:10s}: RMSE={res['test_raw']['rmse'][0]:.4f} sig68={res['test_raw']['mean_sig68'][0]:.4f} cov68={res['test_raw']['coverage']['0.68'][0]:.3f}", flush=True)

    # Resolution-converged R_s=3.0 cMpc smoothed mask targets check (moderate_1000h & horizon_1000h)
    print("\n--- Smoothed-mask (R_s=3.0 cMpc) target check ---", flush=True)
    sm3_check = {}
    for reg in ("moderate_1000h", "horizon_1000h"):
        sm3_check[reg] = {}
        for fname in ("PS2D", "PS2Dz", "Betti", "EDTproxy", "BandWST", "PS2D+MNG"):
            keys = FEATURE_SETS[fname]
            res = train_mdn_ensemble(
                build_feature_matrix(p_tr["summaries"][reg], keys), p_tr["Y_sm3"],
                build_feature_matrix(p_va["summaries"][reg], keys), p_va["Y_sm3"],
                build_feature_matrix(p_te["summaries"][reg], keys), p_te["Y_sm3"],
                n_ens=5, hidden=128, n_comp=6, dropout=0.22,
                weight_decay=2e-3, lr=2e-3, batch_size=64,
                max_epochs=180, patience=24, pca_var=0.998, max_pca=48, seed0=450,
            )
            sm3_check[reg][fname] = _compact_metrics(res["test_raw"])
            print(f"  sm3 {reg} {fname:10s}: nRMSE={res['test_raw']['mean_nrmse']:.3f} R2={res['test_raw']['mean_r2']:.3f} NLL={res['test_raw']['nll_phys']:.2f} TARP_C={res['test_raw']['tarp_c']:.3f}", flush=True)

    # Architecture cross-check: Conditional RealNVP normalizing flow on moderate_1000h
    print("\n--- Architecture cross-check: RealNVP Flow (moderate_1000h) ---", flush=True)
    flow_check = {}
    for fname in ("PS2D", "PS2D+MNG"):
        keys = FEATURE_SETS[fname]
        fm = train_realnvp_check(
            build_feature_matrix(p_tr["summaries"]["moderate_1000h"], keys), Y_tr,
            build_feature_matrix(p_va["summaries"]["moderate_1000h"], keys), Y_va,
            build_feature_matrix(p_te["summaries"]["moderate_1000h"], keys), Y_te,
            n_ens=3, hidden=96, n_layers=6, dropout=0.15, weight_decay=1e-3, seed0=500,
        )
        flow_check[fname] = _compact_metrics(fm)
        print(f"  RealNVP {fname:10s}: nRMSE={fm['mean_nrmse']:.3f} R2={fm['mean_r2']:.3f} NLL={fm['nll_phys']:.2f} TARP_C={fm['tarp_c']:.3f}", flush=True)

    # Training-set size convergence (moderate_1000h)
    print("\n--- Convergence: training set size N_train ---", flush=True)
    conv_train = []
    n_list = [n for n in (180, 360, 540, 720, len(Y_tr)) if n <= len(Y_tr)]
    n_list = sorted(set(n_list))
    for nt in n_list:
        row = {"n_train": int(nt)}
        for tag, fname in (("PS2D", "PS2D"), ("MNG", "PS2D+MNG")):
            keys = FEATURE_SETS[fname]
            res = train_mdn_ensemble(
                build_feature_matrix(p_tr["summaries"]["moderate_1000h"], keys)[:nt], Y_tr[:nt],
                build_feature_matrix(p_va["summaries"]["moderate_1000h"], keys), Y_va,
                build_feature_matrix(p_te["summaries"]["moderate_1000h"], keys), Y_te,
                n_ens=5, hidden=128, n_comp=6, dropout=0.22,
                weight_decay=2e-3, lr=2e-3, batch_size=64,
                max_epochs=180, patience=24, pca_var=0.998, max_pca=48, seed0=700,
            )
            row[f"{tag}_nrmse"] = round(res["test_raw"]["mean_nrmse"], 4)
            row[f"{tag}_nll"] = round(res["test_raw"]["nll_phys"], 4)
            row[f"{tag}_tarp_c"] = round(res["test_raw"]["tarp_c"], 4)
        conv_train.append(row)
        print(f"  N_train={nt:4d}: PS2D nRMSE={row['PS2D_nrmse']:.3f} NLL={row['PS2D_nll']:.2f} | PS2D+MNG nRMSE={row['MNG_nrmse']:.3f} NLL={row['MNG_nll']:.2f}", flush=True)

    # Ensemble-size stability (moderate_1000h, PS2D+MNG)
    print("\n--- Convergence: ensemble size E ---", flush=True)
    conv_ens = []
    keys = FEATURE_SETS["PS2D+MNG"]
    X_tr_m = build_feature_matrix(p_tr["summaries"]["moderate_1000h"], keys)
    X_va_m = build_feature_matrix(p_va["summaries"]["moderate_1000h"], keys)
    X_te_m = build_feature_matrix(p_te["summaries"]["moderate_1000h"], keys)
    for ne in (1, 3, 5, 7):
        res = train_mdn_ensemble(
            X_tr_m, Y_tr, X_va_m, Y_va, X_te_m, Y_te,
            n_ens=ne, hidden=128, n_comp=6, dropout=0.22,
            weight_decay=2e-3, lr=2e-3, batch_size=64,
            max_epochs=180, patience=24, pca_var=0.998, max_pca=48, seed0=900,
        )
        conv_ens.append({
            "n_ens": ne,
            "nrmse": round(res["test_raw"]["mean_nrmse"], 4),
            "nll_phys": round(res["test_raw"]["nll_phys"], 4),
            "tarp_c": round(res["test_raw"]["tarp_c"], 4),
        })
        print(f"  E={ne}: nRMSE={conv_ens[-1]['nrmse']:.3f} NLL={conv_ens[-1]['nll_phys']:.2f} TARP_C={conv_ens[-1]['tarp_c']:.3f}", flush=True)

    bundle = {
        "dataset_stats": ds_stats,
        "results_by_regime": full_results,
        "paired_bootstrap": paired_tests,
        "surrogate_trained": sur_trained,
        "fion_1d_diag": fion_diag,
        "sm3_mask_check": sm3_check,
        "realnvp_check": flow_check,
        "conv_train_size": conv_train,
        "conv_ensemble": conv_ens,
    }
    (DATA_DIR / "sbi_results.json").write_text(json.dumps(bundle, indent=2))

    # Compact CSV summary table for moderate_1000h and horizon_1000h
    csv_path = DATA_DIR / "ablation_table.csv"
    with csv_path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["regime", "summary", "n_feat_in", "n_feat_pca", "mean_nrmse", "mean_r2", "nll_phys", "tarp_c", "fom_log10", "mid_eor_mean_nrmse"] + [f"rmse_{t}" for t in TARGET_NAMES] + [f"cov68_{t}" for t in TARGET_NAMES])
        for reg, d in full_results.items():
            for fname, r in d.items():
                tm = r["test_raw"]
                w.writerow([
                    reg, fname, r["n_feat_in"], r["n_feat_pca"],
                    round(tm["mean_nrmse"], 4), round(tm["mean_r2"], 4),
                    round(tm["nll_phys"], 4), round(tm["tarp_c"], 4),
                    round(tm["fom_log10"], 4), r.get("mid_eor_mean_nrmse", ""),
                    *[round(v, 4) for v in tm["rmse"]],
                    *[round(v, 4) for v in tm["coverage"]["0.68"]],
                ])

    # Save compact predictions npz for figure 4
    np.savez_compressed(
        CACHE_DIR / "fig4_preds.npz",
        Y_te=Y_te,
        ps_mean=fig4_cache["PS2D"]["pred_mean"],
        ps_sig68=fig4_cache["PS2D"]["pred_sig68"],
        ng_mean=fig4_cache["PS2D+MNG"]["pred_mean"],
        ng_sig68=fig4_cache["PS2D+MNG"]["pred_sig68"],
    )
    return bundle


def run_plots() -> None:
    print("=== STAGE: plots ===", flush=True)
    bundle = json.loads((DATA_DIR / "sbi_results.json").read_text())
    cdir = CACHE_DIR if (CACHE_DIR / "genA_test.npz").exists() else (DATA_DIR / "cache")
    p_te = _load_pack(cdir / "genA_test.npz")
    p_b1 = _load_pack(cdir / "genB1_ood.npz")
    p_b2 = _load_pack(cdir / "genB2_ood.npz")
    fp_path = (DATA_DIR / "fig4_preds.npz") if (DATA_DIR / "fig4_preds.npz").exists() else (CACHE_DIR / "fig4_preds.npz")
    fp = np.load(fp_path)

    make_fig1_lightcone_and_wedge(FIG_DIR / "fig1_lightcone_and_wedge.png")
    make_fig2_targets_vs_fion(
        {"A": p_te, "B1": p_b1, "B2": p_b2},
        FIG_DIR / "fig2_targets_vs_fion.png",
    )
    c4_path = DATA_DIR / "sbi_core4.json"
    c4 = json.loads(c4_path.read_text()) if c4_path.exists() else None
    make_fig3_ablation_comparison(bundle["results_by_regime"], FIG_DIR / "fig3_ablation_comparison.png", core4_by_regime=(c4["results_by_regime"] if c4 else None))

    ps_ref_key = "PS_all" if "PS_all" in bundle["results_by_regime"]["moderate_1000h"] else "PS2D"
    ng_cmp_key = "PS_all+MNG" if "PS_all+MNG" in bundle["results_by_regime"]["moderate_1000h"] else "PS2D+MNG"
    ps_m = dict(bundle["results_by_regime"]["moderate_1000h"][ps_ref_key]["test_raw"])
    ng_m = dict(bundle["results_by_regime"]["moderate_1000h"][ng_cmp_key]["test_raw"])
    ps_m["pred_mean"] = fp["ps_mean"]
    ps_m["pred_sig68"] = fp["ps_sig68"]
    ng_m["pred_mean"] = fp["ng_mean"]
    ng_m["pred_sig68"] = fp["ng_sig68"]
    make_fig4_pred_vs_true(
        fp["Y_te"], ps_m, ng_m, "moderate wedge, 1000 h", FIG_DIR / "fig4_pred_vs_true.png",
        ps_label=ps_ref_key, ng_label=ng_cmp_key,
    )
    if c4 is not None:
        c4_src = c4["logwarp_4d"]["results_by_regime"] if "logwarp_4d" in c4 else c4["results_by_regime"]
        c4_tag = "4D core, log-warped sizes" if "logwarp_4d" in c4 else "4D core"
        make_fig5_calibration(
            c4_src["moderate_1000h"],
            c4_src["horizon_1000h"],
            FIG_DIR / "fig5_calibration_tarp_sbc.png",
            n_test=int(bundle["dataset_stats"]["n_test"]),
            target_names=c4["core_names"],
            ref_key=ps_ref_key,
            cmp_key=ng_cmp_key,
            title_tag=c4_tag,
        )
    else:
        make_fig5_calibration(
            bundle["results_by_regime"]["moderate_1000h"],
            bundle["results_by_regime"]["horizon_1000h"],
            FIG_DIR / "fig5_calibration_tarp_sbc.png",
            n_test=int(bundle["dataset_stats"]["n_test"]),
            ref_key=ps_ref_key,
            cmp_key=ng_cmp_key,
        )

    # Controls plot data
    res_mod = bundle["results_by_regime"]["moderate_1000h"]
    reg_gains = {}
    for reg in ("none_1000h", "moderate_1000h", "horizon_1000h", "moderate_100h"):
        if reg not in bundle["results_by_regime"]:
            continue
        rm_ps = np.array(bundle["results_by_regime"][reg][ps_ref_key]["test_raw"]["rmse"])
        rm_ng = np.array(bundle["results_by_regime"][reg][ng_cmp_key]["test_raw"]["rmse"])
        reg_gains[reg] = (1.0 - rm_ng / rm_ps).tolist()

    ctrl = {
        "Real A\n(all)": {
            ps_ref_key: res_mod[ps_ref_key]["test_raw"]["mean_nrmse"],
            ng_cmp_key: res_mod[ng_cmp_key]["test_raw"]["mean_nrmse"],
        },
        "Real A\n(mid-EoR)": {
            ps_ref_key: res_mod[ps_ref_key]["mid_eor_mean_nrmse"],
            ng_cmp_key: res_mod[ng_cmp_key]["mid_eor_mean_nrmse"],
        },
        "Phase-rand.\n(trained)": {
            ps_ref_key: bundle["surrogate_trained"][ps_ref_key]["mean_nrmse"],
            ng_cmp_key: bundle["surrogate_trained"][ng_cmp_key]["mean_nrmse"],
        },
        "OOD B1\n(recomb.)": {
            ps_ref_key: res_mod[ps_ref_key]["extra"]["B1_ood"]["mean_nrmse"],
            ng_cmp_key: res_mod[ng_cmp_key]["extra"]["B1_ood"]["mean_nrmse"],
        },
        "OOD B2\n(spheres)": {
            ps_ref_key: res_mod[ps_ref_key]["extra"]["B2_ood"]["mean_nrmse"],
            ng_cmp_key: res_mod[ng_cmp_key]["extra"]["B2_ood"]["mean_nrmse"],
        },
        "_ps_label": ps_ref_key,
        "_ng_label": ng_cmp_key,
        "_regime_gains": reg_gains,
    }
    make_fig6_convergence_and_controls(bundle["conv_train_size"], ctrl, FIG_DIR / "fig6_convergence_and_controls.png")
    print("  Saved 6 figures to", FIG_DIR, flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["verify", "generate", "train", "plots", "all"], default="all")
    parser.add_argument("--n-train", type=int, default=720)
    parser.add_argument("--n-val", type=int, default=150)
    parser.add_argument("--n-test", type=int, default=250)
    parser.add_argument("--n-ood", type=int, default=160)
    args = parser.parse_args()

    ensure_dirs()
    if args.stage in ("verify", "all"):
        run_verify()
    if args.stage in ("generate", "all"):
        run_generate(n_train=args.n_train, n_val=args.n_val, n_test=args.n_test, n_ood=args.n_ood)
    if args.stage in ("train", "all"):
        run_train()
    if args.stage in ("plots", "all"):
        run_plots()


if __name__ == "__main__":
    main()
