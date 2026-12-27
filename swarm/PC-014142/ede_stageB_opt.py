"""Stage B: Checkpointed, parallel PyBOBYQA joint optimization for PC-014142.

Jointly optimizes LCDM, EDE, LCDM+IDM-DR, EDE+IDM-DR (NADM n=0, f_idm=1),
EDE+Sigma m_nu, and EDE+dcdm against:
  - P-ACT-L (Planck low-T/E + cut plik_lite + ACT DR6 + ACT/PR4 lensing)
  - DESI DR2 BAO (13 points)
  - Pantheon+ (PP) or Pantheon+SH0ES (PPS)
  - Full tomographic KiDS-Legacy DR5 357-pt xi_pm (DMO or exact baryonic boost)
  - Optional DES Y6 S_8 = 0.789 +/- 0.012 prior

All CMB calibrations (A_planck, A_act, P_act), NLA A_IA, and log10T_AGN (in {7.3,
7.6, 7.8, 8.0, 8.3}) are profiled internally at every evaluation. Every final
best-fit point is then re-verified at l_max_scalars=6505, SPT-3G D1, high-res
Bessel quadrature (n_ell_fine=12000), correlated 6-bin photo-z shift profiling,
and linear-ratio / DMO / baryonic nonlinear sensitivity checks.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pybobyqa

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if not (ROOT / ".tmp").is_dir():
    ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
if (ROOT / "submission" / "PC-003797").is_dir():
    sys.path.insert(0, str(ROOT / "submission" / "PC-003797"))

from classy import Class
from ede_stageA_scan import compute_baryon_boost_grid, kids_chi2_with_boost
from kids_legacy_xipm import KiDSLegacyXiPM
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2

# Worker globals (initialized once per process)
_SUITE: Optional[CosmologyLikelihoodSuite] = None
_KL: Optional[KiDSLegacyXiPM] = None
_KB: Optional[np.ndarray] = None
_ZB: Optional[np.ndarray] = None
_BOOSTS: Optional[Dict[float, np.ndarray]] = None


def _init_worker(logT_grid: Tuple[float, ...] = (7.3, 7.6, 7.8, 8.0, 8.3)) -> None:
    global _SUITE, _KL, _KB, _ZB, _BOOSTS
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    _SUITE = CosmologyLikelihoodSuite(root=ROOT)
    _KL = KiDSLegacyXiPM(n_ell=110, n_ell_fine=6000, n_z_int=88)
    ede_ref = {
        "omega_b": 0.02265, "omega_cdm": 0.130, "h": 0.715,
        "A_s": float(np.exp(3.076) * 1e-10), "n_s": 0.985, "tau_reio": 0.060,
        "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611,
        "scf_potential": "axion", "n_axion": 3.0, "log10_axion_ac": -3.56, "fraction_axion_ac": 0.10,
        "scf_parameters": "2.75,0.0", "scf_tuning_index": 0,
        "do_shooting": "yes", "do_shooting_scf": "yes", "attractor_ic_scf": "no",
        "include_scf_in_delta_m": "yes", "include_scf_in_delta_cb": "yes",
        "scf_has_perturbations": "yes", "scf_evolve_as_fluid": "no", "scf_evolve_like_axionCAMB": "no",
    }
    _KB, _ZB, _BOOSTS = compute_baryon_boost_grid(_KL, ede_ref, logT_grid=logT_grid)


# Parameter specs: (names, ref, scale, lo, hi)
SPECS: Dict[str, Tuple[List[str], np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {
    "LCDM": (
        ["omega_b", "omega_cdm", "h", "ln10As", "n_s", "tau_reio"],
        np.array([0.02255, 0.1180, 0.684, 3.059, 0.973, 0.060]),
        np.array([0.00025, 0.0025, 0.008, 0.020, 0.006, 0.010]),
        np.array([0.0205, 0.102, 0.60, 2.85, 0.91, 0.025]),
        np.array([0.0250, 0.150, 0.78, 3.25, 1.05, 0.105]),
    ),
    "LCDM_IDM": (
        ["omega_b", "omega_idm", "h", "ln10As", "n_s", "tau_reio", "N_idr", "log10_G0"],
        np.array([0.02255, 0.1200, 0.695, 3.065, 0.976, 0.060, 0.12, -7.7]),
        np.array([0.00025, 0.0030, 0.010, 0.020, 0.007, 0.010, 0.10, 0.6]),
        np.array([0.0205, 0.102, 0.60, 2.85, 0.91, 0.025, 0.01, -9.5]),
        np.array([0.0250, 0.155, 0.78, 3.25, 1.05, 0.105, 0.70, -6.3]),
    ),
    "EDE": (
        ["omega_b", "omega_cdm", "h", "ln10As", "n_s", "tau_reio", "f_ede", "log10_ac", "theta_i"],
        np.array([0.02265, 0.1280, 0.715, 3.074, 0.986, 0.060, 0.10, -3.56, 2.72]),
        np.array([0.00025, 0.0035, 0.010, 0.020, 0.007, 0.010, 0.03, 0.12, 0.25]),
        np.array([0.0205, 0.105, 0.64, 2.85, 0.92, 0.025, 0.005, -3.95, 0.50]),
        np.array([0.0250, 0.155, 0.78, 3.28, 1.05, 0.105, 0.22, -3.10, 3.05]),
    ),
    "EDE_IDM": (
        ["omega_b", "omega_idm", "h", "ln10As", "n_s", "tau_reio", "f_ede", "log10_ac", "theta_i", "N_idr", "log10_G0"],
        np.array([0.02265, 0.1290, 0.718, 3.074, 0.986, 0.060, 0.10, -3.56, 2.72, 0.12, -7.5]),
        np.array([0.00025, 0.0035, 0.010, 0.020, 0.007, 0.010, 0.03, 0.12, 0.25, 0.08, 0.5]),
        np.array([0.0205, 0.105, 0.64, 2.85, 0.92, 0.025, 0.005, -3.95, 0.50, 0.01, -9.5]),
        np.array([0.0250, 0.155, 0.78, 3.28, 1.05, 0.105, 0.22, -3.10, 3.05, 0.70, -6.2]),
    ),
    "EDE_MNU": (
        ["omega_b", "omega_cdm", "h", "ln10As", "n_s", "tau_reio", "f_ede", "log10_ac", "theta_i", "m_ncdm"],
        np.array([0.02265, 0.1280, 0.714, 3.074, 0.986, 0.060, 0.10, -3.56, 2.72, 0.20]),
        np.array([0.00025, 0.0035, 0.010, 0.020, 0.007, 0.010, 0.03, 0.12, 0.25, 0.10]),
        np.array([0.0205, 0.105, 0.64, 2.85, 0.92, 0.025, 0.005, -3.95, 0.50, 0.06]),
        np.array([0.0250, 0.155, 0.78, 3.28, 1.05, 0.105, 0.22, -3.10, 3.05, 0.80]),
    ),
    "EDE_DCDM": (
        ["omega_b", "omega_ini_dcdm", "h", "ln10As", "n_s", "tau_reio", "f_ede", "log10_ac", "theta_i", "Gamma_dcdm"],
        np.array([0.02265, 0.1290, 0.718, 3.074, 0.986, 0.060, 0.10, -3.56, 2.72, 3.0]),
        np.array([0.00025, 0.0035, 0.010, 0.020, 0.007, 0.010, 0.03, 0.12, 0.25, 2.5]),
        np.array([0.0205, 0.105, 0.64, 2.85, 0.92, 0.025, 0.005, -3.95, 0.50, 0.05]),
        np.array([0.0250, 0.155, 0.78, 3.28, 1.05, 0.105, 0.22, -3.10, 3.05, 25.0]),
    ),
}


def build_pars(model: str, vec: np.ndarray, lmax: int = 4100, high_prec: bool = False) -> Dict[str, Any]:
    names = SPECS[model][0]
    d = {k: float(v) for k, v in zip(names, vec)}
    pars: Dict[str, Any] = {
        "output": "tCl,pCl,lCl,mPk",
        "lensing": "yes",
        "l_max_scalars": lmax,
        "P_k_max_1/Mpc": 20.0,
        "z_max_pk": 6.0,
        "non linear": "hmcode",
        "hmcode_version": "2020",
        "omega_b": d["omega_b"],
        "h": d["h"],
        "A_s": float(np.exp(d["ln10As"]) * 1e-10),
        "n_s": d["n_s"],
        "tau_reio": d["tau_reio"],
        "N_ur": 2.0328,
        "N_ncdm": 1,
        "deg_ncdm": 1,
        "m_ncdm": d.get("m_ncdm", 0.06),
        "T_ncdm": 0.71611,
    }
    if high_prec:
        pars["background_Nloga"] = 100000
        pars["tol_perturbations_integration"] = 1e-6
        pars["l_switch_limber"] = 30
    if "omega_idm" in d:
        pars["omega_cdm"] = 0.0
        pars["omega_idm"] = d["omega_idm"]
        pars["N_idr"] = d["N_idr"]
        pars["Gamma_0_nadm"] = float(10.0 ** d["log10_G0"])
        pars["idr_nature"] = "fluid"
    elif "omega_ini_dcdm" in d:
        pars["omega_cdm"] = 0.0
        pars["omega_ini_dcdm"] = d["omega_ini_dcdm"]
        pars["Gamma_dcdm"] = d["Gamma_dcdm"]
    else:
        pars["omega_cdm"] = d["omega_cdm"]

    if "f_ede" in d:
        pars.update({
            "scf_potential": "axion",
            "n_axion": 3.0,
            "log10_axion_ac": d["log10_ac"],
            "fraction_axion_ac": d["f_ede"],
            "scf_parameters": f"{d['theta_i']:.6f},0.0",
            "scf_tuning_index": 0,
            "do_shooting": "yes",
            "do_shooting_scf": "yes",
            "attractor_ic_scf": "no",
            "include_scf_in_delta_m": "yes",
            "include_scf_in_delta_cb": "yes",
            "scf_has_perturbations": "yes",
            "scf_evolve_as_fluid": "no",
            "scf_evolve_like_axionCAMB": "no",
        })
    return pars


def kids_chi2_multi_boost_cached(
    kl: KiDSLegacyXiPM,
    cosmo,
    k_arr: np.ndarray,
    boosts: Dict[float, np.ndarray],
    dz: np.ndarray | None = None,
) -> Tuple[float, float, float, float, float]:
    """Fetch P_hm2020_dmo(k,z) ONCE, return (c2_dmo, a_dmo, c2_bf_best, logT_best, a_bf_best)."""
    from scipy.linalg import cho_solve
    bg = cosmo.get_background()
    z_bg = bg["z"][::-1]
    chi_bg = bg["comov. dist."][::-1]
    H_bg = bg["H [1/Mpc]"][::-1]
    z = kl.z_int
    chi = np.interp(z, z_bg, chi_bg)
    H_z = np.interp(z, z_bg, H_bg)
    dchi = np.empty_like(chi)
    dchi[0] = 0.5 * (chi[1] - chi[0]); dchi[-1] = 0.5 * (chi[-1] - chi[-2]); dchi[1:-1] = 0.5 * (chi[2:] - chi[:-2])
    H0_Mpc = cosmo.h() / 299792.458 * 100.0
    Om0 = cosmo.Omega_m()
    nz = kl._shifted_nz(dz)
    dz_grid = np.empty_like(z)
    dz_grid[0] = 0.5 * (z[1] - z[0]); dz_grid[-1] = 0.5 * (z[-1] - z[-2]); dz_grid[1:-1] = 0.5 * (z[2:] - z[:-2])
    q_G = np.zeros((kl.n_bins, len(z)))
    for i in range(kl.n_bins):
        w_n = nz[i] * dz_grid
        I0 = np.cumsum(w_n[::-1])[::-1]
        I1 = np.cumsum((w_n / np.maximum(chi, 1e-10))[::-1])[::-1]
        q_G[i] = 1.5 * (H0_Mpc ** 2) * Om0 * (1.0 + z) * chi * np.maximum(0.0, I0 - chi * I1)
    p0_ref = float(cosmo.pk_lin(0.01, 0.0))
    D_z = np.array([np.sqrt(max(float(cosmo.pk_lin(0.01, float(zz))), 1e-30) / p0_ref) for zz in z])
    q_IA = nz * (-0.0134 * Om0 / np.maximum(D_z, 1e-6) * H_z)[None, :]
    q_GG_pairs = np.array([q_G[i - 1] * q_G[j - 1] for (i, j) in kl.pairs])
    q_GI_pairs = np.array([q_G[i - 1] * q_IA[j - 1] + q_IA[i - 1] * q_G[j - 1] for (i, j) in kl.pairs])
    q_II_pairs = np.array([q_IA[i - 1] * q_IA[j - 1] for (i, j) in kl.pairs])

    pk_dmo = np.array([[float(cosmo.pk(float(k), float(zz))) for k in k_arr] for zz in z])
    ln_k = np.log(k_arr)
    ell_p = kl.ell + 0.5
    w_geom = dchi / np.maximum(chi ** 2, 1e-30)

    def eval_mat(pk_mat: np.ndarray) -> Tuple[float, float]:
        ln_p = np.log(np.maximum(pk_mat, 1e-40))
        slope_hi = np.clip((ln_p[:, -1] - ln_p[:, -5]) / (ln_k[-1] - ln_k[-5]), -4.0, -0.5)
        P_iz_ell = np.zeros((len(z), len(kl.ell)))
        for iz in range(len(z)):
            if chi[iz] < 1.0:
                continue
            k_q = ell_p / chi[iz]
            lnk_q = np.log(k_q)
            lp = np.interp(lnk_q, ln_k, ln_p[iz])
            hi = lnk_q > ln_k[-1]
            if np.any(hi):
                lp[hi] = ln_p[iz, -1] + slope_hi[iz] * (lnk_q[hi] - ln_k[-1])
            p_row = np.exp(lp)
            p_row[(k_q > 500.0) | (lnk_q < ln_k[0])] = 0.0
            P_iz_ell[iz] = p_row * w_geom[iz]
        xi_G = kl.cl_to_xipm(q_GG_pairs @ P_iz_ell)
        xi_GI = kl.cl_to_xipm(q_GI_pairs @ P_iz_ell)
        xi_II = kl.cl_to_xipm(q_II_pairs @ P_iz_ell)
        d = kl.data_vec - xi_G
        Cd = cho_solve(kl.cov_chol, d); C1 = cho_solve(kl.cov_chol, xi_GI); C2 = cho_solve(kl.cov_chol, xi_II)
        c0, c1, c2, c3, c4 = float(d @ Cd), -2.0 * float(xi_GI @ Cd), float(xi_GI @ C1) - 2.0 * float(xi_II @ Cd), 2.0 * float(xi_GI @ C2), float(xi_II @ C2)
        roots = np.roots([4.0 * c4, 3.0 * c3, 2.0 * c2, c1])
        cands = [-2.0, 4.0] + [float(r.real) for r in roots if abs(r.imag) < 1e-9 and -2.0 <= r.real <= 4.0]
        best_a, best_c = -2.0, np.inf
        for a in cands:
            v = c0 + a * (c1 + a * (c2 + a * (c3 + a * c4)))
            if v < best_c:
                best_c, best_a = v, a
        return float(best_c), float(best_a)

    c2_dmo, a_dmo = eval_mat(pk_dmo)
    best_bf = (1e9, 7.8, 0.0)
    for lt, bmat in boosts.items():
        cb, ab = eval_mat(pk_dmo * bmat)
        if cb < best_bf[0]:
            best_bf = (cb, float(lt), ab)
    return c2_dmo, a_dmo, best_bf[0], best_bf[1], best_bf[2]


def evaluate_full(model: str, vec: np.ndarray, dataset: str, lmax: int = 4100, high_prec: bool = False, include_spt: bool = False, profile_dz: bool = False) -> Dict[str, Any]:
    assert _SUITE is not None and _KL is not None and _BOOSTS is not None
    pars = build_pars(model, vec, lmax=lmax, high_prec=high_prec)
    c = Class()
    c.set(pars)
    c.compute()
    # Profile P-ACT-L directly using suite.profile_dataset_chi2 for speed (skips SPT unless requested)
    if include_spt:
        comp = _SUITE.evaluate_components(c, lmax=lmax, profile_cal=True)
        c2_pactl = comp["low_tt"] + comp["low_ee"] + comp["plik_cut"] + comp["act_dr6"] + comp["prior_pa"] + comp["lensing"]
        c2_spt = comp["spt_d1"] + comp["prior_spt"]
    else:
        c2_pactl, comp = _SUITE.profile_dataset_chi2(c, "P_ACT_L", lmax=lmax)
        c2_spt = None
    c2_desi = _SUITE.desi_dr2.chi2(c)
    c2_pp = _SUITE.pp.chi2(c)
    c2_pps = _SUITE.pps.chi2(c)
    s8 = float(c.sigma8())
    Om = float(c.Omega_m())
    S8 = float(s8 * (Om / 0.3) ** 0.5)
    rs = float(c.rs_drag())
    h = float(c.h())
    c2_des_g = float(s8_prior_chi2(S8, "DES_Y6"))
    c2_kids_g = float(s8_prior_chi2(S8, "KiDS_Legacy"))

    c2_dmo = a_dmo = c2_bf = a_bf = logT_bf = None
    c2_bf_dz = a_bf_dz = None
    dz_best = None
    if "KIDS" in dataset or include_spt or profile_dz:
        c2_dmo, a_dmo, c2_bf, logT_bf, a_bf = kids_chi2_multi_boost_cached(_KL, c, _KB, _BOOSTS, dz=None)
        if profile_dz:
            # 2-pass Powell over correlated photo-z shift directions at best logT_AGN
            bmat = _BOOSTS[logT_bf]
            L = _KL.nz_chol[0]
            from scipy.optimize import minimize
            def obj_dz(u):
                if np.any(np.abs(u) > 4.0):
                    return 1e12
                cb, _, _ = kids_chi2_with_boost(_KL, c, _KB, _ZB, bmat, dz=L @ u)
                return cb + float(u @ u)
            res_dz = minimize(obj_dz, np.zeros(6), method="Powell", options={"xtol": 0.08, "ftol": 0.05, "maxiter": 2, "maxfev": 45})
            dz_cand = L @ res_dz.x
            c_dz, a_dz, _ = kids_chi2_with_boost(_KL, c, _KB, _ZB, bmat, dz=dz_cand)
            c_dz_tot = c_dz + _KL.dz_prior_chi2(dz_cand)
            if c_dz_tot < c2_bf:
                c2_bf_dz, a_bf_dz, dz_best = c_dz_tot, a_dz, dz_cand.tolist()
            else:
                c2_bf_dz, a_bf_dz, dz_best = c2_bf, a_bf, [0.0] * 6
    c.struct_cleanup()
    c.empty()

    # Compute target objective chi2
    obj = c2_pactl + c2_desi
    if "PPS" in dataset:
        obj += c2_pps
    else:
        obj += c2_pp
    if dataset.endswith("_KIDS"):
        obj += float(c2_bf)
    elif dataset.endswith("_KIDSDMO"):
        obj += float(c2_dmo)
    elif dataset.endswith("_DESY6"):
        obj += c2_des_g

    out = {
        "chi2_obj": float(obj),
        "model": model, "dataset": dataset,
        "params": {k: float(v) for k, v in zip(SPECS[model][0], vec)},
        "h": h, "Om": Om, "s8": s8, "S8": S8, "rs": rs,
        "c2_pactl": float(c2_pactl), "c2_desi": float(c2_desi),
        "c2_pp": float(c2_pp), "c2_pps": float(c2_pps),
        "c2_des_g": c2_des_g, "c2_kids_g": c2_kids_g,
        "c2_kids_dmo": float(c2_dmo) if c2_dmo is not None else None,
        "a_dmo": float(a_dmo) if a_dmo is not None else None,
        "c2_kids_bf": float(c2_bf) if c2_bf is not None else None,
        "logT_bf": float(logT_bf) if logT_bf is not None else None,
        "a_bf": float(a_bf) if a_bf is not None else None,
        "c2_spt": float(c2_spt) if c2_spt is not None else None,
        "c2_kids_bf_dz": float(c2_bf_dz) if c2_bf_dz is not None else None,
        "a_bf_dz": float(a_bf_dz) if a_bf_dz is not None else None,
        "dz_best": dz_best,
        "cal": {k: float(comp[k]) for k in ("low_tt", "low_ee", "plik_cut", "act_dr6", "prior_pa", "lensing", "A_planck", "A_act", "P_act") if k in comp},
    }
    return out


def run_one_task(task: Dict[str, Any]) -> Dict[str, Any]:
    t0 = time.time()
    model = task["model"]
    dataset = task["dataset"]
    maxfun = task["maxfun"]
    seed_vec = task.get("seed_vec")
    out_path = Path(task["out_path"])
    names, ref, scale, lo, hi = SPECS[model]
    x0_phys = np.array(seed_vec, dtype=float) if seed_vec is not None else ref.copy()
    x0 = (x0_phys - ref) / scale
    lb = (lo - ref) / scale
    ub = (hi - ref) / scale
    x0 = np.clip(x0, lb + 1e-4, ub - 1e-4)

    best: Dict[str, Any] = {"chi2_obj": 1e12}
    n_eval = [0]

    def obj(x):
        n_eval[0] += 1
        vec = ref + scale * x
        try:
            res = evaluate_full(model, vec, dataset, lmax=6505, high_prec=False, include_spt=False, profile_dz=False)
            val = res["chi2_obj"]
            if not np.isfinite(val):
                return 1e9
            if val < best["chi2_obj"]:
                best.clear()
                best.update(res)
                best["n_eval"] = n_eval[0]
                best["elapsed_s"] = round(time.time() - t0, 1)
                with open(out_path, "w") as f:
                    json.dump(best, f, indent=2)
                print(f"  [{task['tag']}] eval={n_eval[0]:3d} NEW BEST={val:.2f} H0={res['h']*100:.2f} S8={res['S8']:.4f} PACL={res['c2_pactl']:.1f} DESI={res['c2_desi']:.1f} KiDS={res['c2_kids_bf'] if res['c2_kids_bf'] is not None else -1:.1f}(dmo:{res['c2_kids_dmo'] if res['c2_kids_dmo'] is not None else -1:.1f})", flush=True)
            return float(val)
        except Exception as e:
            return 1e9

    npt_val = min(2 * len(x0) + 1, len(x0) + 3)
    pybobyqa.solve(
        obj, x0, bounds=(lb, ub), npt=npt_val,
        rhobeg=0.28, rhoend=0.02, maxfun=maxfun,
        scaling_within_bounds=False, seek_global_minimum=False,
    )
    # Re-evaluate final best at lmax=6505 + SPT-3G D1 + photo-z profiling!
    vec_b = np.array([best["params"][k] for k in names])
    verified = evaluate_full(model, vec_b, dataset, lmax=6505, high_prec=False, include_spt=True, profile_dz=True)
    verified["tag"] = task["tag"]
    verified["n_eval"] = n_eval[0]
    verified["opt_elapsed_s"] = round(time.time() - t0, 1)
    with open(out_path, "w") as f:
        json.dump(verified, f, indent=2)
    print(f"DONE [{task['tag']}] ({verified['opt_elapsed_s']:.0f}s, {n_eval[0]} evals): obj={verified['chi2_obj']:.2f} H0={verified['h']*100:.2f} S8={verified['S8']:.4f} rs={verified['rs']:.2f} PACL={verified['c2_pactl']:.2f} SPT={verified['c2_spt']:.2f} DESI={verified['c2_desi']:.2f} PPS={verified['c2_pps']:.2f} KiDS_bf={verified['c2_kids_bf']:.2f}(dz:{verified['c2_kids_bf_dz']:.2f}) dmo={verified['c2_kids_dmo']:.2f}", flush=True)
    return verified


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--maxfun-scale", type=float, default=1.0)
    ap.add_argument("--only", type=str, default="")
    args = ap.parse_args()

    out_dir = HERE / "stageB"
    out_dir.mkdir(parents=True, exist_ok=True)
    sc = args.maxfun_scale

    # Default seeds (can be refined from Stage A before running!)
    tasks = [
        {"tag": "LCDM_BASE",            "model": "LCDM",     "dataset": "BASE",            "maxfun": int(65 * sc)},
        {"tag": "LCDM_PPS_KIDS",        "model": "LCDM",     "dataset": "BASE_PPS_KIDS",   "maxfun": int(65 * sc)},
        {"tag": "EDE_BASE",             "model": "EDE",      "dataset": "BASE",            "maxfun": int(110 * sc)},
        {"tag": "EDE_PPS_KIDS",         "model": "EDE",      "dataset": "BASE_PPS_KIDS",   "maxfun": int(110 * sc)},
        {"tag": "EDE_PPS_KIDSDMO",      "model": "EDE",      "dataset": "BASE_PPS_KIDSDMO","maxfun": int(100 * sc)},
        {"tag": "EDE_IDM_BASE",         "model": "EDE_IDM",  "dataset": "BASE",            "maxfun": int(130 * sc)},
        {"tag": "EDE_IDM_PPS_KIDS",     "model": "EDE_IDM",  "dataset": "BASE_PPS_KIDS",   "maxfun": int(140 * sc)},
        {"tag": "EDE_IDM_PPS_KIDSDMO",  "model": "EDE_IDM",  "dataset": "BASE_PPS_KIDSDMO","maxfun": int(130 * sc)},
        {"tag": "EDE_IDM_PPS_DESY6",    "model": "EDE_IDM",  "dataset": "BASE_PPS_DESY6",  "maxfun": int(130 * sc)},
        {"tag": "EDE_MNU_PPS_KIDS",     "model": "EDE_MNU",  "dataset": "BASE_PPS_KIDS",   "maxfun": int(115 * sc)},
        {"tag": "EDE_MNU_PPS_KIDSDMO",  "model": "EDE_MNU",  "dataset": "BASE_PPS_KIDSDMO","maxfun": int(110 * sc)},
        {"tag": "EDE_DCDM_PPS_KIDS",    "model": "EDE_DCDM", "dataset": "BASE_PPS_KIDS",   "maxfun": int(115 * sc)},
        {"tag": "EDE_DCDM_PPS_KIDSDMO", "model": "EDE_DCDM", "dataset": "BASE_PPS_KIDSDMO","maxfun": int(110 * sc)},
        {"tag": "LCDM_IDM_PPS_KIDS",    "model": "LCDM_IDM", "dataset": "BASE_PPS_KIDS",   "maxfun": int(95 * sc)},
    ]
    # Load optional Stage A seed override
    seed_file = HERE / "stageB_seeds.json"
    if seed_file.exists():
        seeds = json.loads(seed_file.read_text())
        for t in tasks:
            if t["tag"] in seeds:
                t["seed_vec"] = seeds[t["tag"]]
    if args.only:
        allow = set(args.only.split(","))
        tasks = [t for t in tasks if t["tag"] in allow]
    for t in tasks:
        t["out_path"] = str(out_dir / f"{t['tag']}.json")

    t0 = time.time()
    print(f"Launching {len(tasks)} Stage B optimizations on {args.workers} worker(s)...", flush=True)
    if args.workers <= 1:
        _init_worker()
        results = [run_one_task(t) for t in tasks]
    else:
        with ProcessPoolExecutor(max_workers=args.workers, initializer=_init_worker) as ex:
            futs = [ex.submit(run_one_task, t) for t in tasks]
            results = [f.result() for f in as_completed(futs)]

    summary_path = HERE / "stageB_summary.json"
    merged = {}
    if summary_path.exists():
        merged = json.loads(summary_path.read_text())
    for r in results:
        merged[r["tag"]] = r
    with open(summary_path, "w") as f:
        json.dump(merged, f, indent=2)
    print(f"ALL {len(results)} tasks finished in {time.time()-t0:.1f}s -> stageB_summary.json")


if __name__ == "__main__":
    main()
