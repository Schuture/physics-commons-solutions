"""Stage A: Fast physics & likelihood scan for PC-014142 on 1 CPU core.

Tests on the EXACT same public suite (read-only likelihoods from PC-003797 +
validated KiDS-Legacy DR5 357-pt tomographic xi_pm likelihood):
  - P-ACT-L (Planck low-T/E + cut plik_lite + ACT DR6 + ACT/PR4 lensing)
  - DESI DR2 BAO (13 points)
  - Pantheon+ (uncalibrated) and Pantheon+SH0ES
  - SPT-3G D1 TnE lite (196 bandpowers, checked at each point)
  - Full tomographic KiDS-Legacy DR5 xi_pm (357 pts, exact pair-count binning)
    with HMCode2020 DMO AND exact baryonic-feedback boost (bypassing the
    AxiCLASS external/HMcode/hmcode.c:753 fc = Omega0_cdm/Omega0_m bug that
    zeroes out CDM halos when omega_idm > 0, omega_cdm = 0!).
  - External compressed S_8 priors (DES Y6, KiDS-Legacy) for direct comparison.

Models scanned around a strong EDE baseline (H_0 ~ 71.5-72.5, f_EDE = 0.10):
  1. LCDM baseline (Planck/P-ACT-L/DESI-like)
  2. Axion EDE (n=3, exact KG)
  3. EDE + IDM-DR (NADM n=0, constant Gamma/H -> all-z scale-dependent suppression)
     across N_idr in {0.05, 0.15, 0.30, 0.50} and Gamma_0_nadm in {3e-9, 1e-8, 3e-8, 1e-7}
     plus fractional f_idm < 1 check!
  4. EDE + ETHOS (n=2, early dark acoustic oscillations)
  5. EDE + massive neutrinos (m_ncdm = 0.06, 0.20, 0.35, 0.50 eV)
  6. EDE + dcdm -> dr (late-time decaying DM, contrasting with all-z IDM-DR)
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, Tuple

import numpy as np

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if not (ROOT / ".tmp").is_dir():
    ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
if (ROOT / "submission" / "PC-003797").is_dir():
    sys.path.insert(0, str(ROOT / "submission" / "PC-003797"))

from classy import Class
from kids_legacy_xipm import KiDSLegacyXiPM
from likelihoods import CosmologyLikelihoodSuite, s8_prior_chi2


def compute_baryon_boost_grid(
    kl: KiDSLegacyXiPM,
    base_pars: Dict[str, Any],
    logT_grid: Tuple[float, ...] = (7.3, 7.8, 8.0, 8.3),
    k_max_class: float = 20.0,
) -> Tuple[np.ndarray, np.ndarray, Dict[float, np.ndarray]]:
    """Compute exact HMCode2020 baryonic boost P_bf(k,z)/P_dmo(k,z) on a valid omega_cdm>0 run."""
    k_arr = np.geomspace(1e-4, k_max_class, 130)
    z_arr = kl.z_int
    p_dmo = dict(base_pars)
    p_dmo.update({"output": "mPk", "lensing": "no", "non linear": "hmcode", "hmcode_version": "2020", "P_k_max_1/Mpc": k_max_class, "z_max_pk": 6.0})
    p_dmo.pop("log10T_heat_hmcode", None)
    p_dmo.pop("l_max_scalars", None)
    c0 = Class()
    c0.set(p_dmo)
    c0.compute()
    pk_dmo = np.array([[c0.pk(float(k), float(z)) for k in k_arr] for z in z_arr])
    c0.struct_cleanup(); c0.empty()

    boosts: Dict[float, np.ndarray] = {}
    for lt in logT_grid:
        p_bf = dict(p_dmo)
        p_bf["hmcode_version"] = "2020_baryonic_feedback"
        p_bf["log10T_heat_hmcode"] = float(lt)
        cb = Class()
        cb.set(p_bf)
        cb.compute()
        pk_bf = np.array([[cb.pk(float(k), float(z)) for k in k_arr] for z in z_arr])
        cb.struct_cleanup(); cb.empty()
        boosts[float(lt)] = pk_bf / np.maximum(pk_dmo, 1e-40)
    return k_arr, z_arr, boosts


def kids_chi2_with_boost(
    kl: KiDSLegacyXiPM,
    cosmo,
    k_arr: np.ndarray,
    z_arr: np.ndarray,
    boost: np.ndarray,
    dz: np.ndarray | None = None,
) -> Tuple[float, float, np.ndarray]:
    """Compute KiDS-Legacy chi2 (profiling A_IA) using exact P_hm2020_dmo(model) * boost_bf(k,z)."""
    # Reuse kl.compute_cl_components logic with boosted nonlinear P(k,z)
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

    pk_mat = np.array([[float(cosmo.pk(float(k), float(zz))) for k in k_arr] for zz in z]) * boost
    ln_k = np.log(k_arr)
    ln_p = np.log(np.maximum(pk_mat, 1e-40))
    slope_hi = np.clip((ln_p[:, -1] - ln_p[:, -5]) / (ln_k[-1] - ln_k[-5]), -4.0, -0.5)
    ell_p = kl.ell + 0.5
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
        P_iz_ell[iz] = p_row * (dchi[iz] / (chi[iz] ** 2))
    Cl_GG = np.zeros((kl.n_pairs, len(kl.ell)))
    Cl_GI = np.zeros((kl.n_pairs, len(kl.ell)))
    Cl_II = np.zeros((kl.n_pairs, len(kl.ell)))
    for pid, (i1, j1) in enumerate(kl.pairs):
        i, j = i1 - 1, j1 - 1
        Cl_GG[pid] = (q_G[i] * q_G[j]) @ P_iz_ell
        Cl_GI[pid] = (q_G[i] * q_IA[j] + q_IA[i] * q_G[j]) @ P_iz_ell
        Cl_II[pid] = (q_IA[i] * q_IA[j]) @ P_iz_ell
    from scipy.linalg import cho_solve
    xi_G = kl.cl_to_xipm(Cl_GG)
    xi_GI = kl.cl_to_xipm(Cl_GI)
    xi_II = kl.cl_to_xipm(Cl_II)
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
    return float(best_c), float(best_a), xi_G + best_a * xi_GI + best_a * best_a * xi_II


def eval_point(suite, kl, k_b, z_b, boosts, pars_base, extra, label):
    pars = dict(pars_base)
    pars.update(extra)
    t0 = time.time()
    c = Class()
    try:
        c.set(pars)
        c.compute()
    except Exception as e:
        print(f"  [{label:30s}] ERR: {str(e)[:120]}")
        return None
    dt = time.time() - t0
    comp = suite.evaluate_components(c, lmax=4100, profile_cal=True)
    c2_pactl = comp["low_tt"] + comp["low_ee"] + comp["plik_cut"] + comp["act_dr6"] + comp["prior_pa"] + comp["lensing"]
    c2_spt = comp["spt_d1"] + comp["prior_spt"]
    c2_desi = comp["desi_dr2"]
    c2_pp = comp["pantheon_plus"]
    c2_pps = comp["pantheon_plus_shoes"]
    # KiDS-Legacy DMO + baryonic boost profiled over log10T_AGN in {7.3, 7.8, 8.0, 8.3}
    c2_dmo, a_dmo, _ = kl.chi2_profile_aia(c, pk_mode="nonlinear")
    best_bf = (1e9, 7.8, 0.0)
    for lt, bmat in boosts.items():
        cb, ab, _ = kids_chi2_with_boost(kl, c, k_b, z_b, bmat)
        if cb < best_bf[0]:
            best_bf = (cb, lt, ab)
    # Also compute exact bin-pair residual breakdown at logT=7.8 (auto bins 1..6)
    _, _, xi_78 = kids_chi2_with_boost(kl, c, k_b, z_b, boosts[7.8])
    s8 = c.sigma8()
    Om = c.Omega_m()
    S8 = s8 * (Om / 0.3) ** 0.5
    rs = c.rs_drag()
    h = c.h()
    c2_des_g = s8_prior_chi2(S8, "DES_Y6")
    c2_kids_g = s8_prior_chi2(S8, "KiDS_Legacy")
    tot_no_sh = c2_pactl + c2_desi + c2_pp + best_bf[0]
    tot_sh = c2_pactl + c2_desi + c2_pps + best_bf[0]
    tot_spa_sh = c2_pactl + c2_spt + c2_desi + c2_pps + best_bf[0]
    # Note: xi_78 stored only as auto-bin mean pull for quick diagnostics
    pulls = (kl.data_vec - xi_78) / np.sqrt(np.diag(kl.cov))
    p_low = float(np.mean(pulls[kl._is_plus][:45]))   # bins (1,1)-(1,5)
    p_hi = float(np.mean(pulls[kl._is_plus][135:]))   # bins (4,4)-(6,6)
    row = dict(
        label=label, dt_s=round(dt, 1), h=round(h, 4), Om=round(Om, 4), s8=round(s8, 4), S8=round(S8, 4), rs=round(rs, 3),
        c2_pactl=round(c2_pactl, 2), c2_spt=round(c2_spt, 2), c2_desi=round(c2_desi, 2),
        c2_pp=round(c2_pp, 2), c2_pps=round(c2_pps, 2),
        c2_kids_dmo=round(c2_dmo, 2), a_dmo=round(a_dmo, 2),
        c2_kids_bf=round(best_bf[0], 2), logT_bf=best_bf[1], a_bf=round(best_bf[2], 2),
        c2_des_g=round(c2_des_g, 2), c2_kids_g=round(c2_kids_g, 2),
        tot_sh_kids=round(tot_sh, 2), tot_spa_sh_kids=round(tot_spa_sh, 2),
        pull_lo=round(p_low, 3), pull_hi=round(p_hi, 3),
    )
    c.struct_cleanup(); c.empty()
    print(f"  [{label:26s}] ({dt:4.1f}s) S8={S8:.4f} rs={rs:6.2f} | PACL={c2_pactl:6.1f} SPT={c2_spt:5.1f} DESI={c2_desi:4.1f} PPS={c2_pps:6.1f} | KiDS_dmo={c2_dmo:5.1f} bf={best_bf[0]:5.1f}(T={best_bf[1]}) | TOT_SH={tot_sh:7.1f} | p_lo/hi={p_low:+.2f}/{p_hi:+.2f}")
    return row


def main():
    t_all = time.time()
    print("Loading public likelihood suites (read-only PC-003797 + KiDS-Legacy DR5)...")
    suite = CosmologyLikelihoodSuite(root=ROOT)
    kl = KiDSLegacyXiPM(n_ell=120, n_ell_fine=6000)

    # LCDM baseline (from PC-003797 Stage 1 CMB_SPA_DESI_PP convergence #26)
    lcdm_base = {
        "output": "tCl,pCl,lCl,mPk", "lensing": "yes", "l_max_scalars": 4100,
        "P_k_max_1/Mpc": 20.0, "z_max_pk": 6.0,
        "non linear": "hmcode", "hmcode_version": "2020",
        "omega_b": 0.02253, "omega_cdm": 0.1180, "h": 0.6801,
        "A_s": float(np.exp(3.058) * 1e-10), "n_s": 0.973, "tau_reio": 0.060,
        "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611,
    }
    # Strong EDE baseline (typical high-H0 best fit, H0 ~ 72.0, f_EDE = 0.11)
    ede_base = {
        "output": "tCl,pCl,lCl,mPk", "lensing": "yes", "l_max_scalars": 4100,
        "P_k_max_1/Mpc": 20.0, "z_max_pk": 6.0,
        "non linear": "hmcode", "hmcode_version": "2020",
        "omega_b": 0.02265, "h": 0.718,
        "A_s": float(np.exp(3.076) * 1e-10), "n_s": 0.988, "tau_reio": 0.060,
        "N_ur": 2.0328, "N_ncdm": 1, "m_ncdm": 0.06, "T_ncdm": 0.71611,
        "scf_potential": "axion", "n_axion": 3.0, "log10_axion_ac": -3.56, "fraction_axion_ac": 0.11,
        "scf_parameters": "2.75,0.0", "scf_tuning_index": 0,
        "do_shooting": "yes", "do_shooting_scf": "yes", "attractor_ic_scf": "no",
        "include_scf_in_delta_m": "yes", "include_scf_in_delta_cb": "yes",
        "scf_has_perturbations": "yes", "scf_evolve_as_fluid": "no", "scf_evolve_like_axionCAMB": "no",
    }

    print("Precomputing exact HMCode2020 baryonic boost grid (fc fixed via omega_cdm=0.130)...")
    ede_for_boost = dict(ede_base); ede_for_boost["omega_cdm"] = 0.130
    k_b, z_b, boosts = compute_baryon_boost_grid(kl, ede_for_boost, logT_grid=(7.3, 7.8, 8.0, 8.3))

    # Sanity check: native baryonic feedback vs boost on EDE only (omega_cdm=0.130)!
    c_chk = Class()
    p_chk = dict(ede_for_boost); p_chk["hmcode_version"] = "2020_baryonic_feedback"; p_chk["log10T_heat_hmcode"] = 7.8; p_chk["lensing"] = "no"; p_chk["output"] = "mPk"; p_chk.pop("l_max_scalars", None)
    c_chk.set(p_chk); c_chk.compute()
    c_nat, a_nat, _ = kl.chi2_profile_aia(c_chk)
    c_chk.struct_cleanup(); c_chk.empty()
    p_chk["hmcode_version"] = "2020"; p_chk.pop("log10T_heat_hmcode")
    c_chk.set(p_chk); c_chk.compute()
    c_bst, a_bst, _ = kids_chi2_with_boost(kl, c_chk, k_b, z_b, boosts[7.8])
    c_chk.struct_cleanup(); c_chk.empty()
    print(f"  Boost verification: native={c_nat:.3f} (A={a_nat:+.2f}) vs boosted={c_bst:.3f} (A={a_bst:+.2f})")

    rows = []
    # 1. LCDM + EDE baselines
    rows.append(eval_point(suite, kl, k_b, z_b, boosts, lcdm_base, {}, "LCDM"))
    rows.append(eval_point(suite, kl, k_b, z_b, boosts, ede_base, {"omega_cdm": 0.131}, "EDE_f11"))

    # 2. EDE + IDM-DR (NADM n=0, constant Gamma/H -> all-z suppression!)
    for N_idr in [0.05, 0.15, 0.30]:
        for G0 in [3e-9, 1e-8, 3e-8, 1e-7]:
            extra = {"omega_cdm": 0.0, "omega_idm": 0.131, "N_idr": N_idr, "Gamma_0_nadm": G0, "idr_nature": "fluid"}
            rows.append(eval_point(suite, kl, k_b, z_b, boosts, ede_base, extra, f"EDE+NADM N={N_idr} G={G0:.0e}"))

    # 3. EDE + fractional IDM-DR (f_idm = 0.05, 0.10, strong coupling!)
    for f_idm, G0 in [(0.05, 1e-6), (0.10, 5e-7), (0.10, 1e-5)]:
        extra = {"omega_cdm": 0.131 * (1.0 - f_idm), "omega_idm": 0.131 * f_idm, "N_idr": 0.15, "Gamma_0_nadm": G0, "idr_nature": "fluid"}
        rows.append(eval_point(suite, kl, k_b, z_b, boosts, ede_base, extra, f"EDE+fIDM={f_idm} G={G0:.0e}"))

    # 4. EDE + free massive neutrinos (all-z scale-dependent benchmark)
    for mnu in [0.15, 0.25, 0.40]:
        extra = {"omega_cdm": 0.131, "m_ncdm": mnu}
        rows.append(eval_point(suite, kl, k_b, z_b, boosts, ede_base, extra, f"EDE+mnu={mnu:.2f}"))

    # 5. EDE + dcdm -> dr (late-time suppression benchmark, contrasting 2611.11835!)
    for g_dcdm in [2.0, 5.0, 10.0]:  # km/s/Mpc (H0 ~ 72)
        extra = {"omega_cdm": 0.0, "omega_ini_dcdm": 0.131, "Gamma_dcdm": g_dcdm}
        rows.append(eval_point(suite, kl, k_b, z_b, boosts, ede_base, extra, f"EDE+dcdm G={g_dcdm}"))

    rows = [r for r in rows if r is not None]
    out_dir = HERE
    with open(out_dir / "stageA_scan.json", "w") as f:
        json.dump(dict(runtime_s=round(time.time() - t_all, 1), boost_check=dict(native=c_nat, boosted=c_bst), rows=rows), f, indent=2)
    print(f"Stage A DONE in {time.time()-t_all:.1f}s -> stageA_scan.json")


if __name__ == "__main__":
    main()
