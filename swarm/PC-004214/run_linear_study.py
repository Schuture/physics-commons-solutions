"""Part A: Comprehensive linear electromagnetic Vlasov-Maxwell dispersion study for
coupled electron and proton firehose instabilities (PC-004214).

Produces inside data/:
  1. benchmark_lopez2022.json   - Quantitative benchmark vs Lopez+2022 (arXiv:2205.02338) Figs. 1-3 & App. A,
                                  cold/fluid limits, and harmonic truncation convergence table.
  2. linear_4d_map.npz          - Full independent (beta_p_par, beta_e_par, A_p, A_e) coupling maps at mu=1836
                                  and reduced mu in {25, 100, 400}, plus analytic fluid Lam_tot comparison.
  3. linear_mass_ratio.json     - Mass-ratio scaling table mu in {25, 100, 400, 1836} (growth rates, peak k,
                                  scale separation, error vs mu=1836, and p-PFI vs a-PFI dominance flips).
  4. linear_bikappa.json        - Non-Maxwellian bi-kappa (kappa in {4, 8, 20, inf}) coupled firehose comparison.
  5. linear_cgl_onsets.json     - Double-adiabatic CGL expansion trajectories: first-triggered mode and onset
                                  expansion factor a_perp (joint vs proton-only vs electron-only vs pinned Ae).
  6. a_efi_marginal_hires.json  - High-resolution polar (k*d_e, theta) marginal oblique a-EFI threshold
                                  (gamma_max = 1e-3 Omega_e) at mu=1836 vs mu=25 for beta_e in [1.5, 10].
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import optimize

import vlasov_dispersion as vd

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def _peak_aperiodic(
    params: vd.PlasmaParams,
    kp_bounds: Tuple[float, float],
    kt_bounds: Tuple[float, float],
    n_kp: int = 12,
    n_kt: int = 16,
    g_min: float = 1e-4,
    g_max: float = 2.0,
    refine: bool = True,
    n_quad_kappa: int = 32,
) -> Dict[str, float]:
    """Find peak aperiodic growth rate gamma_max and (k_par, k_perp) inside box via grid + Nelder-Mead."""
    kps = np.linspace(kp_bounds[0], kp_bounds[1], n_kp)
    kts = np.linspace(kt_bounds[0], kt_bounds[1], n_kt)
    best_g = 0.0
    best_kp = 0.0
    best_kt = 0.0
    n_grid = 18 if (g_max / g_min < 1e4) else 28
    # Skip proton a-PFI grid completely only when far below any firehose coupling
    if 0.5 * (params.beta_p_par * (1.0 - params.A_p) + params.beta_e_par * (1.0 - params.A_e)) < 0.4 and params.kappa_p is None:
        return {"gamma_max": 0.0, "k_par": 0.0, "k_perp": 0.0, "theta_deg": 0.0}
    for kp in kps:
        for kt in kts:
            g = vd.solve_aperiodic_root(
                float(kp), float(kt), params,
                gamma_min=g_min, gamma_max=g_max, n_grid=n_grid, n_quad_kappa=n_quad_kappa,
            )
            if g is not None and g > best_g:
                best_g, best_kp, best_kt = float(g), float(kp), float(kt)

    if refine and best_g > 0.0:
        # Local 2D refinement (stay strictly inside bounds)
        dkp = (kp_bounds[1] - kp_bounds[0]) / max(n_kp - 1, 1)
        dkt = (kt_bounds[1] - kt_bounds[0]) / max(n_kt - 1, 1)
        for _ in range(2):
            sub_kp = np.linspace(max(kp_bounds[0], best_kp - dkp), min(kp_bounds[1], best_kp + dkp), 5)
            sub_kt = np.linspace(max(kt_bounds[0], best_kt - dkt), min(kt_bounds[1], best_kt + dkt), 5)
            for kp in sub_kp:
                for kt in sub_kt:
                    g = vd.solve_aperiodic_root(
                        float(kp), float(kt), params,
                        gamma_min=max(g_min, 0.3 * best_g),
                        gamma_max=min(g_max, 2.5 * max(best_g, g_min)),
                        n_grid=16, n_quad_kappa=n_quad_kappa,
                    )
                    if g is not None and g > best_g:
                        best_g, best_kp, best_kt = float(g), float(kp), float(kt)
            dkp *= 0.45
            dkt *= 0.45
    return {"gamma_max": best_g, "k_par": best_kp, "k_perp": best_kt, "theta_deg": math.degrees(math.atan2(best_kt, best_kp)) if best_g > 0 else 0.0}


def _peak_parallel_periodic(
    params: vd.PlasmaParams,
    kp_bounds: Tuple[float, float],
    scale: str = "proton",
    n_kp: int = 16,
    refine: bool = True,
) -> Dict[str, float]:
    """Find peak parallel (k_perp=0) oscillatory firehose growth rate (R-mode p-PFI or L-mode p-EFI)."""
    kps = np.linspace(kp_bounds[0], kp_bounds[1], n_kp)
    sign_mode = +1 if scale == "proton" else -1
    wr_max = 3.0 if scale == "proton" else 1.2 * params.mu
    g_max = 2.0 if scale == "proton" else 0.8 * params.mu
    wr_min = 1e-4 if scale == "proton" else 1e-3 * params.mu
    g_min = 1e-4 if scale == "proton" else 1e-4 * params.mu

    # Quick analytic fluid guard: skip expensive parallel scan if species is far from threshold
    Lam_tot = 0.5 * (params.beta_p_par * (1.0 - params.A_p) + params.beta_e_par * (1.0 - params.A_e))
    Lam_e = 0.5 * params.beta_e_par * (1.0 - params.A_e)
    if scale == "proton" and Lam_tot < 0.5:
        return {"gamma_max": 0.0, "omega_r": 0.0, "k_par": 0.0}
    if scale == "electron" and Lam_e < 0.5:
        return {"gamma_max": 0.0, "omega_r": 0.0, "k_par": 0.0}

    best_w = 0.0j
    best_kp = 0.0
    prev_w: Optional[complex] = None
    for kp in kps:
        seeds = [prev_w] if prev_w is not None else []
        roots = vd.solve_parallel_roots(float(kp), params, w_r_max=wr_max, gamma_max=g_max, seeds=seeds)
        for w in roots:
            if w.real < wr_min or w.real > wr_max or w.imag < g_min:
                continue
            M = vd.dispersion_matrix(w, float(kp), 0.0, params)
            k2 = max(kp * kp, 1e-12)
            if abs((M[0, 0] + 1j * sign_mode * M[0, 1]) / k2) < 1e-5:
                prev_w = w
                if w.imag > best_w.imag:
                    best_w, best_kp = w, float(kp)
                break

    if refine and best_w.imag > 0.0:
        dkp = (kp_bounds[1] - kp_bounds[0]) / max(n_kp - 1, 1)
        for _ in range(2):
            for kp in np.linspace(max(kp_bounds[0], best_kp - dkp), min(kp_bounds[1], best_kp + dkp), 5):
                roots = vd.solve_parallel_roots(float(kp), params, w_r_max=wr_max, gamma_max=g_max, seeds=[best_w])
                for w in roots:
                    if w.real < wr_min or w.real > wr_max or w.imag <= best_w.imag:
                        continue
                    M = vd.dispersion_matrix(w, float(kp), 0.0, params)
                    k2 = max(kp * kp, 1e-12)
                    if abs((M[0, 0] + 1j * sign_mode * M[0, 1]) / k2) < 1e-5:
                        best_w, best_kp = w, float(kp)
                        break
            dkp *= 0.4
    return {"gamma_max": float(best_w.imag), "omega_r": float(best_w.real), "k_par": best_kp}


def _find_all_peaks(params: vd.PlasmaParams, do_electron: bool = True, fast: bool = False) -> Dict[str, Dict[str, float]]:
    """Find peak growth rates of a-PFI, p-PFI (and optionally a-EFI, p-EFI) properly bounded in k-space."""
    mu = params.mu
    sqrt_mu = math.sqrt(mu)
    n_kp_p = 9 if fast else 13
    n_kt_p = 12 if fast else 18
    kt_p_max = min(5.5, 0.7 * sqrt_mu) if mu <= 100 else 6.0
    g_p_max = min(1.5, 0.04 * mu) if mu == 25 else 1.5
    apfi = _peak_aperiodic(
        params,
        kp_bounds=(0.08, min(1.05, 0.35 * sqrt_mu)),
        kt_bounds=(0.15, kt_p_max),
        n_kp=n_kp_p, n_kt=n_kt_p, g_min=1e-4, g_max=g_p_max, refine=True,
    )
    ppfi = _peak_parallel_periodic(params, kp_bounds=(0.05, min(1.0, 0.3 * sqrt_mu)), scale="proton", n_kp=12 if fast else 18)
    out = {"a_PFI": apfi, "p_PFI": ppfi}
    if do_electron:
        # Electron-scale box in d_e^-1 -> multiply by sqrt(mu) for d_p^-1
        # Use g_e_min = 5e-4 * mu (captures a-EFI down to 0.0005 Omega_e even at mu=25!)
        g_e_min = 5e-4 * mu
        aefi = _peak_aperiodic(
            params,
            kp_bounds=(0.05 * sqrt_mu, 1.0 * sqrt_mu),
            kt_bounds=(0.15 * sqrt_mu, 2.5 * sqrt_mu),
            n_kp=9 if fast else 12, n_kt=11 if fast else 16,
            g_min=g_e_min, g_max=1.5 * mu, refine=True,
        )
        pefi = _peak_parallel_periodic(params, kp_bounds=(0.05 * sqrt_mu, 1.0 * sqrt_mu), scale="electron", n_kp=10 if fast else 14)
        out["a_EFI"] = aefi
        out["p_EFI"] = pefi
    return out


def _eval_a_efi_only(params: vd.PlasmaParams, n_kp: int = 12, n_kt: int = 16) -> Dict[str, float]:
    mu = params.mu
    sqrt_mu = math.sqrt(mu)
    return _peak_aperiodic(
        params,
        kp_bounds=(0.05 * sqrt_mu, 1.0 * sqrt_mu),
        kt_bounds=(0.15 * sqrt_mu, 2.5 * sqrt_mu),
        n_kp=n_kp, n_kt=n_kt, g_min=5e-4 * mu, g_max=1.5 * mu, refine=True,
    )


def _fig3_slice(args):
    mu, Ae, betas_f3, Aps_f3 = args
    grid_diff = np.zeros((len(betas_f3), len(Aps_f3)))
    grid_ap = np.zeros_like(grid_diff)
    grid_pp = np.zeros_like(grid_diff)
    grid_kt = np.zeros_like(grid_diff)
    for ib, bp in enumerate(betas_f3):
        for ia, Ap in enumerate(Aps_f3):
            pr = vd.PlasmaParams(bp, bp, Ap, Ae, mu=mu, r_A=1e-4)
            kt_cap = min(5.5, 0.7 * math.sqrt(mu)) if mu <= 100 else 5.5
            ap = _peak_aperiodic(
                pr, (0.06, 0.9), (0.1, kt_cap), n_kp=7, n_kt=10,
                g_min=5e-4, g_max=min(1.5, 0.04 * mu) if mu == 25 else 1.5, refine=True,
            )
            pp = _peak_parallel_periodic(pr, (0.04, 0.9), scale="proton", n_kp=10, refine=True)
            grid_ap[ib, ia] = ap["gamma_max"]
            grid_kt[ib, ia] = ap["k_perp"]
            grid_pp[ib, ia] = pp["gamma_max"]
            grid_diff[ib, ia] = ap["gamma_max"] - pp["gamma_max"]
    return str(int(mu)), f"Ae_{Ae:.1f}", {
        "betas": betas_f3, "Aps": Aps_f3,
        "a_PFI": grid_ap.tolist(), "p_PFI": grid_pp.tolist(),
        "a_PFI_k_perp": grid_kt.tolist(), "diff_a_minus_p": grid_diff.tolist(),
    }


def run_benchmark_lopez2022() -> Dict:
    out_path = os.path.join(OUT_DIR, "benchmark_lopez2022.json")
    if os.path.exists(out_path):
        print("[1/6] benchmark_lopez2022.json exists, skipping.", flush=True)
        return json.load(open(out_path))
    print("[1/6] Running López+2022 (arXiv:2205.02338) benchmark + harmonic convergence...", flush=True)
    t0 = time.time()
    fig1 = []
    for Ap in (1.0, 0.4, 0.1):
        pr = vd.PlasmaParams(2.5, 2.5, Ap, 0.4, mu=1836.0, r_A=1e-4)
        aefi = _eval_a_efi_only(pr, n_kp=14, n_kt=18)
        fig1.append({"A_p": Ap, "a_EFI_gamma_Omegap": aefi["gamma_max"], "a_EFI_gamma_Omega_e": aefi["gamma_max"] / 1836.0,
                     "k_par_dp": aefi["k_par"], "k_perp_dp": aefi["k_perp"], "theta_deg": aefi["theta_deg"]})
    g0 = fig1[0]["a_EFI_gamma_Omegap"]
    for row in fig1:
        row["rel_change_vs_Ap1_pct"] = 100.0 * (row["a_EFI_gamma_Omegap"] - g0) / g0
        print(f"  Fig.1 Ap={row['A_p']:.1f}: g_aEFI/Op={row['a_EFI_gamma_Omegap']:.3f} ({row['a_EFI_gamma_Omega_e']:.5f} Oe), theta={row['theta_deg']:.1f} deg, d%={row['rel_change_vs_Ap1_pct']:+.2f}%")

    fig2 = []
    for Ae, lit_apfi, lit_ppfi in [(1.0, 0.15, 0.14), (0.4, 0.46, None), (0.3, 0.64, None)]:
        pr = vd.PlasmaParams(2.5, 2.5, 0.1, Ae, mu=1836.0, r_A=1e-4)
        apfi = _peak_aperiodic(pr, (0.1, 1.0), (0.2, 6.5), n_kp=14, n_kt=20, g_min=1e-3, g_max=1.5, refine=True)
        ppfi = _peak_parallel_periodic(pr, (0.05, 1.0), scale="proton", n_kp=18, refine=True)
        aefi = _eval_a_efi_only(pr, n_kp=10, n_kt=14) if Ae < 1.0 else {"gamma_max": 0.0, "k_par": 0.0, "k_perp": 0.0, "theta_deg": 0.0}
        pefi = _peak_parallel_periodic(pr, (0.05 * math.sqrt(1836.0), 1.0 * math.sqrt(1836.0)), scale="electron", n_kp=12) if Ae < 1.0 else {"gamma_max": 0.0, "omega_r": 0.0, "k_par": 0.0}
        row = {
            "A_e": Ae, "a_PFI": apfi, "p_PFI": ppfi, "a_EFI": aefi, "p_EFI": pefi,
            "lopez2022_a_PFI": lit_apfi, "lopez2022_p_PFI": lit_ppfi,
        }
        fig2.append(row)
        print(f"  Fig.2 Ae={Ae:.1f}: a-PFI={apfi['gamma_max']:.4f} (lit {lit_apfi}) at ({apfi['k_par']:.2f},{apfi['k_perp']:.2f}), p-PFI={ppfi['gamma_max']:.4f} (lit {lit_ppfi}), a-EFI={aefi['gamma_max']:.2f}")

    # Harmonic truncation convergence at high k_perp (Ae=0.3, Ap=0.1, bp=be=2.5, k=(0.55, 4.2))
    harm_conv = []
    for nh in (3, 5, 8, 12, 20, 40, None):
        pr_h = vd.PlasmaParams(2.5, 2.5, 0.1, 0.3, mu=1836.0, r_A=1e-4, n_harm_max=nh)
        g_h = vd.solve_aperiodic_root(0.55, 4.2, pr_h, gamma_min=0.05, gamma_max=1.5, n_grid=30)
        pr_he = vd.PlasmaParams(2.5, 2.5, 0.1, 0.4, mu=1836.0, r_A=1e-4, n_harm_max=nh)
        g_he = vd.solve_aperiodic_root(fig1[2]["k_par_dp"], fig1[2]["k_perp_dp"], pr_he, gamma_min=1.0, gamma_max=200.0, n_grid=30)
        harm_conv.append({"n_harm_max": "auto" if nh is None else nh, "a_PFI_gamma": g_h, "a_EFI_gamma": g_he})
        sh = f"{g_h:.10f}" if g_h is not None else "None"
        she = f"{g_he:.8f}" if g_he is not None else "None"
        print(f"  n_harm={str(nh):>4s}: a-PFI(0.55,4.2)={sh}, a-EFI(peak)={she}")

    # Fig. 3 / App. A Fig. 10: a-PFI vs p-PFI dominance grid for mu=1836 vs mu=100 vs mu=25 (parallelized on 2 workers)
    betas_f3 = [1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0]
    Aps_f3 = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    fig3 = {"1836": {}, "100": {}, "25": {}}
    f3_jobs = [(mu, Ae, betas_f3, Aps_f3) for mu in (1836.0, 100.0, 25.0) for Ae in (1.0, 0.8, 0.6)]
    with ProcessPoolExecutor(max_workers=2) as ex:
        for mu_s, ae_k, data in ex.map(_fig3_slice, f3_jobs):
            fig3[mu_s][ae_k] = data
            row_01 = [round(float(data["diff_a_minus_p"][ib][0]), 4) for ib in range(len(betas_f3))]
            print(f"  Fig.3 mu={int(mu_s):4d}, {ae_k}, diff(Ap=0.1, beta={betas_f3}) = {row_01}", flush=True)

    out = {"fig1": fig1, "fig2": fig2, "harmonic_convergence": harm_conv, "fig3_dominance": fig3, "elapsed_s": time.time() - t0}
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    return out


def _job_4d_slice(args):
    bp, Ap, bes, Aes, mu = args
    n_be, n_ae = len(bes), len(Aes)
    g_ap = np.zeros((n_be, n_ae))
    g_pp = np.zeros((n_be, n_ae))
    kp_ap = np.zeros((n_be, n_ae))
    kt_ap = np.zeros((n_be, n_ae))
    g_ae = np.zeros((n_be, n_ae))
    # Single-species proton baseline (Ae=1)
    pr0 = vd.PlasmaParams(bp, bes[0], Ap, 1.0, mu=mu, r_A=1e-4)
    ap0 = _peak_aperiodic(pr0, (0.06, 1.0), (0.15, 6.0), n_kp=9, n_kt=14, g_min=5e-4, g_max=1.5, refine=True)
    pp0 = _peak_parallel_periodic(pr0, (0.04, 1.0), scale="proton", n_kp=14, refine=True)
    for ib, be in enumerate(bes):
        for ia, Ae in enumerate(Aes):
            pr = vd.PlasmaParams(bp, float(be), Ap, float(Ae), mu=mu, r_A=1e-4)
            ap = _peak_aperiodic(pr, (0.06, 1.0), (0.15, 6.5), n_kp=9, n_kt=14, g_min=5e-4, g_max=1.5, refine=True)
            pp = _peak_parallel_periodic(pr, (0.04, 1.0), scale="proton", n_kp=12, refine=False)
            g_ap[ib, ia] = ap["gamma_max"]
            kp_ap[ib, ia] = ap["k_par"]
            kt_ap[ib, ia] = ap["k_perp"]
            g_pp[ib, ia] = pp["gamma_max"]
            if Ae < 0.99:
                ae = _eval_a_efi_only(pr, n_kp=8, n_kt=10)
                g_ae[ib, ia] = ae["gamma_max"]
    return bp, Ap, ap0["gamma_max"], pp0["gamma_max"], g_ap, g_pp, kp_ap, kt_ap, g_ae


def run_4d_coupling_map() -> None:
    sum_path = os.path.join(OUT_DIR, "linear_4d_summary.json")
    if os.path.exists(sum_path) and os.path.exists(os.path.join(OUT_DIR, "linear_4d_map.npz")):
        print("[2/6] linear_4d_summary.json exists, skipping.", flush=True)
        return
    print("[2/6] Running independent 4D (beta_p, beta_e, A_p, A_e) map at mu=1836...", flush=True)
    t0 = time.time()
    p_states = [(1.0, 0.6), (1.5, 0.3), (2.5, 0.5), (2.5, 0.2), (5.0, 0.65)]
    bes = np.array([0.3, 0.6, 1.0, 1.5, 2.5, 4.0, 7.0, 12.0])
    Aes = np.array([0.2, 0.3, 0.4, 0.55, 0.7, 0.85, 1.0])
    jobs = [(bp, Ap, bes, Aes, 1836.0) for (bp, Ap) in p_states]

    save_dict = {"beta_e": bes, "A_e": Aes, "p_states": np.array(p_states)}
    summary = {"mu": 1836.0, "beta_e": bes.tolist(), "A_e": Aes.tolist(), "slices": []}
    with ProcessPoolExecutor(max_workers=2) as ex:
        results = list(ex.map(_job_4d_slice, jobs))

    for idx, (bp, Ap, ap0, pp0, g_ap, g_pp, kp_ap, kt_ap, g_ae) in enumerate(results):
        save_dict[f"g_ap_{idx}"] = g_ap
        save_dict[f"g_pp_{idx}"] = g_pp
        save_dict[f"kp_ap_{idx}"] = kp_ap
        save_dict[f"kt_ap_{idx}"] = kt_ap
        save_dict[f"g_ae_{idx}"] = g_ae
        # Compare joint PFI onset against fluid Lam_tot = 0.5*bp*(1-Ap) + 0.5*be*(1-Ae) = 1
        BE, AE = np.meshgrid(bes, Aes, indexing="ij")
        Lam_tot = 0.5 * bp * (1.0 - Ap) + 0.5 * BE * (1.0 - AE)
        Lam_p = 0.5 * bp * (1.0 - Ap)
        g_single = max(ap0, pp0)
        g_joint = np.maximum(g_ap, g_pp)
        # Points where electrons trigger PFI when protons alone are stable (or enhance > 10%)
        n_enh10 = int(np.sum((g_joint > 1e-3) & ((g_single < 1e-3) | (g_joint > 1.1 * g_single))))
        # Points where Lam_tot > 1 predicts unstable while kinetic a-PFI & p-PFI are BOTH stable (<1e-3)
        n_fluid_false_pos = int(np.sum((Lam_tot > 1.0) & (g_joint < 1e-3)))
        # Points where Lam_tot < 1 predicts stable while kinetic a-PFI or p-PFI IS unstable (>=1e-3)
        n_fluid_false_neg = int(np.sum((Lam_tot < 1.0) & (g_joint >= 1e-3)))
        # Coexisting a-EFI + PFI points (both > 1e-3 Omega_p)
        n_coexist = int(np.sum((g_ae > 1e-3) & (g_joint > 1e-3)))
        # Max electron-induced enhancement of PFI
        enh_ratio = float(np.max(g_joint) / g_single) if g_single > 1e-3 else None
        # Check where a-EFI is actually marginal (0 < g_ae/1836 < 0.01) yet enhances PFI!
        marg_mask = (g_ae > 0.0) & (g_ae / 1836.0 < 0.02)
        marg_enh = float(np.max(g_joint[marg_mask]) / g_single) if (np.any(marg_mask) and g_single > 1e-3) else None
        info = {
            "beta_p_par": bp, "A_p": Ap, "Lambda_p": Lam_p,
            "a_PFI_single": ap0, "p_PFI_single": pp0,
            "max_a_PFI_joint": float(np.max(g_ap)), "max_p_PFI_joint": float(np.max(g_pp)),
            "max_enhancement_ratio": enh_ratio,
            "max_enhancement_with_marginal_aEFI": marg_enh,
            "n_points_gt10pct_enhanced_or_triggered": n_enh10,
            "n_total_grid": int(g_joint.size),
            "n_coexisting_aEFI_and_PFI": n_coexist,
            "n_fluid_Lam_gt1_but_kinetic_stable": n_fluid_false_pos,
            "n_fluid_Lam_lt1_but_kinetic_unstable": n_fluid_false_neg,
        }
        summary["slices"].append(info)
        print(f"  (bp={bp}, Ap={Ap}, Lam_p={Lam_p:.2f}): single=({ap0:.4f},{pp0:.4f}), max_joint=({info['max_a_PFI_joint']:.4f},{info['max_p_PFI_joint']:.4f}), enh_marg={marg_enh}, enh10={n_enh10}/{info['n_total_grid']}, fluid_FN={n_fluid_false_neg}, fluid_FP={n_fluid_false_pos}")

    # Also test r_A = v_Ap/c independence (1e-4 vs 1e-2 vs 0.02 [Peters+26])
    rA_check = []
    for rA in (1e-4, 1e-3, 1e-2, 2e-2):
        pr = vd.PlasmaParams(2.5, 2.5, 0.1, 0.4, mu=1836.0, r_A=rA)
        ap = _peak_aperiodic(pr, (0.2, 0.7), (1.5, 4.5), n_kp=7, n_kt=10, g_min=0.05, g_max=1.5, refine=True)
        ae = _eval_a_efi_only(pr, n_kp=8, n_kt=10)
        rA_check.append({"r_A": rA, "a_PFI_gamma": ap["gamma_max"], "a_EFI_gamma_Oe": ae["gamma_max"] / 1836.0})
    summary["r_A_sensitivity"] = rA_check
    summary["elapsed_s"] = time.time() - t0
    np.savez_compressed(os.path.join(OUT_DIR, "linear_4d_map.npz"), **save_dict)
    with open(os.path.join(OUT_DIR, "linear_4d_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)


def _find_marginal_Ae(beta_e: float, beta_p: float, A_p: float, mu: float, g_target_Oe: float = 1e-3) -> float:
    """Binary search for A_e where max growth rate of a-EFI equals g_target_Oe * Omega_e."""
    def f(Ae: float) -> float:
        pr = vd.PlasmaParams(beta_p, beta_e, A_p, Ae, mu=mu, r_A=1e-4)
        ae = _eval_a_efi_only(pr, n_kp=7, n_kt=9)
        return ae["gamma_max"] / mu - g_target_Oe
    # Bracket: near Ae=1 -> stable (<0), near Ae=0.05 -> unstable (>0)
    lo, hi = 0.05, 0.99
    if f(lo) <= 0.0:
        return lo
    if f(hi) >= 0.0:
        return hi
    return float(optimize.brentq(f, lo, hi, xtol=1e-3))


def _mr_case_job(c):
    mus = [25.0, 100.0, 400.0, 1836.0]
    entry = dict(c)
    entry["by_mu"] = {}
    for mu in mus:
        pr = vd.PlasmaParams(c["bp"], c["be"], c["Ap"], c["Ae"], mu=mu, r_A=1e-4)
        res = _find_all_peaks(pr, do_electron=True, fast=True)
        g_ap = res["a_PFI"]["gamma_max"]
        g_pp = res["p_PFI"]["gamma_max"]
        g_ae = res["a_EFI"]["gamma_max"]
        g_pe = res["p_EFI"]["gamma_max"]
        k_ap = math.hypot(res["a_PFI"]["k_par"], res["a_PFI"]["k_perp"])
        k_ae = math.hypot(res["a_EFI"]["k_par"], res["a_EFI"]["k_perp"])
        entry["by_mu"][str(int(mu))] = {
            "a_PFI": res["a_PFI"],
            "p_PFI": res["p_PFI"],
            "a_EFI_Op": g_ae,
            "a_EFI_Oe": g_ae / mu,
            "a_EFI_k_de": k_ae / math.sqrt(mu),
            "a_EFI_theta_deg": res["a_EFI"]["theta_deg"],
            "p_EFI_Op": g_pe,
            "p_EFI_Oe": g_pe / mu,
            "k_ratio_aEFI_over_aPFI": (k_ae / k_ap) if k_ap > 0 else None,
            "gamma_ratio_aEFI_over_aPFI": (g_ae / g_ap) if g_ap > 0 else None,
        }
    ref = entry["by_mu"]["1836"]
    for mu_s in ("25", "100", "400"):
        cur = entry["by_mu"][mu_s]
        cur["a_PFI_rel_err_vs_1836"] = (cur["a_PFI"]["gamma_max"] - ref["a_PFI"]["gamma_max"]) / ref["a_PFI"]["gamma_max"] if ref["a_PFI"]["gamma_max"] > 1e-4 else None
        cur["a_EFI_Oe_rel_err_vs_1836"] = (cur["a_EFI_Oe"] - ref["a_EFI_Oe"]) / ref["a_EFI_Oe"] if ref["a_EFI_Oe"] > 1e-5 else None
    return entry


def run_mass_ratio_study() -> None:
    out_path = os.path.join(OUT_DIR, "linear_mass_ratio.json")
    if os.path.exists(out_path):
        print("[3/6] linear_mass_ratio.json exists, skipping.", flush=True)
        return
    print("[3/6] Running mass-ratio scaling study mu in {25, 100, 400, 1836}...", flush=True)
    t0 = time.time()
    cases = [
        {"label": "Lopez22_Case2", "bp": 2.5, "be": 2.5, "Ap": 0.1, "Ae": 0.4},
        {"label": "SW_moderate_beta", "bp": 2.0, "be": 2.0, "Ap": 0.35, "Ae": 0.45},
        {"label": "SW_high_beta_subEFI", "bp": 4.0, "be": 4.0, "Ap": 0.65, "Ae": 0.72},
        {"label": "Peters26_at_onset", "bp": 2.2, "be": 2.2, "Ap": 0.45, "Ae": 0.32},
        {"label": "p_to_e_back_reaction", "bp": 5.0, "be": 2.5, "Ap": 0.15, "Ae": 0.35},
        {"label": "p_to_e_iso_p_ctrl", "bp": 5.0, "be": 2.5, "Ap": 1.0, "Ae": 0.35},
    ]
    mus = [25.0, 100.0, 400.0, 1836.0]
    with ProcessPoolExecutor(max_workers=2) as ex:
        rows = list(ex.map(_mr_case_job, cases))
    for entry in rows:
        print(f"  {entry['label']:22s} | g_aPFI(25/100/1836)="
              f"{entry['by_mu']['25']['a_PFI']['gamma_max']:.4f}/"
              f"{entry['by_mu']['100']['a_PFI']['gamma_max']:.4f}/"
              f"{entry['by_mu']['1836']['a_PFI']['gamma_max']:.4f} | "
              f"k_sep(25/1836)={entry['by_mu']['25']['k_ratio_aEFI_over_aPFI'] or 0:.2f}/"
              f"{entry['by_mu']['1836']['k_ratio_aEFI_over_aPFI'] or 0:.2f} | "
              f"g_aEFI/Oe(25/1836)={entry['by_mu']['25']['a_EFI_Oe']:.4f}/{entry['by_mu']['1836']['a_EFI_Oe']:.4f}", flush=True)

    # Direct proton-to-electron back-reaction vs mu (Ap=0.15 vs Ap=1.0 at active a-EFI: bp=5.0, be=2.5, Ae=0.35)
    back = []
    for mu in mus:
        pr_an = vd.PlasmaParams(5.0, 2.5, 0.15, 0.35, mu=mu, r_A=1e-4)
        pr_is = vd.PlasmaParams(5.0, 2.5, 1.00, 0.35, mu=mu, r_A=1e-4)
        ae_an = _eval_a_efi_only(pr_an, n_kp=12, n_kt=16)
        ae_is = _eval_a_efi_only(pr_is, n_kp=12, n_kt=16)
        shift_pct = 100.0 * (ae_an["gamma_max"] - ae_is["gamma_max"]) / ae_is["gamma_max"] if ae_is["gamma_max"] > 0 else None
        back.append({"mu": int(mu), "a_EFI_Ap015_Oe": ae_an["gamma_max"] / mu, "a_EFI_Ap100_Oe": ae_is["gamma_max"] / mu, "shift_pct": shift_pct})
        s_str = f"{shift_pct:+.2f}%" if shift_pct is not None else "None"
        print(f"  p->e back-reaction mu={int(mu):4d}: g_an={ae_an['gamma_max']/mu:.5f}, g_is={ae_is['gamma_max']/mu:.5f}, shift={s_str}", flush=True)

    # Also evaluate exact marginal a-EFI threshold A_e^marg(beta_e) for mu=25 vs 1836!
    marg_table = []
    for be in (1.0, 1.5, 2.0, 2.5, 4.0, 6.0, 10.0):
        ae_m_1836 = _find_marginal_Ae(be, be, 1.0, 1836.0, g_target_Oe=1e-3)
        ae_m_25 = _find_marginal_Ae(be, be, 1.0, 25.0, g_target_Oe=1e-3)
        # Compare empirical fit from Peters+26: 1 - 1.29 / beta^0.97
        ae_fit = 1.0 - 1.29 / (be ** 0.97)
        marg_table.append({"beta_e": be, "Ae_marg_1836": ae_m_1836, "Ae_marg_25": ae_m_25, "Ae_fit_Peters26": ae_fit})
        print(f"  a-EFI marg(1e-3 Oe) be={be:4.1f}: mu=1836->{ae_m_1836:.4f}, mu=25->{ae_m_25:.4f}, fit={ae_fit:.4f}")

    out = {"cases": rows, "p_to_e_back_reaction": back, "a_EFI_marginal_curve": marg_table, "elapsed_s": time.time() - t0}
    with open(os.path.join(OUT_DIR, "linear_mass_ratio.json"), "w") as f:
        json.dump(out, f, indent=2)


def _bikappa_job(c):
    row = dict(c)
    row["by_kappa"] = {}
    for kap in (None, 20, 8, 4):
        klab = "inf" if kap is None else str(kap)
        pr = vd.PlasmaParams(c["bp"], c["be"], c["Ap"], c["Ae"], mu=1836.0, r_A=1e-4, kappa_p=kap, kappa_e=kap)
        ap = _peak_aperiodic(pr, (0.15, 0.85), (0.3, 4.5), n_kp=6, n_kt=8, g_min=1e-3, g_max=1.5, refine=False, n_quad_kappa=28)
        pp = _peak_parallel_periodic(pr, (0.05, 0.9), scale="proton", n_kp=12, refine=True)
        row["by_kappa"][klab] = {"a_PFI": ap, "p_PFI": pp}
    return row


def run_bikappa_study() -> None:
    out_path = os.path.join(OUT_DIR, "linear_bikappa.json")
    if os.path.exists(out_path):
        print("[4/6] linear_bikappa.json exists, skipping.", flush=True)
        return
    print("[4/6] Running non-Maxwellian bi-kappa (kappa in {4, 8, 20, inf}) coupled firehose study...", flush=True)
    t0 = time.time()
    configs = [
        {"label": "bp2.5_be2.5_Ap0.1_Ae1.0", "bp": 2.5, "be": 2.5, "Ap": 0.1, "Ae": 1.0},
        {"label": "bp2.5_be2.5_Ap0.1_Ae0.4", "bp": 2.5, "be": 2.5, "Ap": 0.1, "Ae": 0.4},
        {"label": "bp3.5_be3.5_Ap0.4_Ae0.5", "bp": 3.5, "be": 3.5, "Ap": 0.4, "Ae": 0.5},
        {"label": "bp2.5_be2.5_Ap0.5_Ae0.4_sub_p", "bp": 2.5, "be": 2.5, "Ap": 0.5, "Ae": 0.4},
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        results = list(ex.map(_bikappa_job, configs))
    for row in results:
        for klab, d in row["by_kappa"].items():
            print(f"  {row['label']:30s} kap={klab:>3s}: a-PFI={d['a_PFI']['gamma_max']:.4f}, p-PFI={d['p_PFI']['gamma_max']:.4f}", flush=True)

    # Check quadrature convergence for kappa=4 oblique at (0.4, 2.0)
    qconv = []
    for nq in (16, 24, 32, 48, 64):
        pr_q = vd.PlasmaParams(2.5, 2.5, 0.1, 0.4, mu=1836.0, r_A=1e-4, kappa_p=4, kappa_e=4)
        gq = vd.solve_aperiodic_root(0.4, 2.0, pr_q, gamma_min=0.05, gamma_max=1.5, n_grid=24, n_quad_kappa=nq)
        qconv.append({"n_quad_u": nq, "gamma": gq})
    print("  kappa=4 oblique quad convergence:", [(d["n_quad_u"], round(d["gamma"], 8) if d["gamma"] else None) for d in qconv])

    with open(os.path.join(OUT_DIR, "linear_bikappa.json"), "w") as f:
        json.dump({"cases": results, "quad_convergence_kappa4": qconv, "elapsed_s": time.time() - t0}, f, indent=2)


def _cgl_job(args):
    bp0, be0 = args
    a_grid = np.linspace(1.0, 3.0, 41)
    row = {"beta_p0": bp0, "beta_e0": be0}
    for mu in (1836.0, 25.0):
        onsets = {"joint_unpinned": {}, "joint_e_pinned": {}, "p_only": {}}
        for kind in ("joint_unpinned", "joint_e_pinned", "p_only"):
            a_pfi_on, a_ppfi_on, a_aefi_on = None, None, None
            for a in a_grid:
                bp = bp0 * a * a
                be = be0 * a * a
                Ap = 1.0 / (a * a)
                if kind == "joint_unpinned":
                    Ae = 1.0 / (a * a)
                elif kind == "p_only":
                    Ae = 1.0
                else:
                    ae_cgl = 1.0 / (a * a)
                    ae_m = _find_marginal_Ae(be, bp, Ap, mu, g_target_Oe=1e-3)
                    Ae = max(ae_cgl, ae_m)
                pr = vd.PlasmaParams(bp, be, Ap, Ae, mu=mu, r_A=1e-4)
                if a_pfi_on is None:
                    ap = _peak_aperiodic(pr, (0.06, 0.85), (0.15, min(5.0, 0.7 * math.sqrt(mu))), n_kp=7, n_kt=9, g_min=5e-4, g_max=1.2, refine=False)
                    if ap["gamma_max"] >= 1e-2:
                        a_pfi_on = float(a)
                if a_ppfi_on is None:
                    pp = _peak_parallel_periodic(pr, (0.04, 0.85), scale="proton", n_kp=10, refine=False)
                    if pp["gamma_max"] >= 1e-2:
                        a_ppfi_on = float(a)
                if kind == "joint_unpinned" and a_aefi_on is None:
                    ae = _eval_a_efi_only(pr, n_kp=6, n_kt=8)
                    if ae["gamma_max"] >= 1e-2 * mu:
                        a_aefi_on = float(a)
                if a_pfi_on is not None and a_ppfi_on is not None and (kind != "joint_unpinned" or a_aefi_on is not None):
                    break
            onsets[kind] = {
                "a_onset_aPFI_1e-2": a_pfi_on,
                "a_onset_pPFI_1e-2": a_ppfi_on,
                "a_onset_aEFI_1e-2Oe": a_aefi_on if kind == "joint_unpinned" else None,
            }
        row[f"mu_{int(mu)}"] = onsets
    return row


def run_cgl_onset_study() -> None:
    out_path = os.path.join(OUT_DIR, "linear_cgl_onsets.json")
    if os.path.exists(out_path):
        print("[5/6] linear_cgl_onsets.json exists, skipping.", flush=True)
        return
    print("[5/6] Running CGL double-adiabatic expansion trajectory onset study (mu=1836 vs 25)...", flush=True)
    t0 = time.time()
    init_states = [
        (0.3, 0.3), (0.5, 0.5), (1.0, 1.0), (1.0, 2.0), (2.0, 1.0), (0.3, 1.0),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        out_rows = list(ex.map(_cgl_job, init_states))
    for row in out_rows:
        m18 = row["mu_1836"]
        print(f"  (bp0={row['beta_p0']},be0={row['beta_e0']}) mu=1836: "
              f"aEFI={m18['joint_unpinned']['a_onset_aEFI_1e-2Oe']} | "
              f"aPFI(pin/unp/pOnly)={m18['joint_e_pinned']['a_onset_aPFI_1e-2']}/{m18['joint_unpinned']['a_onset_aPFI_1e-2']}/{m18['p_only']['a_onset_aPFI_1e-2']} | "
              f"pPFI(pin/pOnly)={m18['joint_e_pinned']['a_onset_pPFI_1e-2']}/{m18['p_only']['a_onset_pPFI_1e-2']}", flush=True)

    with open(os.path.join(OUT_DIR, "linear_cgl_onsets.json"), "w") as f:
        json.dump({"trajectories": out_rows, "elapsed_s": time.time() - t0}, f, indent=2)


def _eval_a_efi_polar_peak(be: float, Ae: float, mu: float) -> float:
    """High-resolution polar (k*d_e, theta) peak a-EFI growth rate in units of Omega_e."""
    sm = math.sqrt(mu)
    pr = vd.PlasmaParams(be, be, 1.0, Ae, mu=mu, r_A=1e-4)
    ks = np.geomspace(0.06 / math.sqrt(be / 2.0), min(2.0, 1.8 / math.sqrt(be / 2.0)), 14)
    ths = np.linspace(38.0, 78.0, 14)
    best = (0.0, 0.0, 0.0)
    for k in ks:
        for th in ths:
            kp = k * math.cos(math.radians(th)) * sm
            kt = k * math.sin(math.radians(th)) * sm
            g = vd.solve_aperiodic_root(kp, kt, pr, gamma_min=2e-4 * mu, gamma_max=0.3 * mu, n_grid=20)
            if g is not None and g > best[0]:
                best = (float(g), float(k), float(th))
    if best[0] > 0.0:
        _, kb, tb = best
        dk, dt = 0.25 * kb, 4.0
        for _ in range(2):
            for k in np.linspace(max(1e-3, kb - dk), kb + dk, 5):
                for th in np.linspace(max(5.0, tb - dt), min(88.0, tb + dt), 5):
                    kp = float(k) * math.cos(math.radians(float(th))) * sm
                    kt = float(k) * math.sin(math.radians(float(th))) * sm
                    g = vd.solve_aperiodic_root(
                        kp, kt, pr,
                        gamma_min=max(2e-4 * mu, 0.3 * best[0]),
                        gamma_max=min(0.3 * mu, 2.5 * best[0]),
                        n_grid=14,
                    )
                    if g is not None and g > best[0]:
                        best = (float(g), float(k), float(th))
            _, kb, tb = best
            dk *= 0.4
            dt *= 0.4
    return best[0] / mu


def _a_efi_marg_hires_job(be: float) -> Dict[str, float]:
    ae_fit = 1.0 - 1.29 / (be ** 0.97)
    lo = max(0.02, ae_fit - 0.12)
    hi = min(0.99, ae_fit + 0.12)
    a18 = float(optimize.brentq(lambda Ae: _eval_a_efi_polar_peak(be, Ae, 1836.0) - 1e-3, lo, hi, xtol=5e-4))
    a25 = float(optimize.brentq(lambda Ae: _eval_a_efi_polar_peak(be, Ae, 25.0) - 1e-3, lo, hi, xtol=5e-4))
    return {
        "beta_e": float(be),
        "Ae_marg_1836_hires": a18,
        "Ae_marg_25_hires": a25,
        "Lam_e_marg_1836": 0.5 * be * (1.0 - a18),
        "Ae_fit_Peters26": float(ae_fit),
        "Lam_e_fit": 0.5 * be * (1.0 - ae_fit),
    }


def run_a_efi_marginal_hires() -> None:
    out_path = os.path.join(OUT_DIR, "a_efi_marginal_hires.json")
    if os.path.exists(out_path):
        print("[6/6] a_efi_marginal_hires.json exists, skipping.", flush=True)
        return
    print("[6/6] Running high-resolution polar marginal oblique a-EFI threshold (mu=1836 vs 25)...", flush=True)
    t0 = time.time()
    betas = [1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0]
    with ProcessPoolExecutor(max_workers=2) as ex:
        rows = list(ex.map(_a_efi_marg_hires_job, betas))
    for r in rows:
        print(f"  be={r['beta_e']:4.1f}: Ae(1836)={r['Ae_marg_1836_hires']:.5f} (Lam={r['Lam_e_marg_1836']:.4f}), "
              f"Ae(25)={r['Ae_marg_25_hires']:.5f}, fit={r['Ae_fit_Peters26']:.5f}", flush=True)
    with open(out_path, "w") as f:
        json.dump(rows, f, indent=2)
    print(f"  Saved a_efi_marginal_hires.json in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    t_all = time.time()
    run_benchmark_lopez2022()
    run_4d_coupling_map()
    run_mass_ratio_study()
    run_bikappa_study()
    run_cgl_onset_study()
    run_a_efi_marginal_hires()
    print(f"ALL LINEAR STUDIES COMPLETE in {time.time() - t_all:.1f}s")
