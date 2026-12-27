#!/usr/bin/env python3
"""
Multi-start global optimization (with exact adjoint gradients + nested warm starts)
and full S-matrix diagnostics engine for unitary coupled-channel fits to
CMS Run 2+3 J/psi J/psi + J/psi psi(2S) data.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import itertools
import time
import numpy as np
from scipy.optimize import minimize

from unitary_kmatrix import (
    ModelSpec,
    CMSDataset,
    FastObjective,
    check_unitarity,
    check_physical_sheet_causality,
    find_poles_on_sheet,
    compute_ere_at_threshold,
    analyze_pole,
)


def sample_initial_theta(spec, rng, pole_mass_hints=None):
    """Physics-informed randomized starting point for multi-start global optimization."""
    th = np.zeros(spec.n_params, dtype=np.float64)
    idx = 0
    th[idx] = rng.uniform(0.35, 1.05); idx += 1  # c_nrsps1
    th[idx] = rng.uniform(0.35, 1.10); idx += 1  # c_nrsps2
    th[idx] = rng.uniform(-0.15, 0.15); idx += 1  # dlam1
    th[idx] = rng.uniform(-0.20, 0.20); idx += 1  # dlam2
    th[idx] = rng.uniform(-1.0, 1.0); idx += 1  # ln_r21
    if spec.bkg_mode == "float_bkg":
        th[idx] = rng.uniform(0.5, 1.5); idx += 1   # c_fd1
        th[idx] = rng.uniform(0.95, 1.05); idx += 1  # c_comb1
        th[idx] = rng.uniform(0.85, 1.15); idx += 1  # c_dps1
        th[idx] = rng.uniform(0.90, 1.10); idx += 1  # c_comb2

    if pole_mass_hints is None:
        default_hints = {
            0: [],
            1: [6.88],
            2: [6.58, 6.88],
            3: [6.58, 6.88, 7.18],
            4: [6.25, 6.58, 6.88, 7.18],
        }
        hints = default_hints.get(spec.n_poles, np.linspace(6.25, 7.25, spec.n_poles).tolist())
    else:
        hints = pole_mass_hints

    for p in range(spec.n_poles):
        m_hint = hints[p] if p < len(hints) else rng.uniform(6.20, 7.35)
        th[idx] = np.clip(m_hint + rng.normal(0.0, 0.10), 5.95, 7.55); idx += 1
        for c in range(spec.nc):
            if c == 0:
                th[idx] = rng.uniform(0.4, 2.8)
            else:
                th[idx] = rng.normal(0.0, 1.6)
            idx += 1
        th[idx] = rng.normal(0.0, 2.5); idx += 1

    for ok in range(spec.k_order + 1):
        scale = 1.2 if (spec.n_poles == 0) else 0.35
        if ok >= 1:
            scale *= 1.5
        for _ in spec.sym_idx:
            th[idx] = rng.normal(0.0, scale); idx += 1

    for op in range(spec.p_order + 1):
        n_ch_p = spec.nc if (op == 0 or spec.n_poles == 0) else 2
        for _ in range(n_ch_p):
            if op == 0:
                th[idx] = rng.uniform(-1.0, 1.0)
            else:
                th[idx] = rng.normal(0.0, 0.8)
            idx += 1

    bounds = spec.bounds()
    for k, (lo, hi) in enumerate(bounds):
        th[k] = np.clip(th[k], lo + 1e-4, hi - 1e-4)
    return th


def build_nested_warm_starts(prev_theta, prev_spec, next_spec, rng, new_pole_masses=None):
    """
    Embed a converged solution from `prev_spec` into a larger nested `next_spec`
    (adding a bare pole, adding contact terms, adding channels, or freeing background),
    scanning new pole masses/couplings to guarantee monotonic nested likelihood improvement.
    """
    p_prev = prev_spec.unpack(prev_theta)
    if new_pole_masses is None:
        new_pole_masses = [6.22, 6.32, 6.55, 6.72, 6.88, 7.18, 7.35]

    warm = []
    n_add = max(next_spec.n_poles - prev_spec.n_poles, 0)
    mass_list = new_pole_masses if n_add > 0 else [None]

    for m_new in mass_list:
        for rep in range(2 if n_add > 0 else 4):
            th = np.zeros(next_spec.n_params, dtype=np.float64)
            idx = 0
            th[idx] = p_prev["c_nrsps1"]; idx += 1
            th[idx] = p_prev["c_nrsps2"]; idx += 1
            th[idx] = p_prev["dlam1"]; idx += 1
            th[idx] = p_prev["dlam2"]; idx += 1
            th[idx] = p_prev["ln_r21"]; idx += 1
            if next_spec.bkg_mode == "float_bkg":
                th[idx] = p_prev["c_fd1"]; idx += 1
                th[idx] = p_prev["c_comb1"]; idx += 1
                th[idx] = p_prev["c_dps1"]; idx += 1
                th[idx] = p_prev["c_comb2"]; idx += 1

            # Copy existing poles
            n_copy_p = min(prev_spec.n_poles, next_spec.n_poles)
            n_copy_c = min(prev_spec.nc, next_spec.nc)
            for p in range(n_copy_p):
                th[idx] = p_prev["m_poles"][p]; idx += 1
                for c in range(next_spec.nc):
                    if c < n_copy_c:
                        th[idx] = p_prev["G"][c, p]
                    else:
                        th[idx] = rng.normal(0.0, 0.3) if rep > 0 else 0.05
                    idx += 1
                th[idx] = p_prev["beta"][p]; idx += 1

            # Add new poles with small perturbation so gradient moves smoothly into deeper basin
            for p in range(n_copy_p, next_spec.n_poles):
                th[idx] = m_new if (m_new is not None) else rng.uniform(6.20, 7.30); idx += 1
                for c in range(next_spec.nc):
                    th[idx] = rng.uniform(0.25, 1.2) if c == 0 else rng.normal(0.0, 0.6)
                    idx += 1
                th[idx] = rng.normal(0.0, 1.0) * (1.0 if rep == 0 else -1.0); idx += 1

            # Copy contact K terms
            for ok in range(next_spec.k_order + 1):
                for i, j in next_spec.sym_idx:
                    if ok <= prev_spec.k_order and i < n_copy_c and j < n_copy_c:
                        th[idx] = p_prev["cK"][ok][i, j]
                    else:
                        th[idx] = rng.normal(0.0, 0.15) if rep > 0 else 0.0
                    idx += 1

            # Copy direct P terms
            for op in range(next_spec.p_order + 1):
                n_ch_p = next_spec.nc if (op == 0 or next_spec.n_poles == 0) else 2
                for c in range(n_ch_p):
                    if op <= prev_spec.p_order and c < n_copy_c:
                        th[idx] = p_prev["dP"][op][c]
                    else:
                        th[idx] = rng.normal(0.0, 0.15) if rep > 0 else 0.0
                    idx += 1

            bounds = next_spec.bounds()
            for k, (lo, hi) in enumerate(bounds):
                th[k] = np.clip(th[k], lo + 1e-4, hi - 1e-4)
            warm.append(th)
    return warm


def multistart_fit(
    ds,
    spec,
    n_restarts=30,
    seed=202602,
    n_jj=None,
    n_jp=None,
    warm_starts=None,
    enforce_causality=True,
    stage1_maxiter=200,
    n_polish=12,
    verbose=True,
):
    """
    Fast multi-start global optimization using exact adjoint L-BFGS-B.
    Tracks exact multi-start convergence curve (best deviance after k restarts).
    """
    t0 = time.perf_counter()
    rng = np.random.default_rng(seed)
    fobj = FastObjective(ds, spec, n_jj=n_jj, n_jp=n_jp)
    bounds = spec.bounds()

    starts = []
    if warm_starts:
        for ws in warm_starts:
            starts.append(np.array(ws, dtype=np.float64))
    while len(starts) < n_restarts:
        hints = None
        if spec.n_poles == 4:
            r_idx = len(starts) % 4
            if r_idx == 0:
                hints = [6.22, 6.58, 6.88, 7.18]
            elif r_idx == 1:
                hints = [6.30, 6.60, 6.86, 7.16]
            elif r_idx == 2:
                hints = [6.15, 6.56, 6.90, 7.20]
            else:
                hints = [6.56, 6.88, 7.18, 7.45]
        elif spec.n_poles == 2:
            r_idx = len(starts) % 3
            if r_idx == 0:
                hints = [6.60, 6.88]
            elif r_idx == 1:
                hints = [6.88, 7.18]
            else:
                hints = [6.58, 7.18]
        starts.append(sample_initial_theta(spec, rng, pole_mass_hints=hints))

    candidates = []
    best_history = []
    best_so_far = np.inf

    # Stage 1: Fast global exploration across all n_restarts
    for r, x0 in enumerate(starts):
        try:
            res = minimize(
                fobj.val_and_grad,
                x0,
                method="L-BFGS-B",
                jac=True,
                bounds=bounds,
                options={"maxiter": stage1_maxiter, "maxcor": 20, "ftol": 1e-9, "gtol": 1e-5},
            )
            val = float(res.fun)
            th_opt = res.x.copy()
        except Exception:
            val = 1e12
            th_opt = x0.copy()

        causal_ok = True
        if enforce_causality and spec.k_order >= 1 and val < 1e6:
            caus = check_physical_sheet_causality(spec.unpack(th_opt), spec, n_per_side=140)
            if abs(caus["winding_UHP"]) > 0.15:
                causal_ok = False

        if causal_ok:
            candidates.append((val, th_opt, r))
            if val < best_so_far:
                best_so_far = val
        best_history.append(best_so_far)

    if not candidates:
        raise RuntimeError(f"All {n_restarts} restarts violated causality for {spec.basis} np={spec.n_poles}")

    # Stage 2: Tight machine-precision polish on top n_polish overall AND best from first 30 restarts
    # (for fair apples-to-apples 30 vs 60 convergence comparison!)
    candidates.sort(key=lambda t: t[0])
    polish_indices = list(range(min(n_polish, len(candidates))))
    # Also ensure the best 3 candidates with r < 30 are polished if n_restarts >= 60
    if n_restarts >= 60:
        n_f30 = 0
        for idx_c, (v_c, _, r_c) in enumerate(candidates):
            if r_c < 30:
                if idx_c not in polish_indices:
                    polish_indices.append(idx_c)
                n_f30 += 1
                if n_f30 >= 3:
                    break

    for k_idx in polish_indices:
        val, th_opt, r_idx = candidates[k_idx]
        res2 = minimize(
            fobj.val_and_grad,
            th_opt,
            method="L-BFGS-B",
            jac=True,
            bounds=bounds,
            options={"maxiter": 1500, "maxcor": 30, "ftol": 1e-15, "gtol": 1e-10},
        )
        th_fin = res2.x.copy()
        v_fin = float(res2.fun)
        causal_ok = True
        if enforce_causality and spec.k_order >= 1:
            caus = check_physical_sheet_causality(spec.unpack(th_fin), spec, n_per_side=240)
            if abs(caus["winding_UHP"]) > 0.1:
                causal_ok = False
        if causal_ok and v_fin < val:
            candidates[k_idx] = (v_fin, th_fin, r_idx)

    # Compute polished best after 30 restarts vs all restarts
    best_30_polished = min((v for v, _, r_c in candidates if r_c < 30), default=np.inf)
    candidates.sort(key=lambda t: t[0])
    best_val, best_theta, best_r = candidates[0]
    if n_restarts >= 60:
        best_history[29] = best_30_polished

    n_within_0p5 = sum(1 for v, _, _ in candidates if v <= best_val + 0.5)
    n_within_2p0 = sum(1 for v, _, _ in candidates if v <= best_val + 2.0)

    metrics = ds.deviance_and_metrics(best_theta, spec, n_jj=n_jj, n_jp=n_jp)
    elapsed = time.perf_counter() - t0
    if verbose:
        print(
            f"  [{spec.basis:11s} np={spec.n_poles} kO={spec.k_order:2d} pO={spec.p_order} {spec.loop_type:4s} {spec.bkg_mode:11s}] "
            f"D={metrics['total_deviance']:7.2f} (dof={metrics['dof']:3d}, D/dof={metrics['total_deviance']/metrics['dof']:.3f}) | "
            f"JJ<7.8: chi2={metrics['chi2_jj_78']:5.2f}/65, JP: D={metrics['dev_jp_all']:5.2f}/56 | "
            f"AIC={metrics['AIC']:6.1f} BIC={metrics['BIC']:6.1f} | "
            f"hits(<0.5)={n_within_0p5}/{len(candidates)} ({elapsed:.1f}s)"
        )

    return {
        "theta": best_theta,
        "metrics": metrics,
        "best_history": best_history,
        "n_restarts": n_restarts,
        "n_valid_causal": len(candidates),
        "n_within_0p5": n_within_0p5,
        "n_within_2p0": n_within_2p0,
        "elapsed_s": elapsed,
    }


def full_smatrix_audit(theta, spec, verbose=True):
    """Complete S-matrix audit: unitarity, physical-sheet causality, all-sheet poles, residues, ERE, compositeness."""
    p = spec.unpack(theta)
    u_err = check_unitarity(p, spec)
    caus = check_physical_sheet_causality(p, spec)

    all_sheets = list(itertools.product([0, 1], repeat=spec.nc))
    poles_by_sheet = {}
    for sh in all_sheets:
        sh_str = "".join("-" if e == 1 else "+" for e in sh)
        if all(e == 0 for e in sh):
            bs_list = [analyze_pole(complex(m_bs, 0.0), p, spec, sh) for m_bs in caus["bound_states_GeV"]]
            poles_by_sheet[sh_str] = bs_list
        else:
            poles_by_sheet[sh_str] = find_poles_on_sheet(
                p, spec, sheet=sh, re_range=(5.95, 7.50), im_range=(-0.65, 0.01), n_re=28, n_im=14
            )

    ere_jj = compute_ere_at_threshold(p, spec, ch_idx=0)
    ere_jp = compute_ere_at_threshold(p, spec, ch_idx=1)

    if verbose:
        print(f"    Unitarity err={u_err:.2e}, Phys-sheet winding={caus['winding_UHP']:+.6f}, Bound states={[round(x,4) for x in caus['bound_states_GeV']]}")
        print(
            f"    ERE(J/psi J/psi): a0={ere_jj['a0_fm'].real:+.4f} fm, r0={ere_jj['r0_fm'].real:+.4f} fm, X_bar_A={ere_jj['X_bar_A']:.3f}"
        )
        print(
            f"    ERE(J/psi psi2S): a0={ere_jp['a0_fm'].real:+.4f}{ere_jp['a0_fm'].imag:+.4f}i fm, "
            f"r0={ere_jp['r0_fm'].real:+.4f}{ere_jp['r0_fm'].imag:+.4f}i fm"
        )
        for sh_str, plist in poles_by_sheet.items():
            for po in plist:
                if 5950 <= po["mass_MeV"] <= 7450 and po["width_MeV"] <= 1000:
                    g_str = ", ".join(f"{v:.2f}" for v in po["abs_g_GeV"])
                    print(
                        f"    Sheet ({sh_str}): M={po['mass_MeV']:7.1f} MeV, Gamma={po['width_MeV']:6.1f} MeV | "
                        f"|g|=[{g_str}] GeV | Z_t={po['Z_tilde']:.3f}, X_t={[round(float(x),3) for x in po['X_tilde']]}, "
                        f"sum_err={po['sum_rule_err']:.1e}"
                    )

    return {
        "unitarity_err": u_err,
        "causality": caus,
        "poles_by_sheet": poles_by_sheet,
        "ere_jj": ere_jj,
        "ere_jp": ere_jp,
    }


if __name__ == "__main__":
    ds = CMSDataset(grid_step=0.005)
    rng = np.random.default_rng(2026)
    print("=== FAST NESTED PILOT SCAN (Exact Adjoint Gradients): Primary 3ch_psi3770 (CM) ===")

    # Climb nested ladder: H0_const -> H0_lin -> H0_quad; and H0_const -> H1 -> H2 -> H3 -> H4
    specs = {
        "H0_const":     ModelSpec("3ch_psi3770", n_poles=0, k_order=0, p_order=0),
        "H0_lin":       ModelSpec("3ch_psi3770", n_poles=0, k_order=1, p_order=1),
        "H1_contact":   ModelSpec("3ch_psi3770", n_poles=1, k_order=0, p_order=0),
        "H2_contact":   ModelSpec("3ch_psi3770", n_poles=2, k_order=0, p_order=0),
        "H3_nocontact": ModelSpec("3ch_psi3770", n_poles=3, k_order=-1, p_order=0),
        "H3_contact":   ModelSpec("3ch_psi3770", n_poles=3, k_order=0, p_order=0),
        "H4_nocontact": ModelSpec("3ch_psi3770", n_poles=4, k_order=-1, p_order=0),
        "H4_contact":   ModelSpec("3ch_psi3770", n_poles=4, k_order=0, p_order=0),
    }

    res = {}
    res["H0_const"] = multistart_fit(ds, specs["H0_const"], n_restarts=30, seed=100)
    ws_h0l = build_nested_warm_starts(res["H0_const"]["theta"], specs["H0_const"], specs["H0_lin"], rng)
    res["H0_lin"] = multistart_fit(ds, specs["H0_lin"], n_restarts=30, seed=101, warm_starts=ws_h0l)

    ws_h1 = build_nested_warm_starts(res["H0_const"]["theta"], specs["H0_const"], specs["H1_contact"], rng)
    res["H1_contact"] = multistart_fit(ds, specs["H1_contact"], n_restarts=30, seed=110, warm_starts=ws_h1)

    ws_h2 = build_nested_warm_starts(res["H1_contact"]["theta"], specs["H1_contact"], specs["H2_contact"], rng)
    res["H2_contact"] = multistart_fit(ds, specs["H2_contact"], n_restarts=30, seed=120, warm_starts=ws_h2)

    res["H3_nocontact"] = multistart_fit(ds, specs["H3_nocontact"], n_restarts=35, seed=130)

    ws_h3c = (
        build_nested_warm_starts(res["H2_contact"]["theta"], specs["H2_contact"], specs["H3_contact"], rng)
        + build_nested_warm_starts(res["H3_nocontact"]["theta"], specs["H3_nocontact"], specs["H3_contact"], rng)
    )
    res["H3_contact"] = multistart_fit(ds, specs["H3_contact"], n_restarts=40, seed=135, warm_starts=ws_h3c)

    ws_h4nc = build_nested_warm_starts(res["H3_nocontact"]["theta"], specs["H3_nocontact"], specs["H4_nocontact"], rng)
    res["H4_nocontact"] = multistart_fit(ds, specs["H4_nocontact"], n_restarts=35, seed=140, warm_starts=ws_h4nc)

    ws_h4c = (
        build_nested_warm_starts(res["H3_contact"]["theta"], specs["H3_contact"], specs["H4_contact"], rng)
        + build_nested_warm_starts(res["H4_nocontact"]["theta"], specs["H4_nocontact"], specs["H4_contact"], rng)
    )
    res["H4_contact"] = multistart_fit(ds, specs["H4_contact"], n_restarts=40, seed=145, warm_starts=ws_h4c)

    for nm in ["H3_nocontact", "H3_contact", "H4_nocontact", "H4_contact"]:
        print(f"\n=== S-Matrix Audit: {nm} ===")
        full_smatrix_audit(res[nm]["theta"], specs[nm])
