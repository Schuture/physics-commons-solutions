#!/usr/bin/env python3
"""
Phase 2: Controlled 4-Axis Strictly Unitary Coupled-Channel Factorial Ablation
for PC-002363 (BESIII radiative J/psi -> gamma pi0 pi0, gamma K_S K_S + JPAC SINN pi-pi S0).

Reconverged multi-start + nested + cross-model + homotopy pipeline:
  - Stage 1 (Wave 1): Dependency-ordered multi-start TRF preserving canonical RNG sequences
    plus independent global starts, nested embeddings (pole count, channel count, background
    order), K-matrix^{-1} -> Herglotz CDD cross-model initializers, two-stage capped-then-
    uncapped homotopy starts for Axis-4 open-4pi models, and deep convergence polishing
    (ftol=xtol=gtol=1e-12) checking standard-box (S & D) and extended wide-box (S) causality.
  - Stage 2 (Wave 2): Systematic cross-model pollination across peer models followed by
    topological nested propagation down every hierarchy.

Runs strictly on <= 2 CPU cores and reads exclusively from data/.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import sys
import json
import time
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.optimize import least_squares

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from amplitudes import eval_K_matrix
from model_fitting import load_datasets, CoupledChannelModel, eval_br_channel_full


def _make_model(spec):
    df_pi, df_kk, df_sc = load_datasets(
        branch=spec.get("branch", "bb"),
        bounded_scale=spec.get("bounded_scale", 1.0),
    )
    return CoupledChannelModel(
        df_pi, df_kk, df_sc,
        nch=spec.get("nch", 3),
        np_S=spec.get("np_S", 3),
        np_D=spec.get("np_D", 3),
        n_bg=spec.get("n_bg", 1),
        n_ord=spec.get("n_ord", 4),
        sL=spec.get("sL", 0.6),
        w_mode=spec.get("w_mode", "scaled"),
        fit_D_and_phase=spec.get("fit_D_and_phase", True),
        model_type=spec.get("model_type", "kmatrix"),
        n_bw=spec.get("n_bw", 0),
        use_scattering=spec.get("use_scattering", False),
        scat_D=spec.get("scat_D", False),
        scat_m_min=spec.get("scat_m_min", 1.00),
        n_num_S=spec.get("n_num_S", 2),
        m3_S=spec.get("m3_S", None),
    )


def _pack_bg_from_mats(mod, c0, c1, c2):
    vec = []
    mats = [c0, c1, c2]
    for ord_n in range(mod.n_bg + 1):
        for (i, j) in mod.bg_p:
            vec.append(float(mats[ord_n][i, j]))
    return np.array(vec, dtype=np.float64)


def _map_ch_matrix(M_src, nch_src, nch_dst):
    M_dst = np.zeros((nch_dst, nch_dst), dtype=np.float64)
    if nch_src == nch_dst:
        return M_src.copy()
    if nch_src == 2 and nch_dst >= 3:
        M_dst[:2, :2] = M_src[:2, :2]
    elif nch_src == 3 and nch_dst == 4:
        idx_map = [0, 1, 3]
        for a, ia in enumerate(idx_map):
            for b, ib in enumerate(idx_map):
                M_dst[ia, ib] = M_src[a, b]
    return M_dst


def _map_ch_couplings(g_src, nch_src, nch_dst, rng, pert=0.0):
    np_src = g_src.shape[0]
    if nch_src == nch_dst:
        return g_src.copy()
    g_dst = np.zeros((np_src, nch_dst), dtype=np.float64)
    if nch_src == 2 and nch_dst == 3:
        g_dst[:, :2] = g_src[:, :2]
        if pert > 0:
            g_dst[:, 2] = rng.normal(0.0, pert, np_src)
    elif nch_src == 3 and nch_dst == 4:
        g_dst[:, :2] = g_src[:, :2]
        g_dst[:, 3] = g_src[:, 2]
        if pert > 0:
            g_dst[:, 2] = rng.normal(0.0, pert, np_src)
    return g_dst


def _build_nested_inits(parent_spec, parent_theta, child_mod, extra_pole_sets, seed, perts=(0.03, 0.22)):
    """Embed a converged parent theta strictly inside child_mod + controlled perturbations."""
    parent_mod = _make_model(parent_spec)
    parent_theta = np.asarray(parent_theta, dtype=np.float64)
    p_par = parent_mod.unpack(parent_theta)
    rng = np.random.default_rng(seed + 555)
    lo, hi = child_mod.get_bounds()
    inits = []

    if child_mod.model_type != parent_mod.model_type:
        return inits
    if child_mod.np_S < parent_mod.np_S or child_mod.nch < parent_mod.nch or child_mod.n_bg < parent_mod.n_bg:
        return inits

    n_add = child_mod.np_S - parent_mod.np_S
    pole_sets = extra_pole_sets if (n_add > 0 and extra_pole_sets) else [[]]

    for extras in pole_sets:
        for pert in perts:
            th = np.zeros(child_mod.n_params, dtype=np.float64)
            if child_mod.fit_D_and_phase and parent_mod.fit_D_and_phase and child_mod.np_D == parent_mod.np_D:
                th[child_mod.slices["mD"]] = p_par["mD"]
                th[child_mod.slices["gD"]] = _map_ch_couplings(
                    p_par["gD"], parent_mod.nch, child_mod.nch, rng, pert=pert if child_mod.nch > parent_mod.nch else 0.0
                ).ravel()
                c0D = _map_ch_matrix(p_par["c0D"], parent_mod.nch, child_mod.nch)
                c1D = _map_ch_matrix(p_par["c1D"], parent_mod.nch, child_mod.nch)
                c2D = _map_ch_matrix(p_par["c2D"], parent_mod.nch, child_mod.nch)
                th[child_mod.slices["cD"]] = _pack_bg_from_mats(child_mod, c0D, c1D, c2D)
                if child_mod.n_bg > parent_mod.n_bg or child_mod.nch > parent_mod.nch:
                    th[child_mod.slices["cD"]] += rng.normal(0.0, 0.15 * pert, len(th[child_mod.slices["cD"]]))
                th[child_mod.slices["aD"]] = p_par["aD"].ravel()

            if n_add > 0:
                ext_m = np.array(extras[:n_add], dtype=np.float64)
                th[child_mod.slices["mS"]] = np.concatenate([p_par["mS"], ext_m])
                g_base = _map_ch_couplings(p_par["gS"], parent_mod.nch, child_mod.nch, rng, pert=pert if child_mod.nch > parent_mod.nch else 0.0)
                g_add = rng.normal(0.0, pert, (n_add, child_mod.nch))
                th[child_mod.slices["gS"]] = np.vstack([g_base, g_add]).ravel()
            else:
                th[child_mod.slices["mS"]] = p_par["mS"]
                g_base = _map_ch_couplings(p_par["gS"], parent_mod.nch, child_mod.nch, rng, pert=pert if child_mod.nch > parent_mod.nch else 0.0)
                th[child_mod.slices["gS"]] = g_base.ravel()

            if child_mod.model_type == "cdd":
                th[child_mod.slices["L0S"]] = parent_theta[parent_mod.slices["L0S"]]
                th[child_mod.slices["L1S"]] = parent_theta[parent_mod.slices["L1S"]]
            else:
                c0S = _map_ch_matrix(p_par["c0S"], parent_mod.nch, child_mod.nch)
                c1S = _map_ch_matrix(p_par["c1S"], parent_mod.nch, child_mod.nch)
                c2S = _map_ch_matrix(p_par["c2S"], parent_mod.nch, child_mod.nch)
                th[child_mod.slices["cS"]] = _pack_bg_from_mats(child_mod, c0S, c1S, c2S)
                if child_mod.n_bg > parent_mod.n_bg:
                    n_old = len(child_mod.bg_p) * (parent_mod.n_bg + 1)
                    vec_c = th[child_mod.slices["cS"]].copy()
                    vec_c[n_old:] = rng.normal(0.0, 0.25 * pert, len(vec_c) - n_old)
                    th[child_mod.slices["cS"]] = vec_c

            a_new = np.zeros((child_mod.n_num_S, child_mod.n_ord), dtype=np.float64)
            nc = min(parent_mod.n_num_S, child_mod.n_num_S)
            a_new[:nc, :] = p_par["aS"][:nc, :]
            if child_mod.n_num_S > parent_mod.n_num_S:
                a_new[parent_mod.n_num_S:, :] = rng.normal(
                    0.0, 25.0 * pert, (child_mod.n_num_S - parent_mod.n_num_S, child_mod.n_ord)
                )
            th[child_mod.slices["aS"]] = a_new.ravel()

            if child_mod.model_type == "bg_hybrid" and child_mod.n_bw >= parent_mod.n_bw:
                n_add_bw = child_mod.n_bw - parent_mod.n_bw
                th[child_mod.slices["bw_M"]] = np.concatenate([p_par["bw_M"], [2.201][:n_add_bw]])
                th[child_mod.slices["bw_G"]] = np.concatenate([p_par["bw_G"], [0.18][:n_add_bw]])
                bw_re_add = rng.normal(0.0, 8.0 * pert, (n_add_bw, 2))
                bw_im_add = rng.normal(0.0, 8.0 * pert, (n_add_bw, 2))
                th[child_mod.slices["bw_re"]] = np.vstack([p_par["bw_re"], bw_re_add]).ravel()
                th[child_mod.slices["bw_im"]] = np.vstack([p_par["bw_im"], bw_im_add]).ravel()

            inits.append(np.clip(th, lo + 1e-4, hi - 1e-4))
    return inits


def _kmat_to_cdd_inits(kmat_spec, kmat_theta, cdd_mod, seed, n_trials=4):
    """
    K-matrix -> Herglotz CDD cross-model initializer matching K(s)^{-1} on well-conditioned
    real s grid points in [0.85, 6.25] GeV^2 and copying radiative numerators & D-wave.
    """
    kmat_mod = _make_model(kmat_spec)
    kmat_theta = np.asarray(kmat_theta, dtype=np.float64)
    pk = kmat_mod.unpack(kmat_theta)
    if kmat_mod.nch != cdd_mod.nch:
        return []
    nch = cdd_mod.nch
    rng = np.random.default_rng(seed + 888)

    s_grid = np.linspace(0.85, 6.25, 40)
    valid_s, Kinv_list = [], []
    for s in s_grid:
        K = np.real(eval_K_matrix(complex(s, 0.0), pk["gS"], pk["m2S"], pk["c0S"], pk["c1S"], pk["c2S"], kmat_mod.n_bg))
        if np.linalg.cond(K) < 1e4:
            Kinv = np.linalg.inv(K)
            if np.max(np.abs(Kinv)) < 50.0:
                valid_s.append(s)
                Kinv_list.append(Kinv)
    if len(valid_s) < 8:
        return []
    valid_s = np.array(valid_s)
    Kinv_arr = np.array(Kinv_list)

    lo, hi = cdd_mod.get_bounds()
    nS = cdd_mod.slices["aS"].start
    idx_tri = [(i, j) for i in range(nch) for j in range(i + 1)]
    ms_sorted = np.sort(pk["mS"])
    mids = 0.5 * (ms_sorted[:-1] + ms_sorted[1:])
    base_cands = list(mids) + [0.95, 1.35, 1.68, 2.05, 2.40]

    inits = []
    for tr in range(n_trials):
        x0 = np.zeros(nS, dtype=np.float64)
        x0[cdd_mod.slices["mS"]] = np.array(base_cands[:cdd_mod.np_S]) + rng.normal(0.0, 0.06, cdd_mod.np_S)
        x0[cdd_mod.slices["gS"]] = rng.normal(0.0, 0.6, cdd_mod.np_S * nch)
        ntri = nch * (nch + 1) // 2
        x0[cdd_mod.slices["L0S"]] = rng.normal(0.0, 1.0, ntri)
        L1 = np.eye(nch) * 0.3 + rng.normal(0.0, 0.1, (nch, nch))
        x0[cdd_mod.slices["L1S"]] = [L1[i, j] for i in range(nch) for j in range(i + 1)]
        x0 = np.clip(x0, lo[:nS] + 1e-3, hi[:nS] - 1e-3)

        def res_inv(x):
            mS = x[cdd_mod.slices["mS"]]; m2S = mS * mS
            gS = x[cdd_mod.slices["gS"]].reshape((cdd_mod.np_S, nch))
            C0 = cdd_mod._unpack_sym(x[cdd_mod.slices["L0S"]])
            L1m = cdd_mod._unpack_tril(x[cdd_mod.slices["L1S"]])
            C1 = L1m @ L1m.T
            errs = []
            for idx_s, s in enumerate(valid_s):
                M = C0 - C1 * s
                for r in range(cdd_mod.np_S):
                    denom = m2S[r] - s
                    if abs(denom) < 1e-4:
                        denom = 1e-4 if denom >= 0 else -1e-4
                    M = M - np.outer(gS[r], gS[r]) / denom
                diff = (M - Kinv_arr[idx_s]) / (1.0 + np.abs(Kinv_arr[idx_s]))
                for i, j in idx_tri:
                    errs.append(diff[i, j])
            return np.array(errs)

        try:
            sol = least_squares(res_inv, x0, bounds=(lo[:nS], hi[:nS]), method="trf", x_scale="jac",
                                ftol=1e-5, xtol=1e-5, gtol=1e-5, max_nfev=120)
            th = np.zeros(cdd_mod.n_params, dtype=np.float64)
            th[:nS] = sol.x
            aS_new = np.zeros((cdd_mod.n_num_S, cdd_mod.n_ord), dtype=np.float64)
            nc = min(kmat_mod.n_num_S, cdd_mod.n_num_S)
            aS_new[:nc, :] = pk["aS"][:nc, :]
            th[cdd_mod.slices["aS"]] = aS_new.ravel()
            if cdd_mod.fit_D_and_phase and kmat_mod.fit_D_and_phase:
                th[cdd_mod.slices["mD"]] = kmat_theta[kmat_mod.slices["mD"]]
                th[cdd_mod.slices["gD"]] = kmat_theta[kmat_mod.slices["gD"]]
                th[cdd_mod.slices["cD"]] = kmat_theta[kmat_mod.slices["cD"]]
                th[cdd_mod.slices["aD"]] = kmat_theta[kmat_mod.slices["aD"]]
            inits.append(np.clip(th, lo + 1e-4, hi - 1e-4))
        except Exception:
            continue
    return inits


def _build_homotopy_4pi_inits(mod, anchor_theta, seed, b_cap=1000.0):
    """
    Two-stage physical-cap homotopy for Axis-4 open-4pi models:
    starts from a converged Axis-4 solution, suppresses the unseen 4pi numerator under
    BR(gamma 4pi) <= b_cap (150 evals) to escape high-4pi broad-pole traps, and returns
    the capped solutions as uncapped starting points.
    """
    lo, hi = mod.get_bounds()
    bt = np.clip(np.asarray(anchor_theta, dtype=np.float64), lo + 1e-4, hi - 1e-4)
    rng = np.random.default_rng(seed + 8598)  # deterministic homotopy seed
    sigma_cap = 20.0

    def res_capped(th):
        r = mod.residuals(th)
        br4 = eval_br_channel_full(mod, th, ch_idx=2)
        pen = max(0.0, br4 - b_cap) / sigma_cap
        return np.append(r, pen)

    seeds = [bt.copy()]
    for scale_n2 in (0.3, 0.1, 0.0):
        t = bt.copy()
        aS = t[mod.slices["aS"]].reshape((mod.n_num_S, mod.n_ord))
        if mod.n_num_S >= 3:
            aS[2, :] *= scale_n2
        t[mod.slices["aS"]] = aS.ravel()
        seeds.append(np.clip(t, lo + 1e-4, hi - 1e-4))
    for _ in range(6):
        t = bt.copy()
        aS = t[mod.slices["aS"]].reshape((mod.n_num_S, mod.n_ord))
        if mod.n_num_S >= 3:
            aS[2, :] *= rng.uniform(0.0, 0.4)
        aS += rng.normal(0.0, 30.0, aS.shape)
        t[mod.slices["aS"]] = aS.ravel()
        t[mod.slices["gS"]] += rng.normal(0.0, 0.25, mod.np_S * mod.nch)
        seeds.append(np.clip(t, lo + 1e-4, hi - 1e-4))

    cands = []
    for ti in seeds:
        try:
            sol = least_squares(
                res_capped, ti, bounds=(lo, hi), method="trf", x_scale="jac",
                ftol=1e-7, xtol=1e-7, gtol=1e-7, max_nfev=150
            )
            if np.isfinite(sol.cost):
                cands.append((float(2.0 * sol.cost), sol.x.copy()))
        except Exception:
            continue
    cands.sort(key=lambda z: z[0])
    return [z[1] for z in cands[:5]]


def _pack_result(spec, res, mod, elapsed):
    unconstrained_sc = None
    if not spec.get("use_scattering", False) and spec.get("model_type", "kmatrix") != "bg_hybrid":
        mod_sc_eval = _make_model({**spec, "use_scattering": True, "scat_D": False})
        sc_bd = mod_sc_eval.chi2_breakdown(res["theta"])
        unconstrained_sc = float(sc_bd["sc_S_ph"] + sc_bd["sc_S_eta"])

    return {
        "name": spec["name"],
        "axis": spec["axis"],
        "spec": {k: v for k, v in spec.items() if k not in (
            "pole_seed_list", "extra_pole_sets", "parent_name", "embed_mode",
            "cross_parents", "use_homotopy", "n_polish", "deep_polish_nfev", "n_extra_global",
        )},
        "elapsed_s": round(elapsed, 2),
        "chi2": res["chi2"],
        "chi2_dof": res["chi2_dof"],
        "n_params": res["n_params"],
        "n_data": res["n_data"],
        "dof": res["dof"],
        "AIC": res["AIC"],
        "BIC": res["BIC"],
        "breakdown": res["breakdown"],
        "physics": res["physics"],
        "is_causal": res["is_causal"],
        "is_wide_causal_S": res.get("is_wide_causal_S", res["is_causal"]),
        "polish_status": res.get("polish_status", None),
        "polish_nfev": res.get("polish_nfev", None),
        "n_starts": res["n_starts"],
        "n_converged": res["n_converged"],
        "n_polished_noncausal": res["n_polished_noncausal"],
        "top5_chi2": res["top5_chi2"],
        "median_start_chi2": res["median_start_chi2"],
        "unconstrained_sc_S_chi2": unconstrained_sc,
        "poles_S": res["poles_S"],
        "theta": res["theta"].tolist(),
    }


def _prefer_new(old_res, new_res):
    if old_res is None:
        return True
    if old_res["spec"].get("model_type") == "bg_hybrid":
        return new_res["chi2"] < old_res["chi2"] - 1e-4
    old_w = bool(old_res.get("is_wide_causal_S", False))
    new_w = bool(new_res.get("is_wide_causal_S", False))
    if new_w and not old_w:
        return True
    if old_w and not new_w:
        return False
    old_c = bool(old_res.get("is_causal", False))
    new_c = bool(new_res.get("is_causal", False))
    if new_c and not old_c:
        return True
    if old_c and not new_c:
        return False
    return new_res["chi2"] < old_res["chi2"] - 1e-4


def _run_one_spec(args):
    spec, parent_info, cross_infos, warm_theta = args
    t0 = time.time()
    with open(os.path.join(DATA_DIR, "jpac_benchmark_params.json")) as f:
        jpac_all = json.load(f)
    jpac_list = [jpac_all["inputstartcm5newc3"], jpac_all["inputstartcm3c3"], jpac_all["inputstartcmnew2c3"]]

    mod = _make_model(spec)
    lo, hi = mod.get_bounds()
    rng = np.random.default_rng(spec.get("seed", 2026) + 1337)
    extra_inits = []

    if warm_theta is not None:
        extra_inits.append(np.clip(np.asarray(warm_theta, dtype=np.float64), lo + 1e-4, hi - 1e-4))

    if parent_info is not None:
        parent_spec, parent_theta = parent_info
        parent_theta = np.asarray(parent_theta, dtype=np.float64)
        emode = spec.get("embed_mode")
        if emode == "nested":
            extra_inits.extend(_build_nested_inits(
                parent_spec, parent_theta, mod,
                spec.get("extra_pole_sets", [[1.371], [1.741]]),
                spec.get("seed", 2026),
            ))
        elif emode == "dwave_seed":
            parent_mod = _make_model(parent_spec)
            p_seeds = spec.get("pole_seed_list", [None])
            rng_dw = np.random.default_rng(spec.get("seed", 2026) + 999)
            for k in range(12):
                th = mod.make_init_from_jpac(
                    jpac_list[k % len(jpac_list)], rng_dw,
                    jitter=0.35 if k < 6 else 0.9,
                    pole_seed_masses=p_seeds[k % len(p_seeds)],
                )
                if mod.fit_D_and_phase and parent_mod.fit_D_and_phase and mod.nch == parent_mod.nch:
                    th[mod.slices["mD"]] = parent_theta[parent_mod.slices["mD"]]
                    th[mod.slices["gD"]] = parent_theta[parent_mod.slices["gD"]]
                    th[mod.slices["cD"]] = parent_theta[parent_mod.slices["cD"]]
                    th[mod.slices["aD"]] = parent_theta[parent_mod.slices["aD"]]
                if spec.get("use_scattering", False):
                    gS = th[mod.slices["gS"]].reshape((mod.np_S, mod.nch))
                    gS[0] = np.array([0.45, 1.15, 0.0][:mod.nch]) + rng_dw.normal(0.0, 0.25, mod.nch)
                    th[mod.slices["gS"]] = gS.ravel()
                extra_inits.append(np.clip(th, lo + 1e-4, hi - 1e-4))
            if mod.model_type == "cdd" and parent_spec.get("model_type", "kmatrix") == "kmatrix":
                extra_inits.extend(_kmat_to_cdd_inits(parent_spec, parent_theta, mod, spec.get("seed", 2026), n_trials=4))

    for ci_idx, (c_spec, c_theta) in enumerate(cross_infos or []):
        c_mod = _make_model(c_spec)
        c_theta = np.asarray(c_theta, dtype=np.float64)
        if c_mod.model_type == mod.model_type:
            if c_mod.n_params == mod.n_params and c_mod.nch == mod.nch and c_mod.np_S == mod.np_S and c_mod.n_bg == mod.n_bg:
                extra_inits.append(np.clip(c_theta, lo + 1e-4, hi - 1e-4))
            elif mod.np_S >= c_mod.np_S and mod.nch >= c_mod.nch and mod.n_bg >= c_mod.n_bg:
                extra_inits.extend(_build_nested_inits(
                    c_spec, c_theta, mod,
                    spec.get("extra_pole_sets", [[1.371], [1.741], [2.251]]),
                    spec.get("seed", 2026) + 97 * (ci_idx + 1),
                    perts=(0.03, 0.22),
                ))
        elif mod.model_type == "cdd" and c_mod.model_type == "kmatrix" and mod.nch == c_mod.nch:
            extra_inits.extend(_kmat_to_cdd_inits(c_spec, c_theta, mod, spec.get("seed", 2026) + 100 * ci_idx, n_trials=4))

    res = mod.fit_multistart(
        jpac_list,
        n_starts=spec.get("n_starts", 32),
        n_extra_global=spec.get("n_extra_global", 4),
        seed=spec.get("seed", 2026),
        max_nfev=spec.get("max_nfev", 120),
        pole_seed_list=spec.get("pole_seed_list", None),
        require_causal=spec.get("require_causal", True),
        require_wide_causal_S=spec.get("require_wide_causal_S", True),
        extra_init_thetas=extra_inits if extra_inits else None,
        n_polish=spec.get("n_polish", 4),
        deep_polish_nfev=spec.get("deep_polish_nfev", 1200),
        deep_polish_rounds=2,
    )

    # Post-fit two-stage physical-cap homotopy for Axis-4 open-4pi models
    if spec.get("use_homotopy", False):
        hom_thetas = _build_homotopy_4pi_inits(mod, res["theta"], spec.get("seed", 2026), b_cap=1000.0)
        if hom_thetas:
            res_h = mod.fit_multistart(
                jpac_list, n_starts=0, n_extra_global=0, seed=spec.get("seed", 2026) + 333,
                max_nfev=200, require_causal=True, require_wide_causal_S=True,
                extra_init_thetas=hom_thetas, n_polish=4, deep_polish_nfev=1500, deep_polish_rounds=2,
            )
            p_old = _pack_result(spec, res, mod, time.time() - t0)
            p_new = _pack_result(spec, res_h, mod, time.time() - t0)
            if _prefer_new(p_old, p_new):
                return p_new
            return p_old

    return _pack_result(spec, res, mod, time.time() - t0)


def build_ablation_specs():
    specs = [
        # --- AXIS 1 & Base reference models ---
        dict(name="A1_bb_full_NP3", axis="Axis1_Axis2_Ref", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=32, n_extra_global=4, seed=101, max_nfev=120, n_polish=4),
        dict(name="A1_bb_Sonly_NP3", axis="Axis1", branch="bb", fit_D_and_phase=False,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=32, n_extra_global=6, seed=102, max_nfev=120, n_polish=4),
        dict(name="A1_bb_Sonly_NP5", axis="Axis1", branch="bb", fit_D_and_phase=False,
             nch=3, np_S=5, n_bg=1, sL=0.6, n_starts=24, n_extra_global=4, seed=103, max_nfev=120, n_polish=4,
             parent_name="A1_bb_Sonly_NP3", embed_mode="nested",
             extra_pole_sets=[[1.371, 1.741], [1.021, 2.151]],
             pole_seed_list=[[1.37, 1.50, 1.71, 1.78, 2.08], [1.00, 1.48, 1.71, 1.78, 2.08]]),
        dict(name="A1_rb_full_NP3", axis="Axis1", branch="rb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=32, n_extra_global=4, seed=104, max_nfev=120, n_polish=6),
        dict(name="A1_rb_full_NP5", axis="Axis1", branch="rb", fit_D_and_phase=True,
             nch=3, np_S=5, n_bg=1, sL=0.6, n_starts=24, n_extra_global=4, seed=105, max_nfev=120, n_polish=4,
             parent_name="A1_rb_full_NP3", embed_mode="nested",
             extra_pole_sets=[[1.371, 1.741], [1.021, 2.151]],
             pole_seed_list=[[1.37, 1.50, 1.71, 1.78, 2.08], [1.00, 1.48, 1.71, 1.78, 2.08]]),
        dict(name="A1_rb_Sonly_NP3", axis="Axis1", branch="rb", fit_D_and_phase=False,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=32, n_extra_global=6, seed=106, max_nfev=120, n_polish=4),
        dict(name="A1_rb_Sonly_NP5", axis="Axis1", branch="rb", fit_D_and_phase=False,
             nch=3, np_S=5, n_bg=1, sL=0.6, n_starts=24, n_extra_global=4, seed=107, max_nfev=120, n_polish=4,
             parent_name="A1_rb_Sonly_NP3", embed_mode="nested",
             extra_pole_sets=[[1.371, 1.741], [1.021, 2.151]],
             pole_seed_list=[[1.37, 1.50, 1.71, 1.78, 2.08], [1.00, 1.48, 1.71, 1.78, 2.08]]),

        # --- AXIS 2: Nested bare-pole multiplicity & unitarity (all on identical (b,b) 606 pts) ---
        dict(name="A2_NP4", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, n_starts=16, n_extra_global=4, seed=201, max_nfev=120, n_polish=4,
             parent_name="A1_bb_full_NP3", embed_mode="nested",
             extra_pole_sets=[[1.021], [1.371], [1.741], [2.251]],
             pole_seed_list=[[1.37, 1.70, 1.95, 2.15], [1.48, 1.71, 1.78, 2.08]]),
        dict(name="A2_NP5", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=5, n_bg=1, sL=0.6, n_starts=16, n_extra_global=2, seed=202, max_nfev=120, n_polish=4,
             parent_name="A2_NP4", embed_mode="nested",
             extra_pole_sets=[[1.021], [1.371], [1.741], [2.151]],
             pole_seed_list=[[1.37, 1.50, 1.71, 1.78, 2.08], [0.99, 1.48, 1.71, 1.78, 2.08]]),
        dict(name="A2_NP6", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=6, n_bg=1, sL=0.6, n_starts=12, n_extra_global=2, seed=203, max_nfev=120, n_polish=4,
             parent_name="A2_NP5", embed_mode="nested",
             extra_pole_sets=[[1.021], [1.351], [1.781], [2.251]],
             pole_seed_list=[[0.99, 1.37, 1.50, 1.71, 1.78, 2.10]]),
        dict(name="A2_BG_hybrid_3BW", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, model_type="bg_hybrid", n_bw=3,
             n_starts=24, n_extra_global=0, seed=204, max_nfev=120, n_polish=4, require_causal=False, require_wide_causal_S=False),
        dict(name="A2_BG_hybrid_4BW", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, model_type="bg_hybrid", n_bw=4,
             n_starts=16, n_extra_global=0, seed=205, max_nfev=120, n_polish=4, require_causal=False, require_wide_causal_S=False,
             parent_name="A2_BG_hybrid_3BW", embed_mode="nested",
             extra_pole_sets=[[]]),
        dict(name="A2_CDD_NP3", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, model_type="cdd", n_starts=16, n_extra_global=4, seed=123, max_nfev=180, n_polish=4,
             parent_name="A1_bb_full_NP3", embed_mode="dwave_seed",
             pole_seed_list=[[1.35, 1.68, 2.05], [1.20, 1.60, 1.95], [1.45, 1.75, 2.10]]),
        dict(name="A2_CDD_NP4", axis="Axis2", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, model_type="cdd", n_starts=16, n_extra_global=2, seed=124, max_nfev=180, n_polish=4,
             parent_name="A2_CDD_NP3", embed_mode="nested",
             extra_pole_sets=[[1.151], [1.521], [1.751], [2.251]]),

        # --- AXIS 3: Channel set, sL, & background order (all on (b,b) 606 pts, NP_S=3) ---
        dict(name="A3_2ch", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=2, np_S=3, n_bg=1, sL=0.6, n_starts=28, n_extra_global=6, seed=301, max_nfev=120, n_polish=4),
        dict(name="A3_3ch_sL0", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.0, n_starts=32, n_extra_global=4, seed=302, max_nfev=120, n_polish=4),
        dict(name="A3_4ch", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=4, np_S=3, n_bg=1, sL=0.6, n_starts=32, n_extra_global=0, seed=303, max_nfev=120, n_polish=4,
             deep_polish_nfev=1600,
             parent_name="A1_bb_full_NP3", embed_mode="nested"),
        dict(name="A3_bg0", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=0, sL=0.6, n_starts=28, n_extra_global=4, seed=304, max_nfev=120, n_polish=4),
        dict(name="A3_bg2", axis="Axis3", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=2, sL=0.6, n_starts=28, n_extra_global=4, seed=305, max_nfev=120, n_polish=4,
             parent_name="A1_bb_full_NP3", embed_mode="nested"),

        # --- AXIS 4: Simultaneous BESIII (606) + pipi_SINN_26 S0 (42) = 648 pts ---
        dict(name="A4_rhorho_NP4_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.762,
             n_starts=16, n_extra_global=4, seed=401, max_nfev=150, n_polish=4,
             parent_name="A2_NP4", embed_mode="nested",
             pole_seed_list=[[0.97, 1.48, 1.76, 2.08], [0.97, 1.37, 1.75, 2.05]]),
        dict(name="A4_4pi_NP4_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.45,
             n_starts=24, n_extra_global=4, seed=402, max_nfev=160, n_polish=5, deep_polish_nfev=1500,
             parent_name="A1_bb_full_NP3", embed_mode="dwave_seed", use_homotopy=True,
             pole_seed_list=[[0.97, 1.48, 1.76, 2.08], [0.97, 1.37, 1.75, 2.05]]),
        dict(name="A4_4pi_NP5_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=5, n_bg=1, sL=0.6, use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.45,
             n_starts=8, n_extra_global=2, seed=403, max_nfev=150, n_polish=5, deep_polish_nfev=1500,
             parent_name="A4_4pi_NP4_scat", embed_mode="nested",
             extra_pole_sets=[[1.021], [1.221], [1.371], [1.551], [1.741], [1.931], [2.151], [2.351]],
             pole_seed_list=[[0.97, 1.37, 1.50, 1.76, 2.08], [0.97, 1.48, 1.71, 1.78, 2.08]]),
        dict(name="A4_4pi_NP6_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=6, n_bg=1, sL=0.6, use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.45,
             n_starts=8, n_extra_global=2, seed=404, max_nfev=150, n_polish=5, deep_polish_nfev=1500,
             parent_name="A4_4pi_NP5_scat", embed_mode="nested",
             extra_pole_sets=[[1.021], [1.221], [1.351], [1.551], [1.781], [1.951], [2.181], [2.451]]),
        dict(name="A4_4pi_CDD_NP4_scat", axis="Axis4", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=4, n_bg=1, sL=0.6, model_type="cdd", use_scattering=True, scat_D=False, n_num_S=3, m3_S=0.45,
             n_starts=20, n_extra_global=4, seed=405, max_nfev=160, n_polish=5, deep_polish_nfev=1500,
             parent_name="A1_bb_full_NP3", embed_mode="dwave_seed", use_homotopy=True,
             pole_seed_list=[[0.97, 1.42, 1.75, 2.08], [0.97, 1.35, 1.68, 2.02]]),

        # --- Systematic sensitivity & multi-start convergence ---
        dict(name="S_bounded_0p5", axis="Sensitivity", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, bounded_scale=0.5, n_starts=32, n_extra_global=2, seed=501, max_nfev=120, n_polish=4),
        dict(name="S_bounded_1p5", axis="Sensitivity", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, bounded_scale=1.5, n_starts=32, n_extra_global=2, seed=502, max_nfev=120, n_polish=4),
        dict(name="Conv_NP3_64starts", axis="Convergence", branch="bb", fit_D_and_phase=True,
             nch=3, np_S=3, n_bg=1, sL=0.6, n_starts=64, n_extra_global=4, seed=601, max_nfev=120, n_polish=4),
    ]
    return specs


def _print_res(res, prefix="  "):
    poles_str = ", ".join(
        f"{p['M_MeV']:.0f}({p['Gamma_MeV']:.0f})[{p['BR_2body_1e5']:.0f}]"
        for p in res["poles_S"] if p["Gamma_MeV"] < 550
    )
    extra = ""
    if res["spec"].get("use_scattering"):
        bd = res["breakdown"]
        extra = f" [bes={bd['besiii_total']:.0f}, sc={bd['sc_S_ph']+bd['sc_S_eta']:.1f}]"
    wS = res["physics"].get("first_sheet_winding_S_wide")
    wS_str = f"{wS:.2f}" if wS is not None else "N/A"
    print(
        f"{prefix}[{res['name']:20s}] {res['elapsed_s']:5.1f}s | k={res['n_params']:2d}, N={res['n_data']:3d} | "
        f"chi2={res['chi2']:7.2f} ({res['chi2_dof']:.3f}) | BIC={res['BIC']:7.1f} | "
        f"wSw={wS_str} st={res.get('polish_status')}{extra} | poles={poles_str}",
        flush=True,
    )


def _save_ordered(results, specs, out_path):
    ordered = {sp["name"]: results[sp["name"]] for sp in specs if sp["name"] in results}
    with open(out_path, "w") as f:
        json.dump(ordered, f, indent=2)
    return len(ordered)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", nargs="*", default=None,
                        help="Optional subset of model names to run and merge into existing ablation_results.json")
    parser.add_argument("--skip-wave2", action="store_true",
                        help="Skip Stage-2 cross-model pollination wave.")
    args = parser.parse_args()

    t_start = time.time()
    specs = build_ablation_specs()
    spec_map = {s["name"]: s for s in specs}
    out_path = os.path.join(DATA_DIR, "ablation_results.json")

    results = {}
    if args.only and os.path.exists(out_path):
        with open(out_path) as f:
            results = json.load(f)
        target_names = set(args.only)
        for tn in target_names:
            results.pop(tn, None)
    else:
        target_names = set(spec_map.keys())

    # Pre-warm numba cache
    df_pi, df_kk, df_sc = load_datasets("bb")
    _m = CoupledChannelModel(df_pi, df_kk, df_sc, nch=3, np_S=3, np_D=3, n_bg=1, sL=0.6)
    _m.residuals(np.ones(_m.n_params) * 0.5)

    # ===== STAGE 1 (Wave 1): Dependency-ordered multi-start + nested + homotopy =====
    print("=== STAGE 1: Multi-start + nested + homotopy ablation ===", flush=True)
    pending = [s for s in specs if s["name"] in target_names]
    while pending:
        ready = [s for s in pending if not s.get("parent_name") or s["parent_name"] in results]
        if not ready:
            raise RuntimeError(f"Unresolved parent dependencies in {[s['name'] for s in pending]}")
        print(f"Wave ({len(ready)} models): {[s['name'] for s in ready]}", flush=True)
        wave_args = []
        for s in ready:
            p_info = None
            if s.get("parent_name"):
                pn = s["parent_name"]
                p_info = (spec_map[pn], results[pn]["theta"])
            wave_args.append((s, p_info, [], None))

        with ProcessPoolExecutor(max_workers=2) as ex:
            fut_map = {ex.submit(_run_one_spec, a): a[0]["name"] for a in wave_args}
            for fut in as_completed(fut_map):
                name = fut_map[fut]
                res = fut.result()
                results[name] = res
                _print_res(res, prefix="  [W1] ")
        _save_ordered(results, specs, out_path)
        done_names = {s["name"] for s in ready}
        pending = [s for s in pending if s["name"] not in done_names]

    # ===== STAGE 2 (Wave 2): Cross-model pollination & topological nested refinement =====
    if not args.skip_wave2 and not args.only:
        print("\n=== STAGE 2: Cross-model pollination & nested refinement ===", flush=True)
        peers_3ch = ["A1_bb_full_NP3", "Conv_NP3_64starts", "S_bounded_0p5", "S_bounded_1p5", "A3_3ch_sL0", "A1_rb_full_NP3"]
        w2a_jobs = []
        for nm in peers_3ch:
            sp = {**spec_map[nm], "n_starts": 0, "n_extra_global": 0, "n_polish": 4, "deep_polish_nfev": 1200}
            c_infos = [(spec_map[p], results[p]["theta"]) for p in peers_3ch if p != nm]
            if nm in ("A1_bb_full_NP3", "Conv_NP3_64starts"):
                c_infos.append((spec_map["A3_2ch"], results["A3_2ch"]["theta"]))
                c_infos.append((spec_map["A3_bg0"], results["A3_bg0"]["theta"]))
            w2a_jobs.append((sp, None, c_infos, results[nm]["theta"]))

        with ProcessPoolExecutor(max_workers=2) as ex:
            fut_map = {ex.submit(_run_one_spec, a): a[0]["name"] for a in w2a_jobs}
            for fut in as_completed(fut_map):
                nm = fut_map[fut]
                cand = fut.result()
                if _prefer_new(results[nm], cand):
                    print(f"  [W2a IMPROVED] {nm}: {results[nm]['chi2']:.2f} -> {cand['chi2']:.2f}", flush=True)
                    results[nm] = cand
                    _print_res(cand, prefix="    ")
        _save_ordered(results, specs, out_path)

        w2b_waves = [
            [
                ("A2_NP4", "A1_bb_full_NP3", ["A4_4pi_NP4_scat"]),
                ("A3_4ch", "A1_bb_full_NP3", []),
                ("A3_bg2", "A1_bb_full_NP3", []),
                ("A1_rb_full_NP5", "A1_rb_full_NP3", []),
                ("A2_CDD_NP3", None, ["A1_bb_full_NP3", "A3_3ch_sL0"]),
            ],
            [
                ("A2_NP5", "A2_NP4", []),
                ("A2_CDD_NP4", "A2_CDD_NP3", ["A2_NP4"]),
                ("A4_4pi_NP4_scat", None, ["A2_NP4"]),
                ("A4_rhorho_NP4_scat", "A2_NP4", ["A4_4pi_NP4_scat"]),
            ],
            [
                ("A2_NP6", "A2_NP5", []),
                ("A4_4pi_NP5_scat", "A4_4pi_NP4_scat", ["A2_NP5"]),
                ("A4_4pi_CDD_NP4_scat", None, ["A4_4pi_NP4_scat", "A2_CDD_NP4"]),
            ],
            [
                ("A4_4pi_NP6_scat", "A4_4pi_NP5_scat", ["A2_NP6"]),
            ],
        ]
        for w_idx, wave in enumerate(w2b_waves):
            jobs = []
            for nm, p_nm, c_list in wave:
                sp = {
                    **spec_map[nm], "n_starts": 0, "n_extra_global": 0, "n_polish": 5,
                    "deep_polish_nfev": 1500, "use_homotopy": False,
                }
                p_info = (spec_map[p_nm], results[p_nm]["theta"]) if p_nm else None
                c_infos = [(spec_map[cn], results[cn]["theta"]) for cn in c_list if cn in results]
                jobs.append((sp, p_info, c_infos, results[nm]["theta"]))
            with ProcessPoolExecutor(max_workers=2) as ex:
                fut_map = {ex.submit(_run_one_spec, a): a[0]["name"] for a in jobs}
                for fut in as_completed(fut_map):
                    nm = fut_map[fut]
                    cand = fut.result()
                    if _prefer_new(results[nm], cand):
                        print(f"  [W2b.{w_idx+1} IMPROVED] {nm}: {results[nm]['chi2']:.2f} -> {cand['chi2']:.2f}", flush=True)
                        results[nm] = cand
                        _print_res(cand, prefix="    ")
            _save_ordered(results, specs, out_path)

    n_saved = _save_ordered(results, specs, out_path)
    print(f"\nSaved {n_saved}/{len(specs)} models in {time.time()-t_start:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
