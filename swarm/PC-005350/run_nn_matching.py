#!/usr/bin/env python3
"""Stage 1: Reference RG-invariant Long-Yang DWPT calibration (LO..N3LO),
soft-cutoff nonperturbative potential matching (Lambda = 300..600 MeV)
over the DR Long-Yang validity domain T_lab <= 100 MeV (with held-out checks
both inside [1, 100] MeV and extrapolating to 120..200 MeV), WPC comparison,
direct-transfer failure test, Valderrama perturbative reexpansion check,
unitarity restoration, effective-range & deuteron observables, and numerical
convergence tables.
"""

from __future__ import annotations
import json
import math
import time
import numpy as np
from scipy.optimize import least_squares

import nn_eft as ne

NONPERT_CHS = ["1S0", "3S1-3D1", "1P1", "3P0", "3P1", "3P2-3F2"]
PERIPH_CHS = ["1D2", "3D2", "3D3-3G3", "1F3", "3F3"]
ALL_CHS = NONPERT_CHS + PERIPH_CHS

OBS_LABELS = {
    "1S0": ["1S0"],
    "3S1-3D1": ["3S1", "3D1", "e1"],
    "1P1": ["1P1"],
    "3P0": ["3P0"],
    "3P1": ["3P1"],
    "3P2-3F2": ["3P2", "3F2", "e2"],
    "1D2": ["1D2"],
    "3D2": ["3D2"],
    "3D3-3G3": ["3D3", "3G3", "e3"],
    "1F3": ["1F3"],
    "3F3": ["3F3"],
}

TLAB_EVAL = [1.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 50.0, 60.0, 75.0, 80.0, 100.0, 120.0, 125.0, 150.0, 175.0, 200.0]
# Primary matching domain: T_lab <= 100 MeV (matches arXiv:2402.15325 validity domain!)
TLAB_MATCH = [5.0, 15.0, 25.0, 35.0, 50.0, 75.0, 100.0]
# Disjoint held-out points inside [1, 100] MeV
TLAB_HOLDOUT_100 = [1.0, 10.0, 20.0, 30.0, 40.0, 60.0, 80.0]

LAMBDA_B = 600.0


def ekm_error(deltas_by_order: dict[int, np.ndarray], nu: int, tlabs: list[float], lam_b: float = LAMBDA_B) -> np.ndarray:
    """EKM (2015) order-by-order EFT truncation error estimate (deg) for order nu."""
    n_t = len(tlabs)
    d_obs = deltas_by_order[nu].shape[1]
    err = np.zeros((n_t, d_obs), dtype=float)
    for i, t in enumerate(tlabs):
        p = ne.p_on_from_tlab(t)
        Q = max(p, ne.M_PI) / lam_b
        for c in range(d_obs):
            d_orders = [deltas_by_order[k][i, c] for k in range(nu + 1)]
            terms = [Q ** (nu + 1) * abs(d_orders[0])]
            for k in range(1, nu + 1):
                terms.append((Q ** (nu + 1 - k)) * abs(d_orders[k] - d_orders[k - 1]))
            err[i, c] = max(terms)
    return err


def unwrap_to_ref(ph: np.ndarray, ref: np.ndarray) -> np.ndarray:
    out = ph.copy()
    for c in range(len(out)):
        diff = out[c] - ref[c]
        while diff < -90.0:
            out[c] += 180.0
            diff += 180.0
        while diff > 90.0:
            out[c] -= 180.0
            diff -= 180.0
    return out


def eval_soft_on_subset(cg: ne.ChannelGrid, V: np.ndarray, p_indices: list[int], ref_ph: np.ndarray | None = None):
    d_obs = 3 if cg.coupled else 1
    phs = np.zeros((len(p_indices), d_obs), dtype=float)
    Ts, Ss = [], []
    d1_pos = (cg.ch == "3S1-3D1")
    for k, pidx in enumerate(p_indices):
        p_on = cg.p_on_list[pidx]
        T = cg.solve_ls_on_shell(V, pidx)
        S = ne.s_from_t(T, p_on)
        ph = ne.phases_from_s(S, cg.coupled, d1_pos=d1_pos)
        if ref_ph is not None:
            ph = unwrap_to_ref(ph, ref_ph[k])
        phs[k] = ph
        Ts.append(T)
        Ss.append(S)
    return phs, Ts, Ss


def count_bound_states_and_deuteron(cg: ne.ChannelGrid, V_full: np.ndarray, compute_props: bool = False) -> tuple[int, dict]:
    """Extract the k-space block (0..N-1) and compute exact 2B bound states + deuteron properties."""
    N = cg.N
    M = cg.M
    if cg.coupled:
        idx = np.concatenate([np.arange(N), M + np.arange(N)])
        mu = np.concatenate([(cg.k**2) * cg.wk, (cg.k**2) * cg.wk])
        Tdiag = np.concatenate([(cg.k**2) / ne.M_N, (cg.k**2) / ne.M_N])
    else:
        idx = np.arange(N)
        mu = (cg.k**2) * cg.wk
        Tdiag = (cg.k**2) / ne.M_N
    V_k = V_full[np.ix_(idx, idx)]
    sq = np.sqrt(mu)
    H = np.diag(Tdiag) + sq[:, None] * V_k * sq[None, :]
    H = 0.5 * (H + H.T)
    evals, evecs = np.linalg.eigh(H)
    n_bound = int(np.sum(evals < -1e-6))
    info = {"n_bound": n_bound, "evals_neg": [float(e) for e in evals[evals < -1e-6]]}
    if compute_props and n_bound >= 1:
        b_idx = int(np.argmax(np.where(evals < -1e-6, evals, -1e30)))
        E_d = float(evals[b_idx])
        psi = evecs[:, b_idx] / sq
        u_k = psi[:N]
        w_k = psi[N:] if cg.coupled else np.zeros(N)
        if u_k[0] < 0:
            u_k = -u_k
            w_k = -w_k
        P_D = float(np.sum(mu[:N] * w_k**2))
        norm = float(np.sum(mu[:N] * (u_k**2 + w_k**2)))
        r_grid = np.linspace(0.01, 35.0, 700)
        dr = r_grid[1] - r_grid[0]
        kr = (cg.k[:, None] / ne.HBARC) * r_grid[None, :]
        k_fm = cg.k / ne.HBARC
        wk_fm = cg.wk / ne.HBARC
        pref = math.sqrt(2.0 / math.pi) * (ne.HBARC**1.5)
        j0 = np.sin(kr) / np.maximum(kr, 1e-12)
        j2 = (3.0 / np.maximum(kr, 1e-12) ** 2 - 1.0) * j0 - 3.0 * np.cos(kr) / np.maximum(kr, 1e-12) ** 2
        small = kr < 1e-3
        if np.any(small):
            j2[small] = kr[small] ** 2 / 15.0
            j0[small] = 1.0 - kr[small] ** 2 / 6.0
        u_r = r_grid * (((k_fm**2) * wk_fm * (u_k * pref)) @ j0)
        w_r = r_grid * (((k_fm**2) * wk_fm * (w_k * pref)) @ j2)
        n_r = float(np.sum(dr * (u_r**2 + w_r**2)))
        if u_r[200] < 0:
            u_r = -u_r
            w_r = -w_r
        r2_rel = float(np.sum(dr * r_grid**2 * (u_r**2 + w_r**2))) / n_r
        r_d = 0.5 * math.sqrt(r2_rel)
        Q_d = float(np.sum(dr * r_grid**2 * (math.sqrt(8.0) * u_r * w_r - w_r**2)) / (20.0 * n_r))
        gamma = math.sqrt(ne.M_N * abs(E_d)) / ne.HBARC
        mask = (r_grid >= 12.0) & (r_grid <= 22.0)
        rm = r_grid[mask]
        x = gamma * rm
        A_S_arr = u_r[mask] * np.exp(x)
        A_D_arr = w_r[mask] * np.exp(x) / (1.0 + 3.0 / x + 3.0 / x**2)
        A_S = float(np.median(A_S_arr))
        eta = float(np.median(A_D_arr / A_S_arr))
        info.update({
            "E_d_MeV": E_d,
            "P_D_pct": 100.0 * P_D / norm,
            "r_d_fm": r_d,
            "Q_d_fm2": Q_d,
            "A_S_fm12": A_S,
            "eta": eta,
        })
    return n_bound, info


def effective_range_params(ch: str, lam: float, ops: list[str], params: np.ndarray, order: int,
                           n_quad: int = 80, reg_kind: str = "exp6") -> tuple[float, float]:
    tlabs = [0.005, 0.02, 0.05, 0.1, 0.2]
    p_ons = [ne.p_on_from_tlab(t) for t in tlabs]
    cg = ne.ChannelGrid(ch, lam, n_quad=n_quad, reg_kind=reg_kind, p_on_list=p_ons)
    V = ne.build_soft_potential(cg, ops, params, order)
    p2_fm = np.array([(p / ne.HBARC) ** 2 for p in p_ons])
    y = np.zeros(len(tlabs))
    for i, p in enumerate(p_ons):
        T = cg.solve_ls_on_shell(V, i)
        S = ne.s_from_t(T, p)
        ph_deg = ne.phases_from_s(S, cg.coupled, d1_pos=(ch == "3S1-3D1"))[0]
        y[i] = (p / ne.HBARC) / math.tan(math.radians(ph_deg))
    coef = np.polyfit(p2_fm, y, 2)
    return float(-1.0 / coef[2]), float(2.0 * coef[1])


def pert_deuteron_energy(lam: float, lecs_3s1: dict[str, float], max_order: int, n_quad: int = 128) -> dict:
    cg = ne.ChannelGrid("3S1-3D1", lam, n_quad=n_quad, reg_kind="exp6", p_on_list=[])
    Vs = ne.build_ly_potentials(cg, lecs_3s1, max_order)
    k, wk = cg.k, cg.wk
    mu = np.concatenate([(k**2) * wk, (k**2) * wk])
    sq = np.sqrt(mu)
    Tdiag = np.concatenate([(k**2) / ne.M_N, (k**2) / ne.M_N])
    Hs = [0.5 * (sq[:, None] * Vs[nu] * sq[None, :] + (sq[:, None] * Vs[nu] * sq[None, :]).T) for nu in range(max_order + 1)]
    evals, evecs = np.linalg.eigh(np.diag(Tdiag) + Hs[0])
    neg_idx = np.where(evals < -1e-6)[0]
    d_idx = int(neg_idx[np.argmax(evals[neg_idx])])
    E0 = float(evals[d_idx])
    out = {0: E0}
    if max_order >= 1:
        v1 = evecs.T @ Hs[1] @ evecs
        out[1] = E0 + float(v1[d_idx, d_idx])
    if max_order >= 2:
        v2 = evecs.T @ Hs[2] @ evecs
        E2 = float(v2[d_idx, d_idx]) + sum(float(v1[d_idx, m] ** 2 / (E0 - evals[m])) for m in range(len(evals)) if m != d_idx)
        out[2] = out[1] + E2
    if max_order >= 3:
        v3 = evecs.T @ Hs[3] @ evecs
        E3 = float(v3[d_idx, d_idx]) + sum(2.0 * float(v2[d_idx, m] * v1[m, d_idx] / (E0 - evals[m])) for m in range(len(evals)) if m != d_idx)
        out[3] = out[2] + E3
    out["n_bound_LO"] = int(len(neg_idx))
    out["E_LO_all_neg"] = [float(evals[i]) for i in neg_idx]
    return out


def fit_soft_channel_reuse(
    cg: ne.ChannelGrid,
    order: int,
    op_names: list[str],
    idx_match: list[int],
    target_phases: np.ndarray,
    weights: np.ndarray,
    seeds: list[dict[str, float]],
) -> tuple[np.ndarray, dict]:
    """Fit soft-cutoff potential reusing precomputed ChannelGrid with physical-branch multi-start."""
    if not op_names:
        return np.array([]), {"n_bound": 0, "cost": 0.0, "binfo": {}, "phys_ok": True}
    scale_map = {"C": 1e-6, "D": 1e-11, "D_SD": 1e-12, "E": 1e-16, "E_PF": 1e-17, "F": 1e-21}
    scales = np.array([scale_map[op] for op in op_names], dtype=float)
    V_pi = ne.build_soft_potential(cg, [], np.array([]), order)
    cts = [cg.ct(op) for op in op_names]

    def residuals(x_sc):
        params = x_sc * scales
        V = V_pi.copy()
        for c_val, M_ct in zip(params, cts):
            V += c_val * M_ct
        phs, _, _ = eval_soft_on_subset(cg, V, idx_match, target_phases)
        return ((phs - target_phases) * weights).ravel()

    ch = cg.ch
    expected_nb = 1 if ch == "3S1-3D1" else 0
    best_phys = None
    best_any = None
    for sd in seeds:
        x0 = np.array([sd.get(op, 0.0) / scales[i] for i, op in enumerate(op_names)], dtype=float)
        # Skip wildly unnatural initial guesses
        if np.max(np.abs(x0)) > 200.0:
            continue
        sol = least_squares(residuals, x0, method="lm", ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=400)
        params = sol.x * scales
        V = V_pi.copy()
        for c_val, M_ct in zip(params, cts):
            V += c_val * M_ct
        nb, binfo = count_bound_states_and_deuteron(cg, V, compute_props=(ch == "3S1-3D1"))
        ok_phys = (nb == expected_nb)
        if ok_phys and ch == "3S1-3D1":
            # Physical deuteron window (allow wide range at LO, tighter at N2LO/N3LO)
            ed = binfo.get("E_d_MeV", 0.0)
            ok_phys = (-5.5 <= ed <= -0.8) if order <= 1 else (-3.2 <= ed <= -1.4)
        cand = (float(sol.cost), params, nb, binfo)
        if best_any is None or cand[0] < best_any[0]:
            best_any = cand
        if ok_phys and (best_phys is None or cand[0] < best_phys[0]):
            best_phys = cand
        # Early exit if already ultra-clean physical fit!
        if ok_phys and cand[0] < 0.05:
            break
    chosen = best_phys if best_phys is not None else best_any
    assert chosen is not None
    return chosen[1], {"n_bound": chosen[2], "cost": chosen[0], "binfo": chosen[3], "phys_ok": (best_phys is not None)}


def sum_ly_lecs(lecs: dict[str, float], max_order: int, ch: str) -> dict[str, float]:
    totals: dict[str, float] = {}
    for nu in range(max_order + 1):
        for lkey, opkey in ne.LY_ORDER_OPS[ch][nu]:
            if lkey in lecs:
                totals[opkey] = totals.get(opkey, 0.0) + lecs[lkey]
    return totals


def main():
    t0 = time.time()
    pwa = json.load(open("submission/PC-005350/data/pwa93_np.json"))["data"]
    out: dict = {"constants": {
        "hbarc": ne.HBARC, "m_n": ne.MN_N, "m_p": ne.MN_P, "m_N": ne.M_N,
        "g_A": ne.G_A, "f_pi": ne.F_PI, "m_pi": ne.M_PI,
        "c1_GeV1": ne.C1_RS * 1e3, "c3_GeV1": ne.C3_RS * 1e3, "c4_GeV1": ne.C4_RS * 1e3,
        "Lambda_b": LAMBDA_B,
        "tlab_match": TLAB_MATCH,
        "tlab_holdout_100": TLAB_HOLDOUT_100,
    }}

    idx_m = [TLAB_EVAL.index(t) for t in TLAB_MATCH]
    idx_h100 = [TLAB_EVAL.index(t) for t in TLAB_HOLDOUT_100]
    idx_100 = [i for i, t in enumerate(TLAB_EVAL) if t <= 100.0]
    idx_150 = [i for i, t in enumerate(TLAB_EVAL) if t <= 150.0]

    # 1. Quadrature convergence
    print("=== 1. Quadrature convergence (N_quad = 48, 64, 96, 128, 160) ===")
    quad_conv = {}
    for lam_test in [500.0, 2500.0]:
        quad_conv[f"{int(lam_test)}"] = {}
        for ch in ["1S0", "3S1-3D1", "3P0"]:
            lecs_160, _ = ne.calibrate_ly_channel(ch, lam_test, pwa, n_quad=160, max_order=3)
            ref_160 = ne.eval_ly_phases(ch, lam_test, lecs_160, [50.0, 150.0], max_order=3, n_quad=160)[3]
            rows = []
            for nq in [48, 64, 96, 128, 160]:
                lecs_n, _ = ne.calibrate_ly_channel(ch, lam_test, pwa, n_quad=nq, max_order=3)
                ph_n = ne.eval_ly_phases(ch, lam_test, lecs_n, [50.0, 150.0], max_order=3, n_quad=nq)[3]
                diff = float(np.max(np.abs(ph_n - ref_160)))
                rows.append({"n_quad": nq, "max_diff_deg": diff})
            quad_conv[f"{int(lam_test)}"][ch] = rows
            print(f"  Lam={lam_test:.0f} {ch:8s}: " + ", ".join(f"N={r['n_quad']}:{r['max_diff_deg']:.2e}" for r in rows))
    out["quadrature_convergence"] = quad_conv

    # 2. Reference RG-invariant Long-Yang DWPT calibration (Lambda_ref = 2500 MeV)
    NQ_REF = 128
    LAM_REF = 2500.0
    print(f"\n=== 2. Reference Long-Yang DWPT calibration (Lambda_ref = {LAM_REF:.0f} MeV, N={NQ_REF}) ===")
    ref_lecs, ref_phases, ref_tmat, ref_unitarity = {}, {}, {}, {}
    for ch in ALL_CHS:
        lecs = ne.calibrate_ly_channel(ch, LAM_REF, pwa, n_quad=NQ_REF, max_order=3)[0] if ch in NONPERT_CHS else {}
        ref_lecs[ch] = lecs
        ref_phases[ch] = ne.eval_ly_phases(ch, LAM_REF, lecs, TLAB_EVAL, max_order=3, n_quad=NQ_REF)
        ref_tmat[ch] = ne.eval_ly_t_matrices(ch, LAM_REF, lecs, TLAB_EVAL, max_order=3, n_quad=NQ_REF)
        udef = {}
        for nu in range(4):
            mx100 = 0.0
            mx200 = 0.0
            for i, t in enumerate(TLAB_EVAL):
                S = ne.s_from_t(ref_tmat[ch][nu][i], ne.p_on_from_tlab(t))
                d = float(np.max(np.abs(S.conj().T @ S - np.eye(S.shape[0]))))
                mx200 = max(mx200, d)
                if t <= 100.0:
                    mx100 = max(mx100, d)
            udef[str(nu)] = {"max_100": mx100, "max_200": mx200}
        ref_unitarity[ch] = udef
        pwa_arr = np.array([[pwa[lb][f"{t:g}"] for lb in OBS_LABELS[ch]] for t in TLAB_EVAL])
        r100 = [f"nu={nu}:{math.sqrt(float(np.mean((ref_phases[ch][nu][idx_100]-pwa_arr[idx_100])**2))):.3f}" for nu in range(4)]
        r150 = math.sqrt(float(np.mean((ref_phases[ch][3][idx_150] - pwa_arr[idx_150]) ** 2)))
        print(f"  {ch:8s}: RMS<=100MeV {', '.join(r100)} | RMS<=150(N3)={r150:.3f} | |S^dagS-I|(<=100)={udef['3']['max_100']:.3f}")

    # 2b. RG-invariance check across Lambda_ref (evaluated on T_lab <= 100 MeV!)
    print("\n=== 2b. RG-invariance check of reference DWPT (max|diff| <= 100 MeV vs 2500 MeV) ===")
    rg_check = {}
    for ch in NONPERT_CHS:
        rg_check[ch] = []
        for lr in [500.0, 1000.0, 1500.0, 2000.0, 2500.0, 3000.0, 4000.0]:
            nq = 96 if lr <= 2000.0 else (128 if lr <= 3000.0 else 160)
            lecs_r, _ = ne.calibrate_ly_channel(ch, lr, pwa, n_quad=nq, max_order=3)
            ph_r = ne.eval_ly_phases(ch, lr, lecs_r, TLAB_EVAL, max_order=3, n_quad=nq)
            d2 = float(np.max(np.abs(ph_r[2][idx_100] - ref_phases[ch][2][idx_100])))
            d3 = float(np.max(np.abs(ph_r[3][idx_100] - ref_phases[ch][3][idx_100])))
            d3_150 = float(np.max(np.abs(ph_r[3][idx_150] - ref_phases[ch][3][idx_150])))
            rg_check[ch].append({"Lambda": lr, "max_diff_N2LO_100": d2, "max_diff_N3LO_100": d3, "max_diff_N3LO_150": d3_150})
        print(f"  {ch:8s}: " + "  ".join(f"{int(r['Lambda'])}:({r['max_diff_N2LO_100']:.3f},{r['max_diff_N3LO_100']:.3f})" for r in rg_check[ch]))

    Ed_ref = pert_deuteron_energy(LAM_REF, ref_lecs["3S1-3D1"], max_order=3, n_quad=NQ_REF)
    print(f"  Perturbative deuteron E_d at Lam_ref=2500: LO={Ed_ref[0]:.4f}, N2LO={Ed_ref[2]:.4f}, N3LO={Ed_ref[3]:.4f} MeV (nb_LO={Ed_ref['n_bound_LO']})")

    out["reference_dwpt"] = {
        "Lambda_ref": LAM_REF, "n_quad": NQ_REF, "lecs": ref_lecs, "tlab_eval": TLAB_EVAL,
        "phases_deg": {ch: {str(nu): ref_phases[ch][nu].tolist() for nu in range(4)} for ch in ALL_CHS},
        "unitarity_defect": ref_unitarity,
        "rg_invariance_vs_2500": rg_check,
        "deuteron_pert_MeV": Ed_ref,
        "ekm_err_Lb600": {ch: {str(nu): ekm_error(ref_phases[ch], nu, TLAB_EVAL, 600.0).tolist() for nu in range(4)} for ch in ALL_CHS},
        "ekm_err_Lb500": {ch: {str(nu): ekm_error(ref_phases[ch], nu, TLAB_EVAL, 500.0).tolist() for nu in range(4)} for ch in ALL_CHS},
    }

    # Same-Lambda DWPT LECs for direct-transfer test and triton RS-PT comparison
    dwpt_soft_lecs = {}
    for ls in [400.0, 450.0, 500.0, 550.0, 600.0]:
        dwpt_soft_lecs[str(int(ls))] = {
            ch: ne.calibrate_ly_channel(ch, ls, pwa, n_quad=80, max_order=3)[0] for ch in NONPERT_CHS
        }
    out["dwpt_soft_lecs"] = dwpt_soft_lecs

    # 3. Direct-transfer failure test (T_lab <= 100 MeV and <= 150 MeV)
    print("\n=== 3. Direct-transfer failure test (DWPT LECs -> LS without refit) ===")
    p_eval = [ne.p_on_from_tlab(t) for t in TLAB_EVAL]
    all_idx = list(range(len(TLAB_EVAL)))
    direct_transfer = {}
    for ls in [450.0, 500.0]:
        dt = {}
        for ch in NONPERT_CHS:
            cg = ne.ChannelGrid(ch, ls, n_quad=80, p_on_list=p_eval)
            dt[ch] = {}
            for nu in [2, 3]:
                ops = ne.SOFT_OPS_LY[ch][nu]
                ekm = ekm_error(ref_phases[ch], nu, TLAB_EVAL, LAMBDA_B)
                p_ref = np.array([sum_ly_lecs(ref_lecs[ch], nu, ch).get(op, 0.0) for op in ops])
                ph_a, _, _ = eval_soft_on_subset(cg, ne.build_soft_potential(cg, ops, p_ref, nu), all_idx, ref_phases[ch][nu])
                p_same = np.array([sum_ly_lecs(dwpt_soft_lecs[str(int(ls))][ch], nu, ch).get(op, 0.0) for op in ops])
                ph_b, _, _ = eval_soft_on_subset(cg, ne.build_soft_potential(cg, ops, p_same, nu), all_idx, ref_phases[ch][nu])
                ea, eb = np.abs(ph_a - ref_phases[ch][nu]), np.abs(ph_b - ref_phases[ch][nu])
                dt[ch][str(nu)] = {
                    "ref2500_max_100": float(np.max(ea[idx_100])),
                    "ref2500_max_150": float(np.max(ea[idx_150])),
                    "ref2500_ratio_EKM_100": float(np.max(ea[idx_100] / np.maximum(ekm[idx_100], 0.02))),
                    "sameLam_max_100": float(np.max(eb[idx_100])),
                    "sameLam_max_150": float(np.max(eb[idx_150])),
                    "sameLam_ratio_EKM_100": float(np.max(eb[idx_100] / np.maximum(ekm[idx_100], 0.02))),
                }
            print(f"  Lam={ls:.0f} {ch:8s}: ref2500->LS(<=100) N2={dt[ch]['2']['ref2500_max_100']:.2f}, N3={dt[ch]['3']['ref2500_max_100']:.2f} ({dt[ch]['3']['ref2500_ratio_EKM_100']:.1f}x) | sameLam->LS N3={dt[ch]['3']['sameLam_max_100']:.2f} ({dt[ch]['3']['sameLam_ratio_EKM_100']:.1f}x)")
        direct_transfer[str(int(ls))] = dt
    out["direct_transfer"] = direct_transfer

    # 4. Matched soft-cutoff potentials (reuse ChannelGrid per (Lambda, ch)!)
    print("\n=== 4. Matched soft-cutoff potentials (exp6, Lambda=300..600 MeV, match T<=100 MeV) ===")
    NQ_SOFT = 80
    SOFT_LAMS = [300.0, 350.0, 400.0, 450.0, 500.0, 550.0, 600.0]
    soft_models = {}
    for ls in SOFT_LAMS:
        key = f"exp6_{int(ls)}"
        soft_models[key] = {"Lambda": ls, "reg_kind": "exp6", "orders": {str(nu): {"channels": {}, "lecs": {}, "deuteron": {}, "ere": {}} for nu in range(4)}}
        for ch in NONPERT_CHS:
            cg = ne.ChannelGrid(ch, ls, n_quad=NQ_SOFT, reg_kind="exp6", p_on_list=p_eval)
            prev_params: dict[str, float] = {}
            for nu in range(4):
                ops = ne.SOFT_OPS_LY[ch][nu]
                ekm6 = ekm_error(ref_phases[ch], nu, TLAB_EVAL, 600.0)
                ekm5 = ekm_error(ref_phases[ch], nu, TLAB_EVAL, 500.0)
                tgt_m = ref_phases[ch][nu][idx_m]
                # Use balanced weights: 1/max(EKM, floor) capped so mixing angles & tiny P-waves stay well-balanced
                w_m = 1.0 / np.maximum(ekm6[idx_m], 0.05)
                # Multi-start seeds: previous order, zero, physical S-wave guesses
                seeds = []
                if prev_params:
                    seeds.append(prev_params)
                if ch == "1S0":
                    seeds.append({"C": -6e-6})
                    seeds.append({"C": -8e-6})
                elif ch == "3S1-3D1":
                    seeds.append({"C": -5e-6})
                    seeds.append({"C": -7e-6})
                    seeds.append({"C": -3e-6})
                else:
                    seeds.append({})
                    seeds.append({"D": -5e-12})
                    seeds.append({"D": 5e-12})
                same_l = dwpt_soft_lecs.get(str(int(ls)), {}).get(ch, None)
                if same_l is not None:
                    seeds.append(sum_ly_lecs(same_l, nu, ch))
                params, fi = fit_soft_channel_reuse(cg, nu, ops, idx_m, tgt_m, w_m, seeds)
                prev_params = {op: float(val) for op, val in zip(ops, params)}
                ord_res = soft_models[key]["orders"][str(nu)]
                ord_res["lecs"][ch] = prev_params
                V_e = ne.build_soft_potential(cg, ops, params, nu)
                phs, Ts, Ss = eval_soft_on_subset(cg, V_e, all_idx, ref_phases[ch][nu])
                ea = np.abs(phs - ref_phases[ch][nu])
                t_rel_100 = []
                udef_s = 0.0
                for i, t in enumerate(TLAB_EVAL):
                    udef_s = max(udef_s, float(np.max(np.abs(Ss[i].conj().T @ Ss[i] - np.eye(Ss[i].shape[0])))))
                    if t <= 100.0:
                        denom = max(float(np.linalg.norm(ref_tmat[ch][nu][i])), 1e-12)
                        t_rel_100.append(float(np.linalg.norm(Ts[i] - ref_tmat[ch][nu][i]) / denom))
                pwa_arr = np.array([[pwa[lb][f"{t:g}"] for lb in OBS_LABELS[ch]] for t in TLAB_EVAL])
                ord_res["channels"][ch] = {
                    "phases_deg": phs.tolist(),
                    "max_err_100_deg": float(np.max(ea[idx_100])),
                    "rms_100_deg": float(np.sqrt(np.mean(ea[idx_100] ** 2))),
                    "max_err_holdout100_deg": float(np.max(ea[idx_h100])),
                    "rms_holdout100_deg": float(np.sqrt(np.mean(ea[idx_h100] ** 2))),
                    "max_err_150_deg": float(np.max(ea[idx_150])),
                    "max_err_200_deg": float(np.max(ea)),
                    "max_ratio_EKM600_100": float(np.max(ea[idx_100] / np.maximum(ekm6[idx_100], 0.02))),
                    "max_ratio_EKM500_100": float(np.max(ea[idx_100] / np.maximum(ekm5[idx_100], 0.02))),
                    "max_rel_T_100": float(max(t_rel_100)),
                    "rms_pwa93_100_deg": float(np.sqrt(np.mean((phs[idx_100] - pwa_arr[idx_100]) ** 2))),
                    "rms_pwa93_150_deg": float(np.sqrt(np.mean((phs[idx_150] - pwa_arr[idx_150]) ** 2))),
                    "unitarity_defect": udef_s,
                    "n_bound": fi["n_bound"],
                    "phys_ok": fi["phys_ok"],
                }
                if ch == "3S1-3D1":
                    ord_res["deuteron"] = fi["binfo"]
                if ch in ("1S0", "3S1-3D1"):
                    a_fm, r_fm = effective_range_params(ch, ls, ops, params, nu, n_quad=NQ_SOFT)
                    ord_res["ere"][ch] = {"a_fm": a_fm, "r_fm": r_fm}
        # Purely perturbative higher partial waves (ZERO free LECs!)
        for ch in PERIPH_CHS:
            cg = ne.ChannelGrid(ch, ls, n_quad=NQ_SOFT, reg_kind="exp6", p_on_list=p_eval)
            for nu in range(4):
                V_e = ne.build_soft_potential(cg, [], np.array([]), nu)
                phs, Ts, Ss = eval_soft_on_subset(cg, V_e, all_idx, ref_phases[ch][nu])
                ekm6 = ekm_error(ref_phases[ch], nu, TLAB_EVAL, 600.0)
                ea = np.abs(phs - ref_phases[ch][nu])
                pwa_arr = np.array([[pwa[lb][f"{t:g}"] for lb in OBS_LABELS[ch]] for t in TLAB_EVAL])
                soft_models[key]["orders"][str(nu)]["channels"][ch] = {
                    "phases_deg": phs.tolist(),
                    "max_err_100_deg": float(np.max(ea[idx_100])),
                    "rms_100_deg": float(np.sqrt(np.mean(ea[idx_100] ** 2))),
                    "max_ratio_EKM600_100": float(np.max(ea[idx_100] / np.maximum(ekm6[idx_100], 0.05))),
                    "rms_pwa93_100_deg": float(np.sqrt(np.mean((phs[idx_100] - pwa_arr[idx_100]) ** 2))),
                }
        print(f"  --- Lambda = {ls:.0f} MeV (exp6) ---")
        for nu in range(4):
            o = soft_models[key]["orders"][str(nu)]
            mxr = max(o["channels"][c]["max_ratio_EKM600_100"] for c in NONPERT_CHS)
            mxe = ",".join(f"{c}:{o['channels'][c]['max_err_100_deg']:.3f}" for c in NONPERT_CHS)
            ed = o["deuteron"].get("E_d_MeV", float("nan"))
            nb = o["deuteron"].get("n_bound", -1)
            print(f"    nu={nu}: <=100MeV {mxe} | max(err/EKM600)={mxr:.2f} | E_d={ed:.4f}(nb={nb})")

    # 5. Regulator-shape sensitivity at N3LO (exp4, exp8, dipole2 at 450, 500 MeV)
    print("\n=== 5. Regulator-shape sensitivity at N3LO (exp4, exp8, dipole2) ===")
    for reg_kind in ["exp4", "exp8", "dipole2"]:
        for ls in [450.0, 500.0]:
            key = f"{reg_kind}_{int(ls)}"
            soft_models[key] = {"Lambda": ls, "reg_kind": reg_kind, "orders": {"3": {"channels": {}, "lecs": {}, "deuteron": {}, "ere": {}}}}
            ord_res = soft_models[key]["orders"]["3"]
            nq = 96 if reg_kind == "dipole2" else NQ_SOFT
            for ch in NONPERT_CHS:
                cg = ne.ChannelGrid(ch, ls, n_quad=nq, reg_kind=reg_kind, p_on_list=p_eval)
                ops = ne.SOFT_OPS_LY[ch][3]
                ekm6 = ekm_error(ref_phases[ch], 3, TLAB_EVAL, 600.0)
                w_m = 1.0 / np.maximum(ekm6[idx_m], 0.05)
                seeds = [soft_models[f"exp6_{int(ls)}"]["orders"]["3"]["lecs"][ch], {"C": -5e-6} if "C" in ops else {"D": -5e-12}]
                params, fi = fit_soft_channel_reuse(cg, 3, ops, idx_m, ref_phases[ch][3][idx_m], w_m, seeds)
                ord_res["lecs"][ch] = {op: float(val) for op, val in zip(ops, params)}
                V_e = ne.build_soft_potential(cg, ops, params, 3)
                phs, _, _ = eval_soft_on_subset(cg, V_e, all_idx, ref_phases[ch][3])
                ea = np.abs(phs - ref_phases[ch][3])
                ord_res["channels"][ch] = {
                    "max_err_100_deg": float(np.max(ea[idx_100])),
                    "rms_100_deg": float(np.sqrt(np.mean(ea[idx_100] ** 2))),
                    "max_ratio_EKM600_100": float(np.max(ea[idx_100] / np.maximum(ekm6[idx_100], 0.02))),
                    "n_bound": fi["n_bound"],
                }
                if ch == "3S1-3D1":
                    ord_res["deuteron"] = fi["binfo"]
                if ch in ("1S0", "3S1-3D1"):
                    a_fm, r_fm = effective_range_params(ch, ls, ops, params, 3, n_quad=nq, reg_kind=reg_kind)
                    ord_res["ere"][ch] = {"a_fm": a_fm, "r_fm": r_fm}
            mxr = max(ord_res["channels"][c]["max_ratio_EKM600_100"] for c in NONPERT_CHS)
            print(f"  {key:12s}: max(err/EKM600)={mxr:.2f} | E_d={ord_res['deuteron'].get('E_d_MeV', float('nan')):.4f} | " +
                  ",".join(f"{c}:{ord_res['channels'][c]['max_err_100_deg']:.3f}" for c in NONPERT_CHS))
    out["soft_models"] = soft_models

    # 6. WPC Q^3 baseline comparison (missing promoted contacts in 1S0, 3P0, 3P2-3F2)
    print("\n=== 6. WPC Q^3 baseline comparison vs LY N3LO DWPT (T_lab <= 100 MeV) ===")
    wpc_comp = {}
    for ls in [450.0, 500.0]:
        wpc_comp[str(int(ls))] = {}
        for ch in ["1S0", "3P0", "3P2-3F2"]:
            cg = ne.ChannelGrid(ch, ls, n_quad=NQ_SOFT, p_on_list=p_eval)
            ops_wpc = ne.SOFT_OPS_WPC_Q3[ch]
            ekm6 = ekm_error(ref_phases[ch], 3, TLAB_EVAL, 600.0)
            w_m = 1.0 / np.maximum(ekm6[idx_m], 0.05)
            init_w = {k: v for k, v in soft_models[f"exp6_{int(ls)}"]["orders"]["3"]["lecs"][ch].items() if k in ops_wpc}
            params, fi = fit_soft_channel_reuse(cg, 3, ops_wpc, idx_m, ref_phases[ch][3][idx_m], w_m, [init_w, {}])
            V_e = ne.build_soft_potential(cg, ops_wpc, params, 3)
            phs, _, _ = eval_soft_on_subset(cg, V_e, all_idx, ref_phases[ch][3])
            ea = np.abs(phs - ref_phases[ch][3])
            wpc_comp[str(int(ls))][ch] = {
                "ops": ops_wpc,
                "max_err_100_deg": float(np.max(ea[idx_100])),
                "rms_100_deg": float(np.sqrt(np.mean(ea[idx_100] ** 2))),
                "max_ratio_EKM600_100": float(np.max(ea[idx_100] / np.maximum(ekm6[idx_100], 0.02))),
                "n_bound": fi["n_bound"],
            }
            ly_e = soft_models[f"exp6_{int(ls)}"]["orders"]["3"]["channels"][ch]["max_err_100_deg"]
            print(f"  Lam={ls:.0f} {ch:8s}: WPC max={wpc_comp[str(int(ls))][ch]['max_err_100_deg']:.3f} ({wpc_comp[str(int(ls))][ch]['max_ratio_EKM600_100']:.2f}x EKM) vs LY max={ly_e:.3f}")
    out["wpc_comparison"] = wpc_comp

    # 7. Valderrama (2019/2025) perturbative reexpansion test on matched soft potential
    print("\n=== 7. Valderrama-style DWPT reexpansion of matched soft potential (T_lab <= 100 MeV) ===")
    val_check = {}
    for ls in [450.0, 500.0]:
        vc = {}
        for ch in NONPERT_CHS:
            cg = ne.ChannelGrid(ch, ls, n_quad=NQ_SOFT, p_on_list=p_eval)
            Vs_cum = []
            for nu in range(4):
                ops = ne.SOFT_OPS_LY[ch][nu]
                lnu = soft_models[f"exp6_{int(ls)}"]["orders"][str(nu)]["lecs"][ch]
                Vs_cum.append(ne.build_soft_potential(cg, ops, np.array([lnu[op] for op in ops]), nu))
            V_split = [Vs_cum[0], Vs_cum[1] - Vs_cum[0], Vs_cum[2] - Vs_cum[1], Vs_cum[3] - Vs_cum[2]]
            ph_iter, _, _ = eval_soft_on_subset(cg, Vs_cum[3], all_idx, ref_phases[ch][3])
            ph_reexp = np.zeros_like(ph_iter)
            for i, p in enumerate(p_eval):
                Tl = cg.solve_dwpt_on_shell(V_split, i)
                ph_reexp[i] = sum(ne.pert_phases_from_t_list(Tl, p, cg.coupled, d1_pos=(ch == "3S1-3D1")))
            d = np.abs(ph_iter - ph_reexp)
            ekm6 = ekm_error(ref_phases[ch], 3, TLAB_EVAL, 600.0)
            vc[ch] = {
                "max_diff_100_deg": float(np.max(d[idx_100])),
                "rms_diff_100_deg": float(np.sqrt(np.mean(d[idx_100] ** 2))),
                "max_ratio_EKM600_100": float(np.max(d[idx_100] / np.maximum(ekm6[idx_100], 0.02))),
                "max_diff_150_deg": float(np.max(d[idx_150])),
            }
            print(f"  Lam={ls:.0f} {ch:8s}: max|iter-DWPT_reexp|(<=100)={vc[ch]['max_diff_100_deg']:.3f} ({vc[ch]['max_ratio_EKM600_100']:.2f}x EKM)")
        val_check[str(int(ls))] = vc
    out["valderrama_reexpansion"] = val_check

    out_path = "submission/PC-005350/data/nn_results.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
