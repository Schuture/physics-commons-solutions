#!/usr/bin/env python3
"""
Exp 3 (revised, fine convergence-tested grids + continuous polish): Linear coupling
between eMTI and WHFI for a horizontally magnetized stratified atmosphere
(B_0 = B_0 e_x perp g, grad T_0) with an externally imposed parallel heat flux q_par (eps_q).
"""
from __future__ import annotations
import json, os, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import minimize, minimize_scalar
import stratified_vlasov as sv

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exp3_coupling.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)


def _physics_seeds(p: sv.PlasmaParams, kp: float, ky: float, psi: float = 0.0) -> list[complex]:
    beta = p.beta_e
    inv_LT = 1.0 / p.L_T if (p.include_strat and np.isfinite(p.L_T)) else 0.0
    inv_H = 1.0 / p.H if (p.include_strat and np.isfinite(p.L_T)) else 0.0
    eps_q = p.eps_q if p.q_model == "krook" else 0.0
    k_mag = np.hypot(kp, ky)
    w_wh = abs(kp) * k_mag / beta
    seeds = [
        (-w_wh if kp < 0 else w_wh) + 1j * max(0.15 * abs(eps_q), 0.2 * w_wh, 1e-5),
        (w_wh if kp < 0 else -w_wh) + 1j * max(0.15 * abs(eps_q), 0.2 * w_wh, 1e-5),
    ]
    if inv_LT > 0 and abs(ky) > 0:
        wTe = -0.5 * ky * np.cos(psi) * inv_LT
        wPe = -0.5 * ky * np.cos(psi) * inv_H
        g112 = np.sqrt(0.5 * np.sqrt(np.pi) * (wTe**2 / max(abs(kp), 1e-6)) * abs(0.5 * wTe - wPe))
        seeds.extend([
            (-1.0 + 1j) * g112, (+1.0 + 1j) * g112,
            -0.5 * abs(wTe) + 1j * max(0.5 * abs(wTe), g112),
            0.2 * abs(wTe) + 1j * max(0.5 * abs(wTe), g112),
        ])
    elif p.q_model == "core_strahl":
        seeds.extend([0.001 + 0.003j, -0.001 + 0.002j])
    return seeds


def eval_root_fast(p: sv.PlasmaParams, kp: float, ky: float, psi: float = 0.0,
                   cont_seeds: list[complex] | None = None,
                   full_fallback: bool = False, max_muller: int = 12) -> tuple[complex, float] | None:
    best = None
    if cont_seeds:
        for s0 in cont_seeds:
            if s0 is None or abs(s0) < 1e-10:
                continue
            ws, sv_v = sv.solve_root(s0, kp, ky, psi, p, min_abs_w=1e-7,
                                     max_muller=max_muller, use_hybr=False)
            if sv_v < 1e-7 and abs(ws.real) < 1.5 and 0.0 < ws.imag < 0.5:
                if best is None or ws.imag > best[0].imag:
                    best = (ws, sv_v)
        if best is not None and not full_fallback:
            # Always probe opposite-sign Re(w) & high-k_par drift seed so continuation never stays trapped on a slower branch
            probes = [-best[0].real + 1j * best[0].imag]
            if p.include_strat and np.isfinite(p.L_T) and abs(ky) > 0:
                wTe_abs = 0.5 * abs(ky) / p.L_T
                probes.append(-0.5 * wTe_abs + 1j * max(0.5 * wTe_abs, best[0].imag))
            for wp in probes:
                w2, s2 = sv.solve_root(wp, kp, ky, psi, p, min_abs_w=1e-7,
                                       max_muller=max_muller, use_hybr=False)
                if s2 < 1e-7 and abs(w2.real) < 1.5 and w2.imag > best[0].imag:
                    best = (w2, s2)
            return best

    for w0 in _physics_seeds(p, kp, ky, psi):
        if abs(w0) < 1e-10:
            continue
        ws, sv_v = sv.solve_root(w0, kp, ky, psi, p, min_abs_w=max(1e-7, 0.005 * abs(w0)),
                                 max_muller=max_muller + 4, use_hybr=False)
        if sv_v < 1e-7 and abs(ws.real) < 1.5 and 0.0 < ws.imag < 0.5:
            if best is None or ws.imag > best[0].imag:
                best = (ws, sv_v)
    return best


def eval_at_k(p: sv.PlasmaParams, kp: float, ky: float, psi: float = 0.0,
              extra_seeds: list[complex] | None = None, want_ql: bool = True,
              max_muller: int = 24) -> dict | None:
    best = eval_root_fast(p, kp, ky, psi=psi, cont_seeds=extra_seeds, full_fallback=True, max_muller=16)
    if best is None:
        return None
    w, sv_v = sv.solve_root(best[0], kp, ky, psi, p, min_abs_w=1e-7, max_muller=max_muller, use_hybr=True)
    if sv_v >= 1e-7 or w.imag <= 0:
        w, sv_v = best
    diag = sv.eigenmode_diagnostics(w, kp, ky, psi, p)
    ky_signed = ky * np.cos(psi)
    res = {
        "kp": float(kp), "ky": float(ky), "wr": float(w.real), "wi": float(w.imag), "sv": float(sv_v),
        "vph_par": diag["vph_par"],
        "vph_y": float(w.real / ky_signed) if abs(ky_signed) > 1e-12 else float("nan"),
        "P_RH_B": diag["P_RH_B"], "P_RH_B_phys": diag["P_RH_B_phys"],
        "B_par_frac": diag["B_par_frac"], "E_par_frac": diag["E_par_frac"],
        "drive_emax_over_em": diag["drive_emax_over_em"], "drive_eq_over_em": diag["drive_eq_over_em"],
        "pow_buoy": diag["pow_buoy"], "pow_em": diag["pow_em"],
    }
    if want_ql and p.q_model != "core_strahl" and w.imag > 0:
        ql = sv.ql_heat_flux_rate(w, kp, ky, psi, p)
        res.update({k: ql[k] for k in ["dq_par_dt", "dq_par_dt_from_max", "dq_par_dt_from_hf",
                                       "dKpar_dt", "dKperp_dt", "energy_cons_err"]})
    return res


def _polish_2d_and_edges(p: sv.PlasmaParams, kp0: float, ky0: float, w0: complex,
                         kp_bounds: tuple[float, float], ky_bounds: tuple[float, float]) -> tuple[float, float, complex, float]:
    kp_lo, kp_hi = kp_bounds
    ky_lo, ky_hi = ky_bounds
    best_kp, best_ky, best_w = kp0, ky0, w0

    # Local 3x3 refinement at step 0.04
    for dkp_s in (-0.04, 0.0, 0.04):
        for dky_s in ((-0.04, 0.0, 0.04) if ky_hi > ky_lo + 1e-5 else (0.0,)):
            kp_t = float(np.clip(kp0 + dkp_s, kp_lo, kp_hi))
            ky_t = float(np.clip(ky0 + dky_s, ky_lo, ky_hi))
            if abs(kp_t) < 1e-3 or (ky_t == 0.0 and p.q_model == "none"):
                continue
            ws, svv = sv.solve_root(best_w, kp_t, ky_t, 0.0, p, min_abs_w=1e-7, max_muller=10, use_hybr=False)
            if svv < 1e-8 and abs(ws.real) < 1.5 and 0.0 < ws.imag < 0.5 and ws.imag > best_w.imag:
                best_kp, best_ky, best_w = kp_t, ky_t, ws

    state = {"w": best_w, "best": (best_kp, best_ky, best_w)}

    def eval_pt(kp: float, ky: float) -> float:
        if kp < kp_lo or kp > kp_hi or ky < ky_lo or ky > ky_hi or abs(kp) < 1e-3:
            return 1.0
        # Avoid 0 < ky < 0.05 where k_perp rho_i is not >> 1 for ion_strat_closure
        if p.include_strat and np.isfinite(p.L_T) and 0.0 < ky < 0.05:
            return 1.0
        ws, svv = sv.solve_root(state["w"], kp, ky, 0.0, p, min_abs_w=1e-7, max_muller=10, use_hybr=False)
        if svv < 1e-8 and abs(ws.real) < 1.5 and 0.0 < ws.imag < 0.5:
            state["w"] = ws
            if ws.imag > state["best"][2].imag:
                state["best"] = (kp, ky, ws)
            return -ws.imag
        return 1.0

    kp_s, ky_s, _ = state["best"]
    if ky_hi > ky_lo + 1e-5:
        dkp = 0.025 if kp_s + 0.025 <= kp_hi else -0.025
        dky = 0.025 if ky_s + 0.025 <= ky_hi else -0.025
        simplex = np.array([[kp_s, ky_s], [kp_s + dkp, ky_s], [kp_s, ky_s + dky]])
        minimize(lambda x: eval_pt(float(x[0]), float(x[1])), [kp_s, ky_s], method="Nelder-Mead",
                 options={"xatol": 3e-4, "fatol": 1e-7, "maxiter": 38, "initial_simplex": simplex})
    else:
        minimize_scalar(lambda x: eval_pt(float(x), float(ky_lo)),
                        bounds=(max(kp_lo, kp_s - 0.12), min(kp_hi, kp_s + 0.12)),
                        method="bounded", options={"xatol": 3e-4, "maxiter": 18})

    kp_b, ky_b, w_b = state["best"]
    for ky_edge in (ky_lo, ky_hi):
        if abs(ky_b - ky_edge) < 0.03 and ky_hi > ky_lo + 1e-5 and (ky_edge > 0.0 or p.q_model != "none"):
            state["w"] = w_b
            minimize_scalar(lambda x: eval_pt(float(x), float(ky_edge)),
                            bounds=(max(kp_lo, kp_b - 0.12), min(kp_hi, kp_b + 0.12)),
                            method="bounded", options={"xatol": 3e-4, "maxiter": 18})
    kp_b, ky_b, w_b = state["best"]
    for kp_edge in (kp_lo, kp_hi):
        if abs(kp_b - kp_edge) < 0.03 and ky_hi > ky_lo + 1e-5:
            state["w"] = w_b
            minimize_scalar(lambda y: eval_pt(float(kp_edge), float(y)),
                            bounds=(max(ky_lo, ky_b - 0.12), min(ky_hi, ky_b + 0.12)),
                            method="bounded", options={"xatol": 3e-4, "maxiter": 18})

    kp_b, ky_b, w_b = state["best"]
    w_f, sv_f = sv.solve_root(w_b, kp_b, ky_b, 0.0, p, min_abs_w=1e-7, max_muller=24, use_hybr=True)
    if sv_f < 1e-7 and w_f.imag > 0:
        w_b = w_f
    return float(kp_b), float(ky_b), w_b, float(sv_f)


def find_peak_fine(p: sv.PlasmaParams, kpg: np.ndarray, kyg: np.ndarray,
                   polish: bool = True, want_ql: bool = True,
                   kp_bounds: tuple[float, float] | None = None,
                   ky_bounds: tuple[float, float] | None = None) -> dict:
    nkp, nky = len(kpg), len(kyg)
    wi_grid = np.zeros((nkp, nky), dtype=np.float64)
    w_grid = np.full((nkp, nky), np.nan + 0j, dtype=np.complex128)

    neg_idx = [i for i, v in enumerate(kpg) if v < 0]
    pos_idx = [i for i, v in enumerate(kpg) if v > 0]
    for idx_list in (neg_idx, pos_idx):
        prev_row: list[complex | None] = [None] * nky
        for i in idx_list:
            kp = float(kpg[i])
            prev_w: complex | None = None
            for j, ky in enumerate(kyg):
                if ky == 0.0 and p.q_model == "none":
                    continue
                seeds = [s for s in (prev_w, prev_row[j]) if s is not None]
                res = eval_root_fast(p, kp, float(ky), cont_seeds=seeds, max_muller=11)
                if res is not None and res[0].imag > 0:
                    w_grid[i, j] = res[0]
                    wi_grid[i, j] = res[0].imag
                    prev_w = res[0]
                    prev_row[j] = res[0]
                else:
                    prev_w = None

    if np.max(wi_grid) <= 0.0:
        return {"kp": float("nan"), "ky": float("nan"), "wr": float("nan"), "wi": 0.0,
                "on_ky_edge": False, "on_kp_edge": False}

    ii, jj = np.unravel_index(int(np.argmax(wi_grid)), wi_grid.shape)
    kp0, ky0, w0 = float(kpg[ii]), float(kyg[jj]), complex(w_grid[ii, jj])
    kp_min_pos = 0.02 if kp_bounds is not None else float(np.min(np.abs(kpg)))
    kp_max_abs = max(abs(kp_bounds[0]), abs(kp_bounds[1])) if kp_bounds is not None else float(np.max(np.abs(kpg)))
    ky_lo_b, ky_hi_b = ky_bounds if ky_bounds is not None else (float(np.min(kyg)), float(np.max(kyg)))

    if polish:
        kpb = (-kp_max_abs, -kp_min_pos) if kp0 < 0 else (kp_min_pos, kp_max_abs)
        if kp_bounds is not None:
            kpb = (max(kpb[0], kp_bounds[0]), min(kpb[1], kp_bounds[1]))
        kp_b, ky_b, w_b, sv_b = _polish_2d_and_edges(p, kp0, ky0, w0, kpb, (ky_lo_b, ky_hi_b))
    else:
        kp_b, ky_b, w_b, sv_b = kp0, ky0, w0, sv.min_sv(w0, kp0, ky0, 0.0, p)

    diag = sv.eigenmode_diagnostics(w_b, kp_b, ky_b, 0.0, p)
    out_d = {
        "kp": kp_b, "ky": ky_b, "wr": float(w_b.real), "wi": float(w_b.imag), "sv": float(sv_b),
        "vph_par": diag["vph_par"],
        "vph_y": float(w_b.real / ky_b) if ky_b > 1e-12 else float("nan"),
        "P_RH_B": diag["P_RH_B"], "P_RH_B_phys": diag["P_RH_B_phys"],
        "B_par_frac": diag["B_par_frac"], "E_par_frac": diag["E_par_frac"],
        "drive_emax_over_em": diag["drive_emax_over_em"], "drive_eq_over_em": diag["drive_eq_over_em"],
        "pow_buoy": diag["pow_buoy"], "pow_em": diag["pow_em"],
        "on_ky_edge": bool(abs(ky_b - ky_hi_b) < 2e-3),
        "on_kp_edge": bool(abs(abs(kp_b) - kp_max_abs) < 2e-3),
    }
    if want_ql and p.q_model != "core_strahl" and w_b.imag > 0:
        ql = sv.ql_heat_flux_rate(w_b, kp_b, ky_b, 0.0, p)
        out_d.update({k: ql[k] for k in ["dq_par_dt", "dq_par_dt_from_max", "dq_par_dt_from_hf",
                                         "dKpar_dt", "dKperp_dt", "energy_cons_err"]})
    return out_d


def _run_ablation_case(args):
    name, beta, LT, eb_list = args
    t_s = time.time()
    kpg_pos = np.array([0.20, 0.58, 0.65, 0.75, 0.80])
    kpg_all = np.concatenate([-kpg_pos[::-1], kpg_pos])
    kyg = np.array([0.0, 0.25, 0.50, 0.75, 0.80])
    kyg_noq = np.array([0.0, 0.40, 0.80])
    kpg_noq = np.array([-0.75, -0.50, -0.25, 0.25, 0.50, 0.75])

    p_e = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="none",
                          ion_model="unmagnetized_kinetic", N_e=5)
    r_emti = find_peak_fine(p_e, kpg_pos, kyg[1:], polish=True, want_ql=True,
                            kp_bounds=(0.05, 0.80), ky_bounds=(0.05, 0.80))
    rows = []
    for eb in eb_list:
        eq = eb / beta
        if eb == 0.0:
            rows.append({
                "eps_q_beta": 0.0, "eps_q": 0.0, "eMTI_only": r_emti,
                "WHFI_only": {"wi": 0.0}, "coupled_no_qgrad": r_emti, "coupled_full": r_emti,
                "synergy_vs_max": 1.0, "synergy_vs_sum": 1.0,
            })
            continue
        p_w = sv.PlasmaParams(beta_e=beta, q_model="krook", eps_q=eq,
                              ion_model="unmagnetized_kinetic", N_e=5)
        p_cn = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="krook", eps_q=eq,
                               include_q_grad=False, ion_model="unmagnetized_kinetic", N_e=5)
        p_cf = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="krook", eps_q=eq,
                               include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
        rw = find_peak_fine(p_w, kpg_pos, np.array([0.0]), polish=True, want_ql=True,
                            kp_bounds=(0.02, 0.80), ky_bounds=(0.0, 0.0))
        rcn = find_peak_fine(p_cn, kpg_noq, kyg_noq, polish=False, want_ql=False,
                             kp_bounds=(-0.80, 0.80), ky_bounds=(0.0, 0.80))
        rcf = find_peak_fine(p_cf, kpg_all, kyg, polish=True, want_ql=True,
                             kp_bounds=(-0.80, 0.80), ky_bounds=(0.0, 0.80))
        if np.isfinite(rcf["kp"]):
            we_same = eval_at_k(p_e, abs(rcf["kp"]), rcf["ky"], want_ql=False) if rcf["ky"] > 0 else None
            ww_same = eval_at_k(p_w, rcf["kp"], rcf["ky"], want_ql=False)
            g_e_s = we_same["wi"] if we_same else 0.0
            g_w_s = ww_same["wi"] if ww_same else 0.0
        else:
            g_e_s, g_w_s = 0.0, 0.0
        g_max = max(r_emti["wi"], rw["wi"], 1e-30)
        g_sum = max(r_emti["wi"] + rw["wi"], 1e-30)
        rows.append({
            "eps_q_beta": eb, "eps_q": eq,
            "eMTI_only": r_emti, "WHFI_only": rw,
            "coupled_no_qgrad": rcn, "coupled_full": rcf,
            "eMTI_at_coupled_k": float(g_e_s),
            "WHFI_at_coupled_k": float(g_w_s),
            "synergy_vs_max": float(rcf["wi"] / g_max),
            "synergy_vs_sum": float(rcf["wi"] / g_sum),
            "qgrad_effect_rel": float((rcf["wi"] - rcn["wi"]) / max(rcf["wi"], 1e-30)),
        })

    # Unconstrained global interior optima at eb = 2.0 (starting directly from box peaks!)
    r2 = next(r for r in rows if r["eps_q_beta"] == 2.0)
    p_cf2 = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="krook", eps_q=2.0/beta,
                            include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
    if LT < 200.0:
        kp_ue, ky_ue, w_ue, sv_ue = _polish_2d_and_edges(
            p_e, r_emti["kp"], r_emti["ky"], r_emti["wr"] + 1j * r_emti["wi"],
            (0.05, 1.40), (0.05, 2.20))
        rc2 = r2["coupled_full"]
        kp_uc, ky_uc, w_uc, sv_uc = _polish_2d_and_edges(
            p_cf2, rc2["kp"], rc2["ky"], rc2["wr"] + 1j * rc2["wi"],
            (-1.40, -0.05), (0.0, 2.20))
        d_ue = sv.eigenmode_diagnostics(w_ue, kp_ue, ky_ue, 0.0, p_e)
        d_uc = sv.eigenmode_diagnostics(w_uc, kp_uc, ky_uc, 0.0, p_cf2)
        ql_uc = sv.ql_heat_flux_rate(w_uc, kp_uc, ky_uc, 0.0, p_cf2)
        ue = {"kp": kp_ue, "ky": ky_ue, "wr": float(w_ue.real), "wi": float(w_ue.imag),
              "P_RH_B_phys": d_ue["P_RH_B_phys"], "B_par_frac": d_ue["B_par_frac"]}
        uc = {"kp": kp_uc, "ky": ky_uc, "wr": float(w_uc.real), "wi": float(w_uc.imag),
              "P_RH_B_phys": d_uc["P_RH_B_phys"], "B_par_frac": d_uc["B_par_frac"],
              "dq_par_dt": ql_uc["dq_par_dt"]}
    else:
        ue = r_emti
        uc = r2["coupled_full"]
    uw = r2["WHFI_only"]
    uncon = {
        "eps_q_beta": 2.0, "eMTI_only": ue, "WHFI_only": uw, "coupled_full": uc,
        "synergy_vs_max": float(uc["wi"] / max(ue["wi"], uw["wi"], 1e-30)),
        "synergy_vs_sum": float(uc["wi"] / max(ue["wi"] + uw["wi"], 1e-30)),
    }
    print(f"  [worker done] {name} in {time.time()-t_s:.1f}s", flush=True)
    return name, rows, uncon


def main():
    t0 = time.time()
    out = {}

    print("=== Exp 3-1: Fine convergence-tested 4-way ablations (2-core parallel) ===", flush=True)
    cases = [
        ("C1_b40_LT15",   40.0,   15.0, [0.0, 0.5, 2.0]),
        ("C2_b100_LT25",  100.0,  25.0, [0.0, 0.5, 1.0, 2.0, 4.0]),
        ("C3_b1000_LT80", 1000.0, 80.0, [0.0, 0.5, 2.0]),
        ("U0_b100_LT300", 100.0, 300.0, [0.0, 2.0]),
    ]
    ablations = {}
    unconstrained = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for name, rows, uncon in ex.map(_run_ablation_case, cases):
            ablations[name] = rows
            unconstrained[name] = uncon
            r0 = rows[0]["eMTI_only"]
            print(f"\n  [{name}] eMTI box: wi={r0['wi']:.5e} at ({r0['kp']:+.4f},{r0['ky']:.4f}) edge={r0['on_ky_edge']}", flush=True)
            for r in rows:
                if r["eps_q_beta"] == 0.0:
                    continue
                rw, rcn, rcf = r["WHFI_only"], r["coupled_no_qgrad"], r["coupled_full"]
                print(f"    eb={r['eps_q_beta']:3.1f}: WHFI={rw['wi']:.5e}({rw['kp']:+.3f},{rw['ky']:.2f}) "
                      f"C_noQ={rcn['wi']:.4e} C_full={rcf['wi']:.5e}({rcf['kp']:+.4f},{rcf['ky']:.4f},edge={rcf['on_ky_edge']}) "
                      f"syn_max={r['synergy_vs_max']:.4f} syn_sum={r['synergy_vs_sum']:.4f} "
                      f"PRH_phys={rcf.get('P_RH_B_phys',0):+.2f} dq={rcf.get('dq_par_dt',0):+.3e}", flush=True)
            ue, uc = uncon["eMTI_only"], uncon["coupled_full"]
            print(f"    UNCONSTRAINED eb=2: eMTI={ue['wi']:.5e}({ue['kp']:+.4f},{ue['ky']:.4f}) "
                  f"C_full={uc['wi']:.5e}({uc['kp']:+.4f},{uc['ky']:.4f}) syn_max={uncon['synergy_vs_max']:.4f}", flush=True)
    out["ablations"] = ablations
    out["unconstrained_eb2"] = unconstrained

    print(f"\n=== Exp 3-2: +-k_par asymmetry, reality symmetry & parity at C2 ({time.time()-t0:.1f}s) ===", flush=True)
    p_e2 = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="none",
                           ion_model="unmagnetized_kinetic", N_e=5)
    p_w2 = sv.PlasmaParams(beta_e=100.0, q_model="krook", eps_q=0.02,
                           ion_model="unmagnetized_kinetic", N_e=5)
    p_c2 = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=0.02,
                           include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
    sym_rows = []
    for kp_mag, ky in [(0.15, 0.50), (0.30, 0.50), (0.50, 0.50), (0.70, 0.25), (0.70, 0.50)]:
        r_e = eval_at_k(p_e2, kp_mag, ky, want_ql=True)
        r_w = eval_at_k(p_w2, -kp_mag, ky, want_ql=True)
        rp = eval_at_k(p_c2, +kp_mag, ky, want_ql=True)
        rn = eval_at_k(p_c2, -kp_mag, ky, want_ql=True)
        gp = rp["wi"] if rp else 0.0
        gn = rn["wi"] if rn else 0.0
        sym_rows.append({
            "kp_mag": kp_mag, "ky": ky, "emti_only": r_e, "whfi_neg_kp": r_w,
            "pos_kp": rp, "neg_kp": rn,
            "neg_over_pos": float(gn / max(gp, 1e-30)) if gp > 0 else float("inf"),
            "neg_over_emti": float(gn / max(r_e["wi"], 1e-30)) if r_e else float("nan"),
        })

    reality = []
    for kp_t, ky_t, seed in [
        (-0.70, +0.25, -0.0026+0.0031j), (+0.70, -0.25, +0.0026+0.0031j),
        (+0.30, +0.50, +0.0023+0.0012j), (-0.30, -0.50, -0.0023+0.0012j),
    ]:
        psi_t = 0.0 if ky_t >= 0 else np.pi
        ws, svv = sv.solve_root(seed, kp_t, abs(ky_t), psi_t, p_c2, min_abs_w=1e-6)
        diag = sv.eigenmode_diagnostics(ws, kp_t, abs(ky_t), psi_t, p_c2)
        ql = sv.ql_heat_flux_rate(ws, kp_t, abs(ky_t), psi_t, p_c2)
        reality.append({
            "kp": kp_t, "ky": ky_t, "wr": float(ws.real), "wi": float(ws.imag), "sv": float(svv),
            "vph_par": diag["vph_par"], "vph_y": float(ws.real / ky_t),
            "P_RH_B": diag["P_RH_B"], "P_RH_B_phys": diag["P_RH_B_phys"], "dq_par_dt": ql["dq_par_dt"],
        })

    parity = []
    for kp_t, ky_t, eq_t, seed in [
        (-0.70, 0.25, +0.02, -0.0026+0.0031j), (+0.70, 0.25, -0.02, -0.0026+0.0031j),
        (+0.30, 0.50, +0.02, +0.0023+0.0012j), (-0.30, 0.50, -0.02, +0.0023+0.0012j),
    ]:
        pp = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=eq_t,
                             include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
        ws, svv = sv.solve_root(seed, kp_t, ky_t, 0.0, pp, min_abs_w=1e-5)
        parity.append({"kp": kp_t, "ky": ky_t, "eps_q": eq_t, "wr": float(ws.real), "wi": float(ws.imag), "sv": float(svv)})
    out["kpar_asymmetry_C2"] = sym_rows
    out["reality_symmetry_check"] = reality
    out["parity_check"] = parity

    print(f"\n=== Exp 3-3: Fine 2D (k_par, k_y) maps at C2 (18x13 grid, {time.time()-t0:.1f}s) ===", flush=True)
    kp_pos_2d = np.linspace(0.10, 0.90, 9)
    kp_2d = np.concatenate([-kp_pos_2d[::-1], kp_pos_2d])
    ky_2d = np.linspace(0.0, 1.20, 13)
    maps = {}
    for label, pm in [("emti", p_e2), ("whfi", p_w2), ("coupled", p_c2)]:
        wi_m = np.full((len(kp_2d), len(ky_2d)), np.nan)
        wr_m = np.full_like(wi_m, np.nan)
        prh_m = np.full_like(wi_m, np.nan)
        bpar_m = np.full_like(wi_m, np.nan)
        for idx_list in (range(len(kp_pos_2d)), range(len(kp_pos_2d), len(kp_2d))):
            prev_row = [None] * len(ky_2d)
            for i in idx_list:
                kp = float(kp_2d[i])
                prev_w = None
                for j, ky in enumerate(ky_2d):
                    if label == "emti" and ky == 0.0:
                        continue
                    seeds = [s for s in (prev_w, prev_row[j]) if s is not None]
                    r = eval_root_fast(pm, kp, float(ky), cont_seeds=seeds, max_muller=10)
                    if r is not None and r[0].imag > 0:
                        w = r[0]
                        prev_w = w; prev_row[j] = w
                        diag = sv.eigenmode_diagnostics(w, kp, float(ky), 0.0, pm)
                        wi_m[i, j] = w.imag; wr_m[i, j] = w.real
                        prh_m[i, j] = diag["P_RH_B_phys"]; bpar_m[i, j] = diag["B_par_frac"]
                    else:
                        prev_w = None
        maps[label] = {
            "wi": np.where(np.isfinite(wi_m), wi_m, None).tolist(),
            "wr": np.where(np.isfinite(wr_m), wr_m, None).tolist(),
            "P_RH_B_phys": np.where(np.isfinite(prh_m), prh_m, None).tolist(),
            "B_par_frac": np.where(np.isfinite(bpar_m), bpar_m, None).tolist(),
        }
        im, jm = np.unravel_index(np.nanargmax(wi_m), wi_m.shape)
        print(f"  map {label:7s}: peak wi={wi_m[im,jm]:.4e} at (kp={kp_2d[im]:+.3f}, ky={ky_2d[jm]:.3f})", flush=True)
    out["maps_C2_eb2"] = {"kp": kp_2d.tolist(), "ky": ky_2d.tolist(), **maps}

    print(f"\n=== Exp 3-4, 3-5, 3-6 ({time.time()-t0:.1f}s) ===", flush=True)
    kp_sl = np.concatenate([np.linspace(-0.85, -0.15, 11), np.linspace(0.15, 0.85, 11)])
    slices = {}
    for eb in [0.0, 1.0, 2.0, 4.0]:
        eq = eb / 100.0
        pm = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3,
                             q_model=("none" if eb == 0 else "krook"), eps_q=eq,
                             include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
        pts = []
        for kp in kp_sl:
            res = eval_at_k(pm, float(kp), 0.25, 0.0, want_ql=True, max_muller=20)
            if res is not None:
                pts.append(res)
        slices[f"eb_{eb:.1f}"] = pts
    for eb in [2.0, 4.0]:
        pw = sv.PlasmaParams(beta_e=100.0, q_model="krook", eps_q=eb / 100.0,
                             ion_model="unmagnetized_kinetic", N_e=5)
        pts = []
        for kp in kp_sl:
            res = eval_at_k(pw, float(kp), 0.25, 0.0, want_ql=False, max_muller=20)
            if res is not None and res["wi"] > 0:
                pts.append(res)
        slices[f"whfi_only_eb_{eb:.1f}"] = pts
    out["slice_C2_ky025"] = slices

    H_c2 = 25.0 / 3.0
    kz_out = {}
    for label, kp_t, ky_t in [("neg_kp_m070_025", -0.70, 0.25), ("pos_kp_030_050", +0.30, 0.50)]:
        rows_kz = []
        for kzH in [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0]:
            kz = kzH / H_c2
            kperp = float(np.hypot(ky_t, kz)); psi = float(np.arctan2(kz, ky_t))
            rc = eval_at_k(p_c2, kp_t, kperp, psi, want_ql=True, max_muller=20)
            re = eval_at_k(p_e2, kp_t, kperp, psi, want_ql=False, max_muller=20)
            rows_kz.append({"kz_H": kzH, "kz_re": float(kz), "psi_deg": float(np.degrees(psi)),
                            "coupled": rc, "emti_only": re})
        kz_out[label] = rows_kz
    out["local_wkb_kz_C2"] = kz_out

    cs_rows = []
    cs_configs = [
        ("CS_q0_Ts2.0_us0.00",    0.1, 2.0, 0.00, 100.0, 25.0, +0.30, 0.50),
        ("CS_Ts1.0_us0.25_strat", 0.1, 1.0, 0.25, 100.0, 25.0, +0.30, 0.50),
        ("CS_Ts1.0_us0.25_unstr", 0.1, 1.0, 0.25, 100.0, np.inf, +0.30, 0.50),
        ("CS_Ts2.0_us0.25_strat", 0.1, 2.0, 0.25, 100.0, 25.0, +0.30, 0.50),
        ("CS_Ts2.0_us0.25_unstr", 0.1, 2.0, 0.25, 100.0, np.inf, +0.30, 0.50),
        ("CS_Ts2.0_us0.25_m030",  0.1, 2.0, 0.25, 100.0, 25.0, -0.30, 0.50),
        ("CS_Ts2.0_us0.25_m070",  0.1, 2.0, 0.25, 100.0, 25.0, -0.70, 0.25),
        ("CS_Ts2.0_us0.25_p070",  0.1, 2.0, 0.25, 100.0, 25.0, +0.70, 0.25),
        ("CS_Ts2.0_us0.25_b1",    0.1, 2.0, 0.25,   1.0, 25.0, +0.30, 0.50),
        ("CS_Ts2.0_us0.25_b10",   0.1, 2.0, 0.25,  10.0, 25.0, +0.30, 0.50),
        ("CS_Ts2.0_us0.25_b40",   0.1, 2.0, 0.25,  40.0, 25.0, +0.30, 0.50),
        ("CS_Ts2.0_us0.25_b400",  0.1, 2.0, 0.25, 400.0, 25.0, +0.30, 0.50),
    ]
    for label, ns, Ts, us, beta, LT, kp_t, ky_t in cs_configs:
        nc = 1.0 - ns; Tc = (1.0 - ns * Ts) / nc; uc = -(ns / nc) * us
        q_cs = nc * uc * (2.5 * Tc + uc**2) + ns * us * (2.5 * Ts + us**2)
        dp_over_p = 2.0 * (nc * uc**2 + ns * us**2)
        chi_e = ns * us / Ts + nc * uc / Tc
        pcs = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="core_strahl",
                              cs_ns=ns, cs_us=us, cs_Ts=Ts, ion_model="unmagnetized_kinetic", N_e=5)
        res = eval_at_k(pcs, kp_t, ky_t, 0.0, want_ql=False, max_muller=22)
        if res is None:
            ws, svv = sv.solve_root(0.005 - 0.0006j, kp_t, ky_t, 0.0, pcs, min_abs_w=1e-5)
            res = {"kp": kp_t, "ky": ky_t, "wr": float(ws.real), "wi": float(ws.imag), "sv": float(svv)}
        cs_rows.append({"label": label, "beta_e": beta, "L_T": (None if not np.isfinite(LT) else LT),
                        "q_over_qfs": float(q_cs), "deltaP_over_P": float(dp_over_p),
                        "chi_e": float(chi_e), **res})
    eq_m = 0.07098765432098764 / 1.25
    for qg in [True, False]:
        pk = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=eq_m,
                             include_q_grad=qg, ion_model="unmagnetized_kinetic", N_e=5)
        res = eval_at_k(pk, +0.30, 0.50, 0.0, want_ql=True, max_muller=22)
        cs_rows.append({"label": f"Krook_match_{'full' if qg else 'no_qg'}", "beta_e": 100.0, "L_T": 25.0,
                        "q_over_qfs": 1.25 * eq_m, "eps_q": eq_m, "chi_e": -0.5 * eq_m, **(res or {})})
    out["core_strahl_coupling"] = cs_rows

    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 3 COMPLETE in {time.time() - t0:.1f}s -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
