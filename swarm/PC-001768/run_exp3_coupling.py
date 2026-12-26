#!/usr/bin/env python3
"""
Exp 3 (patched, D_eq(inf) === 0): True linear coupling between eMTI and WHFI.

Covers:
  1. 4-way ablations (eMTI-only, WHFI-only, coupled_no_qgrad, coupled_full) across
     C1 (40,15), C2 (100,25), C3 (1000,80), U0 (100,300) for eb in [0, 0.5, 1, 2, 4]
     in both +k_par and -k_par (highlighting both low-k +k_par enhancement and
     whistler-band -k_par resonant constructive synergy vs +k_par suppression).
  2. +-k_par asymmetry & exact parity check (-kp, +eq) == (+kp, -eq) at C2.
  3. 2D (k_par, k_y) maps at C2 (eb=2.0) spanning k_par in [-0.85, +0.85].
  4. Smooth branch continuation along k_par at C2 (ky=0.25) for eb in [0, 1, 2, 4].
  5. Oblique k_z * H (local-WKB) scan at C2 (eb=2.0) for (+0.30, 0.50) and (-0.70, 0.25).
  6. Core-strahl vs Krook cross-model coupling ablation (q=0, Tc=Ts, hot strahl,
     matched Krook eps_q=0.056, and beta_e scan confirming EM buoyancy nature).
"""
from __future__ import annotations
import json, os, time
import numpy as np
import stratified_vlasov as sv

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exp3_coupling.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)


def eval_at_k(p: sv.PlasmaParams, kp: float, ky: float, psi: float = 0.0,
              extra_seeds: list[complex] | None = None, want_ql: bool = True,
              max_muller: int = 26) -> dict | None:
    beta = p.beta_e
    inv_LT = 1.0 / p.L_T if (p.include_strat and np.isfinite(p.L_T)) else 0.0
    inv_H = 1.0 / p.H if (p.include_strat and np.isfinite(p.L_T)) else 0.0
    eps_q = p.eps_q if p.q_model == "krook" else 0.0
    k_mag = np.hypot(kp, ky)
    seeds = list(extra_seeds or [])
    w_wh = abs(kp) * k_mag / beta
    seeds.append(w_wh + 1j * max(0.15 * abs(eps_q), 0.2 * w_wh))
    seeds.append(-w_wh + 1j * max(0.15 * abs(eps_q), 0.2 * w_wh))
    if inv_LT > 0 and ky > 0:
        wTe = -0.5 * ky * np.cos(psi) * inv_LT
        wPe = -0.5 * ky * np.cos(psi) * inv_H
        g112 = np.sqrt(0.5 * np.sqrt(np.pi) * (wTe**2 / max(abs(kp), 1e-6)) * abs(0.5 * wTe - wPe))
        seeds.append((1.0 + 1j) * g112)
        seeds.append((-1.0 + 1j) * g112)
        seeds.append(0.002 + 0.0015j)
        seeds.append(-0.0025 + 0.0025j)
    elif p.q_model == "core_strahl":
        seeds.extend([0.001 + 0.003j, -0.001 + 0.002j, 0.004 + 0.002j])
    best = None
    for w0 in seeds:
        if abs(w0) < 1e-9:
            continue
        ws, sv_v = sv.solve_root(w0, kp, ky, psi, p, min_abs_w=max(1e-6, 0.01 * abs(w0)),
                                 max_muller=max_muller)
        if sv_v < 1e-7 and abs(ws.real) < 1.5 and 0.0 < ws.imag < 0.5:
            if best is None or ws.imag > best[0].imag:
                best = (ws, sv_v)
    if best is None:
        return None
    w = best[0]
    diag = sv.eigenmode_diagnostics(w, kp, ky, psi, p)
    res = {
        "kp": float(kp), "ky": float(ky), "wr": float(w.real), "wi": float(w.imag), "sv": float(best[1]),
        "P_RH_B": diag["P_RH_B"], "B_par_frac": diag["B_par_frac"], "E_par_frac": diag["E_par_frac"],
        "drive_emax_over_em": diag["drive_emax_over_em"], "drive_eq_over_em": diag["drive_eq_over_em"],
        "pow_buoy": diag["pow_buoy"], "pow_em": diag["pow_em"],
    }
    if want_ql and p.q_model != "core_strahl" and w.imag > 0:
        ql = sv.ql_heat_flux_rate(w, kp, ky, psi, p)
        res.update({k: ql[k] for k in ["dq_par_dt", "dq_par_dt_from_max", "dq_par_dt_from_hf",
                                       "dKpar_dt", "dKperp_dt", "energy_cons_err"]})
    return res


def find_peak_fast(p: sv.PlasmaParams, kp_grid: np.ndarray, ky_grid: np.ndarray,
                   psi: float = 0.0) -> dict:
    best = None
    for kp in kp_grid:
        for ky in ky_grid:
            res = eval_at_k(p, float(kp), float(ky), psi=psi, want_ql=False, max_muller=24)
            if res is not None and res["wi"] > 0 and (best is None or res["wi"] > best["wi"]):
                best = res
    if best is None:
        return {"kp": float("nan"), "ky": float("nan"), "wr": float("nan"), "wi": 0.0}
    w = best["wr"] + 1j * best["wi"]
    if p.q_model != "core_strahl":
        ql = sv.ql_heat_flux_rate(w, best["kp"], best["ky"], psi, p)
        best.update({k: ql[k] for k in ["dq_par_dt", "dq_par_dt_from_max", "dq_par_dt_from_hf",
                                        "dKpar_dt", "dKperp_dt", "energy_cons_err"]})
    return best


def main():
    t0 = time.time()
    out = {}

    # 1. 4-way ablations in sub-gyroradius band |kp| <= 0.8, ky <= 0.8 across C1, C2, C3, U0
    cases = [
        ("C1_b40_LT15",   40.0,   15.0, np.array([-0.75, -0.5, -0.3, -0.15, 0.15, 0.3, 0.5, 0.75]), np.array([0.0, 0.25, 0.5, 0.8])),
        ("C2_b100_LT25",  100.0,  25.0, np.array([-0.75, -0.5, -0.3, -0.15, 0.15, 0.3, 0.5, 0.75]), np.array([0.0, 0.25, 0.5, 0.8])),
        ("C3_b1000_LT80", 1000.0, 80.0, np.array([-0.75, -0.5, -0.3, -0.15, 0.15, 0.3, 0.5, 0.75]), np.array([0.0, 0.25, 0.5, 0.8])),
        ("U0_b100_LT300", 100.0, 300.0, np.array([-0.70, -0.4, -0.15, 0.15, 0.4, 0.70]), np.array([0.0, 0.3, 0.6])),
    ]
    eb_list = [0.0, 0.5, 1.0, 2.0, 4.0]
    ablations = {}
    for name, beta, LT, kpg, kyg in cases:
        print(f"=== Exp 3-1: 4-way ablation {name} (eta={beta/LT:.2f}, sb/L={np.sqrt(beta)/LT:.3f}) ===", flush=True)
        p_e = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="none",
                              ion_model="unmagnetized_kinetic", N_e=5)
        kpg_pos = kpg[kpg > 0]
        r_emti = find_peak_fast(p_e, kpg_pos, kyg[kyg > 0])
        print(f"  eMTI-only: kp*={r_emti['kp']:+.2f} ky*={r_emti['ky']:.2f} w=({r_emti['wr']:+.3e},{r_emti['wi']:+.3e}) "
              f"PRH={r_emti.get('P_RH_B',0):+.2f} Bp={r_emti.get('B_par_frac',0):.2f} dq={r_emti.get('dq_par_dt',0):+.3e}", flush=True)
        rows = []
        for eb in eb_list:
            eq = eb / beta
            if eb == 0.0:
                rows.append({"eps_q_beta": 0.0, "eps_q": 0.0, "eMTI_only": r_emti,
                             "WHFI_only": {"wi": 0.0}, "coupled_no_qgrad": r_emti, "coupled_full": r_emti,
                             "synergy_vs_max": 1.0, "synergy_vs_sum": 1.0})
                continue
            p_w = sv.PlasmaParams(beta_e=beta, q_model="krook", eps_q=eq,
                                  ion_model="unmagnetized_kinetic", N_e=5)
            p_cn = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="krook", eps_q=eq,
                                   include_q_grad=False, ion_model="unmagnetized_kinetic", N_e=5)
            p_cf = sv.PlasmaParams(beta_e=beta, L_T=LT, H_over_L_T=1/3, q_model="krook", eps_q=eq,
                                   include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
            rw = find_peak_fast(p_w, kpg_pos, kyg)
            rcn = find_peak_fast(p_cn, kpg, kyg)
            rcf = find_peak_fast(p_cf, kpg, kyg)
            # Also evaluate uncoupled baselines at coupled peak's exact (|kp|, ky)!
            if np.isfinite(rcf["kp"]):
                we_same = eval_at_k(p_e, abs(rcf["kp"]), rcf["ky"], want_ql=False) if rcf["ky"] > 0 else None
                ww_same = eval_at_k(p_w, abs(rcf["kp"]), rcf["ky"], want_ql=False)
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
            print(f"  e*b={eb:3.1f}: WHFI={rw['wi']:.3e}({rw['kp']:+.2f},{rw['ky']:.2f}) "
                  f"C_noQ={rcn['wi']:.3e}({rcn['kp']:+.2f},{rcn['ky']:.2f}) "
                  f"C_full={rcf['wi']:.3e}({rcf['kp']:+.2f},{rcf['ky']:.2f}) "
                  f"syn_max={rcf['wi']/g_max:.2f} PRH={rcf.get('P_RH_B',0):+.2f} "
                  f"Bp={rcf.get('B_par_frac',0):.2f} dq={rcf.get('dq_par_dt',0):+.3e}", flush=True)
        ablations[name] = rows
    out["ablations"] = ablations

    # 2. +-k_par asymmetry & exact parity check at C2
    print("\n=== Exp 3-2: +-k_par asymmetry & parity check at C2 ===", flush=True)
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
        print(f"  (|kp|={kp_mag:.2f}, ky={ky:.2f}): eMTI={r_e['wi'] if r_e else 0:.4e} "
              f"WHFI={r_w['wi'] if r_w else 0:.4e} | +kp={gp:.4e} -kp={gn:.4e} (-/+)={gn/max(gp,1e-30):.2f}", flush=True)
    # Exact parity check: (-kp, +eq) == (+kp, -eq)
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
    out["parity_check"] = parity

    # 3. 2D (k_par, k_y) maps at C2 (eb=2.0) covering BOTH k_par < 0 and k_par > 0!
    print("\n=== Exp 3-3: 2D (k_par, k_y) maps at C2 (eb=2.0, -0.85..+0.85) ===", flush=True)
    kp_2d = np.array([-0.85, -0.70, -0.55, -0.40, -0.25, -0.12, 0.12, 0.25, 0.40, 0.55, 0.70, 0.85])
    ky_2d = np.array([0.0, 0.10, 0.20, 0.30, 0.42, 0.55, 0.70, 0.85, 1.00])
    maps = {}
    for label, pm in [("emti", p_e2), ("whfi", p_w2), ("coupled", p_c2)]:
        wi_m = np.full((len(kp_2d), len(ky_2d)), np.nan)
        wr_m = np.full_like(wi_m, np.nan)
        prh_m = np.full_like(wi_m, np.nan)
        bpar_m = np.full_like(wi_m, np.nan)
        for i, kp in enumerate(kp_2d):
            for j, ky in enumerate(ky_2d):
                if label == "emti" and ky == 0.0:
                    continue
                res = eval_at_k(pm, float(kp), float(ky), 0.0, want_ql=False, max_muller=22)
                if res is not None:
                    wi_m[i, j] = res["wi"]; wr_m[i, j] = res["wr"]
                    prh_m[i, j] = res["P_RH_B"]; bpar_m[i, j] = res["B_par_frac"]
        maps[label] = {
            "wi": np.where(np.isfinite(wi_m), wi_m, None).tolist(),
            "wr": np.where(np.isfinite(wr_m), wr_m, None).tolist(),
            "P_RH_B": np.where(np.isfinite(prh_m), prh_m, None).tolist(),
            "B_par_frac": np.where(np.isfinite(bpar_m), bpar_m, None).tolist(),
        }
        im, jm = np.unravel_index(np.nanargmax(wi_m), wi_m.shape)
        print(f"  map {label:7s}: peak wi={wi_m[im,jm]:.4e} at (kp={kp_2d[im]:+.2f}, ky={ky_2d[jm]:.2f})", flush=True)
    out["maps_C2_eb2"] = {"kp": kp_2d.tolist(), "ky": ky_2d.tolist(), **maps}

    # 4. Slice along k_par in [-0.85, +0.85] at C2 (ky=0.25) for eb in [0, 1, 2, 4]
    print("\n=== Exp 3-4: k_par slice at C2 (ky=0.25) ===", flush=True)
    kp_sl = np.array([-0.85, -0.75, -0.65, -0.55, -0.45, -0.35, -0.25, -0.15, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85])
    slices = {}
    for eb in [0.0, 1.0, 2.0, 4.0]:
        eq = eb / 100.0
        pm = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3,
                             q_model=("none" if eb == 0 else "krook"), eps_q=eq,
                             include_q_grad=True, ion_model="unmagnetized_kinetic", N_e=5)
        pts = []
        for kp in kp_sl:
            res = eval_at_k(pm, float(kp), 0.25, 0.0, want_ql=True, max_muller=24)
            if res is not None:
                pts.append(res)
        slices[f"eb_{eb:.1f}"] = pts
    # Also unstratified WHFI eb=2.0 and eb=4.0 at ky=0.25 (for direct overlay!)
    for eb in [2.0, 4.0]:
        pw = sv.PlasmaParams(beta_e=100.0, q_model="krook", eps_q=eb / 100.0,
                             ion_model="unmagnetized_kinetic", N_e=5)
        pts = []
        for kp in kp_sl:
            res = eval_at_k(pw, float(kp), 0.25, 0.0, want_ql=False, max_muller=24)
            if res is not None and res["wi"] > 0:
                pts.append(res)
        slices[f"whfi_only_eb_{eb:.1f}"] = pts
    out["slice_C2_ky025"] = slices

    # 5. Oblique k_z * H (local-WKB) scan at C2 (eb=2.0) for BOTH (-0.70, 0.25) and (+0.30, 0.50)
    print("\n=== Exp 3-5: Oblique k_z * H (local-WKB) scan at C2 (eb=2.0) ===", flush=True)
    H_c2 = 25.0 / 3.0
    kz_out = {}
    for label, kp_t, ky_t in [("neg_kp_m070_025", -0.70, 0.25), ("pos_kp_030_050", +0.30, 0.50)]:
        rows_kz = []
        for kzH in [0.0, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0]:
            kz = kzH / H_c2
            kperp = float(np.hypot(ky_t, kz)); psi = float(np.arctan2(kz, ky_t))
            rc = eval_at_k(p_c2, kp_t, kperp, psi, want_ql=True, max_muller=24)
            re = eval_at_k(p_e2, kp_t, kperp, psi, want_ql=False, max_muller=24)
            rows_kz.append({"kz_H": kzH, "kz_re": float(kz), "psi_deg": float(np.degrees(psi)),
                            "coupled": rc, "emti_only": re})
            print(f"  {label} kzH={kzH:4.1f} (psi={np.degrees(psi):4.1f}): "
                  f"eMTI={re['wi'] if re else 0:.3e} coupled={rc['wi'] if rc else 0:.3e}", flush=True)
        kz_out[label] = rows_kz
    out["local_wkb_kz_C2"] = kz_out

    # 6. Core-strahl vs Krook cross-model coupling ablation & beta_e EM check
    print("\n=== Exp 3-6: Core-strahl vs Krook coupling & beta_e EM check ===", flush=True)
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
        res = eval_at_k(pcs, kp_t, ky_t, 0.0, want_ql=False, max_muller=26)
        if res is None:
            # Find damped root explicitly for low-beta check
            ws, svv = sv.solve_root(0.005 - 0.0006j, kp_t, ky_t, 0.0, pcs, min_abs_w=1e-5)
            res = {"kp": kp_t, "ky": ky_t, "wr": float(ws.real), "wi": float(ws.imag), "sv": float(svv)}
        cs_rows.append({"label": label, "beta_e": beta, "L_T": (None if not np.isfinite(LT) else LT),
                        "q_over_qfs": float(q_cs), "deltaP_over_P": float(dp_over_p),
                        "chi_e": float(chi_e), **res})
        print(f"  {label:23s}: w=({res['wr']:+.4e},{res['wi']:+.4e}) PRH={res.get('P_RH_B',0):+.2f} Bp={res.get('B_par_frac',0):.2f}", flush=True)
    # Matched Krook (q/q_fs = 0.071 -> eps_q = 0.0568)
    eq_m = 0.07098765432098764 / 1.25
    for qg in [True, False]:
        pk = sv.PlasmaParams(beta_e=100.0, L_T=25.0, H_over_L_T=1/3, q_model="krook", eps_q=eq_m,
                             include_q_grad=qg, ion_model="unmagnetized_kinetic", N_e=5)
        res = eval_at_k(pk, +0.30, 0.50, 0.0, want_ql=True, max_muller=26)
        cs_rows.append({"label": f"Krook_match_{'full' if qg else 'no_qg'}", "beta_e": 100.0, "L_T": 25.0,
                        "q_over_qfs": 1.25 * eq_m, "eps_q": eq_m, "chi_e": -0.5 * eq_m, **(res or {})})
        print(f"  Krook_match_{'full' if qg else 'no_qg':5s}      : w=({res['wr']:+.4e},{res['wi']:+.4e}) dq={res.get('dq_par_dt',0):+.3e}", flush=True)
    out["core_strahl_coupling"] = cs_rows

    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 3 COMPLETE in {time.time() - t0:.1f}s -> {OUT}", flush=True)


if __name__ == "__main__":
    main()
