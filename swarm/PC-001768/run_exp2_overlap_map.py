#!/usr/bin/env python3
"""
Exp 2: (beta_e, L_T/rho_e) overlap & coupling-zone map.

For each (beta_e, L_T/rho_e) on an 8x8 grid spanning:
  beta_e   in [10, 20, 40, 100, 300, 1000, 3000, 10000]
  L_T/re   in [10, 20, 30, 50, 100, 200, 500, 1000]
(with H/L_T = 1/3, tau_i = 1, psi = 0, unmagnetized_kinetic + exact stratified ion closure):
  1. Find peak uncoupled eMTI mode (eps_q = 0): (k_par*, k_y*, w_r*, gamma_eMTI*, k_par_max_eMTI).
  2. Find peak uncoupled WHFI mode (L_T = inf) at:
     - marginal/moderate heat flux eps_q = 2 / beta_e (supercritical by ~2x over threshold),
     - strong heat flux eps_q = 4 / beta_e,
     - finite-gradient collisional/free-streaming reference eps_q = rho_e / L_T.
  3. Record scale-overlap ratios:
     - k_par_eMTI_max / k_par_WHFI*   (analytic: 1.118 * sqrt(beta_e) / L_T / 0.5)
     - gamma_eMTI* / omega_r_WHFI*    (test analytic beta_e^{1/4} scaling at overlap!)
     - gamma_eMTI* / gamma_WHFI*      (at eps_q = 2/beta_e and 4/beta_e)
     - eta_HWI = beta_e * rho_e / L_T (Davies+26 ultra-high-beta boundary = 1).
  4. Also measure the direct linear coupling ratio gamma_coupled / max(gamma_eMTI*, gamma_WHFI*)
     at the peak wavevector of the coupled (full) mode for eps_q = 2/beta_e on the full grid!
"""
from __future__ import annotations
import json, os, time
import numpy as np
import stratified_vlasov as sv

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "exp2_overlap_map.json")
os.makedirs(os.path.dirname(OUT), exist_ok=True)


def peak_emti(beta_e: float, L_T: float, H_over_LT: float = 1/3) -> dict:
    """Find peak eMTI mode (eps_q=0) over (k_par, k_y) using analytic scaling to bracket."""
    H = H_over_LT * L_T
    # Analytic cutoff (XK16 Eq. 110): k_par L_T < sqrt((1/H - 1/(2 L_T)) * beta_e / (2/L_T))
    # For H/L_T = 1/3, tau_i = 1: k_par_max * L_T = sqrt(1.25 * beta_e)
    kp_max_an = np.sqrt(0.5 * beta_e * (1.0 / H_over_LT - 0.5)) / L_T
    kp_lo = max(0.05 * kp_max_an, 1e-4)
    kp_hi = min(0.95 * kp_max_an, 1.5)
    kp_grid = np.geomspace(kp_lo, kp_hi, 8)
    ky_grid = np.array([0.25, 0.45, 0.65, 0.80])
    p = sv.PlasmaParams(beta_e=beta_e, L_T=L_T, H_over_L_T=H_over_LT, tau_i=1.0,
                        q_model="none", ion_model="unmagnetized_kinetic", N_e=4)
    best = None
    for kp in kp_grid:
        for ky in ky_grid:
            wTe = -0.5 * ky / L_T
            wPe = -0.5 * ky / H
            # Eq. (112) guess + intermediate-beta Eq. (113) fallback
            g112 = np.sqrt(0.5 * np.sqrt(np.pi) * (wTe**2 / kp) * abs(0.5 * wTe - wPe))
            g113 = np.sqrt(2.0 / beta_e) * np.sqrt(max(abs(wTe * (wPe - 0.5 * wTe)), 1e-20))
            w_g = (1.0 + 1j) * min(g112, max(g113, 1e-8))
            if beta_e > 100.0:
                w_g = (1.0 + 1j) * g112
            ws, sv_v = sv.solve_root(w_g, float(kp), float(ky), 0.0, p, min_abs_w=0.02 * abs(w_g))
            if sv_v > 1e-7 or ws.imag <= 0:
                # Try opposite sign Re(w) and smaller guess
                for mult in (0.5, 1.5):
                    for sgn in (1.0, -1.0):
                        wg2 = sgn * abs(w_g.real) * mult + 1j * abs(w_g.imag) * mult
                        w2, s2 = sv.solve_root(wg2, float(kp), float(ky), 0.0, p, min_abs_w=0.02 * abs(wg2))
                        if s2 < 1e-7 and w2.imag > 0:
                            ws, sv_v = w2, s2
                            break
                    if sv_v < 1e-7 and ws.imag > 0:
                        break
            if sv_v < 1e-7 and ws.imag > 0 and (best is None or ws.imag > best["wi"]):
                best = {"kp": float(kp), "ky": float(ky), "wr": float(ws.real), "wi": float(ws.imag), "sv": float(sv_v)}
    if best is None:
        return {"kp": np.nan, "ky": np.nan, "wr": np.nan, "wi": 0.0, "kp_max_an": float(kp_max_an)}
    best["kp_max_an"] = float(kp_max_an)
    return best


def peak_whfi(beta_e: float, eps_q: float) -> dict:
    """Find peak unstratified WHFI mode (L_T=inf) at fixed (beta_e, eps_q)."""
    p = sv.PlasmaParams(beta_e=beta_e, q_model="krook", eps_q=eps_q,
                        ion_model="unmagnetized_kinetic", N_e=4)
    best = None
    for kp in np.linspace(0.2, 0.95, 16):
        wg = (kp**2 / beta_e) + 0.15 * eps_q * 1j
        ws, sv_v = sv.solve_root(wg, float(kp), 0.0, 0.0, p, min_abs_w=0.05 * (kp**2 / beta_e))
        if sv_v < 1e-7 and ws.real > 0 and ws.imag > 0 and (best is None or ws.imag > best["wi"]):
            best = {"kp": float(kp), "ky": 0.0, "wr": float(ws.real), "wi": float(ws.imag)}
    if best is None:
        return {"kp": np.nan, "ky": 0.0, "wr": np.nan, "wi": 0.0}
    return best


def coupled_at_emti_and_whfi(beta_e: float, L_T: float, eps_q: float, emti: dict, whfi: dict) -> dict:
    """Evaluate coupled mode right at the eMTI peak and at the WHFI peak (plus quick oblique probe)."""
    p = sv.PlasmaParams(beta_e=beta_e, L_T=L_T, H_over_L_T=1/3, tau_i=1.0,
                        q_model="krook", eps_q=eps_q, include_q_grad=True,
                        ion_model="unmagnetized_kinetic", N_e=5)
    # 1. Track eMTI peak with q turned on
    res_e = {"wr": np.nan, "wi": np.nan}
    if np.isfinite(emti["kp"]) and emti["wi"] > 0:
        w0 = emti["wr"] + 1j * emti["wi"]
        ws, sv_v = sv.solve_root(w0, emti["kp"], emti["ky"], 0.0, p, min_abs_w=0.02 * abs(w0))
        if sv_v < 1e-7:
            res_e = {"wr": float(ws.real), "wi": float(ws.imag)}
    # 2. Track oblique hybrid mode at (kp = min(kp_w, 0.85*kp_max_eMTI), ky = 0.4)
    res_h = {"kp": np.nan, "ky": np.nan, "wr": np.nan, "wi": 0.0, "wi_emti_same_k": 0.0, "wi_whfi_same_k": 0.0}
    p_e = sv.PlasmaParams(beta_e=beta_e, L_T=L_T, H_over_L_T=1/3, tau_i=1.0,
                          q_model="none", ion_model="unmagnetized_kinetic", N_e=5)
    p_w = sv.PlasmaParams(beta_e=beta_e, q_model="krook", eps_q=eps_q,
                          ion_model="unmagnetized_kinetic", N_e=5)
    kp_cands = np.unique(np.clip([
        emti["kp"] if np.isfinite(emti["kp"]) else 0.3,
        0.5 * emti["kp_max_an"],
        0.8 * emti["kp_max_an"],
        whfi["kp"] if np.isfinite(whfi["kp"]) else 0.5,
    ], 0.02, 0.9))
    for kp in kp_cands:
        for ky in (0.3, 0.5):
            # Seed with max(emti_scale, whfi_scale)
            wg_list = []
            if np.isfinite(emti["wr"]):
                wg_list.append(emti["wr"] + 1j * emti["wi"])
            if np.isfinite(whfi["wr"]):
                wg_list.append(whfi["wr"] + 1j * max(whfi["wi"], 0.1 * whfi["wr"]))
            wg_list.append((kp * np.hypot(kp, ky) / beta_e) + 0.1 * eps_q * 1j)
            wg_list.append(-0.002 + 0.002j)
            for wg in wg_list:
                ws, sv_v = sv.solve_root(wg, float(kp), float(ky), 0.0, p, min_abs_w=0.02 * abs(wg))
                if sv_v < 1e-7 and ws.imag > res_h["wi"]:
                    we, se = sv.solve_root(ws, float(kp), float(ky), 0.0, p_e, min_abs_w=0.02 * abs(ws))
                    ww, sw = sv.solve_root(ws, float(kp), float(ky), 0.0, p_w, min_abs_w=0.02 * abs(ws))
                    res_h = {
                        "kp": float(kp), "ky": float(ky),
                        "wr": float(ws.real), "wi": float(ws.imag),
                        "wi_emti_same_k": float(we.imag) if (se < 1e-7 and we.imag > 0) else 0.0,
                        "wi_whfi_same_k": float(ww.imag) if (sw < 1e-7 and ww.imag > 0) else 0.0,
                    }
    return {"at_emti_peak": res_e, "hybrid_best": res_h}


def main():
    t0 = time.time()
    betas = [10.0, 20.0, 40.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0]
    LTs = [10.0, 20.0, 30.0, 50.0, 100.0, 200.0, 500.0, 1000.0]

    # Precompute WHFI peaks at eps_q * beta_e = 2.0 and 4.0 (independent of L_T!)
    print("=== Precomputing unstratified WHFI peaks ===")
    whfi_2 = {}
    whfi_4 = {}
    for b in betas:
        whfi_2[b] = peak_whfi(b, 2.0 / b)
        whfi_4[b] = peak_whfi(b, 4.0 / b)
        print(f"  beta={b:6.0f}: (eb=2) kp*={whfi_2[b]['kp']:.2f} w=({whfi_2[b]['wr']:.3e},{whfi_2[b]['wi']:.3e}) | "
              f"(eb=4) kp*={whfi_4[b]['kp']:.2f} w=({whfi_4[b]['wr']:.3e},{whfi_4[b]['wi']:.3e})")

    print("\n=== Scanning 8x8 (beta_e, L_T/rho_e) overlap grid ===")
    rows = []
    for b in betas:
        for LT in LTs:
            em = peak_emti(b, LT)
            w2 = whfi_2[b]
            w4 = whfi_4[b]
            eta_HWI = b / LT
            sqrt_b_over_LT = np.sqrt(b) / LT
            k_ratio = em["kp_max_an"] / w2["kp"] if np.isfinite(w2["kp"]) else np.nan
            g_over_w_whfi = em["wi"] / w2["wr"] if (np.isfinite(w2["wr"]) and w2["wr"] > 0) else np.nan
            g_over_g2 = em["wi"] / w2["wi"] if w2["wi"] > 0 else np.nan
            g_over_g4 = em["wi"] / w4["wi"] if w4["wi"] > 0 else np.nan
            cpl2 = coupled_at_emti_and_whfi(b, LT, 2.0 / b, em, w2)
            # Hybrid enhancement ratio vs max(eMTI, WHFI)
            hb = cpl2["hybrid_best"]
            denom_same = max(hb["wi_emti_same_k"], hb["wi_whfi_same_k"], 1e-30)
            enh_same = hb["wi"] / denom_same if hb["wi"] > 0 else np.nan
            denom_global = max(em["wi"], w2["wi"], 1e-30)
            enh_global = hb["wi"] / denom_global if hb["wi"] > 0 else np.nan

            row = {
                "beta_e": b, "L_T": LT, "eta_HWI": eta_HWI, "sqrt_beta_over_LT": sqrt_b_over_LT,
                "emti": em, "whfi_eb2": w2, "whfi_eb4": w4,
                "kp_emti_max_over_kp_whfi": float(k_ratio),
                "gamma_emti_over_wr_whfi": float(g_over_w_whfi),
                "gamma_emti_over_gamma_whfi_eb2": float(g_over_g2),
                "gamma_emti_over_gamma_whfi_eb4": float(g_over_g4),
                "coupled_eb2": cpl2,
                "enh_ratio_same_k": float(enh_same),
                "enh_ratio_global": float(enh_global),
            }
            rows.append(row)
            if (b in (40.0, 100.0, 1000.0, 10000.0)) and (LT in (20.0, 50.0, 200.0, 1000.0)):
                print(f"  b={b:5.0f} LT={LT:4.0f} (eta={eta_HWI:6.2f} sb/L={sqrt_b_over_LT:5.2f}): "
                      f"k_rat={k_ratio:5.2f} g_e/w_w={g_over_w_whfi:6.2f} g_e/g_w2={g_over_g2:6.2f} "
                      f"enh_same={enh_same:5.2f} enh_glob={enh_global:5.2f}", flush=True)

    # Test analytic scaling prediction gamma_eMTI / omega_r_WHFI ~ beta_e^{1/4} along sqrt(beta_e)/L_T = 0.5!
    print("\n=== Analytic scaling test along sqrt(beta_e)/L_T = 0.5 (k_par_max_eMTI = 0.56 rho_e^{-1}) ===")
    scaling_rows = []
    for b in [25.0, 100.0, 400.0, 1600.0, 6400.0, 25600.0]:
        LT = 2.0 * np.sqrt(b)
        em = peak_emti(b, LT)
        w2 = peak_whfi(b, 2.0 / b)
        ratio = em["wi"] / w2["wr"]
        scaling_rows.append({
            "beta_e": b, "L_T": LT, "eta_HWI": b / LT,
            "kp_emti": em["kp"], "ky_emti": em["ky"],
            "gamma_emti": em["wi"], "wr_whfi": w2["wr"], "gamma_whfi_eb2": w2["wi"],
            "gamma_emti_over_wr_whfi": float(ratio),
            "ratio_over_beta_1_4": float(ratio / (b**0.25)),
        })
        print(f"  b={b:6.0f} LT={LT:5.1f} (eta={b/LT:5.1f}): g_e={em['wi']:.3e} w_w={w2['wr']:.3e} "
              f"g_e/w_w={ratio:6.2f} (/(b^0.25)={ratio/b**0.25:.3f})")

    out = {
        "betas": betas, "LTs": LTs, "H_over_L_T": 1/3, "tau_i": 1.0,
        "grid": rows, "overlap_line_scaling": scaling_rows,
    }
    with open(OUT, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 2 COMPLETE in {time.time() - t0:.1f}s -> {OUT}")


if __name__ == "__main__":
    main()
