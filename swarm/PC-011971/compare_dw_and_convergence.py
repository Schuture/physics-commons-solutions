"""Convergence tests, sensitivity checks, and Direct Wave (arXiv:2612.31193) comparison.

Runs:
  1. Time-step convergence: dt = 0.4, 0.2, 0.1, 0.05 M_f on SXS:1155, 0305, 0185, 0178.
  2. Window-end convergence: T_end = 60, 80, 100, 120, 140 M_f on SXS:1155, 0305, 0185.
  3. SXS NR resolution convergence: Lev2, Lev3, Lev4, Lev5, Lev6 on SXS:0305;
     Lev1, Lev2, Lev3 on SXS:1155; Lev2, Lev3 on SXS:2477 (q=15), SXS:0178 (chi=+0.994),
     SXS:1137 (chi=-0.969).
  4. Peak-time definition sensitivity: |h_{22}| peak vs sum_{l,m} |h_{lm}|^2 peak
     (using loaded modes (2,2),(3,2),(2,1),(3,3),(4,4)) vs news |dh_{22}/dt| peak.
  5. Direct Wave (DW) comparison using exact Eq. (1)-(7) of Dyer, Moore & Staelens
     (arXiv:2612.31193): (alpha, beta, gamma) = (0.855, 0.65, 0.0088) on nonspinning
     q=1..15 sequence and SXS:0305, testing start times t0 in [-15, 25] M_f.
  6. Late-time (3,2,0) spherical-spheroidal mixing validation: compare extracted
     |C_320 / C_220| across mass ratios and spins, and check |h_32| consistency.
"""

import json
import os
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares

from analyze_ringdown_validity import (
    DATA_DIR, OUT_DIR, build_qnm_splines, eval_qnm, eval_qnm_da,
    trapz_weights, varproj_fit, analyze_simulation, compute_start_time,
    phase_time_aligned_mismatch, estimate_and_remove_dc,
)
from kerr_qnm import qnm_omega, qnm_mixing


def light_ring_params(chif):
    """Exact Kerr prograde equatorial light-ring Omega_LR, lambda_LR (M_f = 1).

    Eq. (3)-(5) of Dyer, Moore & Staelens (arXiv:2612.31193).
    Note: lambda_LR -> 0 as chif -> 1, and Omega_LR = lambda_LR = 3**(-3/2) at chif = 0.
    """
    chif = float(np.clip(chif, -0.9999, 0.9999))
    r = 2.0 * (1.0 + np.cos(2.0 * np.arccos(-chif) / 3.0))
    Om = 1.0 / (r ** 1.5 + chif)
    lam = np.sqrt(3.0) * (r * r - 2.0 * r + chif * chif) / (r * (2.0 * r * r - 3.0 * r + chif * chif))
    return Om, lam, r


def dw_basis_col(t, Mf, chif, m=2, alpha=0.855, beta=0.65, gamma=0.0088):
    """Exact DW waveform basis column (with t=0 at peak of |h_{22}| in M_f_true units).

    omega_DW(t) = alpha*m*Omega_LR/Mf - i * (beta*lambda_LR/Mf + gamma * t / Mf^2).
    -i int_0^t omega_DW(t') dt' = -i*(alpha*m*Om/Mf)*t - (beta*lam/Mf)*t - 0.5*(gamma/Mf^2)*t^2.
    """
    Om, lam, _ = light_ring_params(chif)
    return np.exp((-1j * alpha * m * Om / Mf - beta * lam / Mf) * t - 0.5 * (gamma / (Mf * Mf)) * t * t)


def fit_kerr_with_dw(t, y, w, t0, chif_true, modes, alpha=0.855, beta=0.65, gamma=0.0088):
    """Exact nonlinear MLE + Fisher for QNM modes + universal DW (Eq. 1-7 of 2612.31193)."""
    sw = np.sqrt(w)
    yw = y * sw
    tau = t - t0
    a_bounds = (-0.20, 0.98)

    def build_B(Mf, chif):
        oms = np.array([eval_qnm(md, chif) / Mf for md in modes], dtype=np.complex128)
        B_q = np.exp(-1j * np.outer(tau, oms))
        # Shift phase/norm of DW to t0 to keep conditioning clean
        Om, lam, _ = light_ring_params(chif)
        dw = np.exp((-1j * alpha * 2.0 * Om / Mf - beta * lam / Mf) * tau
                    - 0.5 * (gamma / (Mf * Mf)) * (t * t - t0 * t0))
        return np.column_stack([B_q, dw]), oms

    def res_vec(x):
        B, _ = build_B(x[0], x[1])
        Bw = B * sw[:, None]
        c, _, _, _ = np.linalg.lstsq(Bw, yw, rcond=None)
        rw = Bw @ c - yw
        return np.concatenate([rw.real, rw.imag])

    sol = least_squares(res_vec, np.array([1.0, np.clip(chif_true, -0.19, 0.979)]),
                        bounds=([0.5, a_bounds[0]], [2.0, a_bounds[1]]),
                        ftol=1e-12, xtol=1e-12, gtol=1e-12, max_nfev=250)
    Mf_h, chif_h = float(sol.x[0]), float(sol.x[1])
    B_h, _ = build_B(Mf_h, chif_h)
    c_h, _, _, _ = np.linalg.lstsq(B_h * sw[:, None], yw, rcond=None)
    res_h = y - B_h @ c_h
    rss = float(np.sum(w * np.abs(res_h) ** 2))
    norm_y2 = float(np.sum(w * np.abs(y) ** 2))
    h_h = B_h @ c_h
    mm = float(1.0 - np.sum(w * np.real(y * np.conj(h_h))) / np.sqrt(norm_y2 * np.sum(w * np.abs(h_h) ** 2)))

    # Fisher matrix at true (1, chif_true) using numerical central diffs wrt (Mf, chif)
    B_t, oms_t = build_B(1.0, chif_true)
    c_t, _, _, _ = np.linalg.lstsq(B_t * sw[:, None], yw, rcond=None)
    eps = 1e-6
    BpM, _ = build_B(1.0 + eps, chif_true)
    BmM, _ = build_B(1.0 - eps, chif_true)
    Bpc, _ = build_B(1.0, chif_true + eps)
    Bmc, _ = build_B(1.0, chif_true - eps)
    d_dM = ((BpM - BmM) / (2.0 * eps)) @ c_t
    d_dchi = ((Bpc - Bmc) / (2.0 * eps)) @ c_t
    Kt = B_t.shape[1]
    J = np.empty((len(t), 2 + 2 * Kt), dtype=np.complex128)
    J[:, 0] = d_dM
    J[:, 1] = d_dchi
    for k in range(Kt):
        J[:, 2 + 2 * k] = B_t[:, k]
        J[:, 2 + 2 * k + 1] = 1j * B_t[:, k]
    Jw = J * sw[:, None]
    F = np.real(Jw.conj().T @ Jw)
    cov = np.linalg.pinv(F)
    sig_M = float(np.sqrt(max(cov[0, 0], 0.0)))
    sig_c = float(np.sqrt(max(cov[1, 1], 0.0)))

    # Also fixed-frequency C_220 at true Kerr
    G = (B_t * sw[:, None]).conj().T @ (B_t * sw[:, None])
    F_c = np.empty((2 * Kt, 2 * Kt))
    F_c[0::2, 0::2] = G.real
    F_c[0::2, 1::2] = -G.imag
    F_c[1::2, 0::2] = G.imag
    F_c[1::2, 1::2] = G.real
    cov_c = np.linalg.pinv(F_c)
    C220_ref = c_t[0] * np.exp(1j * oms_t[0] * t0)
    sc = float(np.exp(-2.0 * oms_t[0].imag * t0))
    cc = cov_c[:2, :2] * sc
    u = np.array([C220_ref.real, C220_ref.imag]) / max(abs(C220_ref), 1e-30)
    sig_A220_u1 = float(np.sqrt(max(u @ cc @ u, 0.0)))
    return {
        "dMf": Mf_h - 1.0, "dchif": chif_h - chif_true,
        "sig_Mf_u1": sig_M, "sig_chif_u1": sig_c,
        "rss": rss, "mismatch": mm,
        "A220_ref": float(abs(C220_ref)), "sig_A220_u1": sig_A220_u1,
    }


def main():
    t_wall = time.time()
    all_modes = [(2, 2, 0), (2, 2, 1), (2, 2, 2), (2, 2, 3), (2, 2, 4), (3, 2, 0), (2, -2, 0)]
    build_qnm_splines(all_modes)
    cat = {r["sid"]: r for r in json.load(open(os.path.join(DATA_DIR, "catalog_summary.json")))}

    # 1. Time-step convergence
    print("=== 1. dt convergence ===")
    dt_conv = []
    for sid in ["1155", "0305", "0185", "0178"]:
        for dt in [0.4, 0.2, 0.1, 0.05]:
            r = analyze_simulation(cat[sid], dt=dt, T_end_cap=100.0,
                                   mode_sets={"N2": [(2, 2, 0), (2, 2, 1), (2, 2, 2)],
                                              "N2_mix": [(2, 2, 0), (2, 2, 1), (2, 2, 2), (3, 2, 0)]})
            x2 = r["X_table"]["N2"]
            rec = {
                "sid": sid, "dt": dt,
                "GoF_100": x2["beta_gof"]["100"], "Kerr_100": x2["beta_kerr_max"]["100"],
                "Agn_100": x2["beta_agn_max"]["100"], "A220_100": x2["beta_A220_abs"]["100"],
                "A222_100": x2["beta_A222_abs"]["100"],
                "A220_inf": r["C_inf"]["(2,2,0)"][2],
                "dMf_t8": r["curves"]["N2"]["dMf"][list(r["t0_grid"]).index(8.0)],
                "mm_t8": r["curves"]["N2"]["mismatch"][list(r["t0_grid"]).index(8.0)],
            }
            dt_conv.append(rec)
            print(f"  SXS:{sid} dt={dt:4.2f}: GoF={rec['GoF_100']:5.2f} Kerr={rec['Kerr_100']:5.2f} Agn={rec['Agn_100']:5.2f} A220={rec['A220_100']:5.2f} dMf(8)={rec['dMf_t8']:+.6f} M(8)={rec['mm_t8']:.3e}")

    # 2. T_end convergence
    print("\n=== 2. T_end convergence ===")
    tend_conv = []
    for sid in ["1155", "0305", "0185"]:
        for Tend in [60.0, 80.0, 100.0, 120.0, 140.0]:
            r = analyze_simulation(cat[sid], dt=0.1, T_end_cap=Tend,
                                   mode_sets={"N2": [(2, 2, 0), (2, 2, 1), (2, 2, 2)],
                                              "N2_mix": [(2, 2, 0), (2, 2, 1), (2, 2, 2), (3, 2, 0)]})
            x2 = r["X_table"]["N2"]
            rec = {
                "sid": sid, "T_end_actual": r["T_end"], "T_end_cap": Tend,
                "GoF_100": x2["beta_gof"]["100"], "Kerr_100": x2["beta_kerr_max"]["100"],
                "Agn_100": x2["beta_agn_max"]["100"], "A220_100": x2["beta_A220_abs"]["100"],
                "A220_inf": r["C_inf"]["(2,2,0)"][2],
                "mm_t8": r["curves"]["N2"]["mismatch"][list(r["t0_grid"]).index(8.0)],
            }
            tend_conv.append(rec)
            print(f"  SXS:{sid} T_end={r['T_end']:5.1f}: GoF={rec['GoF_100']:5.2f} Kerr={rec['Kerr_100']:5.2f} Agn={rec['Agn_100']:5.2f} A220={rec['A220_100']:5.2f} A220_inf={rec['A220_inf']:.6f} M(8)={rec['mm_t8']:.3e}")

    # 3. SXS NR Lev convergence
    print("\n=== 3. SXS NR resolution (Lev) convergence ===")
    lev_conv = []
    for sid in ["0305", "1155", "2477", "0178", "1137"]:
        base_entry = cat[sid]
        lev_names = [x["lev"] for x in base_entry["levs"]]
        # Compute aligned mismatch of each Lev vs highest Lev
        hi_tag = lev_names[-1]
        d_hi = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{hi_tag}.npz"))
        h_hi_raw, _, _ = estimate_and_remove_dc(d_hi["t"], d_hi["h_22"], float(base_entry["chif"]))
        t_grid = np.arange(0.0, min(100.0, float(d_hi["t"][-1] - 0.1)), 0.1)
        hh = CubicSpline(d_hi["t"], h_hi_raw.real)(t_grid) + 1j * CubicSpline(d_hi["t"], h_hi_raw.imag)(t_grid)
        for lv in lev_names:
            e_lv = dict(base_entry)
            e_lv["hi_lev"] = lv
            e_lv["lo_lev"] = None
            r = analyze_simulation(e_lv, dt=0.1, T_end_cap=100.0,
                                   mode_sets={"N2": [(2, 2, 0), (2, 2, 1), (2, 2, 2)]})
            x2 = r["X_table"]["N2"]
            mm_vs_hi = 0.0
            if lv != hi_tag:
                d_lv = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{lv}.npz"))
                h_lv_raw, _, _ = estimate_and_remove_dc(d_lv["t"], d_lv["h_22"], float(base_entry["chif"]))
                Te = min(t_grid[-1], float(d_lv["t"][-1] - 0.1))
                hl = CubicSpline(d_lv["t"], h_lv_raw.real)(np.minimum(t_grid, Te)) + 1j * CubicSpline(d_lv["t"], h_lv_raw.imag)(np.minimum(t_grid, Te))
                mm_vs_hi = phase_time_aligned_mismatch(t_grid, hh, hl, 0.0, Te)
            rec = {
                "sid": sid, "lev": lv, "mm_vs_hi_t0": mm_vs_hi,
                "GoF_100": x2["beta_gof"]["100"], "Kerr_100": x2["beta_kerr_max"]["100"],
                "Kerr_500": x2["beta_kerr_max"]["500"], "A220_100": x2["beta_A220_abs"]["100"],
                "A220_500": x2["beta_A220_abs"]["500"],
                "A220_inf": r["C_inf"]["(2,2,0)"][2],
                "A221_inf": r["C_inf"]["(2,2,1)"][2],
                "A222_inf": r["C_inf"]["(2,2,2)"][2],
            }
            lev_conv.append(rec)
            print(f"  SXS:{sid} {lv:>4}: M_vs_hi={mm_vs_hi:.2e} | @100 GoF={rec['GoF_100']:5.2f} Kerr={rec['Kerr_100']:5.2f} A220={rec['A220_100']:5.2f} | @500 Kerr={rec['Kerr_500']:5.2f} A220={rec['A220_500']:5.2f} | A220_inf={rec['A220_inf']:.5f}")

    # 4. Peak-time definition sensitivity on 1155, 1220 (q=4), 0185 (q=10), 0178 (chi=+0.994)
    print("\n=== 4. Peak-time offset sensitivity (|h22| vs sum_{lm}|h_lm|^2 vs news |dh22/dt|) ===")
    peak_sens = []
    for sid in ["1155", "1220", "0185", "0178"]:
        row = cat[sid]
        d = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{row['hi_lev']}.npz"))
        t = d["t"]
        h22 = d["h_22"]
        tot2 = np.abs(h22) ** 2 + np.abs(d["h_32"]) ** 2 + np.abs(d["h_21"]) ** 2 + np.abs(d["h_33"]) ** 2 + np.abs(d["h_44"]) ** 2
        # Include m < 0 symmetric factor of 2 since all loaded modes have m > 0
        dt_u = 0.05
        tg = np.arange(-15.0, 15.0, dt_u)
        tot_s = CubicSpline(t, tot2)(tg)
        t_pk_tot = float(tg[np.argmax(tot_s)])
        h22_r = CubicSpline(t, h22.real)
        h22_i = CubicSpline(t, h22.imag)
        news_abs = np.abs(h22_r(tg, 1) + 1j * h22_i(tg, 1))
        t_pk_news = float(tg[np.argmax(news_abs)])
        print(f"  SXS:{sid} q={row['q']:4.1f} chif={row['chif']:.3f}: t_pk_tot - t_pk_22 = {t_pk_tot:+.2f} M_f | t_pk_news - t_pk_22 = {t_pk_news:+.2f} M_f")
        peak_sens.append({"sid": sid, "q": row["q"], "chif": row["chif"],
                          "dt_tot_minus_22": t_pk_tot, "dt_news_minus_22": t_pk_news})

    # 5. Direct Wave (2612.31193) comparison on nonspinning q=1..15 and 0305
    print("\n=== 5. Direct Wave (arXiv:2612.31193) comparison ===")
    dw_results = []
    dw_sids = ["1155", "0305", "1166", "1179", "1220", "0296", "0185", "2477", "1137", "0178"]
    t0_dw_grid = np.arange(-15.0, 20.1, 1.0)
    for sid in dw_sids:
        row = cat[sid]
        chif = float(row["chif"])
        d = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{row['hi_lev']}.npz"))
        t_raw, h_raw = d["t"], d["h_22"]
        h_raw, _, _ = estimate_and_remove_dc(t_raw, h_raw, chif)
        T_end = min(100.0, float(t_raw[-1] - 0.1))
        t_u = np.arange(-15.0, T_end + 1e-12, 0.1)
        h_u = CubicSpline(t_raw, h_raw.real)(t_u) + 1j * CubicSpline(t_raw, h_raw.imag)(t_u)
        m0 = t_u >= 0.0
        norm0 = float(np.sqrt(np.sum(trapz_weights(t_u[m0]) * np.abs(h_u[m0]) ** 2)))
        # Reference asymptotic C_220 from {(2,2,0), (3,2,0)} on [25, 42] M_f
        oms_0m = np.array([eval_qnm((2, 2, 0), chif), eval_qnm((3, 2, 0), chif)])
        c220s = []
        for t0f in np.arange(25.0, min(42.5, T_end - 25.0), 1.0):
            mf = (t_u >= t0f) & (t_u <= T_end)
            _, _, _, _, cr = varproj_fit(t_u[mf], h_u[mf], trapz_weights(t_u[mf]), oms_0m, t0f)
            c220s.append(cr[0])
        A220_inf = float(abs(np.median(np.real(c220s)) + 1j * np.median(np.imag(c220s))))

        entry_dw = {"sid": sid, "q": row["q"], "chif": chif, "A220_inf": A220_inf, "models": {}}
        for mname, modes in [
            ("N0_mix_DW", [(2, 2, 0), (3, 2, 0)]),
            ("N1_mix_DW", [(2, 2, 0), (2, 2, 1), (3, 2, 0)]),
        ]:
            b_gof, b_kerr, b_A220, mms = [], [], [], []
            for t0 in t0_dw_grid:
                mt = t_u >= t0
                r = fit_kerr_with_dw(t_u[mt], h_u[mt], trapz_weights(t_u[mt]), t0, chif, modes)
                b_gof.append(np.sqrt(r["rss"]) / norm0)
                b_kerr.append(max(abs(r["dMf"]) / (norm0 * r["sig_Mf_u1"]),
                                  abs(r["dchif"]) / (norm0 * r["sig_chif_u1"])))
                b_A220.append(abs(r["A220_ref"] - A220_inf) / (norm0 * r["sig_A220_u1"]))
                mms.append(r["mismatch"])
            b_gof, b_kerr, b_A220 = np.array(b_gof), np.array(b_kerr), np.array(b_A220)
            entry_dw["models"][mname] = {
                "t0_grid": t0_dw_grid.tolist(),
                "beta_gof": b_gof.tolist(),
                "beta_kerr": b_kerr.tolist(),
                "beta_A220": b_A220.tolist(),
                "mismatch": mms,
                "X_gof_100": compute_start_time(t0_dw_grid, b_gof, 100.0, t_cap=16.0, min_window=5.0),
                "X_kerr_100": compute_start_time(t0_dw_grid, b_kerr, 100.0, t_cap=16.0, min_window=5.0),
                "X_A220_100": compute_start_time(t0_dw_grid, b_A220, 100.0, t_cap=16.0, min_window=5.0),
                "X_gof_50": compute_start_time(t0_dw_grid, b_gof, 50.0, t_cap=16.0, min_window=5.0),
                "X_kerr_50": compute_start_time(t0_dw_grid, b_kerr, 50.0, t_cap=16.0, min_window=5.0),
                "X_A220_50": compute_start_time(t0_dw_grid, b_A220, 50.0, t_cap=16.0, min_window=5.0),
            }
        m1 = entry_dw["models"]["N1_mix_DW"]
        m0 = entry_dw["models"]["N0_mix_DW"]
        print(f"  SXS:{sid} q={row['q']:4.1f} chif={chif:.3f} | N0m+DW@100: GoF={m0['X_gof_100']:5.1f} Kerr={m0['X_kerr_100']:5.1f} A220={m0['X_A220_100']:5.1f} | "
              f"N1m+DW@100: GoF={m1['X_gof_100']:5.1f} Kerr={m1['X_kerr_100']:5.1f} A220={m1['X_A220_100']:5.1f}")
        dw_results.append(entry_dw)

    # 6. Raw vs DC-removed sensitivity on SXS:1137, 0329, 1155, 0178
    print("\n=== 6. DC/memory offset sensitivity (raw vs DC-removed) ===")
    dc_sens = []
    for sid in ["1137", "0329", "1155", "0178"]:
        r_clean = analyze_simulation(cat[sid], dt=0.1, T_end_cap=100.0, remove_dc=True,
                                     mode_sets={"N2": [(2, 2, 0), (2, 2, 1), (2, 2, 2)]})
        r_raw = analyze_simulation(cat[sid], dt=0.1, T_end_cap=100.0, remove_dc=False,
                                   mode_sets={"N2": [(2, 2, 0), (2, 2, 1), (2, 2, 2)]})
        print(f"  SXS:{sid} |dc|={r_clean['dc_removed'][2]:.2e} (sig={r_clean['dc_removed'][3]:.1f}) | "
              f"@100 GoF clean={r_clean['X_table']['N2']['beta_gof']['100']:.1f} raw={r_raw['X_table']['N2']['beta_gof']['100']:.1f} | "
              f"@500 Kerr clean={r_clean['X_table']['N2']['beta_kerr_max']['500']:.1f} raw={r_raw['X_table']['N2']['beta_kerr_max']['500']:.1f}")
        dc_sens.append({"sid": sid, "dc_abs": r_clean["dc_removed"][2], "dc_sig": r_clean["dc_removed"][3],
                        "X_gof_100_clean": r_clean["X_table"]["N2"]["beta_gof"]["100"],
                        "X_gof_100_raw": r_raw["X_table"]["N2"]["beta_gof"]["100"],
                        "X_kerr_500_clean": r_clean["X_table"]["N2"]["beta_kerr_max"]["500"],
                        "X_kerr_500_raw": r_raw["X_table"]["N2"]["beta_kerr_max"]["500"]})

    # 7. Spherical-spheroidal mixing validation: compare C_{320} in h_22 against h_32 * mu_{22,320}/mu_{32,320}
    print("\n=== 6. Spherical-spheroidal (3,2,0) mixing check ===")
    mix_check = []
    for sid in ["1155", "1166", "1220", "0185", "2477", "1137", "0178"]:
        row = cat[sid]
        chif = float(row["chif"])
        d = np.load(os.path.join(DATA_DIR, f"SXS_BBH_{sid}_{row['hi_lev']}.npz"))
        t = d["t"]
        m = (t >= 25.0) & (t <= min(55.0, float(t[-1] - 0.1)))
        tm, wm = t[m], trapz_weights(t[m])
        om220 = eval_qnm((2, 2, 0), chif)
        om320 = eval_qnm((3, 2, 0), chif)
        _, _, _, _, c22 = varproj_fit(tm, d["h_22"][m], wm, [om220, om320], 25.0)
        _, _, _, _, c32 = varproj_fit(tm, d["h_32"][m], wm, [om220, om320], 25.0)
        mu2_3 = qnm_mixing(2, 3, 2, 0, chif)
        mu3_3 = qnm_mixing(3, 3, 2, 0, chif)
        mu3_2 = qnm_mixing(3, 2, 2, 0, chif)
        mu2_2 = qnm_mixing(2, 2, 2, 0, chif)
        ratio_320_pred = abs(mu2_3 / mu3_3)
        ratio_320_meas = abs(c22[1] / c32[1]) if abs(c32[1]) > 1e-8 else np.nan
        ratio_220_pred = abs(mu3_2 / mu2_2)
        ratio_220_meas = abs(c32[0] / c22[0]) if abs(c22[0]) > 1e-8 else np.nan
        print(f"  SXS:{sid} chif={chif:.3f} | |c320_in_22 / c320_in_32| meas={ratio_320_meas:.4f} pred={ratio_320_pred:.4f} | "
              f"|c220_in_32 / c220_in_22| meas={ratio_220_meas:.4f} pred={ratio_220_pred:.4f}")
        mix_check.append({
            "sid": sid, "chif": chif,
            "ratio_320_meas": float(ratio_320_meas), "ratio_320_pred": float(ratio_320_pred),
            "ratio_220_meas": float(ratio_220_meas), "ratio_220_pred": float(ratio_220_pred),
        })

    out = {
        "dt_convergence": dt_conv,
        "tend_convergence": tend_conv,
        "lev_convergence": lev_conv,
        "peak_time_sensitivity": peak_sens,
        "direct_wave_comparison": dw_results,
        "dc_offset_sensitivity": dc_sens,
        "mixing_validation": mix_check,
    }
    out_path = os.path.join(OUT_DIR, "convergence_and_dw.json")
    json.dump(out, open(out_path, "w"), indent=2)
    print(f"\nSaved {out_path} in {time.time() - t_wall:.1f}s")


if __name__ == "__main__":
    main()
