"""Experiment Suite E: Apples-to-apples channel comparison (resonant rho peak vs
non-resonant I=2 S-wave) and clean separation of extrapolation bias, finite-basis
HLT truncation error, noise-induced HLT regularization bias, and statistical noise.

Produces data/comparison_and_separation_results.json containing:
  E1. Exact audit & decomposition of the stored B3 single-draw data in
      data/hlt_study_results.json (both fixed-eps vs smeared/unsmeared and
      linear eps->0 extrapolation vs exact noiseless linear fit for rho and I=2).
  E2. Full B2-equivalent fixed-eps HLT phase diagram for I=2 S-wave (m_pi L=16,
      N=24, tau0=0.26, alpha=-0.5, rho_corr=0.85, eps in {0.2..2.0}, eta0 in {1e-2..1e-8}),
      evaluated relative to BOTH smeared M_0^{L,eps} and unsmeared M_0^{inf,0}.
  E3. 400-draw correlated Monte Carlo + deterministic oracle + zero-noise (lam=0,
      exact mpmath) finite-N basis baseline across rho F_pi, rho M_1, and I=2 M_0
      at m_pi L = 16 (and m_pi L = 24 volume check), comparing all channels identically:
        - Fixed-eps (vs smeared X^{L,eps} and vs unsmeared X^{inf,0}, including matched eps/E_cm)
        - Linear eps->0 on {0.5, 0.75, 1.0} (all 3 channels)
        - Low-bias inverse-amplitude Pade [1/1] (F_pi) & [0/1] (M_1) on {0.5, 0.75, 1.0, 1.5}
          and wide window {1.0, 1.5, 2.0, 2.5} (extending oracle to eta0=1e-8, 1e-10)
        - HLT-resolved wide-window linear eps->0 on {1.0, 1.5, 2.0} for I=2 S-wave
        - Cross-check comparing correlated-across-eps vs independent-per-eps noise draws
        - Finite-N check comparing lam=0 N=24 vs N=32 in exact mpmath on {0.5, 0.75, 1.0, 1.5}
  E4. Pure unbiased-endpoint noise Monte Carlo (2000 draws) on exact smeared rho values
      confirming analytic Pade [0/1]/[1/1] leverage independent of HLT bias.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np
import mpmath as mp

from pipi_fv_model import PipiPWaveModel, PipiI2SWaveModel
from hlt_solver import HLTCache
from run_hlt_study import build_correlator, build_cov


OUT_DIR = Path(__file__).resolve().parent / "data"
EXPS = np.linspace(0.0, -30.0, 16)


# ---------------------------------------------------------------------------
# Linear & Pade extrapolators
# ---------------------------------------------------------------------------

def ols_lin_c(xs: np.ndarray, zs: np.ndarray) -> complex:
    return complex(np.polyfit(xs, zs.real, 1)[-1], np.polyfit(xs, zs.imag, 1)[-1])


def wls_lin_c(xs: np.ndarray, zs: np.ndarray, es_r: np.ndarray, es_i: np.ndarray) -> complex:
    out = []
    for ys, es in [(zs.real, es_r), (zs.imag, es_i)]:
        w = 1.0 / np.maximum(es, 1e-12)
        X = np.vstack([np.ones_like(xs), xs]).T
        c = np.linalg.lstsq(X * w[:, None], ys * w, rcond=None)[0]
        out.append(float(c[0]))
    return complex(out[0], out[1])


def ols_pade01_c(xs: np.ndarray, zs: np.ndarray) -> complex:
    c = np.polyfit(xs, 1.0 / zs, 1)
    return 1.0 / c[-1]


def w_pade01_c(xs: np.ndarray, zs: np.ndarray, es_r: np.ndarray, es_i: np.ndarray) -> complex:
    inv = 1.0 / zs
    sig_inv = np.hypot(es_r, es_i) / np.maximum(np.abs(zs) ** 2, 1e-30)
    w = 1.0 / np.maximum(sig_inv, 1e-12)
    X = np.vstack([np.ones_like(xs), xs]).T
    c = np.linalg.lstsq(X * w[:, None], inv * w, rcond=None)[0]
    return 1.0 / c[0]


def pade11_c(xs: np.ndarray, zs: np.ndarray) -> complex:
    A = np.column_stack([np.ones_like(xs), xs, -xs * zs])
    coef, _, _, _ = np.linalg.lstsq(A, zs, rcond=None)
    return complex(coef[0])


def w_pade11_c(xs: np.ndarray, zs: np.ndarray, es_r: np.ndarray, es_i: np.ndarray) -> complex:
    w = 1.0 / np.maximum(np.hypot(es_r, es_i), 1e-12)
    A = np.column_stack([np.ones_like(xs), xs, -xs * zs])
    coef, _, _, _ = np.linalg.lstsq(A * w[:, None], zs * w, rcond=None)
    return complex(coef[0])


# ---------------------------------------------------------------------------
# Fast HLT ridge precomputation & vectorized SA selection
# ---------------------------------------------------------------------------

def precompute_ridge(cache: HLTCache, kernel: str, cov: np.ndarray, scale_factor: float) -> dict:
    with mp.workdps(cache.dps):
        a_scale = float(cache.A[0, 0])
    c_scale = float(np.max(np.diag(cov)))
    lam_ref = a_scale / max(c_scale, 1e-300)
    G = np.zeros((len(EXPS), cache.N), dtype=np.float64)
    stats = np.zeros(len(EXPS), dtype=np.float64)
    Asqrts = np.zeros(len(EXPS), dtype=np.float64)
    for i, ex in enumerate(EXPS):
        lam = lam_ref * (10.0 ** ex)
        s = cache.solve(kernel, lam=lam, cov=cov)
        G[i] = scale_factor * s["g"]
        stats[i] = abs(scale_factor) * s["stat_err"]
        Asqrts[i] = s["A_sqrt_ratio"]
    return {"G": G, "stats": stats, "Asqrts": Asqrts}


def pick_oracle(vals_mean: np.ndarray, stats: np.ndarray, true_val: float):
    biases = vals_mean - true_val
    tots = np.hypot(biases, stats)
    idx = int(np.argmin(tots))
    return idx, float(vals_mean[idx]), float(stats[idx]), float(biases[idx]), float(tots[idx])


def pick_sa_batch(vals_2d: np.ndarray, stats: np.ndarray, Asqrts: np.ndarray):
    """Exact same SA selection rule as run_hlt_study.hlt_lambda_scan over M draws."""
    M, K = vals_2d.shape
    out_val = np.zeros(M, dtype=np.float64)
    out_stat = np.zeros(M, dtype=np.float64)
    out_sys = np.zeros(M, dtype=np.float64)
    out_tot = np.zeros(M, dtype=np.float64)
    cands_fb = [i for i in range(K - 1) if Asqrts[i] < 0.45]
    if not cands_fb:
        cands_fb = list(range(K - 1))
    for m in range(M):
        v = vals_2d[m]
        sa_idx = None
        for i in range(K - 2):
            d1 = abs(v[i + 1] - v[i])
            if Asqrts[i] < 0.30 and d1 <= stats[i + 1]:
                sa_idx = i
                break
        if sa_idx is None:
            best_i = cands_fb[0]
            best_sc = float("inf")
            for i in cands_fb:
                sc = math.hypot(stats[i], abs(v[i + 1] - v[i]))
                if sc < best_sc:
                    best_sc = sc
                    best_i = i
            sa_idx = best_i
        out_val[m] = v[sa_idx]
        out_stat[m] = stats[sa_idx]
        out_sys[m] = abs(v[min(sa_idx + 1, K - 1)] - v[sa_idx])
        out_tot[m] = math.hypot(out_stat[m], out_sys[m])
    return out_val, out_stat, out_sys, out_tot


def build_correlator_mp(
    eigs: np.ndarray,
    weights: np.ndarray,
    N: int,
    tau0: float,
    dps: int = 120,
    sub_disc: tuple[float, float] | None = None,
) -> list:
    """Exact high-precision correlator C(k*tau0), k=1..N, using repeated powers for speed."""
    with mp.workdps(dps):
        tau_m = mp.mpf(str(tau0))
        acc = [mp.mpf(0) for _ in range(N)]
        for en, w in zip(eigs, weights):
            if w == 0.0:
                continue
            wm = mp.mpf(float(w))
            q = mp.exp(-mp.mpf(float(en)) * tau_m)
            p = q
            for k in range(N):
                acc[k] += wm * p
                p *= q
        if sub_disc is not None:
            E0, d0 = sub_disc
            dm = mp.mpf(float(d0))
            q = mp.exp(-mp.mpf(float(E0)) * tau_m)
            p = q
            for k in range(N):
                acc[k] -= dm * p
                p *= q
        return acc


def summary_stats(rel_arr: np.ndarray) -> dict:
    q25, med, q75 = np.percentile(rel_arr, [25, 50, 75])
    return {
        "med": float(med),
        "q25": float(q25),
        "q75": float(q75),
        "rms": float(math.sqrt(float(np.mean(rel_arr ** 2)))),
        "mean": float(np.mean(rel_arr)),
    }


# ---------------------------------------------------------------------------
# E1: Exact audit of stored B3 single-draw data
# ---------------------------------------------------------------------------

def run_e1_b3_audit() -> dict:
    print("=== E1: Exact audit & decomposition of stored B3 single-draw data ===")
    hlt = json.loads((OUT_DIR / "hlt_study_results.json").read_text())
    b3 = hlt["B3"]
    F_inf = complex(*b3["F_true_inf"])
    M_inf = complex(*b3["M_true_inf"])
    M2_inf = complex(*b3["M2_true_inf"])

    rho_audit = []
    for t in b3["tiers"]:
        eta0 = t["eta0"]
        for obs, grid, target in [("F_pi", t["grid_F"], F_inf), ("M_1", t["grid_M"], M_inf)]:
            for L in [16.0, 24.0]:
                sub = [r for r in grid if r["L"] == L and r["eps"] in (0.5, 0.75, 1.0)]
                xs = np.array([r["eps"] for r in sub])
                vals = np.array([complex(*r["val"]) for r in sub])
                exL = np.array([complex(*r["exact_L"]) for r in sub])
                es_r = np.array([r["tot_sa"][0] for r in sub])
                es_i = np.array([r["tot_sa"][1] for r in sub])
                eInf0 = complex(*sub[0]["exact_inf_E0"])

                fixed_rows = []
                for r in sub:
                    v = complex(*r["val"])
                    eL = complex(*r["exact_L"])
                    eI = complex(*r["exact_inf_E0"])
                    fixed_rows.append({
                        "eps": r["eps"],
                        "rel_vs_smeared": abs(v - eL) / abs(eL),
                        "rel_vs_unsmeared_E0": abs(v - eI) / abs(eI),
                        "smearing_bias": abs(eL - eI) / abs(eI),
                    })

                v_noisy_wls = wls_lin_c(xs, vals, es_r, es_i)
                v_noisy_ols = ols_lin_c(xs, vals)
                v_exact_wls = wls_lin_c(xs, exL, es_r, es_i)
                v_exact_ols = ols_lin_c(xs, exL)
                row = {
                    "obs": obs, "L": L, "eta0": eta0,
                    "fixed_eps": fixed_rows,
                    "noisy_wls_rel_vs_3877": abs(v_noisy_wls - target) / abs(target),
                    "noisy_wls_rel_vs_E0": abs(v_noisy_wls - eInf0) / abs(eInf0),
                    "noisy_ols_rel_vs_E0": abs(v_noisy_ols - eInf0) / abs(eInf0),
                    "noiseless_wls_same_weights_rel_vs_3877": abs(v_exact_wls - target) / abs(target),
                    "noiseless_ols_rel_vs_3877": abs(v_exact_ols - target) / abs(target),
                    "noiseless_ols_rel_vs_E0": abs(v_exact_ols - eInf0) / abs(eInf0),
                    "hlt_only_wls_shift_rel_vs_3877": abs(v_noisy_wls - v_exact_wls) / abs(target),
                }
                rho_audit.append(row)
                fe10 = [x for x in fixed_rows if x["eps"] == 1.0][0]
                print(f"  rho {obs:4s} L={L:2.0f} eta={eta0:.0e}: fixed(1.0) vsL={fe10['rel_vs_smeared']:.3f} vsInf={fe10['rel_vs_unsmeared_E0']:.3f} | "
                      f"WLS(noisy)={row['noisy_wls_rel_vs_3877']:.3f} vs WLS(noiseless)={row['noiseless_wls_same_weights_rel_vs_3877']:.3f} "
                      f"(OLS noiseless={row['noiseless_ols_rel_vs_3877']:.3f}, HLT shift={row['hlt_only_wls_shift_rel_vs_3877']:.3f})")

    i2_audit = []
    for t in b3["i2_tiers"]:
        eta0 = t["eta0"]
        sub = t["rows"]
        xs = np.array([r["eps"] for r in sub])
        vals = np.array([complex(*r["val"]) for r in sub])
        exL = np.array([complex(*r["exact_L"]) for r in sub])
        es_r = np.array([r["tot_sa"][0] for r in sub])
        es_i = np.array([r["tot_sa"][1] for r in sub])
        fixed_rows = []
        for r in sub:
            v = complex(*r["val"])
            eL = complex(*r["exact_L"])
            fixed_rows.append({
                "eps": r["eps"],
                "rel_vs_smeared": abs(v - eL) / abs(eL),
                "rel_vs_unsmeared": abs(v - M2_inf) / abs(M2_inf),
                "smearing_bias": abs(eL - M2_inf) / abs(M2_inf),
            })
        v_noisy_wls = wls_lin_c(xs, vals, es_r, es_i)
        v_noisy_ols = ols_lin_c(xs, vals)
        v_exact_ols = ols_lin_c(xs, exL)
        v_exact_wls = wls_lin_c(xs, exL, es_r, es_i)
        row = {
            "L": t["L"], "E0": t["E0"], "eta0": eta0,
            "fixed_eps": fixed_rows,
            "noisy_wls_rel_vs_inf": abs(v_noisy_wls - M2_inf) / abs(M2_inf),
            "noisy_ols_rel_vs_inf": abs(v_noisy_ols - M2_inf) / abs(M2_inf),
            "noiseless_ols_rel_vs_inf": abs(v_exact_ols - M2_inf) / abs(M2_inf),
            "noiseless_wls_rel_vs_inf": abs(v_exact_wls - M2_inf) / abs(M2_inf),
        }
        i2_audit.append(row)
        fe10 = [x for x in fixed_rows if x["eps"] == 1.0][0]
        print(f"  I=2 M_0  L=16 eta={eta0:.0e}: fixed(1.0) vsL={fe10['rel_vs_smeared']:.4f} vsInf={fe10['rel_vs_unsmeared']:.4f} | "
              f"WLS(noisy)={row['noisy_wls_rel_vs_inf']:.4f}, OLS(noisy)={row['noisy_ols_rel_vs_inf']:.4f}, OLS(noiseless)={row['noiseless_ols_rel_vs_inf']:.4f}")

    return {"rho_audit": rho_audit, "i2_audit": i2_audit}


# ---------------------------------------------------------------------------
# E2: Full B2-equivalent phase diagram for I=2 S-wave at L=16
# ---------------------------------------------------------------------------

def run_e2_i2_phase_diagram(m2: PipiI2SWaveModel, d2_16: dict) -> dict:
    print("\n=== E2: Full B2-equivalent HLT phase diagram for I=2 S-wave (L=16) ===")
    N = 24
    tau0 = 0.26
    E2 = d2_16["E_cm"]
    M2_inf0 = m2.M0_inf(complex(E2, 0.0))
    eps_list = [0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0]
    eta_list = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]

    caches = {e: HLTCache(N=N, tau0=tau0, E_cm=E2, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_list}
    ts = caches[eps_list[0]].ts
    C2 = build_correlator(d2_16["eigs"], d2_16["w_22"], ts, tau0, sub_disc=(E2, d2_16["disc_coeff"]))

    rows = []
    for eps in eps_list:
        h = caches[eps]
        M2L = m2.exact_smeared_from_weights(d2_16, eps)
        eps_bias = abs(M2L - M2_inf0) / abs(M2_inf0)
        for eta0 in eta_list:
            cov2 = build_cov(C2, ts, tau0, eta0, rho_corr=0.85, mode="parisi_lepage")
            r_re = precompute_ridge(h, "cauchy_im", cov2, -(eps ** 2))
            r_im = precompute_ridge(h, "cauchy_re", cov2, eps ** 2)
            vm_re = r_re["G"] @ C2
            vm_im = r_im["G"] @ C2
            _, om_re, os_re, ob_re, ot_re = pick_oracle(vm_re, r_re["stats"], M2L.real)
            _, om_im, os_im, ob_im, ot_im = pick_oracle(vm_im, r_im["stats"], M2L.imag)
            sm_re, ss_re, _, _ = pick_sa_batch(vm_re[None, :], r_re["stats"], r_re["Asqrts"])
            sm_im, ss_im, _, _ = pick_sa_batch(vm_im[None, :], r_im["stats"], r_im["Asqrts"])

            ora_vsL = math.hypot(ot_re, ot_im) / abs(M2L)
            ora_vsInf = math.hypot(math.hypot(om_re - M2_inf0.real, om_im - M2_inf0.imag),
                                   math.hypot(os_re, os_im)) / abs(M2_inf0)
            sa_vsL = math.hypot(math.hypot(sm_re[0] - M2L.real, sm_im[0] - M2L.imag),
                                math.hypot(ss_re[0], ss_im[0])) / abs(M2L)
            sa_vsInf = math.hypot(math.hypot(sm_re[0] - M2_inf0.real, sm_im[0] - M2_inf0.imag),
                                  math.hypot(ss_re[0], ss_im[0])) / abs(M2_inf0)
            rows.append({
                "eps": eps, "eps_over_Ecm": eps / E2, "eta0": eta0,
                "eps_bias_rel": eps_bias,
                "M0_exact_L": [M2L.real, M2L.imag],
                "M0_oracle_vsL_rel": ora_vsL,
                "M0_oracle_vsInf_rel": ora_vsInf,
                "M0_sa_vsL_rel": sa_vsL,
                "M0_sa_vsInf_rel": sa_vsInf,
                "M0_re_oracle_vsL_rel": ot_re / abs(M2L),
                "M0_im_oracle_vsL_rel": ot_im / abs(M2L),
            })
        sub = [r for r in rows if r["eps"] == eps and r["eta0"] in (1e-3, 1e-5, 1e-7)]
        print(f"  I=2 eps={eps:4.2f} (eps/E={eps/E2:.3f}, eb={eps_bias:.4f}): " +
              " | ".join(f"eta={r['eta0']:.0e}: ora(L/inf)={r['M0_oracle_vsL_rel']:.3f}/{r['M0_oracle_vsInf_rel']:.3f}" for r in sub))

    thresholds = []
    for eta0 in eta_list:
        sub = [r for r in rows if r["eta0"] == eta0]
        e20_L = next((r["eps_over_Ecm"] for r in sub if r["M0_oracle_vsL_rel"] <= 0.20), None)
        e10_L = next((r["eps_over_Ecm"] for r in sub if r["M0_oracle_vsL_rel"] <= 0.10), None)
        e20_I = next((r["eps_over_Ecm"] for r in sub if r["M0_oracle_vsInf_rel"] <= 0.20), None)
        e10_I = next((r["eps_over_Ecm"] for r in sub if r["M0_oracle_vsInf_rel"] <= 0.10), None)
        thresholds.append({
            "eta0": eta0,
            "min_eps_over_E_20pct_vsL": e20_L, "min_eps_over_E_10pct_vsL": e10_L,
            "min_eps_over_E_20pct_vsInf": e20_I, "min_eps_over_E_10pct_vsInf": e10_I,
        })
    return {
        "L": 16.0, "N": N, "tau0": tau0, "alpha": -0.5, "E_cm": E2,
        "M2_exact_inf_E0": [M2_inf0.real, M2_inf0.imag],
        "phase_diagram": rows,
        "thresholds": thresholds,
    }


# ---------------------------------------------------------------------------
# E3: Matched 400-draw MC + Oracle + Exact lam=0 Error Separation
# ---------------------------------------------------------------------------

def evaluate_extrapolation_family(
    extrap_name: str,
    win: list[float],
    fn_ols,
    fn_wls,
    exact_L_map: dict[float, complex],
    exact_inf0: complex,
    ora_mean: dict[float, complex],
    ora_draws: dict[float, np.ndarray],
    sa_draws: dict[float, np.ndarray],
    sa_err: dict[float, tuple[np.ndarray, np.ndarray]],
    lam0_map: dict[float, complex] | None,
) -> dict:
    xs = np.array(win, dtype=np.float64)
    n_mc = len(ora_draws[win[0]])
    abs_inf = abs(exact_inf0)

    ex_arr = np.array([exact_L_map[e] for e in win])
    ex_val = fn_ols(xs, ex_arr)
    noiseless_bias = abs(ex_val - exact_inf0) / abs_inf

    # Layer 1: zero-noise finite-N=24 basis error (lam=0 exact mpmath)
    lam0_info = None
    if lam0_map is not None and all(e in lam0_map for e in win):
        l0_val = fn_ols(xs, np.array([lam0_map[e] for e in win]))
        lam0_info = {
            "val": [l0_val.real, l0_val.imag],
            "basis_shift_rel": abs(l0_val - ex_val) / abs_inf,
            "tot_rel": abs(l0_val - exact_inf0) / abs_inf,
        }

    # Layer 2 (Oracle): deterministic reg shift + 400-draw stat scatter + HLT-only + total
    ora_m_val = fn_ols(xs, np.array([ora_mean[e] for e in win]))
    ora_d_vals = np.array([fn_ols(xs, np.array([ora_draws[e][k] for e in win])) for k in range(n_mc)])
    # Pure statistical noise only (exact smeared + zero-mean oracle stat fluctuations)
    pure_stat_vals = np.array([
        fn_ols(xs, np.array([exact_L_map[e] + (ora_draws[e][k] - ora_mean[e]) for e in win]))
        for k in range(n_mc)
    ])

    ora_reg_shift = abs(ora_m_val - ex_val) / abs_inf
    ora_stat_rel = np.abs(ora_d_vals - ora_m_val) / abs_inf
    ora_hlt_rel = np.abs(ora_d_vals - ex_val) / abs_inf
    ora_tot_rel = np.abs(ora_d_vals - exact_inf0) / abs_inf
    pure_stat_rel = np.abs(pure_stat_vals - ex_val) / abs_inf

    # Layer 2 (Blinded SA, 400 draws): both OLS and WLS
    sa_ols_vals = np.array([fn_ols(xs, np.array([sa_draws[e][k] for e in win])) for k in range(n_mc)])
    sa_wls_vals = np.array([
        fn_wls(
            xs,
            np.array([sa_draws[e][k] for e in win]),
            np.array([sa_err[e][0][k] for e in win]),
            np.array([sa_err[e][1][k] for e in win]),
        )
        for k in range(n_mc)
    ])

    return {
        "name": extrap_name,
        "window": win,
        "noiseless_extrap_val": [ex_val.real, ex_val.imag],
        "noiseless_extrap_bias": float(noiseless_bias),
        "lam0_N24": lam0_info,
        "oracle_mean_val": [ora_m_val.real, ora_m_val.imag],
        "oracle_reg_shift": float(ora_reg_shift),
        "oracle_stat": summary_stats(ora_stat_rel),
        "oracle_hlt_only": summary_stats(ora_hlt_rel),
        "oracle_tot": summary_stats(ora_tot_rel),
        "pure_stat_only": summary_stats(pure_stat_rel),
        "sa_ols_hlt_only": summary_stats(np.abs(sa_ols_vals - ex_val) / abs_inf),
        "sa_ols_tot": summary_stats(np.abs(sa_ols_vals - exact_inf0) / abs_inf),
        "sa_wls_hlt_only": summary_stats(np.abs(sa_wls_vals - ex_val) / abs_inf),
        "sa_wls_tot": summary_stats(np.abs(sa_wls_vals - exact_inf0) / abs_inf),
    }


def analyze_channel_mc(
    label: str,
    L: float,
    E0: float,
    C_exact: np.ndarray,
    exact_L_map: dict[float, complex],
    exact_inf0: complex,
    caches: dict[float, HLTCache],
    is_02: bool,
    is_rho: bool,
    eta_list: list[float],
    eps_all: list[float],
    lam0_map: dict[float, complex] | None = None,
    n_mc: int = 400,
    seed: int = 100,
    indep_across_eps: bool = False,
) -> dict:
    rng = np.random.default_rng(seed)
    tau0 = 0.26
    ts = caches[eps_all[0]].ts
    print(f"\n  --- {label} (L={L:.0f}, E0={E0:.5f}, indep_eps={indep_across_eps}) ---")

    eta_results = []
    for eta0 in eta_list:
        cov = build_cov(C_exact, ts, tau0, eta0, rho_corr=0.85, mode="parisi_lepage")
        if not indep_across_eps:
            C_draws_shared = rng.multivariate_normal(C_exact, cov, size=n_mc)

        ora_mean: dict[float, complex] = {}
        ora_draws: dict[float, np.ndarray] = {}
        ora_reg_vsL: dict[float, float] = {}
        ora_stat_vsL: dict[float, float] = {}
        sa_draws: dict[float, np.ndarray] = {}
        sa_err: dict[float, tuple[np.ndarray, np.ndarray]] = {}
        fixed_rows = []

        for eps in eps_all:
            h = caches[eps]
            exL = exact_L_map[eps]
            C_draws = rng.multivariate_normal(C_exact, cov, size=n_mc) if indep_across_eps else C_draws_shared
            if is_02:
                r_re = precompute_ridge(h, "cauchy_re", cov, eps)
                r_im = precompute_ridge(h, "cauchy_im", cov, eps)
            else:
                r_re = precompute_ridge(h, "cauchy_im", cov, -(eps ** 2))
                r_im = precompute_ridge(h, "cauchy_re", cov, eps ** 2)

            vm_re = r_re["G"] @ C_exact
            vm_im = r_im["G"] @ C_exact
            i_re, om_re, os_re, ob_re, _ = pick_oracle(vm_re, r_re["stats"], exL.real)
            i_im, om_im, os_im, ob_im, _ = pick_oracle(vm_im, r_im["stats"], exL.imag)
            ora_mean[eps] = complex(om_re, om_im)
            ora_draws[eps] = (C_draws @ r_re["G"][i_re]) + 1j * (C_draws @ r_im["G"][i_im])
            ora_reg_vsL[eps] = math.hypot(ob_re, ob_im) / abs(exL)
            ora_stat_vsL[eps] = math.hypot(os_re, os_im) / abs(exL)

            vd_re = C_draws @ r_re["G"].T
            vd_im = C_draws @ r_im["G"].T
            sv_re, _, _, se_re = pick_sa_batch(vd_re, r_re["stats"], r_re["Asqrts"])
            sv_im, _, _, se_im = pick_sa_batch(vd_im, r_im["stats"], r_im["Asqrts"])
            sa_draws[eps] = sv_re + 1j * sv_im
            sa_err[eps] = (se_re, se_im)

            eb = abs(exL - exact_inf0) / abs(exact_inf0)
            lam0_vsL = None if (lam0_map is None or eps not in lam0_map) else abs(lam0_map[eps] - exL) / abs(exL)
            fixed_rows.append({
                "eps": eps, "eps_over_Ecm": eps / E0,
                "smearing_bias": float(eb),
                "lam0_N24_vsL": lam0_vsL,
                "ora_reg_vsL": ora_reg_vsL[eps],
                "ora_stat_vsL": ora_stat_vsL[eps],
                "ora_vsL": summary_stats(np.abs(ora_draws[eps] - exL) / abs(exL)),
                "ora_vsInf": summary_stats(np.abs(ora_draws[eps] - exact_inf0) / abs(exact_inf0)),
                "sa_vsL": summary_stats(np.abs(sa_draws[eps] - exL) / abs(exL)),
                "sa_vsInf": summary_stats(np.abs(sa_draws[eps] - exact_inf0) / abs(exact_inf0)),
            })

        extraps = []
        # 1) Linear on {0.5, 0.75, 1.0} for every channel
        if all(e in eps_all for e in [0.5, 0.75, 1.0]):
            extraps.append(evaluate_extrapolation_family(
                "linear_0.5_1.0", [0.5, 0.75, 1.0], ols_lin_c, wls_lin_c,
                exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
            ))
        # 2) For rho: low-bias Pade on {0.5, 0.75, 1.0, 1.5} and wide window {1.0, 1.5, 2.0, 2.5}
        if is_rho:
            fn_p = pade11_c if is_02 else ols_pade01_c
            fn_pw = w_pade11_c if is_02 else w_pade01_c
            tag = "pade11" if is_02 else "pade01"
            if all(e in eps_all for e in [0.5, 0.75, 1.0, 1.5]):
                extraps.append(evaluate_extrapolation_family(
                    f"{tag}_0.5_1.5", [0.5, 0.75, 1.0, 1.5], fn_p, fn_pw,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))
            if all(e in eps_all for e in [1.0, 1.5, 2.0, 2.5]):
                extraps.append(evaluate_extrapolation_family(
                    f"{tag}_1.0_2.5", [1.0, 1.5, 2.0, 2.5], fn_p, fn_pw,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))
        else:
            # For I=2: HLT-resolved wide window linear on {1.0, 1.5, 2.0}
            if all(e in eps_all for e in [1.0, 1.5, 2.0]):
                extraps.append(evaluate_extrapolation_family(
                    "linear_1.0_2.0", [1.0, 1.5, 2.0], ols_lin_c, wls_lin_c,
                    exact_L_map, exact_inf0, ora_mean, ora_draws, sa_draws, sa_err, lam0_map,
                ))

        eta_results.append({"eta0": eta0, "fixed_eps": fixed_rows, "extrapolations": extraps})
        r10 = [r for r in fixed_rows if r["eps"] == 1.0][0]
        print(f"    eta={eta0:.0e} | eps=1.0: ora(L/inf)={r10['ora_vsL']['rms']:.3f}/{r10['ora_vsInf']['rms']:.3f}, "
              f"SA_med(L/inf)={r10['sa_vsL']['med']:.3f}/{r10['sa_vsInf']['med']:.3f}")
        for ex in extraps:
            l0s = "-" if ex["lam0_N24"] is None else f"{ex['lam0_N24']['basis_shift_rel']:.3f}"
            print(f"      {ex['name']:15s}: noiseless={ex['noiseless_extrap_bias']:.3f}, lam0_shift={l0s} | "
                  f"ora(reg={ex['oracle_reg_shift']:.3f}, stat_m={ex['oracle_stat']['med']:.3f}, "
                  f"hlt_m={ex['oracle_hlt_only']['med']:.3f}, tot_m={ex['oracle_tot']['med']:.3f}) | "
                  f"pure_stat_m={ex['pure_stat_only']['med']:.3f} | "
                  f"SA_WLS_m(hlt/tot)={ex['sa_wls_hlt_only']['med']:.3f}/{ex['sa_wls_tot']['med']:.3f}")

    return {
        "label": label, "L": L, "E0": E0, "indep_across_eps": indep_across_eps,
        "exact_inf_E0": [exact_inf0.real, exact_inf0.imag],
        "exact_L": {str(e): [exact_L_map[e].real, exact_L_map[e].imag] for e in eps_all},
        "eta_tiers": eta_results,
    }


def compute_lam0_mp(
    data: dict,
    E0: float,
    eps_list: list[float],
    N: int,
    tau0: float,
    dps: int,
    which: str,
) -> dict[float, complex]:
    """Exact zero-noise (lam=0) finite-N HLT reconstruction in arbitrary-precision mpmath."""
    if which == "F_pi":
        C_mp = build_correlator_mp(data["eigs"], data["w_02"], N, tau0, dps=dps)
    else:
        C_mp = build_correlator_mp(data["eigs"], data["w_22"], N, tau0, dps=dps, sub_disc=(E0, data["disc_coeff"]))
    out: dict[float, complex] = {}
    for eps in eps_list:
        h = HLTCache(N=N, tau0=tau0, E_cm=E0, eps=eps, E0=2.0, alpha=-0.5, dps=dps)
        with mp.workdps(dps):
            g_re = mp.lu_solve(h.A, h.f_re)
            g_im = mp.lu_solve(h.A, h.f_im)
            v_re = float(mp.fsum(g_re[i, 0] * C_mp[i] for i in range(N)))
            v_im = float(mp.fsum(g_im[i, 0] * C_mp[i] for i in range(N)))
        if which == "F_pi":
            out[eps] = complex(eps * v_re, eps * v_im)
        else:
            out[eps] = complex(-(eps ** 2) * v_im, (eps ** 2) * v_re)
    return out


# ---------------------------------------------------------------------------
# E4: Pure unbiased-endpoint noise Monte Carlo (analytic leverage check)
# ---------------------------------------------------------------------------

def run_e4_unbiased_leverage(
    exF: dict[float, complex],
    exM: dict[float, complex],
    F_inf0: complex,
    M_inf0: complex,
    e3_F: dict,
    e3_M: dict,
) -> dict:
    print("\n=== E4: Pure unbiased-endpoint noise MC (zero HLT bias, checking Pade leverage) ===")
    rng = np.random.default_rng(20261227)
    n_mc = 2000

    # Uniform relative noise levels on [0.5, 1.5] and [1.0, 2.5]
    uniform_rows = []
    for wname, win in [("[0.5,1.5]", [0.5, 0.75, 1.0, 1.5]), ("[1.0,2.5]", [1.0, 1.5, 2.0, 2.5])]:
        xs = np.array(win)
        F_ex_a = np.array([exF[e] for e in win])
        M_ex_a = np.array([exM[e] for e in win])
        Fp_ex = pade11_c(xs, F_ex_a)
        Mp_ex = ols_pade01_c(xs, M_ex_a)
        for sig in [0.005, 0.01, 0.02, 0.05, 0.10]:
            # Isotropic complex noise with RMS relative amplitude sig: Re/Im each std = sig/sqrt(2) * |val|
            nf = (rng.normal(0, sig / math.sqrt(2), (n_mc, len(win))) +
                  1j * rng.normal(0, sig / math.sqrt(2), (n_mc, len(win)))) * np.abs(F_ex_a)[None, :]
            nm = (rng.normal(0, sig / math.sqrt(2), (n_mc, len(win))) +
                  1j * rng.normal(0, sig / math.sqrt(2), (n_mc, len(win)))) * np.abs(M_ex_a)[None, :]
            Fp_d = np.array([pade11_c(xs, F_ex_a + nf[k]) for k in range(n_mc)])
            Mp_d = np.array([ols_pade01_c(xs, M_ex_a + nm[k]) for k in range(n_mc)])
            row = {
                "window": wname, "sig_rel": sig,
                "F_p11_shift": summary_stats(np.abs(Fp_d - Fp_ex) / abs(F_inf0)),
                "F_p11_tot": summary_stats(np.abs(Fp_d - F_inf0) / abs(F_inf0)),
                "M_p01_shift": summary_stats(np.abs(Mp_d - Mp_ex) / abs(M_inf0)),
                "M_p01_tot": summary_stats(np.abs(Mp_d - M_inf0) / abs(M_inf0)),
            }
            uniform_rows.append(row)
            print(f"  {wname} sig={sig:.3f}: M_p01 shift_med={row['M_p01_shift']['med']:.3f} (eff_kappa={row['M_p01_shift']['med']/sig:.2f}), "
                  f"tot_med={row['M_p01_tot']['med']:.3f} | F_p11 shift_med={row['F_p11_shift']['med']:.3f}, tot_med={row['F_p11_tot']['med']:.3f}")

    # Endpoint-specific unbiased noise matching the fixed-eps oracle HLT RMSE at each eta0
    oracle_matched_rows = []
    for eta0 in [1e-3, 1e-5, 1e-7]:
        tF = [t for t in e3_F["eta_tiers"] if t["eta0"] == eta0][0]
        tM = [t for t in e3_M["eta_tiers"] if t["eta0"] == eta0][0]
        sigF_map = {r["eps"]: r["ora_vsL"]["rms"] for r in tF["fixed_eps"]}
        sigM_map = {r["eps"]: r["ora_vsL"]["rms"] for r in tM["fixed_eps"]}
        for wname, win in [("[0.5,1.5]", [0.5, 0.75, 1.0, 1.5]), ("[1.0,2.5]", [1.0, 1.5, 2.0, 2.5])]:
            xs = np.array(win)
            F_ex_a = np.array([exF[e] for e in win])
            M_ex_a = np.array([exM[e] for e in win])
            sF = np.array([sigF_map[e] for e in win])
            sM = np.array([sigM_map[e] for e in win])
            Fp_ex = pade11_c(xs, F_ex_a)
            Mp_ex = ols_pade01_c(xs, M_ex_a)
            nf = (rng.normal(0, 1.0 / math.sqrt(2), (n_mc, len(win))) +
                  1j * rng.normal(0, 1.0 / math.sqrt(2), (n_mc, len(win)))) * (sF * np.abs(F_ex_a))[None, :]
            nm = (rng.normal(0, 1.0 / math.sqrt(2), (n_mc, len(win))) +
                  1j * rng.normal(0, 1.0 / math.sqrt(2), (n_mc, len(win)))) * (sM * np.abs(M_ex_a))[None, :]
            # Use weighted Pade when endpoints have different sigmas (best possible unbiased estimator!)
            Fp_d = np.array([w_pade11_c(xs, F_ex_a + nf[k], sF * np.abs(F_ex_a) / math.sqrt(2),
                                        sF * np.abs(F_ex_a) / math.sqrt(2)) for k in range(n_mc)])
            Mp_d = np.array([w_pade01_c(xs, M_ex_a + nm[k], sM * np.abs(M_ex_a) / math.sqrt(2),
                                        sM * np.abs(M_ex_a) / math.sqrt(2)) for k in range(n_mc)])
            row = {
                "eta0": eta0, "window": wname,
                "F_sig_endpoints": sF.tolist(), "M_sig_endpoints": sM.tolist(),
                "F_p11_shift": summary_stats(np.abs(Fp_d - Fp_ex) / abs(F_inf0)),
                "F_p11_tot": summary_stats(np.abs(Fp_d - F_inf0) / abs(F_inf0)),
                "M_p01_shift": summary_stats(np.abs(Mp_d - Mp_ex) / abs(M_inf0)),
                "M_p01_tot": summary_stats(np.abs(Mp_d - M_inf0) / abs(M_inf0)),
            }
            oracle_matched_rows.append(row)
            print(f"  Unbiased oracle-RMSE noise {wname} eta={eta0:.0e}: "
                  f"F_p11 tot_med={row['F_p11_tot']['med']:.3f} [IQR {row['F_p11_tot']['q25']:.3f},{row['F_p11_tot']['q75']:.3f}] | "
                  f"M_p01 tot_med={row['M_p01_tot']['med']:.3f} [IQR {row['M_p01_tot']['q25']:.3f},{row['M_p01_tot']['q75']:.3f}]")

    return {"uniform_noise": uniform_rows, "oracle_rmse_unbiased": oracle_matched_rows}


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    e1 = run_e1_b3_audit()

    m1 = PipiPWaveModel(3.877, 6.16, 12.0, name="CLS-D200")
    m2 = PipiI2SWaveModel(-0.0444, 12.0)

    print("\nPrecomputing exact finite-volume weights at L=16 and L=24...")
    d1_16 = m1.fv_spectral_weights(16.0, 3.877, k_cut=48.0)
    d2_16 = m2.fv_spectral_weights(16.0, 3.000, k_cut=48.0)
    d1_24 = m1.fv_spectral_weights(24.0, 3.877, k_cut=48.0)
    d2_24 = m2.fv_spectral_weights(24.0, 3.000, k_cut=48.0)

    e2 = run_e2_i2_phase_diagram(m2, d2_16)

    print("\n=== E3: 400-draw MC apples-to-apples comparison & 4-layer error separation ===")
    N = 24
    tau0 = 0.26
    eps_rho = [0.5, 0.75, 1.0, 1.5, 2.0, 2.5]
    eps_i2 = [0.5, 0.75, 1.0, 1.5, 2.0]

    # Exact zero-noise (lam=0) finite-N basis check at L=16 (N=24, plus N=32 convergence check on [0.5, 1.5])
    print("  Computing exact lam=0 (mpmath dps=120) N=24 finite-basis baselines at L=16...")
    lam0_F_24 = compute_lam0_mp(d1_16, d1_16["E_cm"], eps_rho, N=24, tau0=tau0, dps=120, which="F_pi")
    lam0_M_24 = compute_lam0_mp(d1_16, d1_16["E_cm"], eps_rho, N=24, tau0=tau0, dps=120, which="M_1")
    lam0_I2_24 = compute_lam0_mp(d2_16, d2_16["E_cm"], eps_i2, N=24, tau0=tau0, dps=120, which="M_0")

    print("  Computing exact lam=0 (mpmath dps=140) N=32 basis convergence check on [0.5, 1.5]...")
    lam0_F_32 = compute_lam0_mp(d1_16, d1_16["E_cm"], [0.5, 0.75, 1.0, 1.5], N=32, tau0=tau0, dps=140, which="F_pi")
    lam0_M_32 = compute_lam0_mp(d1_16, d1_16["E_cm"], [0.5, 0.75, 1.0, 1.5], N=32, tau0=tau0, dps=140, which="M_1")

    # Build L=16 caches & correlators
    E1_16 = d1_16["E_cm"]
    E2_16 = d2_16["E_cm"]
    c1_16 = {e: HLTCache(N=N, tau0=tau0, E_cm=E1_16, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_rho}
    c2_16 = {e: HLTCache(N=N, tau0=tau0, E_cm=E2_16, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_i2}
    ts = c1_16[1.0].ts

    C02_16 = build_correlator(d1_16["eigs"], d1_16["w_02"], ts, tau0)
    C22_16 = build_correlator(d1_16["eigs"], d1_16["w_22"], ts, tau0, sub_disc=(E1_16, d1_16["disc_coeff"]))
    C_i2_16 = build_correlator(d2_16["eigs"], d2_16["w_22"], ts, tau0, sub_disc=(E2_16, d2_16["disc_coeff"]))
    exF_16 = {e: m1.exact_smeared_from_weights(d1_16, e, "02") for e in eps_rho}
    exM_16 = {e: m1.exact_smeared_from_weights(d1_16, e, "22") for e in eps_rho}
    exI2_16 = {e: m2.exact_smeared_from_weights(d2_16, e) for e in eps_i2}
    F_inf_16 = m1.Fpi_inf(complex(E1_16, 0.0))
    M_inf_16 = m1.M1_inf(complex(E1_16, 0.0))
    I2_inf_16 = m2.M0_inf(complex(E2_16, 0.0))

    # Summarize N=24 vs N=32 lam=0 basis convergence
    xs4 = np.array([0.5, 0.75, 1.0, 1.5])
    Fp_ex4 = pade11_c(xs4, np.array([exF_16[e] for e in xs4]))
    Mp_ex4 = ols_pade01_c(xs4, np.array([exM_16[e] for e in xs4]))
    lam0_n_conv = {
        "N24_F_fixed_vsL": {str(e): abs(lam0_F_24[e] - exF_16[e]) / abs(exF_16[e]) for e in [0.5, 0.75, 1.0, 1.5]},
        "N32_F_fixed_vsL": {str(e): abs(lam0_F_32[e] - exF_16[e]) / abs(exF_16[e]) for e in [0.5, 0.75, 1.0, 1.5]},
        "N24_M_fixed_vsL": {str(e): abs(lam0_M_24[e] - exM_16[e]) / abs(exM_16[e]) for e in [0.5, 0.75, 1.0, 1.5]},
        "N32_M_fixed_vsL": {str(e): abs(lam0_M_32[e] - exM_16[e]) / abs(exM_16[e]) for e in [0.5, 0.75, 1.0, 1.5]},
        "N24_F_pade11_shift": abs(pade11_c(xs4, np.array([lam0_F_24[e] for e in xs4])) - Fp_ex4) / abs(F_inf_16),
        "N32_F_pade11_shift": abs(pade11_c(xs4, np.array([lam0_F_32[e] for e in xs4])) - Fp_ex4) / abs(F_inf_16),
        "N24_M_pade01_shift": abs(ols_pade01_c(xs4, np.array([lam0_M_24[e] for e in xs4])) - Mp_ex4) / abs(M_inf_16),
        "N32_M_pade01_shift": abs(ols_pade01_c(xs4, np.array([lam0_M_32[e] for e in xs4])) - Mp_ex4) / abs(M_inf_16),
    }
    print(f"  lam=0 basis convergence [0.5,1.5]: F_p11 shift N=24 -> N=32: {lam0_n_conv['N24_F_pade11_shift']:.3f} -> {lam0_n_conv['N32_F_pade11_shift']:.3f} | "
          f"M_p01 shift N=24 -> N=32: {lam0_n_conv['N24_M_pade01_shift']:.3f} -> {lam0_n_conv['N32_M_pade01_shift']:.3f}")

    # Primary L=16 400-draw MC across eta0 in {1e-3, 1e-5, 1e-7} (plus 1e-8 for rho)
    e3_F_16 = analyze_channel_mc("rho_Fpi", 16.0, E1_16, C02_16, exF_16, F_inf_16, c1_16, True, True,
                                 [1e-3, 1e-5, 1e-7, 1e-8], eps_rho, lam0_map=lam0_F_24, seed=101)
    e3_M_16 = analyze_channel_mc("rho_M1", 16.0, E1_16, C22_16, exM_16, M_inf_16, c1_16, False, True,
                                 [1e-3, 1e-5, 1e-7, 1e-8], eps_rho, lam0_map=lam0_M_24, seed=202)
    e3_I2_16 = analyze_channel_mc("I2_M0", 16.0, E2_16, C_i2_16, exI2_16, I2_inf_16, c2_16, False, False,
                                  [1e-3, 1e-5, 1e-7], eps_i2, lam0_map=lam0_I2_24, seed=303)

    # Cross-check: independent-per-eps noise draws at L=16, eta0=1e-5
    e3_indep = {
        "rho_Fpi": analyze_channel_mc("rho_Fpi_indep", 16.0, E1_16, C02_16, exF_16, F_inf_16, c1_16, True, True,
                                      [1e-5], [0.5, 0.75, 1.0, 1.5], lam0_map=lam0_F_24, seed=401, indep_across_eps=True),
        "rho_M1": analyze_channel_mc("rho_M1_indep", 16.0, E1_16, C22_16, exM_16, M_inf_16, c1_16, False, True,
                                     [1e-5], [0.5, 0.75, 1.0, 1.5], lam0_map=lam0_M_24, seed=402, indep_across_eps=True),
        "I2_M0": analyze_channel_mc("I2_M0_indep", 16.0, E2_16, C_i2_16, exI2_16, I2_inf_16, c2_16, False, False,
                                    [1e-5], [0.5, 0.75, 1.0, 1.5, 2.0], lam0_map=lam0_I2_24, seed=403, indep_across_eps=True),
    }

    # Volume cross-check at L=24
    E1_24 = d1_24["E_cm"]
    E2_24 = d2_24["E_cm"]
    eps_rho_24 = [0.5, 0.75, 1.0, 1.5]
    eps_i2_24 = [0.5, 0.75, 1.0, 1.5, 2.0]
    c1_24 = {e: HLTCache(N=N, tau0=tau0, E_cm=E1_24, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_rho_24}
    c2_24 = {e: HLTCache(N=N, tau0=tau0, E_cm=E2_24, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_i2_24}
    C02_24 = build_correlator(d1_24["eigs"], d1_24["w_02"], ts, tau0)
    C22_24 = build_correlator(d1_24["eigs"], d1_24["w_22"], ts, tau0, sub_disc=(E1_24, d1_24["disc_coeff"]))
    C_i2_24 = build_correlator(d2_24["eigs"], d2_24["w_22"], ts, tau0, sub_disc=(E2_24, d2_24["disc_coeff"]))
    exF_24 = {e: m1.exact_smeared_from_weights(d1_24, e, "02") for e in eps_rho_24}
    exM_24 = {e: m1.exact_smeared_from_weights(d1_24, e, "22") for e in eps_rho_24}
    exI2_24 = {e: m2.exact_smeared_from_weights(d2_24, e) for e in eps_i2_24}
    F_inf_24 = m1.Fpi_inf(complex(E1_24, 0.0))
    M_inf_24 = m1.M1_inf(complex(E1_24, 0.0))
    I2_inf_24 = m2.M0_inf(complex(E2_24, 0.0))

    e3_F_24 = analyze_channel_mc("rho_Fpi", 24.0, E1_24, C02_24, exF_24, F_inf_24, c1_24, True, True,
                                 [1e-3, 1e-5, 1e-7], eps_rho_24, lam0_map=None, seed=501)
    e3_M_24 = analyze_channel_mc("rho_M1", 24.0, E1_24, C22_24, exM_24, M_inf_24, c1_24, False, True,
                                 [1e-3, 1e-5, 1e-7], eps_rho_24, lam0_map=None, seed=502)
    e3_I2_24 = analyze_channel_mc("I2_M0", 24.0, E2_24, C_i2_24, exI2_24, I2_inf_24, c2_24, False, False,
                                  [1e-3, 1e-5, 1e-7], eps_i2_24, lam0_map=None, seed=503)

    e4 = run_e4_unbiased_leverage(exF_16, exM_16, F_inf_16, M_inf_16, e3_F_16, e3_M_16)

    out = {
        "E1_b3_audit": e1,
        "E2_i2_phase_diagram": e2,
        "E3_matched_comparison_and_separation": {
            "n_mc": 400, "N": N, "tau0": tau0, "alpha": -0.5, "rho_corr": 0.85,
            "lam0_N_convergence": lam0_n_conv,
            "L16": {"rho_Fpi": e3_F_16, "rho_M1": e3_M_16, "I2_M0": e3_I2_16},
            "L16_indep_eps_check": e3_indep,
            "L24": {"rho_Fpi": e3_F_24, "rho_M1": e3_M_24, "I2_M0": e3_I2_24},
        },
        "E4_unbiased_leverage": e4,
        "runtime_sec": time.time() - t0,
    }
    out_file = OUT_DIR / "comparison_and_separation_results.json"
    out_file.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_file} ({out_file.stat().st_size/1024:.1f} KB) in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
