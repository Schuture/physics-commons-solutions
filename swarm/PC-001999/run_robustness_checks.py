"""Experiment Suite F: Robustness checks for the noise-isolated error separation
and rho vs I=2 comparison (Eigenspace Analysis, basis/grid/alpha sensitivity,
and physical-mass rho(770) calibration).

Produces data/robustness_checks_results.json containing:
  F1. Oracle Eigenspace Analysis (EA, Lupo-Tantalo arXiv:2605.14652v2) across
      rho F_pi, rho M_1, and I=2 M_0 (m_pi L=16, N=24, tau0=0.26, alpha=-0.5,
      400 correlated MC draws): fixed-eps vs smeared/unsmeared AND propagated
      through linear {0.5,0.75,1.0}, Pade [1/1]/[0/1] on {0.5,0.75,1.0,1.5},
      and resolved-window I=2 linear {1.0,1.5,2.0}.
  F2. Sensitivity of the CLS-D200 rho-peak Pade closure test on {0.5,0.75,1.0,1.5}
      at eta0 in {1e-5, 1e-7} to:
        (a) 61-point 0.5-decade lambda grid (vs baseline 16-point 2-decade grid),
        (b) larger basis N=32 (tau0=0.26, t_max=8.32, dps=110) vs N=24 (t_max=6.24),
        (c) HLT norm weight alpha=0.0 vs baseline alpha=-0.5,
        (d) flat constant-relative noise (const_rel, removing Parisi-Lepage S/N decay),
        (e) finer temporal stride tau0=0.13, N=32 (t_max=4.16, noise anchored at t=0.26).
  F3. Physical-mass rho(770) calibration (m_rho/m_pi=5.540, g=5.98, Gamma/2=0.533 m_pi,
      m_pi L=16, N=24, tau0=0.26, alpha=-0.5, 400 MC draws): matched fixed-eps,
      four-layer Pade [1/1]/[0/1] separation on {0.5,0.75,1.0,1.5} and {1.0,1.5,2.0,2.5},
      plus 2000-draw zero-bias endpoint-noise leverage MC.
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
from run_comparison_and_separation import (
    ols_lin_c,
    wls_lin_c,
    ols_pade01_c,
    w_pade01_c,
    pade11_c,
    w_pade11_c,
    pick_oracle,
    pick_sa_batch,
    summary_stats,
    compute_lam0_mp,
)


OUT_DIR = Path(__file__).resolve().parent / "data"


def precompute_ridge_exps(
    cache: HLTCache,
    cov: np.ndarray,
    exps: np.ndarray,
    scale_re: float,
    scale_im: float,
    swap_kernels: bool,
) -> tuple[dict, dict]:
    """Solve (A + lam * cov) g = f for BOTH cauchy_re and cauchy_im sharing the same LU factorization."""
    N = cache.N
    with mp.workdps(cache.dps):
        a_scale = float(cache.A[0, 0])
        c_scale = float(np.max(np.diag(cov)))
        lam_ref = a_scale / max(c_scale, 1e-300)
        cov_mp = mp.matrix(N, N)
        for i in range(N):
            for j in range(N):
                cov_mp[i, j] = mp.mpf(f"{float(cov[i, j]):.16e}")

        G_re = np.zeros((len(exps), N), dtype=np.float64)
        G_im = np.zeros((len(exps), N), dtype=np.float64)
        st_re = np.zeros(len(exps), dtype=np.float64)
        st_im = np.zeros(len(exps), dtype=np.float64)
        A_re = np.zeros(len(exps), dtype=np.float64)
        A_im = np.zeros(len(exps), dtype=np.float64)

        f_for_re = cache.f_im if swap_kernels else cache.f_re
        f_for_im = cache.f_re if swap_kernels else cache.f_im
        n2_for_re = cache.norm2_im if swap_kernels else cache.norm2_re
        n2_for_im = cache.norm2_re if swap_kernels else cache.norm2_im

        for idx, ex in enumerate(exps):
            lam = lam_ref * (10.0 ** float(ex))
            lam_m = mp.mpf(f"{lam:.16e}")
            M = cache.A + lam_m * cov_mp
            g1 = mp.lu_solve(M, f_for_re)
            g2 = mp.lu_solve(M, f_for_im)
            for (g_mp, f_mp, n2, sc, G_arr, st_arr, A_arr) in [
                (g1, f_for_re, n2_for_re, scale_re, G_re, st_re, A_re),
                (g2, f_for_im, n2_for_im, scale_im, G_im, st_im, A_im),
            ]:
                gTf = mp.fsum(g_mp[i, 0] * f_mp[i, 0] for i in range(N))
                Ag = cache.A * g_mp
                gTAg = mp.fsum(g_mp[i, 0] * Ag[i, 0] for i in range(N))
                A_val = max(mp.mpf(0), n2 - 2 * gTf + gTAg)
                A_arr[idx] = math.sqrt(max(0.0, float(A_val / n2)))
                g_np = np.array([float(g_mp[i, 0]) for i in range(N)], dtype=np.float64)
                G_arr[idx] = sc * g_np
                st_arr[idx] = abs(sc) * math.sqrt(max(0.0, float(g_np @ cov @ g_np)))

    return (
        {"G": G_re, "stats": st_re, "Asqrts": A_re},
        {"G": G_im, "stats": st_im, "Asqrts": A_im},
    )


def run_f1_ea_comparison(m1: PipiPWaveModel, m2: PipiI2SWaveModel, d1: dict, d2: dict) -> dict:
    print("=== F1: Oracle Eigenspace Analysis (Lupo-Tantalo 2605.14652) across rho & I=2 ===")
    N = 24
    tau0 = 0.26
    n_mc = 400
    eps_rho = [0.5, 0.75, 1.0, 1.5]
    eps_i2 = [0.5, 0.75, 1.0, 1.5, 2.0]
    eta_list = [1e-3, 1e-5, 1e-7]

    E1 = d1["E_cm"]
    E2 = d2["E_cm"]
    c1 = {e: HLTCache(N=N, tau0=tau0, E_cm=E1, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_rho}
    c2 = {e: HLTCache(N=N, tau0=tau0, E_cm=E2, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_i2}
    # Precompute exact eigensystems once per cache
    for h in list(c1.values()) + list(c2.values()):
        h.eigensystem()

    ts = c1[1.0].ts
    C02 = build_correlator(d1["eigs"], d1["w_02"], ts, tau0)
    C22 = build_correlator(d1["eigs"], d1["w_22"], ts, tau0, sub_disc=(E1, d1["disc_coeff"]))
    Ci2 = build_correlator(d2["eigs"], d2["w_22"], ts, tau0, sub_disc=(E2, d2["disc_coeff"]))

    exF = {e: m1.exact_smeared_from_weights(d1, e, "02") for e in eps_rho}
    exM = {e: m1.exact_smeared_from_weights(d1, e, "22") for e in eps_rho}
    exI2 = {e: m2.exact_smeared_from_weights(d2, e) for e in eps_i2}
    F_inf = m1.Fpi_inf(complex(E1, 0.0))
    M_inf = m1.M1_inf(complex(E1, 0.0))
    I2_inf = m2.M0_inf(complex(E2, 0.0))

    def eval_ea_channel(label, C_ex, exL_map, inf0, caches, is_02, is_rho, eps_all, seed):
        rng = np.random.default_rng(seed)
        out_tiers = []
        print(f"\n  --- EA {label} (L=16) ---")
        for eta0 in eta_list:
            cov = build_cov(C_ex, ts, tau0, eta0, rho_corr=0.85)
            C_draws = rng.multivariate_normal(C_ex, cov, size=n_mc)
            ea_mean = {}
            ea_draws = {}
            fixed_rows = []
            for e in eps_all:
                h = caches[e]
                exL = exL_map[e]
                if is_02:
                    r_re = h.eigenspace_reconstruct("cauchy_re", C_ex, cov=cov)
                    r_im = h.eigenspace_reconstruct("cauchy_im", C_ex, cov=cov)
                    sc_re, sc_im = e, e
                else:
                    r_re = h.eigenspace_reconstruct("cauchy_im", C_ex, cov=cov)
                    r_im = h.eigenspace_reconstruct("cauchy_re", C_ex, cov=cov)
                    sc_re, sc_im = -(e ** 2), e ** 2
                v_re = sc_re * r_re["rho_k"]
                s_re = abs(sc_re) * r_re["stat_k"]
                v_im = sc_im * r_im["rho_k"]
                s_im = abs(sc_im) * r_im["stat_k"]
                k_re, m_re, st_re, b_re, _ = pick_oracle(v_re, s_re, exL.real)
                k_im, m_im, st_im, b_im, _ = pick_oracle(v_im, s_im, exL.imag)
                g_re = sc_re * r_re["g_k"][k_re]
                g_im = sc_im * r_im["g_k"][k_im]
                ea_mean[e] = complex(m_re, m_im)
                ea_draws[e] = (C_draws @ g_re) + 1j * (C_draws @ g_im)
                fixed_rows.append({
                    "eps": e, "k_opt_re": k_re + 1, "k_opt_im": k_im + 1,
                    "ea_reg_vsL": math.hypot(b_re, b_im) / abs(exL),
                    "ea_stat_vsL": math.hypot(st_re, st_im) / abs(exL),
                    "ea_vsL": summary_stats(np.abs(ea_draws[e] - exL) / abs(exL)),
                    "ea_vsInf": summary_stats(np.abs(ea_draws[e] - inf0) / abs(inf0)),
                })

            extraps = []
            # Linear {0.5, 0.75, 1.0}
            w3 = [0.5, 0.75, 1.0]
            xs3 = np.array(w3)
            ex3 = ols_lin_c(xs3, np.array([exL_map[e] for e in w3]))
            m3 = ols_lin_c(xs3, np.array([ea_mean[e] for e in w3]))
            d3 = np.array([ols_lin_c(xs3, np.array([ea_draws[e][k] for e in w3])) for k in range(n_mc)])
            extraps.append({
                "name": "linear_0.5_1.0", "window": w3,
                "noiseless_bias": abs(ex3 - inf0) / abs(inf0),
                "ea_reg_shift": abs(m3 - ex3) / abs(inf0),
                "ea_hlt_only": summary_stats(np.abs(d3 - ex3) / abs(inf0)),
                "ea_tot": summary_stats(np.abs(d3 - inf0) / abs(inf0)),
            })
            if is_rho:
                w4 = [0.5, 0.75, 1.0, 1.5]
                xs4 = np.array(w4)
                pf = pade11_c if is_02 else ols_pade01_c
                ex4 = pf(xs4, np.array([exL_map[e] for e in w4]))
                m4 = pf(xs4, np.array([ea_mean[e] for e in w4]))
                d4 = np.array([pf(xs4, np.array([ea_draws[e][k] for e in w4])) for k in range(n_mc)])
                extraps.append({
                    "name": "pade11_0.5_1.5" if is_02 else "pade01_0.5_1.5", "window": w4,
                    "noiseless_bias": abs(ex4 - inf0) / abs(inf0),
                    "ea_reg_shift": abs(m4 - ex4) / abs(inf0),
                    "ea_hlt_only": summary_stats(np.abs(d4 - ex4) / abs(inf0)),
                    "ea_tot": summary_stats(np.abs(d4 - inf0) / abs(inf0)),
                })
            else:
                ww = [1.0, 1.5, 2.0]
                xsw = np.array(ww)
                exw = ols_lin_c(xsw, np.array([exL_map[e] for e in ww]))
                mw = ols_lin_c(xsw, np.array([ea_mean[e] for e in ww]))
                dw = np.array([ols_lin_c(xsw, np.array([ea_draws[e][k] for e in ww])) for k in range(n_mc)])
                extraps.append({
                    "name": "linear_1.0_2.0", "window": ww,
                    "noiseless_bias": abs(exw - inf0) / abs(inf0),
                    "ea_reg_shift": abs(mw - exw) / abs(inf0),
                    "ea_hlt_only": summary_stats(np.abs(dw - exw) / abs(inf0)),
                    "ea_tot": summary_stats(np.abs(dw - inf0) / abs(inf0)),
                })
            out_tiers.append({"eta0": eta0, "fixed_eps": fixed_rows, "extrapolations": extraps})
            r10 = [r for r in fixed_rows if r["eps"] == 1.0][0]
            ex_s = " | ".join(f"{x['name']}: hlt_m={x['ea_hlt_only']['med']:.3f}, tot_m={x['ea_tot']['med']:.3f}" for x in extraps)
            print(f"    eta={eta0:.0e} | eps=1.0(k={r10['k_opt_re']},{r10['k_opt_im']}): vsL={r10['ea_vsL']['rms']:.3f} vsInf={r10['ea_vsInf']['rms']:.3f} | {ex_s}")
        return {"label": label, "eta_tiers": out_tiers}

    return {
        "rho_Fpi": eval_ea_channel("rho_Fpi", C02, exF, F_inf, c1, True, True, eps_rho, 601),
        "rho_M1": eval_ea_channel("rho_M1", C22, exM, M_inf, c1, False, True, eps_rho, 602),
        "I2_M0": eval_ea_channel("I2_M0", Ci2, exI2, I2_inf, c2, False, False, eps_i2, 603),
    }


def run_f2_sensitivity(m1: PipiPWaveModel, d1: dict) -> dict:
    print("\n=== F2: Sensitivity to 61-pt lambda grid, N=32 basis, and alpha=0.0 (CLS-D200, L=16) ===")
    E1 = d1["E_cm"]
    tau0 = 0.26
    eps_win = [0.5, 0.75, 1.0, 1.5]
    xs4 = np.array(eps_win)
    exF = {e: m1.exact_smeared_from_weights(d1, e, "02") for e in eps_win}
    exM = {e: m1.exact_smeared_from_weights(d1, e, "22") for e in eps_win}
    F_inf = m1.Fpi_inf(complex(E1, 0.0))
    M_inf = m1.M1_inf(complex(E1, 0.0))
    Fp_ex = pade11_c(xs4, np.array([exF[e] for e in eps_win]))
    Mp_ex = ols_pade01_c(xs4, np.array([exM[e] for e in eps_win]))

    configs = [
        ("baseline_N24_a-0.5_16pt", 24, 0.26, -0.5, 80, np.linspace(0.0, -30.0, 16), "parisi_lepage"),
        ("finegrid_N24_a-0.5_61pt", 24, 0.26, -0.5, 80, np.linspace(0.0, -30.0, 61), "parisi_lepage"),
        ("largeN_N32_a-0.5_16pt", 32, 0.26, -0.5, 110, np.linspace(0.0, -30.0, 16), "parisi_lepage"),
        ("alpha0_N24_a0.0_16pt", 24, 0.26, 0.0, 80, np.linspace(0.0, -30.0, 16), "parisi_lepage"),
        ("constrel_N24_a-0.5_16pt", 24, 0.26, -0.5, 80, np.linspace(0.0, -30.0, 16), "const_rel"),
        ("finestride_N32_t0.13_16pt", 32, 0.13, -0.5, 110, np.linspace(0.0, -30.0, 16), "parisi_lepage_anchor"),
    ]
    # Anchor correlator magnitudes at t=0.26 for fair fine-stride comparison
    ts_ref = np.arange(1, 25, dtype=int)
    C02_ref0 = abs(float(build_correlator(d1["eigs"], d1["w_02"], ts_ref, 0.26)[0]))
    C22_ref0 = abs(float(build_correlator(d1["eigs"], d1["w_22"], ts_ref, 0.26, sub_disc=(E1, d1["disc_coeff"]))[0]))

    n_mc = 400
    eta_list = [1e-5, 1e-7]
    results = []
    for cname, N, tau_c, alpha, dps, exps, noise_mode in configs:
        t_c = time.time()
        caches = {e: HLTCache(N=N, tau0=tau_c, E_cm=E1, eps=e, E0=2.0, alpha=alpha, dps=dps) for e in eps_win}
        ts = caches[1.0].ts
        C02 = build_correlator(d1["eigs"], d1["w_02"], ts, tau_c)
        C22 = build_correlator(d1["eigs"], d1["w_22"], ts, tau_c, sub_disc=(E1, d1["disc_coeff"]))
        rng = np.random.default_rng(700)
        tiers = []
        for eta0 in eta_list:
            if noise_mode == "parisi_lepage_anchor":
                idx = np.arange(N)
                corr = 0.85 ** np.abs(idx[:, None] - idx[None, :])
                s02 = eta0 * C02_ref0 * np.exp(-(ts * tau_c - 0.26))
                s22 = eta0 * C22_ref0 * np.exp(-(ts * tau_c - 0.26))
                cov02 = np.outer(s02, s02) * corr
                cov22 = np.outer(s22, s22) * corr
            else:
                cov02 = build_cov(C02, ts, tau_c, eta0, rho_corr=0.85, mode=noise_mode)
                cov22 = build_cov(C22, ts, tau_c, eta0, rho_corr=0.85, mode=noise_mode)
            C02_d = rng.multivariate_normal(C02, cov02, size=n_mc)
            C22_d = rng.multivariate_normal(C22, cov22, size=n_mc)
            Fm, Fd, Mm, Md = {}, {}, {}, {}
            F_fix, M_fix = {}, {}
            for e in eps_win:
                h = caches[e]
                rFr, rFi = precompute_ridge_exps(h, cov02, exps, e, e, swap_kernels=False)
                rMr, rMi = precompute_ridge_exps(h, cov22, exps, -(e ** 2), e ** 2, swap_kernels=True)
                iFr, mFr, _, _, _ = pick_oracle(rFr["G"] @ C02, rFr["stats"], exF[e].real)
                iFi, mFi, _, _, _ = pick_oracle(rFi["G"] @ C02, rFi["stats"], exF[e].imag)
                iMr, mMr, _, _, _ = pick_oracle(rMr["G"] @ C22, rMr["stats"], exM[e].real)
                iMi, mMi, _, _, _ = pick_oracle(rMi["G"] @ C22, rMi["stats"], exM[e].imag)
                Fm[e] = complex(mFr, mFi); Mm[e] = complex(mMr, mMi)
                Fd[e] = (C02_d @ rFr["G"][iFr]) + 1j * (C02_d @ rFi["G"][iFi])
                Md[e] = (C22_d @ rMr["G"][iMr]) + 1j * (C22_d @ rMi["G"][iMi])
                F_fix[str(e)] = float(math.sqrt(float(np.mean(np.abs(Fd[e] - exF[e]) ** 2))) / abs(exF[e]))
                M_fix[str(e)] = float(math.sqrt(float(np.mean(np.abs(Md[e] - exM[e]) ** 2))) / abs(exM[e]))
            Fp_m = pade11_c(xs4, np.array([Fm[e] for e in eps_win]))
            Fp_d = np.array([pade11_c(xs4, np.array([Fd[e][k] for e in eps_win])) for k in range(n_mc)])
            Mp_m = ols_pade01_c(xs4, np.array([Mm[e] for e in eps_win]))
            Mp_d = np.array([ols_pade01_c(xs4, np.array([Md[e][k] for e in eps_win])) for k in range(n_mc)])
            row = {
                "eta0": eta0,
                "F_fixed_ora_vsL": F_fix, "M_fixed_ora_vsL": M_fix,
                "F_p11_reg": abs(Fp_m - Fp_ex) / abs(F_inf),
                "F_p11_hlt": summary_stats(np.abs(Fp_d - Fp_ex) / abs(F_inf)),
                "F_p11_tot": summary_stats(np.abs(Fp_d - F_inf) / abs(F_inf)),
                "M_p01_reg": abs(Mp_m - Mp_ex) / abs(M_inf),
                "M_p01_hlt": summary_stats(np.abs(Mp_d - Mp_ex) / abs(M_inf)),
                "M_p01_tot": summary_stats(np.abs(Mp_d - M_inf) / abs(M_inf)),
            }
            tiers.append(row)
        results.append({"config": cname, "N": N, "tau0": tau_c, "alpha": alpha, "n_lam": len(exps),
                        "noise_mode": noise_mode, "tiers": tiers, "sec": time.time() - t_c})
        for t in tiers:
            print(f"  {cname:25s} eta={t['eta0']:.0e}: F(0.5/1.0)={t['F_fixed_ora_vsL']['0.5']:.3f}/{t['F_fixed_ora_vsL']['1.0']:.3f} P11_hlt={t['F_p11_hlt']['med']:.3f} | "
                  f"M(0.5/1.0)={t['M_fixed_ora_vsL']['0.5']:.3f}/{t['M_fixed_ora_vsL']['1.0']:.3f} P01_hlt={t['M_p01_hlt']['med']:.3f}")
    return {"configs": results}


def run_f3_phys_rho() -> dict:
    print("\n=== F3: Physical-mass rho(770) (m_rho/m_pi=5.540, Gamma/2=0.533) noise-isolated test ===")
    mp_mod = PipiPWaveModel(5.540, 5.98, 12.0, name="Phys-rho")
    L = 16.0
    N = 24
    tau0 = 0.26
    n_mc = 400
    d = mp_mod.fv_spectral_weights(L, 5.540, k_cut=48.0)
    E0 = d["E_cm"]
    F_inf = mp_mod.Fpi_inf(complex(E0, 0.0))
    M_inf = mp_mod.M1_inf(complex(E0, 0.0))
    eps_all = [0.5, 0.75, 1.0, 1.5, 2.0, 2.5]
    caches = {e: HLTCache(N=N, tau0=tau0, E_cm=E0, eps=e, E0=2.0, alpha=-0.5, dps=80) for e in eps_all}
    ts = caches[1.0].ts
    C02 = build_correlator(d["eigs"], d["w_02"], ts, tau0)
    C22 = build_correlator(d["eigs"], d["w_22"], ts, tau0, sub_disc=(E0, d["disc_coeff"]))
    exF = {e: mp_mod.exact_smeared_from_weights(d, e, "02") for e in eps_all}
    exM = {e: mp_mod.exact_smeared_from_weights(d, e, "22") for e in eps_all}

    lam0_F = compute_lam0_mp(d, E0, [0.5, 0.75, 1.0, 1.5], N=24, tau0=tau0, dps=120, which="F_pi")
    lam0_M = compute_lam0_mp(d, E0, [0.5, 0.75, 1.0, 1.5], N=24, tau0=tau0, dps=120, which="M_1")

    exps = np.linspace(0.0, -30.0, 16)
    rng = np.random.default_rng(800)
    tiers = []
    for eta0 in [1e-3, 1e-5, 1e-7]:
        cov02 = build_cov(C02, ts, tau0, eta0, rho_corr=0.85)
        cov22 = build_cov(C22, ts, tau0, eta0, rho_corr=0.85)
        C02_d = rng.multivariate_normal(C02, cov02, size=n_mc)
        C22_d = rng.multivariate_normal(C22, cov22, size=n_mc)
        Fm, Fd, F_sa, F_err = {}, {}, {}, {}
        Mm, Md, M_sa, M_err = {}, {}, {}, {}
        fixed_rows = []
        for e in eps_all:
            h = caches[e]
            rFr, rFi = precompute_ridge_exps(h, cov02, exps, e, e, swap_kernels=False)
            rMr, rMi = precompute_ridge_exps(h, cov22, exps, -(e ** 2), e ** 2, swap_kernels=True)
            iFr, mFr, _, _, _ = pick_oracle(rFr["G"] @ C02, rFr["stats"], exF[e].real)
            iFi, mFi, _, _, _ = pick_oracle(rFi["G"] @ C02, rFi["stats"], exF[e].imag)
            iMr, mMr, _, _, _ = pick_oracle(rMr["G"] @ C22, rMr["stats"], exM[e].real)
            iMi, mMi, _, _, _ = pick_oracle(rMi["G"] @ C22, rMi["stats"], exM[e].imag)
            Fm[e] = complex(mFr, mFi); Mm[e] = complex(mMr, mMi)
            Fd[e] = (C02_d @ rFr["G"][iFr]) + 1j * (C02_d @ rFi["G"][iFi])
            Md[e] = (C22_d @ rMr["G"][iMr]) + 1j * (C22_d @ rMi["G"][iMi])
            sFr, _, _, eFr = pick_sa_batch(C02_d @ rFr["G"].T, rFr["stats"], rFr["Asqrts"])
            sFi, _, _, eFi = pick_sa_batch(C02_d @ rFi["G"].T, rFi["stats"], rFi["Asqrts"])
            sMr, _, _, eMr = pick_sa_batch(C22_d @ rMr["G"].T, rMr["stats"], rMr["Asqrts"])
            sMi, _, _, eMi = pick_sa_batch(C22_d @ rMi["G"].T, rMi["stats"], rMi["Asqrts"])
            F_sa[e] = sFr + 1j * sFi; F_err[e] = (eFr, eFi)
            M_sa[e] = sMr + 1j * sMi; M_err[e] = (eMr, eMi)
            fixed_rows.append({
                "eps": e, "eps_over_Ecm": e / E0,
                "F_smear_bias": abs(exF[e] - F_inf) / abs(F_inf),
                "M_smear_bias": abs(exM[e] - M_inf) / abs(M_inf),
                "F_ora_vsL": summary_stats(np.abs(Fd[e] - exF[e]) / abs(exF[e])),
                "M_ora_vsL": summary_stats(np.abs(Md[e] - exM[e]) / abs(exM[e])),
                "F_sa_vsL": summary_stats(np.abs(F_sa[e] - exF[e]) / abs(exF[e])),
                "M_sa_vsL": summary_stats(np.abs(M_sa[e] - exM[e]) / abs(exM[e])),
            })

        extraps = []
        for wname, win in [("[0.5,1.5]", [0.5, 0.75, 1.0, 1.5]), ("[1.0,2.5]", [1.0, 1.5, 2.0, 2.5])]:
            xs = np.array(win)
            F_ex_w = pade11_c(xs, np.array([exF[e] for e in win]))
            M_ex_w = ols_pade01_c(xs, np.array([exM[e] for e in win]))
            Fp_d = np.array([pade11_c(xs, np.array([Fd[e][k] for e in win])) for k in range(n_mc)])
            Mp_d = np.array([ols_pade01_c(xs, np.array([Md[e][k] for e in win])) for k in range(n_mc)])
            Fsa_d = np.array([w_pade11_c(xs, np.array([F_sa[e][k] for e in win]),
                                         np.array([F_err[e][0][k] for e in win]),
                                         np.array([F_err[e][1][k] for e in win])) for k in range(n_mc)])
            Msa_d = np.array([w_pade01_c(xs, np.array([M_sa[e][k] for e in win]),
                                         np.array([M_err[e][0][k] for e in win]),
                                         np.array([M_err[e][1][k] for e in win])) for k in range(n_mc)])
            # Unbiased 2000-draw leverage test using oracle fixed-eps RMSE
            sF = np.array([[r["F_ora_vsL"]["rms"] for r in fixed_rows if r["eps"] == e][0] for e in win])
            sM = np.array([[r["M_ora_vsL"]["rms"] for r in fixed_rows if r["eps"] == e][0] for e in win])
            F_ex_a = np.array([exF[e] for e in win])
            M_ex_a = np.array([exM[e] for e in win])
            nf = (rng.normal(0, 1.0 / math.sqrt(2), (2000, len(win))) +
                  1j * rng.normal(0, 1.0 / math.sqrt(2), (2000, len(win)))) * (sF * np.abs(F_ex_a))[None, :]
            nm = (rng.normal(0, 1.0 / math.sqrt(2), (2000, len(win))) +
                  1j * rng.normal(0, 1.0 / math.sqrt(2), (2000, len(win)))) * (sM * np.abs(M_ex_a))[None, :]
            F_ub = np.array([w_pade11_c(xs, F_ex_a + nf[k], sF * np.abs(F_ex_a) / math.sqrt(2),
                                        sF * np.abs(F_ex_a) / math.sqrt(2)) for k in range(2000)])
            M_ub = np.array([w_pade01_c(xs, M_ex_a + nm[k], sM * np.abs(M_ex_a) / math.sqrt(2),
                                        sM * np.abs(M_ex_a) / math.sqrt(2)) for k in range(2000)])
            l0_F_s = None if wname != "[0.5,1.5]" else abs(pade11_c(xs, np.array([lam0_F[e] for e in win])) - F_ex_w) / abs(F_inf)
            l0_M_s = None if wname != "[0.5,1.5]" else abs(ols_pade01_c(xs, np.array([lam0_M[e] for e in win])) - M_ex_w) / abs(M_inf)
            extraps.append({
                "window": wname,
                "F_noiseless_bias": abs(F_ex_w - F_inf) / abs(F_inf),
                "M_noiseless_bias": abs(M_ex_w - M_inf) / abs(M_inf),
                "F_lam0_N24_shift": l0_F_s, "M_lam0_N24_shift": l0_M_s,
                "F_ora_hlt": summary_stats(np.abs(Fp_d - F_ex_w) / abs(F_inf)),
                "F_ora_tot": summary_stats(np.abs(Fp_d - F_inf) / abs(F_inf)),
                "F_sa_tot": summary_stats(np.abs(Fsa_d - F_inf) / abs(F_inf)),
                "F_unbiased_ora_tot": summary_stats(np.abs(F_ub - F_inf) / abs(F_inf)),
                "M_ora_hlt": summary_stats(np.abs(Mp_d - M_ex_w) / abs(M_inf)),
                "M_ora_tot": summary_stats(np.abs(Mp_d - M_inf) / abs(M_inf)),
                "M_sa_tot": summary_stats(np.abs(Msa_d - M_inf) / abs(M_inf)),
                "M_unbiased_ora_tot": summary_stats(np.abs(M_ub - M_inf) / abs(M_inf)),
            })
        tiers.append({"eta0": eta0, "fixed_eps": fixed_rows, "extrapolations": extraps})
        r10 = [r for r in fixed_rows if r["eps"] == 1.0][0]
        r15 = [r for r in fixed_rows if r["eps"] == 1.5][0]
        print(f"  Phys-rho eta={eta0:.0e} | eps=1.0(e/E={r10['eps_over_Ecm']:.3f}) ora(F/M)={r10['F_ora_vsL']['rms']:.3f}/{r10['M_ora_vsL']['rms']:.3f} | "
              f"eps=1.5(e/E={r15['eps_over_Ecm']:.3f}) ora(F/M)={r15['F_ora_vsL']['rms']:.3f}/{r15['M_ora_vsL']['rms']:.3f}")
        for x in extraps:
            print(f"    {x['window']}: noiseless(F/M)={x['F_noiseless_bias']:.3f}/{x['M_noiseless_bias']:.3f} | "
                  f"ora_hlt(F/M)={x['F_ora_hlt']['med']:.3f}/{x['M_ora_hlt']['med']:.3f} | "
                  f"SA_tot(F/M)={x['F_sa_tot']['med']:.3f}/{x['M_sa_tot']['med']:.3f} | "
                  f"unbiased_ora_tot(F/M)={x['F_unbiased_ora_tot']['med']:.3f}/{x['M_unbiased_ora_tot']['med']:.3f}")

    return {"L": L, "E0": E0, "Gamma_half": 0.5 * mp_mod.gamma_rho_target(), "tiers": tiers}


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    m1 = PipiPWaveModel(3.877, 6.16, 12.0, name="CLS-D200")
    m2 = PipiI2SWaveModel(-0.0444, 12.0)
    d1 = m1.fv_spectral_weights(16.0, 3.877, k_cut=48.0)
    d2 = m2.fv_spectral_weights(16.0, 3.000, k_cut=48.0)

    f1 = run_f1_ea_comparison(m1, m2, d1, d2)
    f2 = run_f2_sensitivity(m1, d1)
    f3 = run_f3_phys_rho()

    out = {
        "F1_ea_comparison": f1,
        "F2_sensitivity": f2,
        "F3_phys_rho": f3,
        "runtime_sec": time.time() - t0,
    }
    out_file = OUT_DIR / "robustness_checks_results.json"
    out_file.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_file} ({out_file.stat().st_size/1024:.1f} KB) in {out['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
