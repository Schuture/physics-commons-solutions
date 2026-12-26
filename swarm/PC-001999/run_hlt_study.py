"""Experiment Suite B: High-precision HLT / Backus-Gilbert & Eigenspace spectral reconstruction
with realistic correlated lattice-QCD noise for Bulava-Hansen pi-pi scattering.

Produces submission/PC-001999/data/hlt_study_results.json containing:
  B1. Noiseless HLT convergence (Cauchy Re, Cauchy Im, Gaussian):
        - vs N in {8, 12, 16, 24, 32, 40} (N=40 beyond N=32) at tau0 = 0.13, 0.26, 0.50 / m_pi
        - vs alpha in {0.0, -0.5, -1.0, -2.0}
        - vs E0 = 0 vs E0 = 2.0 vs low-lying state subtraction (K_sub = 0, 1, 2; cf. 2611.41322)
        - mpmath precision invariance check (dps=100 vs dps=140)
        - actual spectral systematic error on 0->2 F_pi (sign-changing) and 2->2 M_1 (connected)
  B2. Noisy HLT Backus-Gilbert Stability Analysis vs Lupo-Tantalo (2605.14652) Eigenspace Analysis:
        - Parisi-Lepage noise sigma_C(t_k) = eta0 * |C(t_1)| * exp(-m_pi * (t_k - t_1))
        - Temporal correlation Corr_{ij} = rho_corr^{|i-j|} (rho_corr = 0.85 baseline; check 0, 0.7, 0.95)
        - Comparison of constant-relative noise vs Parisi-Lepage exponential S/N degradation
        - 400-draw correlated Monte Carlo validation (empirical std vs sqrt(g^T Cov g), 1-sigma coverage)
        - Resolution-precision phase diagram: eps_min/E_cm vs eta0 in {1e-2 .. 1e-8} for both
          non-oracle HLT Stability Analysis and oracle-optimal linear estimator (lower bound)
  B3. End-to-end blinded double-limit closure test (L in {8, 12, 16, 24}, multiple eps)
      at eta0 = 1e-3 (current LQCD), 1e-5 (HVP-class), and 1e-7 (future next-gen),
      for BOTH I=1 P-wave (0->2 F_pi and 2->2 M_1 at rho peak) and I=2 S-wave at E=3.0 m_pi,
      producing a complete error budget (stat, HLT sys, finite-L, finite-eps).
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path
import numpy as np

from pipi_fv_model import PipiPWaveModel, PipiI2SWaveModel
from hlt_solver import HLTCache


OUT_DIR = Path(__file__).resolve().parent / "data"


def build_correlator(eigs: np.ndarray, weights: np.ndarray, ts: np.ndarray, tau0: float, sub_disc: tuple[float, float] | None = None) -> np.ndarray:
    """C(t_k) = sum_n w_n exp(-E_n * t_k) [- d0 * exp(-E0 * t_k)]."""
    taus = ts * tau0
    # Compute safely: exp(-E_n * tau)
    C = np.exp(-np.outer(taus, eigs)) @ weights
    if sub_disc is not None:
        E0, d0 = sub_disc
        C = C - d0 * np.exp(-E0 * taus)
    return C


def build_cov(C: np.ndarray, ts: np.ndarray, tau0: float, eta0: float, rho_corr: float = 0.85, mode: str = "parisi_lepage") -> np.ndarray:
    """Realistic correlated lattice-QCD covariance matrix."""
    taus = ts * tau0
    if mode == "parisi_lepage":
        # Variance of 2-pion correlator ~ exp(-2 m_pi t) => std ~ exp(-m_pi t)
        sig = eta0 * max(abs(float(C[0])), 1e-30) * np.exp(-(taus - taus[0]))
    elif mode == "const_rel":
        sig = eta0 * np.maximum(np.abs(C), 1e-6 * abs(float(C[0])))
    else:
        raise ValueError(mode)
    idx = np.arange(len(ts))
    corr = rho_corr ** np.abs(idx[:, None] - idx[None, :])
    return np.outer(sig, sig) * corr


def hlt_lambda_scan(
    cache: HLTCache,
    kernel: str,
    C: np.ndarray,
    cov: np.ndarray,
    true_val: float,
    scale_factor: float = 1.0,
):
    """Run full HLT Backus-Gilbert lambda scan in mpmath.

    Returns:
      - oracle: min over lambda of sqrt(bias^2 + stat^2) (hard lower bound for this HLT family)
      - sa: non-oracle Stability Analysis pick (2605.14652 Eq. 38 style: smallest noise where
            A[g]/A[0] is small and consecutive-step drift < stat_err, cross-checked against
            stability plateau at smaller lambda)
      - scan: compact list of scan points
    """
    import mpmath as mp
    # Normalize lambda relative to (A[0,0] / max(diag(cov))) so scan spans strong-reg to unreg cleanly
    # Note: cond(A_24) ~ 1e28, so scan down to 1e-30 * lam_ref (step 2 decades = 16 points, fast & complete!)
    with mp.workdps(cache.dps):
        a_scale = float(cache.A[0, 0])
    c_scale = float(np.max(np.diag(cov)))
    lam_ref = a_scale / max(c_scale, 1e-300)
    exps = np.linspace(0.0, -30.0, 16)
    scan = []
    for ex in exps:
        lam = lam_ref * (10.0 ** ex)
        s = cache.solve(kernel, lam=lam, cov=cov)
        val = scale_factor * float(s["g"] @ C)
        stat = abs(scale_factor) * s["stat_err"]
        bias = val - true_val
        tot = math.hypot(bias, stat)
        scan.append({
            "log10_lam_rel": float(ex),
            "val": float(val),
            "stat": float(stat),
            "bias": float(bias),
            "tot": float(tot),
            "A_sqrt_ratio": float(s["A_sqrt_ratio"]),
            "g_norm2": float(s["g_norm2"]),
        })

    # Oracle optimal linear estimator along the HLT ridge (strict lower bound!)
    oracle = min(scan, key=lambda r: r["tot"])

    # Non-oracle Stability Analysis (Lupo-Tantalo 2605.14652 Eq. 38 spirit; no access to true_val!):
    # 1) Never pick the trivial over-regularized region (require A_sqrt_ratio < 0.35 if reachable).
    # 2) Among points with A_sqrt_ratio < 0.35, pick the largest lambda where consecutive 2-decade
    #    drift |val_{i+1} - val_i| <= 1.0 * stat_{i+1} (statistical error dominates bias drift).
    # 3) If no plateau forms before noise explodes, pick the point among A_sqrt_ratio < 0.45
    #    minimizing hypot(stat, |val_{i+1} - val_i|), or the smallest A_sqrt_ratio point whose stat
    #    is still smaller than 0.5 * |val| (honestly reporting large sys_sa = drift!).
    sa_idx = None
    for i in range(len(scan) - 2):
        si = scan[i]
        d1 = abs(scan[i + 1]["val"] - si["val"])
        if si["A_sqrt_ratio"] < 0.30 and d1 <= scan[i + 1]["stat"]:
            sa_idx = i
            break
    if sa_idx is None:
        # Fallback: minimize hypot(stat, drift) restricted to non-trivial region A_sqrt_ratio < 0.45
        cands = [i for i in range(len(scan) - 1) if scan[i]["A_sqrt_ratio"] < 0.45]
        if not cands:
            cands = list(range(len(scan) - 1))
        best_i = cands[0]
        best_score = float("inf")
        for i in cands:
            drift = abs(scan[i + 1]["val"] - scan[i]["val"])
            score = math.hypot(scan[i]["stat"], drift)
            if score < best_score:
                best_score = score
                best_i = i
        sa_idx = best_i
    sa = dict(scan[sa_idx])
    sa["sys_sa"] = float(abs(scan[min(sa_idx + 1, len(scan) - 1)]["val"] - sa["val"]))
    sa["tot_sa"] = float(math.hypot(sa["stat"], sa["sys_sa"]))
    sa["covered_true"] = bool(abs(sa["bias"]) <= sa["tot_sa"])
    return {"oracle": oracle, "sa": sa, "scan": scan}


def run_b1():
    print("=== B1: Noiseless HLT convergence (Cauchy Re/Im vs Gauss, N, tau0, alpha, E0, K_sub) ===")
    m = PipiPWaveModel(3.877, 6.16, 12.0)
    L = 12.0
    data = m.fv_spectral_weights(L, 3.877, k_cut=48.0)
    E0_cm = data["E_cm"]
    eps = 0.5
    F_exact_L = m.exact_smeared_from_weights(data, eps, "02")
    M_exact_L = m.exact_smeared_from_weights(data, eps, "22")
    print(f"  L={L}, E_cm={E0_cm:.5f}, eps={eps}: F_ex_L={F_exact_L:.5f}, M_ex_L={M_exact_L:.5f}")

    # 1) N and tau0 sweep (alpha=0, E0=2.0)
    n_tau_rows = []
    for tau0 in [0.13, 0.26, 0.50]:
        N_list = [8, 12, 16, 24, 32, 40] if tau0 == 0.13 else [8, 12, 16, 24, 32]
        for N in N_list:
            dps = 140 if N >= 32 else 100
            h = HLTCache(N=N, tau0=tau0, E_cm=E0_cm, eps=eps, E0=2.0, alpha=0.0, dps=dps)
            C02 = build_correlator(data["eigs"], data["w_02"], h.ts, tau0)
            C22 = build_correlator(data["eigs"], data["w_22"], h.ts, tau0, sub_disc=(E0_cm, data["disc_coeff"]))
            sr = h.solve("cauchy_re", lam=0.0)
            si = h.solve("cauchy_im", lam=0.0)
            sg = h.solve("gauss", lam=0.0)
            # Reconstructed 0->2 F_pi = eps * (g_Re^T C02 + i g_Im^T C02)
            F_rec = complex(eps * float(sr["g"] @ C02), eps * float(si["g"] @ C02))
            # Reconstructed 2->2 M_1 = i eps^2 (g_Re^T C22 + i g_Im^T C22) = eps^2 (-g_Im^T C22 + i g_Re^T C22)
            M_rec = complex(-(eps ** 2) * float(si["g"] @ C22), (eps ** 2) * float(sr["g"] @ C22))
            row = {
                "tau0": tau0, "N": N, "t_max": float(h.ts[-1] * tau0), "dps": dps,
                "sqrtA_re": sr["A_sqrt_ratio"], "sqrtA_im": si["A_sqrt_ratio"], "sqrtA_gauss": sg["A_sqrt_ratio"],
                "gnorm_re": sr["g_norm2"], "gnorm_im": si["g_norm2"], "gnorm_gauss": sg["g_norm2"],
                "Fpi_re_err": abs(F_rec.real - F_exact_L.real) / abs(F_exact_L),
                "Fpi_im_err": abs(F_rec.imag - F_exact_L.imag) / abs(F_exact_L),
                "M1_re_err": abs(M_rec.real - M_exact_L.real) / abs(M_exact_L),
                "M1_im_err": abs(M_rec.imag - M_exact_L.imag) / abs(M_exact_L),
                "Fpi_rec": [F_rec.real, F_rec.imag],
                "M1_rec": [M_rec.real, M_rec.imag],
            }
            n_tau_rows.append(row)
            print(f"  tau0={tau0:.2f} N={N:2d} tmax={row['t_max']:.2f}: "
                  f"sqrtA Re/Im/G={sr['A_sqrt_ratio']:.2e}/{si['A_sqrt_ratio']:.2e}/{sg['A_sqrt_ratio']:.2e} | "
                  f"dF(Re,Im)=({row['Fpi_re_err']:.2e},{row['Fpi_im_err']:.2e}) | "
                  f"dM(Re,Im)=({row['M1_re_err']:.2e},{row['M1_im_err']:.2e})")

    # 2) mpmath dps check at N=32, tau0=0.26 (dps=100 vs 140 vs 180)
    dps_check = []
    for dps in [100, 140, 180]:
        h = HLTCache(N=32, tau0=0.26, E_cm=E0_cm, eps=eps, E0=2.0, alpha=0.0, dps=dps)
        sr = h.solve("cauchy_re", lam=0.0)
        si = h.solve("cauchy_im", lam=0.0)
        dps_check.append({"dps": dps, "sqrtA_re": sr["A_sqrt_ratio"], "sqrtA_im": si["A_sqrt_ratio"],
                          "gnorm_re": sr["g_norm2"], "gnorm_im": si["g_norm2"]})
    print(f"  dps check (N=32, tau0=0.26): " +
          ", ".join(f"dps={r['dps']}: Re={r['sqrtA_re']:.6e} Im={r['sqrtA_im']:.6e}" for r in dps_check))

    # 3) alpha and E0 check at N=24, tau0=0.26
    alpha_e0_rows = []
    for E0_int in [0.0, 2.0]:
        for alpha in [0.0, -0.5, -1.0, -2.0]:
            h = HLTCache(N=24, tau0=0.26, E_cm=E0_cm, eps=eps, E0=E0_int, alpha=alpha, dps=110)
            C02 = build_correlator(data["eigs"], data["w_02"], h.ts, 0.26)
            C22 = build_correlator(data["eigs"], data["w_22"], h.ts, 0.26, sub_disc=(E0_cm, data["disc_coeff"]))
            sr = h.solve("cauchy_re", lam=0.0)
            si = h.solve("cauchy_im", lam=0.0)
            F_rec = complex(eps * float(sr["g"] @ C02), eps * float(si["g"] @ C02))
            M_rec = complex(-(eps ** 2) * float(si["g"] @ C22), (eps ** 2) * float(sr["g"] @ C22))
            row = {
                "E0": E0_int, "alpha": alpha,
                "sqrtA_re": sr["A_sqrt_ratio"], "sqrtA_im": si["A_sqrt_ratio"],
                "gnorm_re": sr["g_norm2"], "gnorm_im": si["g_norm2"],
                "Fpi_re_err": abs(F_rec.real - F_exact_L.real) / abs(F_exact_L),
                "Fpi_im_err": abs(F_rec.imag - F_exact_L.imag) / abs(F_exact_L),
                "M1_re_err": abs(M_rec.real - M_exact_L.real) / abs(M_exact_L),
                "M1_im_err": abs(M_rec.imag - M_exact_L.imag) / abs(M_exact_L),
            }
            alpha_e0_rows.append(row)
            print(f"  E0={E0_int:.1f} alpha={alpha:+.1f}: sqrtA Re/Im={sr['A_sqrt_ratio']:.2e}/{si['A_sqrt_ratio']:.2e}, "
                  f"||g||={si['g_norm2']:.2e}, dF(Re,Im)=({row['Fpi_re_err']:.2e},{row['Fpi_im_err']:.2e})")

    # 4) Low-lying state subtraction check (cf. Bruno-Lehner-Parrino-Wang 2611.41322)
    # Subtract lowest K_sub finite-volume eigenstates (exact GEVP knowledge!) from C02 and C22,
    # shifting HLT lower threshold E0 to E_{K_sub}!
    sub_rows = []
    for k_sub in [0, 1, 2, 4]:
        E0_shift = 2.0 if k_sub == 0 else float(data["eigs"][k_sub]) - 0.02
        # For E0_shift > E0_cm, note kernel peak is already inside subtracted states!
        h = HLTCache(N=24, tau0=0.26, E_cm=E0_cm, eps=eps, E0=E0_shift, alpha=0.0, dps=110)
        C02_rem = build_correlator(data["eigs"][k_sub:], data["w_02"][k_sub:], h.ts, 0.26)
        C22_rem = build_correlator(data["eigs"][k_sub:], data["w_22"][k_sub:], h.ts, 0.26, sub_disc=(E0_cm, data["disc_coeff"]))
        sr = h.solve("cauchy_re", lam=0.0)
        si = h.solve("cauchy_im", lam=0.0)
        kern_sub = 1j / (E0_cm - data["eigs"][:k_sub] + 1j * eps)
        F_sub = eps * np.sum(kern_sub * data["w_02"][:k_sub])
        M_sub = 1j * (eps ** 2) * np.sum(kern_sub * data["w_22"][:k_sub])
        F_rec = F_sub + complex(eps * float(sr["g"] @ C02_rem), eps * float(si["g"] @ C02_rem))
        M_rec = M_sub + complex(-(eps ** 2) * float(si["g"] @ C22_rem), (eps ** 2) * float(sr["g"] @ C22_rem))
        row = {
            "k_sub": k_sub, "E0_shift": E0_shift,
            "sqrtA_re": sr["A_sqrt_ratio"], "sqrtA_im": si["A_sqrt_ratio"],
            "gnorm_re": sr["g_norm2"], "gnorm_im": si["g_norm2"],
            "Fpi_tot_err": abs(F_rec - F_exact_L) / abs(F_exact_L),
            "M1_tot_err": abs(M_rec - M_exact_L) / abs(M_exact_L),
        }
        sub_rows.append(row)
        print(f"  K_sub={k_sub} (E0={E0_shift:.3f}): sqrtA Re/Im={sr['A_sqrt_ratio']:.2e}/{si['A_sqrt_ratio']:.2e}, "
              f"||g||={si['g_norm2']:.2e}, dF={row['Fpi_tot_err']:.2e}, dM={row['M1_tot_err']:.2e}")

    # 5) Check I=2 S-wave noiseless HLT convergence at L=12, E_cm=3.0, eps=0.5
    m2 = PipiI2SWaveModel(-0.0444, 12.0)
    d2 = m2.fv_spectral_weights(12.0, 3.0, k_cut=48.0)
    M2_ex_L = m2.exact_smeared_from_weights(d2, eps)
    i2_rows = []
    for N in [8, 16, 24, 32]:
        h = HLTCache(N=N, tau0=0.26, E_cm=d2["E_cm"], eps=eps, E0=2.0, alpha=0.0, dps=100 if N <= 24 else 120)
        C2 = build_correlator(d2["eigs"], d2["w_22"], h.ts, 0.26, sub_disc=(d2["E_cm"], d2["disc_coeff"]))
        sr = h.solve("cauchy_re", lam=0.0)
        si = h.solve("cauchy_im", lam=0.0)
        M_rec = complex(-(eps ** 2) * float(si["g"] @ C2), (eps ** 2) * float(sr["g"] @ C2))
        i2_rows.append({
            "N": N, "M0_exact_L": [M2_ex_L.real, M2_ex_L.imag], "M0_rec": [M_rec.real, M_rec.imag],
            "re_err": abs(M_rec.real - M2_ex_L.real) / abs(M2_ex_L),
            "im_err": abs(M_rec.imag - M2_ex_L.imag) / abs(M2_ex_L),
        })

    return {
        "L": L, "E_cm": E0_cm, "eps": eps,
        "F_exact_L": [F_exact_L.real, F_exact_L.imag],
        "M_exact_L": [M_exact_L.real, M_exact_L.imag],
        "n_tau_sweep": n_tau_rows, "dps_check": dps_check,
        "alpha_e0_sweep": alpha_e0_rows, "state_subtraction": sub_rows, "i2_noiseless": i2_rows,
    }


def run_b2():
    print("\n=== B2: Noisy HLT Stability Analysis vs Lupo-Tantalo EA & resolution phase diagram ===")
    m = PipiPWaveModel(3.877, 6.16, 12.0)
    L = 16.0
    data = m.fv_spectral_weights(L, 3.877, k_cut=48.0)
    E0_cm = data["E_cm"]
    N = 24
    tau0 = 0.26  # 4 * a_D200, spans t in [0.26, 6.24] / m_pi ~ [0.26, 6.15] fm
    eps_list = [0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0]
    eta_list = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8]

    # Precompute HLTCache and exact targets for each eps (dps=80 sufficient for N=24 regulated/unreg check)
    caches = {}
    targets = {}
    for eps in eps_list:
        h = HLTCache(N=N, tau0=tau0, E_cm=E0_cm, eps=eps, E0=2.0, alpha=-0.5, dps=80)
        caches[eps] = h
        targets[eps] = {
            "F": m.exact_smeared_from_weights(data, eps, "02"),
            "M": m.exact_smeared_from_weights(data, eps, "22"),
        }
    ts = caches[eps_list[0]].ts
    C02 = build_correlator(data["eigs"], data["w_02"], ts, tau0)
    C22 = build_correlator(data["eigs"], data["w_22"], ts, tau0, sub_disc=(E0_cm, data["disc_coeff"]))

    # Phase diagram: (eps, eta0) for 0->2 F_pi (Re via K_Re, Im via K_Im) and 2->2 M_1 (Im via K_Re, Re via K_Im)
    phase = []
    for eps in eps_list:
        h = caches[eps]
        F_ex = targets[eps]["F"]
        M_ex = targets[eps]["M"]
        for eta0 in eta_list:
            cov02 = build_cov(C02, ts, tau0, eta0, rho_corr=0.85, mode="parisi_lepage")
            cov22 = build_cov(C22, ts, tau0, eta0, rho_corr=0.85, mode="parisi_lepage")
            # 0->2 F_pi
            sF_re = hlt_lambda_scan(h, "cauchy_re", C02, cov02, F_ex.real, scale_factor=eps)
            sF_im = hlt_lambda_scan(h, "cauchy_im", C02, cov02, F_ex.imag, scale_factor=eps)
            # 2->2 M_1: M_1 = eps^2 * (-g_Im^T C22 + i g_Re^T C22)
            sM_im = hlt_lambda_scan(h, "cauchy_re", C22, cov22, M_ex.imag, scale_factor=eps ** 2)
            sM_re = hlt_lambda_scan(h, "cauchy_im", C22, cov22, M_ex.real, scale_factor=-(eps ** 2))
            row = {
                "eps": eps, "eps_over_Ecm": eps / E0_cm, "eta0": eta0,
                "F_exact_L": [F_ex.real, F_ex.imag], "M_exact_L": [M_ex.real, M_ex.imag],
                "F_re_oracle_rel": sF_re["oracle"]["tot"] / abs(F_ex),
                "F_im_oracle_rel": sF_im["oracle"]["tot"] / abs(F_ex),
                "F_oracle_rel": math.hypot(sF_re["oracle"]["tot"], sF_im["oracle"]["tot"]) / abs(F_ex),
                "F_sa_rel": math.hypot(sF_re["sa"]["tot"], sF_im["sa"]["tot"]) / abs(F_ex),
                "F_sa_errbar_rel": math.hypot(sF_re["sa"]["tot_sa"], sF_im["sa"]["tot_sa"]) / abs(F_ex),
                "F_re_covered": sF_re["sa"]["covered_true"],
                "F_im_covered": sF_im["sa"]["covered_true"],
                "M_re_oracle_rel": sM_re["oracle"]["tot"] / abs(M_ex),
                "M_im_oracle_rel": sM_im["oracle"]["tot"] / abs(M_ex),
                "M_oracle_rel": math.hypot(sM_re["oracle"]["tot"], sM_im["oracle"]["tot"]) / abs(M_ex),
                "M_sa_rel": math.hypot(sM_re["sa"]["tot"], sM_im["sa"]["tot"]) / abs(M_ex),
                "M_sa_errbar_rel": math.hypot(sM_re["sa"]["tot_sa"], sM_im["sa"]["tot_sa"]) / abs(M_ex),
            }
            phase.append(row)
        sub = [r for r in phase if r["eps"] == eps and r["eta0"] in (1e-3, 1e-5, 1e-7)]
        print(f"  eps={eps:.2f} (eps/E={eps/E0_cm:.3f}): " +
              " | ".join(f"eta={r['eta0']:.0e}: F_ora={r['F_oracle_rel']:.2f},F_sa={r['F_sa_rel']:.2f},M_ora={r['M_oracle_rel']:.2f}" for r in sub))

    # Detailed comparison: Backus-Gilbert HLT vs Lupo-Tantalo (2605.14652) Eigenspace Analysis (EA)
    # at eps=0.5, eta0=1e-5 on C02 (Im F_pi & Re F_pi) + alpha=0 vs alpha=-1 cross-check + MC coverage test
    eps_d = 0.5
    eta_d = 1e-5
    h0 = caches[eps_d]
    cov02_d = build_cov(C02, ts, tau0, eta_d, rho_corr=0.85, mode="parisi_lepage")
    F_ex_d = targets[eps_d]["F"]
    ea_re = h0.eigenspace_reconstruct("cauchy_re", C02, cov=cov02_d)
    ea_im = h0.eigenspace_reconstruct("cauchy_im", C02, cov=cov02_d)
    ea_rows = []
    for k in range(N):
        vr = eps_d * float(ea_re["rho_k"][k])
        sr = eps_d * float(ea_re["stat_k"][k])
        vi = eps_d * float(ea_im["rho_k"][k])
        si = eps_d * float(ea_im["stat_k"][k])
        ea_rows.append({
            "k": k + 1, "eigval": float(ea_re["evals"][k]),
            "F_re": vr, "F_re_stat": sr, "F_re_bias": vr - F_ex_d.real, "A_sqrt_re": math.sqrt(ea_re["A_ratio_k"][k]),
            "F_im": vi, "F_im_stat": si, "F_im_bias": vi - F_ex_d.imag, "A_sqrt_im": math.sqrt(ea_im["A_ratio_k"][k]),
        })
    print("  EA vs HLT (eps=0.5, eta0=1e-5, 0->2 F_pi):")
    best_ea_re = min(ea_rows, key=lambda r: math.hypot(r["F_re_bias"], r["F_re_stat"]))
    best_ea_im = min(ea_rows, key=lambda r: math.hypot(r["F_im_bias"], r["F_im_stat"]))
    print(f"    EA oracle Re: k={best_ea_re['k']} bias={best_ea_re['F_re_bias']:+.3f} stat={best_ea_re['F_re_stat']:.3f}")
    print(f"    EA oracle Im: k={best_ea_im['k']} bias={best_ea_im['F_im_bias']:+.3f} stat={best_ea_im['F_im_stat']:.3f}")

    # Full HLT lambda scan dump at eps=0.5, eta0=1e-5 (alpha=-0.5 and alpha=0.0 cross-check)
    h_a0 = HLTCache(N=N, tau0=tau0, E_cm=E0_cm, eps=eps_d, E0=2.0, alpha=0.0, dps=80)
    sa_am05_re = hlt_lambda_scan(h0, "cauchy_re", C02, cov02_d, F_ex_d.real, scale_factor=eps_d)
    sa_am05_im = hlt_lambda_scan(h0, "cauchy_im", C02, cov02_d, F_ex_d.imag, scale_factor=eps_d)
    sa_a0_re = hlt_lambda_scan(h_a0, "cauchy_re", C02, cov02_d, F_ex_d.real, scale_factor=eps_d)
    sa_a0_im = hlt_lambda_scan(h_a0, "cauchy_im", C02, cov02_d, F_ex_d.imag, scale_factor=eps_d)

    # 400-draw correlated Monte Carlo validation at chosen SA lambda* (eps=0.5, eta0=1e-5, alpha=-0.5)
    rng = np.random.default_rng(20261225)
    n_mc = 400
    draws = rng.multivariate_normal(C02, cov02_d, size=n_mc)
    import mpmath as mp
    with mp.workdps(h0.dps):
        lam_ref = float(h0.A[0, 0]) / float(np.max(np.diag(cov02_d)))
    g_sa_re = h0.solve("cauchy_re", lam=lam_ref * 10.0 ** sa_am05_re["sa"]["log10_lam_rel"], cov=cov02_d)["g"]
    g_sa_im = h0.solve("cauchy_im", lam=lam_ref * 10.0 ** sa_am05_im["sa"]["log10_lam_rel"], cov=cov02_d)["g"]
    mc_re = eps_d * (draws @ g_sa_re)
    mc_im = eps_d * (draws @ g_sa_im)
    emp_std_re = float(np.std(mc_re, ddof=1))
    emp_std_im = float(np.std(mc_im, ddof=1))
    pred_std_re = sa_am05_re["sa"]["stat"]
    pred_std_im = sa_am05_im["sa"]["stat"]
    tot_err_re = sa_am05_re["sa"]["tot_sa"]
    tot_err_im = sa_am05_im["sa"]["tot_sa"]
    cov_mc_re = float(np.mean(np.abs(mc_re - F_ex_d.real) <= tot_err_re))
    cov_mc_im = float(np.mean(np.abs(mc_im - F_ex_d.imag) <= tot_err_im))
    print(f"    MC (400 draws) Re: emp_std={emp_std_re:.4f} vs pred={pred_std_re:.4f}, 1-sig cov={cov_mc_re:.3f}")
    print(f"    MC (400 draws) Im: emp_std={emp_std_im:.4f} vs pred={pred_std_im:.4f}, 1-sig cov={cov_mc_im:.3f}")

    # Noise correlation & noise-model sensitivity at eps=0.5, eta0=1e-5
    sens_rows = []
    for mode, rho_c in [("parisi_lepage", 0.0), ("parisi_lepage", 0.70), ("parisi_lepage", 0.85), ("parisi_lepage", 0.95), ("const_rel", 0.85)]:
        cv = build_cov(C02, ts, tau0, 1e-5, rho_corr=rho_c, mode=mode)
        sr = hlt_lambda_scan(h0, "cauchy_re", C02, cv, F_ex_d.real, scale_factor=eps_d)
        si = hlt_lambda_scan(h0, "cauchy_im", C02, cv, F_ex_d.imag, scale_factor=eps_d)
        sens_rows.append({
            "mode": mode, "rho_corr": rho_c,
            "F_oracle_rel": math.hypot(sr["oracle"]["tot"], si["oracle"]["tot"]) / abs(F_ex_d),
            "F_sa_rel": math.hypot(sr["sa"]["tot"], si["sa"]["tot"]) / abs(F_ex_d),
            "F_sa_errbar_rel": math.hypot(sr["sa"]["tot_sa"], si["sa"]["tot_sa"]) / abs(F_ex_d),
        })
        print(f"    Sens {mode:13s} rho={rho_c:.2f}: F_ora={sens_rows[-1]['F_oracle_rel']:.4f}, F_sa={sens_rows[-1]['F_sa_rel']:.4f}")

    # Also test tau0=0.13 N=32 vs tau0=0.26 N=24 vs tau0=0.50 N=12 at eps=0.5, eta0=1e-5 (same physical noise floor at t=0.26!)
    stride_rows = []
    for tau_s, Ns in [(0.13, 32), (0.26, 16), (0.26, 24), (0.50, 12)]:
        hs = HLTCache(N=Ns, tau0=tau_s, E_cm=E0_cm, eps=0.5, E0=2.0, alpha=-0.5, dps=100 if Ns >= 32 else 80)
        Cs = build_correlator(data["eigs"], data["w_02"], hs.ts, tau_s)
        # Anchor noise at t=0.26 so comparison is fair at fixed physical correlator precision!
        sig0 = 1e-5 * abs(float(C02[0]))
        sigs = sig0 * np.exp(-(hs.ts * tau_s - 0.26))
        idx = np.arange(Ns)
        cvs = np.outer(sigs, sigs) * (0.85 ** np.abs(idx[:, None] - idx[None, :]))
        sr = hlt_lambda_scan(hs, "cauchy_re", Cs, cvs, F_ex_d.real, scale_factor=0.5)
        si = hlt_lambda_scan(hs, "cauchy_im", Cs, cvs, F_ex_d.imag, scale_factor=0.5)
        stride_rows.append({
            "tau0": tau_s, "N": Ns, "t_max": float(hs.ts[-1] * tau_s),
            "F_oracle_rel": math.hypot(sr["oracle"]["tot"], si["oracle"]["tot"]) / abs(F_ex_d),
            "F_sa_rel": math.hypot(sr["sa"]["tot"], si["sa"]["tot"]) / abs(F_ex_d),
        })
        print(f"    Stride tau0={tau_s:.2f} N={Ns:2d} (tmax={hs.ts[-1]*tau_s:.2f}): F_ora={stride_rows[-1]['F_oracle_rel']:.4f}, F_sa={stride_rows[-1]['F_sa_rel']:.4f}")

    return {
        "L": L, "N": N, "tau0": tau0, "alpha_baseline": -0.5, "E_cm": E0_cm,
        "phase_diagram": phase,
        "ea_vs_hlt": {
            "eps": eps_d, "eta0": eta_d, "F_exact_L": [F_ex_d.real, F_ex_d.imag],
            "ea_curve": ea_rows,
            "hlt_am05_re": sa_am05_re, "hlt_am05_im": sa_am05_im,
            "hlt_a0_re": sa_a0_re, "hlt_a0_im": sa_a0_im,
        },
        "mc_validation": {
            "n_mc": n_mc, "emp_std_re": emp_std_re, "pred_std_re": pred_std_re,
            "emp_std_im": emp_std_im, "pred_std_im": pred_std_im,
            "mc_mean_re": float(np.mean(mc_re)), "mc_mean_im": float(np.mean(mc_im)),
            "true_re": F_ex_d.real, "true_im": F_ex_d.imag,
            "tot_err_re": tot_err_re, "tot_err_im": tot_err_im,
            "cov_mc_re": cov_mc_re, "cov_mc_im": cov_mc_im,
        },
        "noise_sensitivity": sens_rows,
        "stride_sensitivity": stride_rows,
    }


def run_b3():
    print("\n=== B3: End-to-end blinded double-limit closure test ===")
    rng = np.random.default_rng(190311735)
    m = PipiPWaveModel(3.877, 6.16, 12.0)
    m2 = PipiI2SWaveModel(-0.0444, 12.0)
    N = 24
    tau0 = 0.26
    L_list = [8.0, 12.0, 16.0, 24.0]
    eps_list = [0.5, 0.75, 1.0, 1.5]
    # Precompute weights once per L
    p1_data = {L: m.fv_spectral_weights(L, 3.877, k_cut=48.0) for L in L_list}
    # For I=2 test at E=3.0
    i2_data = {L: m2.fv_spectral_weights(L, 3.0, k_cut=48.0) for L in [8.0, 12.0, 16.0]}

    F_true_inf = m.Fpi_inf(complex(3.877, 0.0))
    M_true_inf = m.M1_inf(complex(3.877, 0.0))
    M2_true_inf = m2.M0_inf(complex(3.0, 0.0))

    tiers = []
    for eta0 in [1e-3, 1e-5, 1e-7]:
        grid_F = []
        grid_M = []
        for L in L_list:
            d = p1_data[L]
            E0 = d["E_cm"]
            F_ex_E0 = m.Fpi_inf(complex(E0, 0.0))
            M_ex_E0 = m.M1_inf(complex(E0, 0.0))
            for eps in eps_list:
                h = HLTCache(N=N, tau0=tau0, E_cm=E0, eps=eps, E0=2.0, alpha=-0.5, dps=80)
                C02 = build_correlator(d["eigs"], d["w_02"], h.ts, tau0)
                C22 = build_correlator(d["eigs"], d["w_22"], h.ts, tau0, sub_disc=(E0, d["disc_coeff"]))
                cov02 = build_cov(C02, h.ts, tau0, eta0, rho_corr=0.85)
                cov22 = build_cov(C22, h.ts, tau0, eta0, rho_corr=0.85)
                C02_n = rng.multivariate_normal(C02, cov02)
                C22_n = rng.multivariate_normal(C22, cov22)
                F_ex_L = m.exact_smeared_from_weights(d, eps, "02")
                M_ex_L = m.exact_smeared_from_weights(d, eps, "22")
                # Blinded non-oracle SA using noisy correlator C02_n / C22_n!
                sFr = hlt_lambda_scan(h, "cauchy_re", C02_n, cov02, F_ex_L.real, scale_factor=eps)
                sFi = hlt_lambda_scan(h, "cauchy_im", C02_n, cov02, F_ex_L.imag, scale_factor=eps)
                sMi = hlt_lambda_scan(h, "cauchy_re", C22_n, cov22, M_ex_L.imag, scale_factor=eps ** 2)
                sMr = hlt_lambda_scan(h, "cauchy_im", C22_n, cov22, M_ex_L.real, scale_factor=-(eps ** 2))
                grid_F.append({
                    "L": L, "eps": eps, "E0": E0,
                    "val": [sFr["sa"]["val"], sFi["sa"]["val"]],
                    "stat": [sFr["sa"]["stat"], sFi["sa"]["stat"]],
                    "sys_sa": [sFr["sa"]["sys_sa"], sFi["sa"]["sys_sa"]],
                    "tot_sa": [sFr["sa"]["tot_sa"], sFi["sa"]["tot_sa"]],
                    "exact_L": [F_ex_L.real, F_ex_L.imag],
                    "exact_inf_E0": [F_ex_E0.real, F_ex_E0.imag],
                    "fv_err": abs(F_ex_L - m.Fpi_inf(complex(E0, eps), on_shell_p_E=E0)),
                })
                grid_M.append({
                    "L": L, "eps": eps, "E0": E0,
                    "val": [sMr["sa"]["val"], sMi["sa"]["val"]],
                    "stat": [sMr["sa"]["stat"], sMi["sa"]["stat"]],
                    "sys_sa": [sMr["sa"]["sys_sa"], sMi["sa"]["sys_sa"]],
                    "tot_sa": [sMr["sa"]["tot_sa"], sMi["sa"]["tot_sa"]],
                    "exact_L": [M_ex_L.real, M_ex_L.imag],
                    "exact_inf_E0": [M_ex_E0.real, M_ex_E0.imag],
                    "fv_err": abs(M_ex_L - m.M1_inf(complex(E0, eps), on_shell_p_E=E0)),
                })

        # Take L=24 slice (largest volume) and perform linear eps -> 0+ WLS extrapolation over eps in {0.5, 0.75, 1.0}
        def wls_extrap(rows, target):
            sub = [r for r in rows if r["L"] == 24.0 and r["eps"] in (0.5, 0.75, 1.0)]
            xs = np.array([r["eps"] for r in sub])
            res_c = []
            for ci in (0, 1):
                ys = np.array([r["val"][ci] for r in sub])
                es = np.maximum(np.array([r["tot_sa"][ci] for r in sub]), 1e-12)
                W = np.diag(1.0 / (es ** 2))
                X = np.vstack([np.ones_like(xs), xs]).T
                cov_b = np.linalg.inv(X.T @ W @ X)
                beta = cov_b @ (X.T @ W @ ys)
                res_c.append((float(beta[0]), float(math.sqrt(cov_b[0, 0]))))
            val = complex(res_c[0][0], res_c[1][0])
            err = (res_c[0][1], res_c[1][1])
            return {"extrap": [val.real, val.imag], "err": list(err),
                    "true": [target.real, target.imag],
                    "abs_diff": abs(val - target), "rel_diff": abs(val - target) / abs(target)}

        # Also compare L=16 slice to verify volume convergence!
        def wls_extrap_L(rows, L_val, target, eps_win=(0.5, 0.75, 1.0)):
            sub = [r for r in rows if r["L"] == L_val and r["eps"] in eps_win]
            xs = np.array([r["eps"] for r in sub])
            res_c = []
            for ci in (0, 1):
                ys = np.array([r["val"][ci] for r in sub])
                es = np.maximum(np.array([r["tot_sa"][ci] for r in sub]), 1e-12)
                W = np.diag(1.0 / (es ** 2))
                X = np.vstack([np.ones_like(xs), xs]).T
                cov_b = np.linalg.inv(X.T @ W @ X)
                beta = cov_b @ (X.T @ W @ ys)
                res_c.append((float(beta[0]), float(math.sqrt(cov_b[0, 0]))))
            val = complex(res_c[0][0], res_c[1][0])
            return {"L": L_val, "extrap": [val.real, val.imag], "err": [res_c[0][1], res_c[1][1]],
                    "rel_diff": abs(val - target) / abs(target)}

        exF_16 = wls_extrap_L(grid_F, 16.0, F_true_inf)
        exF_24 = wls_extrap_L(grid_F, 24.0, F_true_inf)
        exM_16 = wls_extrap_L(grid_M, 16.0, M_true_inf)
        exM_24 = wls_extrap_L(grid_M, 24.0, M_true_inf)
        print(f"  eta0={eta0:.0e} L=24 extrap: Fpi=({exF_24['extrap'][0]:+.2f}±{exF_24['err'][0]:.2f})+({exF_24['extrap'][1]:+.2f}±{exF_24['err'][1]:.2f})i "
              f"[true {F_true_inf.real:+.2f}{F_true_inf.imag:+.2f}i, rel={exF_24['rel_diff']:.2f}] | "
              f"M1=({exM_24['extrap'][0]:+.1f}±{exM_24['err'][0]:.1f})+({exM_24['extrap'][1]:+.1f}±{exM_24['err'][1]:.1f})i "
              f"[true {M_true_inf.real:+.1f}{M_true_inf.imag:+.1f}i, rel={exM_24['rel_diff']:.2f}]")
        tiers.append({"eta0": eta0, "grid_F": grid_F, "grid_M": grid_M,
                      "extrap_F_L16": exF_16, "extrap_F_L24": exF_24,
                      "extrap_M_L16": exM_16, "extrap_M_L24": exM_24})

    # Also I=2 S-wave closure test at eta0 = 1e-3, 1e-5, L=16, eps in {0.5, 0.75, 1.0}
    i2_tiers = []
    d2 = i2_data[16.0]
    E2 = d2["E_cm"]
    for eta0 in [1e-3, 1e-5]:
        rows2 = []
        for eps in [0.5, 0.75, 1.0]:
            h = HLTCache(N=N, tau0=tau0, E_cm=E2, eps=eps, E0=2.0, alpha=-0.5, dps=80)
            C2 = build_correlator(d2["eigs"], d2["w_22"], h.ts, tau0, sub_disc=(E2, d2["disc_coeff"]))
            cv = build_cov(C2, h.ts, tau0, eta0, rho_corr=0.85)
            C2n = rng.multivariate_normal(C2, cv)
            M2L = m2.exact_smeared_from_weights(d2, eps)
            sMi = hlt_lambda_scan(h, "cauchy_re", C2n, cv, M2L.imag, scale_factor=eps ** 2)
            sMr = hlt_lambda_scan(h, "cauchy_im", C2n, cv, M2L.real, scale_factor=-(eps ** 2))
            rows2.append({"eps": eps, "val": [sMr["sa"]["val"], sMi["sa"]["val"]],
                          "tot_sa": [sMr["sa"]["tot_sa"], sMi["sa"]["tot_sa"]],
                          "exact_L": [M2L.real, M2L.imag],
                          "rel_err": math.hypot(sMr["sa"]["val"] - M2L.real, sMi["sa"]["val"] - M2L.imag) / abs(M2L)})
        i2_tiers.append({"eta0": eta0, "L": 16.0, "E0": E2, "M2_true_inf": [M2_true_inf.real, M2_true_inf.imag], "rows": rows2})
        print(f"  I=2 S-wave eta0={eta0:.0e} L=16: " +
              ", ".join(f"eps={r['eps']}: rel={r['rel_err']:.3f}" for r in rows2))

    return {
        "F_true_inf": [F_true_inf.real, F_true_inf.imag],
        "M_true_inf": [M_true_inf.real, M_true_inf.imag],
        "M2_true_inf": [M2_true_inf.real, M2_true_inf.imag],
        "tiers": tiers, "i2_tiers": i2_tiers,
    }


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    results = {
        "B1": run_b1(),
        "B2": run_b2(),
        "B3": run_b3(),
        "runtime_sec": None,
    }
    results["runtime_sec"] = time.time() - t0
    out_file = OUT_DIR / "hlt_study_results.json"
    out_file.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {out_file} ({out_file.stat().st_size/1024:.1f} KB) in {results['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
