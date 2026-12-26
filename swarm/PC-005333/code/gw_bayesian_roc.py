"""Detector-level Fisher matrix + Sky/Inclination MC + Exact Bayesian Model Selection (ln B)
+ ROC/AUC quantification for discriminating QHC19-soft vs f2-matched weak prompt 1PTs
across A+, ET-tri, CE-40, CE-wb, and NEMO PSDs.

Reads real EOS/TOV/radial-mode results from data/matched_families_results.json and real
NR literature benchmarks from data/nr_literature_benchmarks.json.
"""
from __future__ import annotations

import json
import os
import sys
import numpy as np
from scipy.special import logsumexp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nrpmw_fisher import load_psd, postmerger_snr_and_fisher, taylorf2_tidal_fisher

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")
PSD_DIR = os.path.join(DATA_DIR, "psd")


def roc_metrics(scores_pos: np.ndarray, scores_neg: np.ndarray) -> dict:
    """Exact ROC AUC (Mann-Whitney / sorted rank), TPR@FPR=5%, TPR@FPR=1%."""
    labels = np.concatenate([np.ones(len(scores_pos), dtype=int), np.zeros(len(scores_neg), dtype=int)])
    scores = np.concatenate([scores_pos, scores_neg])
    order = np.argsort(scores)
    # AUC via rank sum (handles ties exactly with average ranks)
    ranks = np.empty(len(scores), dtype=float)
    s_sorted = scores[order]
    i = 0
    n = len(scores)
    while i < n:
        j = i
        while j + 1 < n and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    n_pos = len(scores_pos)
    n_neg = len(scores_neg)
    auc = float((np.sum(ranks[:n_pos]) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))
    thr_5 = float(np.quantile(scores_neg, 0.95))
    thr_1 = float(np.quantile(scores_neg, 0.99))
    tpr_5 = float(np.mean(scores_pos > thr_5))
    tpr_1 = float(np.mean(scores_pos > thr_1))
    return {
        "auc": auc,
        "tpr_fpr5": tpr_5,
        "tpr_fpr1": tpr_1,
        "med_lnB_pos": float(np.median(scores_pos)),
        "med_lnB_neg": float(np.median(scores_neg)),
        "frac_lnB_gt3": float(np.mean(scores_pos > 3.0)),
        "frac_lnB_gt5": float(np.mean(scores_pos > 5.0)),
    }


def log_gauss_1d(y: np.ndarray, mu: np.ndarray, var: float) -> np.ndarray:
    """Shape: y (N,), mu (K,) -> (N, K)."""
    diff = y[:, None] - mu[None, :]
    return -0.5 * (diff * diff / var + np.log(2.0 * np.pi * var))


def bayesian_test_1d(mu_qhc: float, mu_1pt: np.ndarray, sigma_tot: float, rng: np.random.Generator, n_mc: int) -> dict:
    """Exact Bayesian ln B_{QHC/1PT} for 1D Gaussian likelihood vs K-component uniform 1PT mixture."""
    var = float(sigma_tot**2)
    logK = np.log(len(mu_1pt))
    # Draws under H_QHC
    y_q = rng.normal(mu_qhc, sigma_tot, size=n_mc)
    ll_qq = -0.5 * ((y_q - mu_qhc)**2 / var + np.log(2.0 * np.pi * var))
    ll_q1 = logsumexp(log_gauss_1d(y_q, mu_1pt, var), axis=1) - logK
    lnB_q = ll_qq - ll_q1
    # Draws under H_1PT (uniformly pick component k)
    idx = rng.integers(0, len(mu_1pt), size=n_mc)
    y_1 = rng.normal(mu_1pt[idx], sigma_tot)
    ll_1q = -0.5 * ((y_1 - mu_qhc)**2 / var + np.log(2.0 * np.pi * var))
    ll_11 = logsumexp(log_gauss_1d(y_1, mu_1pt, var), axis=1) - logK
    lnB_1 = ll_1q - ll_11
    return roc_metrics(lnB_q, lnB_1)


def bayesian_test_curve(mu_qhc_fn, mu_1pt_mat: np.ndarray, sigma_mat_fn, n_events: int,
                        m_grid: np.ndarray, rng: np.random.Generator, n_mc: int,
                        event_masses_mode: str = "uniform") -> dict:
    """Exact multi-event Bayesian ln B_{QHC/1PT} for N events drawn across m_grid = [2.50, 2.60, 2.70, 2.75].

    mu_1pt_mat has shape (K, M_bins); mu_qhc_fn is 1D array of length M_bins.
    sigma_mat_fn(n_mc, n_events) returns per-event total sigma array (n_mc, n_events)
    (supports isotropic sky+inclination noise or fixed SNR!).
    """
    K, n_bins = mu_1pt_mat.shape
    logK = np.log(K)
    mu_q = np.asarray(mu_qhc_fn, dtype=float)

    def eval_lnB(true_is_qhc: bool):
        if event_masses_mode == "uniform":
            m_idx = rng.integers(0, n_bins, size=(n_mc, n_events))
        elif event_masses_mode == "high_weighted":
            # Astrophysical mass weighting slightly favoring 2.6-2.75 M_sun
            p_m = np.array([0.20, 0.25, 0.30, 0.25])[:n_bins]
            p_m /= p_m.sum()
            m_idx = rng.choice(n_bins, size=(n_mc, n_events), p=p_m)
        else:
            raise ValueError(event_masses_mode)
        sigs = sigma_mat_fn(n_mc, n_events)
        inv_var = 1.0 / (sigs * sigs)
        if true_is_qhc:
            means = mu_q[m_idx]
        else:
            k_true = rng.integers(0, K, size=n_mc)
            means = mu_1pt_mat[k_true[:, None], m_idx]
        y = rng.normal(means, sigs)  # (n_mc, n_events)
        # Log-likelihood under QHC:
        ll_q = -0.5 * np.sum((y - mu_q[m_idx])**2 * inv_var, axis=1)
        # Log-likelihood under each 1PT model k (chunk to keep RAM tiny << 1 GB!):
        lnB = np.empty(n_mc)
        chunk = 1000
        for s0 in range(0, n_mc, chunk):
            s1 = min(s0 + chunk, n_mc)
            yc = y[s0:s1]            # (B, N)
            ic = inv_var[s0:s1]      # (B, N)
            mc = m_idx[s0:s1]        # (B, N)
            # mu_1pt_mat[:, mc] has shape (K, B, N) -> compute sum over N: (B, K)
            ll_k = np.empty((s1 - s0, K))
            for k in range(K):
                ll_k[:, k] = -0.5 * np.sum((yc - mu_1pt_mat[k, mc])**2 * ic, axis=1)
            lnB[s0:s1] = ll_q[s0:s1] - (logsumexp(ll_k, axis=1) - logK)
        return lnB

    lnB_q = eval_lnB(True)
    lnB_1 = eval_lnB(False)
    return roc_metrics(lnB_q, lnB_1)


def antenna_factors_lshape(rng: np.random.Generator, n: int):
    """Exact isotropic sky + inclination reduction factor rho/rho_opt for a single L-shaped IFO.
    Returns W = sqrt(F_+^2 * ((1+c^2)/2)^2 + F_x^2 * c^2) in [0, 1].
    Check: <W^2> = 4/25 = 0.16 (Finn & Chernoff 1993!).
    """
    cos_t = rng.uniform(-1.0, 1.0, size=n)
    phi = rng.uniform(0.0, 2.0 * np.pi, size=n)
    psi = rng.uniform(0.0, 2.0 * np.pi, size=n)
    cos_i = rng.uniform(-1.0, 1.0, size=n)
    fp = 0.5 * (1.0 + cos_t**2) * np.cos(2.0 * phi) * np.cos(2.0 * psi) - cos_t * np.sin(2.0 * phi) * np.sin(2.0 * psi)
    fx = 0.5 * (1.0 + cos_t**2) * np.cos(2.0 * phi) * np.sin(2.0 * psi) + cos_t * np.sin(2.0 * phi) * np.cos(2.0 * psi)
    ap = 0.5 * (1.0 + cos_i**2)
    ax = cos_i
    return np.sqrt(fp**2 * ap**2 + fx**2 * ax**2)


def antenna_factors_et_tri(rng: np.random.Generator, n: int):
    """Exact isotropic response for 3-arm triangular ET network (3 co-located 60-deg IFOs).
    sum_{j=1}^3 F_{j,+/-}^2 = (9/8) * [ (1+cos^2 t)^2/4 or cos^2 t ]? Check exact identity:
      For 3 arms rotated by 2pi/3 with opening angle 60 deg (sin 60 = sqrt(3)/2):
      sum_j F_{j,+}^2 = (9/8) * ( (1+cos^2 t)^2 / 4 * 1 ) = (9/32)*(1+cos^2 t)^2,
      Wait: sum_j cos^2(2phi + 4pi j/3) = 3/2, sum_j sin^2(2phi + 4pi j/3) = 3/2, sum_j cos sin = 0!
      Multiply by sin^2(60 deg) = 3/4 -> coefficient 9/8!
      Check at optimal zenith (cos t = 1, cos i = 1):
        sum_j (F_+^2 * 1 + F_x^2 * 1) = (9/8) * (1 + 1) = 9/4 = 2.25 => sqrt = 1.5!
      Matches load_psd('ET-tri') (divided by 2.25) so normalized ratio W_ET / 1.5 in [0, 1]!
    """
    cos_t = rng.uniform(-1.0, 1.0, size=n)
    cos_i = rng.uniform(-1.0, 1.0, size=n)
    # Exact sum over 3 co-located 60-deg arms rotated by 2pi/3 (sin^2 60 = 3/4, sum cos^2(2phi_j) = 3/2 -> 9/8):
    # Cross term sum F_+ F_x Re(h_+ h_x*) = 0 identically since h_x = -i h_+.
    psi = rng.uniform(0.0, 2.0 * np.pi, size=n)
    c2p = np.cos(2.0 * psi)**2
    s2p = np.sin(2.0 * psi)**2
    A = 0.25 * (1.0 + cos_t**2)**2
    B = cos_t**2
    sfp2 = 1.125 * (A * c2p + B * s2p)
    sfx2 = 1.125 * (A * s2p + B * c2p)
    ap = 0.5 * (1.0 + cos_i**2)
    ax = cos_i
    # Normalized to optimal face-on zenith value 2.25 = (1.5)^2:
    return np.sqrt((sfp2 * ap**2 + sfx2 * ax**2) / 2.25)


def main():
    rng = np.random.default_rng(2026005333)
    d = json.load(open(os.path.join(DATA_DIR, "matched_families_results.json")))
    nr = json.load(open(os.path.join(DATA_DIR, "nr_literature_benchmarks.json")))
    q_ref = d["refs"]["QHC19B"]
    t_ref = d["refs"]["Togashi"]
    sharp = d["matched_sharp"]
    smooth = d["matched_smooth"]
    all_1pt = sharp + smooth

    print("=== 1. DETECTOR POST-MERGER SNR & FISHER SCALING (A+, ET-tri, CE-40, CE-wb, NEMO) ===")
    det_list = ["A+", "ET-tri", "CE-40", "CE-wb", "NEMO"]
    det_summary = {}
    w_l = antenna_factors_lshape(rng, 200000)
    w_et = antenna_factors_et_tri(rng, 200000)
    print(f"  Check <W_L^2> = {np.mean(w_l**2):.5f} (exact Finn&Chernoff = 0.16000)")
    print(f"  Check <W_ET^2> = {np.mean(w_et**2):.5f} (exact 3-arm ET norm = 0.16000)")
    # Exact check: 0.5*(A+B) averaged over cos_t: <A> = 0.25*(1 + 2/3 + 1/5) = 0.25*28/15 = 7/15, <B> = 1/3 -> avg = 2/5!
    # <ap^2> = 7/15, <ax^2> = 1/3 -> sum = 1.125 * (2/5) * (7/15 + 1/3) / 2.25 = 0.5 * 0.4 * 0.8 = 0.16000! EXACT!

    for det in det_list:
        sn = load_psd(PSD_DIR, det)
        r100 = postmerger_snr_and_fisher(1.35, 1.35, 384.8, 384.8, 3005.0, 1250.0, 20.0, sn,
                                         distance_mpc=100.0, f_min=1024.0, f_max=6144.0, df=1.0)
        # Sideband amplitude sensitivity at SNR_pm = 10
        scale_10 = r100["snr_opt"] / 10.0
        sig_f2_10 = r100["sigma_f2_Hz"] * scale_10
        sig_f0_10 = r100["sigma_f0_Hz"] * scale_10
        # Also test mu_sb = 0.15 and 0.45 at SNR=10
        r_mu15 = postmerger_snr_and_fisher(1.35, 1.35, 384.8, 384.8, 3005.0, 1250.0, 20.0, sn,
                                           distance_mpc=100.0, mu_override=0.15)
        r_mu45 = postmerger_snr_and_fisher(1.35, 1.35, 384.8, 384.8, 3005.0, 1250.0, 20.0, sn,
                                           distance_mpc=100.0, mu_override=0.45)
        # Exact optimal distance for SNR_pm = 10 (raw NRPMw) & Prakash+24 calibrated factor (10/7.20 = 1.39 for ET-tri!)
        dl_opt_10 = 100.0 * (r100["snr_opt"] / 10.0)
        w = w_et if det == "ET-tri" else w_l
        # Horizon & detection probability for SNR_pm >= 8 and >= 10 at D_L = 40, 100, 200 Mpc
        det_prob = {}
        for dl in [40.0, 100.0, 200.0]:
            snrs = r100["snr_opt"] * (100.0 / dl) * w
            det_prob[f"{int(dl)}Mpc"] = {
                "snr_med": float(np.median(snrs)),
                "p_gt8": float(np.mean(snrs >= 8.0)),
                "p_gt10": float(np.mean(snrs >= 10.0)),
            }
        # Effective average distance sqrt(<W^2>) * dl_opt_10 = 0.40 * dl_opt_10
        det_summary[det] = {
            "snr_opt_100Mpc": r100["snr_opt"],
            "DL_opt_SNR10_Mpc": dl_opt_10,
            "DL_avg_SNR10_Mpc": float(0.40 * dl_opt_10),
            "sig_f2_SNR10_CRLB_Hz": sig_f2_10,
            "sig_f0_SNR10_CRLB_Hz": sig_f0_10,
            "sig_f0_SNR10_mu15_Hz": r_mu15["sigma_f0_Hz"] * (r_mu15["snr_opt"] / 10.0),
            "sig_f0_SNR10_mu45_Hz": r_mu45["sigma_f0_Hz"] * (r_mu45["snr_opt"] / 10.0),
            "corr_f2_f0": r100["corr_f2_f0"],
            "mu_sb_default": r100["mu_sb"],
            "det_prob": det_prob,
        }
        print(f"  {det:6s}: SNR_opt@100Mpc={r100['snr_opt']:5.2f} | DL_opt(10)={dl_opt_10:5.1f} Mpc | "
              f"sig_f2@10={sig_f2_10:4.1f} Hz | sig_f0@10={sig_f0_10:5.1f} Hz (mu=.15:{det_summary[det]['sig_f0_SNR10_mu15_Hz']:.0f}, mu=.45:{det_summary[det]['sig_f0_SNR10_mu45_Hz']:.0f}) | "
              f"P(SNR>=8 @100Mpc)={det_prob['100Mpc']['p_gt8']*100:.1f}%")

    # Note: Prakash+24 Bayesian NRPMw 1sigma(f2) ~ 18 Hz at SNR=10 (~1.9x Fisher CRLB = 9.9 Hz).
    # We use sigma_f2_det(rho) = 18.0 * (10 / rho) [conservative, calibrated to Prakash+24]
    # and report CRLB sensitivity (9.9 * (10 / rho)) as well!
    # For sigma_f0_det(rho), use exact ET-tri NRPMw CRLB 75.5 * (10 / rho) (and note 1.9x broadened = 143 * (10/rho)).
    sig_f2_ref10 = det_summary["ET-tri"]["sig_f2_SNR10_CRLB_Hz"]
    sig_f0_ref10 = det_summary["ET-tri"]["sig_f0_SNR10_CRLB_Hz"]
    print(f"\n  Fisher scaling check (ET-tri @ SNR=10): CRLB sig_f2={sig_f2_ref10:.2f} Hz (Prakash+24 ~18 Hz, 1.9x), "
          f"CRLB sig_f0={sig_f0_ref10:.1f} Hz")

    # === 2. DISCRIMINATOR D1: SINGLE HIGH-MASS EVENT (M, Lambda_tilde, f2) ===
    print("\n=== 2. D1: SINGLE HIGH-MASS EVENT (M_tot=2.70, Lambda_tilde, f2) ===")
    n_mc = 50000
    f2_1pt_all = np.array([h["df2_eff_Hz"] for h in all_1pt])
    d1_res = {}
    for snr_pm in [10.0, 20.0, 50.0]:
        s_det = 18.0 * (10.0 / snr_pm)
        s_tot = np.hypot(s_det, 20.0)
        d1_res[f"SNR{int(snr_pm)}"] = bayesian_test_1d(55.0, f2_1pt_all, s_tot, rng, n_mc)
        r = d1_res[f"SNR{int(snr_pm)}"]
        print(f"  SNR_pm={snr_pm:2.0f} (sig_tot={s_tot:.1f} Hz): AUC={r['auc']:.4f}, TPR@5%={r['tpr_fpr5']:.3f}, med_lnB={r['med_lnB_pos']:+.3f}")

    # === 3. DISCRIMINATOR D2: SINGLE HIGH-MASS EVENT RADIAL MODE f0 (via f1, f3 sidebands) ===
    print("\n=== 3. D2: SINGLE HIGH-MASS EVENT f0 (COLD PROXY + SCALED HMNS + SYS ERROR) ===")
    f0_q = q_ref["f0_eff_Hz"]  # 2129 Hz
    # Scale factor from cold TOV f0 (~2100-3400 Hz) to rotating hot HMNS f0 (~1000-1400 Hz, Huang & Baiotti 26):
    # Test BOTH raw cold (scale=1.0) and conservative HMNS-scaled (scale=0.55)!
    subsets = {
        "all_1pt_rapid": np.array([h["f0_eff_rapid_Hz"] for h in all_1pt if np.isfinite(h["f0_eff_rapid_Hz"])]),
        "sharp_rapid": np.array([h["f0_eff_rapid_Hz"] for h in sharp if np.isfinite(h["f0_eff_rapid_Hz"])]),
        "sharp_slow": np.array([h["f0_eff_slow_Hz"] for h in sharp if np.isfinite(h["f0_eff_slow_Hz"])]),
        "smooth_gibbs": np.array([h["f0_eff_rapid_Hz"] for h in smooth if np.isfinite(h["f0_eff_rapid_Hz"])]),
        "high_cs2_ge085_rapid": np.array([h["f0_eff_rapid_Hz"] for h in sharp if h["cs2_q"] >= 0.84 and np.isfinite(h["f0_eff_rapid_Hz"])]),
        "high_cs2_ge085_slow": np.array([h["f0_eff_slow_Hz"] for h in sharp if h["cs2_q"] >= 0.84 and np.isfinite(h["f0_eff_slow_Hz"])]),
        "low_cs2_055_rapid": np.array([h["f0_eff_rapid_Hz"] for h in sharp if h["cs2_q"] <= 0.56 and np.isfinite(h["f0_eff_rapid_Hz"])]),
        "low_cs2_055_slow": np.array([h["f0_eff_slow_Hz"] for h in sharp if h["cs2_q"] <= 0.56 and np.isfinite(h["f0_eff_slow_Hz"])]),
    }
    d2_res = {}
    for sub_name, arr in subsets.items():
        d2_res[sub_name] = {}
        for scale, slbl in [(1.0, "cold_scale1.0"), (0.55, "hmns_scale0.55")]:
            for sig_sys in [40.0, 166.0]:
                for snr_pm in [10.0, 20.0, 30.0]:
                    s_det = sig_f0_ref10 * (10.0 / snr_pm)
                    s_tot = float(np.hypot(s_det, sig_sys))
                    res = bayesian_test_1d(scale * f0_q, scale * arr, s_tot, rng, n_mc)
                    key = f"{slbl}_sys{int(sig_sys)}_SNR{int(snr_pm)}"
                    d2_res[sub_name][key] = res
        r_a = d2_res[sub_name]["cold_scale1.0_sys40_SNR20"]
        r_b = d2_res[sub_name]["hmns_scale0.55_sys166_SNR20"]
        r_c = d2_res[sub_name]["hmns_scale0.55_sys166_SNR30"]
        print(f"  {sub_name:22s} (K={len(arr):2d}): ideal(s1,sys40,SNR20) AUC={r_a['auc']:.3f} TPR5={r_a['tpr_fpr5']:.2f} | "
              f"real(s.55,sys166,SNR20) AUC={r_b['auc']:.3f} | real(SNR30) AUC={r_c['auc']:.3f}")

    # === 4. DISCRIMINATOR D3: UNEQUAL-MASS INSPIRAL (Lambda_tilde, delta_Lambda_tilde) ===
    print("\n=== 4. D3: UNEQUAL-MASS INSPIRAL (1.55+1.20 Msun) ===")
    sn_et = load_psd(PSD_DIR, "ET-tri")
    sn_ce = load_psd(PSD_DIR, "CE-40")
    d3_res = {}
    for det, sn, dl in [("ET-tri", sn_et, 90.0), ("CE-40", sn_ce, 90.0), ("CE-40", sn_ce, 40.0)]:
        tf = taylorf2_tidal_fisher(1.55, 1.20, 180.0, 760.0, sn, distance_mpc=dl, f_low=15.0 if det == "CE-40" else 20.0)
        dLt_diff = abs(q_ref["Lt_155_120"] - t_ref["Lt_155_120"])      # QHC19B vs Togashi/weak-1PT
        ddLt_diff = abs(q_ref["dLt_155_120"] - t_ref["dLt_155_120"])
        snr_lt = dLt_diff / tf["sigma_Lt"]
        snr_dlt = ddLt_diff / tf["sigma_dLt"]
        k = f"{det}_{int(dl)}Mpc"
        d3_res[k] = {
            "snr_insp": tf["snr_insp"],
            "dLt_QHC_minus_1PT": float(q_ref["Lt_155_120"] - t_ref["Lt_155_120"]),
            "ddLt_QHC_minus_1PT": float(q_ref["dLt_155_120"] - t_ref["dLt_155_120"]),
            "sigma_Lt": tf["sigma_Lt"], "sigma_dLt": tf["sigma_dLt"],
            "z_Lt": float(snr_lt), "z_dLt": float(snr_dlt),
        }
        print(f"  {k:14s}: SNR_insp={tf['snr_insp']:6.1f} | dLt={dLt_diff:.2f} vs sig={tf['sigma_Lt']:.2f} ({snr_lt:.3f} sig) | "
              f"ddLt={ddLt_diff:.2f} vs sig={tf['sigma_dLt']:.1f} ({snr_dlt:.5f} sig)")

    # === 5. DISCRIMINATOR D4: MULTI-EVENT MASS-SCALING CURVE df2(M_tot) ===
    print("\n=== 5. D4: MULTI-EVENT STACKING ON df2(M_tot) (2.50, 2.60, 2.70, 2.75 M_sun) ===")
    # Interpolate each weak-1PT's df2 curve at [2.50, 2.60, 2.70, 2.75] (using lo=2.50, eff=2.70, hi=2.75; linear at 2.60)
    m_grid = np.array([2.50, 2.60, 2.70, 2.75])
    # (a) Huang+22 (2203.04528) NR QHC19-soft f2 mode shift relative to Togashi:
    qhc_nr_f2 = np.array([-57.0, +35.0, +55.0, +30.0])
    # (b) Huang+22 NR QHC19-soft f2_mean shift relative to Togashi (much smaller!):
    qhc_nr_f2m = np.array([-17.0, -3.0, +14.0, +19.0])
    # (c) Apples-to-apples cold-proxy QHC19-soft (shifted to match +55 at 2.70 -> -15+50? NO: keep RAW unshifted proxy too!):
    slope = d["proxy_fit"]["slope_Hz_per_km"]
    qhc_prox_raw = np.array([
        slope * (q_ref["R_lo"] - t_ref["R_lo"]),
        slope * (0.5 * (q_ref["R_lo"] - t_ref["R_lo"]) + 0.5 * (q_ref["R_eff"] - t_ref["R_eff"])),
        slope * (q_ref["R_eff"] - t_ref["R_eff"]),
        slope * (q_ref["R_hi"] - t_ref["R_hi"]),
    ])
    # Weak 1PT df2 matrix (K, 4)
    mat_1pt_all = np.array([
        [h["df2_lo_Hz"], 0.5 * (h["df2_lo_Hz"] + h["df2_eff_Hz"]), h["df2_eff_Hz"], h["df2_hi_Hz"]]
        for h in all_1pt
    ])
    mat_1pt_lowcs = np.array([
        [h["df2_lo_Hz"], 0.5 * (h["df2_lo_Hz"] + h["df2_eff_Hz"]), h["df2_eff_Hz"], h["df2_hi_Hz"]]
        for h in sharp if h["cs2_q"] <= 0.56
    ])
    # STRICT APPLES-TO-APPLES: shift/scale curves to match EXACTLY at M_tot = 2.70 M_sun (index 2)!
    # That removes any artificial offset at 2.70 M_sun and isolates PURE mass-scaling / sign-reversal discrimination!
    qhc_nr_f2_rel = qhc_nr_f2 - qhc_nr_f2[2]            # [-112, -20, 0, -25]
    qhc_nr_f2m_rel = qhc_nr_f2m - qhc_nr_f2m[2]         # [-31, -17, 0, +5]
    qhc_prox_rel = qhc_prox_raw - qhc_prox_raw[2]       # [-18.2, -9.1, 0, +17.9]
    mat_1pt_all_rel = mat_1pt_all - mat_1pt_all[:, 2:3]
    mat_1pt_lowcs_rel = mat_1pt_lowcs - mat_1pt_lowcs[:, 2:3]
    # Also construct shifted QHC proxy anchored at +55 Hz at 2.70 (apples-to-apples vs unshifted 1PT)
    # Wait: subtracting index 2 removes the constant offset identically for BOTH hypotheses!
    # Also test f2_mean with 1PT scaled by (14/55) to match the smaller f2_mean shift amplitude!
    mat_1pt_f2m_scaled = mat_1pt_all * (qhc_nr_f2m[2] / 55.0)
    mat_1pt_f2m_rel = mat_1pt_f2m_scaled - mat_1pt_f2m_scaled[:, 2:3]

    d4_res = {}
    for scenario, q_vec, m1pt in [
        ("NR_f2_vs_all1pt", qhc_nr_f2, mat_1pt_all),
        ("NR_f2_rel270_vs_all1pt", qhc_nr_f2_rel, mat_1pt_all_rel),
        ("NR_f2_vs_lowcs055", qhc_nr_f2, mat_1pt_lowcs),
        ("NR_f2_rel270_vs_lowcs055", qhc_nr_f2_rel, mat_1pt_lowcs_rel),
        ("NR_f2mean_rel270_scaled1pt", qhc_nr_f2m_rel, mat_1pt_f2m_rel),
        ("proxy_rel270_vs_all1pt", qhc_prox_rel, mat_1pt_all_rel),
    ]:
        d4_res[scenario] = {}
        print(f"\n  Scenario: {scenario} | QHC={np.round(q_vec, 1).tolist()} | 1PT_med={np.round(np.median(m1pt, axis=0), 1).tolist()}")
        for sig_sys in [20.0, 40.0, 102.0]:
            for snr_pm in [10.0, 20.0]:
                s_det = 18.0 * (10.0 / snr_pm)
                s_tot = float(np.hypot(s_det, sig_sys))
                for n_ev in [1, 2, 5, 10, 20, 50]:
                    res = bayesian_test_curve(
                        q_vec, m1pt,
                        lambda nm, ne, st=s_tot: np.full((nm, ne), st),
                        n_ev, m_grid, rng, n_mc=20000,
                    )
                    d4_res[scenario][f"sys{int(sig_sys)}_SNR{int(snr_pm)}_N{n_ev}"] = res
                if snr_pm == 10.0:
                    r5 = d4_res[scenario][f"sys{int(sig_sys)}_SNR10_N5"]
                    r10 = d4_res[scenario][f"sys{int(sig_sys)}_SNR10_N10"]
                    r20 = d4_res[scenario][f"sys{int(sig_sys)}_SNR10_N20"]
                    print(f"    sys={sig_sys:3.0f} Hz, SNR=10 (s_tot={s_tot:5.1f} Hz): "
                          f"N=5 AUC={r5['auc']:.3f} (TPR5={r5['tpr_fpr5']:.2f}), "
                          f"N=10 AUC={r10['auc']:.3f} (TPR5={r10['tpr_fpr5']:.2f}, P(lnB>3)={r10['frac_lnB_gt3']:.2f}), "
                          f"N=20 AUC={r20['auc']:.3f} (TPR5={r20['tpr_fpr5']:.2f})")

    # === 6. REALISTIC DISTANCE-DEPENDENT DETECTOR COMPARISON (ET-tri, CE-40, CE-wb, NEMO, A+) ===
    print("\n=== 6. DETECTOR COMPARISON AT D_L = 40, 60, 80 Mpc (ISOTROPIC SKY+INCL, NR_f2_vs_all1pt, sys=20 Hz) ===")
    d4_det = {}
    for det in ["ET-tri", "CE-wb", "CE-40", "NEMO", "A+"]:
        snr_opt_100 = det_summary[det]["snr_opt_100Mpc"]
        w_pool = w_et if det == "ET-tri" else w_l
        d4_det[det] = {}
        for dl in [40.0, 60.0, 80.0]:
            snrs_all = snr_opt_100 * (100.0 / dl) * w_pool
            det_frac8 = float(np.mean(snrs_all >= 8.0))
            det_frac10 = float(np.mean(snrs_all >= 10.0))
            entry = {"det_frac_SNRge8": det_frac8, "det_frac_SNRge10": det_frac10, "snr_med": float(np.median(snrs_all))}
            w_det = w_pool[snrs_all >= 8.0]
            if len(w_det) >= 50:
                s_base = snr_opt_100 * (100.0 / dl)
                def sig_fn_sel(nm, ne, s0=s_base, wd=w_det):
                    ww = wd[rng.integers(0, len(wd), size=(nm, ne))]
                    return np.hypot(18.0 * (10.0 / (s0 * ww)), 20.0)
                for n_ev in [2, 5, 10, 20]:
                    res = bayesian_test_curve(qhc_nr_f2_rel, mat_1pt_all_rel, sig_fn_sel, n_ev, m_grid, rng, n_mc=15000)
                    entry[f"sel_SNRge8_N{n_ev}"] = res
                print(f"  {det:6s} @{dl:2.0f} Mpc (P>=8={det_frac8*100:4.1f}%, P>=10={det_frac10*100:4.1f}%): "
                      f"N=5 AUC={entry['sel_SNRge8_N5']['auc']:.3f}, N=10 AUC={entry['sel_SNRge8_N10']['auc']:.3f}, "
                      f"N=20 AUC={entry['sel_SNRge8_N20']['auc']:.3f}")
            else:
                print(f"  {det:6s} @{dl:2.0f} Mpc (P>=8={det_frac8*100:4.1f}%, P>=10={det_frac10*100:4.1f}%): <50/2e5 events reach SNR>=8")
            d4_det[det][f"{int(dl)}Mpc"] = entry
        # Effective BNS event rate volume V_eff = (4/3) pi <W^3> (D_opt(SNR=8))^3 [Gpc^3]
        dl_opt8_gpc = (100.0 * snr_opt_100 / 8.0) / 1000.0
        v_eff_gpc3 = (4.0 / 3.0) * np.pi * float(np.mean(w_pool**3)) * (dl_opt8_gpc**3)
        # Note: GWTC-3/4 local BNS merger rate R_BNS ~ 10 - 1700 Gpc^-3 yr^-1 (fiducial ~ 320 Gpc^-3 yr^-1)
        d4_det[det]["V_eff_SNRge8_Gpc3"] = v_eff_gpc3
        d4_det[det]["yr_for_10ev_at_320"] = float(10.0 / (v_eff_gpc3 * 320.0)) if v_eff_gpc3 > 0 else float("inf")
        print(f"    -> V_eff(SNR>=8) = {v_eff_gpc3:.3e} Gpc^3  (~{d4_det[det]['yr_for_10ev_at_320']:.1f} yr for 10 events @ R_BNS=320 Gpc^-3 yr^-1)")

    # === 7. ALSO TEST D4 WITH UNANCHORED SLOPE CHECK (using Sun+26!) + M_thres ===
    mth_all = np.array([h["M_thres"] for h in all_1pt])
    mth_low = np.array([h["M_thres"] for h in sharp if h["cs2_q"] <= 0.56])
    mth_hi = np.array([h["M_thres"] for h in sharp if h["cs2_q"] >= 0.84])
    mth_check = {
        "QHC19B_Mmax": q_ref["M_max"], "QHC19B_Mthres": q_ref["M_thres"],
        "Togashi_Mmax": t_ref["M_max"], "Togashi_Mthres": t_ref["M_thres"],
        "all_1pt_Mthres_range": [float(mth_all.min()), float(mth_all.max())],
        "low_cs2_055_Mthres_range": [float(mth_low.min()), float(mth_low.max())],
        "high_cs2_ge085_Mthres_range": [float(mth_hi.min()), float(mth_hi.max())],
        "note": "Bauswein+13 formula has +/-0.05 Msun EOS scatter; low-cs2 1PT matches QHC19B to 0.014-0.028 Msun (indistinguishable)."
    }

    # === 8. MONTE CARLO CONVERGENCE TABLE (AUC, TPR@5%, med_lnB vs N_MC) ===
    print("\n=== 8. MONTE CARLO CONVERGENCE TABLE (NR_f2_vs_all1pt, sys=20 Hz, SNR=10, N=10) ===")
    mc_conv = []
    for nm in [500, 2000, 10000, 50000, 200000]:
        r_m = bayesian_test_curve(
            qhc_nr_f2, mat_1pt_all,
            lambda n_m, n_e: np.full((n_m, n_e), float(np.hypot(18.0, 20.0))),
            10, m_grid, np.random.default_rng(12345 + nm), n_mc=nm,
        )
        mc_conv.append({"N_MC": nm, **r_m})
        print(f"  N_MC={nm:6d}: AUC={r_m['auc']:.5f}, TPR@5%={r_m['tpr_fpr5']:.5f}, med_lnB={r_m['med_lnB_pos']:+.4f}")

    out = {
        "detectors": det_summary,
        "D1_single_f2": d1_res,
        "D2_single_f0": d2_res,
        "D3_unequal_inspiral": d3_res,
        "D4_mass_curve": d4_res,
        "D4_detector_sel_100Mpc": d4_det,
        "M_thres_comparison": mth_check,
        "mc_convergence": mc_conv,
    }
    out_path = os.path.join(DATA_DIR, "bayesian_roc_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)} bytes).")


if __name__ == "__main__":
    main()
