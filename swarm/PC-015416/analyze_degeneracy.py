"""Core analysis for PC-015416:
Separating EOS and progenitor effects in failed-supernova neutrino signals.

Runs four linked analyses:
  A. Observable-only feature search (21 features, 210 pairs) across OConnor_2013
     (32 WH07 progenitors x {LS220, HShen}), testing known-d vs distance-free,
     Unosc/NMO/IMO, noiseless LOPO LDA accuracy & ROC-AUC, worst-case overlap,
     explicit audit of O'Connor & Ott (2013) Sec V.3 / Fig. 8, AND finite-counting-noise
     (Poisson + energy resolution) LOPO classification accuracy at 10 kpc compared
     against full time-energy template matching.
  B. Exact full binned time-energy Poisson profile-likelihood reach d_max
     marginalized over unknown progenitor, unknown distance (exact MLE profiling),
     and unknown mass ordering (NMO vs IMO), for SK/HK/JUNO/DUNE/IceCube and
     combined 4-detector network (HK+JUNO+DUNE+IceCube), plus MC validation.
  C. Separated code-update vs 1D-to-3D systematic control on s40WH07 / LS220:
     - 2013-to-2015 GR1D microphysics update: |OC13 s40 LS220 - OC15 s40 LS220|
     - 2015 1D GR1D vs 3D Prometheus-Vertex: max_dir |OC15 s40 LS220 - Walk19 s40 dir LS220|
     - Nakazato vs GR1D + metallicity: |OC13 s30 LS220 - Nakazato s30 z=0.004 LS220|
     Reported separately (and combined) against the 2013-suite median |Delta_EOS|.
  D. Multi-EOS & full-to-BH extension + 3D spiral-SASI/viewing-angle/smoothing:
     Nakazato_2013 (LS220/Shen/Togashi), Zha_2021 (15 hybrid quark EOS),
     Warren_2020 (a1.23 failed SFHo), Sukhbold_2015 (s27 LS220 vs SFHo),
     Walk_2019 (3D LS220, 3+2 sightlines), Fornax_2024 (3D SFHo, 12.25 & 14 Msun).
"""
from __future__ import annotations
import itertools
import json
import os
import time
import numpy as np
from scipy.ndimage import uniform_filter1d
from scipy.optimize import brentq
from scipy.special import erf
from scipy.stats import norm
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis, QuadraticDiscriminantAnalysis
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import LeaveOneOut
from sklearn.preprocessing import StandardScaler

from loaders import (
    load_oconnor2013, load_oconnor2015, load_nakazato2013_bh,
    load_zha2021, load_warren2020_failed, load_sukhbold2015,
    load_walk2019, load_fornax2024, NeutrinoModel,
)
from detectors import (
    compute_differential_rate, apply_energy_resolution, DETECTORS,
)

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
ORDERINGS = ("Unosc", "NMO", "IMO")
WIN_MAX = 0.45  # common post-bounce window [0, 0.45] s for OC13/OC15/Walk19/W20/SK15/Zha/Fornax


def trapz_win(t: np.ndarray, y: np.ndarray, t0: float, t1: float) -> float:
    if t1 <= t0 or t[-1] < t0 or t[0] > t1:
        return 0.0
    tg = np.linspace(max(t0, float(t[0])), min(t1, float(t[-1])), max(10, int((t1 - t0) / 0.001) + 1))
    yg = np.interp(tg, t, y)
    return float(np.trapezoid(yg, tg))


def wmean_win(t: np.ndarray, r: np.ndarray, e: np.ndarray, t0: float, t1: float) -> float:
    num = trapz_win(t, r * e, t0, t1)
    den = trapz_win(t, r, t0, t1)
    return float(num / den) if den > 1e-12 else 0.0


def smooth_model(m: NeutrinoModel, tau_s: float) -> NeutrinoModel:
    if tau_s <= 0.0:
        return m
    dt = float(np.median(np.diff(m.t)))
    win = max(1, int(round(tau_s / dt)))
    if win <= 1:
        return m
    L2 = {k: uniform_filter1d(v, size=win, mode="nearest") for k, v in m.L.items()}
    E2 = {k: uniform_filter1d(v, size=win, mode="nearest") for k, v in m.E.items()}
    A2 = {k: uniform_filter1d(v, size=win, mode="nearest") for k, v in m.alpha.items()}
    return NeutrinoModel(
        name=f"{m.name}_sm{int(tau_s*1e3)}ms", suite=m.suite, eos=m.eos,
        progenitor=m.progenitor, mass_msun=m.mass_msun, t=m.t,
        L=L2, E=E2, alpha=A2, xi_175=m.xi_175, reaches_bh=m.reaches_bh,
        t_bh=m.t_bh, dim=m.dim, transport=m.transport, sightline=m.sightline,
    )


def extract_features(m: NeutrinoModel, ordering: str, d_kpc: float = 10.0,
                     t_end: float = 0.45) -> dict:
    """Strictly observable-only features from detector rates & energy moments on [0, t_end]."""
    # Use HK (high-stat IBD, identical physics to SK scaled by 187/32),
    # JUNO (sharp 3%/sqrt(E) IBD), DUNE (nu_e Ar40), IceCube (no E, ~E_e^3 weight).
    sk = compute_differential_rate(m, "SK", ordering, d_kpc, n_e=400, e_max=200.0)
    ju = compute_differential_rate(m, "JUNO", ordering, d_kpc, n_e=400, e_max=200.0)
    du = compute_differential_rate(m, "DUNE", ordering, d_kpc, n_e=400, e_max=200.0)
    ic = compute_differential_rate(m, "IceCube", ordering, d_kpc, n_e=400, e_max=200.0)
    t = sk["t"]
    t_hi = min(t_end, float(t[-1]))
    t_lo = max(0.01, float(t[0]))  # start 10 ms to match Walk_2019 & Fornax_2024 uniformly

    # Windows scaled nicely when t_hi == 0.45
    n_ibd_400 = trapz_win(t, sk["R"], t_lo, min(0.40, t_hi))
    n_ibd_200 = trapz_win(t, sk["R"], t_lo, min(0.20, t_hi))
    n_ibd_050450 = trapz_win(t, sk["R"], 0.05, t_hi)
    n_ibd_100450 = trapz_win(t, sk["R"], 0.10, t_hi)
    n_ibd_250450 = trapz_win(t, sk["R"], 0.25, t_hi)
    n_ibd_300400 = trapz_win(t, sk["R"], 0.30, min(0.40, t_hi))
    n_ibd_100200 = trapz_win(t, sk["R"], 0.10, 0.20)
    n_ibd_350450 = trapz_win(t, sk["R"], 0.35, t_hi)
    n_dune_400 = trapz_win(t, du["R"], t_lo, min(0.40, t_hi))
    n_dune_100450 = trapz_win(t, du["R"], 0.10, t_hi)
    n_dune_050450 = trapz_win(t, du["R"], 0.05, t_hi)
    n_dune_0003 = trapz_win(t, du["R"], t_lo, 0.03)
    n_ic_400 = trapz_win(t, ic["R"], t_lo, min(0.40, t_hi))
    n_ic_100450 = trapz_win(t, ic["R"], 0.10, t_hi)
    n_ju_100450 = trapz_win(t, ju["R"], 0.10, t_hi)

    mk_pk = (t >= 0.05) & (t <= t_hi)
    L_ibd_pk = float(np.max(sk["R"][mk_pk])) if np.any(mk_pk) else 0.0

    # Mean detected energies (true; resolution smearing folded in Analysis B)
    e_ibd_100 = wmean_win(t, ju["R"], ju["E_mean"], 0.08, 0.12)
    e_ibd_200 = wmean_win(t, ju["R"], ju["E_mean"], 0.18, 0.22)
    e_ibd_400 = wmean_win(t, ju["R"], ju["E_mean"], 0.35, t_hi)
    e_ibd_100200 = wmean_win(t, ju["R"], ju["E_mean"], 0.10, 0.20)
    e_ibd_300400 = wmean_win(t, ju["R"], ju["E_mean"], 0.30, min(0.40, t_hi))
    e_ibd_all = wmean_win(t, ju["R"], ju["E_mean"], 0.05, t_hi)
    e_ibd_late_early = e_ibd_400 / max(e_ibd_100200, 1e-6)

    # Energy slope on [0.10, t_hi]
    tg = np.linspace(0.10, t_hi, 36)
    eg = np.interp(tg, t, ju["E_mean"])
    dE_dt = float(np.polyfit(tg, eg, 1)[0])

    # True pooled spectral width / mean on the single window [0.10, t_hi] (includes Var(<E>(t)))
    e_100_mean = wmean_win(t, ju["R"], ju["E_mean"], 0.10, t_hi)
    e_100_e2 = wmean_win(t, ju["R"], ju["E_std"] ** 2 + ju["E_mean"] ** 2, 0.10, t_hi)
    e_100_std = np.sqrt(max(e_100_e2 - e_100_mean ** 2, 0.0))
    e_std_over_mean = e_100_std / max(e_100_mean, 1e-6)

    # DUNE energies
    e_dune_all = wmean_win(t, du["R"], du["E_mean"], 0.05, t_hi)
    e_dune_late = wmean_win(t, du["R"], du["E_mean"], 0.15, t_hi)
    e_ibd_150 = wmean_win(t, ju["R"], ju["E_mean"], 0.15, t_hi)
    e_dune_over_ibd = e_dune_late / max(e_ibd_150, 1e-6)

    # Multi-detector ratios (100% distance-independent!)
    n_dune_over_ibd = n_dune_100450 / max(n_ibd_100450, 1e-6)
    n_ic_over_ibd = n_ic_100450 / max(n_ibd_100450, 1e-6)  # ~ <E_e^3>/<E_e^2>

    # Stefan-Boltzmann observable PNS radius proxy (needs d)
    r_eff_400 = np.sqrt(max(n_ibd_300400, 0.0)) / max(e_ibd_300400 ** 2, 1e-6)

    # Trajectory slope d ln E / d ln R (distance-independent!)
    r_rat = max(n_ibd_350450, 1e-6) / max(n_ibd_100200, 1e-6)
    dlnE_dlnR = np.log(max(e_ibd_late_early, 1e-6)) / np.log(r_rat) if abs(np.log(r_rat)) > 0.05 else 0.0

    # Light-curve timing t50 on [t_lo, t_hi]
    tg2 = np.linspace(t_lo, t_hi, 200)
    rg2 = np.interp(tg2, t, sk["R"])
    cdf = np.cumsum(rg2)
    cdf /= max(cdf[-1], 1e-30)
    t50 = float(np.interp(0.5, cdf, tg2))

    return {
        # Distance-dependent (6)
        "N_IBD_400": n_ibd_400,
        "N_IBD_200": n_ibd_200,
        "L_IBD_pk": L_ibd_pk,
        "N_DUNE_400": n_dune_400,
        "N_IC_400": n_ic_400,
        "R_eff_400": r_eff_400,
        # Distance-free (15)
        "E_IBD_100": e_ibd_100,
        "E_IBD_200": e_ibd_200,
        "E_IBD_400": e_ibd_400,
        "E_IBD_all": e_ibd_all,
        "dE_dt_IBD": dE_dt,
        "E_ratio_late_early": e_ibd_late_early,
        "E_std_over_mean": e_std_over_mean,
        "E_DUNE_all": e_dune_all,
        "E_DUNE_over_IBD": e_dune_over_ibd,
        "N_DUNE_over_IBD": n_dune_over_ibd,
        "N_IC_over_IBD": n_ic_over_ibd,
        "f_late_IBD": n_ibd_250450 / max(n_ibd_050450, 1e-6),
        "dlnE_dlnR_IBD": float(np.clip(dlnE_dlnR, -10.0, 10.0)),
        "w_burst_DUNE": n_dune_0003 / max(n_dune_050450, 1e-6),
        "t50_IBD": t50,
    }


DIST_DEP_FEATS = {"N_IBD_400", "N_IBD_200", "L_IBD_pk", "N_DUNE_400", "N_IC_400", "R_eff_400"}


def eval_feature_separability(X_ls: np.ndarray, X_hs: np.ndarray) -> dict:
    """Evaluate 1D or 2D separability between LS220 (n=32) and HShen (n=32) using
    Leave-One-Progenitor-Out (LOPO) LDA (drops BOTH EOS realizations of held-out progenitor!).
    """
    n = X_ls.shape[0]
    X = np.vstack([X_ls, X_hs])
    y = np.array([1] * n + [0] * n)
    scores = np.zeros(2 * n)
    preds = np.zeros(2 * n, dtype=int)
    for p in range(n):
        idx_te = [p, n + p]
        idx_tr = [i for i in range(2 * n) if i not in idx_te]
        sc = StandardScaler().fit(X[idx_tr])
        Xtr = sc.transform(X[idx_tr])
        Xte = sc.transform(X[idx_te])
        clf = LinearDiscriminantAnalysis().fit(Xtr, y[idx_tr])
        scores[idx_te] = clf.decision_function(Xte)
        preds[idx_te] = clf.predict(Xte)
    acc = float(np.mean(preds == y))
    auc = float(roc_auc_score(y, scores))
    # Mahalanobis distance between class means using pooled covariance
    mu1, mu0 = X_ls.mean(axis=0), X_hs.mean(axis=0)
    cov = 0.5 * (np.cov(X_ls.T) + np.cov(X_hs.T))
    if X_ls.shape[1] == 1:
        dm = float(abs(mu1[0] - mu0[0]) / np.sqrt(max(float(cov), 1e-30)))
    else:
        cov_reg = cov + 1e-12 * np.trace(cov) * np.eye(X_ls.shape[1])
        diff = mu1 - mu0
        dm = float(np.sqrt(diff @ np.linalg.solve(cov_reg, diff)))
    # Overlap fraction (for 1D)
    ov = None
    if X_ls.shape[1] == 1:
        a, b = X_ls[:, 0], X_hs[:, 0]
        lo = max(a.min(), b.min())
        hi = min(a.max(), b.max())
        if hi <= lo:
            ov = 0.0
        else:
            ov = float(0.5 * (np.mean((a >= lo) & (a <= hi)) + np.mean((b >= lo) & (b <= hi))))
    return {"lopo_acc": acc, "lopo_auc": auc, "mahalanobis": dm, "overlap_1d": ov}


def run_analysis_a(oc_ls, oc_hs):
    print("\n=== ANALYSIS A: Feature & Pair Separability (OConnor_2013 32x2) ===")
    feat_names = list(extract_features(oc_ls[0], "Unosc").keys())
    results = {}
    all_feats = {}
    for ord_name in ORDERINGS:
        F_ls = [extract_features(m, ord_name) for m in oc_ls]
        F_hs = [extract_features(m, ord_name) for m in oc_hs]
        all_feats[ord_name] = {"LS220": F_ls, "HShen": F_hs}
        single = []
        for fn in feat_names:
            xls = np.array([[d[fn]] for d in F_ls])
            xhs = np.array([[d[fn]] for d in F_hs])
            sep = eval_feature_separability(xls, xhs)
            med_shift = float(np.median(xls[:, 0] - xhs[:, 0]))
            med_val = float(np.median(0.5 * (xls[:, 0] + xhs[:, 0])))
            iqr = float(np.percentile(np.concatenate([xls[:, 0], xhs[:, 0]]), 75)
                        - np.percentile(np.concatenate([xls[:, 0], xhs[:, 0]]), 25))
            single.append({
                "feature": fn,
                "dist_dep": fn in DIST_DEP_FEATS,
                "med_ls": float(np.median(xls)),
                "med_hs": float(np.median(xhs)),
                "med_diff": med_shift,
                "rel_diff": med_shift / max(abs(med_val), 1e-30),
                "diff_over_iqr": abs(med_shift) / max(iqr, 1e-30),
                **sep,
            })
        single.sort(key=lambda r: (r["mahalanobis"], r["lopo_auc"]), reverse=True)

        pairs = []
        for f1, f2 in itertools.combinations(feat_names, 2):
            xls = np.array([[d[f1], d[f2]] for d in F_ls])
            xhs = np.array([[d[f1], d[f2]] for d in F_hs])
            sep = eval_feature_separability(xls, xhs)
            pairs.append({
                "f1": f1, "f2": f2,
                "dist_free": (f1 not in DIST_DEP_FEATS) and (f2 not in DIST_DEP_FEATS),
                **sep,
            })
        pairs.sort(key=lambda r: (r["lopo_acc"], r["mahalanobis"]), reverse=True)
        # Specifically track O'Connor & Ott (2013) Sec V.3 / Fig. 8 pairs
        oo13_pairs = [
            p for p in pairs
            if {p["f1"], p["f2"]} in ({"E_IBD_400", "N_IBD_400"}, {"E_IBD_200", "N_IBD_200"})
        ]
        results[ord_name] = {
            "single": single,
            "top_pairs_all": pairs[:12],
            "top_pairs_dist_free": [p for p in pairs if p["dist_free"]][:12],
            "oo13_fig8_audit": oo13_pairs,
        }
        print(f"\n[{ord_name}] Top 6 single features (by Mahalanobis D_M):")
        for r in single[:6]:
            tag = "d" if r["dist_dep"] else "FREE"
            print(f"  {r['feature']:20s} [{tag:4s}] D_M={r['mahalanobis']:5.2f} acc={r['lopo_acc']:.3f} auc={r['lopo_auc']:.3f} ov={r['overlap_1d']:.2f} med(LS/HS)={r['med_ls']:.3g}/{r['med_hs']:.3g}")
        print(f"[{ord_name}] Top 5 DISTANCE-FREE pairs:")
        for p in [x for x in pairs if x["dist_free"]][:5]:
            print(f"  ({p['f1']}, {p['f2']}): D_M={p['mahalanobis']:5.2f} acc={p['lopo_acc']:.3f} auc={p['lopo_auc']:.3f}")
        print(f"[{ord_name}] Top 3 ALL pairs (incl. known-d):")
        for p in pairs[:3]:
            print(f"  ({p['f1']}, {p['f2']}): D_M={p['mahalanobis']:5.2f} acc={p['lopo_acc']:.3f} auc={p['lopo_auc']:.3f}")
        print(f"[{ord_name}] O'Connor & Ott (2013) Fig. 8 audit:")
        for p in oo13_pairs:
            print(f"  ({p['f1']}, {p['f2']}): D_M={p['mahalanobis']:5.2f} acc={p['lopo_acc']:.3f} auc={p['lopo_auc']:.3f}")
    return results, all_feats


def run_noisy_lopo_10kpc(oc_ls, oc_hs, d_kpc: float = 10.0, n_mc_1d: int = 2000, n_mc_pair: int = 1000):
    """Evaluate finite-counting-noise (Poisson + energy-resolution) LOPO classification
    accuracy at d_kpc across all 32 progenitors x {LS220, HShen} in NMO and IMO,
    comparing single summary features, top 2D pairs (noiseless-trained and noise-aware
    LDA), and full binned time-energy Poisson profile-likelihood template matching
    (both in-bank and LOPO-bank).
    """
    print(f"\n=== ANALYSIS A-NOISY: Finite-Counting-Noise LOPO Accuracy at {d_kpc:.0f} kpc ===")
    e_obs_edges = np.linspace(0.5, 130.5, 261)  # 0.5 MeV bins; exact CDF-integrated resolution
    e_obs_c = 0.5 * (e_obs_edges[:-1] + e_obs_edges[1:])

    ibd_windows = {
        "100": (0.08, 0.12),
        "200": (0.18, 0.22),
        "400": (0.35, 0.45),
        "all": (0.05, 0.45),
        "010_350": (0.01, 0.35),
        "350_400": (0.35, 0.40),
        "400_450": (0.40, 0.45),
        "100_450": (0.10, 0.45),
    }
    dune_windows = {"burst": (0.01, 0.03), "post": (0.05, 0.45)}
    ic_windows = {"100_450": (0.10, 0.45)}

    def precompute_windows(models, det_name, ordering, windows):
        det = DETECTORS[det_name]
        out = {wn: [] for wn in windows}
        for m in models:
            res = compute_differential_rate(m, det_name, ordering, d_kpc, n_e=400, e_max=200.0)
            t = res["t"]
            if det.has_energy:
                E_det = res["E_det"]
                widths = np.gradient(E_det)
                sig = np.maximum(det.e_res_a * np.sqrt(np.maximum(E_det, 0.5)) + det.e_res_b * np.maximum(E_det, 0.5), 0.01)
                K = 0.5 * (
                    erf((e_obs_edges[1:, None] - E_det[None, :]) / (np.sqrt(2.0) * sig[None, :]))
                    - erf((e_obs_edges[:-1, None] - E_det[None, :]) / (np.sqrt(2.0) * sig[None, :]))
                )
                r_obs = ((res["dRdE"] * widths[None, :]) @ K.T) * (e_obs_c >= det.e_pos_thresh)[None, :]
            for wn, (t0w, t1w) in windows.items():
                if det.has_energy:
                    ts = np.concatenate([[t0w], t[(t > t0w) & (t < t1w)], [t1w]])
                    idx = np.clip(np.searchsorted(t, ts), 1, len(t) - 1)
                    w = ((ts - t[idx - 1]) / np.maximum(t[idx] - t[idx - 1], 1e-30))[:, None]
                    y = r_obs[idx - 1] * (1.0 - w) + r_obs[idx] * w
                    out[wn].append(np.maximum(np.trapezoid(y, ts, axis=0), 0.0))
                else:
                    out[wn].append(trapz_win(t, res["R"], t0w, t1w))
        return out

    # Template-matching binning (same as Analysis B)
    t_edges = np.linspace(0.01, 0.45, 19)
    det_e = {
        "SK": np.linspace(3.0, 99.0, 33),
        "HK": np.linspace(3.0, 99.0, 33),
        "JUNO": np.linspace(1.5, 99.5, 50),
        "DUNE": np.linspace(5.0, 101.0, 33),
    }

    def fast_template_mc(T_ls, T_hs, n_mc=1000, seed=99):
        """Exact vectorized zero-bkg Poisson profile-likelihood MC (free scale s = sum(k)/sum(mu))."""
        rng = np.random.default_rng(seed)
        M_ls = np.maximum(T_ls, 1e-30)
        M_hs = np.maximum(T_hs, 1e-30)
        logP_ls = np.log(M_ls / M_ls.sum(axis=1, keepdims=True))
        logP_hs = np.log(M_hs / M_hs.sum(axis=1, keepdims=True))
        out_modes = {}
        for mode, lopo in (("in_bank", False), ("lopo_bank", True)):
            accs, p3s = [], []
            for p in range(32):
                idx_b = [q for q in range(32) if (not lopo or q != p)]
                for is_ls in (True, False):
                    mu = M_ls[p] if is_ls else M_hs[p]
                    k = rng.poisson(mu[None, :], size=(n_mc, mu.shape[0]))
                    ll_ls = np.max(k @ logP_ls[idx_b].T, axis=1)
                    ll_hs = np.max(k @ logP_hs[idx_b].T, axis=1)
                    dc = 2.0 * (ll_ls - ll_hs) if is_ls else 2.0 * (ll_hs - ll_ls)
                    accs.append(float(np.mean(dc > 0.0)))
                    p3s.append(float(np.mean(dc >= 9.0)))
            out_modes[mode] = {
                "acc_mean": round(float(np.mean(accs)), 4),
                "acc_median": round(float(np.median(accs)), 4),
                "acc_min": round(float(np.min(accs)), 4),
                "p_dc_ge_9": round(float(np.mean(p3s)), 4),
            }
        return out_modes

    noisy_report = {}
    for ord_name in ("NMO", "IMO"):
        print(f"\n[{ord_name} @ {d_kpc:.0f} kpc]")
        ic_ls = np.array(precompute_windows(oc_ls, "IceCube", ord_name, ic_windows)["100_450"])
        ic_hs = np.array(precompute_windows(oc_hs, "IceCube", ord_name, ic_windows)["100_450"])
        du_ls = precompute_windows(oc_ls, "DUNE", ord_name, dune_windows)
        du_hs = precompute_windows(oc_hs, "DUNE", ord_name, dune_windows)
        du_b_ls = np.array([h.sum() for h in du_ls["burst"]])
        du_b_hs = np.array([h.sum() for h in du_hs["burst"]])
        du_p_ls = np.array([h.sum() for h in du_ls["post"]])
        du_p_hs = np.array([h.sum() for h in du_hs["post"]])
        bkg_ic = DETECTORS["IceCube"].r_bkg * (0.45 - 0.10)

        ord_out = {"single_features": {}, "pairs": {}, "template_matching_free_d": {}}

        # Precompute SK, JUNO, HK windows once per ordering; SK(22.5 kt) is an exact 22.5/32 scale of SK(32 kt)
        base_ibd = {}
        for dn in ("SK", "JUNO", "HK"):
            base_ibd[dn] = (
                precompute_windows(oc_ls, dn, ord_name, ibd_windows),
                precompute_windows(oc_hs, dn, ord_name, ibd_windows),
            )

        det_configs = [
            ("SK_32kt", "SK", 1.0),
            ("SK_22.5kt", "SK", 22.5 / 32.0),
            ("JUNO", "JUNO", 1.0),
            ("HK", "HK", 1.0),
        ]

        # 1. Single-feature noisy LOPO accuracy (n_mc_1d draws)
        ord_idx = 0 if ord_name == "NMO" else 1
        for det_idx, (dlabel, dn, mass_scale) in enumerate(det_configs):
            ib_ls_raw, ib_hs_raw = base_ibd[dn]
            ib_ls = {w: [h * mass_scale for h in hs] for w, hs in ib_ls_raw.items()}
            ib_hs = {w: [h * mass_scale for h in hs] for w, hs in ib_hs_raw.items()}
            # Reconstruct 0.01-0.40 s from disjoint 010_350 + 350_400
            n040_ls = np.array([(a + b).sum() for a, b in zip(ib_ls["010_350"], ib_ls["350_400"])])
            n040_hs = np.array([(a + b).sum() for a, b in zip(ib_hs["010_350"], ib_hs["350_400"])])

            def exp_E(hlist):
                return np.array([np.sum(h * e_obs_c) / np.sum(h) for h in hlist])
            def exp_N(hlist):
                return np.array([np.sum(h) for h in hlist])

            F_exp_ls = {
                "E_IBD_100": exp_E(ib_ls["100"]),
                "E_IBD_200": exp_E(ib_ls["200"]),
                "E_IBD_400": exp_E(ib_ls["400"]),
                "E_IBD_all": exp_E(ib_ls["all"]),
                "N_IBD_400": n040_ls,
                "N_IC_over_IBD": ic_ls / exp_N(ib_ls["100_450"]),
                "w_burst_DUNE": du_b_ls / du_p_ls,
            }
            F_exp_hs = {
                "E_IBD_100": exp_E(ib_hs["100"]),
                "E_IBD_200": exp_E(ib_hs["200"]),
                "E_IBD_400": exp_E(ib_hs["400"]),
                "E_IBD_all": exp_E(ib_hs["all"]),
                "N_IBD_400": n040_hs,
                "N_IC_over_IBD": ic_hs / exp_N(ib_hs["100_450"]),
                "w_burst_DUNE": du_b_hs / du_p_hs,
            }

            rng = np.random.default_rng(202601 + 100 * ord_idx + det_idx)

            def sample_feature_vec(feat_list, p, is_ls, n_mc):
                ib = ib_ls if is_ls else ib_hs
                ic_m = ic_ls[p] if is_ls else ic_hs[p]
                db_m = du_b_ls[p] if is_ls else du_b_hs[p]
                dp_m = du_p_ls[p] if is_ls else du_p_hs[p]
                need_split = ("N_IBD_400" in feat_list) and ("E_IBD_400" in feat_list)
                if need_split:
                    k1 = rng.poisson(ib["010_350"][p][None, :], size=(n_mc, len(e_obs_c)))
                    k2 = rng.poisson(ib["350_400"][p][None, :], size=(n_mc, len(e_obs_c)))
                    k3 = rng.poisson(ib["400_450"][p][None, :], size=(n_mc, len(e_obs_c)))
                    k_040 = k1 + k2
                    k_350450 = k2 + k3
                cols = []
                for f in feat_list:
                    if f == "E_IBD_100":
                        k = rng.poisson(ib["100"][p][None, :], size=(n_mc, len(e_obs_c)))
                        cols.append((k @ e_obs_c) / np.maximum(k.sum(axis=1), 1))
                    elif f == "E_IBD_200":
                        k = rng.poisson(ib["200"][p][None, :], size=(n_mc, len(e_obs_c)))
                        cols.append((k @ e_obs_c) / np.maximum(k.sum(axis=1), 1))
                    elif f == "E_IBD_400":
                        k = k_350450 if need_split else rng.poisson(ib["400"][p][None, :], size=(n_mc, len(e_obs_c)))
                        cols.append((k @ e_obs_c) / np.maximum(k.sum(axis=1), 1))
                    elif f == "E_IBD_all":
                        k = rng.poisson(ib["all"][p][None, :], size=(n_mc, len(e_obs_c)))
                        cols.append((k @ e_obs_c) / np.maximum(k.sum(axis=1), 1))
                    elif f == "N_IBD_400":
                        cols.append(k_040.sum(axis=1).astype(float))
                    elif f == "N_IC_over_IBD":
                        k_ic = rng.poisson(ic_m + bkg_ic, size=n_mc) - bkg_ic
                        k_ib = rng.poisson(ib["100_450"][p].sum(), size=n_mc)
                        cols.append(k_ic / np.maximum(k_ib, 1))
                    elif f == "w_burst_DUNE":
                        k_b = rng.poisson(db_m, size=n_mc)
                        k_p = rng.poisson(dp_m, size=n_mc)
                        cols.append(k_b / np.maximum(k_p, 1))
                return np.column_stack(cols)

            def eval_lopo_mc(feat_list, n_mc, also_noise_aware=False):
                X_ls = np.column_stack([F_exp_ls[f] for f in feat_list])
                X_hs = np.column_stack([F_exp_hs[f] for f in feat_list])
                X_all = np.vstack([X_ls, X_hs])
                y_all = np.array([1] * 32 + [0] * 32)
                nl_corr = 0
                mc_accs, mc_sigs = [], []
                na_accs = []
                if also_noise_aware:
                    n_tr = 200
                    tr_ls = [sample_feature_vec(feat_list, p, True, n_tr) for p in range(32)]
                    tr_hs = [sample_feature_vec(feat_list, p, False, n_tr) for p in range(32)]
                for p in range(32):
                    idx_te = [p, 32 + p]
                    idx_tr = [i for i in range(64) if i not in idx_te]
                    sc = StandardScaler().fit(X_all[idx_tr])
                    clf = LinearDiscriminantAnalysis().fit(sc.transform(X_all[idx_tr]), y_all[idx_tr])
                    nl_corr += int(np.sum(clf.predict(sc.transform(X_all[idx_te])) == y_all[idx_te]))
                    x_te_ls = sample_feature_vec(feat_list, p, True, n_mc)
                    x_te_hs = sample_feature_vec(feat_list, p, False, n_mc)
                    acc_p = 0.5 * (
                        float(np.mean(clf.predict(sc.transform(x_te_ls)) == 1)) +
                        float(np.mean(clf.predict(sc.transform(x_te_hs)) == 0))
                    )
                    mc_accs.append(acc_p)
                    if len(feat_list) == 1:
                        mc_sigs.append(0.5 * (float(np.std(x_te_ls[:, 0])) + float(np.std(x_te_hs[:, 0]))))
                    if also_noise_aware:
                        X_tr_na = np.vstack([tr_ls[q] for q in range(32) if q != p] + [tr_hs[q] for q in range(32) if q != p])
                        y_tr_na = np.array([1] * (31 * n_tr) + [0] * (31 * n_tr))
                        sc2 = StandardScaler().fit(X_tr_na)
                        clf2 = LinearDiscriminantAnalysis().fit(sc2.transform(X_tr_na), y_tr_na)
                        na_p = 0.5 * (
                            float(np.mean(clf2.predict(sc2.transform(x_te_ls)) == 1)) +
                            float(np.mean(clf2.predict(sc2.transform(x_te_hs)) == 0))
                        )
                        na_accs.append(na_p)
                res_d = {
                    "noiseless_lopo": round(nl_corr / 64.0, 4),
                    "noisy_lopo_mean": round(float(np.mean(mc_accs)), 4),
                    "noisy_lopo_median": round(float(np.median(mc_accs)), 4),
                    "noisy_lopo_min": round(float(np.min(mc_accs)), 4),
                    "noisy_lopo_max": round(float(np.max(mc_accs)), 4),
                }
                if len(feat_list) == 1:
                    res_d["med_sigma_10kpc"] = round(float(np.median(mc_sigs)), 4)
                    res_d["med_dEOS_obs"] = round(float(np.median(F_exp_ls[feat_list[0]] - F_exp_hs[feat_list[0]])), 4)
                if also_noise_aware:
                    res_d["noise_aware_lopo_mean"] = round(float(np.mean(na_accs)), 4)
                    res_d["noise_aware_lopo_median"] = round(float(np.median(na_accs)), 4)
                return res_d

            ord_out["single_features"][dlabel] = {}
            s_feats = ["E_IBD_100"] if dlabel == "SK_22.5kt" else ["E_IBD_100", "E_IBD_200", "E_IBD_400", "E_IBD_all", "N_IC_over_IBD"]
            for fn in s_feats:
                nmc = n_mc_1d if fn == "E_IBD_100" else n_mc_pair
                r1 = eval_lopo_mc([fn], nmc, also_noise_aware=False)
                if fn == "E_IBD_100":
                    r1["med_N_10kpc_LS220"] = round(float(np.median(exp_N(ib_ls["100"]))), 1)
                ord_out["single_features"][dlabel][fn] = r1
                print(f"  1D {dlabel:9s} | {fn:15s} | noiseless={r1['noiseless_lopo']:.3f} | noisy_mean={r1['noisy_lopo_mean']:.3f} (med={r1['noisy_lopo_median']:.3f}, range=[{r1['noisy_lopo_min']:.3f},{r1['noisy_lopo_max']:.3f}])")

            if dlabel != "SK_22.5kt":
                ord_out["pairs"][dlabel] = {}
                for f1, f2 in (
                    ("N_IC_over_IBD", "w_burst_DUNE"),
                    ("N_IC_over_IBD", "E_IBD_all"),
                    ("E_IBD_100", "E_IBD_200"),
                    ("N_IBD_400", "E_IBD_400"),
                ):
                    r2 = eval_lopo_mc([f1, f2], n_mc_pair, also_noise_aware=True)
                    ord_out["pairs"][dlabel][f"{f1}+{f2}"] = r2
                    print(f"  2D {dlabel:9s} | ({f1}, {f2}): noiseless={r2['noiseless_lopo']:.3f} | noisy={r2['noisy_lopo_mean']:.3f} | noise_aware={r2['noise_aware_lopo_mean']:.3f}")

        # Analytic Gaussian distance curve for E_IBD_100 across d = 2, 5, 10, 20 kpc (verified against 10 kpc MC)
        dist_curve = {}
        for dlabel, dn, mass_scale in det_configs:
            ib_ls_raw, ib_hs_raw = base_ibd[dn]
            hls = [h * mass_scale for h in ib_ls_raw["100"]]
            hhs = [h * mass_scale for h in ib_hs_raw["100"]]
            mls = np.array([(h @ e_obs_c) / h.sum() for h in hls])
            mhs = np.array([(h @ e_obs_c) / h.sum() for h in hhs])
            vls10 = np.array([(h @ ((e_obs_c - m) ** 2)) / (h.sum() ** 2) for h, m in zip(hls, mls)])
            vhs10 = np.array([(h @ ((e_obs_c - m) ** 2)) / (h.sum() ** 2) for h, m in zip(hhs, mhs)])
            drow = {}
            for d_test in (2.0, 5.0, 10.0, 20.0):
                sc = (d_test / d_kpc) ** 2
                sls = np.sqrt(vls10 * sc); shs = np.sqrt(vhs10 * sc)
                accs = []
                for p in range(32):
                    tr = [q for q in range(32) if q != p]
                    thr = 0.5 * (np.mean(mls[tr]) + np.mean(mhs[tr]))
                    accs.append(0.5 * (float(1.0 - norm.cdf((thr - mls[p]) / sls[p])) + float(norm.cdf((thr - mhs[p]) / shs[p]))))
                drow[f"{d_test:.0f}kpc"] = round(float(np.mean(accs)), 4)
            dist_curve[dlabel] = drow
            print(f"  DistCurve E_IBD_100 {dlabel:9s}: " + "  ".join(f"{k}={v:.3f}" for k, v in drow.items()))
        ord_out["e_ibd_100_distance_curve"] = dist_curve

        # DUNE w_burst_DUNE standalone
        ord_out["single_features"]["DUNE"] = {}
        X_du = np.concatenate([du_b_ls / du_p_ls, du_b_hs / du_p_hs])[:, None]
        y_du = np.array([1] * 32 + [0] * 32)
        rng_du = np.random.default_rng(777 if ord_name == "NMO" else 778)
        nl_du, mc_du = 0, []
        for p in range(32):
            idx_te = [p, 32 + p]
            idx_tr = [i for i in range(64) if i not in idx_te]
            clf = LinearDiscriminantAnalysis().fit(X_du[idx_tr], y_du[idx_tr])
            nl_du += int(np.sum(clf.predict(X_du[idx_te]) == y_du[idx_te]))
            w_ls = rng_du.poisson(du_b_ls[p], size=n_mc_pair) / np.maximum(rng_du.poisson(du_p_ls[p], size=n_mc_pair), 1)
            w_hs = rng_du.poisson(du_b_hs[p], size=n_mc_pair) / np.maximum(rng_du.poisson(du_p_hs[p], size=n_mc_pair), 1)
            mc_du.append(0.5 * (float(np.mean(clf.predict(w_ls[:, None]) == 1)) + float(np.mean(clf.predict(w_hs[:, None]) == 0))))
        ord_out["single_features"]["DUNE"]["w_burst_DUNE"] = {
            "noiseless_lopo": round(nl_du / 64.0, 4),
            "noisy_lopo_mean": round(float(np.mean(mc_du)), 4),
            "noisy_lopo_median": round(float(np.median(mc_du)), 4),
            "noisy_lopo_min": round(float(np.min(mc_du)), 4),
            "noisy_lopo_max": round(float(np.max(mc_du)), 4),
        }
        print(f"  1D {'DUNE':9s} | {'w_burst_DUNE':15s} | noiseless={nl_du/64:.3f} | noisy_mean={np.mean(mc_du):.3f}")

        # 2. Full binned time-energy template-matching MC at 10 kpc (free d, all 32x2 models)
        for tm_idx, (dlabel, dn, mass_scale) in enumerate(det_configs + [("DUNE", "DUNE", 1.0)]):
            T_ls = np.array([_build_template(m, dn, ord_name, d_kpc, t_edges, det_e[dn], "time_energy") * mass_scale for m in oc_ls])
            T_hs = np.array([_build_template(m, dn, ord_name, d_kpc, t_edges, det_e[dn], "time_energy") * mass_scale for m in oc_hs])
            tm = fast_template_mc(T_ls, T_hs, n_mc=n_mc_pair, seed=9900 + 100 * ord_idx + tm_idx)
            ord_out["template_matching_free_d"][dlabel] = tm
            print(f"  TM {dlabel:9s} | in-bank={tm['in_bank']['acc_mean']:.4f} (P>=3s={tm['in_bank']['p_dc_ge_9']:.3f}) | LOPO-bank={tm['lopo_bank']['acc_mean']:.4f} (med={tm['lopo_bank']['acc_median']:.4f})")

        noisy_report[ord_name] = ord_out
    return noisy_report


def _build_template(m: NeutrinoModel, det_name: str, ordering: str, d_kpc: float,
                    t_edges: np.ndarray, e_edges: np.ndarray, mode: str = "time_energy",
                    icecube_raw: bool = False) -> np.ndarray:
    """Build expected Poisson counts array mu for one (model, detector, ordering, d_kpc).
    mode in {'time_energy', 'time_only', 'energy_only'}.
    For IceCube, icecube_raw=True returns pre-deadtime, pre-efficiency counts so exact
    deadtime can be applied at each distance d_kpc.
    """
    det = DETECTORS[det_name]
    res = compute_differential_rate(m, det_name, ordering, d_kpc, n_e=400, e_max=200.0)
    t = res["t"]
    n_t = len(t_edges) - 1
    if not det.has_energy or mode == "time_only":
        r_vec = res["R_raw"] if (det_name == "IceCube" and icecube_raw) else res["R"]
        mu_t = np.array([trapz_win(t, r_vec, t_edges[i], t_edges[i + 1]) for i in range(n_t)])
        return mu_t

    e_obs_c = 0.5 * (e_edges[:-1] + e_edges[1:])
    de_obs = e_edges[1:] - e_edges[:-1]
    _, dRdE_obs = apply_energy_resolution(res["dRdE"], res["E_det"], det_name, E_obs=e_obs_c)
    # Apply visible threshold cleanly in observed energy
    vis = e_obs_c >= det.e_pos_thresh
    dRdE_obs = dRdE_obs * vis[None, :]
    H = np.zeros((n_t, len(e_obs_c)))
    for i in range(n_t):
        mt = (t >= t_edges[i]) & (t <= t_edges[i + 1])
        if mt.sum() >= 2:
            H[i] = np.trapezoid(dRdE_obs[mt], t[mt], axis=0) * de_obs
        else:
            tg = np.linspace(t_edges[i], t_edges[i + 1], 5)
            yg = np.array([np.interp(tg, t, dRdE_obs[:, j]) for j in range(len(e_obs_c))]).T
            H[i] = np.trapezoid(yg, tg, axis=0) * de_obs
    if mode == "energy_only":
        return np.sum(H, axis=0)
    return H.ravel()


def poisson_deviance_profile(k: np.ndarray, mu: np.ndarray, bkg: np.ndarray | float = 0.0,
                             free_scale: bool = True) -> float:
    """Minimum Cash/Poisson deviance C = 2 sum [m - k + k ln(k/m)] over scale s > 0."""
    mu = np.maximum(mu, 1e-30)
    if np.all(bkg == 0):
        if free_scale:
            sk = float(np.sum(k))
            sm = float(np.sum(mu))
            s = sk / sm if sm > 0 and sk > 0 else 1.0
            m = np.maximum(s * mu, 1e-30)
        else:
            m = mu
    else:
        b = np.asarray(bkg, dtype=float)
        if not free_scale:
            m = mu + b
        else:
            # Solve dC/ds = 2 sum mu * (1 - k/(s*mu + b)) = 0 safely (handles mixed b=0 and b>0!)
            active = mu > 1e-25
            ma, ka, ba = mu[active], k[active], b[active]
            has_zero_b = bool(np.any((ba == 0.0) & (ka > 0.0)))
            def g(s):
                denom = s * ma + ba
                with np.errstate(divide="ignore", invalid="ignore"):
                    ratio = np.where(ka > 0.0, ka / np.maximum(denom, 1e-300), 0.0)
                return float(np.sum(ma * (1.0 - ratio)))
            if (not has_zero_b) and g(0.0) >= 0.0:
                s = 0.0
            else:
                lo = 1e-12 if has_zero_b else 0.0
                if has_zero_b and g(lo) >= 0.0:
                    while lo > 1e-30 and g(lo) >= 0.0:
                        lo *= 1e-3
                hi = max(2.0, float(np.sum(np.maximum(ka - ba, 0.0)) / max(np.sum(ma), 1e-30)) * 2.0 + 1.0)
                while g(hi) < 0.0:
                    hi *= 2.0
                s = brentq(g, lo, hi, xtol=1e-10)
            m = np.maximum(s * mu + b, 1e-30)
    with np.errstate(divide="ignore", invalid="ignore"):
        term = np.where(k > 0, k * np.log(k / m), 0.0)
    return float(2.0 * np.sum(m - k + term))


def run_analysis_b(oc_ls, oc_hs):
    print("\n=== ANALYSIS B: Detector-Level Profile-Likelihood Reach d_max ===")
    t_edges = np.linspace(0.01, 0.45, 19)  # 18 bins (~24.4 ms)
    dt_bin = t_edges[1] - t_edges[0]
    e_edges = np.linspace(3.0, 99.0, 33)     # 32 bins of 3 MeV (covers IMO tail!)
    e_edges_ju = np.linspace(1.5, 99.5, 50)  # 49 bins of 2 MeV for JUNO
    e_edges_du = np.linspace(5.0, 101.0, 33) # 32 bins of 3 MeV for DUNE

    # Precompute 10 kpc templates for ALL 32 x 2 x 3 orderings x 5 detectors
    # For IceCube, store PRE-DEADTIME raw counts so exact deadtime applies at every d_kpc.
    det_e = {"SK": e_edges, "HK": e_edges, "JUNO": e_edges_ju, "DUNE": e_edges_du, "IceCube": e_edges}
    T10 = {}  # (det, ord, eos) -> (32, n_bins)
    for det_name in ("SK", "HK", "JUNO", "DUNE", "IceCube"):
        for ord_name in ORDERINGS:
            for eos, mlist in (("LS220", oc_ls), ("HShen", oc_hs)):
                T10[(det_name, ord_name, eos)] = np.array([
                    _build_template(m, det_name, ord_name, 10.0, t_edges, det_e[det_name], "time_energy",
                                    icecube_raw=(det_name == "IceCube"))
                    for m in mlist
                ])

    def ic_deadtime(mu_raw_d: np.ndarray) -> np.ndarray:
        r_dom = mu_raw_d / (dt_bin * 5160.0)
        return mu_raw_d * 0.87 / (1.0 + r_dom * 250e-6)

    distances = [2.0, 5.0, 10.0, 15.0, 20.0, 30.0, 50.0, 80.0, 120.0]

    def asimov_delta_c(det_list, true_eos, alt_eos, true_ord, alt_ords, d_kpc,
                       free_scale: bool, mode_slice=None):
        """Asimov median Delta C = min_{p_alt, ord_alt, s} C(mu_true | alt) over all 32 true progenitors."""
        scale = (10.0 / d_kpc) ** 2
        dcs = []
        for p in range(32):
            best = np.inf
            for ao in alt_ords:
                for q in range(32):
                    # Combined detector deviance with a SINGLE shared distance scale s!
                    k_all, m_all, b_all = [], [], []
                    for dn in det_list:
                        k_d = T10[(dn, true_ord, true_eos)][p] * scale
                        m_d = T10[(dn, ao, alt_eos)][q] * scale
                        if dn == "IceCube":
                            k_d = ic_deadtime(k_d)
                            m_d = ic_deadtime(m_d)
                            b_d = np.full_like(k_d, DETECTORS["IceCube"].r_bkg * dt_bin)
                            k_d = k_d + b_d
                        else:
                            b_d = np.zeros_like(k_d)
                        k_all.append(k_d); m_all.append(m_d); b_all.append(b_d)
                    kc = np.concatenate(k_all); mc = np.concatenate(m_all); bc = np.concatenate(b_all)
                    c = poisson_deviance_profile(kc, mc, bc, free_scale=free_scale)
                    if c < best:
                        best = c
            dcs.append(best)
        return np.array(dcs)

    def find_dmax(det_list, true_eos, alt_eos, true_ord, alt_ords, free_scale, target_dc=9.0):
        meds = []
        for d in distances:
            dcs = asimov_delta_c(det_list, true_eos, alt_eos, true_ord, alt_ords, d, free_scale)
            meds.append((d, float(np.median(dcs)), float(np.min(dcs))))
        # Interpolate d where median Delta C = 9.0 (3 sigma) in log-log space
        ds = np.array([x[0] for x in meds])
        ms = np.array([x[1] for x in meds])
        wmin = np.array([x[2] for x in meds])
        def interp_d(vals):
            if vals[0] < target_dc:
                return f"<{ds[0]:.0f}"
            if vals[-1] >= target_dc:
                return f">{ds[-1]:.0f}"
            for i in range(len(ds) - 1):
                if vals[i] >= target_dc > vals[i + 1]:
                    # linear interp in log(d) vs log(DC)
                    ld = np.log(ds[i]) + (np.log(target_dc) - np.log(max(vals[i], 1e-9))) * (np.log(ds[i+1]) - np.log(ds[i])) / (np.log(max(vals[i+1], 1e-9)) - np.log(max(vals[i], 1e-9)))
                    return round(float(np.exp(ld)), 1)
            return None
        return {
            "dmax_3sig_median": interp_d(ms),
            "dmax_3sig_worst": interp_d(wmin),
            "curve": [{"d_kpc": x[0], "med_dC": round(x[1], 2), "min_dC": round(x[2], 2)} for x in meds],
        }

    # Test 5 detectors + combined network under 3 nuisance regimes (true LS220 vs alt HShen)
    configs = [
        ("known_d_Unosc", ["Unosc"], "Unosc", False),
        ("free_d_Unosc",  ["Unosc"], "Unosc", True),
        ("free_d_NMO",    ["NMO"],   "NMO",   True),
        ("free_d_IMO",    ["IMO"],   "IMO",   True),
        ("free_d_unkOrd_from_NMO", ["NMO", "IMO"], "NMO", True),
        ("free_d_unkOrd_from_IMO", ["NMO", "IMO"], "IMO", True),
    ]
    det_sets = {
        "SK": ["SK"], "HK": ["HK"], "JUNO": ["JUNO"],
        "DUNE": ["DUNE"], "IceCube": ["IceCube"],
        "Network": ["HK", "JUNO", "DUNE", "IceCube"],
    }
    reach = {}
    for dlabel, dlist in det_sets.items():
        reach[dlabel] = {}
        for cname, alt_ords, t_ord, free_d in configs:
            res = find_dmax(dlist, "LS220", "HShen", t_ord, alt_ords, free_d, target_dc=9.0)
            reach[dlabel][cname] = res
            print(f"  {dlabel:7s} | {cname:23s} | d_max(3s med)={str(res['dmax_3sig_median']):>6s} kpc | d_max(worst)={str(res['dmax_3sig_worst']):>6s} kpc | @10kpc med_dC={res['curve'][2]['med_dC']:7.1f}")

    # Also check reverse direction (true HShen vs alt LS220) for Network
    rev = find_dmax(["HK", "JUNO", "DUNE", "IceCube"], "HShen", "LS220", "NMO", ["NMO", "IMO"], True)
    print(f"  Reverse check Network true=HShen(NMO) vs LS220(NMO/IMO): d_max(3s med)={rev['dmax_3sig_median']} kpc, worst={rev['dmax_3sig_worst']} kpc")
    reach["Network_reverse_HShen_NMO"] = rev

    # Ablation on SK/HK/JUNO: time-only vs energy-only vs time+energy (free_d, NMO)
    ablation = {}
    for dn in ("HK", "JUNO", "DUNE"):
        for mode in ("time_only", "energy_only"):
            mls = np.array([_build_template(m, dn, "NMO", 10.0, t_edges, det_e[dn], mode) for m in oc_ls])
            mhs = np.array([_build_template(m, dn, "NMO", 10.0, t_edges, det_e[dn], mode) for m in oc_hs])
            dcs10 = [min(poisson_deviance_profile(mls[p], mhs[q], free_scale=True) for q in range(32)) for p in range(32)]
            ablation[f"{dn}_{mode}_NMO_freeD_10kpc"] = {"med_dC": float(np.median(dcs10)), "min_dC": float(np.min(dcs10))}
            print(f"  Ablation {dn:4s} {mode:11s} NMO free-d @10kpc: med_dC={np.median(dcs10):6.1f}, min_dC={np.min(dcs10):6.1f}")

    # Finite-MC verification of Asimov median at 10, 20, 30, 50 kpc for HK (free_d, NMO)
    rng = np.random.default_rng(12345)
    mc_check = []
    for d in (10.0, 20.0, 30.0, 50.0):
        sc = (10.0 / d) ** 2
        mls = T10[("HK", "NMO", "LS220")] * sc
        mhs = T10[("HK", "NMO", "HShen")] * sc
        # 50 MC realizations per each of 4 representative progenitors (s12, s20, s30, s40)
        correct, dcs_mc = 0, 0
        dlist_mc = []
        tot = 0
        for p in (0, 8, 18, 23):  # s12, s20, s30, s40
            for _ in range(60):
                k = rng.poisson(mls[p])
                c_ls = min(poisson_deviance_profile(k, mls[q], free_scale=True) for q in range(32))
                c_hs = min(poisson_deviance_profile(k, mhs[q], free_scale=True) for q in range(32))
                dlist_mc.append(c_hs - c_ls)
                if c_hs > c_ls:
                    correct += 1
                tot += 1
        arr = np.array(dlist_mc)
        asim = [min(poisson_deviance_profile(mls[p], mhs[q], free_scale=True) for q in range(32)) for p in (0, 8, 18, 23)]
        mc_check.append({
            "d_kpc": d, "p_correct": correct / tot,
            "mc_med_dC": float(np.median(arr)), "asimov_med_dC_4prog": float(np.median(asim)),
            "mc_p_dC_gt_9": float(np.mean(arr >= 9.0)),
        })
        print(f"  MC check HK NMO free-d @ {d:4.0f} kpc (240 draws): P_corr={correct/tot:.3f}, P(dC>=9)={np.mean(arr>=9):.3f}, mc_med={np.median(arr):6.1f} vs Asimov_med={np.median(asim):6.1f}")

    # Binning convergence check for template likelihood (HK NMO free-d @ 20 kpc)
    conv_bins = []
    for nt, ne in ((9, 16), (18, 32), (36, 64)):
        te = np.linspace(0.01, 0.45, nt + 1)
        ee = np.linspace(3.0, 99.0, ne + 1)
        sc = (10.0 / 20.0) ** 2
        mls = np.array([_build_template(m, "HK", "NMO", 10.0, te, ee, "time_energy") * sc for m in oc_ls])
        mhs = np.array([_build_template(m, "HK", "NMO", 10.0, te, ee, "time_energy") * sc for m in oc_hs])
        # Check s12, s20, s30, s40
        dcs = [min(poisson_deviance_profile(mls[p], mhs[q], free_scale=True) for q in range(32)) for p in (0, 8, 18, 23)]
        conv_bins.append({"n_t": nt, "n_e": ne, "med_dC": float(np.median(dcs)), "min_dC": float(np.min(dcs))})
        print(f"  Bin conv HK NMO free-d @20kpc ({nt}x{ne}): med_dC={np.median(dcs):.2f}, min_dC={np.min(dcs):.2f}")

    return {"reach": reach, "ablation": ablation, "mc_check": mc_check, "bin_conv": conv_bins, "T10_shapes": {k[0]: int(v.shape[1]) for k, v in T10.items() if k[1]=="Unosc" and k[2]=="LS220"}}


def run_analysis_c(oc_ls, oc_hs, all_feats, oc15, nk_models, walk_models):
    print("\n=== ANALYSIS C: Separated 2013->2015 Code-Update vs 2015-1D-vs-3D Systematic Control ===")
    oc_s40_ls = [m for m in oc_ls if m.progenitor == "s40"][0]
    oc_s40_hs = [m for m in oc_hs if m.progenitor == "s40"][0]
    oc_s30_ls = [m for m in oc_ls if m.progenitor == "s30"][0]
    walk_s40 = [m for m in walk_models if m.mass_msun == 40.0]
    nk_ls = [m for m in nk_models if m.eos == "LS220"][0]

    sys_report = {}
    sys_summary = {}
    for ord_name in ("Unosc", "NMO", "IMO"):
        f_oc40 = extract_features(oc_s40_ls, ord_name)
        f_oc40_hs = extract_features(oc_s40_hs, ord_name)
        f_oc15 = extract_features(oc15, ord_name)
        f_w40 = [extract_features(m, ord_name) for m in walk_s40]
        f_oc30 = extract_features(oc_s30_ls, ord_name)
        f_nk_ls = extract_features(nk_ls, ord_name)

        F_ls = all_feats[ord_name]["LS220"]
        F_hs = all_feats[ord_name]["HShen"]
        rows = []
        for fn in f_oc40.keys():
            # EOS shift from the 2013 GR1D suite (32-progenitor median, and s40-matched)
            d_eos = float(np.median([a[fn] - b[fn] for a, b in zip(F_ls, F_hs)]))
            d_eos_s40 = float(f_oc40[fn] - f_oc40_hs[fn])
            # 1) Pure 2013 -> 2015 GR1D 1D microphysics update (s40WH07, LS220)
            d_tr = float(abs(f_oc40[fn] - f_oc15[fn]))
            # 2) 2015 1D GR1D vs 3D Prometheus-Vertex shift (s40WH07, LS220; max over 3 sightlines)
            d_15v3d_dirs = [float(abs(f_oc15[fn] - fw[fn])) for fw in f_w40]
            d_15v3d = max(d_15v3d_dirs)
            # 3) Nakazato vs GR1D + Z=0.004 vs solar (s30, LS220)
            d_nk = float(abs(f_oc30[fn] - f_nk_ls[fn]))

            snr_tr = abs(d_eos) / max(d_tr, 1e-30)
            snr_15v3d = abs(d_eos) / max(d_15v3d, 1e-30)
            snr_both = abs(d_eos) / max(max(d_tr, d_15v3d), 1e-30)
            w_vals = [float(fw[fn]) for fw in f_w40]
            rows.append({
                "feature": fn,
                "dist_dep": fn in DIST_DEP_FEATS,
                "val_OC13_s40_LS220": float(f_oc40[fn]),
                "val_OC13_s40_HShen": float(f_oc40_hs[fn]),
                "val_OC15_s40_LS220": float(f_oc15[fn]),
                "val_Walk19_s40_range": [min(w_vals), max(w_vals)],
                "med_dEOS_2013": d_eos,
                "s40_dEOS_2013": d_eos_s40,
                "d_GR1D_13v15": d_tr,
                "d_15v3D_Walk": d_15v3d,
                "d_15v3D_Walk_min": min(d_15v3d_dirs),
                "d_OCvNK_Z": d_nk,
                "snr_vs_GR1D_13v15": snr_tr,
                "snr_vs_15v3D": snr_15v3d,
                "snr_min_combined": snr_both,
                "passes_GR1D_13v15_2x": bool(snr_tr >= 2.0),
                "passes_15v3D_2x": bool(snr_15v3d >= 2.0),
                "passes_both_2x": bool(snr_both >= 2.0),
            })
        rows.sort(key=lambda r: r["snr_vs_15v3D"], reverse=True)
        sys_report[ord_name] = rows
        p_15v3d = [r["feature"] for r in rows if r["passes_15v3D_2x"]]
        p_15v3d_min_sight = [r["feature"] for r in rows if abs(r["med_dEOS_2013"]) / max(r["d_15v3D_Walk_min"], 1e-30) >= 2.0]
        p_15v3d_s40 = [r["feature"] for r in rows if abs(r["s40_dEOS_2013"]) / max(r["d_15v3D_Walk"], 1e-30) >= 2.0]
        p_15v3d_min_prog = [
            r["feature"] for r in rows
            if min(abs(a[r["feature"]] - b[r["feature"]]) for a, b in zip(F_ls, F_hs)) / max(r["d_15v3D_Walk"], 1e-30) >= 2.0
        ]
        p_tr = [r["feature"] for r in rows if r["passes_GR1D_13v15_2x"]]
        p_both = [r["feature"] for r in rows if r["passes_both_2x"]]
        sys_summary[ord_name] = {
            "n_pass_15v3D_2x": len(p_15v3d),
            "features_pass_15v3D_2x": p_15v3d,
            "n_pass_15v3D_2x_min_sightline": len(p_15v3d_min_sight),
            "n_pass_15v3D_2x_min_prog_dEOS": len(p_15v3d_min_prog),
            "features_pass_15v3D_2x_min_prog_dEOS": p_15v3d_min_prog,
            "n_pass_15v3D_2x_s40_dEOS": len(p_15v3d_s40),
            "features_pass_15v3D_2x_s40_dEOS": p_15v3d_s40,
            "n_pass_GR1D_13v15_2x": len(p_tr),
            "features_pass_GR1D_13v15_2x": p_tr,
            "n_pass_both_2x": len(p_both),
            "features_pass_both_2x": p_both,
        }
        print(f"\n[{ord_name}] Separated shifts vs 2013 median |d_EOS| (sorted by SNR vs 2015-to-3D):")
        for r in rows[:10]:
            f3 = "15v3D" if r["passes_15v3D_2x"] else "     "
            fg = "13v15" if r["passes_GR1D_13v15_2x"] else "     "
            print(f"  [{f3}|{fg}] {r['feature']:19s}: |dEOS_13|={abs(r['med_dEOS_2013']):8.3g}  d_13v15={r['d_GR1D_13v15']:8.3g} ({r['snr_vs_GR1D_13v15']:5.2f}x)  d_15v3D={r['d_15v3D_Walk']:8.3g} ({r['snr_vs_15v3D']:5.2f}x)")
        print(f"  Summary >=2x: 15-vs-3D alone={len(p_15v3d)}/21 {p_15v3d} (min-prog={len(p_15v3d_min_prog)}, s40={len(p_15v3d_s40)}, min-sight={len(p_15v3d_min_sight)}); GR1D 13-vs-15 alone={len(p_tr)}/21; BOTH={len(p_both)}/21 {p_both}")

    # 2D projected LDA systematic stability for candidate pairs built from 2015-vs-3D survivors
    pair_2d_stab = {}
    cand_pairs = {
        "NMO": [("N_IC_over_IBD", "E_IBD_all"), ("N_IC_over_IBD", "E_IBD_400"), ("N_IC_over_IBD", "w_burst_DUNE"), ("E_IBD_100", "E_IBD_200")],
        "IMO": [("E_IBD_100", "E_IBD_200"), ("E_IBD_100", "w_burst_DUNE"), ("E_IBD_200", "w_burst_DUNE")],
    }
    print("\n[Analysis C — 2D projected LDA systematic stability (13->15 vs 15->3D)]:")
    for ord_name, plist in cand_pairs.items():
        F_ls = all_feats[ord_name]["LS220"]
        F_hs = all_feats[ord_name]["HShen"]
        f13 = extract_features(oc_s40_ls, ord_name)
        f15 = extract_features(oc15, ord_name)
        fw = [extract_features(m, ord_name) for m in walk_s40]
        pair_2d_stab[ord_name] = {}
        for f1, f2 in plist:
            X = np.array([[d[f1], d[f2]] for d in F_ls + F_hs])
            y = np.array([1] * 32 + [0] * 32)
            sc = StandardScaler().fit(X)
            clf = LinearDiscriminantAnalysis().fit(sc.transform(X), y)
            s_ls = clf.decision_function(sc.transform(X[:32]))
            s_hs = clf.decision_function(sc.transform(X[32:]))
            d_eos_s = abs(float(np.median(s_ls - s_hs)))
            s13 = float(clf.decision_function(sc.transform([[f13[f1], f13[f2]]]))[0])
            s15 = float(clf.decision_function(sc.transform([[f15[f1], f15[f2]]]))[0])
            sw = [float(clf.decision_function(sc.transform([[x[f1], x[f2]]]))[0]) for x in fw]
            d13v15 = abs(s13 - s15)
            d15v3d = max(abs(s15 - x) for x in sw)
            pair_2d_stab[ord_name][f"{f1}+{f2}"] = {
                "snr_vs_GR1D_13v15": round(d_eos_s / max(d13v15, 1e-30), 2),
                "snr_vs_15v3D": round(d_eos_s / max(d15v3d, 1e-30), 2),
                "score_OC15": round(s15, 2),
                "score_Walk19": [round(x, 2) for x in sw],
            }
            print(f"  {ord_name} ({f1}, {f2}): SNR_13v15={d_eos_s/max(d13v15,1e-30):.2f}x, SNR_15v3D={d_eos_s/max(d15v3d,1e-30):.2f}x")
    sys_summary["pair_2d_stability"] = pair_2d_stab

    # Full binned time-energy template-level systematic audit @ 10 kpc (free d)
    print("\n[Analysis C — Full binned time-energy template-level systematic audit @ 10 kpc, free d]:")
    t_edges = np.linspace(0.01, 0.45, 19)
    det_e = {
        "SK": np.linspace(3.0, 99.0, 33),
        "HK": np.linspace(3.0, 99.0, 33),
        "JUNO": np.linspace(1.5, 99.5, 50),
    }
    idx40 = [i for i, m in enumerate(oc_ls) if m.progenitor == "s40"][0]
    tmpl_audit = {}
    for ord_name in ("NMO", "IMO"):
        tmpl_audit[ord_name] = {}
        for dn in ("SK", "HK", "JUNO"):
            T_ls = np.array([_build_template(m, dn, ord_name, 10.0, t_edges, det_e[dn], "time_energy") for m in oc_ls])
            T_hs = np.array([_build_template(m, dn, ord_name, 10.0, t_edges, det_e[dn], "time_energy") for m in oc_hs])
            t_oc15 = _build_template(oc15, dn, ord_name, 10.0, t_edges, det_e[dn], "time_energy")
            t_w = [_build_template(m, dn, ord_name, 10.0, t_edges, det_e[dn], "time_energy") for m in walk_s40]
            dc_eos_med = float(np.median([min(poisson_deviance_profile(T_ls[p], T_hs[q], free_scale=True) for q in range(32)) for p in range(32)]))
            dc_eos_s40 = min(poisson_deviance_profile(T_ls[idx40], T_hs[q], free_scale=True) for q in range(32))
            c_15_13 = poisson_deviance_profile(t_oc15, T_ls[idx40], free_scale=True)
            c_3d_15 = [poisson_deviance_profile(tw, t_oc15, free_scale=True) for tw in t_w]
            c_3d_13 = [poisson_deviance_profile(tw, T_ls[idx40], free_scale=True) for tw in t_w]
            ood_preds = {}
            n_corr = 0
            for lbl, tmpl in [("OC15", t_oc15), ("Walk19_dir1", t_w[0]), ("Walk19_dir2", t_w[1]), ("Walk19_dir3", t_w[2])]:
                c_ls = min(poisson_deviance_profile(tmpl, T_ls[q], free_scale=True) for q in range(32))
                c_hs = min(poisson_deviance_profile(tmpl, T_hs[q], free_scale=True) for q in range(32))
                pred = "LS220" if c_ls < c_hs else "HShen"
                if pred == "LS220":
                    n_corr += 1
                ood_preds[lbl] = {"pred": pred, "dC_HS_minus_LS": round(c_hs - c_ls, 1), "C_LS_min": round(c_ls, 1), "C_HS_min": round(c_hs, 1)}
            tmpl_audit[ord_name][dn] = {
                "dC_EOS_med_marg": round(dc_eos_med, 1),
                "dC_EOS_s40_marg": round(dc_eos_s40, 1),
                "C_15_given_13_s40": round(c_15_13, 1),
                "C_3D_given_15": [round(x, 1) for x in c_3d_15],
                "C_3D_given_13": [round(x, 1) for x in c_3d_13],
                "ood_bank_n_correct": n_corr,
                "ood_bank_n_total": 4,
                "ood_preds": ood_preds,
            }
            print(f"  {ord_name} {dn:4s}: dC_EOS(med/s40)={dc_eos_med:.1f}/{dc_eos_s40:.1f} | C(15|13)={c_15_13:.1f} | C(3D|15)={[round(x,1) for x in c_3d_15]} | OC13-bank OOD={n_corr}/4")
    sys_summary["template_level_10kpc"] = tmpl_audit
    return {"features": sys_report, "summary": sys_summary}


def run_analysis_d(oc_ls, oc_hs, oc15, nk_models, zha_models, w20_models, sk15_models, walk_models, fx_models):
    print("\n=== ANALYSIS D: Multi-EOS Full-to-BH + 3D Spiral-SASI & Smoothing ===")

    # 1. Full-to-BH summary table across suites (Unosc, NMO, IMO)
    def full_bh_obs(m: NeutrinoModel, ordering: str = "NMO", d_kpc: float = 10.0) -> dict:
        sk = compute_differential_rate(m, "SK", ordering, d_kpc, n_e=400, e_max=200.0)
        ju = compute_differential_rate(m, "JUNO", ordering, d_kpc, n_e=400, e_max=200.0)
        ic = compute_differential_rate(m, "IceCube", ordering, d_kpc, n_e=400, e_max=200.0)
        du = compute_differential_rate(m, "DUNE", ordering, d_kpc, n_e=400, e_max=200.0)
        t = m.t
        t0, t1 = max(0.01, float(t[0])), float(t[-1])
        n_sk = trapz_win(t, sk["R"], t0, t1)
        n_ic = trapz_win(t, ic["R"], t0, t1)
        n_du = trapz_win(t, du["R"], t0, t1)
        e_ju_end = wmean_win(t, ju["R"], ju["E_mean"], max(t0, t1 - 0.05), t1)
        e_ju_all = wmean_win(t, ju["R"], ju["E_mean"], t0, t1)
        e_du_end = wmean_win(t, du["R"], du["E_mean"], max(t0, t1 - 0.05), t1)
        e_tot_rad = (
            trapz_win(t, m.L["nue"] + m.L["nuebar"] + 4.0 * m.L["nux"], t0, t1) / 1e51
        )
        # Slope over [0.10, t1] if t1 > 0.20
        slope = 0.0
        if t1 > 0.20:
            tg = np.linspace(0.10, t1, 40)
            eg = np.interp(tg, t, ju["E_mean"])
            slope = float(np.polyfit(tg, eg, 1)[0])
        return {
            "name": m.name, "suite": m.suite, "eos": m.eos, "prog": m.progenitor,
            "t_end": t1, "reaches_bh": m.reaches_bh, "dim": m.dim, "sightline": m.sightline,
            "E_tot_B": e_tot_rad, "N_SK": n_sk, "N_IC": n_ic, "N_DUNE": n_du,
            "E_JU_all": e_ju_all, "E_JU_end": e_ju_end, "E_DUNE_end": e_du_end,
            "dE_dt_JU": slope, "N_IC_over_SK": n_ic / max(n_sk, 1e-6),
            "N_DUNE_over_SK": n_du / max(n_sk, 1e-6),
        }

    print("\n[D1] Nakazato_2013 s30 (z=0.004) 3-EOS full-to-BH comparison (NMO, 10 kpc):")
    nk_rows = []
    for m in nk_models:
        r = full_bh_obs(m, "NMO")
        nk_rows.append(r)
        print(f"  {r['name']:22s} t_BH={r['t_end']:.3f}s E_tot={r['E_tot_B']:6.1f}B N_SK={r['N_SK']:7.0f} E_JU_end={r['E_JU_end']:5.2f} dE/dt={r['dE_dt_JU']:5.2f} IC/SK={r['N_IC_over_SK']:5.1f} DU/SK={r['N_DUNE_over_SK']:.3f}")

    print("\n[D2] Zha_2021 hybrid hadron-quark EOS (15 failing progenitors, NMO, 10 kpc):")
    zha_rows = []
    for m in zha_models:
        r = full_bh_obs(m, "NMO")
        # Detect quark PT spike: sharp jump in L_nuebar > 1.5x running median or dL/dt
        dL = np.diff(m.L["nuebar"]) / np.maximum(np.diff(m.t), 1e-6)
        r["L_nuebar_max_B_s"] = float(np.max(m.L["nuebar"]) / 1e51)
        # Check secondary burst (>100 ms post-bounce)
        post = m.t > 0.10
        med_p = np.median(m.L["nuebar"][post])
        r["pt_spike_ratio"] = float(np.max(m.L["nuebar"][post]) / max(med_p, 1e30))
        zha_rows.append(r)
        print(f"  {r['name']:22s} t_BH={r['t_end']:.3f}s E_tot={r['E_tot_B']:6.1f}B E_JU_end={r['E_JU_end']:5.2f} IC/SK={r['N_IC_over_SK']:5.1f} PT_ratio={r['pt_spike_ratio']:.2f}")

    # 2. Sukhbold_2015 pure same-code EOS pair (s27.0 LS220 vs SFHo)
    print("\n[D3] Sukhbold_2015 s27.0 LS220 vs SFHo (same code, [0, 0.45] s, NMO):")
    sk15_rows = []
    for m in sk15_models:
        f = extract_features(m, "NMO", t_end=0.45)
        sk15_rows.append({"name": m.name, "eos": m.eos, "t_end": float(m.t[-1]), **f})
        print(f"  {m.name:18s} t_end={m.t[-1]:.3f}s E_IBD_400={f['E_IBD_400']:.2f} dE/dt={f['dE_dt_IBD']:.2f} IC/IBD={f['N_IC_over_IBD']:.1f} DU/IBD={f['N_DUNE_over_IBD']:.3f} E_DU/IBD={f['E_DUNE_over_IBD']:.3f}")

    # 3. Classify external models (OC15, Walk_2019, Fornax_2024, Warren_2020 failed, Zha_2021, NK, SK15)
    #    using the TOP distance-free LDA classifiers trained on OC13 (LS220 vs HShen)!
    print("\n[D4] Out-of-distribution / 3D / transport misclassification test on OC13-trained LDA (NMO):")
    F_ls = [extract_features(m, "NMO") for m in oc_ls]
    F_hs = [extract_features(m, "NMO") for m in oc_hs]
    # Also evaluate Unosc & IMO for the winning pairs!
    test_pairs = [
        ("E_IBD_all", "N_IC_over_IBD"),
        ("E_IBD_all", "dE_dt_IBD"),
        ("E_IBD_400", "E_DUNE_over_IBD"),
        ("E_IBD_400", "N_DUNE_over_IBD"),
        ("E_IBD_400", "N_IBD_400"),  # O'Connor & Ott 2013 Fig. 8!
        ("E_IBD_all", "E_std_over_mean"),
    ]
    ood_models = [oc15] + walk_models + fx_models + nk_models + sk15_models
    ood_results = {}
    for f1, f2 in test_pairs:
        X = np.array([[d[f1], d[f2]] for d in F_ls + F_hs])
        y = np.array([1] * 32 + [0] * 32)
        sc = StandardScaler().fit(X)
        clf = LinearDiscriminantAnalysis().fit(sc.transform(X), y)
        preds = {}
        # Also check t_end >= 0.44 s so every model uses the exact same [0.01, 0.45] s window!
        for m in ood_models:
            if float(m.t[-1]) < 0.44:
                continue  # e.g. Walk_2019 s75.0c (0.249s) & NK LS220 (0.342s) excluded from 0.45s window
            te = min(0.45, float(m.t[-1]))
            fd = extract_features(m, "NMO", t_end=te)
            xv = sc.transform([[fd[f1], fd[f2]]])
            score = float(clf.decision_function(xv)[0])
            preds[m.name] = {"true_eos": m.eos, "pred": "LS220" if score > 0 else "HShen", "score": round(score, 2)}
        # Also Warren_2020 a1.23 failed subset fraction predicted LS220 vs HShen
        w_scores = []
        for m in w20_models:
            if m.t[-1] < 0.45:
                continue
            fd = extract_features(m, "NMO", t_end=0.45)
            w_scores.append(float(clf.decision_function(sc.transform([[fd[f1], fd[f2]]]))[0]))
        # Also Zha_2021 models with t_end >= 0.44 (after tbounce subtraction!)
        z_scores = []
        for m in zha_models:
            if m.t[-1] < 0.44:
                continue
            fd = extract_features(m, "NMO", t_end=0.45)
            z_scores.append(float(clf.decision_function(sc.transform([[fd[f1], fd[f2]]]))[0]))
        # Summarize FAILED-SN LS220 OOD accuracy (OC15 + Walk40x3, n=4; SK15 s27 is exploding!)
        exploding_names = {m.name for m in sk15_models}
        ls_ood = [v for nm, v in preds.items() if v["true_eos"] == "LS220" and nm not in exploding_names]
        ls_acc = float(np.mean([v["pred"] == "LS220" for v in ls_ood]))
        sk15_ls_entry = preds.get("SK15_s27.0_LS220")
        ood_results[f"{f1}+{f2}"] = {
            "models": preds,
            "ls220_ood_acc": ls_acc,
            "ls220_ood_n_correct": int(sum(v["pred"] == "LS220" for v in ls_ood)),
            "ls220_ood_n_total": len(ls_ood),
            "exploding_ref_SK15_s27_LS220": sk15_ls_entry,
            "warren_sfho_frac_LS220": float(np.mean([s > 0 for s in w_scores])) if w_scores else None,
            "warren_sfho_n": len(w_scores),
            "zha_quark_frac_LS220": float(np.mean([s > 0 for s in z_scores])) if z_scores else None,
            "zha_quark_n": len(z_scores),
        }
        print(f"  Pair ({f1}, {f2}): FAILED-SN LS220-OOD acc={ls_acc:.2f} ({sum(v['pred']=='LS220' for v in ls_ood)}/{len(ls_ood)}) | W20-SFHo->LS:{ood_results[f'{f1}+{f2}']['warren_sfho_frac_LS220']:.2f} (n={len(w_scores)}) | Zha-Q->LS:{ood_results[f'{f1}+{f2}']['zha_quark_frac_LS220']:.2f} (n={len(z_scores)})")
        for nm, v in preds.items():
            if v["true_eos"] == "LS220" or "Fornax" in nm or "NK_" in nm:
                print(f"      {nm:26s} true={v['true_eos']:7s} pred={v['pred']:5s} (score={v['score']:+.2f})")

    # 4. 3D spiral-SASI viewing-angle spread & smoothing sweep on Walk_2019 s40.0c (3 dirs) and Fornax_2024 12.25/14
    print("\n[D5] 3D viewing-angle spread & SASI smoothing test (Walk_2019 s40.0c, NMO):")
    w40 = [m for m in walk_models if m.mass_msun == 40.0]
    smooth_report = []
    for tau_ms in (0, 10, 20, 50, 100):
        feats_dirs = [extract_features(smooth_model(m, tau_ms * 1e-3), "NMO", t_end=0.45) for m in w40]
        row = {"tau_ms": tau_ms}
        for fn in ("E_IBD_400", "E_IBD_all", "dE_dt_IBD", "N_IC_over_IBD", "E_DUNE_over_IBD", "N_IBD_400", "f_late_IBD"):
            vals = [fd[fn] for fd in feats_dirs]
            eos_shift = abs(float(np.median([a[fn] - b[fn] for a, b in zip(F_ls, F_hs)])))
            row[fn] = {
                "mean": float(np.mean(vals)),
                "ptp": float(np.max(vals) - np.min(vals)),
                "ptp_over_dEOS": float((np.max(vals) - np.min(vals)) / max(eos_shift, 1e-30)),
            }
        smooth_report.append(row)
        print(f"  tau={tau_ms:3d} ms | ptp/dEOS: E_all={row['E_IBD_all']['ptp_over_dEOS']:.2f}  dE/dt={row['dE_dt_IBD']['ptp_over_dEOS']:.2f}  IC/IBD={row['N_IC_over_IBD']['ptp_over_dEOS']:.2f}  E_DU/IBD={row['E_DUNE_over_IBD']['ptp_over_dEOS']:.2f}  N_IBD={row['N_IBD_400']['ptp_over_dEOS']:.2f}  f_late={row['f_late_IBD']['ptp_over_dEOS']:.2f}")

    # Also run finite-MC verification on the 4-detector Network AND compute Poisson precision of E_IBD_100 at 10 kpc!
    print("\n[D6] Finite-Poisson error on E_IBD_100 ([0.08,0.12]s) vs LS220-HShen shift (0.68 MeV in NMO):")
    rng_e = np.random.default_rng(7)
    m_s20_ls = [m for m in oc_ls if m.progenitor == "s20"][0]
    e_err = {}
    for dn in ("SK", "HK", "JUNO"):
        res_d = compute_differential_rate(m_s20_ls, dn, "NMO", 10.0, n_e=400, e_max=200.0)
        mk = (res_d["t"] >= 0.08) & (res_d["t"] <= 0.12)
        n_win = float(np.trapezoid(res_d["R"][mk], res_d["t"][mk]))
        e_bar = float(np.trapezoid(res_d["R"][mk] * res_d["E_mean"][mk], res_d["t"][mk]) / n_win)
        s_bar = float(np.trapezoid(res_d["R"][mk] * res_d["E_std"][mk], res_d["t"][mk]) / n_win)
        sig_e_10 = s_bar / np.sqrt(max(n_win, 1.0))
        sig_e_20 = sig_e_10 * 2.0
        # Include energy resolution broadening qualitatively (add in quadrature)
        det = DETECTORS[dn]
        sig_res = det.e_res_a * np.sqrt(e_bar) + det.e_res_b * e_bar
        sig_tot_10 = np.sqrt(s_bar**2 + sig_res**2) / np.sqrt(max(n_win, 1.0))
        e_err[dn] = {"N_10kpc": round(n_win, 1), "E_mean": round(e_bar, 2), "sigma_E_stat_10kpc": round(sig_tot_10, 3), "sigma_E_stat_20kpc": round(sig_tot_10 * 2.0, 3)}
        print(f"  {dn:4s} (NMO, 10 kpc, s20 LS220): N={n_win:6.1f}, sigma(E_IBD_100)={sig_tot_10:.3f} MeV (10 kpc), {sig_tot_10*2:.3f} MeV (20 kpc)")

    # Also compute exact same-code GR1D M1 comparison: OC15 (LS220) vs Zha21 (STOSQ) on [0.01, 0.45] s
    print("\n[D7] Same-code GR1D M1 comparison: OC15 s40 LS220 vs Zha21 s20/s26/s30/s33 STOSQ:")
    f_oc15 = extract_features(oc15, "NMO", t_end=0.45)
    samecode_gr1d = {"OC15_s40_LS220": {"t_bh": float(oc15.t[-1]), "E_IBD_100": f_oc15["E_IBD_100"], "E_IBD_400": f_oc15["E_IBD_400"], "dE_dt_IBD": f_oc15["dE_dt_IBD"], "N_IC_over_IBD": f_oc15["N_IC_over_IBD"], "E_DUNE_over_IBD": f_oc15["E_DUNE_over_IBD"]}}
    for zm in zha_models:
        if zm.progenitor in ("s20", "s26", "s30", "s33") and zm.t[-1] >= 0.35:
            fz = extract_features(zm, "NMO", t_end=min(0.45, float(zm.t[-1])))
            samecode_gr1d[zm.name] = {"t_bh": float(zm.t[-1]), "E_IBD_100": fz["E_IBD_100"], "E_IBD_400": fz["E_IBD_400"], "dE_dt_IBD": fz["dE_dt_IBD"], "N_IC_over_IBD": fz["N_IC_over_IBD"], "E_DUNE_over_IBD": fz["E_DUNE_over_IBD"]}
            print(f"  {zm.name:20s} t_BH={zm.t[-1]:.3f}s  E100={fz['E_IBD_100']:.2f}  E400={fz['E_IBD_400']:.2f}  dE/dt={fz['dE_dt_IBD']:.2f}  IC/IBD={fz['N_IC_over_IBD']:.1f}  E_DU/IBD={fz['E_DUNE_over_IBD']:.3f}")
    print(f"  {'OC15_s40_LS220':20s} t_BH={oc15.t[-1]:.3f}s  E100={f_oc15['E_IBD_100']:.2f}  E400={f_oc15['E_IBD_400']:.2f}  dE/dt={f_oc15['dE_dt_IBD']:.2f}  IC/IBD={f_oc15['N_IC_over_IBD']:.1f}  E_DU/IBD={f_oc15['E_DUNE_over_IBD']:.3f}")

    return {
        "nakazato_bh": nk_rows,
        "zha_quark": zha_rows,
        "sukhbold_2015": sk15_rows,
        "ood_classification": ood_results,
        "walk_smoothing": smooth_report,
        "e_ibd_100_stat_err": e_err,
        "samecode_gr1d_m1": samecode_gr1d,
    }


def main():
    t0 = time.time()
    oc_ls = load_oconnor2013("LS220")
    oc_hs = load_oconnor2013("HShen")
    oc15 = load_oconnor2015()
    nk = load_nakazato2013_bh()
    zha = load_zha2021()
    w20 = load_warren2020_failed("a1.23")
    sk15 = load_sukhbold2015()
    walk = load_walk2019()
    fx = load_fornax2024(["12.25", "14"])
    print(f"Loaded models: OC13={len(oc_ls)}x2, OC15=1, NK={len(nk)}, Zha={len(zha)}, W20_failed={len(w20)}, SK15={len(sk15)}, Walk={len(walk)}, Fornax={len(fx)}")

    res_a, all_feats = run_analysis_a(oc_ls, oc_hs)
    res_a_noisy = run_noisy_lopo_10kpc(oc_ls, oc_hs, d_kpc=10.0, n_mc_1d=2000, n_mc_pair=1000)
    res_b = run_analysis_b(oc_ls, oc_hs)
    res_c = run_analysis_c(oc_ls, oc_hs, all_feats, oc15, nk, walk)
    res_d = run_analysis_d(oc_ls, oc_hs, oc15, nk, zha, w20, sk15, walk, fx)

    # Save full numeric outputs (compact JSON)
    out = {
        "runtime_s": round(time.time() - t0, 2),
        "analysis_a": res_a,
        "analysis_a_noisy_10kpc": res_a_noisy,
        "analysis_b": res_b,
        "analysis_c": res_c["features"],
        "analysis_c_summary": res_c["summary"],
        "analysis_d": res_d,
    }
    with open(os.path.join(OUT_DIR, "results.json"), "w") as f:
        json.dump(out, f, indent=2)
    # Also save per-model feature table for plotting & independent verification
    with open(os.path.join(OUT_DIR, "oc13_features.json"), "w") as f:
        json.dump({
            o: {
                eos: [
                    {"prog": m.progenitor, "xi_175": m.xi_175, **fd}
                    for m, fd in zip(oc_ls if eos == "LS220" else oc_hs, all_feats[o][eos])
                ]
                for eos in ("LS220", "HShen")
            }
            for o in ORDERINGS
        }, f, indent=2)
    print(f"\nDONE in {time.time() - t0:.1f} s -> {os.path.join(OUT_DIR, 'results.json')}")


if __name__ == "__main__":
    main()
