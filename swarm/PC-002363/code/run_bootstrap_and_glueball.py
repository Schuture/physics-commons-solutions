#!/usr/bin/env python3
"""
Phase 3: Parametric Bootstrap (N=100 vs N=250), Exact Pole-Residue Extraction,
Spurious-Pole Filtering, and Quantitative Scalar Glueball Concentration Test (1.2-2.25 GeV)
for PC-002363.

Runs strictly on <= 2 CPU cores (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1,
ProcessPoolExecutor(max_workers=2)). Reads exclusively from data/.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import sys
import json
import time
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.optimize import least_squares

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "data"))
sys.path.insert(0, SCRIPT_DIR)

from amplitudes import M_PI0, M_KS, M_JPSI, find_poles_and_residues
from model_fitting import load_datasets, CoupledChannelModel, N_JPSI, BIN_DM


def _build_model_from_spec(spec):
    df_pi, df_kk, df_sc = load_datasets(
        branch=spec.get("branch", "bb"),
        bounded_scale=spec.get("bounded_scale", 1.0),
    )
    return CoupledChannelModel(
        df_pi, df_kk, df_sc,
        nch=spec.get("nch", 3),
        np_S=spec.get("np_S", 3),
        np_D=spec.get("np_D", 3),
        n_bg=spec.get("n_bg", 1),
        n_ord=spec.get("n_ord", 4),
        sL=spec.get("sL", 0.6),
        w_mode=spec.get("w_mode", "scaled"),
        fit_D_and_phase=spec.get("fit_D_and_phase", True),
        model_type=spec.get("model_type", "kmatrix"),
        n_bw=spec.get("n_bw", 0),
        use_scattering=spec.get("use_scattering", False),
        scat_D=spec.get("scat_D", False),
        scat_m_min=spec.get("scat_m_min", 1.00),
        n_num_S=spec.get("n_num_S", 2),
        m3_S=spec.get("m3_S", None),
    )


def _sample_intensity(vals, errs, rng):
    """
    JPAC Appendix B resampling: Gamma distribution for points within 2*sigma of zero
    (strictly positive intensity), Gaussian elsewhere.
    """
    out = np.empty_like(vals)
    for i in range(len(vals)):
        v, e = float(vals[i]), float(errs[i])
        if v < 2.0 * e or v <= 0.0:
            mu = max(v, 1.0)
            k = (mu / e) ** 2
            scale = (e * e) / mu
            out[i] = rng.gamma(k, scale)
        else:
            out[i] = max(0.0, rng.normal(v, e))
    return out


def _extract_poles_with_phase(mod, theta, fast_grid=True):
    """Extract S-wave poles with complex g_K/g_pi relative phase and exact branching fractions."""
    p = mod.unpack(theta)
    is_cdd = (mod.model_type == "cdd")
    if fast_grid:
        re_grid = np.linspace(1.20, 2.48, 9)
        im_grid = np.linspace(-0.03, -0.32, 3)
        n_ms = 120
    else:
        re_grid = np.linspace(1.10, 2.55, 30)
        im_grid = np.linspace(-0.02, -0.35, 11)
        n_ms = 600
    raw = find_poles_and_residues(
        mod.masses, mod.Js_S, mod.sL,
        p["gS"], p["m2S"], p["c0S"], p["c1S"], p["c2S"], mod.n_bg,
        p["aS"], mod.w_mode, re_grid=re_grid, im_grid=im_grid,
        is_cdd=is_cdd, L0=p["L0S"], L1=p["L1S"], J_power=0
    )
    out = []
    for pl in raw:
        sp = pl["w"] ** 2
        M = pl["M_MeV"] / 1000.0
        G = pl["Gamma_MeV"] / 1000.0
        Ra = pl["p_rad"]
        brs = []
        for i, mh in enumerate((M_PI0, M_KS)):
            m_lo = max(1.0, 2.0 * mh + 1e-6)
            ms = np.linspace(m_lo, 2.5, n_ms)
            ss = ms * ms
            ps = 0.5 * np.sqrt(np.maximum(ss - 4.0 * mh * mh, 0.0))
            n_ev = np.trapezoid(ps * (np.abs(Ra[i]) ** 2) / (np.abs(sp - ss) ** 2), ms) / BIN_DM
            brs.append(float(n_ev / N_JPSI * 1e5))
        g_ratio = pl["g_had"][1] / pl["g_had"][0] if abs(pl["g_had"][0]) > 1e-12 else complex(np.nan, np.nan)
        r_Kpi_sq = float(abs(g_ratio) ** 2) if np.isfinite(abs(g_ratio)) else np.nan
        phi_Kpi_deg = float(np.degrees(np.angle(g_ratio))) if np.isfinite(abs(g_ratio)) else np.nan
        # Exact J/psi-rest-frame photon momentum k_gamma = (M_Jpsi^2 - M^2) / (2 M_Jpsi) for E1 Gamma propto k_gamma^3,
        # and exact unitarity-factorized total radiative BR(J/psi -> gamma R) = pi*(M^2 + sL)/(4*N_Jpsi*dm*M) * |g_gamma|^2
        k_gam = (M_JPSI ** 2 - M * M) / (2.0 * M_JPSI)
        out.append({
            "M_MeV": pl["M_MeV"],
            "Gamma_MeV": pl["Gamma_MeV"],
            "R_K_over_pi_phys": r_Kpi_sq,
            "phi_Kpi_deg": phi_Kpi_deg,
            "abs_g_gamma": float(abs(pl["g_gamma"])),
            "BR_pipi_1e5": brs[0],
            "BR_KK_1e5": brs[1],
            "BR_2body_1e5": brs[0] + brs[1],
            "k_gam_GeV": float(k_gam),
            "W_reduced_E1": float((brs[0] + brs[1]) / (k_gam ** 3)) if k_gam > 0.1 else 0.0,
            "W_ggam_E1": float(((M * M + mod.sL) / M) * (abs(pl["g_gamma"]) ** 2) / (k_gam ** 3)) if k_gam > 0.1 else 0.0,
        })
    out.sort(key=lambda x: x["M_MeV"])
    return out


def compute_concentration_metrics(poles, m_lo=1200.0, m_hi=2250.0, max_gamma=520.0):
    """
    Compute dominant-pole fraction C_max, Herfindahl index HHI = sum f_R^2,
    and effective resonance count N_eff = 1/HHI across physical scalar poles
    in [m_lo, m_hi] MeV with Gamma <= max_gamma MeV, under multiple gluonic models:
      - W0_raw:         raw two-body radiative yield BR(pipi) + BR(KK)
      - W0_E1:          k_gamma^{-3} J/psi-rest-frame E1 phase-space-stripped two-body yield
      - W_ggam_E1:      exact unitarity-factorized total radiative weight ((M^2+sL)/M)*|g_{gamma,R}|^2 / k_gamma^3
      - ModelA_FB_mag:  W0_E1 * cos^2(theta_mag; R_FB = 4/3)  [flavor-blind SU(3) singlet]
      - ModelA_FB_sig:  W0_E1 * cos^2(theta_signed; R_FB = 4/3)  [signed SU(3) singlet]
      - ModelB1_ChMod:  W0_E1 * cos^2(theta_mag; R = 2.75 = (4/3)(f_K/f_pi)^4) [moderate chiral]
      - ModelB2_ChStr:  W0_E1 * cos^2(theta_mag; R = 10.0) [strong Chanowitz chiral]
      - ModelA_strict:  W0_E1 * exp(-0.5 * (ln(R / (4/3)) / 0.5)^2) [sharp flavor-blind filter]
      - ModelB_strict:  W0_E1 * exp(-0.5 * (ln(R / 10.0) / 0.5)^2)  [sharp strong-chiral filter]
    """
    phys = [p for p in poles if m_lo <= p["M_MeV"] <= m_hi and (max_gamma is None or p["Gamma_MeV"] <= max_gamma)]
    if not phys:
        return None

    def cos2_mag(R, R_mod):
        if not np.isfinite(R) or R < 0:
            return 0.0
        return float(((1.0 + np.sqrt(R * R_mod)) ** 2) / ((1.0 + R) * (1.0 + R_mod)))

    def cos2_signed(R, phi_deg, R_mod):
        if not np.isfinite(R) or not np.isfinite(phi_deg):
            return 0.0
        c = np.cos(np.radians(phi_deg))
        # |1 + sqrt(R*R_mod) e^{i phi}|^2 / ((1+R)(1+R_mod))
        num = 1.0 + R * R_mod + 2.0 * np.sqrt(R * R_mod) * c
        return float(max(num, 0.0) / ((1.0 + R) * (1.0 + R_mod)))

    def log_gauss(R, R_mod, sigma_ln=0.5):
        if not np.isfinite(R) or R <= 1e-6:
            return 0.0
        return float(np.exp(-0.5 * (np.log(R / R_mod) / sigma_ln) ** 2))

    def summarize(weights):
        w = np.array(weights, dtype=np.float64)
        tot = float(np.sum(w))
        if tot <= 1e-30:
            return {"C_max": np.nan, "HHI": np.nan, "N_eff": np.nan, "dominant_M_MeV": np.nan, "shares": []}
        f = w / tot
        idx_dom = int(np.argmax(f))
        hhi = float(np.sum(f * f))
        n_eff = float(1.0 / hhi)
        return {
            "C_max": float(f[idx_dom]),
            "HHI": hhi,
            "N_eff": n_eff,
            "N_eff_over_K": float(n_eff / len(phys)),
            "dominant_M_MeV": float(phys[idx_dom]["M_MeV"]),
            "shares": [
                {"M_MeV": float(phys[i]["M_MeV"]), "Gamma_MeV": float(phys[i]["Gamma_MeV"]), "frac": float(f[i])}
                for i in range(len(phys))
            ],
        }

    w0_raw = [p["BR_2body_1e5"] for p in phys]
    w0_e1  = [p["W_reduced_E1"] for p in phys]
    w_ggam = [p["W_ggam_E1"] for p in phys]
    w_fb_mag   = [p["W_reduced_E1"] * cos2_mag(p["R_K_over_pi_phys"], 4.0 / 3.0) for p in phys]
    w_fb_sig   = [p["W_reduced_E1"] * cos2_signed(p["R_K_over_pi_phys"], p["phi_Kpi_deg"], 4.0 / 3.0) for p in phys]
    w_ch_mod   = [p["W_reduced_E1"] * cos2_mag(p["R_K_over_pi_phys"], 2.75) for p in phys]
    w_ch_str   = [p["W_reduced_E1"] * cos2_mag(p["R_K_over_pi_phys"], 10.0) for p in phys]
    w_fb_strct = [p["W_reduced_E1"] * log_gauss(p["R_K_over_pi_phys"], 4.0 / 3.0, 0.5) for p in phys]
    w_ch_strct = [p["W_reduced_E1"] * log_gauss(p["R_K_over_pi_phys"], 10.0, 0.5) for p in phys]

    return {
        "n_poles_in_window": len(phys),
        "W0_raw": summarize(w0_raw),
        "W0_E1": summarize(w0_e1),
        "W_ggam_E1": summarize(w_ggam),
        "ModelA_FB_mag": summarize(w_fb_mag),
        "ModelA_FB_signed": summarize(w_fb_sig),
        "ModelB1_ChMod_mag": summarize(w_ch_mod),
        "ModelB2_ChStr_mag": summarize(w_ch_str),
        "ModelA_FB_strict": summarize(w_fb_strct),
        "ModelB_ChStr_strict": summarize(w_ch_strct),
    }


WIDTH_CUTS = (
    ("450", 450.0),
    ("520", 520.0),
    ("600", 600.0),
    ("none", None),
)


def compute_concentration_all_cuts(poles, m_lo=1200.0, m_hi=2250.0):
    """Evaluate concentration metrics across the width-cut sweep Gamma <= 450, 520, 600 MeV and cut removed."""
    return {
        label: compute_concentration_metrics(poles, m_lo=m_lo, m_hi=m_hi, max_gamma=cut)
        for label, cut in WIDTH_CUTS
    }


def _bootstrap_worker(args):
    """Run a batch of parametric bootstrap replicas for one model on 1 CPU core."""
    model_name, spec, theta_hat, replica_indices, base_seed = args
    mod = _build_model_from_spec(spec)
    lo, hi = mod.get_bounds()
    theta_hat = np.array(theta_hat, dtype=np.float64)
    obs_hat = mod.eval_observables(theta_hat)

    records = []
    for rep_id in replica_indices:
        rng = np.random.default_rng(base_seed + 10007 * rep_id)
        # Parametric bootstrap: resample around observed data (or model prediction; JPAC uses data!)
        pi_IS_b = _sample_intensity(mod.pi_IS, mod.pi_ES, rng)
        kk_IS_b = _sample_intensity(mod.kk_IS, mod.kk_ES, rng)
        kwargs = dict(pi_IS=pi_IS_b, kk_IS=kk_IS_b)
        if mod.fit_D_and_phase:
            kwargs["pi_ID"] = _sample_intensity(mod.pi_ID, mod.pi_ED, rng)
            kwargs["kk_ID"] = _sample_intensity(mod.kk_ID, mod.kk_ED, rng)
            kwargs["pi_Ph"] = mod.pi_Ph + rng.normal(0.0, mod.pi_EPh)
            kwargs["kk_Ph"] = mod.kk_Ph + rng.normal(0.0, mod.kk_EPh)
        if mod.use_scattering:
            kwargs["sc_S_ph"] = mod.sc_S_ph + rng.normal(0.0, mod.sc_S_eph)
            kwargs["sc_S_eta"] = np.clip(mod.sc_S_eta + rng.normal(0.0, mod.sc_S_eeta), 0.05, 1.0)
            if mod.scat_D:
                kwargs["sc_D_ph"] = mod.sc_D_ph + rng.normal(0.0, mod.sc_D_eph)
                kwargs["sc_D_eta"] = np.clip(mod.sc_D_eta + rng.normal(0.0, mod.sc_D_eeta), 0.05, 1.0)

        def res_b(th):
            return mod.residuals(th, **kwargs)

        try:
            sol = least_squares(
                res_b, theta_hat, bounds=(lo, hi),
                method="trf", x_scale="jac",
                ftol=1e-5, xtol=1e-5, gtol=1e-5, max_nfev=25
            )
            chi2_b = float(2.0 * sol.cost)
            phys = mod.check_physics(sol.x, check_wide_S=False)
            is_causal = (
                abs(phys["first_sheet_winding_S"]) < 0.08
                and abs(phys["first_sheet_winding_D"]) < 0.08
            )
            if mod.use_scattering:
                obs_b = mod.eval_observables(sol.x)
                unw_err = float(np.max(np.abs((obs_b["sc_S_ph"] - obs_b["sc_S_ph"][0]) - (mod.sc_S_ph - mod.sc_S_ph[0]))))
                if unw_err > 65.0:
                    is_causal = False
            poles = _extract_poles_with_phase(mod, sol.x, fast_grid=True)
            conc_by_cut = compute_concentration_all_cuts(poles)
            records.append({
                "rep_id": rep_id,
                "chi2": chi2_b,
                "is_causal": is_causal,
                "poles": poles,
                "concentration": conc_by_cut["520"],
                "concentration_by_cut": conc_by_cut,
            })
        except Exception:
            continue
    return model_name, records


def summarize_bootstrap_clusters(base_poles, records, n_limit=None):
    """
    Cluster bootstrap poles around canonical resonance regions AND anchor poles,
    filtering out non-causal replicas and reporting survival fraction, mean, std, median, IQR.
    """
    recs = records[:n_limit] if n_limit is not None else records
    causal_recs = [r for r in recs if r["is_causal"]]
    n_tot = len(recs)
    n_causal = len(causal_recs)
    if n_causal == 0:
        return {"n_total": n_tot, "n_causal": 0}

    # Define canonical physical resonance bands in (M_lo, M_hi, max_Gamma)
    bands = [
        ("f0_1370", 1200.0, 1410.0, 500.0),
        ("f0_1500", 1410.0, 1580.0, 300.0),
        ("f0_1710", 1580.0, 1745.0, 400.0),
        ("f0_1770", 1745.0, 1875.0, 420.0),
        ("f0_1710_1770_merged", 1580.0, 1875.0, 420.0),
        ("f0_2020_2100", 1875.0, 2240.0, 520.0),
        ("f0_2330", 2240.0, 2520.0, 520.0),
    ]

    band_stats = {}
    for bname, mlo, mhi, gmax in bands:
        matched = []
        n_double = 0
        for r in causal_recs:
            in_b = [p for p in r["poles"] if mlo <= p["M_MeV"] < mhi and p["Gamma_MeV"] <= gmax]
            if len(in_b) >= 2:
                n_double += 1
            if in_b:
                # Pick strongest radiative pole in band
                best_p = max(in_b, key=lambda x: x["BR_2body_1e5"])
                matched.append(best_p)
        surv = len(matched) / n_causal
        if len(matched) >= 5:
            Ms = np.array([p["M_MeV"] for p in matched])
            Gs = np.array([p["Gamma_MeV"] for p in matched])
            Rs = np.array([p["R_K_over_pi_phys"] for p in matched if np.isfinite(p["R_K_over_pi_phys"])])
            Bpi = np.array([p["BR_pipi_1e5"] for p in matched])
            BK  = np.array([p["BR_KK_1e5"] for p in matched])
            B2  = np.array([p["BR_2body_1e5"] for p in matched])
            gg  = np.array([p["abs_g_gamma"] for p in matched if np.isfinite(p["abs_g_gamma"])])
            band_stats[bname] = {
                "survival_frac": round(surv, 4),
                "doublet_frac": round(n_double / n_causal, 4),
                "M_mean": float(np.mean(Ms)), "M_std": float(np.std(Ms, ddof=1)),
                "G_mean": float(np.mean(Gs)), "G_std": float(np.std(Gs, ddof=1)),
                "R_Kpi_median": float(np.median(Rs)) if len(Rs) else np.nan,
                "R_Kpi_iqr": [float(np.percentile(Rs, 16)), float(np.percentile(Rs, 84))] if len(Rs) else [],
                "BR_pipi_median": float(np.median(Bpi)),
                "BR_pipi_ci68": [float(np.percentile(Bpi, 16)), float(np.percentile(Bpi, 84))],
                "BR_KK_median": float(np.median(BK)),
                "BR_KK_ci68": [float(np.percentile(BK, 16)), float(np.percentile(BK, 84))],
                "BR_2body_median": float(np.median(B2)),
                "BR_2body_ci68": [float(np.percentile(B2, 16)), float(np.percentile(B2, 84))],
                "abs_ggam_median": float(np.median(gg)) if len(gg) else np.nan,
            }
        else:
            band_stats[bname] = {"survival_frac": round(surv, 4), "doublet_frac": round(n_double / n_causal, 4)}

    # Concentration metrics summary across causal replicas for every width cut
    conc_keys = [
        "W0_raw", "W0_E1", "W_ggam_E1",
        "ModelA_FB_mag", "ModelA_FB_signed",
        "ModelB1_ChMod_mag", "ModelB2_ChStr_mag",
        "ModelA_FB_strict", "ModelB_ChStr_strict",
    ]

    def _summarize_cut(cut_label):
        out_c = {}
        n_poles_list = []
        for r in causal_recs:
            cm = r["concentration_by_cut"].get(cut_label)
            if cm:
                n_poles_list.append(cm["n_poles_in_window"])
        out_c["n_poles_in_window_mean"] = float(np.mean(n_poles_list)) if n_poles_list else 0.0
        for ck in conc_keys:
            cmaxs, hhis, neffs, neff_ks, doms = [], [], [], [], []
            for r in causal_recs:
                cm = r["concentration_by_cut"].get(cut_label)
                if cm and ck in cm and np.isfinite(cm[ck]["C_max"]):
                    cmaxs.append(cm[ck]["C_max"])
                    hhis.append(cm[ck]["HHI"])
                    neffs.append(cm[ck]["N_eff"])
                    neff_ks.append(cm[ck].get("N_eff_over_K", cm[ck]["N_eff"] / max(cm["n_poles_in_window"], 1)))
                    doms.append(cm[ck]["dominant_M_MeV"])
            if cmaxs:
                cmaxs = np.array(cmaxs); hhis = np.array(hhis); neffs = np.array(neffs); neff_ks = np.array(neff_ks); doms = np.array(doms)
                out_c[ck] = {
                    "n_valid": int(len(cmaxs)),
                    "C_max_mean": float(np.mean(cmaxs)), "C_max_std": float(np.std(cmaxs, ddof=1)) if len(cmaxs) > 1 else 0.0,
                    "C_max_median": float(np.median(cmaxs)),
                    "C_max_ci68": [float(np.percentile(cmaxs, 16)), float(np.percentile(cmaxs, 84))],
                    "HHI_mean": float(np.mean(hhis)), "HHI_std": float(np.std(hhis, ddof=1)) if len(hhis) > 1 else 0.0,
                    "N_eff_mean": float(np.mean(neffs)), "N_eff_std": float(np.std(neffs, ddof=1)) if len(neffs) > 1 else 0.0,
                    "N_eff_median": float(np.median(neffs)),
                    "N_eff_ci68": [float(np.percentile(neffs, 16)), float(np.percentile(neffs, 84))],
                    "N_eff_over_K_mean": float(np.mean(neff_ks)),
                    "frac_dom_le_1875": float(np.mean(doms <= 1875.0)),
                    "frac_dom_1710_1770": float(np.mean((doms >= 1600.0) & (doms <= 1875.0))),
                    "frac_dom_2020_2100": float(np.mean((doms > 1875.0) & (doms <= 2250.0))),
                }
        return out_c

    conc_by_cut_stats = {label: _summarize_cut(label) for label, _ in WIDTH_CUTS}
    broad_poles = []
    for r in causal_recs:
        bp = [p for p in r["poles"] if 1200.0 <= p["M_MeV"] <= 2250.0 and p["Gamma_MeV"] > 520.0]
        if bp:
            broad_poles.append(max(bp, key=lambda x: x["BR_2body_1e5"]))
    broad_pole_frac = len(broad_poles) / n_causal
    broad_pole_stats = {"survival_frac": round(broad_pole_frac, 4)}
    if len(broad_poles) >= 5:
        bMs = np.array([p["M_MeV"] for p in broad_poles])
        bGs = np.array([p["Gamma_MeV"] for p in broad_poles])
        bRs = np.array([p["R_K_over_pi_phys"] for p in broad_poles if np.isfinite(p["R_K_over_pi_phys"])])
        bB2 = np.array([p["BR_2body_1e5"] for p in broad_poles])
        broad_pole_stats.update({
            "M_mean": float(np.mean(bMs)), "M_std": float(np.std(bMs, ddof=1)),
            "G_mean": float(np.mean(bGs)), "G_std": float(np.std(bGs, ddof=1)),
            "R_Kpi_median": float(np.median(bRs)) if len(bRs) else np.nan,
            "BR_2body_median": float(np.median(bB2)),
        })

    return {
        "n_total": n_tot,
        "n_causal": n_causal,
        "causal_frac": round(n_causal / n_tot, 4),
        "broad_pole_gt520_frac": round(broad_pole_frac, 4),
        "broad_pole_gt520": broad_pole_stats,
        "bands": band_stats,
        "concentration": conc_by_cut_stats["520"],
        "concentration_by_cut": conc_by_cut_stats,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--only", nargs="*", default=None,
                        help="Optional subset of model names to run and merge into existing bootstrap_glueball_results.json")
    args = parser.parse_args()

    t0 = time.time()
    abl_path = os.path.join(DATA_DIR, "ablation_results.json")
    with open(abl_path) as f:
        ablation = json.load(f)

    # Select ALL full-data (b,b) strictly unitary wide-box-causal models with chi2/dof <= 1.40
    # (preserving canonical seed ordering for the core models and appending any newly qualifying models).
    canonical_order = [
        "A1_bb_full_NP3",
        "A2_NP5",
        "A2_CDD_NP3",
        "A3_4ch",
        "A4_4pi_CDD_NP4_scat",
        "A4_4pi_NP4_scat",
        "A4_4pi_NP5_scat",
        "A4_4pi_NP6_scat",
        "A2_NP4",
        "A2_NP6",
        "A2_CDD_NP4",
        "A3_3ch_sL0",
        "A3_bg2",
    ]
    qualifying = set()
    for nm, rec in ablation.items():
        sp = rec["spec"]
        if sp.get("branch", "bb") != "bb" or not sp.get("fit_D_and_phase", True):
            continue
        if sp.get("bounded_scale", 1.0) != 1.0 or rec.get("axis") in ("Sensitivity", "Convergence"):
            continue
        if sp.get("model_type") == "bg_hybrid":
            continue
        wSw = rec["physics"].get("first_sheet_winding_S_wide")
        wide_ok = rec.get("is_wide_causal_S", rec.get("is_causal", False) and (wSw is None or abs(wSw) < 0.08))
        if wide_ok and rec["chi2_dof"] <= 1.40:
            qualifying.add(nm)
    target_models = [m for m in canonical_order if m in ablation and m in qualifying]
    for nm in ablation:
        if nm in qualifying and nm not in target_models:
            target_models.append(nm)
    out_path = os.path.join(DATA_DIR, "bootstrap_glueball_results.json")
    existing_boot = {}
    if args.only and os.path.exists(out_path):
        with open(out_path) as f:
            prev = json.load(f)
        existing_boot = prev.get("bootstrap", {})
        run_models = [m for m in target_models if m in set(args.only)]
    else:
        run_models = list(target_models)

    n_boot = 60
    print(f"Running {n_boot} parametric bootstrap replicas on {len(run_models)} models: {run_models}", flush=True)

    # First compute exact point-estimate poles (with complex phases) & concentration across all cuts for ALL ablation models
    point_concentration = {}
    for mname, mres in ablation.items():
        if mres["spec"].get("model_type") == "bg_hybrid":
            # Use already-extracted poles_S with phase=0 fallback for BW
            ps = [dict(p, phi_Kpi_deg=0.0, W_ggam_E1=0.0) for p in mres["poles_S"]]
            c_all = compute_concentration_all_cuts(ps)
            point_concentration[mname] = {"poles": ps, "concentration": c_all["520"], "concentration_by_cut": c_all}
        else:
            mod = _build_model_from_spec(mres["spec"])
            ps = _extract_poles_with_phase(mod, np.array(mres["theta"]), fast_grid=False)
            c_all = compute_concentration_all_cuts(ps)
            point_concentration[mname] = {"poles": ps, "concentration": c_all["520"], "concentration_by_cut": c_all}

    # Split each model's 250 replicas into 2 batches across 2 CPU workers (using canonical index for deterministic seed!)
    idx_map = {m: i for i, m in enumerate(target_models)}
    tasks = []
    for mname in run_models:
        idx = idx_map[mname]
        mres = ablation[mname]
        spec = mres["spec"]
        theta = mres["theta"]
        half = n_boot // 2
        tasks.append((mname, spec, theta, list(range(0, half)), 7000 + 100 * idx))
        tasks.append((mname, spec, theta, list(range(half, n_boot)), 7000 + 100 * idx))

    collected = {m: [] for m in run_models}
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(_bootstrap_worker, t) for t in tasks]
        for fut in as_completed(futs):
            mname, recs = fut.result()
            collected[mname].extend(recs)
            print(f"  Batch done for {mname}: {len(collected[mname])}/{n_boot} replicas ({time.time()-t0:.1f}s)", flush=True)

    bootstrap_summary = {}
    for mname in target_models:
        if mname not in run_models and mname in existing_boot:
            bootstrap_summary[mname] = existing_boot[mname]
            continue
        recs = sorted(collected[mname], key=lambda x: x["rep_id"])
        base_poles = point_concentration[mname]["poles"]
        s30 = summarize_bootstrap_clusters(base_poles, recs, n_limit=30)
        s60 = summarize_bootstrap_clusters(base_poles, recs, n_limit=60)
        bootstrap_summary[mname] = {
            "point_estimate": point_concentration[mname],
            "bootstrap_N30": s30,
            "bootstrap_N60": s60,
        }
        print(f"\n=== Bootstrap Summary [{mname}] (N={n_boot}, causal={s60['n_causal']}/{s60['n_total']}, broad>520={s60['broad_pole_gt520_frac']*100:.1f}%) ===", flush=True)
        for bn, bs in s60["bands"].items():
            if bs["survival_frac"] >= 0.15:
                print(
                    f"  {bn:18s}: surv={bs['survival_frac']*100:5.1f}% (dbl={bs['doublet_frac']*100:4.1f}%) | "
                    f"M={bs.get('M_mean',0):.1f}+-{bs.get('M_std',0):.1f}, G={bs.get('G_mean',0):.1f}+-{bs.get('G_std',0):.1f} | "
                    f"R_K/pi={bs.get('R_Kpi_median',0):.2f} | BR2={bs.get('BR_2body_median',0):.1f}",
                    flush=True,
                )
        for cut_lbl, _ in WIDTH_CUTS:
            cc = s60["concentration_by_cut"][cut_lbl]
            parts = []
            for ck in ("W0_raw", "W0_E1", "W_ggam_E1", "ModelB_ChStr_strict"):
                cs = cc.get(ck)
                if cs:
                    parts.append(f"{ck}: C={cs['C_max_mean']:.3f} N={cs['N_eff_mean']:.2f} (<=1875:{cs['frac_dom_le_1875']*100:.0f}%)")
            print(f"  [cut={cut_lbl:>4s}] " + " | ".join(parts), flush=True)

    out = {
        "n_boot": n_boot,
        "elapsed_s": round(time.time() - t0, 2),
        "point_concentration_all_models": point_concentration,
        "bootstrap": bootstrap_summary,
    }
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
