"""End-to-end analysis, validation, convergence checks, and plots for PC-003182.

Question: Which Gaussian log-normal primordial curvature power spectrum bump
parameters (A, k_*, Delta) that explain the NANOGrav 15-yr nanohertz GW
background at second order also produce a PBH mass function consistent with
f_PBH <= 1, microlensing limits (HSC, OGLE-HC, EROS-2, OGLE-20yr), and
ground-based GW merger bounds (LVK)?

Usage (<=2 CPU cores, <1 GB RAM, ~2-4 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/PC-003182/run_analysis.py
"""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy.integrate import quad
from scipy.stats import norm, chi2
from scipy.special import logsumexp
from scipy.interpolate import RegularGridInterpolator
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import qcd_background as qb
import sigw_pta as sp
import pbh_abundance as pa
import constraints as cs

DELTAS = [0.10, 0.25, 0.50, 0.75, 1.00, 1.50, 2.00]
PRESCRIPTIONS = [
    "TH_NL_QCD",
    "TH_NL_RD",
    "TH_LIN_QCD",
    "TH_NL_QCD_045",
    "TH_NL_QCD_055",
    "TH_NL_QCD_HYK",
    "TH_NL_QCD_noT",
    "TH_NL_QCD_K33",
    "TH_NL_QCD_soft",
    "G_NL_QCD",
    "G_LIN_QCD",
]

# 2D and 3D delta chi^2 thresholds for 68.3%, 95.45%, 99.73% CL
DC2_2D = (float(chi2.ppf(0.68268949, 2)), float(chi2.ppf(0.95449974, 2)), float(chi2.ppf(0.99730020, 2)))
DC2_3D = (float(chi2.ppf(0.68268949, 3)), float(chi2.ppf(0.95449974, 3)), float(chi2.ppf(0.99730020, 3)))


def run_validation_and_convergence(bg, lik, cset):
    out = {}
    # 1. QCD background
    out["qcd_bg"] = {
        "norm": bg.norm,
        "qcd_sigw_ref_norm": 1.0032620737,
        "norm_abs_diff": abs(bg.norm - 1.0032620737),
        "min_w": float(bg.w.min()),
        "T_min_w_GeV": float(bg.T[np.argmin(bg.w)]),
        "MH_min_w_Msun": float(bg.M_H_exact[np.argmin(bg.w)]),
        "min_cs2": float(bg.cs2.min()),
        "T_min_cs2_GeV": float(bg.T[np.argmin(bg.cs2)]),
        "MH_min_cs2_Msun": float(bg.M_H_exact[np.argmin(bg.cs2)]),
        "min_Phi": float(bg.Phi.min()),
        "MH_min_Phi_Msun": float(bg.M_H_exact[np.argmin(bg.Phi)]),
    }

    # 2. Monochromatic RD limit
    eng_rd = sp.SIGWEngine(bg, model="rd")
    om_mono = sp.omega_gw_rd_mono(eng_rd.k_bins, 1.5e7, 0.05, bg)
    mono_checks = []
    for dlt in [0.05, 0.02, 0.01]:
        om_ln = sp.omega_ln_direct_rd(eng_rd.k_bins, 1.5e7, 0.05, dlt, bg, n_t=1200, n_s=160, n_sigma=8.0)
        mono_checks.append({
            "delta": dlt,
            "bin1_ratio": float(om_ln[0] / om_mono[0]),
            "bin8_ratio": float(om_ln[7] / om_mono[7]),
            "bin10_ratio": float(om_ln[9] / om_mono[9]),
        })
    out["mono_rd_limit"] = mono_checks

    # 3. Validate BPL omega_best & NG15 shift vs 2609.29078 chains if available in .tmp
    bpl_check = {}
    tmp_dir = os.path.join(HERE, "..", "..", ".tmp", "pc003182", "QCD-SIGW", "data")
    if os.path.isdir(tmp_dir):
        for mod in ("rd", "qcd"):
            p = os.path.join(tmp_dir, f"chain_pta_bpl_{mod}.npz")
            if os.path.isfile(p):
                d = np.load(p)
                best = d["chain"][np.argmax(d["lnp"])]
                eng = sp.SIGWEngine(bg, model=mod)
                om_ours = eng.omega_bpl(best[0], best[1], best[2], best[3])
                om_ref = d["omega_best"].astype(float)
                # Also compute posterior median Shift on subsampled 4D BPL chain with our NG15 HD likelihood
                ch = d["chain"]
                idx = np.linspace(0, len(ch) - 1, 2000, dtype=int)
                ll_ours = np.array([lik(eng.omega_bpl(*ch[j])) for j in idx])
                ll_ref = d["lnp"][idx]
                w_re = np.exp(ll_ours - np.max(ll_ours))
                w_re /= w_re.sum()
                med_ours = [float(np.sum(w_re * ch[idx, c])) for c in range(2)]
                med_ref = [float(np.median(ch[:, c])) for c in range(2)]
                # Simple importance-reweighted median shift (valid since corr > 0.82)
                bpl_check[mod] = {
                    "omega_best_max_rel_err": float(np.max(np.abs(om_ours / om_ref - 1.0))),
                    "lnL_corr_with_ref": float(np.corrcoef(ll_ours, ll_ref)[0, 1]),
                    "lnL_max_ours": float(ll_ours.max()),
                    "ref_median_log10A": med_ref[0],
                    "ref_median_log10ks": med_ref[1],
                    "reweighted_mean_log10A_hd": med_ours[0],
                    "reweighted_mean_log10ks_hd": med_ours[1],
                }
    out["bpl_validation_2609_29078"] = bpl_check

    # 4. SIGW RD quadrature convergence (two doublings beyond relied grid (25,100,14))
    sigw_conv = []
    grids = [(12, 50, 7), (25, 100, 14), (25, 100, 28), (50, 200, 56), (100, 400, 112)]
    for ks_test in [1.5e7, 3.0e7]:
        for dlt in [0.10, 0.50, 1.00, 2.00]:
            ref = sp.omega_ln_direct_rd(eng_rd.k_bins, ks_test, 1.0, dlt, bg, n_t=1600, n_s=200, n_sigma=8.0)
            row = {"kstar": ks_test, "delta": dlt, "errors": {}}
            for npd, nsr, ns in grids:
                e = sp.SIGWEngine(bg, model="rd", n_per_decade=npd, n_seg_res=nsr, n_s=ns)
                om = e.omega_ln_unitA(np.array([np.log10(ks_test)]), dlt)[0]
                row["errors"][f"({npd},{nsr},{ns})"] = float(np.max(np.abs(om / ref - 1.0)))
            sigw_conv.append(row)
    out["sigw_rd_convergence"] = sigw_conv

    # 5. QCD table interpolation refinement check (deduplicate t boundary)
    d_qcd = np.load(os.path.join(HERE, "data", "kernels_ng15.npz"))
    t_raw, s_raw, I2_raw = d_qcd["t"], d_qcd["s"], d_qcd["I2bar"]
    t_u, uidx = np.unique(t_raw, return_index=True)
    I2_u = I2_raw[:, uidx, :]
    t_f = np.sort(np.unique(np.concatenate([t_u, 0.5 * (t_u[:-1] + t_u[1:])])))
    s_f = np.linspace(s_raw[0], s_raw[-1], 56)
    Tf, Sf = np.meshgrid(t_f, s_f, indexing="ij")
    wt_f = sp.trapz_weights(t_f)[:, None] * sp.trapz_weights(s_f)[None, :]
    W_f = sp.weight_ts(Tf, Sf)
    af, Hf = float(bg.a_of_eta(0.5)), float(bg.H_of_eta(0.5))
    eng_qcd = sp.SIGWEngine(bg, model="qcd")
    qcd_ref_conv = []
    for dlt in [0.10, 0.25, 0.50, 1.00, 2.00]:
        om_nat = eng_qcd.omega_ln_unitA(np.array([np.log10(3e7)]), dlt)[0]
        om_rf = np.empty(14)
        for i, k in enumerate(d_qcd["k"]):
            rgi = RegularGridInterpolator((t_u, s_raw), I2_u[i], method="linear")
            I2f = rgi((Tf, Sf))
            Lu = np.log(k * sp.u_of(Tf, Sf) / 3e7)
            Lv = np.log(k * sp.v_of(Tf, Sf) / 3e7)
            arg = -0.5 * (Lu**2 + Lv**2) / dlt**2
            pz2 = np.where(arg > -700, np.exp(np.maximum(arg, -700)), 0.0) / (2.0 * np.pi * dlt**2)
            ec = 400.0 / k
            ac, Hc = float(bg.a_of_eta(ec)), float(bg.H_of_eta(ec))
            norm_k = qb.OMEGA_R0_H2 * (ac * Hc / (af * Hf)) ** 2 / (24.0 * (Hc * ec) ** 2)
            om_rf[i] = 4.0 * norm_k * np.sum(wt_f * W_f * I2f * pz2)
        qcd_ref_conv.append({"delta": dlt, "max_rel_diff_355x14_vs_interp709x56": float(np.max(np.abs(om_nat / om_rf - 1.0)))})
    out["sigw_qcd_table_refinement"] = qcd_ref_conv

    # 6. PBH beta unit test + grid convergence (one size beyond relied (180,220,401))
    pbh_conv = []
    for nMH, nm, nk in [(90, 110, 201), (180, 220, 401), (360, 440, 801)]:
        m_obj = pa.PBHAbundanceModel(bg, n_MH=nMH, n_m=nm, n_k=nk)
        r = m_obj.compute_mass_function(0.022, 3e7, 0.50, "TH_NL_QCD")
        ev = cset.eval_all(m_obj.m_grid, r["psi_f"], r["f_PBH"])
        pbh_conv.append({
            "grid": f"({nMH},{nm},{nk})",
            "f_PBH": r["f_PBH"],
            "I_OGLE_HC": ev["I_OGLE_HC"],
            "I_OGLE20": ev["I_OGLE20"],
            "I_EROS": ev["I_EROS"],
            "R_BBH_5_100": ev["R_BBH_5_100_Gpc3yr"],
        })
    out["pbh_grid_convergence"] = pbh_conv

    pbh_std = pa.PBHAbundanceModel(bg, n_MH=180, n_m=220, n_k=401)
    r_ut = pbh_std.compute_mass_function(0.05, 3e7, 0.50, "TH_NL_QCD")
    j_m = int(np.argmax(r_ut["beta_MH"]))
    Phi_j, dth_j, sig_j = pbh_std.Phi_H[j_m], r_ut["delta_c_MH"][j_m], r_ut["sigma_c"][j_m]
    C1_lo = 2.0 * Phi_j * (1.0 - np.sqrt(1.0 - dth_j / Phi_j))
    direct_b, _ = quad(lambda c1: 4.0 * ((c1 - c1**2 / (4.0 * Phi_j)) - dth_j) ** 0.36 * norm.pdf(c1, 0.0, sig_j),
                       C1_lo, 2.0 * Phi_j, epsabs=0, epsrel=1e-9)
    out["pbh_beta_unit_test"] = {
        "MH_Msun": float(pbh_std.MH_grid[j_m]),
        "beta_mass_integral": float(r_ut["beta_MH"][j_m]),
        "beta_direct_C1_integral": float(direct_b),
        "rel_err": float(abs(r_ut["beta_MH"][j_m] / direct_b - 1.0)),
    }

    # 7. Eq. (S4)-(S6) threshold table vs Delta
    s4_tab = []
    for dlt in DELTAS:
        xm, als, dth = pa.solve_rm_and_alpha(3e7, dlt, use_transfer=True)
        s4_tab.append({"delta": dlt, "kstar_rm": xm, "alpha_s": als, "delta_th_RD": dth})
    out["egs_thresholds"] = s4_tab
    return out


def compute_pta_grids(bg, lik):
    """Evaluate 3D log-likelihood grids for RD and QCD SIGW kernels."""
    log10_ks = np.linspace(5.5, 9.5, 121)   # step 0.0333 dex
    log10_A = np.linspace(-2.4, 0.2, 131)   # step 0.0200 dex
    A_vals = 10.0 ** log10_A
    dks = log10_ks[1] - log10_ks[0]
    dA = log10_A[1] - log10_A[0]

    data = {}
    for mod in ("rd", "qcd"):
        eng = sp.SIGWEngine(bg, model=mod)
        ll_3d = np.empty((len(DELTAS), len(log10_ks), len(log10_A)), dtype=np.float64)
        for idl, dlt in enumerate(DELTAS):
            om_u = eng.omega_ln_unitA(log10_ks, dlt)  # (n_ks, 14)
            # Vectorize over A: (n_ks, n_A, 14)
            om_3 = om_u[:, None, :] * (A_vals[None, :, None] ** 2)
            ll_3d[idl] = lik(om_3)
        data[mod] = ll_3d
    return log10_ks, log10_A, dks, dA, data


def solve_A_max_obs(pbh, cset, kstar, delta, rx, ogle_mode="relaxed", ohc_weaken=1.0, o20_weaken=1.0):
    """Find largest log10(A) satisfying f_PBH <= 1, microlensing (per-survey), and GW bounds."""
    la_f1 = pbh.solve_A_for_f(1.0, kstar, delta, rx)
    if np.isnan(la_f1):
        return np.nan, np.nan, {}
    cfg_win = "gauss" if rx.startswith("G_") else "tophat"
    cfg_T = rx != "TH_NL_QCD_noT"
    cfg_qphi = rx != "TH_NL_RD"
    sig_u = pbh.sigma_c_unitA(kstar, delta, window=cfg_win, use_transfer=cfg_T, use_qcd_phi=cfg_qphi)
    dth_rd = None
    if rx in ("TH_NL_QCD", "TH_NL_RD", "TH_LIN_QCD", "TH_NL_QCD_HYK",
              "TH_NL_QCD_noT", "TH_NL_QCD_K33", "TH_NL_QCD_soft"):
        _, _, dth_rd = pa.solve_rm_and_alpha(kstar, delta, use_transfer=cfg_T)

    ogle_key = {"strict": "OGLE20_strict", "cautun": "OGLE20_cautun", "relaxed": "OGLE20_relaxed"}[ogle_mode]

    def max_ratio(la):
        r = pbh.compute_mass_function(10.0**la, kstar, delta, rx,
                                      cached_sigma_unit=sig_u, cached_dth_rd=dth_rd)
        I_hsc = cset.emf_integral("HSC", pbh.m_grid, r["psi_f"])
        I_ohc = cset.emf_integral("OGLE_HC", pbh.m_grid, r["psi_f"], weaken_factor=ohc_weaken)
        I_eros = cset.emf_integral("EROS", pbh.m_grid, r["psi_f"])
        I_o20 = cset.emf_integral(ogle_key, pbh.m_grid, r["psi_f"], weaken_factor=o20_weaken)
        I_lp = cset.emf_integral("LIGO_perturbed", pbh.m_grid, r["psi_f"])
        I_sub = cset.emf_integral("LVK_subsolar_O4a", pbh.m_grid, r["psi_f"])
        R_bbh = cs.early_binary_merger_rate(pbh.m_grid, r["psi_f"], r["f_PBH"], 5.0, 100.0, n_sub=25)
        mx = max(r["f_PBH"], I_hsc, I_ohc, I_eros, I_o20, I_lp, I_sub, R_bbh / 50.0)
        return mx, r, dict(I_HSC=I_hsc, I_OGLE_HC=I_ohc, I_EROS=I_eros, I_OGLE20=I_o20,
                           I_LIGO_pert=I_lp, I_LVK_subsolar_O4a=I_sub, R_BBH=R_bbh)

    mx_f1, r_f1, d_f1 = max_ratio(la_f1)
    if mx_f1 <= 1.0:
        return la_f1, la_f1, {"f_PBH": r_f1["f_PBH"], **d_f1, "driver": "DM"}

    # Check if already allowed at f_PBH = 1e-8
    la_lo = la_f1 - 1.2
    mx_lo, _, _ = max_ratio(la_lo)
    while mx_lo > 1.0 and la_lo > -3.5:
        la_lo -= 0.4
        mx_lo, _, _ = max_ratio(la_lo)
    if mx_lo > 1.0:
        return la_f1, np.nan, {"driver": "below_grid"}

    # Bisect to 5e-4 dex
    hi = la_f1
    lo = la_lo
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        mx, _, _ = max_ratio(mid)
        if mx <= 1.0:
            lo = mid
        else:
            hi = mid
    _, r_ok, d_ok = max_ratio(lo)
    drivers = {"DM": r_ok["f_PBH"], "HSC": d_ok["I_HSC"], "OGLE_HC": d_ok["I_OGLE_HC"],
               "EROS": d_ok["I_EROS"], "OGLE20": d_ok["I_OGLE20"],
               "LIGO_pert": d_ok["I_LIGO_pert"], "LVK_subO4a": d_ok["I_LVK_subsolar_O4a"],
               "R_BBH": d_ok["R_BBH"] / 50.0}
    dom = max(drivers, key=drivers.get)
    return la_f1, lo, {"f_PBH": r_ok["f_PBH"], **d_ok, "driver": dom}


def solve_A_max_ml_only(pbh, cset, kstar, delta, rx, ogle_mode="relaxed", ohc_weaken=1.0, o20_weaken=1.0):
    """Find largest log10(A) satisfying f_PBH <= 1 and microlensing (ignoring GW bounds)."""
    la_f1 = pbh.solve_A_for_f(1.0, kstar, delta, rx)
    cfg_win = "gauss" if rx.startswith("G_") else "tophat"
    cfg_T = rx != "TH_NL_QCD_noT"
    cfg_qphi = rx != "TH_NL_RD"
    sig_u = pbh.sigma_c_unitA(kstar, delta, window=cfg_win, use_transfer=cfg_T, use_qcd_phi=cfg_qphi)
    dth_rd = None
    if rx in ("TH_NL_QCD", "TH_NL_RD", "TH_LIN_QCD", "TH_NL_QCD_HYK",
              "TH_NL_QCD_noT", "TH_NL_QCD_K33", "TH_NL_QCD_soft"):
        _, _, dth_rd = pa.solve_rm_and_alpha(kstar, delta, use_transfer=cfg_T)
    ogle_key = {"strict": "OGLE20_strict", "cautun": "OGLE20_cautun", "relaxed": "OGLE20_relaxed"}[ogle_mode]

    def mx(la):
        r = pbh.compute_mass_function(10.0**la, kstar, delta, rx,
                                      cached_sigma_unit=sig_u, cached_dth_rd=dth_rd)
        return max(
            r["f_PBH"],
            cset.emf_integral("HSC", pbh.m_grid, r["psi_f"]),
            cset.emf_integral("OGLE_HC", pbh.m_grid, r["psi_f"], weaken_factor=ohc_weaken),
            cset.emf_integral("EROS", pbh.m_grid, r["psi_f"]),
            cset.emf_integral(ogle_key, pbh.m_grid, r["psi_f"], weaken_factor=o20_weaken),
        ), r["f_PBH"]

    if mx(la_f1)[0] <= 1.0:
        return la_f1, 1.0
    lo, hi = la_f1 - 1.0, la_f1
    while mx(lo)[0] > 1.0 and lo > -3.5:
        lo -= 0.4
    for _ in range(20):
        mid = 0.5 * (lo + hi)
        if mx(mid)[0] <= 1.0:
            lo = mid
        else:
            hi = mid
    return lo, mx(lo)[1]


def evaluate_survival(log10_ks, log10_A, ll_3d, ll_global_max, log10_ks_pbh, curves_f1, curves_obs, curves_ml=None):
    """Given PBH upper-limit curves on log10_ks_pbh, compute min delta_chi2 and max f_PBH in 2s/3s PTA regions."""
    out_by_delta = {}
    for idl, dlt in enumerate(DELTAS):
        ll = ll_3d[idl]
        dchi2_2d = -2.0 * (ll - ll.max())
        dchi2_3d = -2.0 * (ll - ll_global_max)
        la_f1_interp = np.interp(log10_ks, log10_ks_pbh, curves_f1[idl])
        la_obs_interp = np.interp(log10_ks, log10_ks_pbh, curves_obs[idl])

        mask_f1 = log10_A[None, :] <= la_f1_interp[:, None]
        mask_obs = log10_A[None, :] <= la_obs_interp[:, None]

        # Min delta_chi^2 (3D and per-Delta 2D) inside allowed regions
        dc2_f1_3d = float(np.min(np.where(mask_f1, dchi2_3d, np.inf)))
        dc2_obs_3d = float(np.min(np.where(mask_obs, dchi2_3d, np.inf)))
        dc2_f1_2d = float(np.min(np.where(mask_f1, dchi2_2d, np.inf)))
        dc2_obs_2d = float(np.min(np.where(mask_obs, dchi2_2d, np.inf)))

        # Find best surviving point (k_*, A) in obs-allowed region
        masked_ll = np.where(mask_obs, ll, -np.inf)
        bi = np.unravel_index(np.argmax(masked_ll), masked_ll.shape)
        best_obs = {
            "log10_kstar": float(log10_ks[bi[0]]),
            "log10_A": float(log10_A[bi[1]]),
            "dchi2_3d": float(dchi2_3d[bi]),
            "dchi2_2d": float(dchi2_2d[bi]),
            "A_peak_Pzeta": float((10.0**log10_A[bi[1]]) / (np.sqrt(2.0 * np.pi) * dlt)),
        }
        masked_ll_f1 = np.where(mask_f1, ll, -np.inf)
        bf = np.unravel_index(np.argmax(masked_ll_f1), masked_ll_f1.shape)
        best_f1 = {
            "log10_kstar": float(log10_ks[bf[0]]),
            "log10_A": float(log10_A[bf[1]]),
            "dchi2_3d": float(dchi2_3d[bf]),
            "dchi2_2d": float(dchi2_2d[bf]),
        }

        # Equivalent Gaussian sigma tension from 2D (fixed Delta) and 3D (joint) p-value
        def dchi2_to_sigma(dc, dof):
            if dc <= 0:
                return 0.0
            p = float(chi2.sf(dc, dof))
            if p <= 1e-16:
                return float(np.sqrt(dc))  # asymptotic
            return float(norm.isf(0.5 * p))

        rec = {
            "delta": dlt,
            "min_dchi2_f1_3d": dc2_f1_3d,
            "sigma_f1_3d": dchi2_to_sigma(dc2_f1_3d, 3),
            "min_dchi2_f1_2d": dc2_f1_2d,
            "sigma_f1_2d": dchi2_to_sigma(dc2_f1_2d, 2),
            "min_dchi2_obs_3d": dc2_obs_3d,
            "sigma_obs_3d": dchi2_to_sigma(dc2_obs_3d, 3),
            "min_dchi2_obs_2d": dc2_obs_2d,
            "sigma_obs_2d": dchi2_to_sigma(dc2_obs_2d, 2),
            "best_f1_pt": best_f1,
            "best_obs_pt": best_obs,
        }
        if curves_ml is not None:
            la_ml_i = np.interp(log10_ks, log10_ks_pbh, curves_ml[idl])
            mask_ml = log10_A[None, :] <= la_ml_i[:, None]
            dc2_ml_3d = float(np.min(np.where(mask_ml, dchi2_3d, np.inf)))
            rec["min_dchi2_ml_3d"] = dc2_ml_3d
            rec["sigma_ml_3d"] = dchi2_to_sigma(dc2_ml_3d, 3)
        out_by_delta[f"{dlt:.2f}"] = rec
    return out_by_delta


def max_fpbh_in_cl(pbh, cset, log10_ks, log10_A, ll_3d, ll_gmax, log10_ks_pbh,
                   curves_obs, rx, dchi2_cut, ogle_mode="relaxed", ohc_w=1.0, o20_w=1.0):
    """Find maximal f_PBH among all allowed points within dchi2_3d <= dchi2_cut for each Delta."""
    res = {}
    for idl, dlt in enumerate(DELTAS):
        dchi2_3d = -2.0 * (ll_3d[idl] - ll_gmax)
        la_obs_i = np.interp(log10_ks, log10_ks_pbh, curves_obs[idl])
        in_cl = (dchi2_3d <= dchi2_cut) & (log10_A[None, :] <= la_obs_i[:, None])
        if not np.any(in_cl):
            res[f"{dlt:.2f}"] = {"survives": False, "max_f_PBH": 0.0}
            continue
        # For each k_* with surviving A, evaluate at the largest allowed A (maximizes f_PBH monotonically)
        best_f = -1.0
        best_info = None
        ks_idx = np.where(np.any(in_cl, axis=1))[0]
        # Subsample up to 40 k_* values evenly for speed
        if len(ks_idx) > 40:
            ks_idx = ks_idx[np.linspace(0, len(ks_idx) - 1, 40, dtype=int)]
        for ik in ks_idx:
            ia_max = int(np.where(in_cl[ik])[0][-1])
            ks_v = 10.0 ** log10_ks[ik]
            A_v = 10.0 ** log10_A[ia_max]
            mf = pbh.compute_mass_function(A_v, ks_v, dlt, rx)
            if mf["f_PBH"] > best_f:
                ev = cset.eval_all(pbh.m_grid, mf["psi_f"], mf["f_PBH"], ogle_mode=ogle_mode)
                if not ev["pass_all"]:
                    continue
                m_pk = float(pbh.m_grid[np.argmax(mf["psi_f"])]) if mf["f_PBH"] > 0 else np.nan
                best_f = mf["f_PBH"]
                best_info = {
                    "survives": True,
                    "max_f_PBH": float(mf["f_PBH"]),
                    "log10_kstar": float(log10_ks[ik]),
                    "log10_A": float(log10_A[ia_max]),
                    "A_peak_Pzeta": float(A_v / (np.sqrt(2.0 * np.pi) * dlt)),
                    "m_peak_Msun": m_pk,
                    "dchi2_3d": float(dchi2_3d[ik, ia_max]),
                    "I_OGLE20": float(ev["I_OGLE20"]),
                    "I_EROS": float(ev["I_EROS"]),
                    "I_OGLE_HC": float(ev["I_OGLE_HC"]),
                    "I_LIGO_pert": float(ev["I_LIGO_pert"]),
                    "I_LVK_subsolar_O4a": float(ev["I_LVK_subsolar_O4a"]),
                    "ML_sum": float(ev["ML_sum"]),
                    "pass_ML_sum": bool(ev["pass_ML_sum"]),
                    "R_BBH_5_100": float(ev["R_BBH_5_100_Gpc3yr"]),
                }
        res[f"{dlt:.2f}"] = best_info
    return res


def make_figures(log10_ks, log10_A, ll_data, pbh_curves, pta_summary):
    # Figure 1: RD vs QCD posteriors for Delta = 0.1, 0.5, 1.0, 2.0
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.2), sharex=True, sharey=True)
    show_d = [0.10, 0.50, 1.00, 2.00]
    for ax, dlt in zip(axes.ravel(), show_d):
        idl = DELTAS.index(dlt)
        for mod, col, ls, lbl in [("rd", "crimson", "--", "Exact RD kernel"), ("qcd", "navy", "-", "QCD-crossover kernel")]:
            ll = ll_data[mod][idl]
            dchi2 = -2.0 * (ll - ll.max())
            ax.contour(log10_ks, log10_A, dchi2.T, levels=[DC2_2D[0], DC2_2D[1]],
                       colors=[col], linestyles=[ls, ":"], linewidths=[1.8, 1.1])
            # dummy for legend
            ax.plot([], [], color=col, ls=ls, lw=1.8, label=lbl)
        # Overlay fiducial TH_NL_QCD f_PBH=1 and full-obs upper limit
        ax.plot(pbh_curves["log10_ks_pbh"], pbh_curves["TH_NL_QCD"]["f1"][idl],
                color="black", lw=1.8, label=r"$f_{\rm PBH}=1$ (TH+NL+QCD)")
        ax.plot(pbh_curves["log10_ks_pbh"], pbh_curves["TH_NL_QCD"]["obs"][idl],
                color="darkgreen", lw=1.8, ls="-.", label=r"All bounds pass (ML+LVK)")
        ax.plot(pbh_curves["log10_ks_pbh"], pbh_curves["TH_LIN_QCD"]["f1"][idl],
                color="gray", lw=1.2, ls=":", label=r"$f_{\rm PBH}=1$ (linear $\mathcal{C}_1$)")
        ax.axhline(np.log10(0.05), color="orange", lw=0.9, ls="--", alpha=0.8)
        ax.text(5.58, np.log10(0.05) + 0.04, r"$A=0.05$ (3rd-order flag)", fontsize=7.5, color="darkorange")
        ax.set_title(rf"Log-normal width $\Delta = {dlt:.2f}$", fontsize=11)
        ax.set_xlim(5.5, 9.5)
        ax.set_ylim(-2.3, 0.2)
        ax.grid(alpha=0.25)
    for ax in axes[1, :]:
        ax.set_xlabel(r"$\log_{10}(k_* / \mathrm{Mpc}^{-1})$", fontsize=11)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$\log_{10} A$", fontsize=11)
    axes[0, 0].legend(fontsize=7.3, loc="lower right", frameon=True)
    fig.suptitle(r"NANOGrav 15-yr (14-bin HD) Log-Normal SIGW Contours (68%, 95%) vs PBH Bounds", fontsize=12.5)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(HERE, "fig1_pta_qcd_vs_rd.png"), dpi=160)
    plt.close(fig)

    # Figure 2: Tension sigma and MAP shift vs Delta (QCD vs RD)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.4))
    ds = np.array(DELTAS)
    for mod, col, mk in [("rd", "crimson", "s"), ("qcd", "navy", "o")]:
        dA_s = [pta_summary["per_delta"][mod][f"{d:.2f}"]["map_log10A"] for d in DELTAS]
        dks_s = [pta_summary["per_delta"][mod][f"{d:.2f}"]["map_log10kstar"] for d in DELTAS]
        ax1.plot(ds, dA_s, color=col, marker=mk, lw=1.8, label=f"{mod.upper()} MAP $\\log_{{10}} A$")
        ax2.plot(ds, dks_s, color=col, marker=mk, lw=1.8, label=f"{mod.upper()} MAP $\\log_{{10}} k_*$")
    ax1.set_xlabel(r"Log-normal width $\Delta$")
    ax1.set_ylabel(r"MAP $\log_{10} A$")
    ax1.set_title("Inferred Peak Amplitude vs Width")
    ax1.grid(alpha=0.3); ax1.legend()
    ax2.set_xlabel(r"Log-normal width $\Delta$")
    ax2.set_ylabel(r"MAP $\log_{10}(k_*/\mathrm{Mpc}^{-1})$")
    ax2.set_title("Inferred Peak Wavenumber vs Width")
    ax2.grid(alpha=0.3); ax2.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig2_map_shifts_vs_delta.png"), dpi=160)
    plt.close(fig)

    # Figure 3: PBH prescription systematics at Delta = 0.50 (f_PBH=1 curves vs QCD PTA contours)
    fig, ax = plt.subplots(figsize=(8.0, 5.4))
    idl = DELTAS.index(0.50)
    ll = ll_data["qcd"][idl]
    dchi2 = -2.0 * (ll - ll.max())
    cs_plt = ax.contourf(log10_ks, log10_A, dchi2.T, levels=[0, DC2_2D[0], DC2_2D[1], DC2_2D[2]],
                         colors=["#1f4e79", "#5b9bd5", "#bdd7ee"], alpha=0.55)
    ax.contour(log10_ks, log10_A, dchi2.T, levels=list(DC2_2D), colors=["navy", "royalblue", "steelblue"], linewidths=1.2)
    styles = [
        ("TH_NL_QCD", "black", "-", 2.2, r"TH + NL + EGS + QCD (fiducial)"),
        ("TH_NL_RD", "crimson", "--", 1.7, r"TH + NL + EGS + pure RD"),
        ("TH_NL_QCD_HYK", "purple", "-.", 1.5, r"TH + NL + EGS + QCD (HYK13)"),
        ("TH_NL_QCD_055", "brown", ":", 1.6, r"TH + NL + fixed $\delta_{c,\rm RD}=0.55$"),
        ("TH_NL_QCD_045", "darkorange", "--", 1.5, r"TH + NL + fixed $\delta_{c,\rm RD}=0.45$"),
        ("TH_LIN_QCD", "teal", "-", 1.5, r"TH + linear $\mathcal{C}_1$ + QCD"),
        ("TH_NL_QCD_noT", "olive", "-.", 1.4, r"TH + NL + QCD (no $T(k,r_m)$)"),
        ("G_NL_QCD", "magenta", ":", 1.8, r"Gaussian win ($\delta_c=0.18$) + NL + QCD"),
    ]
    kp = pbh_curves["log10_ks_pbh"]
    for rx, col, ls, lw, lbl in styles:
        ax.plot(kp, pbh_curves[rx]["f1"][idl], color=col, ls=ls, lw=lw, label=lbl)
    ax.plot(kp, pbh_curves["TH_NL_QCD"]["obs"][idl], color="darkgreen", ls="-", lw=2.0, label=r"Fiducial ML+LVK allowed ceiling")
    ax.set_xlim(5.5, 9.5)
    ax.set_ylim(-2.3, 0.2)
    ax.set_xlabel(r"$\log_{10}(k_* / \mathrm{Mpc}^{-1})$", fontsize=11)
    ax.set_ylabel(r"$\log_{10} A$", fontsize=11)
    ax.set_title(r"PBH Prescription Systematics ($f_{\rm PBH}=1$) vs QCD-Kernel PTA ($\Delta = 0.50$, 1/2/3$\sigma$)", fontsize=11.5)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8.0, loc="upper left", frameon=True)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_prescription_systematics.png"), dpi=160)
    plt.close(fig)


def main():
    t_start = time.time()
    print("[1/5] Solving SM QCD thermal background...")
    bg = qb.QCDBackground()
    lik = sp.NG15Likelihood()
    cset = cs.ConstraintSet()

    print("[2/5] Running validation & convergence suite...")
    val = run_validation_and_convergence(bg, lik, cset)
    with open(os.path.join(HERE, "results_validation.json"), "w") as f:
        json.dump(val, f, indent=2)
    print(f"  QCD norm diff = {val['qcd_bg']['norm_abs_diff']:.2e}; beta unit err = {val['pbh_beta_unit_test']['rel_err']:.2e}")
    for m, d in val["bpl_validation_2609_29078"].items():
        print(f"  BPL {m}: omega_best err={d['omega_best_max_rel_err']:.2e}, lnL_corr={d['lnL_corr_with_ref']:.4f}")

    print("[3/5] Scanning 3D log-normal PTA likelihoods (RD vs QCD)...")
    log10_ks, log10_A, dks, dA, ll_data = compute_pta_grids(bg, lik)
    gmax = {m: float(ll_data[m].max()) for m in ("rd", "qcd")}
    pta_summary = {"deltas": DELTAS, "dchi2_2d": DC2_2D, "dchi2_3d": DC2_3D,
                   "global_lnL_max": gmax, "delta_lnL_global_qcd_minus_rd": gmax["qcd"] - gmax["rd"],
                   "per_delta": {"rd": {}, "qcd": {}}, "shifts_qcd_minus_rd": {}}
    # Global 3D MAP and evidence (uniform priors log10A in [-2.4,0.2], log10k* in [5.5,9.5])
    vol = (log10_A[-1] - log10_A[0]) * (log10_ks[-1] - log10_ks[0])
    for mod in ("rd", "qcd"):
        bi = np.unravel_index(np.argmax(ll_data[mod]), ll_data[mod].shape)
        pta_summary[f"global_map_{mod}"] = {
            "delta": DELTAS[bi[0]],
            "log10_kstar": float(log10_ks[bi[1]]),
            "log10_A": float(log10_A[bi[2]]),
            "lnL": float(ll_data[mod][bi]),
            "A_peak_Pzeta": float((10.0**log10_A[bi[2]]) / (np.sqrt(2.0 * np.pi) * DELTAS[bi[0]])),
        }
        for idl, dlt in enumerate(DELTAS):
            ll = ll_data[mod][idl]
            bi2 = np.unravel_index(np.argmax(ll), ll.shape)
            lnZ = float(logsumexp(ll) + np.log(dks * dA / vol))
            # Marginal medians
            w = np.exp(ll - ll.max())
            w /= w.sum()
            pk = w.sum(axis=1); ck = np.cumsum(pk)
            pA = w.sum(axis=0); cA = np.cumsum(pA)
            med_ks = float(np.interp(0.5, ck, log10_ks))
            lo_ks, hi_ks = float(np.interp(0.16, ck, log10_ks)), float(np.interp(0.84, ck, log10_ks))
            med_A = float(np.interp(0.5, cA, log10_A))
            lo_A, hi_A = float(np.interp(0.16, cA, log10_A)), float(np.interp(0.84, cA, log10_A))
            # Fraction of 95% CL (2D) area with A > 0.05 (3rd-order perturbative flag)
            m95 = (-2.0 * (ll - ll.max())) <= DC2_2D[1]
            frac_gt_005 = float(np.mean(log10_A[np.where(m95)[1]] > np.log10(0.05))) if np.any(m95) else 0.0
            frac_pk_gt_01 = float(np.mean((10.0**log10_A[np.where(m95)[1]]) / (np.sqrt(2.0*np.pi)*dlt) > 0.1)) if np.any(m95) else 0.0
            pta_summary["per_delta"][mod][f"{dlt:.2f}"] = {
                "map_log10kstar": float(log10_ks[bi2[0]]),
                "map_log10A": float(log10_A[bi2[1]]),
                "lnL_max": float(ll[bi2]),
                "lnZ": lnZ,
                "med_log10kstar": med_ks, "kstar_16_84": [lo_ks, hi_ks],
                "med_log10A": med_A, "A_16_84": [lo_A, hi_A],
                "frac_95CL_A_gt_005": frac_gt_005,
                "frac_95CL_Ppeak_gt_01": frac_pk_gt_01,
            }
    for dlt in DELTAS:
        key = f"{dlt:.2f}"
        rq = pta_summary["per_delta"]["qcd"][key]
        rr = pta_summary["per_delta"]["rd"][key]
        pta_summary["shifts_qcd_minus_rd"][key] = {
            "d_map_log10A": rq["map_log10A"] - rr["map_log10A"],
            "d_map_log10kstar": rq["map_log10kstar"] - rr["map_log10kstar"],
            "d_med_log10A": rq["med_log10A"] - rr["med_log10A"],
            "d_med_log10kstar": rq["med_log10kstar"] - rr["med_log10kstar"],
            "d_lnL_max": rq["lnL_max"] - rr["lnL_max"],
            "ln_BF_qcd_over_rd": rq["lnZ"] - rr["lnZ"],
        }
        sh = pta_summary["shifts_qcd_minus_rd"][key]
        print(f"  D={dlt:4.2f}: d_med(log10A)={sh['d_med_log10A']:+.3f}, d_med(log10k*)={sh['d_med_log10kstar']:+.3f}, "
              f"d_lnL={sh['d_lnL_max']:+.3f}, lnBF={sh['ln_BF_qcd_over_rd']:+.3f}, 95%CL(A>0.05)={rq['frac_95CL_A_gt_005']:.2f}")

    print("[4/5] Computing PBH upper-limit curves across 11 prescriptions + halo variants...")
    pbh = pa.PBHAbundanceModel(bg, n_MH=180, n_m=220, n_k=401)
    log10_ks_pbh = np.linspace(5.5, 9.5, 41)  # 0.10 dex spacing
    pbh_curves = {"log10_ks_pbh": log10_ks_pbh}
    for rx in PRESCRIPTIONS:
        t1 = time.time()
        f1_mat = np.empty((len(DELTAS), len(log10_ks_pbh)))
        obs_mat = np.empty_like(f1_mat)
        ml_mat = np.empty_like(f1_mat)
        drivers_mid = []
        for idl, dlt in enumerate(DELTAS):
            for ik, lks in enumerate(log10_ks_pbh):
                ks_v = 10.0 ** lks
                if rx == "TH_NL_QCD":
                    la_f1, la_obs, info = solve_A_max_obs(pbh, cset, ks_v, dlt, rx, ogle_mode="relaxed")
                    la_ml, _ = solve_A_max_ml_only(pbh, cset, ks_v, dlt, rx, ogle_mode="relaxed")
                    if idl == 2 and ik % 5 == 0:
                        drivers_mid.append({"log10_kstar": float(lks), "log10A_f1": float(la_f1),
                                            "log10A_obs": float(la_obs), "f_PBH_obs": float(info.get("f_PBH", 0)),
                                            "driver": info.get("driver", "")})
                else:
                    la_f1, la_obs, _ = solve_A_max_obs(pbh, cset, ks_v, dlt, rx, ogle_mode="relaxed")
                    la_ml = la_obs
                f1_mat[idl, ik] = la_f1
                obs_mat[idl, ik] = la_obs
                ml_mat[idl, ik] = la_ml
        pbh_curves[rx] = {"f1": f1_mat, "obs": obs_mat, "ml": ml_mat}
        if rx == "TH_NL_QCD":
            pbh_curves["fiducial_drivers_D050"] = drivers_mid
        print(f"  {rx:15s}: done in {time.time()-t1:.1f}s | D=0.50 @ k*=1e7: log10A_f1={f1_mat[2,15]:.3f}, log10A_obs={obs_mat[2,15]:.3f}")

    # Strict OGLE + conservative 2610.30510 halo-weakened OGLE variants for fiducial TH_NL_QCD
    halo_variants = {}
    for vname, omode, ohcw, o20w in [
        ("OGLE_strict", "strict", 1.0, 1.0),
        ("OGLE_cons_2610_30510_bench", "relaxed", 3.44, 1.16),
        ("OGLE_cons_2610_30510_stress", "relaxed", 6.03, 1.16),
    ]:
        f1_m = pbh_curves["TH_NL_QCD"]["f1"]
        obs_m = np.empty_like(f1_m)
        for idl, dlt in enumerate(DELTAS):
            for ik, lks in enumerate(log10_ks_pbh):
                _, la_obs, _ = solve_A_max_obs(pbh, cset, 10.0**lks, dlt, "TH_NL_QCD",
                                               ogle_mode=omode, ohc_weaken=ohcw, o20_weaken=o20w)
                obs_m[idl, ik] = la_obs
        halo_variants[vname] = obs_m

    print("[5/5] Evaluating survival, tensions, max f_PBH in 2s/3s CL, and generating plots...")
    survival = {"rd": {}, "qcd": {}}
    for mod in ("rd", "qcd"):
        for rx in PRESCRIPTIONS:
            survival[mod][rx] = evaluate_survival(
                log10_ks, log10_A, ll_data[mod], gmax[mod],
                log10_ks_pbh, pbh_curves[rx]["f1"], pbh_curves[rx]["obs"],
                curves_ml=pbh_curves[rx]["ml"] if rx == "TH_NL_QCD" else None,
            )
    # Also halo variants on QCD + fiducial
    halo_survival = {}
    for vname, obs_m in halo_variants.items():
        halo_survival[vname] = evaluate_survival(
            log10_ks, log10_A, ll_data["qcd"], gmax["qcd"],
            log10_ks_pbh, pbh_curves["TH_NL_QCD"]["f1"], obs_m,
        )

    # Max f_PBH inside 95.45% (2s) and 99.73% (3s) 3D CL for fiducial + key alternatives
    max_fpbh_results = {}
    for mod in ("rd", "qcd"):
        max_fpbh_results[mod] = {}
        for rx in ["TH_NL_QCD", "TH_NL_RD", "TH_LIN_QCD", "TH_NL_QCD_045", "TH_NL_QCD_055", "TH_NL_QCD_HYK", "TH_NL_QCD_noT", "G_NL_QCD"]:
            max_fpbh_results[mod][rx] = {
                "cl_95_3d": max_fpbh_in_cl(pbh, cset, log10_ks, log10_A, ll_data[mod], gmax[mod],
                                           log10_ks_pbh, pbh_curves[rx]["obs"], rx, DC2_3D[1]),
                "cl_997_3d": max_fpbh_in_cl(pbh, cset, log10_ks, log10_A, ll_data[mod], gmax[mod],
                                            log10_ks_pbh, pbh_curves[rx]["obs"], rx, DC2_3D[2]),
            }

    # Save compact outputs
    results = {
        "pta_summary": pta_summary,
        "survival": survival,
        "halo_survival_qcd_fiducial": halo_survival,
        "max_fpbh_in_cl": max_fpbh_results,
        "fiducial_drivers_D050": pbh_curves["fiducial_drivers_D050"],
        "runtime_s": float(time.time() - t_start),
    }
    with open(os.path.join(HERE, "results_main.json"), "w") as f:
        json.dump(results, f, indent=2)

    # Save compact curve NPZ for independent verifier reuse
    np.savez_compressed(
        os.path.join(HERE, "data", "scan_curves.npz"),
        deltas=np.array(DELTAS),
        log10_ks=log10_ks,
        log10_A=log10_A,
        ll_rd=ll_data["rd"],
        ll_qcd=ll_data["qcd"],
        log10_ks_pbh=log10_ks_pbh,
        **{f"{rx}_f1": pbh_curves[rx]["f1"] for rx in PRESCRIPTIONS},
        **{f"{rx}_obs": pbh_curves[rx]["obs"] for rx in PRESCRIPTIONS},
        **{f"halo_{k}_obs": v for k, v in halo_variants.items()},
    )

    make_figures(log10_ks, log10_A, ll_data, pbh_curves, pta_summary)

    print(f"\nDONE in {time.time() - t_start:.1f}s! Key fiducial (TH_NL_QCD) tensions (3D dof=3):")
    for mod in ("rd", "qcd"):
        print(f"  [{mod.upper()}]")
        for dlt in DELTAS:
            s = survival[mod]["TH_NL_QCD"][f"{dlt:.2f}"]
            m95 = max_fpbh_results[mod]["TH_NL_QCD"]["cl_95_3d"][f"{dlt:.2f}"]
            m997 = max_fpbh_results[mod]["TH_NL_QCD"]["cl_997_3d"][f"{dlt:.2f}"]
            print(f"    D={dlt:4.2f}: f1_sig={s['sigma_f1_3d']:.2f} (dchi2={s['min_dchi2_f1_3d']:.2f}), "
                  f"obs_sig={s['sigma_obs_3d']:.2f} (dchi2={s['min_dchi2_obs_3d']:.2f}), "
                  f"fmax_95={m95['max_f_PBH']:.3e}, fmax_997={m997['max_f_PBH']:.3e}")


if __name__ == "__main__":
    main()
