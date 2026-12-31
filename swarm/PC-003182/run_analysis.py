"""End-to-end analysis, validation, convergence checks, and plots for PC-003182.

Question: Which Gaussian log-normal primordial curvature power spectrum bump
parameters (A, k_*, Delta) that explain the NANOGrav 15-yr nanohertz GW
background at second order also produce a PBH mass function consistent with
f_PBH <= 1, microlensing limits (HSC, OGLE-HC, EROS-2, OGLE-20yr), and
ground-based GW merger bounds (Vaskonen & Veermae 1908.09752, Kacanja et al.
O1-O4a subsolar 2602.12115 converted to 95% CL with Hutsi+21 suppression, and
LVK O1-O4a resolvable-binary bounds of Andres-Carcasona et al. 2605.15749)?

Usage (<=2 CPU cores, <1 GB RAM, ~5-8 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 submission/run_analysis.py
"""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import numpy as np
from scipy.integrate import quad
from scipy.stats import norm, chi2
from scipy.special import logsumexp
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq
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

EGS_PRESCRIPTIONS = {
    "TH_NL_QCD", "TH_NL_RD", "TH_LIN_QCD", "TH_NL_QCD_HYK",
    "TH_NL_QCD_noT", "TH_NL_QCD_K33", "TH_NL_QCD_soft",
}


def dchi2_to_sigma(dc, dof):
    if dc <= 0.0:
        return 0.0
    p = float(chi2.sf(dc, dof))
    if p <= 1e-16:
        return float(np.sqrt(dc))
    return float(norm.isf(0.5 * p))


def _rx_flags(rx):
    cfg_win = "gauss" if rx.startswith("G_") else "tophat"
    cfg_T = rx != "TH_NL_QCD_noT"
    cfg_qphi = rx != "TH_NL_RD"
    return cfg_win, cfg_T, cfg_qphi


def _get_dth_rd(rx, delta):
    if rx in EGS_PRESCRIPTIONS:
        _, cfg_T, _ = _rx_flags(rx)
        _, _, dth_rd = pa.solve_rm_and_alpha(1e7, delta, use_transfer=cfg_T)
        return dth_rd
    return None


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
    tmp_dir = os.path.join(HERE, "..", ".tmp", "pc003182", "QCD-SIGW", "data")
    if not os.path.isdir(tmp_dir):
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
                ch = d["chain"]
                idx = np.linspace(0, len(ch) - 1, 2000, dtype=int)
                ll_ours = np.array([lik(eng.omega_bpl(*ch[j])) for j in idx])
                ll_ref = d["lnp"][idx]
                w_re = np.exp(ll_ours - np.max(ll_ours))
                w_re /= w_re.sum()
                med_ours = [float(np.sum(w_re * ch[idx, c])) for c in range(2)]
                med_ref = [float(np.median(ch[:, c])) for c in range(2)]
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

    # 5. QCD table interpolation refinement check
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
        ev = cset.eval_all(m_obj.m_grid, r["psi_f"], r["f_PBH"], o4a_mode="agnostic_env", subsolar_mode="kacanja_95_pair")
        pbh_conv.append({
            "grid": f"({nMH},{nm},{nk})",
            "f_PBH": r["f_PBH"],
            "I_OGLE_HC": ev["I_OGLE_HC"],
            "I_OGLE20": ev["I_OGLE20"],
            "I_EROS": ev["I_EROS"],
            "R_Kacanja_subO4a": ev["R_Kacanja_subO4a"],
            "R_O4a_2605": ev["R_O4a_2605"],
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

    # 8. O4a (arXiv:2605.15749) moment identity & digitized anchor checks
    m_test = np.geomspace(1e-5, 1e4, 2000)
    mc_t, sig_t = 2.0, 0.6
    psi_t = np.exp(-0.5 * (np.log(m_test / mc_t) / sig_t) ** 2) / (np.sqrt(2.0 * np.pi) * sig_t)
    mom_t = cs.mass_function_moments(m_test, psi_t, 1.0)
    m_mean_exact = mc_t * np.exp(-0.5 * sig_t**2)
    out["o4a_2605_validation"] = {
        "ln_m_mean_rel_err": abs(mom_t["m_mean_Msun"] / m_mean_exact - 1.0),
        "ln_sigma_rel_err": abs(mom_t["sigma_ln"] / sig_t - 1.0),
        "anchors": {
            mode: {
                f"m={mt},s={st}": cset.o4a_2605_fmax(mt, st, mode=mode)
                for mt in (0.6, 1.0, 2.0, 10.0, 100.0)
                for st in (0.0, 0.6, 1.0, 1.5)
            }
            for mode in ("astro", "sml", "agnostic_env")
        },
    }

    # 9. Kacanja et al. (2026, arXiv:2602.12115) rate-to-f_tilde reconstruction & pair-integrated mono test
    ft90_pub = np.array(cset.kac_conversion_summary["ftilde_90_published"])
    R_ch_chk = np.array([cs.rate_chen_huang_mono(ft90_pub[i], cset.kac_M_eq[i]) for i in range(len(ft90_pub))])
    m_fine = np.geomspace(1e-2, 1e2, 2001)
    wm_f = cs._trapz_lnm_weights(m_fine)
    mono_errs = []
    for m0 in (0.2297, 0.4020, 0.8041):
        j = int(np.argmin(np.abs(m_fine - m0)))
        m_j = float(m_fine[j])
        psi_d = np.zeros_like(m_fine)
        psi_d[j] = 0.01 / wm_f[j]
        N2_d, N3_d = cset.kacanja_pair_ndet(m_fine, psi_d, 0.01, include_3body=True)
        Mc_j = m_j * (2.0 ** (-0.2))
        vt_j = float(np.exp(np.interp(np.log(Mc_j), np.log(cset.kac_Mc), np.log(cset.kac_VT))))
        N2_ex = vt_j * cs.rate_hutsi_2body_mono(0.01, m_j)
        N3_ex = vt_j * cs.rate_vaskonen_3body_mono(0.01, m_j)
        mono_errs.append({
            "m_Msun": m_j,
            "N2_rel_err": float(abs(N2_d / N2_ex - 1.0)),
            "N3_rel_err": float(abs(N3_d / N3_ex - 1.0)),
        })
    out["kacanja_2602_validation"] = {
        "cl95_over_cl90_rate_factor": cs.CL95_OVER_CL90,
        "cl95_over_cl90_f_asymp_factor": cs.CL95_OVER_CL90 ** (37.0 / 53.0),
        "published_ftilde90_vs_R_CH_max_rel_err": float(np.max(np.abs(R_ch_chk / cset.kac_R90 - 1.0))),
        "pair_ndet_monochromatic_limit": mono_errs,
        "conversion_table": cset.kac_conversion_summary,
    }
    return out


def compute_pta_grids(bg, lik):
    """Evaluate 3D log-likelihood grids for RD and QCD SIGW kernels + continuous MAP refinement."""
    log10_ks = np.linspace(5.5, 9.5, 121)   # step 0.0333 dex
    log10_A = np.linspace(-2.4, 0.2, 131)   # step 0.0200 dex
    A_vals = 10.0 ** log10_A
    dks = log10_ks[1] - log10_ks[0]
    dA = log10_A[1] - log10_A[0]

    engines = {"rd": sp.SIGWEngine(bg, model="rd"), "qcd": sp.SIGWEngine(bg, model="qcd")}
    data = {}
    fine_map_per_delta = {"rd": {}, "qcd": {}}
    for mod in ("rd", "qcd"):
        eng = engines[mod]
        ll_3d = np.empty((len(DELTAS), len(log10_ks), len(log10_A)), dtype=np.float64)
        for idl, dlt in enumerate(DELTAS):
            om_u = eng.omega_ln_unitA(log10_ks, dlt)  # (n_ks, 14)
            om_3 = om_u[:, None, :] * (A_vals[None, :, None] ** 2)
            ll_3d[idl] = lik(om_3)
            # Fine continuous refinement around grid MAP
            bi = np.unravel_index(np.argmax(ll_3d[idl]), ll_3d[idl].shape)
            ks_lo = max(5.5, float(log10_ks[bi[0]]) - 0.05)
            ks_hi = min(9.5, float(log10_ks[bi[0]]) + 0.05)
            A_lo = max(-2.4, float(log10_A[bi[1]]) - 0.04)
            A_hi = min(0.2, float(log10_A[bi[1]]) + 0.04)
            ks_f = np.linspace(ks_lo, ks_hi, 51)
            A_f = np.linspace(A_lo, A_hi, 81)
            ll_f = lik(eng.omega_ln_unitA(ks_f, dlt)[:, None, :] * (10.0 ** A_f[None, :, None]) ** 2)
            bf = np.unravel_index(np.argmax(ll_f), ll_f.shape)
            fine_map_per_delta[mod][f"{dlt:.2f}"] = {
                "log10_kstar": float(ks_f[bf[0]]),
                "log10_A": float(A_f[bf[1]]),
                "lnL_max": float(ll_f[bf]),
            }
        data[mod] = ll_3d
    return log10_ks, log10_A, dks, dA, data, engines, fine_map_per_delta


def solve_f1_fast(pbh, kstar, delta, rx, sig_u, dth_rd, la_hint=None, xtol=1e-4):
    """Find log10(A) giving f_PBH = 1.0 using cached sigma_c_unitA and dth_rd."""
    def g(la):
        mf = pbh.compute_mass_function(10.0**la, kstar, delta, rx,
                                       cached_sigma_unit=sig_u, cached_dth_rd=dth_rd)
        return np.log10(max(mf["f_PBH"], 1e-300))

    if la_hint is not None and np.isfinite(la_hint):
        lo, hi = float(la_hint) - 0.12, float(la_hint) + 0.12
        while g(lo) > 0.0 and lo > -4.0:
            hi = lo
            lo -= 0.25
        while g(hi) < 0.0 and hi < 0.7:
            lo = hi
            hi += 0.25
    else:
        lo, hi = -4.0, 0.3
        if g(lo) > 0.0:
            return lo
        if g(hi) < 0.0:
            hi = 0.7
    if g(lo) > 0.0 or g(hi) < 0.0:
        return np.nan
    return float(brentq(g, lo, hi, xtol=xtol))


def solve_A_limit_fast(pbh, cset, kstar, delta, rx, sig_u=None, dth_rd=None,
                       la_hi_hint=None, la_guess=None, ogle_mode="relaxed",
                       ohc_weaken=1.0, o20_weaken=1.0, o4a_mode="agnostic_env",
                       subsolar_mode="kacanja_95_pair", ml_rule="per",
                       include_gw=True, xtol=1e-5):
    """Solve continuously for largest log10(A) satisfying all active constraints (ratio <= 1)."""
    cfg_win, cfg_T, cfg_qphi = _rx_flags(rx)
    if sig_u is None:
        sig_u = pbh.sigma_c_unitA(kstar, delta, window=cfg_win, use_transfer=cfg_T, use_qcd_phi=cfg_qphi)
    if dth_rd is None:
        dth_rd = _get_dth_rd(rx, delta)

    def ratio_at(la):
        mf = pbh.compute_mass_function(10.0**la, kstar, delta, rx,
                                       cached_sigma_unit=sig_u, cached_dth_rd=dth_rd)
        return cset.fast_max_ratio(
            pbh.m_grid, mf["psi_f"], mf["f_PBH"],
            ogle_mode=ogle_mode, ohc_weaken=ohc_weaken, o20_weaken=o20_weaken,
            o4a_mode=o4a_mode, subsolar_mode=subsolar_mode, ml_rule=ml_rule,
            include_gw=include_gw, include_rbbh=include_gw,
        )

    if la_guess is not None and np.isfinite(la_guess):
        la_lo = float(la_guess) - 0.04
        la_hi = float(la_guess) + 0.04
        r_hi = ratio_at(la_hi)
        while r_hi <= 1.0 and la_hi < 0.5:
            la_lo = la_hi
            la_hi += 0.15
            r_hi = ratio_at(la_hi)
        if r_hi <= 1.0:
            return float(la_hi)
        r_lo = ratio_at(la_lo)
        while r_lo > 1.0 and la_lo > -3.5:
            la_hi = la_lo
            la_lo -= 0.15
            r_lo = ratio_at(la_lo)
        if r_lo > 1.0:
            return np.nan
    else:
        if la_hi_hint is None or np.isnan(la_hi_hint):
            la_hi = solve_f1_fast(pbh, kstar, delta, rx, sig_u, dth_rd)
            if np.isnan(la_hi):
                return np.nan
        else:
            la_hi = float(la_hi_hint)
        r_hi = ratio_at(la_hi)
        if r_hi <= 1.0:
            return la_hi
        la_lo = la_hi - 0.25
        r_lo = ratio_at(la_lo)
        while r_lo > 1.0 and la_lo > -3.5:
            la_hi = la_lo
            la_lo -= 0.35
            r_lo = ratio_at(la_lo)
        if r_lo > 1.0:
            return np.nan

    def g(la):
        return np.log10(max(ratio_at(la), 1e-300))

    try:
        root = float(brentq(g, la_lo, la_hi, xtol=xtol))
    except Exception:
        lo, hi = la_lo, la_hi
        for _ in range(26):
            mid = 0.5 * (lo + hi)
            if ratio_at(mid) <= 1.0:
                lo = mid
            else:
                hi = mid
        root = lo

    while ratio_at(root) > 1.0 and root > -3.5:
        root -= max(xtol, 2e-6)
    return float(root)


def solve_pta_cl_bracket(eng, lik, gmax, lks, delta, dchi2_cut, lA_scan=None):
    """Find exact continuous [la_lo, la_hi] inside [-2.4, 0.2] where dchi2_3d(lks, la) <= dchi2_cut."""
    if lA_scan is None:
        lA_scan = np.linspace(-2.4, 0.2, 521)
    omu = eng.omega_ln_unitA(np.array([lks]), delta)[0]
    vals = -2.0 * (lik(omu[None, :] * (10.0**lA_scan[:, None]) ** 2) - gmax) - dchi2_cut
    idx = np.where(vals <= 0.0)[0]
    if len(idx) == 0:
        return None, None, omu

    def g_pta(la):
        return -2.0 * (float(lik(omu * (10.0**la) ** 2)) - gmax) - dchi2_cut

    i0, i1 = int(idx[0]), int(idx[-1])
    la_lo = float(brentq(g_pta, lA_scan[i0 - 1], lA_scan[i0], xtol=1e-7)) if i0 > 0 else float(lA_scan[0])
    la_hi = float(brentq(g_pta, lA_scan[i1], lA_scan[i1 + 1], xtol=1e-7)) if i1 < len(lA_scan) - 1 else float(lA_scan[-1])
    if g_pta(la_lo) > 0.0:
        la_lo = min(la_hi, la_lo + 1e-6)
    if g_pta(la_hi) > 0.0:
        la_hi = max(la_lo, la_hi - 1e-6)
    if la_lo > la_hi or g_pta(la_lo) > 0.0:
        return None, None, omu
    return la_lo, la_hi, omu


def evaluate_min_tension_continuous(pbh, cset, eng, lik, gmax, ll_max_2d, delta, rx,
                                    log10_ks_coarse, curve_coarse,
                                    mode="obs", o4a_mode="agnostic_env",
                                    subsolar_mode="kacanja_95_pair", ogle_mode="relaxed",
                                    ohc_weaken=1.0, o20_weaken=1.0, ml_rule="per"):
    """Solve continuously for min dchi2 (3D & 2D) inside the allowed region A <= A_lim(k_*)."""
    cfg_win, cfg_T, cfg_qphi = _rx_flags(rx)
    dth_rd = _get_dth_rd(rx, delta)
    lA_fine = np.linspace(-2.4, 0.2, 261)

    # Coarse estimate on 0.05 dex grid using interpolated curve to identify active k_* region
    ks_probe = np.linspace(5.5, 9.5, 81)
    lim_probe = np.interp(ks_probe, log10_ks_coarse, curve_coarse)
    om_probe = eng.omega_ln_unitA(ks_probe, delta)
    ll_probe = lik(om_probe[:, None, :] * (10.0**lA_fine[None, :, None]) ** 2)
    mask_p = lA_fine[None, :] <= np.minimum(lim_probe[:, None], 0.2)
    dc2_p = np.where(mask_p, -2.0 * (ll_probe - gmax), np.inf)
    min_per_k = np.min(dc2_p, axis=1)
    min_c = float(np.min(min_per_k))
    act_idx = np.where(min_per_k <= min_c + 4.5)[0]
    i_lo = max(0, int(act_idx[0]) - 2)
    i_hi = min(len(ks_probe) - 1, int(act_idx[-1]) + 2)
    scan_ks = ks_probe[i_lo : i_hi + 1]

    def eval_at_lks(lks):
        ks_v = 10.0**lks
        sig_u = pbh.sigma_c_unitA(ks_v, delta, window=cfg_win, use_transfer=cfg_T, use_qcd_phi=cfg_qphi)
        guess = float(np.interp(lks, log10_ks_coarse, curve_coarse))
        if mode == "f1":
            la_lim = solve_f1_fast(pbh, ks_v, delta, rx, sig_u, dth_rd, la_hint=guess, xtol=1e-5)
        elif mode == "ml":
            la_lim = solve_A_limit_fast(pbh, cset, ks_v, delta, rx, sig_u=sig_u, dth_rd=dth_rd,
                                        la_guess=guess, ogle_mode=ogle_mode, ohc_weaken=ohc_weaken,
                                        o20_weaken=o20_weaken, o4a_mode="none", subsolar_mode="none",
                                        ml_rule=ml_rule, include_gw=False, xtol=2e-5)
        else:
            la_lim = solve_A_limit_fast(pbh, cset, ks_v, delta, rx, sig_u=sig_u, dth_rd=dth_rd,
                                        la_guess=guess, ogle_mode=ogle_mode, ohc_weaken=ohc_weaken,
                                        o20_weaken=o20_weaken, o4a_mode=o4a_mode, subsolar_mode=subsolar_mode,
                                        ml_rule=ml_rule, include_gw=True, xtol=2e-5)
        if np.isnan(la_lim) or la_lim < -2.4:
            return np.inf, np.nan, np.nan
        la_cap = min(la_lim, 0.2)
        omu = eng.omega_ln_unitA(np.array([lks]), delta)[0]
        las = np.linspace(-2.4, la_cap, 50)
        lls = lik(omu[None, :] * (10.0**las[:, None]) ** 2)
        j = int(np.argmax(lls))
        best_ll = float(lls[j])
        best_la = float(las[j])
        if 0 < j < len(las) - 1:
            las2 = np.linspace(las[j - 1], las[j + 1], 21)
            lls2 = lik(omu[None, :] * (10.0**las2[:, None]) ** 2)
            j2 = int(np.argmax(lls2))
            if float(lls2[j2]) > best_ll:
                best_ll = float(lls2[j2])
                best_la = float(las2[j2])
        return -2.0 * (best_ll - gmax), best_la, -2.0 * (best_ll - ll_max_2d)

    vals = []
    for lks in scan_ks:
        dc3, la_b, dc2 = eval_at_lks(float(lks))
        vals.append((float(lks), dc3, la_b, dc2))
    # Refine around top 2 local minima (step 0.0125 dex, then zoom 0.003 dex)
    order = np.argsort([v[1] for v in vals])
    best = vals[order[0]]
    for idx in order[:2]:
        if not np.isfinite(vals[idx][1]):
            continue
        a = scan_ks[max(0, idx - 1)]
        b = scan_ks[min(len(scan_ks) - 1, idx + 1)]
        sub_ks = np.linspace(a, b, 9)
        sub_best = None
        for lks_f in sub_ks:
            dc3, la_b, dc2 = eval_at_lks(float(lks_f))
            if sub_best is None or dc3 < sub_best[1]:
                sub_best = (float(lks_f), dc3, la_b, dc2)
            if dc3 < best[1]:
                best = (float(lks_f), dc3, la_b, dc2)
        if sub_best is not None and np.isfinite(sub_best[1]):
            k_mid = sub_best[0]
            for lks_f2 in np.linspace(max(5.5, k_mid - 0.0125), min(9.5, k_mid + 0.0125), 7):
                dc3, la_b, dc2 = eval_at_lks(float(lks_f2))
                if dc3 < best[1]:
                    best = (float(lks_f2), dc3, la_b, dc2)

    lks_b, dc3_b, la_b, dc2_b = best
    return {
        "min_dchi2_3d": float(dc3_b),
        "sigma_3d": dchi2_to_sigma(dc3_b, 3),
        "min_dchi2_2d": float(dc2_b),
        "sigma_2d": dchi2_to_sigma(dc2_b, 2),
        "best_pt": {
            "log10_kstar": float(lks_b),
            "log10_A": float(la_b),
            "dchi2_3d": float(dc3_b),
            "dchi2_2d": float(dc2_b),
            "A_peak_Pzeta": float((10.0**la_b) / (np.sqrt(2.0 * np.pi) * delta)) if np.isfinite(la_b) else np.nan,
        },
    }


def max_fpbh_in_cl_continuous(pbh, cset, eng, lik, gmax, delta, rx, dchi2_cut,
                              o4a_mode="agnostic_env", subsolar_mode="kacanja_95_pair",
                              ogle_mode="relaxed", ohc_weaken=1.0, o20_weaken=1.0,
                              ml_rule="per", hint_lks=None):
    """Find exact continuous maximum f_PBH inside dchi2_3d(k_*, A) <= dchi2_cut & pass_all."""
    lks_dense = np.linspace(5.5, 9.5, 401)
    lA_scan = np.linspace(-2.4, 0.2, 521)
    om_u = eng.omega_ln_unitA(lks_dense, delta)
    ll_grid = lik(om_u[:, None, :] * (10.0**lA_scan[None, :, None]) ** 2)
    dc2_grid = -2.0 * (ll_grid - gmax)
    ks_active = np.where(np.any(dc2_grid <= dchi2_cut, axis=1))[0]
    if len(ks_active) == 0:
        return {"survives": False, "max_f_PBH": 0.0}

    cfg_win, cfg_T, cfg_qphi = _rx_flags(rx)
    dth_rd = _get_dth_rd(rx, delta)

    def eval_at_lks(lks):
        la_lo, la_hi, omu = solve_pta_cl_bracket(eng, lik, gmax, lks, delta, dchi2_cut, lA_scan)
        if la_lo is None:
            return 0.0, None, np.inf
        ks_v = 10.0**lks
        sig_u = pbh.sigma_c_unitA(ks_v, delta, window=cfg_win, use_transfer=cfg_T, use_qcd_phi=cfg_qphi)

        def ratio_at(la):
            mf = pbh.compute_mass_function(10.0**la, ks_v, delta, rx,
                                           cached_sigma_unit=sig_u, cached_dth_rd=dth_rd)
            r = cset.fast_max_ratio(
                pbh.m_grid, mf["psi_f"], mf["f_PBH"],
                ogle_mode=ogle_mode, ohc_weaken=ohc_weaken, o20_weaken=o20_weaken,
                o4a_mode=o4a_mode, subsolar_mode=subsolar_mode, ml_rule=ml_rule,
                include_gw=True, include_rbbh=True,
            )
            return r, mf

        r_lo, mf_lo = ratio_at(la_lo)
        if r_lo > 1.0:
            return 0.0, None, r_lo

        r_hi, mf_hi = ratio_at(la_hi)
        if r_hi <= 1.0:
            la_b, mf_b = la_hi, mf_hi
        else:
            def g(la):
                return np.log10(max(ratio_at(la)[0], 1e-300))
            try:
                la_b = float(brentq(g, la_lo, la_hi, xtol=1e-6))
            except Exception:
                lo, hi = la_lo, la_hi
                for _ in range(28):
                    mid = 0.5 * (lo + hi)
                    if ratio_at(mid)[0] <= 1.0:
                        lo = mid
                    else:
                        hi = mid
                la_b = lo
            r_chk, mf_b = ratio_at(la_b)
            while r_chk > 1.0 and la_b > la_lo:
                la_b = max(la_lo, la_b - 2e-6)
                r_chk, mf_b = ratio_at(la_b)

        dc2_val = -2.0 * (float(lik(omu * (10.0**la_b) ** 2)) - gmax)
        return float(mf_b["f_PBH"]), (float(lks), float(la_b), mf_b, float(dc2_val)), r_lo

    # Coarse 0.025 dex scan across the full PTA-active k_* interval (+ hint_lks if given)
    k0 = float(lks_dense[ks_active[0]])
    k1 = float(lks_dense[ks_active[-1]])
    cand = list(np.arange(k0, k1 + 1e-9, 0.025))
    if hint_lks is not None and np.isfinite(hint_lks) and k0 <= hint_lks <= k1:
        cand.append(float(hint_lks))
        cand.append(max(k0, float(hint_lks) - 0.01))
        cand.append(min(k1, float(hint_lks) + 0.01))
    cand = np.unique(np.round(cand, 6))

    scan_res = []
    best_f = 0.0
    best_pack = None
    for lks in cand:
        fv, pack, r_lo = eval_at_lks(float(lks))
        scan_res.append((float(lks), fv, r_lo))
        if fv > best_f:
            best_f, best_pack = fv, pack

    if best_f <= 0.0:
        return {"survives": False, "max_f_PBH": 0.0}

    # Refine 1: exact boundary crossings where feasibility (r_lo <= 1) flips
    for i in range(len(scan_res) - 1):
        k_a, f_a, ra = scan_res[i]
        k_b, f_b, rb = scan_res[i + 1]
        if (f_a > 0.0) != (f_b > 0.0):
            # Bisect to find exact feasible edge to <1e-5 dex
            k_ok, k_bad = (k_a, k_b) if f_a > 0.0 else (k_b, k_a)
            for _ in range(16):
                km = 0.5 * (k_ok + k_bad)
                fm, pm, _ = eval_at_lks(km)
                if fm > 0.0:
                    k_ok = km
                    if fm > best_f:
                        best_f, best_pack = fm, pm
                else:
                    k_bad = km

    # Refine 2: fine grid around top 3 feasible peaks
    fs_arr = np.array([x[1] for x in scan_res])
    top_idx = np.argsort(fs_arr)[-3:]
    for idx in top_idx:
        if fs_arr[idx] <= 0.0:
            continue
        a = scan_res[max(0, idx - 1)][0]
        b = scan_res[min(len(scan_res) - 1, idx + 1)][0]
        sub_ks = np.linspace(a, b, 21)
        sub_best_i = -1
        sub_best_f = 0.0
        for j, lks_f in enumerate(sub_ks):
            fv, pack, _ = eval_at_lks(float(lks_f))
            if fv > sub_best_f:
                sub_best_f, sub_best_i = fv, j
            if fv > best_f:
                best_f, best_pack = fv, pack
        # Second-level zoom (step ~2e-4 dex)
        if sub_best_i >= 0:
            a2 = sub_ks[max(0, sub_best_i - 1)]
            b2 = sub_ks[min(len(sub_ks) - 1, sub_best_i + 1)]
            for lks_f2 in np.linspace(a2, b2, 13):
                fv, pack, _ = eval_at_lks(float(lks_f2))
                if fv > best_f:
                    best_f, best_pack = fv, pack

    # Final strict verification with full eval_all()
    lks_b, la_b, mf_b, dc2_b = best_pack
    ev = cset.eval_all(pbh.m_grid, mf_b["psi_f"], mf_b["f_PBH"],
                       ogle_mode=ogle_mode, ohc_weaken=ohc_weaken, o20_weaken=o20_weaken,
                       o4a_mode=o4a_mode, subsolar_mode=subsolar_mode, ml_rule=ml_rule)
    # Guard against tiny n_sub=25 vs 40 or rounding difference
    if not ev["pass_all"] or dc2_b > dchi2_cut:
        la_lo, la_hi, omu = solve_pta_cl_bracket(eng, lik, gmax, lks_b, delta, dchi2_cut, lA_scan)
        sig_u = pbh.sigma_c_unitA(10.0**lks_b, delta, window=cfg_win, use_transfer=cfg_T, use_qcd_phi=cfg_qphi)
        la_try = min(la_b, la_hi)
        for _ in range(30):
            mf_b = pbh.compute_mass_function(10.0**la_try, 10.0**lks_b, delta, rx,
                                             cached_sigma_unit=sig_u, cached_dth_rd=dth_rd)
            ev = cset.eval_all(pbh.m_grid, mf_b["psi_f"], mf_b["f_PBH"],
                               ogle_mode=ogle_mode, ohc_weaken=ohc_weaken, o20_weaken=o20_weaken,
                               o4a_mode=o4a_mode, subsolar_mode=subsolar_mode, ml_rule=ml_rule)
            dc2_b = -2.0 * (float(lik(omu * (10.0**la_try) ** 2)) - gmax)
            if ev["pass_all"] and dc2_b <= dchi2_cut:
                la_b = la_try
                break
            la_try -= 5e-6
        assert ev["pass_all"] and dc2_b <= dchi2_cut + 1e-6, (
            f"Strict verification failed for {rx} D={delta}: pass={ev['pass_all']}, dc2={dc2_b}"
        )

    drivers = {
        "DM": ev["f_PBH"],
        "HSC": ev["I_HSC"],
        "OGLE_HC": ev["I_OGLE_HC"],
        "EROS": ev["I_EROS"],
        "OGLE20": ev["I_OGLE20"],
        "LIGO_pert": ev["I_LIGO_pert"],
        "Kacanja_subO4a": ev["R_Kacanja_subO4a"],
        "LVK_O4a_2605": ev["R_O4a_2605"],
        "R_BBH": ev["R_BBH_5_100_Gpc3yr"] / 50.0,
    }
    if ml_rule == "sum":
        drivers["ML_sum"] = ev["ML_sum"]
    dom = max(drivers, key=drivers.get)

    A_v = 10.0**la_b
    return {
        "survives": True,
        "max_f_PBH": float(ev["f_PBH"]),
        "log10_kstar": float(lks_b),
        "log10_A": float(la_b),
        "A_peak_Pzeta": float(A_v / (np.sqrt(2.0 * np.pi) * delta)),
        "m_peak_Msun": float(ev["m_peak_Msun"]),
        "m_mean_Msun": float(ev["m_mean_Msun"]),
        "sigma_ln": float(ev["sigma_ln"]),
        "f_06_100": float(ev["f_06_100"]),
        "f_14_100": float(ev["f_14_100"]),
        "dchi2_3d": float(dc2_b),
        "I_HSC": float(ev["I_HSC"]),
        "I_OGLE_HC": float(ev["I_OGLE_HC"]),
        "I_EROS": float(ev["I_EROS"]),
        "I_OGLE20": float(ev["I_OGLE20"]),
        "I_LIGO_pert": float(ev["I_LIGO_pert"]),
        "R_Kacanja_subO4a": float(ev["R_Kacanja_subO4a"]),
        "N_det_Kacanja_2b": float(ev["N_det_Kacanja_2b"]),
        "N_det_Kacanja_3b": float(ev["N_det_Kacanja_3b"]),
        "R_Kacanja_pair_23b": float(ev["R_Kacanja_pair_23b"]),
        "I_Kacanja_95_h21_23b": float(ev["I_Kacanja_95_h21_23b"]),
        "I_Kacanja_95_ch": float(ev["I_Kacanja_95_ch"]),
        "I_Kacanja_90_raw": float(ev["I_Kacanja_90_raw"]),
        "R_O4a_2605": float(ev["R_O4a_2605"]),
        "R_O4a_2605_astro": float(ev["R_O4a_2605_astro"]),
        "R_O4a_2605_sml": float(ev["R_O4a_2605_sml"]),
        "I_O4a_2605_emf_06_100": float(ev["I_O4a_2605_emf_06_100"]),
        "ML_max": float(ev["ML_max"]),
        "ML_sum": float(ev["ML_sum"]),
        "pass_ML_sum": bool(ev["pass_ML_sum"]),
        "GW_max": float(ev["GW_max"]),
        "R_BBH_5_100": float(ev["R_BBH_5_100_Gpc3yr"]),
        "driver": dom,
        "pass_all": bool(ev["pass_all"]),
    }


def make_figures(log10_ks, log10_A, ll_data, pbh_curves, pta_summary):
    # Figure 1: RD vs QCD posteriors for Delta = 0.1, 0.5, 1.0, 2.0
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.2), sharex=True, sharey=True)
    show_d = [0.10, 0.50, 1.00, 2.00]
    kp_fid = pbh_curves["log10_ks_fid"]
    kp_all = pbh_curves["log10_ks_pbh"]
    for ax, dlt in zip(axes.ravel(), show_d):
        idl = DELTAS.index(dlt)
        for mod, col, ls, lbl in [("rd", "crimson", "--", "Exact RD kernel"), ("qcd", "navy", "-", "QCD-crossover kernel")]:
            ll = ll_data[mod][idl]
            dchi2 = -2.0 * (ll - ll.max())
            ax.contour(log10_ks, log10_A, dchi2.T, levels=[DC2_2D[0], DC2_2D[1]],
                       colors=[col], linestyles=[ls, ":"], linewidths=[1.8, 1.1])
            ax.plot([], [], color=col, ls=ls, lw=1.8, label=lbl)
        ax.plot(kp_fid, pbh_curves["TH_NL_QCD"]["f1"][idl],
                color="black", lw=1.8, label=r"$f_{\rm PBH}=1$ (TH+NL+QCD)")
        ax.plot(kp_fid, pbh_curves["TH_NL_QCD"]["obs_no_o4a"][idl],
                color="mediumseagreen", lw=1.4, ls="--", label=r"Baseline ML+LVK (pre-2605.15749)")
        ax.plot(kp_fid, pbh_curves["TH_NL_QCD"]["obs_o4a"][idl],
                color="darkgreen", lw=2.0, ls="-", label=r"All bounds + LVK O4a (2605.15749)")
        ax.plot(kp_all, pbh_curves["TH_LIN_QCD"]["f1"][idl],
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
    axes[0, 0].legend(fontsize=6.9, loc="lower right", frameon=True)
    fig.suptitle(r"NANOGrav 15-yr (14-bin HD) Log-Normal SIGW Contours (68%, 95%) vs PBH Bounds", fontsize=12.5)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(os.path.join(HERE, "fig1_pta_qcd_vs_rd.png"), dpi=160)
    plt.close(fig)

    # Figure 2: MAP shift vs Delta (QCD vs RD)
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
    ax.contourf(log10_ks, log10_A, dchi2.T, levels=[0, DC2_2D[0], DC2_2D[1], DC2_2D[2]],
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
    for rx, col, ls, lw, lbl in styles:
        kx = kp_fid if rx == "TH_NL_QCD" else kp_all
        ax.plot(kx, pbh_curves[rx]["f1"][idl], color=col, ls=ls, lw=lw, label=lbl)
    ax.plot(kp_fid, pbh_curves["TH_NL_QCD"]["obs_no_o4a"][idl],
            color="mediumseagreen", ls="--", lw=1.6, label=r"Fiducial baseline ceiling (pre-2605.15749)")
    ax.plot(kp_fid, pbh_curves["TH_NL_QCD"]["obs_o4a"][idl],
            color="darkgreen", ls="-", lw=2.2, label=r"Fiducial ceiling + LVK O4a (2605.15749)")
    ax.set_xlim(5.5, 9.5)
    ax.set_ylim(-2.3, 0.2)
    ax.set_xlabel(r"$\log_{10}(k_* / \mathrm{Mpc}^{-1})$", fontsize=11)
    ax.set_ylabel(r"$\log_{10} A$", fontsize=11)
    ax.set_title(r"PBH Prescription Systematics ($f_{\rm PBH}=1$) vs QCD-Kernel PTA ($\Delta = 0.50$, 1/2/3$\sigma$)", fontsize=11.5)
    ax.grid(alpha=0.25)
    ax.legend(fontsize=7.6, loc="upper left", frameon=True)
    fig.tight_layout()
    fig.savefig(os.path.join(HERE, "fig3_prescription_systematics.png"), dpi=160)
    plt.close(fig)


def main():
    t_start = time.time()
    print("[1/6] Solving SM QCD thermal background...")
    bg = qb.QCDBackground()
    lik = sp.NG15Likelihood()
    cset = cs.ConstraintSet()

    print("[2/6] Running validation & convergence suite...")
    val = run_validation_and_convergence(bg, lik, cset)
    with open(os.path.join(HERE, "results_validation.json"), "w") as f:
        json.dump(val, f, indent=2)
    print(f"  QCD norm diff = {val['qcd_bg']['norm_abs_diff']:.2e}; "
          f"beta unit err = {val['pbh_beta_unit_test']['rel_err']:.2e}; "
          f"O4a LN moment err = {val['o4a_2605_validation']['ln_m_mean_rel_err']:.2e}; "
          f"Kacanja R_CH err = {val['kacanja_2602_validation']['published_ftilde90_vs_R_CH_max_rel_err']:.2e}")

    print("[3/6] Scanning 3D log-normal PTA likelihoods (RD vs QCD)...")
    log10_ks, log10_A, dks, dA, ll_data, engines, fine_map = compute_pta_grids(bg, lik)
    gmax_grid = {m: float(ll_data[m].max()) for m in ("rd", "qcd")}
    gmax = {m: max(v["lnL_max"] for v in fine_map[m].values()) for m in ("rd", "qcd")}
    print(f"  Global MAP lnL: RD={gmax['rd']:.6f} (grid {gmax_grid['rd']:.6f}), "
          f"QCD={gmax['qcd']:.6f} (grid {gmax_grid['qcd']:.6f})")

    pta_summary = {
        "deltas": DELTAS, "dchi2_2d": DC2_2D, "dchi2_3d": DC2_3D,
        "global_lnL_max_grid": gmax_grid,
        "global_lnL_max": gmax,
        "delta_lnL_global_qcd_minus_rd": gmax["qcd"] - gmax["rd"],
        "per_delta": {"rd": {}, "qcd": {}},
        "shifts_qcd_minus_rd": {},
    }
    vol = (log10_A[-1] - log10_A[0]) * (log10_ks[-1] - log10_ks[0])
    for mod in ("rd", "qcd"):
        bi = np.unravel_index(np.argmax(ll_data[mod]), ll_data[mod].shape)
        pta_summary[f"global_map_{mod}"] = {
            "delta": DELTAS[bi[0]],
            "log10_kstar": float(log10_ks[bi[1]]),
            "log10_A": float(log10_A[bi[2]]),
            "lnL": float(ll_data[mod][bi]),
            "lnL_refined": float(gmax[mod]),
            "A_peak_Pzeta": float((10.0**log10_A[bi[2]]) / (np.sqrt(2.0 * np.pi) * DELTAS[bi[0]])),
        }
        for idl, dlt in enumerate(DELTAS):
            ll = ll_data[mod][idl]
            bi2 = np.unravel_index(np.argmax(ll), ll.shape)
            lnZ = float(logsumexp(ll) + np.log(dks * dA / vol))
            w = np.exp(ll - ll.max()); w /= w.sum()
            pk = w.sum(axis=1); ck = np.cumsum(pk)
            pA = w.sum(axis=0); cA = np.cumsum(pA)
            med_ks = float(np.interp(0.5, ck, log10_ks))
            lo_ks, hi_ks = float(np.interp(0.16, ck, log10_ks)), float(np.interp(0.84, ck, log10_ks))
            med_A = float(np.interp(0.5, cA, log10_A))
            lo_A, hi_A = float(np.interp(0.16, cA, log10_A)), float(np.interp(0.84, cA, log10_A))
            m95 = (-2.0 * (ll - ll.max())) <= DC2_2D[1]
            frac_gt_005 = float(np.mean(log10_A[np.where(m95)[1]] > np.log10(0.05))) if np.any(m95) else 0.0
            frac_pk_gt_01 = float(np.mean((10.0**log10_A[np.where(m95)[1]]) / (np.sqrt(2.0 * np.pi) * dlt) > 0.1)) if np.any(m95) else 0.0
            fm = fine_map[mod][f"{dlt:.2f}"]
            pta_summary["per_delta"][mod][f"{dlt:.2f}"] = {
                "map_log10kstar": float(log10_ks[bi2[0]]),
                "map_log10A": float(log10_A[bi2[1]]),
                "lnL_max": float(ll[bi2]),
                "lnL_max_refined": float(fm["lnL_max"]),
                "map_refined_log10kstar": float(fm["log10_kstar"]),
                "map_refined_log10A": float(fm["log10_A"]),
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

    print("[4/6] Computing PBH upper-limit curves across 11 prescriptions (pre-O4a and with O4a 2605.15749)...")
    pbh = pa.PBHAbundanceModel(bg, n_MH=180, n_m=220, n_k=401)
    log10_ks_fid = np.linspace(5.5, 9.5, 81)  # 0.05 dex for fiducial
    log10_ks_pbh = np.linspace(5.5, 9.5, 41)  # 0.10 dex for alternatives
    pbh_curves = {"log10_ks_fid": log10_ks_fid, "log10_ks_pbh": log10_ks_pbh}

    for rx in PRESCRIPTIONS:
        t1 = time.time()
        ks_grid = log10_ks_fid if rx == "TH_NL_QCD" else log10_ks_pbh
        cfg_win, cfg_T, cfg_qphi = _rx_flags(rx)
        f1_mat = np.empty((len(DELTAS), len(ks_grid)))
        obs_no_mat = np.empty_like(f1_mat)
        obs_o4a_mat = np.empty_like(f1_mat)
        ml_mat = np.empty_like(f1_mat)
        drivers_no_o4a = []
        drivers_o4a = []
        for idl, dlt in enumerate(DELTAS):
            dth_rd = _get_dth_rd(rx, dlt)
            prev_f1 = None
            for ik, lks in enumerate(ks_grid):
                ks_v = 10.0**lks
                sig_u = pbh.sigma_c_unitA(ks_v, dlt, window=cfg_win, use_transfer=cfg_T, use_qcd_phi=cfg_qphi)
                la_f1 = solve_f1_fast(pbh, ks_v, dlt, rx, sig_u, dth_rd, la_hint=prev_f1, xtol=1e-4)
                prev_f1 = la_f1
                la_no = solve_A_limit_fast(pbh, cset, ks_v, dlt, rx, sig_u=sig_u, dth_rd=dth_rd,
                                           la_hi_hint=la_f1, o4a_mode="none", xtol=2e-5)
                la_o4 = solve_A_limit_fast(pbh, cset, ks_v, dlt, rx, sig_u=sig_u, dth_rd=dth_rd,
                                           la_hi_hint=la_no, o4a_mode="agnostic_env", xtol=2e-5)
                if rx == "TH_NL_QCD":
                    la_ml = solve_A_limit_fast(pbh, cset, ks_v, dlt, rx, sig_u=sig_u, dth_rd=dth_rd,
                                               la_hi_hint=la_f1, o4a_mode="none", include_gw=False, xtol=2e-5)
                    if idl == 2 and ik % 10 == 0:
                        for la_c, mode_c, bucket in [(la_no, "none", drivers_no_o4a), (la_o4, "agnostic_env", drivers_o4a)]:
                            mf_c = pbh.compute_mass_function(10.0**la_c, ks_v, dlt, rx,
                                                             cached_sigma_unit=sig_u, cached_dth_rd=dth_rd)
                            ev_c = cset.eval_all(pbh.m_grid, mf_c["psi_f"], mf_c["f_PBH"],
                                                 o4a_mode=mode_c, subsolar_mode="kacanja_95_pair")
                            drv = {"DM": ev_c["f_PBH"], "HSC": ev_c["I_HSC"], "OGLE_HC": ev_c["I_OGLE_HC"],
                                   "EROS": ev_c["I_EROS"], "OGLE20": ev_c["I_OGLE20"],
                                   "LIGO_pert": ev_c["I_LIGO_pert"], "Kacanja_subO4a": ev_c["R_Kacanja_subO4a"],
                                   "LVK_O4a_2605": ev_c["R_O4a_2605"], "R_BBH": ev_c["R_BBH_5_100_Gpc3yr"] / 50.0}
                            bucket.append({
                                "log10_kstar": float(lks), "log10A_f1": float(la_f1),
                                "log10A_obs": float(la_c), "f_PBH_obs": float(ev_c["f_PBH"]),
                                "m_mean_Msun": float(ev_c["m_mean_Msun"]), "sigma_ln": float(ev_c["sigma_ln"]),
                                "driver": max(drv, key=drv.get),
                            })
                else:
                    la_ml = la_no
                f1_mat[idl, ik] = la_f1
                obs_no_mat[idl, ik] = la_no
                obs_o4a_mat[idl, ik] = la_o4
                ml_mat[idl, ik] = la_ml
        pbh_curves[rx] = {"f1": f1_mat, "obs_no_o4a": obs_no_mat, "obs_o4a": obs_o4a_mat, "ml": ml_mat}
        if rx == "TH_NL_QCD":
            pbh_curves["fiducial_drivers_D050_no_o4a"] = drivers_no_o4a
            pbh_curves["fiducial_drivers_D050_o4a"] = drivers_o4a
        ik_7 = int(np.argmin(np.abs(ks_grid - 7.0)))
        print(f"  {rx:15s}: {time.time()-t1:4.1f}s | D=0.50 @ k*=1e7: f1={f1_mat[2,ik_7]:.3f}, "
              f"noO4a={obs_no_mat[2,ik_7]:.3f}, O4a={obs_o4a_mat[2,ik_7]:.3f}")

    print("[5/6] Evaluating continuous tensions (f_PBH<=1, ML-only, pre-O4a, with O4a 2605.15749) & halo variants...")
    survival = {"rd": {}, "qcd": {}}
    for mod in ("rd", "qcd"):
        eng = engines[mod]
        rxs_mod = ["TH_NL_QCD", "TH_NL_RD"] if mod == "rd" else PRESCRIPTIONS
        for rx in rxs_mod:
            ks_c = log10_ks_fid if rx == "TH_NL_QCD" else log10_ks_pbh
            survival[mod][rx] = {}
            for idl, dlt in enumerate(DELTAS):
                key = f"{dlt:.2f}"
                ll_m2 = fine_map[mod][key]["lnL_max"]
                r_f1 = evaluate_min_tension_continuous(
                    pbh, cset, eng, lik, gmax[mod], ll_m2, dlt, rx,
                    ks_c, pbh_curves[rx]["f1"][idl], mode="f1"
                )
                r_no = evaluate_min_tension_continuous(
                    pbh, cset, eng, lik, gmax[mod], ll_m2, dlt, rx,
                    ks_c, pbh_curves[rx]["obs_no_o4a"][idl], mode="obs", o4a_mode="none"
                )
                r_o4 = evaluate_min_tension_continuous(
                    pbh, cset, eng, lik, gmax[mod], ll_m2, dlt, rx,
                    ks_c, pbh_curves[rx]["obs_o4a"][idl], mode="obs", o4a_mode="agnostic_env"
                )
                rec = {
                    "delta": dlt,
                    "min_dchi2_f1_3d": r_f1["min_dchi2_3d"], "sigma_f1_3d": r_f1["sigma_3d"],
                    "min_dchi2_f1_2d": r_f1["min_dchi2_2d"], "sigma_f1_2d": r_f1["sigma_2d"],
                    "best_f1_pt": r_f1["best_pt"],
                    "min_dchi2_obs_no_o4a_3d": r_no["min_dchi2_3d"], "sigma_obs_no_o4a_3d": r_no["sigma_3d"],
                    "min_dchi2_obs_no_o4a_2d": r_no["min_dchi2_2d"], "sigma_obs_no_o4a_2d": r_no["sigma_2d"],
                    "best_obs_no_o4a_pt": r_no["best_pt"],
                    "min_dchi2_obs_3d": r_o4["min_dchi2_3d"], "sigma_obs_3d": r_o4["sigma_3d"],
                    "min_dchi2_obs_2d": r_o4["min_dchi2_2d"], "sigma_obs_2d": r_o4["sigma_2d"],
                    "best_obs_pt": r_o4["best_pt"],
                }
                if rx == "TH_NL_QCD":
                    r_ml = evaluate_min_tension_continuous(
                        pbh, cset, eng, lik, gmax[mod], ll_m2, dlt, rx,
                        ks_c, pbh_curves[rx]["ml"][idl], mode="ml"
                    )
                    rec["min_dchi2_ml_3d"] = r_ml["min_dchi2_3d"]
                    rec["sigma_ml_3d"] = r_ml["sigma_3d"]
                survival[mod][rx][key] = rec
            if mod == "qcd":
                s05 = survival[mod][rx]["0.50"]
                print(f"  QCD tension {rx:15s} D=0.50: f1={s05['sigma_f1_3d']:.2f}s, "
                      f"noO4a={s05['sigma_obs_no_o4a_3d']:.2f}s, O4a={s05['sigma_obs_3d']:.2f}s")

    # Halo/clustering sensitivity variants on QCD + TH_NL_QCD (with O4a and pre-O4a)
    halo_survival = {"o4a": {}, "no_o4a": {}}
    halo_specs = [
        ("OGLE_strict", "strict", 1.0, 1.0),
        ("OGLE_cons_2610_30510_bench", "relaxed", 3.44, 1.16),
        ("OGLE_cons_2610_30510_stress", "relaxed", 6.03, 1.16),
        ("OGLE_strict_x6_halo_stress", "strict", 6.03, 6.0),
    ]
    for o4_key, o4_mode in [("o4a", "agnostic_env"), ("no_o4a", "none")]:
        for vname, omode, ohcw, o20w in halo_specs:
            halo_survival[o4_key][vname] = {}
            for idl, dlt in enumerate(DELTAS):
                key = f"{dlt:.2f}"
                ll_m2 = fine_map["qcd"][key]["lnL_max"]
                r_h = evaluate_min_tension_continuous(
                    pbh, cset, engines["qcd"], lik, gmax["qcd"], ll_m2, dlt, "TH_NL_QCD",
                    log10_ks_fid, pbh_curves["TH_NL_QCD"]["obs_o4a" if o4_key == "o4a" else "obs_no_o4a"][idl],
                    mode="obs", o4a_mode=o4_mode, ogle_mode=omode, ohc_weaken=ohcw, o20_weaken=o20w
                )
                halo_survival[o4_key][vname][key] = {
                    "min_dchi2_obs_3d": r_h["min_dchi2_3d"],
                    "sigma_obs_3d": r_h["sigma_3d"],
                    "best_obs_pt": r_h["best_pt"],
                }

    # O4a mode sensitivity tensions on QCD + TH_NL_QCD
    o4a_mode_tensions = {}
    for om in ("astro", "sml", "rs", "emf_06_100"):
        o4a_mode_tensions[om] = {}
        for idl, dlt in enumerate(DELTAS):
            key = f"{dlt:.2f}"
            ll_m2 = fine_map["qcd"][key]["lnL_max"]
            r_m = evaluate_min_tension_continuous(
                pbh, cset, engines["qcd"], lik, gmax["qcd"], ll_m2, dlt, "TH_NL_QCD",
                log10_ks_fid, pbh_curves["TH_NL_QCD"]["obs_o4a"][idl],
                mode="obs", o4a_mode=om
            )
            o4a_mode_tensions[om][key] = {
                "min_dchi2_obs_3d": r_m["min_dchi2_3d"],
                "sigma_obs_3d": r_m["sigma_3d"],
                "best_obs_pt": r_m["best_pt"],
            }

    print("[6/6] Computing continuous max f_PBH in 95.45% and 99.73% (3D) CL regions & generating plots...")
    max_fpbh_results = {
        "baseline_no_o4a": {"rd": {}, "qcd": {}},
        "with_o4a_2605": {"rd": {}, "qcd": {}},
        "o4a_sensitivity_qcd_fiducial_997": {},
        "ml_sum_qcd_fiducial_997": {},
    }

    # Fiducial TH_NL_QCD (RD & QCD, 95% and 99.7%, both pre-O4a and with O4a)
    for bkey, o4m in [("baseline_no_o4a", "none"), ("with_o4a_2605", "agnostic_env")]:
        for mod in ("rd", "qcd"):
            eng = engines[mod]
            rxs_to_run = ["TH_NL_QCD"] if mod == "rd" else PRESCRIPTIONS
            for rx in rxs_to_run:
                cl95 = {}
                cl997 = {}
                for dlt in DELTAS:
                    key = f"{dlt:.2f}"
                    srec = survival[mod][rx][key]
                    hint_k = srec["best_obs_no_o4a_pt"]["log10_kstar"] if o4m == "none" else srec["best_obs_pt"]["log10_kstar"]
                    min_dc = srec["min_dchi2_obs_no_o4a_3d"] if o4m == "none" else srec["min_dchi2_obs_3d"]
                    # Only invoke 95% CL solver if min_dc <= DC2_3D[1] + 0.5
                    if min_dc <= DC2_3D[1] + 0.5:
                        cl95[key] = max_fpbh_in_cl_continuous(
                            pbh, cset, eng, lik, gmax[mod], dlt, rx, DC2_3D[1],
                            o4a_mode=o4m, hint_lks=hint_k
                        )
                    else:
                        cl95[key] = {"survives": False, "max_f_PBH": 0.0}
                    # For 99.7% CL: always run for TH_NL_QCD and key alternatives
                    if rx in ("TH_NL_QCD", "TH_NL_RD", "TH_NL_QCD_HYK", "TH_NL_QCD_055", "TH_NL_QCD_K33", "TH_NL_QCD_soft", "G_NL_QCD"):
                        if min_dc <= DC2_3D[2] + 0.5:
                            cl997[key] = max_fpbh_in_cl_continuous(
                                pbh, cset, eng, lik, gmax[mod], dlt, rx, DC2_3D[2],
                                o4a_mode=o4m, hint_lks=hint_k
                            )
                        else:
                            cl997[key] = {"survives": False, "max_f_PBH": 0.0}
                max_fpbh_results[bkey][mod][rx] = {"cl_95_3d": cl95, "cl_997_3d": cl997}
                if mod == "qcd" and rx in ("TH_NL_QCD", "TH_NL_RD", "TH_NL_QCD_HYK", "TH_NL_QCD_055"):
                    m95 = max(v["max_f_PBH"] for v in cl95.values())
                    m997 = max((v["max_f_PBH"] for v in cl997.values()), default=0.0)
                    print(f"  [{bkey}] QCD {rx:15s}: max95={m95:.3e}, max997={m997:.3e}")

    # O4a sensitivity modes on QCD fiducial TH_NL_QCD (99.73% CL)
    for om in ("astro", "agnostic_env_06_100", "sml", "rs", "emf_06_100"):
        max_fpbh_results["o4a_sensitivity_qcd_fiducial_997"][om] = {}
        for dlt in DELTAS:
            key = f"{dlt:.2f}"
            hint_k = survival["qcd"]["TH_NL_QCD"][key]["best_obs_pt"]["log10_kstar"]
            if survival["qcd"]["TH_NL_QCD"][key]["min_dchi2_obs_3d"] <= DC2_3D[2] + 0.5:
                max_fpbh_results["o4a_sensitivity_qcd_fiducial_997"][om][key] = max_fpbh_in_cl_continuous(
                    pbh, cset, engines["qcd"], lik, gmax["qcd"], dlt, "TH_NL_QCD", DC2_3D[2],
                    o4a_mode=om, hint_lks=hint_k
                )
            else:
                max_fpbh_results["o4a_sensitivity_qcd_fiducial_997"][om][key] = {"survives": False, "max_f_PBH": 0.0}

    # Additive microlensing (ML_sum <= 1) check on QCD fiducial TH_NL_QCD (99.73% CL)
    for bkey, o4m in [("baseline_no_o4a", "none"), ("with_o4a_2605", "agnostic_env"), ("with_o4a_2605_sml", "sml")]:
        max_fpbh_results["ml_sum_qcd_fiducial_997"][bkey] = {}
        for dlt in DELTAS:
            key = f"{dlt:.2f}"
            hint_k = survival["qcd"]["TH_NL_QCD"][key]["best_obs_pt"]["log10_kstar"]
            if survival["qcd"]["TH_NL_QCD"][key]["min_dchi2_obs_3d"] <= DC2_3D[2] + 0.5:
                max_fpbh_results["ml_sum_qcd_fiducial_997"][bkey][key] = max_fpbh_in_cl_continuous(
                    pbh, cset, engines["qcd"], lik, gmax["qcd"], dlt, "TH_NL_QCD", DC2_3D[2],
                    o4a_mode=o4m, subsolar_mode="kacanja_95_pair", ml_rule="sum", hint_lks=hint_k
                )
            else:
                max_fpbh_results["ml_sum_qcd_fiducial_997"][bkey][key] = {"survives": False, "max_f_PBH": 0.0}

    # Subsolar bound (Kacanja et al. 2026, arXiv:2602.12115) conversion sensitivity on QCD fiducial TH_NL_QCD (+O4a)
    print("  Evaluating Kacanja et al. (2602.12115) subsolar bound conversion sensitivity...")
    subsolar_sensitivity = {}
    sub_modes = [
        "kacanja_95_pair",
        "kacanja_95_pair_2b",
        "kacanja_95_h21_23b",
        "kacanja_95_h21_2b",
        "kacanja_95_undo_S12",
        "none",
        "kacanja_95_ch",
        "kacanja_95_pow",
        "kacanja_90_raw",
    ]
    for sm in sub_modes:
        subsolar_sensitivity[sm] = {"tensions": {}, "cl_95_3d": {}, "cl_997_3d": {}}
        for idl, dlt in enumerate(DELTAS):
            key = f"{dlt:.2f}"
            ll_m2 = fine_map["qcd"][key]["lnL_max"]
            if sm == "kacanja_95_pair":
                s_rec = survival["qcd"]["TH_NL_QCD"][key]
                subsolar_sensitivity[sm]["tensions"][key] = {
                    "min_dchi2_obs_3d": s_rec["min_dchi2_obs_3d"],
                    "sigma_obs_3d": s_rec["sigma_obs_3d"],
                    "min_dchi2_obs_2d": s_rec["min_dchi2_obs_2d"],
                    "sigma_obs_2d": s_rec["sigma_obs_2d"],
                    "best_obs_pt": s_rec["best_obs_pt"],
                }
                subsolar_sensitivity[sm]["cl_95_3d"][key] = max_fpbh_results["with_o4a_2605"]["qcd"]["TH_NL_QCD"]["cl_95_3d"][key]
                subsolar_sensitivity[sm]["cl_997_3d"][key] = max_fpbh_results["with_o4a_2605"]["qcd"]["TH_NL_QCD"]["cl_997_3d"][key]
                continue
            r_sm = evaluate_min_tension_continuous(
                pbh, cset, engines["qcd"], lik, gmax["qcd"], ll_m2, dlt, "TH_NL_QCD",
                log10_ks_fid, pbh_curves["TH_NL_QCD"]["obs_o4a"][idl],
                mode="obs", o4a_mode="agnostic_env", subsolar_mode=sm
            )
            subsolar_sensitivity[sm]["tensions"][key] = {
                "min_dchi2_obs_3d": r_sm["min_dchi2_3d"],
                "sigma_obs_3d": r_sm["sigma_3d"],
                "min_dchi2_obs_2d": r_sm["min_dchi2_2d"],
                "sigma_obs_2d": r_sm["sigma_2d"],
                "best_obs_pt": r_sm["best_pt"],
            }
            hk = r_sm["best_pt"]["log10_kstar"]
            if r_sm["min_dchi2_3d"] <= DC2_3D[1] + 0.5:
                subsolar_sensitivity[sm]["cl_95_3d"][key] = max_fpbh_in_cl_continuous(
                    pbh, cset, engines["qcd"], lik, gmax["qcd"], dlt, "TH_NL_QCD", DC2_3D[1],
                    o4a_mode="agnostic_env", subsolar_mode=sm, hint_lks=hk
                )
            else:
                subsolar_sensitivity[sm]["cl_95_3d"][key] = {"survives": False, "max_f_PBH": 0.0}
            if r_sm["min_dchi2_3d"] <= DC2_3D[2] + 0.5:
                subsolar_sensitivity[sm]["cl_997_3d"][key] = max_fpbh_in_cl_continuous(
                    pbh, cset, engines["qcd"], lik, gmax["qcd"], dlt, "TH_NL_QCD", DC2_3D[2],
                    o4a_mode="agnostic_env", subsolar_mode=sm, hint_lks=hk
                )
            else:
                subsolar_sensitivity[sm]["cl_997_3d"][key] = {"survives": False, "max_f_PBH": 0.0}

    results = {
        "pta_summary": pta_summary,
        "survival": survival,
        "halo_survival_qcd_fiducial": halo_survival,
        "o4a_mode_tensions_qcd_fiducial": o4a_mode_tensions,
        "subsolar_sensitivity_qcd_fiducial": subsolar_sensitivity,
        "max_fpbh_in_cl": max_fpbh_results,
        "fiducial_drivers_D050_no_o4a": pbh_curves["fiducial_drivers_D050_no_o4a"],
        "fiducial_drivers_D050_o4a": pbh_curves["fiducial_drivers_D050_o4a"],
        "runtime_s": float(time.time() - t_start),
    }
    with open(os.path.join(HERE, "results_main.json"), "w") as f:
        json.dump(results, f, indent=2)

    np.savez_compressed(
        os.path.join(HERE, "data", "scan_curves.npz"),
        deltas=np.array(DELTAS),
        log10_ks=log10_ks,
        log10_A=log10_A,
        ll_rd=ll_data["rd"],
        ll_qcd=ll_data["qcd"],
        log10_ks_fid=log10_ks_fid,
        log10_ks_pbh=log10_ks_pbh,
        **{f"{rx}_f1": pbh_curves[rx]["f1"] for rx in PRESCRIPTIONS},
        **{f"{rx}_obs_no_o4a": pbh_curves[rx]["obs_no_o4a"] for rx in PRESCRIPTIONS},
        **{f"{rx}_obs_o4a": pbh_curves[rx]["obs_o4a"] for rx in PRESCRIPTIONS},
    )

    make_figures(log10_ks, log10_A, ll_data, pbh_curves, pta_summary)

    print(f"\nDONE in {time.time() - t_start:.1f}s! Fiducial (TH_NL_QCD) QCD-SIGW summary (3D dof=3):")
    for dlt in DELTAS:
        k = f"{dlt:.2f}"
        s = survival["qcd"]["TH_NL_QCD"][k]
        m_no = max_fpbh_results["baseline_no_o4a"]["qcd"]["TH_NL_QCD"]["cl_997_3d"][k]
        m_o4 = max_fpbh_results["with_o4a_2605"]["qcd"]["TH_NL_QCD"]["cl_997_3d"][k]
        print(f"  D={dlt:4.2f}: f1={s['sigma_f1_3d']:.2f}s | noO4a={s['sigma_obs_no_o4a_3d']:.2f}s "
              f"(fmax997={m_no['max_f_PBH']:.3e}, mpk={m_no.get('m_peak_Msun',0):.2f}) | "
              f"O4a={s['sigma_obs_3d']:.2f}s (fmax997={m_o4['max_f_PBH']:.3e}, mpk={m_o4.get('m_peak_Msun',0):.2f})")


if __name__ == "__main__":
    main()
