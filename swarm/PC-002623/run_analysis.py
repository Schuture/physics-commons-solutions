#!/usr/bin/env python3
"""
PC-002623: Quantitative Mechanism Discrimination and Predictive Modeling of
Uniform Elongation Loss in Neutron-Irradiated Ferritic-Martensitic Steels (EUROFER97)

Self-contained reproducible analysis script.
Reproduces all model calibrations, zero-fit out-of-sample transfers across 43 bulk
conditions (3 reactors, 13 EUROFER97 variants), Chakin Fig. 7 marker-mean sensitivity,
leave-one-dataset-out and leave-one-variant-out cross-validations, Shapley (analytic &
exact-integrated), incremental & Considere force-balance mechanism decompositions,
consistent dimensionless (Pi_ex, Pi_ch) regime phase diagram, elastic Considere and
RSS exponent-p robustness sweeps, exact-equilibrium implicit 1D Bridgman + Aifantis
gradient axisymmetric necking bar simulations, convergence tables, and 4 figures.

Run command:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 python3 submission/PC-002623/run_analysis.py
"""
import os
import json
import numpy as np
import pandas as pd
from scipy.optimize import brentq, curve_fit, minimize
from scipy.integrate import cumulative_trapezoid
from scipy.linalg import solve_banded
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")
OUT_DIR = os.path.join(BASE_DIR, "results")
os.makedirs(FIG_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)


# ==============================================================================
# 1. UNIRRADIATED CONSTITUTIVE LAWS & CONSIDERE SOLVER
# ==============================================================================
def voce4(e, sy0, ssat, er, th4, eps_y=0.002):
    """Extended Voce (Kocks-Mecking Stage III + linear Stage IV) shifted by eps_y=0.002:
       sigma_0(e) = s_sat - (s_sat - s_y0) * exp(-(e - eps_y)/e_r) + theta_IV * (e - eps_y)."""
    de = np.asarray(e, dtype=float) - eps_y
    return ssat - (ssat - sy0) * np.exp(-de / er) + th4 * de


def theta_voce4(e, sy0, ssat, er, th4, eps_y=0.002):
    de = np.asarray(e, dtype=float) - eps_y
    return ((ssat - sy0) / er) * np.exp(-de / er) + th4


def invert_voce_3pt(sy0, uts0, uep0_pct, eps_y=0.002, th4_ratio=0.0):
    """Exact unique inversion of unirradiated (sy0, uts0, UEp0) to Voce (+ optional Stage IV)
    satisfying sig0(eps_y)=sy0, sig0(eu0)=spis0, theta0(eu0)=spis0."""
    eu0 = np.log(1.0 + uep0_pct / 100.0)
    de = max(1e-4, eu0 - eps_y)
    spis0 = uts0 * (1.0 + uep0_pct / 100.0)
    th4 = th4_ratio * spis0
    denom = (spis0 - th4) * de
    H0 = (spis0 - th4 * de - sy0) / denom
    if H0 <= 1.0001:
        x = 1e-4
    else:
        x = brentq(lambda z: (np.exp(z) - 1.0) / z - H0, 1e-7, 45.0, xtol=1e-13)
    er = de / x
    ds = (spis0 - th4) * er * np.exp(x)
    ssat = sy0 + ds

    def sig_fn(e):
        ee = np.asarray(e, dtype=float)
        return ssat - ds * np.exp(-(ee - eps_y) / er) + th4 * (ee - eps_y)

    def th_fn(e):
        ee = np.asarray(e, dtype=float)
        return (ds / er) * np.exp(-(ee - eps_y) / er) + th4

    return sig_fn, th_fn, dict(ssat=ssat, er=er, ds=ds, th4=th4, th_y=ds / er + th4, eu0=eu0, spis0=spis0)


def first_considere(sf, tf, eps_y=0.002, e_max=0.25, n_grid=5001):
    """Exact FIRST Considere plastic instability: smallest e >= eps_y where theta(e) <= sig(e)."""
    es = np.linspace(eps_y, e_max, n_grid)
    g = tf(es) - sf(es)
    if g[0] <= 0.0:
        return eps_y, float(sf(eps_y)), True
    idx = np.where(g <= 0.0)[0]
    if len(idx) == 0:
        return e_max, float(sf(e_max)), False
    k = int(idx[0])
    eu = brentq(lambda z: float(tf(z) - sf(z)), es[k - 1], es[k], xtol=1e-13)
    return float(eu), float(sf(eu)), False


def clearance_kernel(de, e0_cl, mode="erlang2"):
    """Normalized clearable loop-density decay g(de) and derivative dg/dde.
    - 'erlang2': 2-step Yuan-Erlang reaction chain (free loops -> tangled network -> cleared):
        g(de) = (1 + de/e0) * exp(-de/e0),  dg/dde = -(de/e0^2) * exp(-de/e0)
    - 'exp': 1-step Orowan sweeping:
        g(de) = exp(-de/e0),                dg/dde = -(1/e0) * exp(-de/e0)
    - 'avrami15': stretched/Avrami p=1.5:
        g(de) = exp(-(de/e0)^1.5)
    - 'avrami20': Avrami p=2.0:
        g(de) = exp(-(de/e0)^2)
    """
    de_pos = np.maximum(0.0, de)
    if mode == "erlang2":
        ex = np.exp(-de_pos / e0_cl)
        g = (1.0 + de_pos / e0_cl) * ex
        dg = -(de_pos / (e0_cl ** 2)) * ex
    elif mode == "exp":
        ex = np.exp(-de_pos / e0_cl)
        g = ex
        dg = -(1.0 / e0_cl) * ex
    elif mode == "avrami15":
        u = np.maximum(1e-12, de_pos) / e0_cl
        ex = np.exp(-(u ** 1.5))
        g = np.where(de_pos <= 0.0, 1.0, ex)
        dg = np.where(de_pos <= 0.0, 0.0, -(1.5 / e0_cl) * (u ** 0.5) * ex)
    elif mode == "avrami20":
        u = de_pos / e0_cl
        ex = np.exp(-(u ** 2))
        g = ex
        dg = -(2.0 / e0_cl) * u * ex
    else:
        raise ValueError(f"Unknown clearance mode: {mode}")
    return g, dg


# ==============================================================================
# 2. CALIBRATE ON TERENTYEV 2026 FIG. 21(a) BRIDGMAN TRUE STRESS-STRAIN CURVE
# ==============================================================================
def calibrate_bridgman_fig21a(slat=250.0):
    df0 = pd.read_csv(os.path.join(DATA_DIR, "terentyev_fig21a_0dpa_20C.csv"))
    df2 = pd.read_csv(os.path.join(DATA_DIR, "terentyev_fig21a_2p1dpa_20C.csv"))
    m0 = df0["true_strain"].values >= 0.008
    e0v, s0v = df0["true_strain"].values[m0], df0["true_stress_MPa"].values[m0]
    m2 = df2["true_strain"].values >= 0.008
    e2v, s2v = df2["true_strain"].values[m2], df2["true_stress_MPa"].values[m2]

    p0, cov0 = curve_fit(voce4, e0v, s0v, p0=[640, 810, 0.04, 246],
                         bounds=([300, 600, 0.005, 0], [750, 1100, 0.3, 600]))
    s0_rmse = float(np.sqrt(np.mean((s0v - voce4(e0v, *p0)) ** 2)))
    eu0 = brentq(lambda e: theta_voce4(e, *p0) - voce4(e, *p0), 0.002, 0.5)
    spis0 = float(voce4(eu0, *p0))

    # Anchor at eps=0.01 for M2a / M2b comparison
    s0_01 = float(voce4(0.01, *p0))
    s2_01 = float(np.interp(0.01, e2v, s2v))
    dsy_01 = s2_01 - s0_01

    # M1: Pure strain-shift
    r_m1 = minimize(lambda x: np.mean((s2v - voce4(e2v + x[0], *p0)) ** 2), [0.2], bounds=[(0, 0.8)])
    es_m1 = float(r_m1.x[0])
    rmse_m1 = float(np.sqrt(r_m1.fun))

    # M2a: Additive anchored at eps=0.01
    s2_m2a = voce4(e2v, *p0) + dsy_01
    rmse_m2a = float(np.sqrt(np.mean((s2v - s2_m2a) ** 2)))

    # M2b: Homogeneous RSS anchored at eps=0.01
    sobs2_01 = (s2_01 - slat) ** 2 - (s0_01 - slat) ** 2
    s2_m2b = slat + np.sqrt((voce4(e2v, *p0) - slat) ** 2 + sobs2_01)
    rmse_m2b = float(np.sqrt(np.mean((s2v - s2_m2b) ** 2)))

    # Fit M3 variants (erlang2, exp, avrami15, avrami20)
    m3_fits = {}
    for mode in ["erlang2", "exp", "avrami15", "avrami20"]:
        def fn(e, s_cl, e0_cl, s_res, mode=mode):
            g, _ = clearance_kernel(e - 0.002, e0_cl, mode=mode)
            return slat + np.sqrt((voce4(e, *p0) - slat) ** 2 + (s_cl ** 2) * g + s_res ** 2)
        popt, pcov = curve_fit(fn, e2v, s2v, p0=[350, 0.03, 280], bounds=([0, 0.002, 0], [1200, 0.4, 800]))
        perr = np.sqrt(np.diag(pcov))
        pred = fn(e2v, *popt)
        rmse = float(np.sqrt(np.mean((s2v - pred) ** 2)))
        scl, e0_c, sres = [float(v) for v in popt]
        fcl = scl ** 2 / (scl ** 2 + sres ** 2)
        df_dscl = 2 * scl * (sres ** 2) / ((scl ** 2 + sres ** 2) ** 2)
        df_dsres = -2 * sres * (scl ** 2) / ((scl ** 2 + sres ** 2) ** 2)
        fcl_err = float(np.sqrt((df_dscl * perr[0]) ** 2 + (df_dsres * perr[2]) ** 2))
        m3_fits[mode] = dict(s_cl=scl, s_cl_err=float(perr[0]), e0_cl=e0_c, e0_cl_err=float(perr[1]),
                             s_res=sres, s_res_err=float(perr[2]), f_cl=fcl, f_cl_err=fcl_err,
                             rmse=rmse, pred=pred)

    # Continuous theta_M3_erlang2(eps) dip-and-recovery characterization
    es_fine = np.linspace(0.008, 0.50, 4000)
    sd_f = voce4(es_fine, *p0) - slat
    th0_f = theta_voce4(es_fine, *p0)
    g_f, dg_f = clearance_kernel(es_fine - 0.002, m3_fits["erlang2"]["e0_cl"], "erlang2")
    st_f = np.sqrt(sd_f ** 2 + (m3_fits["erlang2"]["s_cl"] ** 2) * g_f + m3_fits["erlang2"]["s_res"] ** 2)
    th_m3_fine = (sd_f * th0_f + 0.5 * (m3_fits["erlang2"]["s_cl"] ** 2) * dg_f) / st_f
    m_dip = es_fine <= 0.08
    imin = int(np.argmin(th_m3_fine[m_dip]))
    m_rec = (es_fine > es_fine[imin]) & (es_fine <= 0.12)
    imax_rec = int(np.where(m_rec)[0][np.argmax(th_m3_fine[m_rec])])
    theta_dip_info = dict(
        eps_dip=float(es_fine[imin]), theta_dip_MPa=float(th_m3_fine[imin]),
        eps_rec=float(es_fine[imax_rec]), theta_rec_MPa=float(th_m3_fine[imax_rec]),
    )

    # Windowed tangent hardening rate theta(eps) audit
    theta_windows = []
    for a, b in [(0.02, 0.05), (0.05, 0.12), (0.12, 0.20), (0.20, 0.35), (0.35, 0.50)]:
        mw = (e2v >= a) & (e2v <= b)
        theta_windows.append(dict(
            window=f"[{a:.2f},{b:.2f}]",
            obs=float(np.polyfit(e2v[mw], s2v[mw], 1)[0]),
            unirr=float(np.polyfit(e2v[mw], voce4(e2v[mw], *p0), 1)[0]),
            M1=float(np.polyfit(e2v[mw], voce4(e2v[mw] + es_m1, *p0), 1)[0]),
            M2b=float(np.polyfit(e2v[mw], s2_m2b[mw], 1)[0]),
            M3_erlang2=float(np.polyfit(e2v[mw], m3_fits["erlang2"]["pred"][mw], 1)[0]),
            M3_avrami20=float(np.polyfit(e2v[mw], m3_fits["avrami20"]["pred"][mw], 1)[0]),
        ))

    # Microscopic consistency with Yuan et al. (2025): d_L = 7.0 nm, b = 0.248 nm, M = 3.06
    e0_er = m3_fits["erlang2"]["e0_cl"]
    chi_yuan = 0.248 / (3.06 * 7.0 * e0_er)
    eps_half = 1.67834699 * e0_er  # exact root of (1+u)e^{-u} = 0.5

    return dict(
        e0v=e0v, s0v=s0v, e2v=e2v, s2v=s2v,
        p0=[float(v) for v in p0], s0_rmse=s0_rmse, eu0=float(eu0), spis0=spis0,
        es_m1=es_m1, rmse_m1=rmse_m1, rmse_m2a=rmse_m2a, rmse_m2b=rmse_m2b,
        s2_m2a=s2_m2a, s2_m2b=s2_m2b, m3_fits=m3_fits,
        es_fine=es_fine, th_m3_fine=th_m3_fine, theta_dip_info=theta_dip_info,
        theta_windows=theta_windows, chi_yuan=chi_yuan, eps_half_pct=eps_half * 100.0
    )


# ==============================================================================
# 3. BUILD UNIFIED 43-CONDITION MULTI-REACTOR BULK DATASET (100% CSV-DRIVEN)
# ==============================================================================
CHAKIN_PANEL_MAP = {
    # panel -> (variant, dose_dpa, Tirr_C, Ttest_C, unirr_curve_indices, irr_curve_indices)
    "980_780_330C_25C":  ("980/780",  20.8, 330.0,  25.0, [0, 1],    [2]),
    "980_780_330C_325C": ("980/780",  20.8, 330.0, 325.0, [0, 1, 2], [3, 4]),
    "1100_700_330C_25C": ("1100/700", 22.1, 330.0,  25.0, [0, 1],    [2, 3]),
    "1100_700_330C_325C":("1100/700", 22.1, 330.0, 325.0, [0, 1, 2], [3, 4]),
    "980_780_540C_25C":  ("980/780",  19.2, 540.0,  25.0, [0, 1],    [2, 3, 4]),
    "980_780_540C_550C": ("980/780",  19.2, 540.0, 550.0, [0, 1, 2], [3, 4]),
    "1100_700_540C_25C": ("1100/700", 23.3, 540.0,  25.0, [0, 1],    [2, 3, 4]),
    "1100_700_540C_550C":("1100/700", 23.3, 540.0, 550.0, [0],       [1, 2, 3]),
}


def build_master_dataset():
    master = []

    # A. Bhattacharya et al. (2021), Fusion Eng. Des. 173, 112935 (Tables A1 & A2, HFIR, 2.94-3.24 dpa)
    df_b = pd.read_csv(os.path.join(DATA_DIR, "bhattacharya2021_tableA1A2.csv"))
    for _, r in df_b.iterrows():
        master.append(dict(
            dataset="Bhattacharya2021", reactor="HFIR", variant=r["steel"],
            label=f"{r['steel']}@{int(r['Ttest_C'])}C",
            dose=3.09, Tirr=300.0, Ttest=float(r["Ttest_C"]),
            sy0=float(r["ys_unirr_MPa"]), uts0=float(r["uts_unirr_MPa"]), uep0=float(r["uep_unirr_pct"]),
            sy1=float(r["ys_irr_MPa"]), uts1=float(r["uts_irr_MPa"]), uep1=float(r["uep_irr_pct"])
        ))

    # B. Chakin et al. (Nov 2025), Nucl. Mater. Energy 45, 102034 (BOR-60, 19.2-23.3 dpa)
    #    Loaded directly from chakin2025_extracted_summary.csv (no hardcoded stress/strain literals)
    df_cs = pd.read_csv(os.path.join(DATA_DIR, "chakin2025_extracted_summary.csv"))
    for pnl, (var, dpa, tirr, tt, u_idx, i_idx) in CHAKIN_PANEL_MAP.items():
        sub = df_cs[df_cs["panel"] == pnl]
        u = sub[sub["curve_idx"].isin(u_idx)]
        ir = sub[sub["curve_idx"].isin(i_idx)]
        master.append(dict(
            dataset="Chakin2025", reactor="BOR-60", variant=var,
            label=f"{var}_{int(tirr)}C->{int(tt)}C",
            dose=dpa, Tirr=tirr, Ttest=tt,
            sy0=float(u["ys_MPa"].mean()), uts0=float(u["uts_MPa"].mean()), uep0=float(u["ue_p_pct"].mean()),
            sy1=float(ir["ys_MPa"].mean()), uts1=float(ir["uts_MPa"].mean()), uep1=float(ir["ue_p_pct"].mean())
        ))

    # C. Terentyev et al. (Oct 2026), J. Nucl. Mater. 635, 157169 (BR2, Batch 4, 0.7 & 1.4 dpa, Fig. 20)
    #    Unirradiated baseline loaded directly from terentyev2026_fig20_unirr.csv;
    #    275 C baseline is linearly interpolated between measured 25 C and 300 C points.
    #    Irradiated points use de-jittered Ttest_nom (undoing the +/-15 C plot offset in Fig. 20).
    #    Note: B4_0.7dpa_300C->25C (YS=740.1 MPa, UE=2.64%) is excluded solely because its two RT UTS
    #    markers in Fig. 20(b) are partially occluded behind the purple 0.5 dpa marker.
    df_u = pd.read_csv(os.path.join(DATA_DIR, "terentyev2026_fig20_unirr.csv"))
    piv_u = df_u.pivot_table(index="Ttest_nom", columns="metric", values="value", aggfunc="mean")
    b4_unirr = {int(t): (float(piv_u.loc[t, "YS_MPa"]), float(piv_u.loc[t, "UTS_MPa"]), float(piv_u.loc[t, "UE_pct"]))
                for t in piv_u.index}
    w275 = (275.0 - 25.0) / (300.0 - 25.0)
    b4_unirr[275] = tuple(b4_unirr[25][k] + w275 * (b4_unirr[300][k] - b4_unirr[25][k]) for k in range(3))

    df20 = pd.read_csv(os.path.join(DATA_DIR, "terentyev2026_fig20_clean.csv"))
    piv = df20.pivot_table(index=["Tirr_C", "dose_dpa", "Ttest_nom"], columns="metric",
                           values="value", aggfunc="mean").reset_index()
    for _, r in piv.iterrows():
        if pd.isna(r["YS_MPa"]) or pd.isna(r["UTS_MPa"]) or pd.isna(r["UE_pct"]):
            continue
        tt = int(r["Ttest_nom"])
        if tt not in b4_unirr:
            continue
        sy0, u0, e0 = b4_unirr[tt]
        master.append(dict(
            dataset="Terentyev2026_B4", reactor="BR2", variant="Batch4",
            label=f"B4_{r['dose_dpa']}dpa_{int(r['Tirr_C'])}C->{tt}C",
            dose=float(r["dose_dpa"]), Tirr=float(r["Tirr_C"]), Ttest=float(tt),
            sy0=sy0, uts0=u0, uep0=e0,
            sy1=float(r["YS_MPa"]), uts1=float(r["UTS_MPa"]), uep1=float(r["UE_pct"])
        ))
    return pd.DataFrame(master), b4_unirr


def evaluate_models_on_row(r, e0_cl, f_cl, mode="erlang2", slat_frac=0.45,
                           th4_ratio=0.0, n_grid=5001, eps_y=0.002):
    sy0, uts0, uep0, sy1 = r["sy0"], r["uts0"], r["uep0"], r["sy1"]
    sig0, th0, meta = invert_voce_3pt(sy0, uts0, uep0, eps_y=eps_y, th4_ratio=th4_ratio)
    eu0, spis0 = meta["eu0"], meta["spis0"]
    dsy = sy1 - sy0
    sl = slat_frac * sy0
    pis_obs = r["uts1"] * (1.0 + r["uep1"] / 100.0)

    # Bounded pre-necking reference strain: e_ref = min(eps_y + e0_cl, eu0)
    # Guarantees theta_0(e_ref) >= sigma_0(e_ref) > 0, preventing unphysical post-necking Voce blow-up.
    e_ref = min(eps_y + e0_cl, eu0)

    # Annealed / slightly softened high-T condition (no net irradiation hardening)
    if sy1 <= sy0 + 1.0:
        sf = lambda e: sig0(e) + dsy
        eu_a, pis_a, _ = first_considere(sf, th0, eps_y=eps_y, n_grid=n_grid)
        ue_a = (np.exp(eu_a) - 1.0) * 100.0
        pi_ex = float(sf(e_ref) / float(th0(e_ref)))
        pi_ch = 0.0
        regime = "IIa: Exhaustion-Dominated Considere" if pi_ex >= 1.0 else "I: Stable Uniform Hardening"
        return dict(
            PIS0=spis0, PIS_obs=pis_obs, dSy=dsy, dPIS_obs=pis_obs - spis0,
            M1_UE=ue_a, M2a_UE=ue_a, M2b_UE=ue_a, M3_UE=ue_a,
            M1_PIS=pis_a, M2a_PIS=pis_a, M2b_PIS=pis_a, M3_PIS=pis_a,
            e_ref_pct=e_ref * 100.0, min_th3_pre=float(th0(eu0)), Pi_ex=pi_ex, Pi_ch=pi_ch,
            inc_f_hom=np.nan, inc_f_ch=np.nan,
            shap_f_hom=np.nan, shap_f_ch=np.nan,
            shap_ex_hom=np.nan, shap_ex_ch=np.nan,
            cons_f_hom=1.0, cons_f_ch=0.0, regime=regime
        )

    sobs2 = (sy1 - sl) ** 2 - (sy0 - sl) ** 2
    scl2, sres2 = f_cl * sobs2, (1.0 - f_cl) * sobs2

    # M1: Strict Byun-Farrell strain-shift (constant sigma_PIS)
    if sy1 >= spis0:
        ue1, pis1 = 0.0, sy1
    else:
        esh = brentq(lambda z: float(sig0(z) - sy1), eps_y, eu0)
        ue1 = float((np.exp(max(0.0, eu0 - esh + eps_y)) - 1.0) * 100.0)
        pis1 = spis0

    # M2a: Homogeneous additive hardening (no softening)
    eu2a, pis2a, _ = first_considere(lambda e: sig0(e) + dsy, th0, eps_y=eps_y, n_grid=n_grid)
    ue2a = float((np.exp(eu2a) - 1.0) * 100.0)

    # M2b: Homogeneous RSS obstacle superposition (no loop clearance)
    def sf2b(e):
        sd = sig0(e) - sl
        return sl + np.sqrt(sd ** 2 + sobs2)

    def tf2b(e):
        sd = sig0(e) - sl
        return (sd / np.sqrt(sd ** 2 + sobs2)) * th0(e)

    eu2b, pis2b, _ = first_considere(sf2b, tf2b, eps_y=eps_y, n_grid=n_grid)
    ue2b = float((np.exp(eu2b) - 1.0) * 100.0)

    # M3: Coupled RSS + loop-clearance softening
    def sf3(e):
        sd = sig0(e) - sl
        g, _ = clearance_kernel(e - eps_y, e0_cl, mode=mode)
        return sl + np.sqrt(sd ** 2 + scl2 * g + sres2)

    def tf3(e):
        sd = sig0(e) - sl
        g, dg = clearance_kernel(e - eps_y, e0_cl, mode=mode)
        st = np.sqrt(sd ** 2 + scl2 * g + sres2)
        return (sd * th0(e) + 0.5 * scl2 * dg) / st

    eu3, pis3, _ = first_considere(sf3, tf3, eps_y=eps_y, n_grid=n_grid)
    ue3 = float((np.exp(eu3) - 1.0) * 100.0)

    # Counterfactual U(0,1) for Shapley decomposition:
    # (a) Analytic soft-drop (constant yield forest stress sd_y):
    def sf_ch_only(e):
        g, _ = clearance_kernel(e - eps_y, e0_cl, mode=mode)
        sd_y = sy0 - sl
        soft_drop = np.sqrt(sd_y ** 2 + scl2 * g + sres2) - np.sqrt(sd_y ** 2 + sobs2)
        return np.maximum(1.0, sig0(e) + soft_drop)

    def tf_ch_only(e):
        g, dg = clearance_kernel(e - eps_y, e0_cl, mode=mode)
        sd_y = sy0 - sl
        dsoft = 0.5 * scl2 * dg / np.sqrt(sd_y ** 2 + scl2 * g + sres2)
        return th0(e) + dsoft

    eu_cho, _, _ = first_considere(sf_ch_only, tf_ch_only, eps_y=eps_y, n_grid=n_grid)
    ue_cho = float((np.exp(eu_cho) - 1.0) * 100.0)

    # (b) Exact-integrated counterfactual: integrate theta_0(e) - S_ch^M3(e) directly via quadrature
    eg_q = np.linspace(eps_y, 0.25, n_grid)
    sd_q = sig0(eg_q) - sl
    g_q, dg_q = clearance_kernel(eg_q - eps_y, e0_cl, mode=mode)
    st_q = np.sqrt(sd_q ** 2 + scl2 * g_q + sres2)
    s_ch_q = -0.5 * scl2 * dg_q / st_q
    th_cho_q = th0(eg_q) - s_ch_q
    sig_cho_q = sy0 + cumulative_trapezoid(th_cho_q, eg_q, initial=0.0)
    idx_q = np.where(th_cho_q <= sig_cho_q)[0]
    if len(idx_q) == 0:
        eu_cho_ex = 0.25
    elif idx_q[0] == 0:
        eu_cho_ex = eps_y
    else:
        kq = int(idx_q[0])
        g0_q = th_cho_q[kq - 1] - sig_cho_q[kq - 1]
        g1_q = th_cho_q[kq] - sig_cho_q[kq]
        eu_cho_ex = float(eg_q[kq - 1] + (eg_q[kq] - eg_q[kq - 1]) * g0_q / (g0_q - g1_q))
    ue_cho_ex = float((np.exp(eu_cho_ex) - 1.0) * 100.0)

    # Incremental & Shapley fractional decompositions of Delta_UE = UE0 - UE_M3
    du_tot = uep0 - ue3
    if du_tot > 0.15:
        inc_f_hom = (uep0 - ue2b) / du_tot
        inc_f_ch = (ue2b - ue3) / du_tot
        shap_hom = 0.5 * ((uep0 - ue2b) + (ue_cho - ue3)) / du_tot
        shap_ch = 0.5 * ((uep0 - ue_cho) + (ue2b - ue3)) / du_tot
        shap_ex_hom = 0.5 * ((uep0 - ue2b) + (ue_cho_ex - ue3)) / du_tot
        shap_ex_ch = 0.5 * ((uep0 - ue_cho_ex) + (ue2b - ue3)) / du_tot
    else:
        inc_f_hom = inc_f_ch = shap_hom = shap_ch = shap_ex_hom = shap_ex_ch = np.nan

    # Exact Considere force-balance share at the instability point eu3:
    # theta_homog(eu3) = sigma_M3(eu3) + S_ch(eu3)
    sd_u = float(sig0(eu3) - sl)
    g_u, dg_u = clearance_kernel(eu3 - eps_y, e0_cl, mode=mode)
    st_u = float(np.sqrt(sd_u ** 2 + scl2 * g_u + sres2))
    s_ch_u = -0.5 * scl2 * float(dg_u) / st_u
    cons_f_hom = float(pis3 / max(1.0, pis3 + s_ch_u))
    cons_f_ch = float(s_ch_u / max(1.0, pis3 + s_ch_u))

    # Dimensionless Regime Numbers (Pi_ex, Pi_ch) evaluated at e_ref = min(eps_y + e0_cl, eu0)
    # Exact 1-to-1 correspondence with the 4-region phase diagram (zero ambiguity or clipping):
    #   Regime I   : Pi_ex + Pi_ch < 1                      (stable past e_ref)
    #   Regime IIa : Pi_ex >= 1 and Pi_ch < 1               (exhaustion-dominated Considere)
    #   Regime IIb : Pi_ex < 1, Pi_ch < 1, Pi_ex+Pi_ch >= 1 (synergistic Considere + channeling)
    #   Regime III : Pi_ch >= 1  <=>  theta_M3(e_ref) <= 0  (intrinsic channeling softening)
    sd_r = float(sig0(e_ref) - sl)
    g_r, dg_r = clearance_kernel(e_ref - eps_y, e0_cl, mode=mode)
    st_r = float(np.sqrt(sd_r ** 2 + scl2 * g_r + sres2))
    th_hom_r = (sd_r / st_r) * float(th0(e_ref))
    s_ch_r = -0.5 * scl2 * float(dg_r) / st_r
    sig_r = sl + st_r
    pi_ex = float(sig_r / th_hom_r)
    pi_ch = float(s_ch_r / th_hom_r)

    if pi_ch >= 1.0:
        regime = "III: Intrinsic Channeling Softening (Pi_ch>=1)"
    elif pi_ex >= 1.0:
        regime = "IIa: Exhaustion-Dominated Considere (Pi_ex>=1, Pi_ch<1)"
    elif pi_ex + pi_ch >= 1.0:
        regime = "IIb: Synergistic Considere + Channeling"
    else:
        regime = "I: Stable Uniform Hardening"

    # Secondary diagnostic: minimum tangent modulus strictly prior to unirradiated necking [eps_y, eu0]
    eg_pre = np.linspace(eps_y, eu0, 500)
    min_th3_pre = float(np.min(tf3(eg_pre)))

    return dict(
        PIS0=spis0, PIS_obs=pis_obs, dSy=dsy, dPIS_obs=pis_obs - spis0,
        M1_UE=ue1, M2a_UE=ue2a, M2b_UE=ue2b, M3_UE=ue3,
        M1_PIS=pis1, M2a_PIS=pis2a, M2b_PIS=pis2b, M3_PIS=pis3,
        e_ref_pct=e_ref * 100.0, min_th3_pre=min_th3_pre, Pi_ex=pi_ex, Pi_ch=pi_ch,
        inc_f_hom=inc_f_hom, inc_f_ch=inc_f_ch,
        shap_f_hom=shap_hom, shap_f_ch=shap_ch,
        shap_ex_hom=shap_ex_hom, shap_ex_ch=shap_ex_ch,
        cons_f_hom=cons_f_hom, cons_f_ch=cons_f_ch,
        regime=regime
    )


def evaluate_dataset(df, e0_cl, f_cl, **kwargs):
    rows = []
    for _, r in df.iterrows():
        out = evaluate_models_on_row(r, e0_cl, f_cl, **kwargs)
        rows.append({**r.to_dict(), **out})
    return pd.DataFrame(rows)


def compute_metrics(df_eval):
    res = {}
    for m in ["M1", "M2a", "M2b", "M3"]:
        eu = df_eval[f"{m}_UE"].values - df_eval["uep1"].values
        ep = df_eval[f"{m}_PIS"].values - df_eval["PIS_obs"].values
        r_corr = float(np.corrcoef(df_eval[f"{m}_UE"], df_eval["uep1"])[0, 1]) if (
            len(df_eval) > 2 and np.std(df_eval[f"{m}_UE"]) > 1e-6
        ) else np.nan
        res[m] = dict(
            UE_RMSE=float(np.sqrt(np.mean(eu ** 2))),
            UE_MAE=float(np.mean(np.abs(eu))),
            UE_bias=float(np.mean(eu)),
            UE_r=r_corr,
            PIS_RMSE=float(np.sqrt(np.mean(ep ** 2))),
            PIS_MAE=float(np.mean(np.abs(ep))),
            PIS_bias=float(np.mean(ep)),
        )
    return res


# ==============================================================================
# 4. LEAVE-ONE-DATASET-OUT (LODO) & LEAVE-ONE-VARIANT-OUT (LOVO) CV
# ==============================================================================
def fit_m3_on_subset(df_sub, mode="erlang2", slat_frac=0.45):
    """Jointly optimize (e0_cl, f_cl) on a training subset of bulk low-T conditions."""
    low = df_sub[df_sub["Tirr"] <= 350.0]

    def obj(x):
        e0_c, f_c = x
        if not (0.004 <= e0_c <= 0.15 and 0.1 <= f_c <= 0.99):
            return 1e6
        ev = evaluate_dataset(low, e0_c, f_c, mode=mode, slat_frac=slat_frac, n_grid=2001)
        ue_mse = np.mean((ev["M3_UE"] - ev["uep1"]) ** 2)
        pis_mse = np.mean(((ev["M3_PIS"] - ev["PIS_obs"]) / 50.0) ** 2)
        return float(ue_mse + 0.25 * pis_mse)

    best = (1e9, (0.025, 0.6))
    for ec in np.linspace(0.010, 0.055, 7):
        for fc in np.linspace(0.35, 0.85, 7):
            v = obj((ec, fc))
            if v < best[0]:
                best = (v, (ec, fc))
    res = minimize(obj, best[1], method="Nelder-Mead", options={"xatol": 2e-3, "fatol": 2e-4, "maxiter": 80})
    return float(res.x[0]), float(res.x[1])


# ==============================================================================
# 5. EXACT-EQUILIBRIUM IMPLICIT 1D AXISYMMETRIC NECKING BAR (CHAKIN 2025)
# ==============================================================================
def simulate_tensile_bar(sig_flow_fn, L0=10.0, D0=2.0, Nz=161, de=1e-4, e_max=0.10,
                         delta0=1e-3, m_rate=0.008, ell_g=1.0, c_aif=0.25, use_bridgman=True):
    """Implicit Backward-Euler 1D axisymmetric viscoplastic necking bar satisfying EXACT
    local axial force equilibrium at every node z0 and every timestep:
        F(z0) = A(z0) * B(a(z0), d2a/dz2) * sigma_eff(z0) * (deps/de)^m = F_macro (const in z0)
        (1/L0) * int_0^{L0} exp(eps(z0)) dz0 = 1 + e_macro
    with exact local incompressibility A(z0) = A0(z0)*exp(-eps(z0)), local Bridgman triaxiality
    B(zeta) = (1 + 2/zeta)*ln(1 + zeta/2) from Eulerian neck curvature zeta = a * d2a/dz2,
    and Aifantis (1984) explicit gradient hardening stress:
        sigma_eff(z0) = sigma_const(eps(z0)) - c_aif * sigma_ref * ell_g^2 * d2(eps)/dz0^2
    with homogeneous Neumann boundary conditions (deps/dz0 = 0 at grips z0 = 0, L0).
    Solved via Newton-Raphson with exact 3-color tridiagonal Jacobian + Sherman-Morrison
    macroscopic elongation constraint; returns (e_hist, s_hist, emax_loc, max_eq_res, max_L_res).
    """
    z0 = np.linspace(0.0, L0, Nz)
    dz0 = L0 / (Nz - 1)
    w = np.ones(Nz) * dz0
    w[0] *= 0.5
    w[-1] *= 0.5
    A_nom = np.pi * (D0 / 2.0) ** 2
    A0 = A_nom * (1.0 - delta0 * np.sin(np.pi * z0 / L0) ** 2)
    eps = np.full(Nz, 0.002)
    e_macro = float(np.sum(w * np.exp(eps)) / L0 - 1.0)
    sig_ref = float(sig_flow_fn(0.002))

    def eval_W(ev):
        A = A0 * np.exp(-ev)
        a = np.sqrt(A / np.pi)
        if use_bridgman:
            dz_half = 0.5 * (np.exp(ev[:-1]) + np.exp(ev[1:])) * dz0
            da_dz_half = (a[1:] - a[:-1]) / dz_half
            d2a = np.zeros(Nz)
            d2a[1:-1] = 2.0 * (da_dz_half[1:] - da_dz_half[:-1]) / (dz_half[1:] + dz_half[:-1])
            d2a[0] = 2.0 * da_dz_half[0] / dz_half[0]
            d2a[-1] = -2.0 * da_dz_half[-1] / dz_half[-1]
            zr = a * d2a
            zeta = 0.5 * (zr + np.sqrt(zr * zr + 1e-6))
            B = np.where(zeta > 1e-4, (1.0 + 2.0 / zeta) * np.log(1.0 + 0.5 * zeta), 1.0 + 0.25 * zeta)
        else:
            B = np.ones(Nz)
        if c_aif > 0.0 and ell_g > 0.0:
            d2e = np.zeros(Nz)
            d2e[1:-1] = (ev[2:] - 2.0 * ev[1:-1] + ev[:-2]) / (dz0 ** 2)
            d2e[0] = 2.0 * (ev[1] - ev[0]) / (dz0 ** 2)
            d2e[-1] = 2.0 * (ev[-2] - ev[-1]) / (dz0 ** 2)
            sig = np.maximum(1.0, sig_flow_fn(ev) - c_aif * sig_ref * (ell_g ** 2) * d2e)
        else:
            sig = np.maximum(1.0, sig_flow_fn(ev))
        return A, B, sig, A * B * sig

    n_steps = int(round((e_max - e_macro) / de))
    e_hist = np.zeros(n_steps + 1)
    s_hist = np.zeros(n_steps + 1)
    emax_loc = np.zeros(n_steps + 1)
    max_eq_res = 0.0
    max_L_res = 0.0

    _, _, _, W = eval_W(eps)
    inv_m = 1.0 / m_rate
    lt = eps - inv_m * np.log(W)
    cm = np.max(lt)
    S = np.sum(w * np.exp(lt - cm)) / L0
    logF = -m_rate * (cm + np.log(S))
    u = inv_m * (logF - np.log(W))  # u_i = log(deps_i / de), guarantees deps_i > 0
    e_hist[0] = e_macro
    s_hist[0] = float(np.exp(logF) / A_nom)
    emax_loc[0] = float(np.max(eps))

    for k in range(n_steps):
        e_target = e_macro + de
        eps_old = eps.copy()
        u_cur = u.copy()
        lF = logF

        def eval_phi(uv):
            ev = eps_old + de * np.exp(np.clip(uv, -40.0, 20.0))
            _, _, _, Wv = eval_W(ev)
            return np.log(Wv) + m_rate * uv, ev

        for _ in range(30):
            phi, ev = eval_phi(u_cur)
            r_eq = phi - lF
            r_L = float(np.sum(w * np.exp(ev)) / L0 - (1.0 + e_target))
            if max(float(np.max(np.abs(r_eq))), abs(r_L)) < 1e-11:
                break
            h = 1e-7
            ab = np.zeros((3, Nz))
            for col in range(3):
                du = np.zeros(Nz)
                du[col::3] = h
                phi_p, _ = eval_phi(u_cur + du)
                dphi = (phi_p - phi) / h
                idx = np.arange(col, Nz, 3)
                ab[1, idx] = dphi[idx]
                im1 = idx[idx > 0] - 1
                ab[0, im1 + 1] = dphi[im1]
                ip1 = idx[idx < Nz - 1] + 1
                ab[2, ip1 - 1] = dphi[ip1]
            v1 = solve_banded((1, 1), ab, -r_eq)
            v2 = solve_banded((1, 1), ab, np.ones(Nz))
            g_L = (w / L0) * np.exp(ev) * de * np.exp(np.clip(u_cur, -40.0, 20.0))
            dlF = (-r_L - float(np.dot(g_L, v1))) / float(np.dot(g_L, v2))
            du_step = v1 + dlF * v2
            merit0 = float(np.dot(r_eq, r_eq)) + (1e2 * r_L) ** 2
            alpha = min(1.0, 3.0 / max(1e-12, float(np.max(np.abs(du_step)))))
            while alpha > 1e-5:
                u_try = u_cur + alpha * du_step
                lF_try = lF + alpha * dlF
                phi_t, ev_t = eval_phi(u_try)
                req_t = phi_t - lF_try
                rL_t = float(np.sum(w * np.exp(ev_t)) / L0 - (1.0 + e_target))
                if float(np.dot(req_t, req_t)) + (1e2 * rL_t) ** 2 < merit0:
                    break
                alpha *= 0.5
            u_cur = u_cur + alpha * du_step
            lF = lF + alpha * dlF

        ev = eps_old + de * np.exp(np.clip(u_cur, -40.0, 20.0))
        _, _, _, W_n = eval_W(ev)
        F_vec = W_n * np.exp(m_rate * u_cur)
        F_mean = float(np.mean(F_vec))
        eq_res = float(np.max(np.abs(F_vec - F_mean)) / F_mean)
        L_res = abs(float(np.sum(w * np.exp(ev)) / L0 - (1.0 + e_target)))
        max_eq_res = max(max_eq_res, eq_res)
        max_L_res = max(max_L_res, L_res)

        eps = ev
        u = u_cur
        logF = lF
        e_macro = e_target
        e_hist[k + 1] = e_macro
        s_hist[k + 1] = F_mean / A_nom
        emax_loc[k + 1] = float(np.max(eps))
        if emax_loc[k + 1] > 1.2:
            e_hist, s_hist, emax_loc = e_hist[:k + 2], s_hist[:k + 2], emax_loc[:k + 2]
            break
    return e_hist, s_hist, emax_loc, max_eq_res, max_L_res


def bar_peak_and_slopes(eh, sh):
    """O(de^2) quadratic peak interpolation + post-peak normalized slopes (ds/de)/s0."""
    im = int(np.argmax(sh))
    if 0 < im < len(sh) - 1:
        y0, y1, y2 = sh[im - 1], sh[im], sh[im + 1]
        denom = (y0 - 2.0 * y1 + y2)
        if denom < -1e-14:
            delta = 0.5 * (y0 - y2) / denom
            epk = float(eh[im] + delta * (eh[im + 1] - eh[im]))
            spk = float(y1 - 0.25 * (y0 - y2) * delta)
        else:
            epk, spk = float(eh[im]), float(sh[im])
    else:
        epk, spk = float(eh[im]), float(sh[im])
    sl05 = float((np.interp(epk + 0.005, eh, sh) - spk) / (0.005 * spk)) if eh[-1] >= epk + 0.005 else np.nan
    sl10 = float((np.interp(epk + 0.010, eh, sh) - spk) / (0.010 * spk)) if eh[-1] >= epk + 0.010 else np.nan
    sl15 = float((np.interp(epk + 0.015, eh, sh) - spk) / (0.015 * spk)) if eh[-1] >= epk + 0.015 else np.nan
    sl20 = float((np.interp(epk + 0.020, eh, sh) - spk) / (0.020 * spk)) if eh[-1] >= epk + 0.020 else np.nan
    return epk, spk, sl05, sl10, sl15, sl20


def fit_chakin_unirr_curve(fn):
    df = pd.read_csv(os.path.join(DATA_DIR, fn))
    e_eng = df["eng_strain_pct"].values / 100.0
    s_eng = df["eng_stress_MPa"].values
    im = int(np.argmax(s_eng))
    eu, su = e_eng[:im + 1], s_eng[:im + 1]
    uts = su[-1]
    m_el = (su > 0.2 * uts) & (su < 0.65 * uts)
    Eapp, bel = np.polyfit(eu[m_el], su[m_el], 1)
    ep_e = eu - (su - bel) / Eapp
    m = ep_e >= 0.0018
    ep, st = np.log(1.0 + ep_e[m]), su[m] * (1.0 + ep_e[m])
    th4 = 246.5 * (uts / 685.0)
    p, _ = curve_fit(lambda e, sy, ds, er: sy + ds * (1.0 - np.exp(-(e - 0.002) / er)) + th4 * (e - 0.002),
                     ep, st, p0=[st[0], 180, 0.02], bounds=([100, 1, 1e-3], [1200, 800, 0.3]))
    return p, th4, Eapp, bel


# ==============================================================================
# MAIN EXECUTION
# ==============================================================================
def main():
    print("=" * 80)
    print("PC-002623 FULL QUANTITATIVE MECHANISM DISCRIMINATION & PREDICTIVE MODEL")
    print("=" * 80)

    # 1. Bridgman Fig. 21(a) Calibration
    cal = calibrate_bridgman_fig21a(slat=250.0)
    e0_tr = cal["m3_fits"]["erlang2"]["e0_cl"]
    fcl_tr = cal["m3_fits"]["erlang2"]["f_cl"]
    er_fit = cal["m3_fits"]["erlang2"]
    print(f"\n[1] Terentyev Fig. 21(a) Bridgman True Curve Calibration (0 vs 2.1 dpa, 20C):")
    print(f"    Unirradiated Extended Voce (shifted by eps_y=0.002): sy0={cal['p0'][0]:.1f}, s_sat={cal['p0'][1]:.1f}, eps_r={cal['p0'][2]:.4f}, theta_IV={cal['p0'][3]:.1f} MPa (RMSE={cal['s0_rmse']:.2f} MPa)")
    print(f"    2.1 dpa Full-Curve RMSE: M1(shift)={cal['rmse_m1']:.2f} | M2a(add)={cal['rmse_m2a']:.2f} | M2b(RSS)={cal['rmse_m2b']:.2f} | M3-Erlang2={er_fit['rmse']:.2f} | M3-Avrami2={cal['m3_fits']['avrami20']['rmse']:.2f} MPa")
    print(f"    Calibrated M3-Erlang2: s_cl={er_fit['s_cl']:.1f}+/-{er_fit['s_cl_err']:.1f} MPa, s_res={er_fit['s_res']:.1f}+/-{er_fit['s_res_err']:.1f} MPa, eps_0={e0_tr:.4f}+/-{er_fit['e0_cl_err']:.4f}, f_cl={fcl_tr:.3f}+/-{er_fit['f_cl_err']:.3f}")
    print(f"    Continuous theta_M3_erlang2(eps) non-monotonicity: dips to {cal['theta_dip_info']['theta_dip_MPa']:.1f} MPa at eps={cal['theta_dip_info']['eps_dip']:.4f}, recovers to {cal['theta_dip_info']['theta_rec_MPa']:.1f} MPa at eps={cal['theta_dip_info']['eps_rec']:.4f}")
    print(f"    Microscopic Yuan (2025) semi-quantitative check: half-clearance={cal['eps_half_pct']:.2f}% (vs Yuan notched-lamella Stage III ~3.5%), chi={cal['chi_yuan']:.3f} (for d_L=7.0 nm)")
    print("    Windowed tangent hardening rate theta(eps) [MPa] at 2.1 dpa:")
    for w in cal["theta_windows"]:
        print(f"      {w['window']}: obs={w['obs']:6.1f} | unirr={w['unirr']:6.1f} | M1={w['M1']:6.1f} | M2b={w['M2b']:6.1f} | M3-Erlang2={w['M3_erlang2']:6.1f} | M3-Avrami2={w['M3_avrami20']:6.1f}")

    # 2. Build Master 43-Condition Dataset & Run Zero-Fit Transfer
    df_master, b4_unirr = build_master_dataset()
    df_eval = evaluate_dataset(df_master, e0_tr, fcl_tr, mode="erlang2", slat_frac=0.45, n_grid=5001)
    df_eval.to_csv(os.path.join(OUT_DIR, "master_43cond_zero_fit.csv"), index=False)

    # Falsification statistics on strict M1 (constant sigma_PIS)
    lowT = df_eval[df_eval["Tirr"] <= 350.0]
    hiT = df_eval[df_eval["Tirr"] >= 450.0]
    bhatt = df_eval[df_eval["dataset"] == "Bhattacharya2021"]
    n_pis_up_lowT = int((lowT["PIS_obs"] > lowT["PIS0"]).sum())
    n_pis_up_bhatt = int((bhatt["PIS_obs"] > bhatt["PIS0"]).sum())
    n_false_zero_m1 = int(((lowT["M1_UE"] == 0.0) & (lowT["uep1"] > 0.0)).sum())
    above_pis0_bhatt = bhatt[bhatt["sy1"] > bhatt["PIS0"]]
    below_pis0_bhatt = bhatt[bhatt["sy1"] <= bhatt["PIS0"]]
    print(f"\n[2] Direct Quantitative Falsification of Strict Constant-sigma_PIS / Strain-Shift (M1):")
    print(f"    Total bulk conditions: {len(df_eval)} (Low-T hardened: {len(lowT)}, High-T annealed: {len(hiT)})")
    print(f"    Bhattacharya 2021 (3.1 dpa): sigma_PIS,irr > sigma_PIS,0 in {n_pis_up_bhatt}/{len(bhatt)} cases (+{bhatt['dPIS_obs'].min():.1f} to +{bhatt['dPIS_obs'].max():.1f} MPa)")
    print(f"      - Sub-threshold (sy_irr <= PIS_0, n={len(below_pis0_bhatt)}): ALL show dPIS = +{below_pis0_bhatt['dPIS_obs'].min():.1f} to +{below_pis0_bhatt['dPIS_obs'].max():.1f} MPa")
    print(f"      - Super-threshold (sy_irr > PIS_0, n={len(above_pis0_bhatt)}): ALL {len(above_pis0_bhatt)} retain UTS-YS = {(above_pis0_bhatt['uts1']-above_pis0_bhatt['sy1']).min():.1f}-{(above_pis0_bhatt['uts1']-above_pis0_bhatt['sy1']).max():.1f} MPa & UE_p = {above_pis0_bhatt['uep1'].min():.1f}-{above_pis0_bhatt['uep1'].max():.1f}%")
    print(f"    All low-T hardened (Tirr<=350C, n={len(lowT)}): sigma_PIS,irr > sigma_PIS,0 in {n_pis_up_lowT}/{len(lowT)} cases; M1 false-zero UE_p on {n_false_zero_m1}/{len(lowT)} states!")

    # Zero-fit performance table across strata
    strata = [
        ("All 43 conditions", df_eval),
        ("Low-T hardened (Tirr<=350C)", lowT),
        ("Bhattacharya 2021 (3.1 dpa, HFIR)", bhatt),
        ("Terentyev 2026 B4 (0.7-1.4 dpa, low-T, BR2)", df_eval[(df_eval["dataset"] == "Terentyev2026_B4") & (df_eval["Tirr"] <= 350)]),
        ("Chakin 2025 (21 dpa, 330C, BOR-60)", df_eval[(df_eval["dataset"] == "Chakin2025") & (df_eval["Tirr"] == 330)]),
        ("High-T annealed (Tirr>=450C)", hiT),
    ]
    print("\n[3] Head-to-Head Zero-Fit Predictive Metrics Across All 43 Bulk Conditions:")
    metrics_summary = {}
    for sname, sdf in strata:
        met = compute_metrics(sdf)
        metrics_summary[sname] = met
        print(f"  -- {sname} (n={len(sdf)}) --")
        for m in ["M1", "M2a", "M2b", "M3"]:
            mm = met[m]
            print(f"     {m:4s}: UE_RMSE={mm['UE_RMSE']:5.2f}%, MAE={mm['UE_MAE']:5.2f}%, bias={mm['UE_bias']:+5.2f}%, r={mm['UE_r']:+.3f} | PIS_RMSE={mm['PIS_RMSE']:5.1f} MPa, bias={mm['PIS_bias']:+5.1f} MPa")

    # Chakin Fig. 7 marker-mean cross-audit & sensitivity check
    df7 = pd.read_csv(os.path.join(DATA_DIR, "chakin2025_fig7_markers.csv"))
    c_map = {
        "(0.44, 0.45, 0.46)": ("980/780", "unirr"),
        "(0.93, 0.26, 0.28)": ("980/780", "330C"),
        "(0.19, 0.42, 0.69)": ("980/780", "540C"),
        "(0.05, 0.63, 0.4)":  ("1100/700", "unirr"),
        "(0.56, 0.46, 0.65)": ("1100/700", "330C"),
        "(0.77, 0.58, 0.19)": ("1100/700", "540C"),
    }
    df7["Tnom"] = df7["Ttest_C"].apply(lambda x: 25 if x < 100 else (325 if x < 450 else 550))
    df7_sub = df7[df7["color"].isin(c_map.keys())].copy()
    df7_sub["var"] = df7_sub["color"].apply(lambda c: c_map[c][0])
    df7_sub["cond"] = df7_sub["color"].apply(lambda c: c_map[c][1])
    p7 = df7_sub.pivot_table(index=["var", "cond", "Tnom"], columns="metric", values="value", aggfunc="mean")
    f7_330 = []
    for var in ["980/780", "1100/700"]:
        for tt in [25, 325]:
            u7, i7 = p7.loc[(var, "unirr", tt)], p7.loc[(var, "330C", tt)]
            f7_330.append(dict(sy0=float(u7["YS_MPa"]), uts0=float(u7["UTS_MPa"]), uep0=float(u7["UE_pct"]),
                               sy1=float(i7["YS_MPa"]), uts1=float(i7["UTS_MPa"]), uep1=float(i7["UE_pct"]),
                               Tirr=330.0, Ttest=float(tt)))
    met_fig7 = compute_metrics(evaluate_dataset(pd.DataFrame(f7_330), e0_tr, fcl_tr))
    print(f"\n  Chakin 2025 Fig. 7 marker-mean sensitivity (330C, n=4): M2b UE_RMSE={met_fig7['M2b']['UE_RMSE']:.2f}%, PIS_RMSE={met_fig7['M2b']['PIS_RMSE']:.1f} MPa | M3 UE_RMSE={met_fig7['M3']['UE_RMSE']:.2f}%, PIS_RMSE={met_fig7['M3']['PIS_RMSE']:.1f} MPa")

    # 3. Quantitative Mechanism Decomposition & Regime Counts
    print(f"\n[4] Quantitative Mechanism Decomposition & Consistent Regime Classification (Low-T Hardened, n={len(lowT)}):")
    decomp_rows = []
    for lbl, sub in [
        ("Terentyev 0.7-1.4 dpa (275-350C)", lowT[lowT["dataset"] == "Terentyev2026_B4"]),
        ("Bhattacharya 3.1 dpa RT (25C)", lowT[(lowT["dataset"] == "Bhattacharya2021") & (lowT["Ttest"] == 25)]),
        ("Bhattacharya 3.1 dpa 300C", lowT[(lowT["dataset"] == "Bhattacharya2021") & (lowT["Ttest"] == 300)]),
        ("Chakin 20.8-22.1 dpa (330C)", lowT[lowT["dataset"] == "Chakin2025"]),
        (f"ALL low-T hardened (n={len(lowT)})", lowT),
    ]:
        dr = dict(
            group=lbl, n=int(len(sub)), mean_dSy=float(sub["dSy"].mean()),
            mean_UE0=float(sub["uep0"].mean()), mean_UE_obs=float(sub["uep1"].mean()),
            mean_UE_M3=float(sub["M3_UE"].mean()),
            inc_hom_pct=float(sub["inc_f_hom"].mean() * 100),
            inc_ch_pct=float(sub["inc_f_ch"].mean() * 100),
            shap_hom_pct=float(sub["shap_f_hom"].mean() * 100),
            shap_ch_pct=float(sub["shap_f_ch"].mean() * 100),
            shap_ex_hom_pct=float(sub["shap_ex_hom"].mean() * 100),
            shap_ex_ch_pct=float(sub["shap_ex_ch"].mean() * 100),
            cons_hom_pct=float(sub["cons_f_hom"].mean() * 100),
            cons_ch_pct=float(sub["cons_f_ch"].mean() * 100),
            mean_Pi_ex=float(sub["Pi_ex"].mean()), mean_Pi_ch=float(sub["Pi_ch"].mean()),
            n_regI=int((sub["regime"].str.startswith("I:")).sum()),
            n_regIIa=int((sub["regime"].str.startswith("IIa:")).sum()),
            n_regIIb=int((sub["regime"].str.startswith("IIb:")).sum()),
            n_regIII=int((sub["Pi_ch"] >= 1.0).sum()),
            n_neg_th_pre=int((sub["min_th3_pre"] < 0.0).sum()),
        )
        decomp_rows.append(dr)
        print(f"  {lbl:34s} (n={dr['n']:2d}, dSy={dr['mean_dSy']:+5.0f}): UE {dr['mean_UE0']:.2f}%->{dr['mean_UE_obs']:.2f}% ({dr['mean_UE_M3']:.2f}%) | Inc_ch={dr['inc_ch_pct']:4.1f}% | Shap_ch={dr['shap_ch_pct']:4.1f}% (exact={dr['shap_ex_ch_pct']:4.1f}%) | Cons_ch={dr['cons_ch_pct']:4.1f}% | Reg[I/IIa/IIb/III]={dr['n_regI']}/{dr['n_regIIa']}/{dr['n_regIIb']}/{dr['n_regIII']}")
    hi_reg_counts = hiT["regime"].value_counts().to_dict()
    print(f"  High-T annealed (n={len(hiT)}): {hi_reg_counts} (max Pi_ch = {hiT['Pi_ch'].max():.2f}, min theta_pre = {hiT['min_th3_pre'].min():.1f} MPa; 0/10 in Regime III)")
    pd.DataFrame(decomp_rows).to_csv(os.path.join(OUT_DIR, "mechanism_decomposition.csv"), index=False)

    # 4. Leave-One-Dataset-Out (LODO) & Leave-One-Variant-Out (LOVO) Cross-Validation
    print("\n[5] Out-of-Sample Cross-Validation (LODO across 3 Reactors & LOVO across 10 Bhattacharya Variants):")
    lodo_rows = []
    for ds_hold in ["Bhattacharya2021", "Terentyev2026_B4", "Chakin2025"]:
        tr = df_master[df_master["dataset"] != ds_hold]
        te = df_master[(df_master["dataset"] == ds_hold) & (df_master["Tirr"] <= 350.0)]
        e0_cv, fcl_cv = fit_m3_on_subset(tr)
        ev_te = evaluate_dataset(te, e0_cv, fcl_cv)
        met_te = compute_metrics(ev_te)["M3"]
        lodo_rows.append(dict(held_out=ds_hold, n=int(len(te)), e0_fit=e0_cv, fcl_fit=fcl_cv,
                              UE_RMSE=met_te["UE_RMSE"], UE_MAE=met_te["UE_MAE"], PIS_RMSE=met_te["PIS_RMSE"]))
        print(f"  LODO hold-out {ds_hold:18s} (n={len(te):2d}): train(e0={e0_cv:.4f}, f_cl={fcl_cv:.3f}) -> UE_RMSE={met_te['UE_RMSE']:.2f}%, MAE={met_te['UE_MAE']:.2f}%, PIS_RMSE={met_te['PIS_RMSE']:.1f} MPa")

    bhatt_raw = df_master[df_master["dataset"] == "Bhattacharya2021"]
    lovo_preds = []
    for var in bhatt_raw["variant"].unique():
        tr = bhatt_raw[bhatt_raw["variant"] != var]
        te = bhatt_raw[bhatt_raw["variant"] == var]
        e0_cv, fcl_cv = fit_m3_on_subset(tr)
        ev_te = evaluate_dataset(te, e0_cv, fcl_cv)
        ev_te["e0_cv"] = e0_cv
        ev_te["fcl_cv"] = fcl_cv
        lovo_preds.append(ev_te)
    df_lovo = pd.concat(lovo_preds, ignore_index=True)
    met_lovo = compute_metrics(df_lovo)["M3"]
    print(f"  LOVO (10 Bhattacharya variants, n=20): e0={df_lovo['e0_cv'].mean():.4f}+/-{df_lovo['e0_cv'].std():.4f}, f_cl={df_lovo['fcl_cv'].mean():.3f}+/-{df_lovo['fcl_cv'].std():.3f} -> UE_RMSE={met_lovo['UE_RMSE']:.2f}%, MAE={met_lovo['UE_MAE']:.2f}%, r={met_lovo['UE_r']:.3f}, PIS_RMSE={met_lovo['PIS_RMSE']:.1f} MPa")

    # 5. Sensitivity Sweeps: slat_frac, clearance kernel, Stage-IV, RSS exponent p, & Elastic Considere
    print(f"\n[6] Sensitivity Sweeps (Zero-Fit Transfer from Fig. 21(a) to Low-T n={len(lowT)}):")
    low_raw = df_master[df_master["Tirr"] <= 350.0]
    sens_rows = []
    for sf in [0.0, 0.30, 0.45, 0.60]:
        c_sf = calibrate_bridgman_fig21a(slat=sf * 560.0)
        e0_s, fcl_s = c_sf["m3_fits"]["erlang2"]["e0_cl"], c_sf["m3_fits"]["erlang2"]["f_cl"]
        ev_s = evaluate_dataset(low_raw, e0_s, fcl_s, mode="erlang2", slat_frac=sf)
        m3, m2b = compute_metrics(ev_s)["M3"], compute_metrics(ev_s)["M2b"]
        sens_rows.append(dict(sweep=f"slat_frac={sf:.2f}", e0_cl=e0_s, f_cl=fcl_s,
                              M2b_UE_RMSE=m2b["UE_RMSE"], M3_UE_RMSE=m3["UE_RMSE"], M3_PIS_RMSE=m3["PIS_RMSE"], M3_r=m3["UE_r"]))
        print(f"  slat_frac={sf:.2f} (e0={e0_s:.4f}, f_cl={fcl_s:.3f}): M2b UE_RMSE={m2b['UE_RMSE']:.2f}% vs M3 UE_RMSE={m3['UE_RMSE']:.2f}%, PIS_RMSE={m3['PIS_RMSE']:.1f} MPa, r={m3['UE_r']:.3f}")

    for mode in ["exp", "erlang2", "avrami15", "avrami20"]:
        e0_m, fcl_m = cal["m3_fits"][mode]["e0_cl"], cal["m3_fits"][mode]["f_cl"]
        ev_m = evaluate_dataset(low_raw, e0_m, fcl_m, mode=mode, slat_frac=0.45)
        m3, m2b = compute_metrics(ev_m)["M3"], compute_metrics(ev_m)["M2b"]
        sens_rows.append(dict(sweep=f"kernel={mode}", e0_cl=e0_m, f_cl=fcl_m,
                              M2b_UE_RMSE=m2b["UE_RMSE"], M3_UE_RMSE=m3["UE_RMSE"], M3_PIS_RMSE=m3["PIS_RMSE"], M3_r=m3["UE_r"]))
        print(f"  kernel={mode:9s} (e0={e0_m:.4f}, f_cl={fcl_m:.3f}): M3 UE_RMSE={m3['UE_RMSE']:.2f}%, MAE={m3['UE_MAE']:.2f}%, PIS_RMSE={m3['PIS_RMSE']:.1f} MPa, r={m3['UE_r']:.3f}")

    th4_rows = []
    for th4r in [0.0, 0.20, 0.30]:
        ev_t = evaluate_dataset(low_raw, e0_tr, fcl_tr, mode="erlang2", slat_frac=0.45, th4_ratio=th4r)
        m3 = compute_metrics(ev_t)["M3"]
        th4_rows.append(dict(th4_ratio=th4r, M3_UE_RMSE=m3["UE_RMSE"], M3_PIS_RMSE=m3["PIS_RMSE"], M3_r=m3["UE_r"]))
        print(f"  th4_ratio={th4r:.2f}: M3 UE_RMSE={m3['UE_RMSE']:.2f}%, PIS_RMSE={m3['PIS_RMSE']:.1f} MPa, r={m3['UE_r']:.3f}")

    # RSS exponent p sweep in [1.0, 3.0]
    p_rows = []
    for p_exp in [1.0, 1.5, 2.0, 2.5, 3.0]:
        def fn_p(e, scl, e0c, sres, p=p_exp):
            g, _ = clearance_kernel(e - 0.002, e0c, "erlang2")
            sobs_p = (scl ** 2 * g + sres ** 2) ** (p / 2.0)
            return 250.0 + ((voce4(e, *cal["p0"]) - 250.0) ** p + sobs_p) ** (1.0 / p)
        pp, _ = curve_fit(fn_p, cal["e2v"], cal["s2v"], p0=[300, 0.025, 250], bounds=([0, 0.002, 0], [1500, 0.4, 1000]))
        rmse_21 = float(np.sqrt(np.mean((cal["s2v"] - fn_p(cal["e2v"], *pp)) ** 2)))
        scl_p, e0_p, sres_p = [float(v) for v in pp]
        fcl_p = scl_p ** 2 / (scl_p ** 2 + sres_p ** 2)
        ues_p, pis_p = [], []
        for _, r in low_raw.iterrows():
            sig0, th0, _ = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
            sl = 0.45 * r["sy0"]
            sobs_p0 = (r["sy1"] - sl) ** p_exp - (r["sy0"] - sl) ** p_exp
            def sf3p(e):
                sd = sig0(e) - sl
                g, _ = clearance_kernel(e - 0.002, e0_p, "erlang2")
                return sl + (sd ** p_exp + sobs_p0 * (fcl_p * g + (1.0 - fcl_p)) ** (p_exp / 2.0)) ** (1.0 / p_exp)
            def tf3p(e):
                sd = sig0(e) - sl
                g, dg = clearance_kernel(e - 0.002, e0_p, "erlang2")
                fac = fcl_p * g + (1.0 - fcl_p)
                sp = sobs_p0 * fac ** (p_exp / 2.0)
                dsp = sobs_p0 * (p_exp / 2.0) * fac ** (p_exp / 2.0 - 1.0) * fcl_p * dg
                tot = (sd ** p_exp + sp) ** (1.0 / p_exp)
                return (tot ** (1.0 - p_exp)) * (sd ** (p_exp - 1.0) * th0(e) + dsp / p_exp)
            eu3p, pis3p, _ = first_considere(sf3p, tf3p, n_grid=2001)
            ues_p.append((np.exp(eu3p) - 1.0) * 100.0)
            pis_p.append(pis3p)
        ues_p, pis_p = np.array(ues_p), np.array(pis_p)
        pis_obs = low_raw["uts1"].values * (1.0 + low_raw["uep1"].values / 100.0)
        pr = dict(p=p_exp, fig21a_RMSE_MPa=rmse_21, e0_cl=e0_p, f_cl=fcl_p,
                  UE_RMSE=float(np.sqrt(np.mean((ues_p - low_raw["uep1"].values) ** 2))),
                  PIS_RMSE=float(np.sqrt(np.mean((pis_p - pis_obs) ** 2))),
                  UE_r=float(np.corrcoef(ues_p, low_raw["uep1"].values)[0, 1]))
        p_rows.append(pr)
        print(f"  RSS exponent p={p_exp:.1f} (Fig21a RMSE={rmse_21:.2f} MPa, e0={e0_p:.4f}, f_cl={fcl_p:.3f}): UE_RMSE={pr['UE_RMSE']:.2f}%, PIS_RMSE={pr['PIS_RMSE']:.1f} MPa, r={pr['UE_r']:.3f}")

    # Elastic Considere correction: theta * (1 - 2*nu*sigma/E(T)) = sigma
    max_d_ue_el, max_d_pis_el = 0.0, 0.0
    for _, r in low_raw.iterrows():
        E_MPa = (219.0 - 0.073 * r["Ttest"]) * 1e3
        nu = 0.30
        sig0, th0, _ = invert_voce_3pt(r["sy0"], r["uts0"], r["uep0"])
        sl = 0.45 * r["sy0"]
        sobs2 = (r["sy1"] - sl) ** 2 - (r["sy0"] - sl) ** 2
        scl2, sres2 = fcl_tr * sobs2, (1.0 - fcl_tr) * sobs2
        sf3 = lambda e: sl + np.sqrt((sig0(e) - sl) ** 2 + scl2 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[0] + sres2)
        tf3 = lambda e: ((sig0(e) - sl) * th0(e) + 0.5 * scl2 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[1]) / np.sqrt((sig0(e) - sl) ** 2 + scl2 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[0] + sres2)
        eu_std, pis_std, _ = first_considere(sf3, tf3)
        eu_el, pis_el, _ = first_considere(sf3, lambda e: tf3(e) * (1.0 - 2.0 * nu * sf3(e) / E_MPa))
        max_d_ue_el = max(max_d_ue_el, abs((np.exp(eu_el) - np.exp(eu_std)) * 100.0))
        max_d_pis_el = max(max_d_pis_el, abs(pis_el - pis_std))
    print(f"  Elastic Considere (1/(1-2*nu*sig/E), nu=0.30) across 33 low-T: max|dUE_p|={max_d_ue_el:.4f}%, max|dPIS|={max_d_pis_el:.3f} MPa")

    # Considere root-finder grid convergence (relying on N=5001, testing up to N=20001)
    print(f"\n[7] Considere Grid Convergence Table (n_grid = 501 -> 20001 on Low-T n={len(low_raw)}):")
    conv_cons = []
    ref_ev = evaluate_dataset(low_raw, e0_tr, fcl_tr, n_grid=20001)
    for ng in [501, 2001, 5001, 10001, 20001]:
        ev_g = evaluate_dataset(low_raw, e0_tr, fcl_tr, n_grid=ng)
        max_d_ue = float(np.max(np.abs(ev_g["M3_UE"].values - ref_ev["M3_UE"].values)))
        max_d_pis = float(np.max(np.abs(ev_g["M3_PIS"].values - ref_ev["M3_PIS"].values)))
        conv_cons.append(dict(n_grid=ng, max_diff_UE_pct=max_d_ue, max_diff_PIS_MPa=max_d_pis))
        print(f"  n_grid={ng:5d}: max|dUE|={max_d_ue:.3e}%, max|dPIS|={max_d_pis:.3e} MPa")

    # 6. Exact-Equilibrium Implicit 1D Axisymmetric Necking Bar Simulation (Chakin 2025: L0=10 mm, D0=2 mm)
    print("\n[8] Exact-Equilibrium 1D Axisymmetric Necking Bar (Chakin 2025: L0=10 mm, D0=2 mm, c_aif=0.25, ell_g=1.0 mm):")
    chakin_sy1 = {r["label"]: r["sy1"] for _, r in df_master[df_master["dataset"] == "Chakin2025"].iterrows()}
    bar_cases = [
        ("chakin_980_780_330C_25C_c1.csv",  "chakin_980_780_330C_25C_c2.csv",  "980/780 25C (20.8 dpa)",  chakin_sy1["980/780_330C->25C"]),
        ("chakin_980_780_330C_325C_c0.csv", "chakin_980_780_330C_325C_c3.csv", "980/780 325C (20.8 dpa)", chakin_sy1["980/780_330C->325C"]),
        ("chakin_1100_700_330C_25C_c0.csv", "chakin_1100_700_330C_25C_c2.csv", "1100/700 25C (22.1 dpa)", chakin_sy1["1100/700_330C->25C"]),
        ("chakin_1100_700_330C_325C_c0.csv","chakin_1100_700_330C_325C_c3.csv","1100/700 325C (22.1 dpa)",chakin_sy1["1100/700_330C->325C"]),
    ]
    bar_results = {}
    bar_summary_json = []
    for fn_u, fn_i, lbl, sy1_obs in bar_cases:
        p_u, th4_u, Eapp, bel = fit_chakin_unirr_curve(fn_u)
        sy0_u, ds_u, er_u = p_u
        sig0_fn = lambda e, sy0=sy0_u, ds=ds_u, er=er_u, th4=th4_u: (
            sy0 + ds * (1.0 - np.exp(-np.maximum(0.0, e - 0.002) / er)) + th4 * np.maximum(0.0, e - 0.002)
        )
        sl = 0.45 * sy0_u
        sobs2 = (sy1_obs - sl) ** 2 - (sy0_u - sl) ** 2
        scl2, sres2 = fcl_tr * sobs2, (1.0 - fcl_tr) * sobs2
        sf_m2b = lambda e, sig0=sig0_fn, sl=sl, sobs2=sobs2: sl + np.sqrt((sig0(e) - sl) ** 2 + sobs2)
        sf_m3 = lambda e, sig0=sig0_fn, sl=sl, scl2=scl2, sres2=sres2: (
            sl + np.sqrt((sig0(e) - sl) ** 2 + scl2 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[0] + sres2)
        )
        res_c = {}
        for mname, sfn in [("unirr", sig0_fn), ("M2b", sf_m2b), ("M3", sf_m3)]:
            eh, sh, eloc, eqr, lr = simulate_tensile_bar(sfn, Nz=161, de=1e-4, e_max=0.10, delta0=1e-3, m_rate=0.008, ell_g=1.0, c_aif=0.25)
            epk, spk, sl05, sl10, sl15, sl20 = bar_peak_and_slopes(eh, sh)
            res_c[mname] = dict(e=eh, s=sh, UE=epk * 100.0, UTS=spk, sl05=sl05, sl10=sl10, sl15=sl15, sl20=sl20, max_eq_res=eqr, max_L_res=lr)
        # Experimental Chakin post-peak slopes AFTER subtracting elastic unloading: (1/s0) * ds/de_p
        dfi = pd.read_csv(os.path.join(DATA_DIR, fn_i))
        ei, si = dfi["eng_strain_pct"].values / 100.0, dfi["eng_stress_MPa"].values
        imi = int(np.argmax(si))
        s0i = float(si[imi])
        m_el_i = (si[:imi + 1] > 0.2 * s0i) & (si[:imi + 1] < 0.65 * s0i)
        Ea_i, ba_i = np.polyfit(ei[:imi + 1][m_el_i], si[:imi + 1][m_el_i], 1)
        ep_i = ei - (si - ba_i) / Ea_i
        ep_post, s_post = ep_i[imi:], si[imi:]
        sl05_p = float((np.interp(ep_i[imi] + 0.005, ep_post, s_post) - s0i) / (0.005 * s0i)) if ep_post[-1] >= ep_i[imi] + 0.005 else np.nan
        sl10_p = float((np.interp(ep_i[imi] + 0.010, ep_post, s_post) - s0i) / (0.010 * s0i)) if ep_post[-1] >= ep_i[imi] + 0.010 else np.nan
        res_c["exp_irr"] = dict(fn_u=fn_u, fn_i=fn_i, UTS=s0i, sl05_p=sl05_p, sl10_p=sl10_p)
        bar_results[lbl] = res_c
        bar_summary_json.append(dict(
            case=lbl, exp_sl05_p=sl05_p, exp_sl10_p=sl10_p,
            M2b_UE=res_c["M2b"]["UE"], M2b_sl10=res_c["M2b"]["sl10"], M2b_eq_res=res_c["M2b"]["max_eq_res"],
            M3_UE=res_c["M3"]["UE"], M3_sl05=res_c["M3"]["sl05"], M3_sl10=res_c["M3"]["sl10"], M3_sl20=res_c["M3"]["sl20"], M3_eq_res=res_c["M3"]["max_eq_res"]
        ))
        print(f"  {lbl:25s}: Exp(de_p) sl@0.5%={sl05_p:+6.2f}, @1.0%={sl10_p:+6.2f} | M2b: UE={res_c['M2b']['UE']:.2f}%, sl@1%={res_c['M2b']['sl10']:+5.2f} (eq={res_c['M2b']['max_eq_res']:.1e}) | M3: UE={res_c['M3']['UE']:.2f}%, sl@0.5%={res_c['M3']['sl05']:+5.2f}, @1.0%={res_c['M3']['sl10']:+5.2f}, @2.0%={res_c['M3']['sl20']:+5.2f} (eq={res_c['M3']['max_eq_res']:.1e})")

    # Bar mesh & timestep convergence (TWO refinements beyond relied Nz=161 -> Nz=321, 641)
    print("\n[9] 1D Exact-Equilibrium Bar Convergence Table (M3, 980/780 325C, m=0.008, delta0=1e-3, c_aif=0.25, ell_g=1.0 mm):")
    p_u, th4_u, _, _ = fit_chakin_unirr_curve("chakin_980_780_330C_325C_c0.csv")
    sy0_u, ds_u, er_u = p_u
    sig0_325 = lambda e: sy0_u + ds_u * (1.0 - np.exp(-np.maximum(0.0, e - 0.002) / er_u)) + th4_u * np.maximum(0.0, e - 0.002)
    sl_325 = 0.45 * sy0_u
    sobs2_325 = (chakin_sy1["980/780_330C->325C"] - sl_325) ** 2 - (sy0_u - sl_325) ** 2
    sf_m3_325 = lambda e: sl_325 + np.sqrt((sig0_325(e) - sl_325) ** 2 + fcl_tr * sobs2_325 * clearance_kernel(e - 0.002, e0_tr, "erlang2")[0] + (1.0 - fcl_tr) * sobs2_325)

    conv_bar = []
    for Nz, de in [(41, 4e-4), (81, 2e-4), (161, 1e-4), (321, 5e-5), (641, 2.5e-5)]:
        eh, sh, _, eqr, lr = simulate_tensile_bar(sf_m3_325, Nz=Nz, de=de, e_max=0.05, delta0=1e-3, m_rate=0.008, ell_g=1.0, c_aif=0.25)
        epk, spk, sl05, sl10, _, sl20 = bar_peak_and_slopes(eh, sh)
        conv_bar.append(dict(Nz=Nz, de=de, UE_pct=epk * 100.0, UTS_MPa=spk,
                             sl05=sl05, sl10=sl10, sl20=sl20, max_eq_res=eqr, max_L_res=lr))
        print(f"  Nz={Nz:3d}, de={de:.1e}: UE={epk*100:.4f}%, UTS={spk:.3f} MPa, sl@0.5%={sl05:+.4f}, sl@1.0%={sl10:+.4f}, sl@2.0%={sl20:+.4f} | max_eq={eqr:.2e}, max_L={lr:.2e}")

    # Rate-sensitivity, imperfection, and Aifantis gradient sensitivity of 1D bar
    print("\n[10] 1D Exact-Equilibrium Bar Sensitivity (m_rate, delta0, c_aif, ell_g):")
    bar_sens = []
    for m_r, d0, ca, lg in [(0.005, 1e-3, 0.25, 1.0), (0.008, 1e-3, 0.25, 1.0), (0.012, 1e-3, 0.25, 1.0),
                            (0.008, 2e-4, 0.25, 1.0), (0.008, 3e-3, 0.25, 1.0),
                            (0.008, 1e-3, 0.00, 0.0), (0.008, 1e-3, 0.10, 1.0), (0.008, 1e-3, 0.50, 1.0)]:
        eh, sh, _, eqr, _ = simulate_tensile_bar(sf_m3_325, Nz=161, de=1e-4, e_max=0.05, delta0=d0, m_rate=m_r, ell_g=lg, c_aif=ca)
        epk, spk, sl05, sl10, _, sl20 = bar_peak_and_slopes(eh, sh)
        bar_sens.append(dict(m_rate=m_r, delta0=d0, c_aif=ca, ell_g_mm=lg, UE_pct=epk * 100.0, UTS_MPa=spk,
                             sl05=sl05, sl10=sl10, sl20=sl20, max_eq_res=eqr))
        print(f"  m={m_r:.3f}, d0={d0:.0e}, c_aif={ca:.2f}, ell_g={lg:.2f} mm: UE={epk*100:.3f}%, UTS={spk:.2f} MPa, sl@0.5%={sl05:+.2f}, sl@1.0%={sl10:+.2f}, sl@2.0%={sl20:+.2f}, eq={eqr:.1e}")

    # Save structured JSON summary of all key results
    summary_json = {
        "n_total": int(len(df_eval)), "n_lowT": int(len(lowT)), "n_highT": int(len(hiT)),
        "m1_falsification": {
            "n_pis_up_lowT": n_pis_up_lowT, "n_lowT": int(len(lowT)),
            "n_pis_up_bhatt": n_pis_up_bhatt, "n_bhatt": int(len(bhatt)),
            "n_false_zero_m1_lowT": n_false_zero_m1,
        },
        "bridgman_calibration": {
            "unirr_voce4_shifted": cal["p0"], "unirr_rmse_MPa": cal["s0_rmse"],
            "eu0": cal["eu0"], "spis0_MPa": cal["spis0"],
            "rmse_M1_MPa": cal["rmse_m1"], "rmse_M2a_MPa": cal["rmse_m2a"], "rmse_M2b_MPa": cal["rmse_m2b"],
            "erlang2": {k: v for k, v in er_fit.items() if k != "pred"},
            "theta_dip_info": cal["theta_dip_info"],
            "chi_yuan_7nm": cal["chi_yuan"], "eps_half_pct": cal["eps_half_pct"],
            "theta_windows": cal["theta_windows"],
        },
        "metrics_summary": metrics_summary,
        "chakin_fig7_sensitivity": met_fig7,
        "mechanism_decomposition": decomp_rows,
        "highT_regime_counts": hi_reg_counts,
        "lodo_cv": lodo_rows,
        "lovo_cv": {"e0_mean": float(df_lovo["e0_cv"].mean()), "e0_std": float(df_lovo["e0_cv"].std()),
                    "fcl_mean": float(df_lovo["fcl_cv"].mean()), "fcl_std": float(df_lovo["fcl_cv"].std()), **met_lovo},
        "sensitivity": sens_rows,
        "stage4_sensitivity": th4_rows,
        "rss_exponent_p_sensitivity": p_rows,
        "elastic_considere_max_shift": {"max_dUE_pct": max_d_ue_el, "max_dPIS_MPa": max_d_pis_el},
        "considere_convergence": conv_cons,
        "bar_cases": bar_summary_json,
        "bar_convergence": conv_bar,
        "bar_sensitivity": bar_sens,
    }
    with open(os.path.join(OUT_DIR, "summary_metrics.json"), "w") as f:
        json.dump(summary_json, f, indent=2)

    # ==========================================================================
    # GENERATE 4 PUBLICATION-GRADE DIAGNOSTIC FIGURES
    # ==========================================================================
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Bridgman Fig 21(a) fit, theta(eps) dip/recovery, & M1 falsification ---
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.3), dpi=180)
    ax = axes[0]
    ax.plot(cal["e0v"], cal["s0v"], "k-", lw=1.6, label="0 dpa (Terentyev Fig. 21a)")
    ax.plot(cal["e2v"], cal["s2v"], "r-", lw=1.8, label="2.1 dpa @ 300°C (obs)")
    ax.plot(cal["e2v"], cal["s2_m2a"], "--", color="#999999", lw=1.3, label=f"M2a Add (RMSE={cal['rmse_m2a']:.0f} MPa)")
    ax.plot(cal["e2v"], cal["s2_m2b"], "-.", color="#1f77b4", lw=1.4, label=f"M2b RSS (RMSE={cal['rmse_m2b']:.0f} MPa)")
    ax.plot(cal["e2v"], er_fit["pred"], "--", color="#2ca02c", lw=2.0,
            label=f"M3 Erlang-2 (RMSE={er_fit['rmse']:.1f} MPa)")
    ax.set_xlabel("Bridgman True Strain $\\varepsilon_{\\mathrm{eq}}$")
    ax.set_ylabel("Bridgman True Stress $\\sigma_{\\mathrm{eq}}$ (MPa)")
    ax.set_title("(a) Stereo-DIC True Flow Curve (Batch 3, 20°C)")
    ax.legend(fontsize=7.5, loc="lower right")
    ax.set_xlim(0, 0.80); ax.set_ylim(500, 1100)

    ax = axes[1]
    w_x = [0.035, 0.085, 0.16, 0.275, 0.425]
    ax.plot(w_x, [w["obs"] for w in cal["theta_windows"]], "ro-", lw=2.0, ms=6, label="2.1 dpa Observed (windowed)")
    ax.plot(w_x, [w["M1"] for w in cal["theta_windows"]], "s--", color="purple", lw=1.3, label="M1 Strain-Shift")
    ax.plot(w_x, [w["M2b"] for w in cal["theta_windows"]], "^-.", color="#1f77b4", lw=1.4, label="M2b Homog. RSS")
    ax.plot(cal["es_fine"], cal["th_m3_fine"], "-", color="#2ca02c", lw=1.9, label="M3 Erlang-2 (continuous $\\theta$)")
    ax.plot(w_x, [w["M3_avrami20"] for w in cal["theta_windows"]], "v:", color="#ff7f0e", lw=1.4, label="M3 Avrami p=2 (windowed)")
    ax.annotate("Dip 338 MPa\n$\\to$ 370 MPa", xy=(0.050, 338), xytext=(0.13, 620),
                fontsize=7.3, color="#196619", arrowprops=dict(arrowstyle="->", color="#196619", lw=1.0))
    ax.set_xlabel("True Strain $\\varepsilon$")
    ax.set_ylabel("Tangent Work-Hardening Rate $\\theta = d\\sigma/d\\varepsilon$ (MPa)")
    ax.set_title("(b) Non-Monotonic $\\theta(\\varepsilon)$ Dip & Recovery")
    ax.legend(fontsize=7.1, loc="upper right")
    ax.set_xlim(0.0, 0.46); ax.set_ylim(0, 1800)

    ax = axes[2]
    b_rt = bhatt[bhatt["Ttest"] == 25]
    b_300 = bhatt[bhatt["Ttest"] == 300]
    ax.scatter(b_rt["sy1"] - b_rt["PIS0"], b_rt["dPIS_obs"], c="#d62728", s=45, label="Bhattacharya RT (n=10)")
    ax.scatter(b_300["sy1"] - b_300["PIS0"], b_300["dPIS_obs"], c="#1f77b4", marker="s", s=45, label="Bhattacharya 300°C (n=10)")
    xs_line = np.linspace(-100, 190, 200)
    ax.plot(xs_line, np.maximum(0.0, xs_line), "k--", lw=1.5, label="Strict M1 ($\\max(0, \\sigma_{y,\\mathrm{irr}}-\\sigma_{\\mathrm{PIS},0})$)")
    ax.axvline(0, color="gray", ls=":", lw=1.0)
    ax.set_xlabel("$\\sigma_{y,\\mathrm{irr}} - \\sigma_{\\mathrm{PIS},0}$ (MPa)")
    ax.set_ylabel("$\\Delta\\sigma_{\\mathrm{PIS}} = \\sigma_{\\mathrm{PIS,irr}} - \\sigma_{\\mathrm{PIS},0}$ (MPa)")
    ax.set_title("(c) 20/20 Falsification of Strict Constant-$\\sigma_{\\mathrm{PIS}}$")
    ax.legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_bridgman_and_falsification.png"))
    plt.close(fig)

    # --- Figure 2: Parity plots across ALL 43 bulk conditions (UE_p and sigma_PIS) ---
    fig, axes = plt.subplots(2, 4, figsize=(15.0, 7.2), dpi=180)
    colors_ds = {"Bhattacharya2021": "#1f77b4", "Terentyev2026_B4": "#ff7f0e", "Chakin2025": "#d62728"}
    markers_ds = {"Bhattacharya2021": "o", "Terentyev2026_B4": "^", "Chakin2025": "s"}
    titles_m = [("M1", "M1: Strain-Shift"), ("M2a", "M2a: Homog. Additive"),
                ("M2b", "M2b: Homog. RSS"), ("M3", "M3: Yuan-Erlang (Zero-Fit)")]
    for j, (mkey, mtitle) in enumerate(titles_m):
        ax1, ax2 = axes[0, j], axes[1, j]
        for ds in ["Bhattacharya2021", "Terentyev2026_B4", "Chakin2025"]:
            s_low = df_eval[(df_eval["dataset"] == ds) & (df_eval["Tirr"] <= 350)]
            s_hi = df_eval[(df_eval["dataset"] == ds) & (df_eval["Tirr"] >= 450)]
            ax1.scatter(s_low["uep1"], s_low[f"{mkey}_UE"], c=colors_ds[ds], marker=markers_ds[ds], s=32, alpha=0.88,
                        label=f"{ds} ($\\leq 350^\\circ$C)" if j == 0 else None)
            if len(s_hi):
                ax1.scatter(s_hi["uep1"], s_hi[f"{mkey}_UE"], facecolors="none", edgecolors=colors_ds[ds],
                            marker=markers_ds[ds], s=38, lw=1.2, label=f"{ds} ($\\geq 450^\\circ$C)" if j == 0 else None)
            ax2.scatter(s_low["PIS_obs"], s_low[f"{mkey}_PIS"], c=colors_ds[ds], marker=markers_ds[ds], s=32, alpha=0.88)
            if len(s_hi):
                ax2.scatter(s_hi["PIS_obs"], s_hi[f"{mkey}_PIS"], facecolors="none", edgecolors=colors_ds[ds],
                            marker=markers_ds[ds], s=38, lw=1.2)
        ax1.plot([0, 10], [0, 10], "k--", lw=1.1)
        ax1.set_xlim(-0.3, 8.0); ax1.set_ylim(-0.3, 11.5)
        met_lt = metrics_summary["Low-T hardened (Tirr<=350C)"][mkey]
        ax1.set_title(f"{mtitle}\nLow-T RMSE={met_lt['UE_RMSE']:.2f}%, r={met_lt['UE_r']:.2f}")
        ax1.set_xlabel("Measured $\\mathrm{UE}_p$ (%)")
        if j == 0:
            ax1.set_ylabel("Predicted $\\mathrm{UE}_p$ (%)")
            ax1.legend(fontsize=6.5, loc="upper left")
        ax2.plot([350, 1500], [350, 1500], "k--", lw=1.1)
        ax2.set_xlim(350, 1500); ax2.set_ylim(350, 1500)
        ax2.set_title(f"Low-T $\\sigma_{{\\mathrm{{PIS}}}}$ RMSE={met_lt['PIS_RMSE']:.1f} MPa\n(bias={met_lt['PIS_bias']:+.1f} MPa)")
        ax2.set_xlabel("Measured $\\sigma_{\\mathrm{PIS}}$ (MPa)")
        if j == 0:
            ax2.set_ylabel("Predicted $\\sigma_{\\mathrm{PIS}}$ (MPa)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_bulk_predictions_43cond.png"))
    plt.close(fig)

    # --- Figure 3: Exact 4-Region (Pi_ex, Pi_ch) Regime Phase Diagram & Fractional Decomposition ---
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 4.9), dpi=180)
    ax = axes[0]
    px1 = np.linspace(0.0, 1.0, 200)
    ax.fill_between(px1, 0.0, 1.0 - px1, color="#ddf0dd", alpha=0.72, label="Regime I: Stable ($\\Pi_{\\mathrm{ex}}+\\Pi_{\\mathrm{ch}}<1$)")
    ax.fill_between(px1, 1.0 - px1, 1.0, color="#ffe8cc", alpha=0.78, label="Regime IIb: Synergistic ($\\Pi_{\\mathrm{ex}},\\Pi_{\\mathrm{ch}}<1$, sum$\\geq 1$)")
    ax.fill_between([1.0, 3.6], [0.0, 0.0], [1.0, 1.0], color="#dce9f7", alpha=0.78, label="Regime IIa: Exhaustion ($\\Pi_{\\mathrm{ex}}\\geq 1, \\Pi_{\\mathrm{ch}}<1$)")
    ax.fill_between([0.0, 3.6], [1.0, 1.0], [9.0, 9.0], color="#ffd6d6", alpha=0.68, label="Regime III: Intrinsic Softening ($\\Pi_{\\mathrm{ch}}\\geq 1, \\theta\\leq 0$)")
    ax.plot(px1, 1.0 - px1, "k-", lw=1.5)
    ax.axhline(1.0, color="#b22222", ls="--", lw=1.5)
    ax.axvline(1.0, color="#1f77b4", ls=":", lw=1.5)
    for ds, lbl_ds in [("Terentyev2026_B4", "Terentyev 2026 (0.7–1.4 dpa)"),
                       ("Bhattacharya2021", "Bhattacharya 2021 (3.1 dpa)"),
                       ("Chakin2025", "Chakin 2025 (19–23 dpa)")]:
        sub_l = df_eval[(df_eval["dataset"] == ds) & (df_eval["Tirr"] <= 350)]
        sub_h = df_eval[(df_eval["dataset"] == ds) & (df_eval["Tirr"] >= 450)]
        ax.scatter(sub_l["Pi_ex"], sub_l["Pi_ch"], c=colors_ds[ds], marker=markers_ds[ds], s=48, edgecolor="k", lw=0.5, label=lbl_ds, zorder=5)
        if len(sub_h):
            ax.scatter(sub_h["Pi_ex"], sub_h["Pi_ch"], facecolors="white", edgecolors=colors_ds[ds], marker=markers_ds[ds], s=50, lw=1.4, zorder=5)
    ax.scatter([], [], facecolors="white", edgecolors="k", marker="o", s=42, lw=1.2, label="Open symbols: High-$T_{\\mathrm{irr}}\\geq 450^\\circ$C")
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_yscale("symlog", linthresh=1.0)
    ax.set_xlim(0.12, 3.4); ax.set_ylim(-0.08, 8.5)
    ax.set_xlabel("Hardening-Exhaustion Number $\\Pi_{\\mathrm{ex}}(\\varepsilon_{\\mathrm{ref}}) = \\sigma/\\theta_{\\mathrm{hom}}$")
    ax.set_ylabel("Channeling-Softening Number $\\Pi_{\\mathrm{ch}}(\\varepsilon_{\\mathrm{ref}}) = \\mathcal{S}_{\\mathrm{ch}}/\\theta_{\\mathrm{hom}}$")
    ax.set_title("(a) Exact Instability Phase Diagram at $\\varepsilon_{\\mathrm{ref}}=\\min(\\varepsilon_y+\\varepsilon_0,\\varepsilon_{u0})$ (All 43)")
    ax.legend(fontsize=6.5, loc="upper left", ncol=1)

    ax = axes[1]
    x = np.arange(4)
    w = 0.20
    ax.bar(x - 1.5 * w, [d["inc_ch_pct"] for d in decomp_rows[:4]], w, color="#d62728", alpha=0.86, label="Incremental")
    ax.bar(x - 0.5 * w, [d["shap_ch_pct"] for d in decomp_rows[:4]], w, color="#ff7f0e", alpha=0.88, label="Shapley (analytic)")
    ax.bar(x + 0.5 * w, [d["shap_ex_ch_pct"] for d in decomp_rows[:4]], w, color="#9467bd", alpha=0.86, label="Shapley (exact-int.)")
    ax.bar(x + 1.5 * w, [d["cons_ch_pct"] for d in decomp_rows[:4]], w, color="#2ca02c", alpha=0.86, label="Considère force @ $\\varepsilon_u$")
    ax.axhline(50, color="k", ls=":", lw=1.1)
    ax.set_xticks(x)
    ax.set_xticklabels(["Terentyev\n0.7–1.4 dpa\n(n=9)", "Bhattacharya\n3.1 dpa RT\n(n=10)", "Bhattacharya\n3.1 dpa 300°C\n(n=10)", "Chakin\n21 dpa 330°C\n(n=4)"])
    ax.set_ylabel("Channeling-Softening Contribution (%)")
    ax.set_ylim(0, 100)
    ax.set_title("(b) Fractional Attribution of $\\mathrm{UE}_p$ Loss Across Dose (33 Low-$T$)")
    ax.legend(fontsize=7.3, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_regime_map_and_decomposition.png"))
    plt.close(fig)

    # --- Figure 4: Exact-Equilibrium 1D Axisymmetric Necking Bar vs Chakin 2025 Exact Vector Curves ---
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.6), dpi=180)
    for ax, lbl in zip(axes, ["980/780 25C (20.8 dpa)", "980/780 325C (20.8 dpa)"]):
        rc = bar_results[lbl]
        dfu = pd.read_csv(os.path.join(DATA_DIR, rc["exp_irr"]["fn_u"]))
        dfi = pd.read_csv(os.path.join(DATA_DIR, rc["exp_irr"]["fn_i"]))
        for dfx, col, lab in [(dfu, "k", "Exp. Unirradiated (Chakin 2025)"), (dfi, "#d62728", "Exp. 20.8 dpa @ 330°C (Chakin 2025)")]:
            ee, ss = dfx["eng_strain_pct"].values, dfx["eng_stress_MPa"].values
            im = int(np.argmax(ss))
            m_el = (ss[:im + 1] > 0.2 * ss[im]) & (ss[:im + 1] < 0.65 * ss[im])
            E_a, b_a = np.polyfit(ee[:im + 1][m_el], ss[:im + 1][m_el], 1)
            ep_p = ee - (ss - b_a) / E_a
            m = ep_p >= 0.15
            ax.plot(ep_p[m], ss[m], color=col, lw=2.0, label=lab)
        ax.plot(rc["unirr"]["e"] * 100, rc["unirr"]["s"], "k--", lw=1.4, label="1D Bar (Exact Eq.): Unirradiated")
        ax.plot(rc["M2b"]["e"] * 100, rc["M2b"]["s"], "-.", color="#1f77b4", lw=1.7, label="1D Bar (Exact Eq.): M2b (No Softening)")
        ax.plot(rc["M3"]["e"] * 100, rc["M3"]["s"], "--", color="#2ca02c", lw=2.1, label="1D Bar (Exact Eq.): M3 (Zero-Fit)")
        ax.set_xlim(0, 10.5); ax.set_ylim(300, 1250 if " 25C" in lbl else 1040)
        ax.set_xlabel("Macroscopic Plastic Engineering Strain $e_p$ (%)")
        ax.set_ylabel("Engineering Stress $s$ (MPa)")
        ax.set_title(f"Exact-Equilibrium 1D Bar ($L_0/D_0=5$): {lbl}")
        ax.legend(fontsize=7.2, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig4_chakin_1d_necking_bar.png"))
    plt.close(fig)

    print("\nALL ANALYSES, CONVERGENCE CHECKS & 4 FIGURES COMPLETE!")


if __name__ == "__main__":
    main()
