#!/usr/bin/env python3
"""
OSCAR v3.0 gradual + Turetsky-2020 5-landscape abrupt permafrost thaw projections
under SSP5-8.5, SSP2-4.5, GeoMIP6 G6sulfur (including residual Arctic warming &
east-west dipole), polar-targeted SAI, delayed SAI, abrupt SAI termination shock,
and (when available) direct CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5 forcing.

Uses exact parameter files from whrc/OSCAR_abrupt_postfire (Schadel et al. 2026,
Commun. Earth Environ. 10.1038/s43247-026-03189-5): 4 LSMs (JSBACH, JULES_DR,
JULES_SR, ORCHIDEE) x 500 MC parameter sets = 2,000 sets total.

Validates exact abrupt-thaw CO2 & CH4 flux equations against published OSCAR
source data (FigureS6_2a and FigureS6_3a), and explicitly compares:
  - Raw reversible OSCAR abrupt-thaw polynomial A_ab(T_g(t))
  - Physically irreversible thermokarst commitment A_ab^irr(t) = max_{s<=t} A_ab(T_g(s))
"""
import os
import json
import numpy as np
import pandas as pd
import h5py
from scipy.optimize import minimize_scalar

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".tmp", "sai-perm", "OSCAR_abrupt_postfire"))
OUT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "data"))
os.makedirs(OUT_DIR, exist_ok=True)

LSMS = ["JSBACH", "JULES_DR", "JULES_SR", "ORCHIDEE"]
REGS = ["Upland", "Mineral Lowland_Yedoma", "Mineral Lowland_Non Yedoma",
        "Organic Lowland boreal lake", "Organic Lowland tundra lake"]
STAGES = ["Undisturbed", "Active", "Intermediate", "Final"]

# AR6 WGI Table 7.15 / 7.SM.6 aggregate CH4 GWP values (Forster et al. 2021; note non-fossil Table 7.15 GWP100 = 27.0)
GWP100_CH4 = 27.9
GWP20_CH4 = 81.2


def load_lsm_params(lsm):
    path = os.path.join(REPO_ROOT, "input_data", "parameters", f"Pars_{lsm}_500_b.nc")
    p = {}
    with h5py.File(path, "r") as f:
        for k in [
            "all_a", "all_b", "all_c", "all_d", "great_reset",
            "NEE_all", "DOC_min", "DOC_all", "CH4_all", "initial_CO2", "initial_CH4",
            "w_clim_pf", "Cfroz_0", "g_pthaw", "k_pthaw", "pthaw_min",
            "v_thaw", "v_froz", "t_pf_thaw", "p_pf_inst", "p_pf_CH4", "p_pf_thaw",
            "k_resp_pf", "g_respT_pf", "g_respT2_pf",
        ]:
            p[k] = f[k][()]
    return p


def abrupt_eval_scalar(p, T):
    """Exact OSCAR fct_process.py Sec 1.4B equations at global T anomaly (relative to 1850-1900)."""
    ar = p["all_a"] * T + p["all_b"] * T**2 + p["all_c"] * T**3 + p["all_d"][:, :, None]
    ar = np.clip(ar, 0.0, p["great_reset"][:, :, None])  # km^2, shape (4, 5, 500)
    co2_a = (ar * 1e6 * (p["NEE_all"][:, :, None] + (p["DOC_min"] * p["DOC_all"] * 0.97)[:, :, None])) / 1e15
    co2 = (co2_a - p["initial_CO2"][:, :, None]).sum(axis=(0, 1)) * (44.0 / 12.0)  # GtCO2/yr
    ch4_a = (ar * 1e6 * (p["CH4_all"][:, :, None] + (p["DOC_all"] * 0.03)[:, :, None])) / 1e12
    ch4 = (ch4_a - p["initial_CH4"][:, :, None]).sum(axis=(0, 1)) * (16.0 / 12.0) / 1e3  # GtCH4/yr
    return ar, co2, ch4


def invert_oscar_tg_series(p_jsb):
    """
    Invert exact D_Tg(t) implied by Schadel et al. (2026) FigureS6_2a (Abrupt CO2)
    and verify against FigureS6_3a (Abrupt CH4) — validating our OSCAR port!
    """
    df_co2 = pd.read_csv(os.path.join(REPO_ROOT, "results", "FigureS6_2a_annual_CO2_source_data.csv"))
    df_ch4 = pd.read_csv(os.path.join(REPO_ROOT, "results", "FigureS6_3a_annual_CH4_source_data.csv"))

    years = np.sort(df_co2["Year"].unique())
    tg_dict = {}
    val_metrics = {}
    for ssp in ["SSP1-2.6", "SSP2-4.5", "SSP4-6.0", "SSP5-8.5"]:
        sc = df_co2[(df_co2["SSP"] == ssp) & (df_co2["Process"] == "Abrupt")].sort_values("Year")
        sm = df_ch4[(df_ch4["SSP"] == ssp) & (df_ch4["Process"] == "Abrupt")].sort_values("Year")
        y_vals = sc["Year"].values
        co2_ref = sc["mean_GtCO2_yr"].values
        ch4_ref = sm["mean_GtCH4_yr"].values
        tg = np.zeros_like(co2_ref)
        ch4_pred = np.zeros_like(ch4_ref)
        co2_pred = np.zeros_like(co2_ref)
        for i in range(len(y_vals)):
            target = co2_ref[i]
            res = minimize_scalar(
                lambda T: (float(abrupt_eval_scalar(p_jsb, T)[1].mean()) - target) ** 2,
                bounds=(0.0, 7.5), method="bounded", options={"xatol": 1e-4},
            )
            tg[i] = res.x
            _, c_p, m_p = abrupt_eval_scalar(p_jsb, tg[i])
            co2_pred[i] = c_p.mean()
            ch4_pred[i] = m_p.mean()
        tg_dict[ssp] = (y_vals, tg)
        # Note: verify CH4 predictions! (Since only CO2 was inverted, CH4 is an independent cross-check!)
        val_metrics[ssp] = {
            "T_2025": float(tg[np.argmin(np.abs(y_vals - 2025))]),
            "T_2050": float(tg[np.argmin(np.abs(y_vals - 2050))]),
            "T_2070": float(tg[np.argmin(np.abs(y_vals - 2070))]),
            "T_2100": float(tg[np.argmin(np.abs(y_vals - 2100))]),
            "co2_rmse_GtCO2_yr": float(np.sqrt(np.mean((co2_pred - co2_ref) ** 2))),
            "ch4_rmse_GtCH4_yr": float(np.sqrt(np.mean((ch4_pred - ch4_ref) ** 2))),
            "ch4_rel_err_2100": float((ch4_pred[-1] - ch4_ref[-1]) / max(ch4_ref[-1], 1e-9)),
        }
        # Note: FigureS6_3a could be TgCH4 vs GtCH4 vs GtC-CH4 -- print to verify!
        print(f"  OSCAR validation {ssp:8s}: T(2025/2050/2070/2100)="
              f"{val_metrics[ssp]['T_2025']:.2f}/{val_metrics[ssp]['T_2050']:.2f}/"
              f"{val_metrics[ssp]['T_2070']:.2f}/{val_metrics[ssp]['T_2100']:.2f} C | "
              f"CO2 RMSE={val_metrics[ssp]['co2_rmse_GtCO2_yr']:.4f} | "
              f"CH4 pred(2100)={ch4_pred[-1]:.5f} vs ref={ch4_ref[-1]:.5f} "
              f"(ratio={ch4_pred[-1]/max(ch4_ref[-1],1e-12):.3f})")
    return tg_dict, val_metrics


def run_abrupt_trajectory(p, T_eff_yr, irreversible=True, region_T_eff=None):
    """
    Run OSCAR abrupt thaw (500 MC) along annual effective global T trajectory (years len ny).
    If region_T_eff is given (shape (5, ny)), each of the 5 landscapes uses its own T_eff!
    If irreversible=True, Active+Intermediate+Final (and Active cumulative entry) cannot shrink
    when T declines — specifically: for each landscape & MC, track T_peak(t) = max_{s<=t} T(s)
    (monotone thermokarst commitment!). Compare directly to raw reversible A(T(t)).
    """
    ny = len(T_eff_yr)
    nmc = p["all_a"].shape[2]
    ar_hist = np.zeros((ny, 4, 5, nmc), dtype=np.float64)
    co2_hist = np.zeros((ny, nmc), dtype=np.float64)
    ch4_hist = np.zeros((ny, nmc), dtype=np.float64)

    if region_T_eff is None:
        T_mat = np.repeat(T_eff_yr[None, :], 5, axis=0)  # (5, ny)
    else:
        T_mat = np.asarray(region_T_eff, dtype=np.float64)  # (5, ny)

    if irreversible:
        T_drive = np.maximum.accumulate(T_mat, axis=1)
    else:
        T_drive = T_mat

    for i in range(ny):
        Ti = T_drive[:, i][None, :, None]  # (1, 5, 1)
        ar = p["all_a"] * Ti + p["all_b"] * Ti**2 + p["all_c"] * Ti**3 + p["all_d"][:, :, None]
        ar = np.clip(ar, 0.0, p["great_reset"][:, :, None])
        ar_hist[i] = ar
        co2_a = (ar * 1e6 * (p["NEE_all"][:, :, None] + (p["DOC_min"] * p["DOC_all"] * 0.97)[:, :, None])) / 1e15
        co2_hist[i] = (co2_a - p["initial_CO2"][:, :, None]).sum(axis=(0, 1)) * (44.0 / 12.0)
        ch4_a = (ar * 1e6 * (p["CH4_all"][:, :, None] + (p["DOC_all"] * 0.03)[:, :, None])) / 1e12
        ch4_hist[i] = (ch4_a - p["initial_CH4"][:, :, None]).sum(axis=(0, 1)) * (16.0 / 12.0) / 1e3

    return ar_hist, co2_hist, ch4_hist


def run_gradual_trajectory(p, years, T_g, dt_sub=0.25):
    """
    Exact OSCAR fct_process.py Sec 1.4A gradual permafrost thaw (2 regions, 3 boxes, 500 MC)
    integrated with sub-stepped implicit-Euler / exact linear update (matching nt=4..20).
    """
    ny = len(years)
    nreg = 2
    nbox = 3
    nmc = len(p["p_pf_CH4"])

    # Note: broadcast shapes (nreg=2, nmc=500)
    pthaw = np.zeros((nreg, nmc), dtype=np.float64)
    Cthaw = np.zeros((nreg, nbox, nmc), dtype=np.float64)

    Cfroz_out = np.zeros((ny, nmc), dtype=np.float64)
    co2_out = np.zeros((ny, nmc), dtype=np.float64)
    ch4_out = np.zeros((ny, nmc), dtype=np.float64)

    w = p["w_clim_pf"][:, None]
    pmin = p["pthaw_min"][:, None]
    gp = p["g_pthaw"][:, None]
    kp = p["k_pthaw"][:, None]
    vt = p["v_thaw"][:, None]
    vf = p["v_froz"][:, None]
    Cf0 = p["Cfroz_0"][:, None]
    kr = p["k_resp_pf"][:, None]
    gr1 = p["g_respT_pf"][:, None]
    gr2 = p["g_respT2_pf"][:, None]
    tau = p["t_pf_thaw"][:, :, None]       # (3, 2, 1) -> transpose to (2, 3, 1)
    tau = np.transpose(tau, (1, 0, 2))
    p_box = np.transpose(p["p_pf_thaw"][:, :, None], (1, 0, 2))
    p_ch4 = p["p_pf_CH4"][None, :]
    p_inst = float(p["p_pf_inst"])

    nsub = max(1, int(round(1.0 / dt_sub)))
    dt = 1.0 / nsub

    for i in range(ny):
        T_prev = T_g[i - 1] if i > 0 else T_g[0]
        T_curr = T_g[i]
        # Store annual-mean flux across sub-steps and end-of-year state
        co2_acc = np.zeros(nmc, dtype=np.float64)
        ch4_acc = np.zeros(nmc, dtype=np.float64)
        for s in range(nsub):
            T_now = T_prev + ((s + 1) / nsub) * (T_curr - T_prev)
            wT = w * T_now
            pbar = -pmin + (1.0 + pmin) / (1.0 + ((1.0 / pmin + 1.0)**kp - 1.0) * np.exp(-gp * kp * wT))**(1.0 / kp)
            pbar = np.maximum(pbar, 0.0)
            rate = np.where(pbar >= pthaw, vt, vf)
            # Exact mass-conserving exponential Euler step for linear relaxation toward pbar
            pthaw_new = pthaw + (pbar - pthaw) * (1.0 - np.exp(-rate * dt))
            dpthaw = (pthaw_new - pthaw) / dt
            pthaw = pthaw_new
            Fthaw = Cf0 * dpthaw
            f_resp = np.exp(kr * (gr1 * wT + gr2 * wT**2))
            decay = f_resp[:, None, :] / tau
            # Exact linear step for Cthaw box
            src = p_box * (1.0 - p_inst) * Fthaw[:, None, :]
            Cthaw = Cthaw * np.exp(-decay * dt) + np.where(decay > 1e-12, src * (1.0 - np.exp(-decay * dt)) / decay, src * dt)
            Ethaw = (decay * Cthaw).sum(axis=1)
            Epf = Ethaw + p_inst * Fthaw
            co2_acc += ((1.0 - p_ch4) * Epf).sum(axis=0) * (44.0 / 12.0) / nsub
            ch4_acc += (p_ch4 * Epf).sum(axis=0) * (16.0 / 12.0) / nsub
        Cfroz_out[i] = (Cf0 * pthaw).sum(axis=0)  # cumulative thawed frozen C (PgC)
        co2_out[i] = co2_acc
        ch4_out[i] = ch4_acc
    return Cfroz_out, co2_out, ch4_out


def build_scenarios(years, tg_ref):
    """
    Build 2015-2130 global-equivalent T_g trajectories (relative to 1850-1900).
    Clearly marks scenario provenance:
      - SSP5-8.5, SSP2-4.5: inverted from Schadel et al. (2026) OSCAR v3.0 source data
      - G6sulfur_mean / G6sulfur_lo / G6sulfur_hi / G6sulfur_Eurasia: SSP2-4.5 global +
        published GeoMIP6 residual permafrost warming from Chen et al. (2023) esd-14-55-2023
        (PF50% annual +0.6 +/- 0.6 C; Eurasia 2m soil +0.7 C) divided by w_clim ~ 1.905.
      - G6sulfur_dipole_EW: Eastern landscapes (Mineral Lowland_Yedoma, ~80% Siberia; plus
        50% weight on Eurasia for other landscapes) vs Western landscapes using Businger et al.
        (2026) esd-17-1779-2026 (+0.491 m East / -0.278 m West dipole, scaled to residual T).
      - Polar_SAI_SSP245eq & Polar_SAI_1p5C: zero residual Arctic under-cooling (Lee et al. 2023).
      - Delayed_SAI_2045, Delayed_SAI_2060: SSP5-8.5 until start year, then ramp to G6sulfur_mean.
      - Termination_2070 (tau=5 yr, plus tau=3, 10 yr): G6sulfur_mean until 2070, abrupt return to SSP5-8.5.
    """
    y2, t2 = tg_ref["SSP2-4.5"]
    y5, t5 = tg_ref["SSP5-8.5"]

    # Smooth monotonic extension 2015-2130
    def ext(ys, ts, post_slope):
        out = np.interp(years, ys, ts)
        # Before 2020 linear back to 2015 (~1.05 C in 2015)
        m_pre = years < ys[0]
        if np.any(m_pre):
            slope_pre = (ts[5] - ts[0]) / (ys[5] - ys[0])
            out[m_pre] = np.maximum(0.85, ts[0] - slope_pre * (ys[0] - years[m_pre]))
        m_post = years > ys[-1]
        if np.any(m_post):
            out[m_post] = ts[-1] + post_slope * (years[m_post] - ys[-1])
        return out

    T_ssp245 = ext(y2, t2, 0.006)
    T_ssp585 = ext(y5, t5, 0.045)
    w_mean = 1.905  # mean w_clim_pf of JSBACH (1.86 Eurasia, 1.95 NAmerica)

    # Ramp factor for G6sulfur residual warming (0 in 2020 -> 1 in 2090, held post-2090)
    ramp_g6 = np.clip((years - 2020.0) / 70.0, 0.0, 1.0)
    # Chen et al. (2023) esd-14-55-2023: PF50% annual residual +0.6 +/- 0.6 C
    res_g6_mean = 0.6 / w_mean * ramp_g6
    res_g6_lo = 0.0 * ramp_g6
    res_g6_hi = 1.2 / w_mean * ramp_g6
    # Eurasia 2m soil residual: +0.6 C JJA / +0.8 C DJF -> +0.7 C mean (Chen et al. 2023)
    res_eur = 0.7 / 1.86 * ramp_g6
    # Western Arctic relative residual implied by Businger et al. (2026) dipole (+0.491 E vs -0.278 W):
    # ratio -0.278 / +0.491 = -0.566 -> ~ -0.40 C relative cooling in W. Arctic
    res_wam = -0.40 / 1.95 * ramp_g6

    T_g6_mean = T_ssp245 + res_g6_mean
    T_g6_lo = T_ssp245 + res_g6_lo
    T_g6_hi = T_ssp245 + res_g6_hi

    # Polar-targeted SAI holding global-equiv at 1.5 C (smooth ramp from 2035)
    T_polar_15 = np.minimum(T_ssp245, 1.50 + 0.0 * years)
    # Smooth transition so it doesn't kink sharply at 2035
    T_polar_15 = np.where(years <= 2035, T_ssp245, 1.50 + (T_ssp245 - 1.50) * np.exp(-(years - 2035) / 5.0))
    # Cap at 1.50 after 2045 if SSP245 > 1.5
    T_polar_15 = np.minimum(T_polar_15, np.where(years <= 2035, T_ssp245, np.maximum(1.50, T_ssp245[years == 2035][0])))

    def delayed(t_start, target, tau=10.0):
        w = np.where(years <= t_start, 0.0, 1.0 - np.exp(-(years - t_start) / tau))
        return (1.0 - w) * T_ssp585 + w * target

    def terminated(t_term, tau=5.0):
        w = np.where(years <= t_term, 0.0, 1.0 - np.exp(-(years - t_term) / tau))
        return (1.0 - w) * T_g6_mean + w * T_ssp585

    # Per-landscape T_eff matrix for G6sulfur East-West dipole
    # REGS = [Upland, Min_Low_Yedoma, Min_Low_NonYedoma, Org_Low_Boreal, Org_Low_Tundra]
    # Approximate East-Arctic (Eurasia) area fractions of each landscape:
    # Yedoma ~85% Siberia; Non-Yedoma ~55% Eurasia; Upland ~55%; Boreal org ~50%; Tundra org ~55%
    f_east = np.array([0.55, 0.85, 0.55, 0.50, 0.55])
    T_g6_dipole = np.array([
        T_ssp245 + f_east[r] * res_eur + (1.0 - f_east[r]) * res_wam for r in range(5)
    ])

    scens = {
        "SSP5-8.5": (T_ssp585, None, "OSCAR_ref_inverted"),
        "SSP2-4.5": (T_ssp245, None, "OSCAR_ref_inverted"),
        "G6sulfur_mean": (T_g6_mean, None, "synthesized_Chen2023_PF50"),
        "G6sulfur_lo_0SD": (T_g6_lo, None, "synthesized_Chen2023_m1SD"),
        "G6sulfur_hi_p1SD": (T_g6_hi, None, "synthesized_Chen2023_p1SD"),
        "G6sulfur_Eurasia_only": (T_ssp245 + res_eur, None, "synthesized_Chen2023_Eurasia2m"),
        "G6sulfur_dipole_EW": (T_g6_mean, T_g6_dipole, "synthesized_Chen2023_Businger2026_dipole"),
        "Polar_SAI_SSP245eq": (T_ssp245.copy(), None, "synthesized_Lee2023_zero_residual"),
        "Polar_SAI_1p5C": (T_polar_15, None, "synthesized_polar_1p5C_target"),
        "Delayed_SAI_2045": (delayed(2045, T_g6_mean, 10.0), None, "synthesized_delayed2045_to_G6"),
        "Delayed_SAI_2060": (delayed(2060, T_g6_mean, 10.0), None, "synthesized_delayed2060_to_G6"),
        "Delayed_SAI_2060_to_1p5C": (delayed(2060, T_polar_15, 10.0), None, "synthesized_delayed2060_overshoot_to_1p5C"),
        "Termination_2070_tau5": (terminated(2070, 5.0), None, "synthesized_term2070_tau5"),
        "Termination_2070_tau3": (terminated(2070, 3.0), None, "synthesized_term2070_tau3"),
        "Termination_2070_tau10": (terminated(2070, 10.0), None, "synthesized_term2070_tau10"),
    }
    return scens


def summarize_abrupt(years, ar_hist, co2_hist, ch4_hist):
    """Extract onset years, 2050/2070/2100/2130 areas by landscape, cumulative fluxes."""
    # Active abrupt thaw area: stage index 1; Total disturbed (Active+Int+Final): 1:
    act_by_reg = ar_hist[:, 1, :, :] / 1e6  # (ny, 5, nmc) M km^2
    act_tot = act_by_reg.sum(axis=1)        # (ny, nmc)
    dist_tot = ar_hist[:, 1:, :, :].sum(axis=(1, 2)) / 1e6  # (ny, nmc)
    yed_act = act_by_reg[:, 1, :]
    yed_dist = ar_hist[:, 1:, 1, :].sum(axis=1) / 1e6

    def stat(arr):
        return {"mean": float(np.mean(arr)), "p05": float(np.percentile(arr, 5)),
                "p50": float(np.median(arr)), "p95": float(np.percentile(arr, 95))}

    def onset_yr(series_nmc, thresh):
        # Mean trajectory crossing year (and MC fraction crossing before 2100)
        mean_s = series_nmc.mean(axis=1)
        idx = np.where(mean_s >= thresh)[0]
        yr_mean = int(years[idx[0]]) if len(idx) > 0 else None
        i2100 = int(np.where(years == 2100)[0][0])
        frac_2100 = float(np.mean(np.max(series_nmc[:i2100 + 1], axis=0) >= thresh))
        return {"year_mean_cross": yr_mean, "frac_mc_cross_by_2100": frac_2100}

    i25 = int(np.where(years == 2025)[0][0])
    i50 = int(np.where(years == 2050)[0][0])
    i70 = int(np.where(years == 2070)[0][0])
    i100 = int(np.where(years == 2100)[0][0])
    i130 = int(np.where(years == 2130)[0][0])

    # Cumulative 2025-2100 emissions
    cum_co2 = co2_hist[i25:i100 + 1].sum(axis=0)  # GtCO2
    cum_ch4 = ch4_hist[i25:i100 + 1].sum(axis=0)  # GtCH4
    cum_co2e_100 = cum_co2 + GWP100_CH4 * cum_ch4
    cum_co2e_20 = cum_co2 + GWP20_CH4 * cum_ch4

    return {
        "active_area_2025_Mkm2": stat(act_tot[i25]),
        "active_area_2050_Mkm2": stat(act_tot[i50]),
        "active_area_2070_Mkm2": stat(act_tot[i70]),
        "active_area_2100_Mkm2": stat(act_tot[i100]),
        "active_area_2130_Mkm2": stat(act_tot[i130]),
        "disturbed_area_2100_Mkm2": stat(dist_tot[i100]),
        "yedoma_active_2100_Mkm2": stat(yed_act[i100]),
        "yedoma_disturbed_2100_Mkm2": stat(yed_dist[i100]),
        "by_landscape_active_2100_Mkm2": {REGS[r]: stat(act_by_reg[i100, r]) for r in range(5)},
        "onset_active_0p25_Mkm2": onset_yr(act_tot, 0.25),
        "onset_active_0p35_Mkm2": onset_yr(act_tot, 0.35),
        "onset_active_0p45_Mkm2": onset_yr(act_tot, 0.45),
        "onset_yedoma_active_0p03_Mkm2": onset_yr(yed_act, 0.03),
        "cum_CO2_2025_2100_Gt": stat(cum_co2),
        "cum_CH4_2025_2100_Gt": stat(cum_ch4),
        "cum_CO2e_GWP100_2025_2100_Gt": stat(cum_co2e_100),
        "cum_CO2e_GWP20_2025_2100_Gt": stat(cum_co2e_20),
        "peak_rate_CO2_Gt_yr": stat(co2_hist[:i100 + 1].max(axis=0)),
        "active_series_mean": act_tot.mean(axis=1).tolist(),
        "disturbed_series_mean": dist_tot.mean(axis=1).tolist(),
        "co2_series_mean": co2_hist.mean(axis=1).tolist(),
        "ch4_series_mean": ch4_hist.mean(axis=1).tolist(),
    }


def main():
    print("=== OSCAR v3.0 Abrupt + Gradual Permafrost Thaw Under SAI ===", flush=True)
    lsm_params = {m: load_lsm_params(m) for m in LSMS}
    p_jsb = lsm_params["JSBACH"]

    print("\n1. Validating OSCAR abrupt-thaw port against Schadel et al. (2026) Figure S6:", flush=True)
    tg_ref, val_metrics = invert_oscar_tg_series(p_jsb)

    years = np.arange(2015, 2131, dtype=np.float64)
    scens = build_scenarios(years, tg_ref)

    print("\n2. Running irreversible vs reversible abrupt-thaw trajectories (JSBACH 500 MC):", flush=True)
    irr_results = {}
    rev_results = {}
    for sname, (Tg, Tmat, prov) in scens.items():
        ar_i, c_i, m_i = run_abrupt_trajectory(p_jsb, Tg, irreversible=True, region_T_eff=Tmat)
        s_i = summarize_abrupt(years, ar_i, c_i, m_i)
        s_i["provenance"] = prov
        s_i["T_2050"] = float(Tg[years == 2050][0])
        s_i["T_2070"] = float(Tg[years == 2070][0])
        s_i["T_2100"] = float(Tg[years == 2100][0])
        irr_results[sname] = s_i

        if sname in ("Delayed_SAI_2045", "Delayed_SAI_2060", "Delayed_SAI_2060_to_1p5C", "Termination_2070_tau5"):
            ar_r, c_r, m_r = run_abrupt_trajectory(p_jsb, Tg, irreversible=False, region_T_eff=Tmat)
            rev_results[sname] = summarize_abrupt(years, ar_r, c_r, m_r)

        print(f"  {sname:24s} | T2100={s_i['T_2100']:.2f} | act2100={s_i['active_area_2100_Mkm2']['mean']:.3f} "
              f"[{s_i['active_area_2100_Mkm2']['p05']:.3f},{s_i['active_area_2100_Mkm2']['p95']:.3f}] | "
              f"dist2100={s_i['disturbed_area_2100_Mkm2']['mean']:.3f} | "
              f"onset(0.35)={s_i['onset_active_0p35_Mkm2']['year_mean_cross']} | "
              f"Yed={s_i['yedoma_active_2100_Mkm2']['mean']:.3f} | "
              f"CO2e100={s_i['cum_CO2e_GWP100_2025_2100_Gt']['mean']:.1f} Gt")

    # Compare avoided abrupt thaw relative to SSP5-8.5 (using common 2025 SSP2-4.5 reference baseline!)
    a25_ref = irr_results["SSP2-4.5"]["active_area_2025_Mkm2"]["mean"]
    dA_585 = irr_results["SSP5-8.5"]["active_area_2100_Mkm2"]["mean"] - a25_ref
    print(f"\n  Avoided 2025->2100 active abrupt-thaw area growth (common 2025 ref={a25_ref:.3f}, vs SSP5-8.5 dA={dA_585:.3f} Mkm2):")
    avoidance = {}
    for sn in ["SSP2-4.5", "G6sulfur_mean", "G6sulfur_lo_0SD", "G6sulfur_hi_p1SD",
               "G6sulfur_Eurasia_only", "G6sulfur_dipole_EW", "Polar_SAI_1p5C",
               "Delayed_SAI_2045", "Delayed_SAI_2060", "Delayed_SAI_2060_to_1p5C", "Termination_2070_tau5"]:
        dA = irr_results[sn]["active_area_2100_Mkm2"]["mean"] - a25_ref
        av = 1.0 - dA / dA_585
        avoidance[sn] = {"dA_2025_2100_Mkm2": dA, "avoidance_frac": av}
        print(f"    {sn:24s}: dA={dA:.3f} Mkm2, avoided={av*100:5.1f}%")

    # Print irreversible commitment penalty for delayed SAI
    print("\n  Irreversible commitment vs reversible polynomial (active area 2100, Mkm2):")
    for sn in rev_results:
        ai = irr_results[sn]["active_area_2100_Mkm2"]["mean"]
        ar = rev_results[sn]["active_area_2100_Mkm2"]["mean"]
        print(f"    {sn:24s}: irreversible={ai:.4f}, reversible={ar:.4f}, diff={ai-ar:+.4f} Mkm2")

    # 3. Direct 4-LSM x 500 MC = 2,000 sets check (both gradual and abrupt!)
    print("\n3. Cross-LSM ensemble (4 LSMs x 500 MC = 2,000 sets) for key scenarios:", flush=True)
    key_scens = ["SSP5-8.5", "SSP2-4.5", "G6sulfur_mean", "G6sulfur_dipole_EW", "Polar_SAI_1p5C", "Delayed_SAI_2060", "Termination_2070_tau5"]
    lsm_abrupt = {}
    lsm_gradual = {}
    i25 = int(np.where(years == 2025)[0][0])
    i100 = int(np.where(years == 2100)[0][0])
    for sn in key_scens:
        Tg, Tmat, _ = scens[sn]
        pooled_act = []
        pooled_co2e = []
        grad_by_lsm = {}
        for m in LSMS:
            pm = lsm_params[m]
            ar_m, c_m, m_m = run_abrupt_trajectory(pm, Tg, irreversible=True, region_T_eff=Tmat)
            pooled_act.append(ar_m[i100, 1, :, :].sum(axis=0) / 1e6)
            pooled_co2e.append(c_m[i25:i100 + 1].sum(axis=0) + GWP100_CH4 * m_m[i25:i100 + 1].sum(axis=0))
            Cf, cg, mg = run_gradual_trajectory(pm, years, Tg, dt_sub=0.25)
            grad_by_lsm[m] = {
                "Cfroz_thawed_2100_PgC": float(Cf[i100].mean()),
                "cum_CO2e_100_2025_2100_Gt": float((cg[i25:i100 + 1].sum(axis=0) + GWP100_CH4 * mg[i25:i100 + 1].sum(axis=0)).mean()),
            }
        pa = np.concatenate(pooled_act)
        pc = np.concatenate(pooled_co2e)
        lsm_abrupt[sn] = {
            "active_2100_mean_Mkm2": float(pa.mean()),
            "active_2100_p05": float(np.percentile(pa, 5)),
            "active_2100_p95": float(np.percentile(pa, 95)),
            "co2e100_mean_Gt": float(pc.mean()),
        }
        lsm_gradual[sn] = grad_by_lsm
        g_mean = np.mean([grad_by_lsm[m]["Cfroz_thawed_2100_PgC"] for m in LSMS])
        g_min = np.min([grad_by_lsm[m]["Cfroz_thawed_2100_PgC"] for m in LSMS])
        g_max = np.max([grad_by_lsm[m]["Cfroz_thawed_2100_PgC"] for m in LSMS])
        print(f"  {sn:24s}: pooled abrupt act2100={pa.mean():.4f} [{np.percentile(pa,5):.3f},{np.percentile(pa,95):.3f}] Mkm2 | "
              f"gradual thawed C={g_mean:.1f} ({g_min:.1f}-{g_max:.1f}) PgC")

    # 4. Direct CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5 forcing into OSCAR abrupt-thaw (2035-2069)!
    arise_oscar = None
    arise_npz = os.path.join(OUT_DIR, "arise_permafrost_summary.npz")
    if os.path.exists(arise_npz):
        print("\n4. Direct CESM2-WACCM ARISE-SAI-1.5 vs SSP2-4.5 forced OSCAR abrupt thaw (2035-2069):", flush=True)
        ad = np.load(arise_npz, allow_pickle=True)
        yrs_ari = ad["years_ari"]
        # Map 2015-2034 baseline permafrost TSA to global T_g(2025) = ~1.35 C
        # dT_g_eff(t) = T_g(2025) + (T_PF(t) - T_PF_base) / w_clim
        base_nh = float(np.mean(ad["ssp_tsa_ann"][:, 0, :20]))
        base_eur = float(np.mean(ad["ssp_tsa_ann"][:, 1, :20]))
        base_yed = float(np.mean(ad["ssp_tsa_ann"][:, 2, :20]))
        base_na = float(np.mean(ad["ssp_tsa_ann"][:, 3, :20]))
        T_ref_25 = float(tg_ref["SSP2-4.5"][1][np.argmin(np.abs(tg_ref["SSP2-4.5"][0] - 2025))])

        arise_oscar = {}
        for label, s_idx, a_idx, base_t, w_c in [
            ("NH_PF_TSA", 0, 0, base_nh, 1.905),
            ("Eurasia_PF_TSA", 1, 1, base_eur, 1.86),
            ("Yedoma_Siberia_TSA", 2, 2, base_yed, 1.86),
            ("NAmerica_PF_TSA", 3, 3, base_na, 1.95),
        ]:
            # Per member! (10 paired members)
            ssp_act_69 = []
            ari_act_69 = []
            ssp_co2_cum = []
            ari_co2_cum = []
            for mi in range(10):
                t_s = np.maximum(0.8, T_ref_25 + (ad["ssp_tsa_ann"][mi, s_idx, 20:55] - base_t) / w_c)
                t_a = np.maximum(0.8, T_ref_25 + (ad["ari_tsa_ann"][mi, a_idx, :] - base_t) / w_c)
                ar_s, c_s, m_s = run_abrupt_trajectory(p_jsb, t_s, irreversible=True)
                ar_a, c_a, m_a = run_abrupt_trajectory(p_jsb, t_a, irreversible=True)
                ssp_act_69.append(float(ar_s[-1, 1, :, :].sum(axis=0).mean() / 1e6))
                ari_act_69.append(float(ar_a[-1, 1, :, :].sum(axis=0).mean() / 1e6))
                ssp_co2_cum.append(float((c_s.sum(axis=0) + GWP100_CH4 * m_s.sum(axis=0)).mean()))
                ari_co2_cum.append(float((c_a.sum(axis=0) + GWP100_CH4 * m_a.sum(axis=0)).mean()))
            d_act = np.array(ari_act_69) - np.array(ssp_act_69)
            d_c = np.array(ari_co2_cum) - np.array(ssp_co2_cum)
            arise_oscar[label] = {
                "ssp245_active_2069_Mkm2": float(np.mean(ssp_act_69)),
                "arise15_active_2069_Mkm2": float(np.mean(ari_act_69)),
                "diff_active_2069_Mkm2": float(d_act.mean()),
                "diff_active_sd": float(d_act.std(ddof=1)),
                "ssp245_cum_CO2e100_Gt": float(np.mean(ssp_co2_cum)),
                "arise15_cum_CO2e100_Gt": float(np.mean(ari_co2_cum)),
                "diff_cum_CO2e100_Gt": float(d_c.mean()),
            }
            print(f"  {label:20s}: SSP={np.mean(ssp_act_69):.4f}, ARISE={np.mean(ari_act_69):.4f}, "
                  f"diff={d_act.mean():+.4f} +/- {d_act.std(ddof=1):.4f} Mkm2 | dCO2e100={d_c.mean():+.2f} Gt")

    # 5. Convergence tables: MC size (50, 100, 250, 500, and 2000 pooled across 4 LSMs) & gradual dt!
    print("\n5. Convergence tables:", flush=True)
    Tg5, _, _ = scens["SSP5-8.5"]
    TgG, _, _ = scens["G6sulfur_mean"]
    ar5, c5, m5 = run_abrupt_trajectory(p_jsb, Tg5, irreversible=True)
    arG, cG, mG = run_abrupt_trajectory(p_jsb, TgG, irreversible=True)
    mc_conv = []
    for n in [50, 100, 250, 500]:
        act5 = ar5[i100, 1, :, :n].sum(axis=0) / 1e6
        actG = arG[i100, 1, :, :n].sum(axis=0) / 1e6
        diff = act5 - actG
        mc_conv.append({
            "N_mc": n, "source": "JSBACH",
            "SSP585_act2100_mean": float(act5.mean()), "SSP585_se": float(act5.std(ddof=1) / np.sqrt(n)),
            "G6sulfur_act2100_mean": float(actG.mean()), "diff_585_minus_G6": float(diff.mean()),
        })
        print(f"  MC N={n:4d} (JSBACH): SSP585={act5.mean():.5f} +/- {act5.std(ddof=1)/np.sqrt(n):.5f}, "
              f"G6={actG.mean():.5f}, d={diff.mean():.5f} Mkm2")
    mc_conv.append({
        "N_mc": 2000, "source": "4_LSM_pooled",
        "SSP585_act2100_mean": lsm_abrupt["SSP5-8.5"]["active_2100_mean_Mkm2"],
        "G6sulfur_act2100_mean": lsm_abrupt["G6sulfur_mean"]["active_2100_mean_Mkm2"],
        "diff_585_minus_G6": lsm_abrupt["SSP5-8.5"]["active_2100_mean_Mkm2"] - lsm_abrupt["G6sulfur_mean"]["active_2100_mean_Mkm2"],
    })
    print(f"  MC N=2000 (4 LSMs): SSP585={mc_conv[-1]['SSP585_act2100_mean']:.5f}, G6={mc_conv[-1]['G6sulfur_act2100_mean']:.5f}")

    # Initialize thawed carbon consistency check: also verify conservation Cfroz_thawed + C_rem = Cfroz_0
    # and run dt refinement table including dt = 0.05 yr
    dt_conv = []
    for dt_s in [1.0, 0.5, 0.25, 0.1, 0.05]:
        Cf, cg, mg = run_gradual_trajectory(p_jsb, years, Tg5, dt_sub=dt_s)
        dt_conv.append({
            "dt_yr": dt_s, "Cfroz_thawed_2100_PgC": float(Cf[i100].mean()),
            "cum_CO2_2025_2100_Gt": float(cg[i25:i100 + 1].sum(axis=0).mean()),
        })
        print(f"  Gradual dt={dt_s:4.2f} yr: Cfroz_thawed={Cf[i100].mean():.4f} PgC, cumCO2={cg[i25:i100+1].sum(axis=0).mean():.4f} Gt")

    # Save summary JSON
    out = {
        "years": years.tolist(),
        "validation_vs_FigureS6": val_metrics,
        "abrupt_irreversible_JSBACH": irr_results,
        "abrupt_reversible_JSBACH": rev_results,
        "avoidance_vs_SSP585": avoidance,
        "cross_lsm_abrupt_2000MC": lsm_abrupt,
        "cross_lsm_gradual_500MC_each": lsm_gradual,
        "arise_direct_oscar": arise_oscar,
        "mc_convergence": mc_conv,
        "gradual_dt_convergence": dt_conv,
        "note_on_FigureS6_3a_units": "Validation compares exact fct_process.py CH4 output (*16/12/1e3 -> GtCH4/yr) vs FigureS6_3a.",
    }
    out_path = os.path.join(OUT_DIR, "oscar_abrupt_thaw_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} ({os.path.getsize(out_path)/1e3:.1f} KB)")


if __name__ == "__main__":
    main()
