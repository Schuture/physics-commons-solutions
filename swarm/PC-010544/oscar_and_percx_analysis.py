#!/usr/bin/env python3
"""
OSCAR v3.0 (4 LSM calibrations x 500 MC) and PerCX test of PC-010544:
Compares nonlinearity of adjusted quasi-equilibrium stock C*(T) vs
transient stock C(T) along the SAME warming pathway, using IDENTICAL
nonlinearity metrics and IDENTICAL plant-growth / CO2-fertilization forcing.

Reports separately:
  1. C_froz(T) vs C_froz*(T): still-frozen permafrost carbon stock.
  2. C_pf(T) = C_froz + C_thaw vs C_pf*(T): permafrost-origin soil carbon
     (both finite-horizon hold and exact t_hold -> inf including inert pools).
  3. C_pf+ab(T) vs C_pf+ab*(T): permafrost-origin soil carbon minus cumulative
     Turetsky-2020 abrupt-thaw CO2+CH4 emissions (500 MC, finite horizons only).
  4. C_reg(T) = C_froz + C_thaw + C_usual vs C_reg*(T): total permafrost-region
     soil organic carbon including active-layer/usual soil carbon coupled to
     OSCAR's dynamic vegetation (with CO2 fertilization and temperature-sensitive
     NPP g_nppT separated in a 2x2 factorial) across all 4 LSMs and 500 MC
     OECD and Reforming-countries Forest & Non-Forest macro-region parameter sets.
  5. PerCX (776 calibrated sets, finite horizons only — documenting exact
     depletion to 0 as t_hold -> inf).

Data sources (stored locally in ./data/ for standalone reproducibility):
  - whrc/OSCAR_abrupt_postfire commit 6a2d4401 (Schaedel et al. 2026;
    gradual thaw calibrated by Gasser et al. 2018 to JSBACH, JULES_DR,
    JULES_SR, ORCHIDEE).
  - normansteinert/PerCX commit eedc9fee (Steinert & Sanderson 2025).
"""
import json
import math
import os
import numpy as np
from analytical_theory import nonlinearity_metrics

DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
OUT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_oscar_percx.json")


def pthaw_bar(T, pmin, g, k, w):
    """OSCAR Eq__D_pthaw_bar (Gasser et al. 2018)."""
    base = (1.0 / pmin + 1.0) ** k - 1.0
    arg = np.clip(-g * k * w * T, -500.0, 500.0)
    return -pmin + (1.0 + pmin) / (1.0 + base * np.exp(arg)) ** (1.0 / k)


def f_resp_pf(T, kr, gr, gr2, w):
    """OSCAR Eq__f_resp_pf."""
    x = w * T
    return np.exp(np.clip(kr * (gr * x + gr2 * x * x), -50.0, 50.0))


def load_oscar():
    with open(os.path.join(DATA_DIR, "oscar_pf_params.json")) as f:
        pf = json.load(f)["models"]
    with np.load(os.path.join(DATA_DIR, "oscar_land_and_abrupt_500mc.npz")) as npz:
        land = {k: npz[k] for k in npz.files}
    return pf, land


def load_ssp245_pathway():
    """Load 29-model CMIP6 multi-model mean SSP2-4.5 tas anomaly (29 x 250, 1850-2099)."""
    arr = np.loadtxt(os.path.join(DATA_DIR, "CMIP6_tas_ssp245.txt"))
    tas = np.nanmean(arr, axis=0)  # (250,) years 1850..2099
    yrs = np.arange(len(tas), dtype=float)
    base = np.mean(tas[:51])  # 1850-1900 baseline
    dT = tas - base
    return yrs, dT


def make_pathway(kind, T_max=5.0, dt=0.25, rate=0.04):
    """Return (t_arr, T_arr) starting at T(0)=0 and reaching >= T_max (or SSP max)."""
    if kind == "linear":
        n = int(round(T_max / (rate * dt)))
        t = np.linspace(0.0, n * dt, n + 1)
        T = rate * t
        return t, T
    elif kind == "ssp585_ideal":
        # Stylized CMIP6 SSP5-8.5 warming trajectory (0 K at 1850 -> ~0.9 K at 2000 -> ~1.3 K at 2020 -> ~4.4 K at 2100 -> ~5.5 K at 2130)
        # Piecewise smooth fit to IPCC AR6 SSP5-8.5 central GMST relative to 1850-1900
        knots_t = np.array([0.0, 100.0, 150.0, 170.0, 190.0, 210.0, 230.0, 250.0, 280.0])
        knots_T = np.array([0.0, 0.25, 0.70, 1.15, 1.75, 2.50, 3.40, 4.40, 5.60])
        t = np.arange(0.0, 280.0 + 0.5 * dt, dt)
        T = np.interp(t, knots_t, knots_T)
        return t, T
    elif kind == "1pctCO2":
        # 1%/yr CO2 with AR6 central TCR = 1.8 K -> T(t) = TCR * (t / 70) ~ 0.0257 K/yr
        r = 1.8 / 70.0
        n = int(round(T_max / (r * dt)))
        t = np.linspace(0.0, n * dt, n + 1)
        return t, r * t
    elif kind == "ssp245_cmip6":
        yrs, dT_raw = load_ssp245_pathway()
        t = np.arange(0.0, yrs[-1] + 0.5 * dt, dt)
        T = np.interp(t, yrs, np.maximum(dT_raw, 0.0))
        return t, T
    raise ValueError(f"Unknown pathway {kind}")


def first_crossing_indices(T_arr, T_eval):
    """Exact index and actual node temperature of first crossing of each warming level in T_eval."""
    idxs = []
    T_valid = []
    for Tv in T_eval:
        hits = np.where(T_arr >= Tv)[0]
        if len(hits) > 0:
            ix = int(hits[0])
            idxs.append(ix)
            T_valid.append(float(T_arr[ix]))
    return np.array(T_valid), np.array(idxs, dtype=int)


def sim_oscar_pf_trajectory(pdict, t_arr, T_arr, v_thaw_override=None):
    """
    Integrate OSCAR gradual permafrost module (Sec. 1.4A) along (t_arr, T_arr).
    Uses exact exponential integration on each midpoint interval.
    Returns arrays of pthaw(t, 2), Cthaw(t, 3, 2), Cfroz(t), Cpf(t).
    """
    Cf0 = np.asarray(pdict["Cfroz_0"], dtype=float)
    gp = np.asarray(pdict["g_pthaw"], dtype=float)
    kp = np.asarray(pdict["k_pthaw"], dtype=float)
    pm = np.asarray(pdict["pthaw_min"], dtype=float)
    wc = np.asarray(pdict["w_clim_pf"], dtype=float)
    vt = np.asarray(pdict["v_thaw"], dtype=float) if v_thaw_override is None else np.full(2, float(v_thaw_override))
    vf = np.asarray(pdict["v_froz"], dtype=float)
    pt = np.asarray(pdict["p_pf_thaw"], dtype=float)   # (3, 2)
    tt = np.asarray(pdict["t_pf_thaw"], dtype=float)   # (3, 2)
    gr = np.asarray(pdict["g_respT_pf"], dtype=float)
    gr2 = np.asarray(pdict["g_respT2_pf"], dtype=float)
    kr = np.asarray(pdict["k_resp_pf"], dtype=float)

    n = len(t_arr)
    pthaw_hist = np.zeros((n, 2))
    Cthaw_hist = np.zeros((n, 3, 2))
    p = np.zeros(2)
    c = np.zeros((3, 2))

    for i in range(n - 1):
        dt = t_arr[i + 1] - t_arr[i]
        Tm = 0.5 * (T_arr[i] + T_arr[i + 1])
        pb = pthaw_bar(Tm, pm, gp, kp, wc)
        v_eff = np.where(pb >= p, vt, vf)
        # Handle v_eff = 0 cleanly
        ex = np.exp(-v_eff * dt)
        p_new = np.where(v_eff > 0, pb + (p - pb) * ex, p)
        Fthaw = Cf0 * (p_new - p) / dt
        fr = f_resp_pf(Tm, kr, gr, gr2, wc)
        lam = fr[None, :] / tt
        src = pt * Fthaw[None, :]
        mask_pos = lam > 1e-14
        # safe exponential step
        term = np.where(mask_pos, -np.expm1(-lam * dt) / np.where(mask_pos, lam, 1.0), dt)
        c_new = c * np.exp(-lam * dt) + src * term
        p = p_new
        c = c_new
        pthaw_hist[i + 1] = p
        Cthaw_hist[i + 1] = c

    Cfroz = np.sum(Cf0[None, :] * (1.0 - pthaw_hist), axis=1)
    Cpf = Cfroz + np.sum(Cthaw_hist, axis=(1, 2))
    return pthaw_hist, Cthaw_hist, Cfroz, Cpf


def hold_oscar_pf_exact(pdict, p0, c0, T_hold, t_hold, v_thaw_override=None):
    """
    EXACT analytical solution of OSCAR Sec. 1.4A held at constant T_hold >= T_prev
    starting from pathway state (p0, c0) for duration t_hold (can be float or np.inf).

    Since p(t) = pb + (p0 - pb)*exp(-v*t), Fthaw(t) = Cf0*(pb - p0)*v*exp(-v*t),
    the linear ODE dc/dt = p_t*Fthaw(t) - lam*c has the EXACT closed-form solution:
      c(t) = c0*exp(-lam*t) + A * (exp(-v*t) - exp(-lam*t)) / (lam - v),
    where A = p_t * Cf0 * (pb - p0) * v. (Limit lam -> v: A * t * exp(-v*t).)
    No time-stepping error at all — exact to machine precision for ANY t_hold!
    """
    Cf0 = np.asarray(pdict["Cfroz_0"], dtype=float)
    gp = np.asarray(pdict["g_pthaw"], dtype=float)
    kp = np.asarray(pdict["k_pthaw"], dtype=float)
    pm = np.asarray(pdict["pthaw_min"], dtype=float)
    wc = np.asarray(pdict["w_clim_pf"], dtype=float)
    vt = np.asarray(pdict["v_thaw"], dtype=float) if v_thaw_override is None else np.full(2, float(v_thaw_override))
    vf = np.asarray(pdict["v_froz"], dtype=float)
    pt = np.asarray(pdict["p_pf_thaw"], dtype=float)
    tt = np.asarray(pdict["t_pf_thaw"], dtype=float)
    gr = np.asarray(pdict["g_respT_pf"], dtype=float)
    gr2 = np.asarray(pdict["g_respT2_pf"], dtype=float)
    kr = np.asarray(pdict["k_resp_pf"], dtype=float)

    pb = pthaw_bar(T_hold, pm, gp, kp, wc)
    v = np.where(pb >= p0, vt, vf)
    fr = f_resp_pf(T_hold, kr, gr, gr2, wc)
    lam = fr[None, :] / tt  # (3, 2)

    if math.isinf(t_hold):
        p_end = np.where(v > 0, pb, p0)
        inert = (tt > 1e12).astype(float)
        # finite-lam pools decay to 0; inert pools accumulate all newly thawed carbon
        c_end = inert * (c0 + pt * (Cf0 * (p_end - p0))[None, :])
        drift = 0.0
        return float(np.sum(Cf0 * (1.0 - p_end))), float(np.sum(Cf0 * (1.0 - p_end)) + np.sum(c_end)), drift

    v2 = v[None, :]
    ev = np.exp(-v2 * t_hold)
    el = np.exp(-lam * t_hold)
    p_end = np.where(v > 0, pb + (p0 - pb) * np.exp(-v * t_hold), p0)
    dp = (pb - p0)[None, :]
    A = pt * Cf0[None, :] * dp * v2
    diff = lam - v2
    # Handle near-resonance |lam - v| * t_hold << 1 safely
    close = np.abs(diff) <= 1e-10 * np.maximum(np.maximum(lam, v2), 1.0)
    safe_diff = np.where(close, 1.0, diff)
    contrib = np.where(
        v2 > 0,
        np.where(close, A * t_hold * ev, A * (ev - el) / safe_diff),
        0.0,
    )
    c_end = c0 * el + contrib
    # Instantaneous drift dC_pf/dt = -sum(Fthaw) + sum(p_t*Fthaw - lam*c) = -sum(lam*c) (since sum(p_t)=1)
    F_end = Cf0 * (pb - p_end) * v
    dC_dt = float(-np.sum(F_end) + np.sum(pt * F_end[None, :] - lam * c_end))
    Cf_end = float(np.sum(Cf0 * (1.0 - p_end)))
    Cpf_end = float(Cf_end + np.sum(c_end))
    return Cf_end, Cpf_end, abs(dC_dt)


def sim_abrupt_thaw_flux(land, T_arr):
    """
    OSCAR Sec. 1.4B (Turetsky et al. 2020) total CO2 + CH4 carbon flux [PgC/yr]
    for all 500 MC parameter draws as a function of global warming T_arr.
    Note: CH4 is in TgC/yr -> convert to PgC/yr by /1e3.
    Returns shape (len(T_arr), 500).
    """
    T = np.asarray(T_arr, dtype=float)[:, None, None, None]  # (nt, 1, 1, 1)
    a = land["all_a"][None, ...]
    b = land["all_b"][None, ...]
    c = land["all_c"][None, ...]
    d0 = land["all_d"][None, :, :, None]
    cap = land["great_reset"][None, :, :, None]
    area = np.clip(a * T + b * T * T + c * T * T * T + d0, 0.0, cap)
    co2_a = (area * 1e6) * (land["NEE_all"][None, :, :, None] + land["DOC_min"][None, :, :, None] * land["DOC_all"][None, :, :, None] * 0.97) / 1e15
    co2_f = np.sum(co2_a - land["initial_CO2"][None, :, :, None], axis=(1, 2))  # (nt, 500)
    ch4_a = (area * 1e6) * (land["CH4_all"][None, :, :, None] + land["DOC_all"][None, :, :, None] * 0.03) / 1e12  # TgC/yr
    ch4_f = np.sum(ch4_a - land["initial_CH4"][None, :, :, None], axis=(1, 2)) / 1e3  # PgC/yr
    return co2_f + ch4_f


def sim_coupled_active_layer_mc(land, t_arr, T_arr, T_eval, idxs, t_hold, C_u0_total,
                                S_eff=1.8 / math.log(2.0), co2_fert_on=True, nppT_on=True,
                                reg_idx=1, bio_idx=1, fert_on=None):
    """
    Simulate OSCAR Sec. 1.2 dynamic vegetation -> litter -> soil carbon (C_usual)
    with IDENTICAL CO2(T) = CO2_0 * exp(T / S_eff) and temperature forcing along
    transient pathway and held equilibrium (exact analytical solution for t_hold=inf).

    Plant-productivity switches are separated explicitly:
      - co2_fert_on: toggles CO2 fertilisation (b_npp, b2_npp).
      - nppT_on:     toggles temperature sensitivity of plant productivity (g_nppT).
      - fert_on:     optional legacy boolean; if not None, sets both co2_fert_on and nppT_on.

    reg_idx: 0=OECD, 1=Reforming countries (whole OSCAR macro-regions; no permafrost mask).
    bio_idx: 0=Forest, 1=Non-Forest (out of OSCAR's five bio_land classes:
             Forest, Non-Forest, Cropland, Pasture, Urban; no boreal or tundra selection).
    Vectorized over all 500 MC draws simultaneously.
    Returns (Cu_tr[n_eval, 500], Cu_eq[n_eval, 500], Cu_inf[n_eval, 500]).
    """
    if fert_on is not None:
        co2_fert_on = bool(fert_on)
        nppT_on = bool(fert_on)

    CO2_0 = float(land["CO2_0"])
    fert_log = land["fert_is_Log"]  # (500,)
    w_Tl = land["w_clim_Tl"][reg_idx]
    cp = land["CO2_cp"][reg_idx, bio_idx]
    b_npp = land["b_npp"][reg_idx, bio_idx] if co2_fert_on else np.zeros(500)
    b2_npp = land["b2_npp"][reg_idx, bio_idx] if co2_fert_on else np.ones(500)
    g_nppT = land["g_nppT"][reg_idx, bio_idx] if nppT_on else np.zeros(500)
    g_rT = land["g_respT"][reg_idx, bio_idx]
    g_rT2 = land["g_respT2"][reg_idx, bio_idx]
    npp0 = land["npp_0"][reg_idx, bio_idx]
    mu1 = land["mu1_0"][reg_idx, bio_idx]
    mu2 = land["mu2_0"][reg_idx, bio_idx]
    muM = land["muM_0"][reg_idx, bio_idx]
    rho1 = land["rho1_0"][reg_idx, bio_idx]
    rho2 = land["rho2_0"][reg_idx, bio_idx]
    loss_v = mu1 + mu2 + land["igni_0"][reg_idx, bio_idx] + land["harv_0"][reg_idx, bio_idx] + land["graz_0"][reg_idx, bio_idx]

    # Pre-industrial areal densities and scaling factor to hit C_u0_total PgC
    cv0 = npp0 / np.maximum(loss_v, 1e-12)
    r1_tot = rho1 + muM
    cs1_0 = np.where(r1_tot > 0, mu1 * cv0 / np.where(r1_tot > 0, r1_tot, 1.0), 0.0)
    cs2_0 = (mu2 * cv0 + muM * cs1_0) / np.maximum(rho2, 1e-12)
    scale = C_u0_total / np.maximum(cs1_0 + cs2_0, 1e-12)

    def fert_factor(T):
        if not co2_fert_on:
            return np.ones(500)
        dCO2 = CO2_0 * math.expm1(T / S_eff)
        fLog = 1.0 + b_npp * np.log1p(dCO2 / CO2_0)
        denom = (dCO2 / CO2_0) * ((1.0 / b2_npp) * (2.0 * CO2_0 - cp) / (CO2_0 - cp) - 1.0) + 1.0
        fHyp = (1.0 + dCO2 / (CO2_0 - cp)) / np.maximum(denom, 1e-6)
        return np.clip(fert_log * fLog + (1.0 - fert_log) * fHyp, 0.1, 10.0)

    def resp_factor(T):
        Tl = w_Tl * T
        return np.exp(np.clip(g_rT * Tl + g_rT2 * Tl * Tl, -10.0, 10.0))

    def npp_val(T):
        Tl = w_Tl * T
        return npp0 * fert_factor(T) * np.maximum(1.0 + g_nppT * Tl, 0.1)

    # Integrate transient
    n_mc = 500
    cv = cv0.copy()
    cs1 = cs1_0.copy()
    cs2 = cs2_0.copy()
    n_t = len(t_arr)
    idx_set = {int(ix): k for k, ix in enumerate(idxs)}
    Cu_tr = np.zeros((len(idxs), n_mc))
    Cu_eq = np.zeros((len(idxs), n_mc))
    Cu_inf = np.zeros((len(idxs), n_mc))

    def exact_hold_u(cv_i, cs1_i, cs2_i, T_h, dur):
        nf = npp_val(T_h)
        fr = resp_factor(T_h)
        cv_s = nf / np.maximum(loss_v, 1e-12)
        lam1 = fr * r1_tot
        lam2 = fr * rho2
        cs1_s = np.where(r1_tot > 0, mu1 * cv_s / np.where(lam1 > 0, lam1, 1.0), 0.0)
        cs2_s = (mu2 * cv_s + muM * fr * cs1_s) / np.maximum(lam2, 1e-12)
        if math.isinf(dur):
            return scale * (cs1_s + cs2_s)
        # sub-stepped exact-exponential integration for the 3-box chain (fast: 200 steps or adaptive)
        n_sub = 200
        dth = dur / n_sub
        c_v, c_1, c_2 = cv_i.copy(), cs1_i.copy(), cs2_i.copy()
        ev = np.exp(-loss_v * dth)
        e1 = np.exp(-lam1 * dth)
        e2 = np.exp(-lam2 * dth)
        for _ in range(n_sub):
            c_v_n = cv_s + (c_v - cv_s) * ev
            c_vm = 0.5 * (c_v + c_v_n)
            s1 = mu1 * c_vm
            c_1_n = np.where(r1_tot > 0, c_1 * e1 + s1 * (-np.expm1(-lam1 * dth)) / np.where(lam1 > 0, lam1, 1.0), 0.0)
            c_1m = 0.5 * (c_1 + c_1_n)
            s2 = mu2 * c_vm + muM * fr * c_1m
            c_2_n = c_2 * e2 + s2 * (-np.expm1(-lam2 * dth)) / np.maximum(lam2, 1e-12)
            c_v, c_1, c_2 = c_v_n, c_1_n, c_2_n
        return scale * (c_1 + c_2)

    for i in range(n_t):
        if i in idx_set:
            k = idx_set[i]
            Tv = T_eval[k]
            Cu_tr[k] = scale * (cs1 + cs2)
            Cu_eq[k] = exact_hold_u(cv, cs1, cs2, Tv, t_hold)
            Cu_inf[k] = exact_hold_u(cv, cs1, cs2, Tv, math.inf)
        if i < n_t - 1:
            dt = t_arr[i + 1] - t_arr[i]
            Tm = 0.5 * (T_arr[i] + T_arr[i + 1])
            nf = npp_val(Tm)
            fr = resp_factor(Tm)
            cv_s = nf / np.maximum(loss_v, 1e-12)
            cv_n = cv_s + (cv - cv_s) * np.exp(-loss_v * dt)
            c_vm = 0.5 * (cv + cv_n)
            lam1 = fr * r1_tot
            s1 = mu1 * c_vm
            cs1_n = np.where(r1_tot > 0, cs1 * np.exp(-lam1 * dt) + s1 * (-np.expm1(-lam1 * dt)) / np.where(lam1 > 0, lam1, 1.0), 0.0)
            c_1m = 0.5 * (cs1 + cs1_n)
            lam2 = fr * rho2
            s2 = mu2 * c_vm + muM * fr * c_1m
            cs2_n = cs2 * np.exp(-lam2 * dt) + s2 * (-np.expm1(-lam2 * dt)) / np.maximum(lam2, 1e-12)
            cv, cs1, cs2 = cv_n, cs1_n, cs2_n

    return Cu_tr, Cu_eq, Cu_inf


def run_percx_check():
    """Evaluate PerCX (776 valid sets) for finite hold horizons."""
    params = np.loadtxt(os.path.join(DATA_DIR, "PerCX_valid_params_CMIP6_ssp245.txt"), skiprows=1)
    C_init = 1500.0
    rate = 0.04
    dt = 1.0
    t_arr = np.arange(0.0, 4.0 / rate + 1.0, dt)
    T_arr = rate * t_arr
    T_eval = np.linspace(1.0, 4.0, 31)
    Tv, idxs = first_crossing_indices(T_arr, T_eval)
    # Vectorize across all 776 sets (notice decay col is unused in upstream percx.py)
    A = (params[:, 0] + params[:, 1])[None, :]   # (1, M)
    tau = params[:, 2][None, :]                 # (1, M)
    M = params.shape[0]
    C_pool = np.full(M, C_init)
    S = np.zeros(M)  # convolution state sum(dT * exp(-(t-s)/tau))
    # Track cumulative loss C_rem(t)
    C_rem_hist = np.zeros((len(t_arr), M))
    S_hist = np.zeros((len(t_arr), M))
    ex = np.exp(-dt / tau[0])
    for i in range(len(t_arr)):
        if i > 0:
            S = S * ex + T_arr[i]
        else:
            S = np.full(M, T_arr[0])
        em = A[0] * S * (C_pool / C_init)
        em = np.minimum(em, C_pool)
        C_pool = np.maximum(C_pool - em, 0.0)
        C_rem_hist[i] = C_pool
        S_hist[i] = S

    out = {"n_params": int(M), "C_init": C_init, "rate_K_per_yr": rate, "horizons": {}}
    # Transient curve
    k_tr_all = np.array([nonlinearity_metrics(Tv, C_rem_hist[idxs, j])["k_max"] for j in range(M)])
    out["k_max_trans"] = dict(p05=float(np.percentile(k_tr_all, 5)),
                              med=float(np.median(k_tr_all)),
                              p95=float(np.percentile(k_tr_all, 95)))
    for t_hold in [100, 300, 500, 1000]:
        C_h = np.zeros((len(idxs), M))
        for k, ix in enumerate(idxs):
            cp = C_rem_hist[ix].copy()
            Sk = S_hist[ix].copy()
            Th = Tv[k]
            for _ in range(t_hold):
                Sk = Sk * ex + Th
                em = np.minimum(A[0] * Sk * (cp / C_init), cp)
                cp = np.maximum(cp - em, 0.0)
            C_h[k] = cp
        kh = np.array([nonlinearity_metrics(Tv, C_h[:, j])["k_max"] for j in range(M)])
        diff = kh - k_tr_all
        out["horizons"][str(t_hold)] = dict(
            k_max_hold_med=float(np.median(kh)),
            k_max_hold_p05=float(np.percentile(kh, 5)),
            k_max_hold_p95=float(np.percentile(kh, 95)),
            frac_hold_gt_trans=float(np.mean(diff > 0)),
            dC_trans_med=float(np.median(C_rem_hist[idxs[-1]] - C_rem_hist[idxs[0]])),
            dC_hold_med=float(np.median(C_h[-1] - C_h[0])),
        )
    out["t_inf_note"] = "For any T > 0, S -> T/(1-exp(-1/tau)) > 0, so C_pool -> 0 identically as t_hold -> inf (no nontrivial steady state)."
    return out


def main():
    pf_models, land = load_oscar()
    model_names = ["JSBACH", "JULES_DR", "JULES_SR", "ORCHIDEE"]
    T_eval_base = np.linspace(1.0, 4.0, 121)
    dt_base = 0.25
    rate_base = 0.04
    t_base, T_base = make_pathway("linear", T_max=4.5, dt=dt_base, rate=rate_base)
    Tv_b, idx_b = first_crossing_indices(T_base, T_eval_base)

    results = {
        "protocol": dict(
            primary_window=[1.0, 4.0],
            primary_pathway="linear ramp 0.04 K/yr",
            dt_yr=dt_base,
            n_eval=len(T_eval_base),
            primary_hold_yr=1000.0,
            exact_inf_also_computed=True,
        ),
        "baseline_4lsm": {},
        "hold_time_sweep": {},
        "ramp_rate_sweep": {},
        "pathway_sweep": {},
        "window_sweep": {},
        "v_thaw_sweep": {},
        "abrupt_thaw_500mc": {},
        "coupled_co2_fert_500mc": {},
        "limiting_cases": {},
        "convergence": {},
        "percx": run_percx_check(),
    }

    # --- 1. Baseline 4 LSMs (all 5 metrics, Cfroz and Cpf, hold=1000 yr & inf) ---
    print("=== 1. BASELINE 4 LSMs (linear ramp 0.04 K/yr, T in [1,4] C) ===")
    for mod in model_names:
        pd = pf_models[mod]
        ph, ch, Cf, Cpf = sim_oscar_pf_trajectory(pd, t_base, T_base)
        Cf_tr = Cf[idx_b]
        Cpf_tr = Cpf[idx_b]
        Cf_h, Cpf_h, drift_h = [], [], []
        Cf_i, Cpf_i = [], []
        for Tv, ix in zip(Tv_b, idx_b):
            a, b, dr = hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, 1000.0)
            Cf_h.append(a); Cpf_h.append(b); drift_h.append(dr)
            ai, bi, _ = hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, math.inf)
            Cf_i.append(ai); Cpf_i.append(bi)
        Cf_h, Cpf_h = np.array(Cf_h), np.array(Cpf_h)
        Cf_i, Cpf_i = np.array(Cf_i), np.array(Cpf_i)
        inert_mask = np.asarray(pd["t_pf_thaw"], dtype=float) > 1e12
        inert_p_sum = float(np.sum(np.asarray(pd["p_pf_thaw"], dtype=float)[inert_mask]))
        entry = dict(
            Cfroz_0_total=float(np.sum(pd["Cfroz_0"])),
            inert_thaw_fraction_sum=inert_p_sum,
            max_abs_diff_Cpf_inf_vs_Cfroz_inf_PgC=float(np.max(np.abs(Cpf_i - Cf_i))),
            Cfroz_trans=nonlinearity_metrics(Tv_b, Cf_tr),
            Cfroz_hold1000=nonlinearity_metrics(Tv_b, Cf_h),
            Cfroz_inf=nonlinearity_metrics(Tv_b, Cf_i),
            Cpf_trans=nonlinearity_metrics(Tv_b, Cpf_tr),
            Cpf_hold1000=nonlinearity_metrics(Tv_b, Cpf_h),
            Cpf_inf=nonlinearity_metrics(Tv_b, Cpf_i),
            max_drift_hold1000_PgC_yr=float(np.max(drift_h)),
            curves=dict(
                T=Tv_b.tolist(),
                Cfroz_trans=Cf_tr.tolist(),
                Cfroz_inf=Cf_i.tolist(),
                Cpf_trans=Cpf_tr.tolist(),
                Cpf_hold1000=Cpf_h.tolist(),
                Cpf_inf=Cpf_i.tolist(),
            ),
        )
        results["baseline_4lsm"][mod] = entry
        print(f"  {mod:8s} | Cfroz k_max: tr={entry['Cfroz_trans']['k_max']:.4f} vs eq*={entry['Cfroz_inf']['k_max']:.4f} (d={entry['Cfroz_inf']['k_max']-entry['Cfroz_trans']['k_max']:+.4f}) "
              f"| Cpf k_max: tr={entry['Cpf_trans']['k_max']:.4f} vs h1000={entry['Cpf_hold1000']['k_max']:.4f} vs inf*={entry['Cpf_inf']['k_max']:.4f} "
              f"| dC_pf tr={entry['Cpf_trans']['end_diff']:.1f} inf*={entry['Cpf_inf']['end_diff']:.1f} PgC | max_drift1000={entry['max_drift_hold1000_PgC_yr']:.4f} PgC/yr")

    # --- 2. Hold duration sweep (100 to 50000 yr + exact inf) ---
    print("\n=== 2. HOLD DURATION SWEEP (Cpf k_max & max drift) ===")
    hold_list = [100.0, 300.0, 500.0, 1000.0, 3000.0, 10000.0, 50000.0, math.inf]
    for mod in model_names:
        pd = pf_models[mod]
        ph, ch, Cf, Cpf = sim_oscar_pf_trajectory(pd, t_base, T_base)
        k_tr_pf = nonlinearity_metrics(Tv_b, Cpf[idx_b])["k_max"]
        rows = []
        for th in hold_list:
            vals, drs = [], []
            for Tv, ix in zip(Tv_b, idx_b):
                _, bi, dr = hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, th)
                vals.append(bi); drs.append(dr)
            m = nonlinearity_metrics(Tv_b, vals)
            rows.append(dict(t_hold="inf" if math.isinf(th) else th,
                             k_max=m["k_max"], k_tr=k_tr_pf,
                             eq_minus_tr=m["k_max"] - k_tr_pf,
                             dC=m["end_diff"], max_drift=float(np.max(drs))))
        results["hold_time_sweep"][mod] = rows
        print(f"  {mod:8s}: " + " | ".join(f"{r['t_hold']}:{r['k_max']:.3f}" for r in rows))

    # --- 3. Ramp rate sweep (0.0005 to 0.10 K/yr) ---
    print("\n=== 3. RAMP RATE SWEEP (T in [1,4] C, t_hold=inf & 1000 yr) ===")
    rates = [0.0005, 0.002, 0.005, 0.01, 0.02, 0.04, 0.06, 0.10]
    for mod in model_names:
        pd = pf_models[mod]
        rows = []
        for r in rates:
            dt_r = min(1.0, 0.01 / r)
            tr, Tr = make_pathway("linear", T_max=4.2, dt=dt_r, rate=r)
            Tvr, ixr = first_crossing_indices(Tr, T_eval_base)
            ph, ch, Cf, Cpf = sim_oscar_pf_trajectory(pd, tr, Tr)
            Cf_inf = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, math.inf)[0] for Tv, ix in zip(Tvr, ixr)])
            Cpf_inf_r = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, math.inf)[1] for Tv, ix in zip(Tvr, ixr)])
            Cpf_h = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, 1000.0)[1] for Tv, ix in zip(Tvr, ixr)])
            rows.append(dict(
                rate=r,
                Cf_tr=nonlinearity_metrics(Tvr, Cf[ixr])["k_max"],
                Cf_inf=nonlinearity_metrics(Tvr, Cf_inf)["k_max"],
                Cpf_tr=nonlinearity_metrics(Tvr, Cpf[ixr])["k_max"],
                Cpf_h1000=nonlinearity_metrics(Tvr, Cpf_h)["k_max"],
                Cpf_inf=nonlinearity_metrics(Tvr, Cpf_inf_r)["k_max"],
            ))
        results["ramp_rate_sweep"][mod] = rows
        print(f"  {mod:8s} Cpf_tr(r): " + " | ".join(f"{x['rate']}:{x['Cpf_tr']:.3f}" for x in rows))

    # --- 4. Pathway sweep (linear, SSP5-8.5, 1%CO2, SSP2-4.5) ---
    print("\n=== 4. PATHWAY SWEEP ===")
    for pkind, Twin in [("linear", (1.0, 4.0)), ("ssp585_ideal", (1.0, 4.0)),
                        ("1pctCO2", (1.0, 4.0)), ("ssp245_cmip6", (1.0, 2.7))]:
        tp, Tp = make_pathway(pkind, T_max=4.5, dt=0.25, rate=0.04)
        Tev = np.linspace(Twin[0], Twin[1], 51)
        Tvp, ixp = first_crossing_indices(Tp, Tev)
        results["pathway_sweep"][pkind] = {"window": [float(Tvp[0]), float(Tvp[-1])], "models": {}}
        for mod in model_names:
            pd = pf_models[mod]
            ph, ch, Cf, Cpf = sim_oscar_pf_trajectory(pd, tp, Tp)
            Cf_inf = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, math.inf)[0] for Tv, ix in zip(Tvp, ixp)])
            Cpf_inf_p = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, math.inf)[1] for Tv, ix in zip(Tvp, ixp)])
            Cpf_h = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, 1000.0)[1] for Tv, ix in zip(Tvp, ixp)])
            results["pathway_sweep"][pkind]["models"][mod] = dict(
                Cf_tr=nonlinearity_metrics(Tvp, Cf[ixp])["k_max"],
                Cf_inf=nonlinearity_metrics(Tvp, Cf_inf)["k_max"],
                Cpf_tr=nonlinearity_metrics(Tvp, Cpf[ixp])["k_max"],
                Cpf_h1000=nonlinearity_metrics(Tvp, Cpf_h)["k_max"],
                Cpf_inf=nonlinearity_metrics(Tvp, Cpf_inf_p)["k_max"],
            )
        r0 = results["pathway_sweep"][pkind]["models"]["JSBACH"]
        r1 = results["pathway_sweep"][pkind]["models"]["ORCHIDEE"]
        print(f"  {pkind:14s} [{Tvp[0]:.1f},{Tvp[-1]:.1f}]: JSBACH Cpf tr={r0['Cpf_tr']:.3f}/h1k={r0['Cpf_h1000']:.3f}/inf={r0['Cpf_inf']:.3f} | ORCHIDEE tr={r1['Cpf_tr']:.3f}/h1k={r1['Cpf_h1000']:.3f}/inf={r1['Cpf_inf']:.3f}")

    # --- 5. Temperature window sweep ---
    print("\n=== 5. TEMPERATURE WINDOW SWEEP (linear 0.04 K/yr) ===")
    for T1, T2 in [(0.0, 4.0), (0.5, 4.0), (1.0, 4.0), (1.5, 3.0), (1.0, 5.0)]:
        tw, Tw = make_pathway("linear", T_max=max(4.5, T2 + 0.1), dt=0.25, rate=0.04)
        Tvw, ixw = first_crossing_indices(Tw, np.linspace(T1, T2, 61))
        results["window_sweep"][f"{T1}-{T2}"] = {}
        for mod in model_names:
            pd = pf_models[mod]
            ph, ch, Cf, Cpf = sim_oscar_pf_trajectory(pd, tw, Tw)
            Cf_inf = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, math.inf)[0] for Tv, ix in zip(Tvw, ixw)])
            results["window_sweep"][f"{T1}-{T2}"][mod] = dict(
                Cf_tr=nonlinearity_metrics(Tvw, Cf[ixw])["k_max"],
                Cf_inf=nonlinearity_metrics(Tvw, Cf_inf)["k_max"],
                Cpf_tr=nonlinearity_metrics(Tvw, Cpf[ixw])["k_max"],
            )
        print(f"  [{T1:.1f},{T2:.1f}]: " + " | ".join(f"{m}: Cf {results['window_sweep'][f'{T1}-{T2}'][m]['Cf_tr']:.3f}/{results['window_sweep'][f'{T1}-{T2}'][m]['Cf_inf']:.3f}, Cpf {results['window_sweep'][f'{T1}-{T2}'][m]['Cpf_tr']:.3f}" for m in model_names))

    # --- 6. Slow thaw-rate sensitivity (v_thaw override from 0.005 to 5 yr^-1) ---
    print("\n=== 6. v_thaw SENSITIVITY (Cfroz k_max: trans vs eq*) ===")
    vt_vals = [0.005, 0.01, 0.02, 0.05, 0.1, 0.5, 5.0]
    for mod in model_names:
        pd = pf_models[mod]
        rows = []
        for vt in vt_vals:
            ph, ch, Cf, Cpf = sim_oscar_pf_trajectory(pd, t_base, T_base, v_thaw_override=vt)
            Cf_inf = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, math.inf, v_thaw_override=vt)[0] for Tv, ix in zip(Tv_b, idx_b)])
            mt = nonlinearity_metrics(Tv_b, Cf[idx_b])["k_max"]
            me = nonlinearity_metrics(Tv_b, Cf_inf)["k_max"]
            rows.append(dict(v_thaw=vt, Cf_tr=mt, Cf_inf=me, diff=me - mt))
        results["v_thaw_sweep"][mod] = rows
        print(f"  {mod:8s}: " + " | ".join(f"v={r['v_thaw']}:{r['Cf_tr']:.3f}/{r['Cf_inf']:.3f}" for r in rows))

    # --- 7. Abrupt thaw (Turetsky 2020, 500 MC) on finite horizons (all 4 LSMs) ---
    print("\n=== 7. GRADUAL + ABRUPT THAW (OSCAR 1.4B, 500 MC, t_hold=100, 300, 500 yr, all 4 LSMs) ===")
    ab_flux = sim_abrupt_thaw_flux(land, T_base)  # (nt, 500)
    # Cumulative abrupt loss along transient pathway
    dt_vec = np.diff(t_base)
    ab_cum_tr = np.zeros_like(ab_flux)
    ab_cum_tr[1:] = np.cumsum(0.5 * (ab_flux[:-1] + ab_flux[1:]) * dt_vec[:, None], axis=0)
    for mod in model_names:
        pd = pf_models[mod]
        ph, ch, _, Cpf = sim_oscar_pf_trajectory(pd, t_base, T_base)
        results["abrupt_thaw_500mc"][mod] = {}
        for th in [100.0, 300.0, 500.0]:
            Cpf_h = np.array([hold_oscar_pf_exact(pd, ph[ix], ch[ix], Tv, th)[1] for Tv, ix in zip(Tv_b, idx_b)])
            # Hold abrupt flux constant at ab_flux[ix] for th years
            C_tr_ab = Cpf[idx_b, None] - ab_cum_tr[idx_b]
            C_h_ab = Cpf_h[:, None] - (ab_cum_tr[idx_b] + ab_flux[idx_b] * th)
            ktr = np.array([nonlinearity_metrics(Tv_b, C_tr_ab[:, j])["k_max"] for j in range(500)])
            kh = np.array([nonlinearity_metrics(Tv_b, C_h_ab[:, j])["k_max"] for j in range(500)])
            results["abrupt_thaw_500mc"][mod][str(int(th))] = dict(
                k_tr_p05=float(np.percentile(ktr, 5)), k_tr_med=float(np.median(ktr)), k_tr_p95=float(np.percentile(ktr, 95)),
                k_h_p05=float(np.percentile(kh, 5)), k_h_med=float(np.median(kh)), k_h_p95=float(np.percentile(kh, 95)),
                frac_eq_gt_tr=float(np.mean(kh > ktr)),
            )
            e = results["abrupt_thaw_500mc"][mod][str(int(th))]
            print(f"  {mod:8s} hold={int(th):3d}yr: tr={e['k_tr_med']:.3f} [{e['k_tr_p05']:.3f},{e['k_tr_p95']:.3f}] vs hold={e['k_h_med']:.3f} [{e['k_h_p05']:.3f},{e['k_h_p95']:.3f}] | P(k*>k)={e['frac_eq_gt_tr']:.3f}")

    # --- 8. Coupled active-layer soil carbon with IDENTICAL (T, CO2) forcing (all 4 LSMs x 2x2 factorial, 500 MC) ---
    print("\n=== 8. TOTAL PERMAFROST-REGION SOC (C_pf + C_usual, 4 LSMs x 2x2 CO2/g_nppT factorial, 500 MC) ===")
    # Precompute baseline permafrost trajectories/holds once per LSM (identical across coupled runs)
    pf_base_cache = {}
    for mod in model_names:
        b = results["baseline_4lsm"][mod]
        pf_base_cache[mod] = (
            b["Cfroz_0_total"],
            np.asarray(b["curves"]["Cpf_trans"], dtype=float),
            np.asarray(b["curves"]["Cpf_hold1000"], dtype=float),
            np.asarray(b["curves"]["Cpf_inf"], dtype=float),
        )

    factorial_modes = [
        (False, False, "co2=off_nppT=off"),
        (False, True,  "co2=off_nppT=on"),
        (True,  False, "co2=on_nppT=off"),
        (True,  True,  "co2=on_nppT=on"),
    ]
    for reg_name, r_idx, b_idx in [("Reforming_countries_NonForest", 1, 1), ("Reforming_countries_Forest", 1, 0), ("OECD_NonForest", 0, 1)]:
        results["coupled_co2_fert_500mc"][reg_name] = {}
        # Precompute unit-scaled active-layer curves (exact linearity in C_u0_total)
        cu_unit_cache = {}
        for co2_on, nppT_on, mtag in factorial_modes:
            cu_unit_cache[mtag] = sim_coupled_active_layer_mc(
                land, t_base, T_base, Tv_b, idx_b, 1000.0, 1.0,
                co2_fert_on=co2_on, nppT_on=nppT_on, reg_idx=r_idx, bio_idx=b_idx
            )
        for ratio in [0.0, 0.5, 1.0, 1.5, 2.0]:
            for co2_on, nppT_on, mtag in factorial_modes:
                if ratio == 0.0 and mtag != "co2=off_nppT=off":
                    continue
                key = f"ratio={ratio}_{mtag}"
                Cu_tr_u, Cu_h_u, Cu_i_u = cu_unit_cache[mtag]
                mod_out = {}
                for mod in model_names:
                    Cf0_tot, Cpf_tr, Cpf_h, Cpf_i = pf_base_cache[mod]
                    c_scale = ratio * Cf0_tot
                    Creg_tr = Cpf_tr[:, None] + c_scale * Cu_tr_u
                    Creg_h = Cpf_h[:, None] + c_scale * Cu_h_u
                    Creg_i = Cpf_i[:, None] + c_scale * Cu_i_u
                    mtr = [nonlinearity_metrics(Tv_b, Creg_tr[:, j]) for j in range(500)]
                    mh = [nonlinearity_metrics(Tv_b, Creg_h[:, j]) for j in range(500)]
                    mi = [nonlinearity_metrics(Tv_b, Creg_i[:, j]) for j in range(500)]
                    ktr = np.array([m["k_max"] for m in mtr])
                    kh = np.array([m["k_max"] for m in mh])
                    ki = np.array([m["k_max"] for m in mi])
                    nm_i = np.mean([not m["monotonic"] for m in mi])
                    mod_out[mod] = dict(
                        k_tr_med=float(np.median(ktr)), k_tr_p05=float(np.percentile(ktr, 5)), k_tr_p95=float(np.percentile(ktr, 95)),
                        k_h_med=float(np.median(kh)), k_h_p05=float(np.percentile(kh, 5)), k_h_p95=float(np.percentile(kh, 95)),
                        k_i_med=float(np.median(ki)), k_i_p05=float(np.percentile(ki, 5)), k_i_p95=float(np.percentile(ki, 95)),
                        frac_h_gt_tr=float(np.mean(kh > ktr)),
                        frac_i_gt_tr=float(np.mean(ki > ktr)),
                        frac_i_gt_tr_chord=float(np.mean([mi[j]["k_chord"] > mtr[j]["k_chord"] for j in range(500)])),
                        frac_i_gt_tr_rmse=float(np.mean([mi[j]["k_rmse"] > mtr[j]["k_rmse"] for j in range(500)])),
                        frac_i_gt_tr_r2=float(np.mean([mi[j]["sqrt_1_m_r2"] > mtr[j]["sqrt_1_m_r2"] for j in range(500)])),
                        frac_nonmono_i=float(nm_i),
                    )
                results["coupled_co2_fert_500mc"][reg_name][key] = mod_out
                if ratio == 1.0:
                    vals_str = " | ".join(f"{m}:{mod_out[m]['frac_i_gt_tr']:.3f}" for m in model_names)
                    print(f"  {reg_name:30s} {mtag:18s} P(inf>tr): {vals_str}")

    # --- 9. Limiting cases ---
    print("\n=== 9. LIMITING CASES ===")
    # 9a. Adiabatic limit r -> 0 (ORCHIDEE slow pool t_pf_thaw ~ 15-23 kyr, so test r=1e-4 and r=1e-5)
    pd_j = pf_models["ORCHIDEE"]
    t_ad, T_ad = make_pathway("linear", T_max=4.1, dt=10.0, rate=1e-5)
    Tv_ad, ix_ad = first_crossing_indices(T_ad, np.linspace(1.0, 4.0, 31))
    ph_ad, ch_ad, Cf_ad, Cpf_ad = sim_oscar_pf_trajectory(pd_j, t_ad, T_ad)
    Cf_ad_inf = np.array([hold_oscar_pf_exact(pd_j, ph_ad[ix], ch_ad[ix], Tv, math.inf)[0] for Tv, ix in zip(Tv_ad, ix_ad)])
    lim_adiab = dict(
        rate=1e-5,
        k_Cf_tr=nonlinearity_metrics(Tv_ad, Cf_ad[ix_ad])["k_max"],
        k_Cf_inf=nonlinearity_metrics(Tv_ad, Cf_ad_inf)["k_max"],
        k_Cpf_tr=nonlinearity_metrics(Tv_ad, Cpf_ad[ix_ad])["k_max"],
        diff_Cpf=abs(nonlinearity_metrics(Tv_ad, Cpf_ad[ix_ad])["k_max"] - nonlinearity_metrics(Tv_ad, Cf_ad_inf)["k_max"]),
    )
    # 9b. Fast-thaw & fast-decay limit -> C(T) = C*(T) identically
    pd_fast = dict(pd_j)
    pd_fast["t_pf_thaw"] = np.full((3, 2), 0.01).tolist()
    ph_f, ch_f, Cf_f, Cpf_f = sim_oscar_pf_trajectory(pd_fast, t_base, T_base, v_thaw_override=100.0)
    Cf_f_inf = np.array([hold_oscar_pf_exact(pd_fast, ph_f[ix], ch_f[ix], Tv, math.inf, v_thaw_override=100.0)[0] for Tv, ix in zip(Tv_b, idx_b)])
    lim_fast = dict(
        k_Cpf_tr=nonlinearity_metrics(Tv_b, Cpf_f[idx_b])["k_max"],
        k_Cpf_inf=nonlinearity_metrics(Tv_b, Cf_f_inf)["k_max"],
        diff=abs(nonlinearity_metrics(Tv_b, Cpf_f[idx_b])["k_max"] - nonlinearity_metrics(Tv_b, Cf_f_inf)["k_max"]),
    )
    # 9c. Zero Q10 & slow decay -> matches exact Theorem 1/3 value 1/10 = 0.10000
    pd_lin = dict(
        Cfroz_0=[500.0, 0.0], g_pthaw=[0.01, 0.01], k_pthaw=[1.0, 1.0],
        pthaw_min=[1e4, 1e4], w_clim_pf=[1.0, 1.0], v_thaw=[100.0, 100.0], v_froz=[100.0, 100.0],
        p_pf_thaw=[[1.0, 1.0], [0.0, 0.0], [0.0, 0.0]],
        t_pf_thaw=[[1e4, 1e4], [1e4, 1e4], [1e4, 1e4]],
        g_respT_pf=[0.0, 0.0], g_respT2_pf=[0.0, 0.0], k_resp_pf=[1.0, 1.0],
    )
    t_l, T_l = make_pathway("linear", T_max=4.1, dt=0.1, rate=0.04)
    Tv_l, ix_l = first_crossing_indices(T_l, np.linspace(1.0, 4.0, 61))
    ph_l, ch_l, Cf_l, Cpf_l = sim_oscar_pf_trajectory(pd_lin, t_l, T_l)
    # With pthaw_min=1e4 and g_pthaw=0.01, pthaw_bar is nearly linear!
    lim_th3 = dict(
        k_Cf_tr=nonlinearity_metrics(Tv_l, Cf_l[ix_l])["k_max"],
        k_Cpf_tr=nonlinearity_metrics(Tv_l, Cpf_l[ix_l])["k_max"],
        analytic_T2=0.1,
    )
    results["limiting_cases"] = dict(adiabatic_r_1e4=lim_adiab, fast_thaw_decay=lim_fast, slow_decay_zero_Q10=lim_th3)
    print("  Adiabatic r=1e-5 (ORCHIDEE): |k_Cpf - k_Cpf*| =", round(lim_adiab["diff_Cpf"], 6))
    print("  Fast thaw+decay (ORCHIDEE):  |k_Cpf - k_Cpf*| =", round(lim_fast["diff"], 6))
    print("  Slow decay Q10=1 (analytic=0.10000): k_Cpf_tr =", round(lim_th3["k_Cpf_tr"], 5), "k_Cf_tr =", round(lim_th3["k_Cf_tr"], 5))

    # --- 10. Convergence checks (dt, N_eval, N_MC) ---
    print("\n=== 10. CONVERGENCE CHECKS ===")
    conv_dt = []
    for dt_c in [2.0, 1.0, 0.5, 0.25, 0.125, 0.0625]:
        tc, Tc = make_pathway("linear", T_max=4.5, dt=dt_c, rate=0.04)
        Tvc, ixc = first_crossing_indices(Tc, T_eval_base)
        ph, ch, Cf, Cpf = sim_oscar_pf_trajectory(pf_models["ORCHIDEE"], tc, Tc)
        Cpf_h = np.array([hold_oscar_pf_exact(pf_models["ORCHIDEE"], ph[ix], ch[ix], Tv, 1000.0)[1] for Tv, ix in zip(Tvc, ixc)])
        conv_dt.append(dict(
            dt_yr=dt_c,
            k_Cf_tr=nonlinearity_metrics(Tvc, Cf[ixc])["k_max"],
            k_Cpf_tr=nonlinearity_metrics(Tvc, Cpf[ixc])["k_max"],
            k_Cpf_h1000=nonlinearity_metrics(Tvc, Cpf_h)["k_max"],
        ))
    conv_neval = []
    for ne in [16, 31, 61, 121, 241]:
        Tvn, ixn = first_crossing_indices(T_base, np.linspace(1.0, 4.0, ne))
        ph, ch, Cf, Cpf = sim_oscar_pf_trajectory(pf_models["ORCHIDEE"], t_base, T_base)
        Cpf_h = np.array([hold_oscar_pf_exact(pf_models["ORCHIDEE"], ph[ix], ch[ix], Tv, 1000.0)[1] for Tv, ix in zip(Tvn, ixn)])
        conv_neval.append(dict(
            n_eval=ne,
            k_Cf_tr=nonlinearity_metrics(Tvn, Cf[ixn])["k_max"],
            k_Cpf_tr=nonlinearity_metrics(Tvn, Cpf[ixn])["k_max"],
            k_Cpf_h1000=nonlinearity_metrics(Tvn, Cpf_h)["k_max"],
        ))
    # MC convergence for Reforming-countries Non-Forest ratio=1.0 co2=on, nppT=on JSBACH
    pd_j = pf_models["JSBACH"]
    ph, ch, _, Cpf = sim_oscar_pf_trajectory(pd_j, t_base, T_base)
    Cpf_i = np.array([hold_oscar_pf_exact(pd_j, ph[ix], ch[ix], Tv, math.inf)[1] for Tv, ix in zip(Tv_b, idx_b)])
    Cu_tr, _, Cu_i = sim_coupled_active_layer_mc(land, t_base, T_base, Tv_b, idx_b, 1000.0, float(np.sum(pd_j["Cfroz_0"])), co2_fert_on=True, nppT_on=True, reg_idx=1, bio_idx=1)
    ki_full = np.array([nonlinearity_metrics(Tv_b, Cpf_i + Cu_i[:, j])["k_max"] for j in range(500)])
    ktr_full = np.array([nonlinearity_metrics(Tv_b, Cpf[idx_b] + Cu_tr[:, j])["k_max"] for j in range(500)])
    conv_mc = []
    for nm in [50, 100, 200, 350, 500]:
        conv_mc.append(dict(n_mc=nm, k_tr_med=float(np.median(ktr_full[:nm])),
                            k_i_med=float(np.median(ki_full[:nm])),
                            frac_i_gt_tr=float(np.mean(ki_full[:nm] > ktr_full[:nm]))))
    # Coupled active-layer dt convergence (dt=0.25 vs 0.0625 yr for JULES_SR key cases)
    conv_coupled_dt = []
    pd_sr = pf_models["JULES_SR"]
    Cf0_sr = float(np.sum(pd_sr["Cfroz_0"]))
    for dt_c in [0.25, 0.0625]:
        tc, Tc = make_pathway("linear", T_max=4.5, dt=dt_c, rate=0.04)
        Tvc, ixc = first_crossing_indices(Tc, T_eval_base)
        ph_sr, ch_sr, _, Cpf_sr = sim_oscar_pf_trajectory(pd_sr, tc, Tc)
        Cpf_sr_h = np.array([hold_oscar_pf_exact(pd_sr, ph_sr[ix], ch_sr[ix], Tv, 1000.0)[1] for Tv, ix in zip(Tvc, ixc)])
        Cpf_sr_i = np.array([hold_oscar_pf_exact(pd_sr, ph_sr[ix], ch_sr[ix], Tv, math.inf)[1] for Tv, ix in zip(Tvc, ixc)])
        row_c = dict(dt_yr=dt_c, cases={})
        for tag, ri, bi, c_on, t_on in [
            ("Reforming_countries_Forest_fixed", 1, 0, False, False),
            ("Reforming_countries_Forest_both",  1, 0, True, True),
            ("Reforming_countries_NonForest_nppT", 1, 1, False, True),
        ]:
            Cu_t, Cu_h, Cu_inf = sim_coupled_active_layer_mc(
                land, tc, Tc, Tvc, ixc, 1000.0, Cf0_sr,
                co2_fert_on=c_on, nppT_on=t_on, reg_idx=ri, bio_idx=bi
            )
            kt = np.array([nonlinearity_metrics(Tvc, Cpf_sr[ixc] + Cu_t[:, j])["k_max"] for j in range(500)])
            kh = np.array([nonlinearity_metrics(Tvc, Cpf_sr_h + Cu_h[:, j])["k_max"] for j in range(500)])
            ki = np.array([nonlinearity_metrics(Tvc, Cpf_sr_i + Cu_inf[:, j])["k_max"] for j in range(500)])
            row_c["cases"][tag] = dict(frac_h_gt_tr=float(np.mean(kh > kt)), frac_i_gt_tr=float(np.mean(ki > kt)))
        conv_coupled_dt.append(row_c)
    results["convergence"] = dict(dt=conv_dt, n_eval=conv_neval, n_mc=conv_mc, coupled_dt_jules_sr=conv_coupled_dt)
    print("  dt conv (ORCHIDEE Cpf_tr):", [(c["dt_yr"], round(c["k_Cpf_tr"], 6)) for c in conv_dt])
    print("  n_eval conv (ORCHIDEE Cpf_tr):", [(c["n_eval"], round(c["k_Cpf_tr"], 6)) for c in conv_neval])
    print("  n_mc conv (Reforming_countries_NonForest r=1 JSBACH P(k*>k)):", [(c["n_mc"], round(c["frac_i_gt_tr"], 3), round(c["k_i_med"], 4)) for c in conv_mc])

    print("\n=== 11. PerCX (776 calibrated sets, finite horizons) ===")
    print(json.dumps(results["percx"], indent=2))

    with open(OUT_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved {OUT_PATH}")


if __name__ == "__main__":
    main()
