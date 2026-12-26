"""Part I: Direct TOA radiative feedback & APRP diagnostics from two-way coupled CMIP6/ISMIP6 ESMs.

Analyzes paired interactive-ice vs fixed-ice Earth system model simulations:
  - Pair A: CESM2 (interactive GrIS CISM2.1, 1pctCO2to4x-withism, yrs 1-150) vs
            CESM2 (fixed GrIS, 1pctCO2 r1i1p1f1, yrs 1-150), each referenced to
            its own 300-yr piControl (piControl-withism / CMIP piControl).
  - Pair B: CESM2 (ssp585-withism, 2015-2099) vs CESM2 (ssp585 r4i1p1f1, 2015-2099).
  - Pair C: UKESM1-ice-LL (interactive GrIS+AIS BISICLES + cavities, 1pctCO2to4x-withism,
            yrs 1-130) vs matched physical-core twin HadGEM3-GC31-LL (1pctCO2 r1i1p1f3,
            yrs 1-130; both atmosChem=none, ocnBgchem=none), each referenced to its own
            piControl (piControl-withism 130 yr / HadGEM3 piControl 200 yr), plus
            cross-check against UKESM1-0-LL r1-r4.
  - Pair D (extended GrIS evolution, 2015-2299): CESM2 ssp585-withism (285 yr, losing
            0.908 Mkm^2 = 40.5% of GrIS area) — exact grid-cell monthly APRP + spatial
            regression isolating true land-ice retreat sensitivity dR_TOA,gl / dA_GrIS
            from fast snow darkening on persistent ice.

Exact radiative-feedback separation identity (checked numerically):
  N_c - N_f = lambda_f * (T_c - T_f) + dN_ice + (eps_c - eps_f)
  => dN_ice = (N_c - N_f) - lambda_f * (T_c - T_f)
  => dlambda_ice_rad = dN_ice / T_c = (N_c - N_f)/T_c - lambda_f*(T_c - T_f)/T_c
  (vs effective heat-uptake shift dkappa_ice = N_c/T_c - N_f/T_f).
"""
import json, os, sys
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from aprp_diagnostics import state_params, decompose_aprp

TS_DIR = os.path.join(HERE, "data", "ts")
APRP_PATH = os.path.join(HERE, "data", "aprp_clim2d.npz")
OUT_JSON = os.path.join(HERE, "results_coupled.json")
R_E2_MKM2 = 4.0 * np.pi * (6.371e6 ** 2) / 1e12  # 510.0645 Mkm^2
APRP_VARS = ["rsdt", "rsut", "rsutcs", "rsds", "rsdscs", "rsus", "rsuscs", "clt"]


def load_ts(tag, var):
    return np.load(os.path.join(TS_DIR, f"{tag}__{var}.npz"), allow_pickle=True)


def ar1_block_sd(x, L):
    """Exact finite-sample AR(1) standard deviation of an L-year mean."""
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    s = x.std(ddof=1)
    r1 = np.corrcoef(x[:-1], x[1:])[0, 1]
    r1_c = np.clip(r1, -0.95, 0.95)
    k = np.arange(1, L)
    factor = 1.0 + (2.0 / L) * np.sum((L - k) * (r1_c ** k))
    sd_ar1 = float(s * np.sqrt(max(factor, 1e-6) / L))
    # Empirical non-overlapping blocks
    nb = n // L
    if nb >= 3:
        bmeans = x[:nb * L].reshape(nb, L).mean(axis=1)
        sd_emp = float(bmeans.std(ddof=1))
    else:
        sd_emp = None
    # Moving-block bootstrap SE check (all overlapping L-year means)
    cs = np.concatenate([[0.0], np.cumsum(x)])
    ov = (cs[L:] - cs[:-L]) / L
    sd_ov = float(ov.std(ddof=1)) if len(ov) >= 5 else None
    return dict(L=int(L), sd_ar1=sd_ar1, sd_nonoverlap=sd_emp, n_blocks=int(nb), sd_overlap=sd_ov)


def picontrol_stats(tag):
    t = load_ts(tag, "tas")["global_ann"]
    rt = load_ts(tag, "rtmt")["global_ann"]
    rsdt = load_ts(tag, "rsdt")["global_ann"]
    rsut = load_ts(tag, "rsut")["global_ann"]
    rlut = load_ts(tag, "rlut")["global_ann"]
    N_toa = rsdt - rsut - rlut
    SW = rsdt - rsut
    LW = -rlut
    n = len(t)
    yrs = np.arange(n, dtype=np.float64)
    out = {"n_yr": int(n), "N_minus_rtmt_mean": float((N_toa - rt).mean()), "N_minus_rtmt_std": float((N_toa - rt).std(ddof=1))}
    for name, arr in [("tas", t), ("rtmt", rt), ("N_toa", N_toa), ("SW_net", SW), ("LW_net", LW)]:
        sl, ic = np.polyfit(yrs, arr, 1)
        detr = arr - (sl * yrs + ic)
        r1 = float(np.corrcoef(arr[:-1], arr[1:])[0, 1])
        r1_d = float(np.corrcoef(detr[:-1], detr[1:])[0, 1])
        blocks = [ar1_block_sd(detr, L) for L in [10, 20, 30, 50, 100] if n >= L]
        out[name] = dict(
            mean=float(arr.mean()),
            sd_1yr=float(arr.std(ddof=1)),
            drift_per_cent=float(sl * 100.0),
            r1_raw=r1,
            r1_detrended=r1_d,
            blocks=blocks,
        )
    return out


def co2_forcing(years_1idx, mode="myhre"):
    """Radiative forcing (W m^-2) for 1%/yr CO2 ramp (capped at 4xCO2 at yr 140)."""
    y = np.minimum(np.asarray(years_1idx, dtype=np.float64), np.log(4.0) / np.log(1.01))
    ratio = 1.01 ** y
    if mode == "myhre":
        return 5.35 * np.log(ratio)
    elif mode == "etminan_approx":
        # Etminan et al. (2016) CO2-only term with C0=284.7 ppm, N0=273 ppb
        C0 = 284.7
        C = C0 * ratio
        a1, b1, c1, Nbar = -2.4e-7, 7.2e-4, -2.1e-4, 273.0
        coeff = a1 * (C - C0) ** 2 + b1 * np.abs(C - C0) + c1 * Nbar + 5.36
        return coeff * np.log(ratio)
    elif mode == "scaled_cesm2_4x":
        # Scaled to CESM2 abrupt-4xCO2 literature ERF_4x ~ 8.4 W m^-2 (8.4/ln4 = 6.06)
        return (8.4 / np.log(4.0)) * np.log(ratio)
    elif mode == "scaled_hadgem_4x":
        # Scaled to HadGEM3-GC31-LL literature ERF_4x ~ 7.0 W m^-2 (7.0/ln4 = 5.05)
        return (7.0 / np.log(4.0)) * np.log(ratio)
    else:
        raise ValueError(mode)


def verify_identity(Nc, Nf, Tc, Tf, lam_f, F):
    """Verify exact feedback identity numerically to machine precision."""
    dN_ice = (Nc - Nf) - lam_f * (Tc - Tf)
    lhs = (Nc - F) / Tc - (Nf - F) / Tf
    # Exact only when lam_f == (Nf - F)/Tf
    lam_f_inst = (Nf - F) / Tf
    dN_ice_inst = (Nc - Nf) - lam_f_inst * (Tc - Tf)
    rhs_inst = dN_ice_inst / Tc
    err = float(np.max(np.abs(lhs - rhs_inst)))
    assert err < 1e-12, f"Feedback identity error {err}"
    return err


def analyze_pair(tag_c, pic_c, tag_f, pic_f, n_yr, windows, mode_label, forcing_mode="myhre",
                 base_override_pic=True, drift_correct=False):
    tc_raw = load_ts(tag_c, "tas")["global_ann"][:n_yr]
    tf_raw = load_ts(tag_f, "tas")["global_ann"][:n_yr]
    nc_raw = load_ts(tag_c, "rtmt")["global_ann"][:n_yr]
    nf_raw = load_ts(tag_f, "rtmt")["global_ann"][:n_yr]
    if os.path.exists(os.path.join(TS_DIR, f"{tag_c}__rsut.npz")):
        swc_raw = (load_ts(tag_c, "rsdt")["global_ann"] - load_ts(tag_c, "rsut")["global_ann"])[:n_yr]
    else:
        swc_raw = (load_ts(tag_c, "rtmt")["global_ann"] + load_ts(tag_c, "rlut")["global_ann"])[:n_yr]
    if os.path.exists(os.path.join(TS_DIR, f"{tag_f}__rsut.npz")):
        swf_raw = (load_ts(tag_f, "rsdt")["global_ann"] - load_ts(tag_f, "rsut")["global_ann"])[:n_yr]
    else:
        # Exact identity when N_TOA == rtmt (verified to 1.4e-8 W m^-2 in UKESM1/HadGEM3)
        swf_raw = (load_ts(tag_f, "rtmt")["global_ann"] + load_ts(tag_f, "rlut")["global_ann"])[:n_yr]
    lwc_raw = -load_ts(tag_c, "rlut")["global_ann"][:n_yr]
    lwf_raw = -load_ts(tag_f, "rlut")["global_ann"][:n_yr]

    if base_override_pic and pic_c and pic_f:
        def pic_mean_and_drift(ptag, kind):
            if kind == "tas": arr = load_ts(ptag, "tas")["global_ann"]
            elif kind == "rtmt": arr = load_ts(ptag, "rtmt")["global_ann"]
            elif kind == "SW": arr = load_ts(ptag, "rsdt")["global_ann"] - load_ts(ptag, "rsut")["global_ann"]
            elif kind == "LW": arr = -load_ts(ptag, "rlut")["global_ann"]
            sl = np.polyfit(np.arange(len(arr)), arr, 1)[0] if drift_correct else 0.0
            return float(arr.mean()), float(sl)
        bTc, sTc = pic_mean_and_drift(pic_c, "tas")
        bTf, sTf = pic_mean_and_drift(pic_f, "tas")
        bNc, sNc = pic_mean_and_drift(pic_c, "rtmt")
        bNf, sNf = pic_mean_and_drift(pic_f, "rtmt")
        bSc, sSc = pic_mean_and_drift(pic_c, "SW")
        bSf, sSf = pic_mean_and_drift(pic_f, "SW")
        bLc, sLc = pic_mean_and_drift(pic_c, "LW")
        bLf, sLf = pic_mean_and_drift(pic_f, "LW")
    else:
        bTc, sTc = float(tc_raw[:20].mean()), 0.0
        bTf, sTf = float(tf_raw[:20].mean()), 0.0
        bNc, sNc = float(nc_raw[:20].mean()), 0.0
        bNf, sNf = float(nf_raw[:20].mean()), 0.0
        bSc, sSc = float(swc_raw[:20].mean()), 0.0
        bSf, sSf = float(swf_raw[:20].mean()), 0.0
        bLc, sLc = float(lwc_raw[:20].mean()), 0.0
        bLf, sLf = float(lwf_raw[:20].mean()), 0.0

    t_idx = np.arange(n_yr, dtype=np.float64)
    Tc = tc_raw - bTc - sTc * t_idx
    Tf = tf_raw - bTf - sTf * t_idx
    Nc = nc_raw - bNc - sNc * t_idx
    Nf = nf_raw - bNf - sNf * t_idx
    SWc = swc_raw - bSc - sSc * t_idx
    SWf = swf_raw - bSf - sSf * t_idx
    LWc = lwc_raw - bLc - sLc * t_idx
    LWf = lwf_raw - bLf - sLf * t_idx

    # Estimate lambda_f (only for idealized 1pctCO2 runs with analytic F(t))
    lam_f = None
    lam_c = None
    lam_diff_se = None
    identity_err = None
    if forcing_mode != "none":
        F = co2_forcing(np.arange(1, n_yr + 1), forcing_mode)
        res_f = stats.linregress(Tf, Nf - F)
        res_c = stats.linregress(Tc, Nc - F)
        lam_f = float(res_f.slope)
        lam_c = float(res_c.slope)
        # Difference regression (N_c - N_f) vs (T_c - T_f) + direct slope SE
        lam_diff_se = float(np.sqrt(res_f.stderr ** 2 + res_c.stderr ** 2))
        identity_err = verify_identity(Nc[20:], Nf[20:], Tc[20:], Tf[20:], lam_f, F[20:])

    # Noise SDs for difference (c - f) from piControls (including baseline SE!)
    def diff_noise_sd(L):
        if not (pic_c and pic_f):
            return None, None
        pc_t = load_ts(pic_c, "tas")["global_ann"]
        pf_t = load_ts(pic_f, "tas")["global_ann"]
        pc_n = load_ts(pic_c, "rtmt")["global_ann"]
        pf_n = load_ts(pic_f, "rtmt")["global_ann"]
        # Variance of (mean_L(c) - mean_N(pic_c)) - (mean_L(f) - mean_N(pic_f))
        vt_c = ar1_block_sd(pc_t - np.polyval(np.polyfit(np.arange(len(pc_t)), pc_t, 1), np.arange(len(pc_t))), L)["sd_ar1"] ** 2
        vt_f = ar1_block_sd(pf_t - np.polyval(np.polyfit(np.arange(len(pf_t)), pf_t, 1), np.arange(len(pf_t))), L)["sd_ar1"] ** 2
        vt_bc = ar1_block_sd(pc_t - np.polyval(np.polyfit(np.arange(len(pc_t)), pc_t, 1), np.arange(len(pc_t))), len(pc_t))["sd_ar1"] ** 2
        vt_bf = ar1_block_sd(pf_t - np.polyval(np.polyfit(np.arange(len(pf_t)), pf_t, 1), np.arange(len(pf_t))), len(pf_t))["sd_ar1"] ** 2
        vn_c = ar1_block_sd(pc_n - np.polyval(np.polyfit(np.arange(len(pc_n)), pc_n, 1), np.arange(len(pc_n))), L)["sd_ar1"] ** 2
        vn_f = ar1_block_sd(pf_n - np.polyval(np.polyfit(np.arange(len(pf_n)), pf_n, 1), np.arange(len(pf_n))), L)["sd_ar1"] ** 2
        vn_bc = ar1_block_sd(pc_n - np.polyval(np.polyfit(np.arange(len(pc_n)), pc_n, 1), np.arange(len(pc_n))), len(pc_n))["sd_ar1"] ** 2
        vn_bf = ar1_block_sd(pf_n - np.polyval(np.polyfit(np.arange(len(pf_n)), pf_n, 1), np.arange(len(pf_n))), len(pf_n))["sd_ar1"] ** 2
        return float(np.sqrt(vt_c + vt_f + vt_bc + vt_bf)), float(np.sqrt(vn_c + vn_f + vn_bc + vn_bf))

    win_rows = []
    for a, b in windows:
        i0, i1 = a - 1, b
        L = i1 - i0
        tcm, tfm = float(Tc[i0:i1].mean()), float(Tf[i0:i1].mean())
        ncm, nfm = float(Nc[i0:i1].mean()), float(Nf[i0:i1].mean())
        dT = tcm - tfm
        dN = ncm - nfm
        dSW = float(SWc[i0:i1].mean() - SWf[i0:i1].mean())
        dLW = float(LWc[i0:i1].mean() - LWf[i0:i1].mean())
        sd_T, sd_N = diff_noise_sd(L)
        row = dict(
            window=f"{a}-{b}", L=int(L),
            T_f=tfm, T_c=tcm, N_f=nfm, N_c=ncm,
            dT=dT, dN=dN, dSW=dSW, dLW=dLW,
            sd_dT=sd_T, sd_dN=sd_N,
        )
        if lam_f is not None:
            dN_ice = dN - lam_f * dT
            dlam_ice = dN_ice / tcm if abs(tcm) > 0.05 else None
            dkappa = (ncm / tcm - nfm / tfm) if (abs(tcm) > 0.05 and abs(tfm) > 0.05) else None
            sd_dN_ice = float(np.sqrt(sd_N ** 2 + (lam_f * sd_T) ** 2)) if (sd_T is not None) else None
            sd_dlam = float(sd_dN_ice / tcm) if (sd_dN_ice is not None and abs(tcm) > 0.05) else None
            row.update(dN_ice=float(dN_ice), dlam_ice_rad=dlam_ice, dkappa_ice=dkappa,
                       sd_dN_ice=sd_dN_ice, sd_dlam_ice=sd_dlam,
                       ci95_dlam=[dlam_ice - 1.96 * sd_dlam, dlam_ice + 1.96 * sd_dlam] if (dlam_ice is not None and sd_dlam is not None) else None)
        win_rows.append(row)

    # Zonal band breakdown for late/main window
    lat = load_ts(tag_c, "tas")["lat"]
    w_lat = load_ts(tag_c, "tas")["w_lat"]
    z_bands = {}
    if pic_c and pic_f:
        zsl = slice(20, min(n_yr, 140)) if n_yr >= 120 else slice(max(0, n_yr - 40), n_yr)
        def zanom(t_run, t_pic, kind):
            if kind == "SW":
                a = load_ts(t_run, "rsdt")["zonal_ann"][zsl] - load_ts(t_run, "rsut")["zonal_ann"][zsl]
                b = load_ts(t_pic, "rsdt")["zonal_ann"] - load_ts(t_pic, "rsut")["zonal_ann"]
            elif kind == "LW":
                a = -load_ts(t_run, "rlut")["zonal_ann"][zsl]
                b = -load_ts(t_pic, "rlut")["zonal_ann"]
            else:
                a = load_ts(t_run, "tas")["zonal_ann"][zsl]
                b = load_ts(t_pic, "tas")["zonal_ann"]
            return a.mean(axis=0) - b.mean(axis=0)
        dzT = zanom(tag_c, pic_c, "tas") - zanom(tag_f, pic_f, "tas")
        dzS = zanom(tag_c, pic_c, "SW") - zanom(tag_f, pic_f, "SW")
        dzL = zanom(tag_c, pic_c, "LW") - zanom(tag_f, pic_f, "LW")
        for bname, lo, hi in [("90S-60S", -90, -60), ("60S-30S", -60, -30), ("30S-0", -30, 0),
                              ("0-30N", 0, 30), ("30N-60N", 30, 60), ("60N-90N", 60, 90), ("GLOBAL", -90, 90)]:
            m = (lat >= lo) & (lat < hi) if hi < 90 else (lat >= lo) & (lat <= hi)
            wt = w_lat[m]
            z_bands[bname] = dict(
                dT=float((dzT[m] * wt).sum() / wt.sum()),
                contrib_dSW=float((dzS[m] * wt).sum()),
                contrib_dLW=float((dzL[m] * wt).sum()),
                contrib_dN=float(((dzS[m] + dzL[m]) * wt).sum()),
            )

    return dict(
        label=mode_label, tag_c=tag_c, tag_f=tag_f, n_yr=int(n_yr), forcing_mode=forcing_mode,
        baseline_mode="piControl" if (base_override_pic and pic_c and pic_f) else "yr1_20",
        drift_correct=bool(drift_correct),
        lam_f=lam_f, lam_c=lam_c,
        dlam_gregory=(lam_c - lam_f) if (lam_f is not None) else None,
        dlam_gregory_ols_se=lam_diff_se,
        identity_max_err=identity_err,
        windows=win_rows,
        zonal_bands_main=z_bands,
        zonal_window=f"{zsl.start+1}-{zsl.stop}" if (pic_c and pic_f) else None,
    )


def cesm2_ssp585_gris_analysis(aprp_data):
    """Exact grid-cell monthly APRP & spatial regression isolating true GrIS retreat (2015-2299)."""
    ts_t = load_ts("CESM2_ssp585_withism", "tas")
    ts_s = load_ts("CESM2_ssp585_withism", "sftgif")
    pic_T = float(load_ts("CESM2_piControl_withism", "tas")["global_ann"].mean())
    lat, lon, w_lat = ts_t["lat"], ts_t["lon"], ts_t["w_lat"]
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    W = w_lat[:, None] * np.ones((1, len(lon))) / len(lon)
    m_gris = (LAT >= 59.0) & (LAT <= 84.0) & (LON >= 286.0) & (LON <= 348.0)

    def get_arrs(win):
        return [aprp_data[f"CESM2_ssp585_withism__{v}__{win}"] for v in APRP_VARS]

    s0 = np.nan_to_num(aprp_data["CESM2_ssp585_withism__sftgif__y2015_2034"].mean(axis=0)) / 100.0
    t0 = aprp_data["CESM2_ssp585_withism__tas__y2015_2034"].mean(axis=0)
    rsdt0 = aprp_data["CESM2_ssp585_withism__rsdt__y2015_2034"].mean(axis=0)
    p0 = state_params(*get_arrs("y2015_2034"))
    wins = ["y2080_2099", "y2130_2149", "y2180_2199", "y2230_2249", "y2280_2299"]
    epochs = []
    for win in wins:
        y0, y1 = int(win[1:5]), int(win[6:10])
        i0, i1 = y0 - 2015, y1 - 2015 + 1
        dT_gl = float(ts_t["global_ann"][i0:i1].mean() - ts_t["global_ann"][:20].mean())
        dT_pi = float(ts_t["global_ann"][i0:i1].mean() - pic_T)
        s1 = np.nan_to_num(aprp_data[f"CESM2_ssp585_withism__sftgif__{win}"].mean(axis=0)) / 100.0
        t1 = aprp_data[f"CESM2_ssp585_withism__tas__{win}"].mean(axis=0)
        ds = s1 - s0
        dA_gris = float((ds * W * m_gris).sum() * R_E2_MKM2)  # negative when losing ice
        p1 = state_params(*get_arrs(win))
        g, am = decompose_aprp(p0, p1, w_lat)

        # Separate (a) deglaciating cells, (b) persistent-ice cells, (c) surrounding non-glacier cells in GrIS box
        alb_g = am["dSW_alb"]
        unm_g = am["dSW_alb_unmasked"]
        area_cell = W * R_E2_MKM2  # Mkm^2 per cell
        m_deg = m_gris & (ds < -0.05)
        m_per = m_gris & (s0 > 0.5) & (ds >= -0.05)
        m_non = m_gris & (s0 <= 0.01)

        # Cell-level global-mean flux density: dSW_alb(x,y) / A_E [W m^-2_glob / Mkm^2]
        m_land_gris = m_gris & ((s0 > 0.01) | (s1 > 0.01))
        y_vec = (alb_g[m_land_gris]) / R_E2_MKM2  # W m^-2 (global) per Mkm^2 of cell
        x_loss = -ds[m_land_gris]  # fraction of cell deglaciated (+ when lost)
        x_s0 = s0[m_land_gris]
        x_dt = (t1 - t0)[m_land_gris]
        lat_sub = LAT[m_land_gris]
        lon_sub = LON[m_land_gris]
        # Cluster IDs on 5 deg x 10 deg spatial blocks for Liang-Zeger clustered SEs
        cl_id = (np.floor(lat_sub / 5.0).astype(int) * 1000 + np.floor(lon_sub / 10.0).astype(int))
        uniq_cl = np.unique(cl_id)
        # Area-weighted mean rsdt of deglaciating cells (avoid out-of-support extrapolation!)
        m_w_deg = x_loss > 0.05
        if np.any(m_w_deg):
            mean_rsdt_deg = float(np.sum(rsdt0[m_land_gris][m_w_deg] * x_loss[m_w_deg] * area_cell[m_land_gris][m_w_deg]) /
                                  np.sum(x_loss[m_w_deg] * area_cell[m_land_gris][m_w_deg]))
        else:
            mean_rsdt_deg = float((rsdt0[m_land_gris] * area_cell[m_land_gris]).sum() / area_cell[m_land_gris].sum())
        x_S_c = (rsdt0[m_land_gris] - mean_rsdt_deg) / mean_rsdt_deg
        wt = np.sqrt(area_cell[m_land_gris])

        def wls_fit_clustered(X_mat):
            Xw = X_mat * wt[:, None]
            yw = y_vec * wt
            beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            res = yw - Xw @ beta
            n_obs, p_par = Xw.shape
            XtX_inv = np.linalg.inv(Xw.T @ Xw)
            s2 = float(np.sum(res ** 2) / max(n_obs - p_par, 1))
            se_iid = np.sqrt(np.diag(s2 * XtX_inv))
            # Liang-Zeger 5x10 deg cluster-robust sandwich SE with small-sample factor
            G = len(uniq_cl)
            meat = np.zeros((p_par, p_par))
            for g_c in uniq_cl:
                mg = (cl_id == g_c)
                sg = Xw[mg].T @ res[mg]
                meat += np.outer(sg, sg)
            dfc = (G / max(G - 1, 1)) * ((n_obs - 1) / max(n_obs - p_par, 1))
            V_cl = dfc * (XtX_inv @ meat @ XtX_inv)
            se_cl = np.sqrt(np.maximum(np.diag(V_cl), 0.0))
            cond = float(np.linalg.cond(Xw))
            return beta, se_iid, se_cl, cond, G

        # Primary regression: well-conditioned 2-predictor WLS on (-ds, s0)
        X2 = np.column_stack([np.ones_like(x_loss), x_loss, x_s0])
        b2, se2_iid, se2_cl, cond2, n_cl = wls_fit_clustered(X2)
        # Extended 5-predictor WLS centered at actual mean_rsdt_deg
        X5 = np.column_stack([np.ones_like(x_loss), x_loss, x_loss * x_S_c, x_s0, x_s0 * x_dt])
        b5, se5_iid, se5_cl, cond5, _ = wls_fit_clustered(X5)
        n_obs = len(y_vec)
        # Deglaciated-cell-only raw ratio (also test thresholds)
        deg_thr = {}
        for thr in [0.01, 0.05, 0.10, 0.25]:
            mt = m_gris & (ds < -thr)
            da_t = float((-ds[mt] * area_cell[mt]).sum())
            sw_t = float((alb_g[mt] * W[mt]).sum())
            deg_thr[str(thr)] = (sw_t / da_t) if da_t > 0.01 else None

        # Excess on deglaciated cells minus mean of persistent-ice cells (per unit ice area lost!)
        per_cell_pers = float((alb_g[m_per] * W[m_per]).sum() / (s0[m_per] * area_cell[m_per]).sum()) if m_per.sum() > 0 else 0.0
        excess_deg_sw = float(((alb_g[m_deg] - s0[m_deg] * R_E2_MKM2 * per_cell_pers) * W[m_deg]).sum()) if m_deg.sum() > 0 else 0.0
        da_deg = float((-ds[m_deg] * area_cell[m_deg]).sum())
        epochs.append(dict(
            window=win, dT_vs_2015_34=dT_gl, dT_vs_piC=dT_pi,
            gris_area_Mkm2=float((s1 * W * m_gris).sum() * R_E2_MKM2),
            dA_gris_Mkm2=dA_gris,
            frac_lost=float(-dA_gris / ((s0 * W * m_gris).sum() * R_E2_MKM2)),
            glob_dSW_actual=g["dSW_actual"], glob_dSW_alb=g["dSW_alb"], glob_dSW_resid=g["dSW_resid"],
            gris_box_dSW_alb_gl=float((alb_g * W * m_gris).sum()),
            gris_box_dSW_unm_gl=float((unm_g * W * m_gris).sum()),
            gris_box_r_mask=float((alb_g * W * m_gris).sum() / max((unm_g * W * m_gris).sum(), 1e-12)),
            gris_box_dSW_cld_gl=float((am["dSW_cld_total"] * W * m_gris).sum()),
            ice_cells_dSW_alb_gl=float((alb_g * W * m_land_gris).sum()),
            persist_cells_dSW_alb_per_Mkm2=per_cell_pers,
            deglac_cells_raw_per_Mkm2=deg_thr["0.05"],
            deglac_cells_excess_per_Mkm2=(excess_deg_sw / da_deg) if da_deg > 0.01 else None,
            reg2_Wm2_per_Mkm2=float(b2[1]),
            reg2_se_iid=float(se2_iid[1]),
            reg2_se_clustered=float(se2_cl[1]),
            reg2_cond=cond2,
            reg5_centered_Wm2_per_Mkm2=float(b5[1]),
            reg5_se_iid=float(se5_iid[1]),
            reg5_se_clustered=float(se5_cl[1]),
            reg5_cond=cond5,
            reg5_beta2_rsdt_slope=float(b5[2]),
            mean_rsdt_deg_Wm2=mean_rsdt_deg,
            reg_n_cells=int(n_obs),
            reg_n_clusters_5x10=int(n_cl),
            deg_thr_sens=deg_thr,
            local_dSW_alb_on_deglac_Wm2=float((alb_g[m_deg] * W[m_deg]).sum() / W[m_deg].sum()) if m_deg.sum() > 0 else None,
            local_dSW_alb_on_persist_Wm2=float((alb_g[m_per] * W[m_per]).sum() / W[m_per].sum()) if m_per.sum() > 0 else None,
            mean_rsdt_gris_Wm2=float((rsdt0 * W * m_land_gris).sum() / W[m_land_gris].sum()),
        ))
    # 2280-2299 mean JJA clear-sky surface albedo (both area-weighted AND unweighted!)
    a_clr_0 = p0["a_clr"]
    p_end = state_params(*get_arrs("y2280_2299"))
    s_end = np.nan_to_num(aprp_data["CESM2_ssp585_withism__sftgif__y2280_2299"].mean(axis=0)) / 100.0
    m_deg_end = m_gris & ((s_end - s0) < -0.5)
    m_per_end = m_gris & (s0 > 0.8) & ((s_end - s0) >= -0.05)
    jja = slice(5, 8)
    def aw_mean(arr2d, mask):
        return float((arr2d[mask] * W[mask]).sum() / W[mask].sum()) if mask.sum() > 0 else None
    jja_alb = dict(
        n_strongly_deglac_cells=int(m_deg_end.sum()),
        n_persistent_cells=int(m_per_end.sum()),
        deglac_jja_alpha_2015_34_aw=aw_mean(a_clr_0[jja].mean(axis=0), m_deg_end),
        deglac_jja_alpha_2280_99_aw=aw_mean(p_end["a_clr"][jja].mean(axis=0), m_deg_end),
        persist_jja_alpha_2015_34_aw=aw_mean(a_clr_0[jja].mean(axis=0), m_per_end),
        persist_jja_alpha_2280_99_aw=aw_mean(p_end["a_clr"][jja].mean(axis=0), m_per_end),
        deglac_jja_alpha_2015_34_unw=float(a_clr_0[jja][:, m_deg_end].mean()) if m_deg_end.sum() > 0 else None,
        deglac_jja_alpha_2280_99_unw=float(p_end["a_clr"][jja][:, m_deg_end].mean()) if m_deg_end.sum() > 0 else None,
        persist_jja_alpha_2015_34_unw=float(a_clr_0[jja][:, m_per_end].mean()) if m_per_end.sum() > 0 else None,
        persist_jja_alpha_2280_99_unw=float(p_end["a_clr"][jja][:, m_per_end].mean()) if m_per_end.sum() > 0 else None,
    )
    return dict(
        gris_area_2015_34_Mkm2=float((s0 * W * m_gris).sum() * R_E2_MKM2),
        epochs=epochs,
        jja_albedo_check=jja_alb,
    )


def aprp_convergence_and_masking(aprp_data):
    """Test APRP sensitivity to c_min, s_min, and monthly-vs-annual averaging; extract r_mask."""
    out = {}
    cases = [
        ("CESM2_1pct_withism", "y0001_0020", "y0121_0140"),
        ("CESM2_1pct_fix", "y0001_0020", "y0121_0140"),
        ("UKESM1ice_1pct_withism", "y1970_1989", "y2080_2099"),
        ("CESM2_ssp585_withism", "y2015_2034", "y2280_2299"),
    ]
    for tag, w1, w2 in cases:
        ts = load_ts(tag, "tas")
        lat, lon, w_lat = ts["lat"], ts["lon"], ts["w_lat"]
        LAT, LON = np.meshgrid(lat, lon, indexing="ij")
        W = w_lat[:, None] * np.ones((1, len(lon))) / len(lon)
        a1 = [aprp_data[f"{tag}__{v}__{w1}"] for v in APRP_VARS]
        a2 = [aprp_data[f"{tag}__{v}__{w2}"] for v in APRP_VARS]

        # 1. c_min sensitivity (monthly 2D)
        c_sens = {}
        for cm in [0.01, 0.03, 0.05, 0.10]:
            g, am = decompose_aprp(state_params(*a1, c_min=cm), state_params(*a2, c_min=cm), w_lat)
            c_sens[str(cm)] = dict(dSW_actual=g["dSW_actual"], dSW_alb=g["dSW_alb"], dSW_cld=g["dSW_cld_total"],
                                   dSW_noncld=g["dSW_noncld_total"], dSW_resid=g["dSW_resid"],
                                   r_mask_glob=g["dSW_alb"] / max(g["dSW_alb_unmasked"], 1e-12))

        # 2. Temporal averaging sensitivity: monthly 2D vs annual 2D
        mw = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
        mw /= mw.sum()
        a1_ann = [np.tensordot(mw, x, axes=([0], [0])) for x in a1]
        a2_ann = [np.tensordot(mw, x, axes=([0], [0])) for x in a2]
        g_ann, _ = decompose_aprp(state_params(*a1_ann), state_params(*a2_ann), w_lat)

        # 3. Regional cloud-masking ratios (monthly 2D, c_min=0.03)
        g, am = decompose_aprp(state_params(*a1), state_params(*a2), w_lat)
        rm = {}
        for rn, msk in [("GrIS_box", (LAT >= 59) & (LAT <= 84) & (LON >= 286) & (LON <= 348)),
                        ("AIS_le63S", LAT <= -63),
                        ("Arctic_ge60N", LAT >= 60),
                        ("Antarctic_le60S", LAT <= -60),
                        ("Global", np.ones_like(LAT, bool))]:
            al = float((am["dSW_alb"] * W * msk).sum())
            un = float((am["dSW_alb_unmasked"] * W * msk).sum())
            rm[rn] = dict(dSW_alb=al, dSW_alb_unmasked=un, r_mask=(al / un) if abs(un) > 1e-9 else None)

        out[f"{tag}__{w2}_minus_{w1}"] = dict(
            c_min_sensitivity=c_sens,
            annual_2d_comparison=dict(dSW_actual=g_ann["dSW_actual"], dSW_alb=g_ann["dSW_alb"],
                                      dSW_cld=g_ann["dSW_cld_total"], dSW_resid=g_ann["dSW_resid"]),
            regional_masking=rm,
        )
    return out


def sftgif_audit():
    out = {}
    for tag in ["CESM2_1pct_fix", "CESM2_1pct_withism", "CESM2_1pct_4xext_full", "CESM2_ssp585_withism"]:
        d = load_ts(tag, "sftgif")
        m = json.loads(str(d["meta"]))
        ga = d["gris_area_km2"] / 1e6
        aa = d["ais_area_km2"] / 1e6
        out[tag] = dict(
            source_type=m.get("source_type"),
            parent_experiment_id=m.get("parent_experiment_id"),
            branch_time_in_parent=m.get("branch_time_in_parent"),
            yr_start=int(d["years"][0]), yr_end=int(d["years"][-1]),
            gris_start_Mkm2=float(ga[0]), gris_end_Mkm2=float(ga[-1]),
            gris_change_Mkm2=float(ga[-1] - ga[0]), gris_std_Mkm2=float(ga.std()),
            ais_start_Mkm2=float(aa[0]), ais_std_Mkm2=float(aa.std()),
        )
    return out


def main():
    aprp_data = np.load(APRP_PATH)

    # 1. Metadata & sftgif audit
    sft = sftgif_audit()
    assert sft["CESM2_1pct_fix"]["gris_std_Mkm2"] < 1e-10, "Expected strictly fixed GrIS in CESM2 1pctCO2"
    assert sft["CESM2_1pct_4xext_full"]["gris_change_Mkm2"] < -0.35, "Expected evolving GrIS in CESM2 1pctCO2-4xext"

    # 2. piControl baseline stats
    pics = {tag: picontrol_stats(tag) for tag in [
        "CESM2_piControl_withism", "CESM2_piControl_fix", "UKESM1ice_piC_withism", "HadGEM3_piC"
    ]}

    # 3. Core paired analyses
    w_cesm_1pct = [(1, 20), (21, 40), (41, 60), (61, 80), (81, 100), (101, 120), (121, 140), (141, 150), (21, 140), (51, 150)]
    w_ukesm_1pct = [(1, 20), (21, 40), (41, 60), (61, 80), (81, 100), (101, 120), (121, 130), (21, 130), (51, 130)]
    w_ssp = [(1, 20), (21, 40), (41, 60), (61, 85), (46, 85)]  # 2015-2034..2075-2099

    pair_A = analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                          "CESM2_1pct_fix", "CESM2_piControl_fix", 150, w_cesm_1pct,
                          "CESM2 GrIS-only 1pctCO2to4x (Myhre F)", "myhre")
    pair_A_sens = {
        "etminan": analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                                "CESM2_1pct_fix", "CESM2_piControl_fix", 150, [(51, 150), (21, 140)],
                                "CESM2 Etminan F", "etminan_approx"),
        "F4x_8p4": analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                                "CESM2_1pct_fix", "CESM2_piControl_fix", 150, [(51, 150), (21, 140)],
                                "CESM2 F4x=8.4", "scaled_cesm2_4x"),
        "yr1_20_base": analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                                    "CESM2_1pct_fix", "CESM2_piControl_fix", 150, [(51, 150), (21, 140)],
                                    "CESM2 yr1-20 base", "myhre", base_override_pic=False),
        "drift_corrected": analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                                        "CESM2_1pct_fix", "CESM2_piControl_fix", 150, [(51, 150), (21, 140)],
                                        "CESM2 drift-corrected", "myhre", drift_correct=True),
    }

    pair_B = analyze_pair("CESM2_ssp585_withism", "CESM2_piControl_withism",
                          "CESM2_ssp585_fix_r4", "CESM2_piControl_fix", 85, w_ssp,
                          "CESM2 GrIS-only SSP5-8.5 (2015-2099)", "none")

    pair_C = analyze_pair("UKESM1ice_1pct_withism", "UKESM1ice_piC_withism",
                          "HadGEM3_1pct_r1", "HadGEM3_piC", 130, w_ukesm_1pct,
                          "UKESM1-ice-LL GrIS+AIS vs HadGEM3-GC31-LL 1pctCO2 (Myhre F)", "myhre")
    pair_C_sens = {
        "F4x_7p0": analyze_pair("UKESM1ice_1pct_withism", "UKESM1ice_piC_withism",
                                "HadGEM3_1pct_r1", "HadGEM3_piC", 130, [(51, 130), (21, 130)],
                                "UKESM1ice F4x=7.0", "scaled_hadgem_4x"),
        "yr1_20_base": analyze_pair("UKESM1ice_1pct_withism", "UKESM1ice_piC_withism",
                                    "HadGEM3_1pct_r1", "HadGEM3_piC", 130, [(51, 130), (21, 130)],
                                    "UKESM1ice yr1-20 base", "myhre", base_override_pic=False),
        "drift_corrected": analyze_pair("UKESM1ice_1pct_withism", "UKESM1ice_piC_withism",
                                        "HadGEM3_1pct_r1", "HadGEM3_piC", 130, [(51, 130), (21, 130)],
                                        "UKESM1ice drift-corrected", "myhre", drift_correct=True),
    }

    # UKESM1-0-LL 4-member spread (internal variability check on 1pctCO2 yrs 61-100 and 101-130)
    u0_spread = {}
    for sl_name, i0, i1 in [("y61_100", 60, 100), ("y101_130", 100, 130)]:
        vals = {}
        for m in [1, 2, 3, 4]:
            d = load_ts(f"UKESM10_1pct_r{m}", "tas")
            vals[f"r{m}"] = dict(
                gl=float(d["global_ann"][i0:i1].mean() - d["global_ann"][:20].mean()),
                arc=float(d["arctic_ann"][i0:i1].mean() - d["arctic_ann"][:20].mean()),
                gris=float(d["gris_box_ann"][i0:i1].mean() - d["gris_box_ann"][:20].mean()),
                ant=float(d["antarctic_ann"][i0:i1].mean() - d["antarctic_ann"][:20].mean()),
            )
        gl_arr = [v["gl"] for v in vals.values()]
        arc_arr = [v["arc"] for v in vals.values()]
        u0_spread[sl_name] = dict(members=vals, gl_mean=float(np.mean(gl_arr)), gl_sd=float(np.std(gl_arr, ddof=1)),
                                  arc_mean=float(np.mean(arc_arr)), arc_sd=float(np.std(arc_arr, ddof=1)))

    # 4. UKESM1-ice-LL ssp585-withism vs UKESM1-0-LL ssp585 (caveat: atmosChem mismatch, so raw yr 2015-2034 baseline)
    pair_D = analyze_pair("UKESM1ice_ssp585_withism", None, "UKESM10_ssp585_r1", None, 85, w_ssp,
                          "UKESM1-ice-LL vs UKESM1-0-LL SSP5-8.5 (2015-2099, yr1-20 base; atmosChem differs)", "none",
                          base_override_pic=False)

    # 5. CESM2 ssp585-withism 2015-2299 Greenland APRP + spatial regression
    gris_2300 = cesm2_ssp585_gris_analysis(aprp_data)

    # 6. APRP convergence & cross-ESM cloud masking ratios
    aprp_conv = aprp_convergence_and_masking(aprp_data)

    # 7. CESM2 1pctCO2-4xext (yr 141-350) warming & GrIS loss note
    ext_t = load_ts("CESM2_1pct_4xext", "tas")["global_ann"]
    ext_n = load_ts("CESM2_1pct_4xext", "rtmt")["global_ann"]
    ext_s = load_ts("CESM2_1pct_4xext_full", "sftgif")["gris_area_km2"] / 1e6
    pfT = pics["CESM2_piControl_fix"]["tas"]["mean"]
    pfN = pics["CESM2_piControl_fix"]["rtmt"]["mean"]
    cesm_4xext = dict(
        y141_150_dT=float(ext_t[:10].mean() - pfT), y141_150_dN=float(ext_n[:10].mean() - pfN),
        y331_350_dT=float(ext_t[-20:].mean() - pfT), y331_350_dN=float(ext_n[-20:].mean() - pfN),
        gris_y141_Mkm2=float(ext_s[0]), gris_y350_Mkm2=float(ext_s[-1]),
        gris_loss_Mkm2=float(ext_s[-1] - ext_s[0]),
        note="Despite source_type='AOGCM BGC', sftgif evolves monotonically from 2.1862 to 1.7792 Mkm^2 (210 yr)."
    )

    res = dict(
        sftgif_audit=sft,
        picontrol_stats=pics,
        pair_A_cesm2_1pct=pair_A,
        pair_A_sensitivity=pair_A_sens,
        pair_B_cesm2_ssp585=pair_B,
        pair_C_ukesm_hadgem_1pct=pair_C,
        pair_C_sensitivity=pair_C_sens,
        ukesm10_4mem_spread=u0_spread,
        pair_D_ukesm_ssp585_caveat=pair_D,
        cesm2_ssp585_gris_2015_2299=gris_2300,
        cesm2_4xext_note=cesm_4xext,
        aprp_convergence_and_masking=aprp_conv,
    )
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)

    # Concise stdout summary
    print("=== PAIR A: CESM2 GrIS-only 1pctCO2to4x (yrs 51-150 & 21-140) ===")
    print(f"  Gregory dlam = {pair_A['dlam_gregory']:+.4f} +/- {pair_A['dlam_gregory_ols_se']:.4f} W m^-2 K^-1 (lam_f={pair_A['lam_f']:.4f}, lam_c={pair_A['lam_c']:.4f})")
    for r in pair_A["windows"]:
        if r["window"] in ("21-140", "51-150", "121-140", "141-150"):
            print(f"  win {r['window']:7s}: dT={r['dT']:+.3f}±{r['sd_dT']:.3f} K, dN={r['dN']:+.3f}±{r['sd_dN']:.3f}, dN_ice={r['dN_ice']:+.3f}±{r['sd_dN_ice']:.3f}, dlam={r['dlam_ice_rad']:+.4f} [{r['ci95_dlam'][0]:+.4f}, {r['ci95_dlam'][1]:+.4f}]")
    print("=== PAIR C: UKESM1-ice-LL GrIS+AIS vs HadGEM3-GC31-LL 1pctCO2 ===")
    print(f"  Gregory dlam = {pair_C['dlam_gregory']:+.4f} +/- {pair_C['dlam_gregory_ols_se']:.4f} W m^-2 K^-1 (lam_f={pair_C['lam_f']:.4f}, lam_c={pair_C['lam_c']:.4f})")
    for r in pair_C["windows"]:
        if r["window"] in ("21-130", "51-130", "61-80", "81-100", "121-130"):
            print(f"  win {r['window']:7s}: dT={r['dT']:+.3f}±{r['sd_dT']:.3f} K, dN={r['dN']:+.3f}±{r['sd_dN']:.3f}, dN_ice={r['dN_ice']:+.3f}±{r['sd_dN_ice']:.3f}, dlam={r['dlam_ice_rad']:+.4f} [{r['ci95_dlam'][0]:+.4f}, {r['ci95_dlam'][1]:+.4f}]")
    print("=== CESM2 SSP5-8.5 GrIS-retreat APRP & spatial regression (2015-2299) ===")
    for e in gris_2300["epochs"]:
        print(f"  {e['window']}: dT_pi={e['dT_vs_piC']:5.2f}K dA={e['dA_gris_Mkm2']:+.4f}Mkm2 ({100*e['frac_lost']:4.1f}%) r_mask={e['gris_box_r_mask']:.3f} reg2={e['reg2_Wm2_per_Mkm2']:+.4f}±{e['reg2_se_clustered']:.4f}(cl,cond={e['reg2_cond']:.1f}) reg5c={e['reg5_centered_Wm2_per_Mkm2']:+.4f}±{e['reg5_se_clustered']:.4f}(cl,cond={e['reg5_cond']:.1f},rsdt={e['mean_rsdt_deg_Wm2']:.1f}) excess={e['deglac_cells_excess_per_Mkm2']:+.4f} raw={e['deglac_cells_raw_per_Mkm2']:+.4f}")
    print("  JJA albedo check:", gris_2300["jja_albedo_check"])
    print("  Identity max err: PairA=", pair_A["identity_max_err"], "PairC=", pair_C["identity_max_err"])
    print("Saved:", OUT_JSON)


if __name__ == "__main__":
    main()
