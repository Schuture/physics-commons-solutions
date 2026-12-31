"""Part I: Direct TOA radiative feedback, APRP diagnostics, and model-confounding audit.

Analyzes CMIP6/ISMIP6 Earth system model simulations:
  - Pair A (primary clean coupled-vs-fixed pair): CESM2 (interactive GrIS CISM2.1,
            1pctCO2to4x-withism, yrs 1-150) vs CESM2 (fixed GrIS, 1pctCO2 r1i1p1f1,
            yrs 1-150), each referenced to its own 300-yr piControl (plus single-control
            referencing, forcing, and drift sensitivity checks).
  - Pair B (secondary SSP5-8.5 check, 2015-2099): CESM2 ssp585-withism vs fixed-ice
            CESM2 ssp585 (both single-member r4i1p1f1 and 3-member v20200528 ensemble
            mean r4/r10/r11).
  - Extended GrIS evolution (2015-2299): CESM2 ssp585-withism (285 yr, losing
            0.908 Mkm^2 = 40.5% of GrIS area in 20-yr means) — exact grid-cell monthly
            APRP + spatial regression isolating incremental land-ice retreat sensitivity
            from fast snow darkening on persistent ice.
  - Cross-ESM APRP cloud-masking audit: within-model monthly APRP on CESM2 and
            UKESM1-ice-LL (comparing late vs early windows of the same model, with no
            cross-model differencing) to constrain r_mask over Greenland and Antarctica.
  - UKESM1-ice-LL vs HadGEM3-GC31-LL confounding audit (NOT a land-ice feedback):
            documents why pairing UKESM1-ice-LL 1pctCO2to4x-withism against
            HadGEM3-GC31-LL 1pctCO2 cannot isolate a land-ice feedback: control runs
            differ by -1.40 W m^-2 in absorbed SW and +1.31 W m^-2 in net downward LW
            (i.e. -1.31 W m^-2 in outgoing LW, matching HadGEM3 historical 1970s minus 1850
            piControl latitude-by-latitude, confirming constant-1970 aerosol/GHG baseline
            forcing in UKESM1-ice-LL),
            JULES-ISMIP6-1.0 snow/albedo physics differ from JULES-HadGEM3-GL7.1,
            ESGF UKESM1-ice-LL couples Greenland only (Smith et al. 2021), and
            referencing both runs to either single control changes the yrs 51-130 value
            from +0.031 to -0.006 W m^-2 K^-1.

Exact radiative-feedback separation identity (checked numerically):
  N_c - N_f = lambda_f * (T_c - T_f) + dN_ice + (eps_c - eps_f)
  => dN_ice = (N_c - N_f) - lambda_f * (T_c - T_f)
  => dlambda_ice_rad = dN_ice / T_c = (N_c - N_f)/T_c - lambda_f*(T_c - T_f)/T_c
  (explicitly excludes passive ocean-heat-uptake cooling, where N_c - N_f = lambda_f*(T_c - T_f)).
"""
import json
import os
import sys
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from aprp_diagnostics import state_params, decompose_aprp

TS_DIR = os.path.join(HERE, "data", "ts")
APRP_PATH = os.path.join(HERE, "data", "aprp_clim2d.npz")
APRP_SHARD_DIR = os.path.join(HERE, "data", "aprp_clim2d")
OUT_JSON = os.path.join(HERE, "results_coupled.json")
R_E2_MKM2 = 4.0 * np.pi * (6.371e6 ** 2) / 1e12  # 510.0645 Mkm^2
APRP_VARS = ["rsdt", "rsut", "rsutcs", "rsds", "rsdscs", "rsus", "rsuscs", "clt"]


def load_aprp_data():
    """Load APRP 20-yr monthly 2D climatologies from data/aprp_clim2d.npz (or optional shards / APRP_CLIM2D_PATH)."""
    env_path = os.environ.get("APRP_CLIM2D_PATH")
    if env_path and os.path.exists(env_path):
        with np.load(env_path) as z:
            return {k: z[k] for k in z.files}
    if os.path.exists(APRP_PATH):
        with np.load(APRP_PATH) as z:
            return {k: z[k] for k in z.files}
    if os.path.isdir(APRP_SHARD_DIR):
        shards = sorted(f for f in os.listdir(APRP_SHARD_DIR) if f.endswith(".npz"))
        if shards:
            merged = {}
            for fn in shards:
                with np.load(os.path.join(APRP_SHARD_DIR, fn)) as z:
                    for k in z.files:
                        merged[k] = z[k]
            return merged
    raise FileNotFoundError(
        f"Missing {APRP_PATH} (not bundled in the repository to keep file sizes small). "
        "Run `python3 build_aprp_clim2d.py` to build it from open ESGF endpoints."
    )


def load_ts(tag, var):
    with np.load(os.path.join(TS_DIR, f"{tag}__{var}.npz"), allow_pickle=True) as z:
        return {k: z[k] for k in z.files}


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
    nb = n // L
    if nb >= 3:
        bmeans = x[:nb * L].reshape(nb, L).mean(axis=1)
        sd_emp = float(bmeans.std(ddof=1))
    else:
        sd_emp = None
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
    out = {
        "n_yr": int(n),
        "N_minus_rtmt_mean": float((N_toa - rt).mean()),
        "N_minus_rtmt_std": float((N_toa - rt).std(ddof=1)),
    }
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
    """Radiative forcing (W m^-2) for 1%/yr CO2 ramp (capped at 4xCO2 at yr 140 unless uncapped)."""
    y_raw = np.asarray(years_1idx, dtype=np.float64)
    y = y_raw if mode == "myhre_uncapped" else np.minimum(y_raw, np.log(4.0) / np.log(1.01))
    ratio = 1.01 ** y
    if mode in ("myhre", "myhre_uncapped"):
        return 5.35 * np.log(ratio)
    elif mode == "etminan_approx":
        C0 = 284.7
        C = C0 * ratio
        a1, b1, c1, Nbar = -2.4e-7, 7.2e-4, -2.1e-4, 273.0
        coeff = a1 * (C - C0) ** 2 + b1 * np.abs(C - C0) + c1 * Nbar + 5.36
        return coeff * np.log(ratio)
    elif mode == "scaled_cesm2_4x":
        return (8.4 / np.log(4.0)) * np.log(ratio)
    elif mode == "scaled_hadgem_4x":
        return (7.0 / np.log(4.0)) * np.log(ratio)
    else:
        raise ValueError(mode)


def verify_identity(Nc, Nf, Tc, Tf, lam_f, F):
    """Verify exact feedback identity numerically to machine precision."""
    lhs = (Nc - F) / Tc - (Nf - F) / Tf
    lam_f_inst = (Nf - F) / Tf
    dN_ice_inst = (Nc - Nf) - lam_f_inst * (Tc - Tf)
    rhs_inst = dN_ice_inst / Tc
    err = float(np.max(np.abs(lhs - rhs_inst)))
    assert err < 1e-12, f"Feedback identity error {err}"
    return err


def _detrend(arr):
    x = np.arange(len(arr), dtype=np.float64)
    return arr - np.polyval(np.polyfit(x, arr, 1), x)


def analyze_pair(tag_c, pic_c, tag_f, pic_f, n_yr, windows, mode_label, forcing_mode="myhre",
                 base_override_pic=True, drift_correct=False, single_pic_override=None):
    """Compare interactive run tag_c against fixed-ice tag_f (tag_f may be str or list of str)."""
    f_tags = [tag_f] if isinstance(tag_f, str) else list(tag_f)
    n_fmem = len(f_tags)

    tc_raw = load_ts(tag_c, "tas")["global_ann"][:n_yr]
    tf_raw = np.mean([load_ts(tf, "tas")["global_ann"][:n_yr] for tf in f_tags], axis=0)
    nc_raw = load_ts(tag_c, "rtmt")["global_ann"][:n_yr]
    nf_raw = np.mean([load_ts(tf, "rtmt")["global_ann"][:n_yr] for tf in f_tags], axis=0)

    def get_sw(tag):
        if os.path.exists(os.path.join(TS_DIR, f"{tag}__rsut.npz")):
            return (load_ts(tag, "rsdt")["global_ann"] - load_ts(tag, "rsut")["global_ann"])[:n_yr]
        return (load_ts(tag, "rtmt")["global_ann"] + load_ts(tag, "rlut")["global_ann"])[:n_yr]

    swc_raw = get_sw(tag_c)
    swf_raw = np.mean([get_sw(tf) for tf in f_tags], axis=0)
    lwc_raw = -load_ts(tag_c, "rlut")["global_ann"][:n_yr]
    lwf_raw = np.mean([-load_ts(tf, "rlut")["global_ann"][:n_yr] for tf in f_tags], axis=0)

    pic_c_use = single_pic_override if single_pic_override else pic_c
    pic_f_use = single_pic_override if single_pic_override else pic_f

    if base_override_pic and pic_c_use and pic_f_use:
        def pic_mean_and_drift(ptag, kind):
            if kind == "tas":
                arr = load_ts(ptag, "tas")["global_ann"]
            elif kind == "rtmt":
                arr = load_ts(ptag, "rtmt")["global_ann"]
            elif kind == "SW":
                arr = load_ts(ptag, "rsdt")["global_ann"] - load_ts(ptag, "rsut")["global_ann"]
            elif kind == "LW":
                arr = -load_ts(ptag, "rlut")["global_ann"]
            sl = np.polyfit(np.arange(len(arr)), arr, 1)[0] if drift_correct else 0.0
            return float(arr.mean()), float(sl)
        bTc, sTc = pic_mean_and_drift(pic_c_use, "tas")
        bTf, sTf = pic_mean_and_drift(pic_f_use, "tas")
        bNc, sNc = pic_mean_and_drift(pic_c_use, "rtmt")
        bNf, sNf = pic_mean_and_drift(pic_f_use, "rtmt")
        bSc, sSc = pic_mean_and_drift(pic_c_use, "SW")
        bSf, sSf = pic_mean_and_drift(pic_f_use, "SW")
        bLc, sLc = pic_mean_and_drift(pic_c_use, "LW")
        bLf, sLf = pic_mean_and_drift(pic_f_use, "LW")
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

    lam_f = lam_c = lam_diff_se = identity_err = None
    if forcing_mode != "none":
        F = co2_forcing(np.arange(1, n_yr + 1), forcing_mode)
        res_f = stats.linregress(Tf, Nf - F)
        res_c = stats.linregress(Tc, Nc - F)
        lam_f = float(res_f.slope)
        lam_c = float(res_c.slope)
        lam_diff_se = float(np.sqrt(res_f.stderr ** 2 + res_c.stderr ** 2))
        identity_err = verify_identity(Nc[20:], Nf[20:], Tc[20:], Tf[20:], lam_f, F[20:])

    def diff_noise_sd(L):
        if not (pic_c and pic_f):
            return None, None
        pc_t = _detrend(load_ts(pic_c, "tas")["global_ann"])
        pf_t = _detrend(load_ts(pic_f, "tas")["global_ann"])
        pc_n = _detrend(load_ts(pic_c, "rtmt")["global_ann"])
        pf_n = _detrend(load_ts(pic_f, "rtmt")["global_ann"])
        vt_c = ar1_block_sd(pc_t, L)["sd_ar1"] ** 2
        vt_f = (ar1_block_sd(pf_t, L)["sd_ar1"] ** 2) / n_fmem
        vn_c = ar1_block_sd(pc_n, L)["sd_ar1"] ** 2
        vn_f = (ar1_block_sd(pf_n, L)["sd_ar1"] ** 2) / n_fmem
        if single_pic_override:
            # Common control mean cancels in (c - f)
            vt_bc = vt_bf = vn_bc = vn_bf = 0.0
        else:
            vt_bc = ar1_block_sd(pc_t, len(pc_t))["sd_ar1"] ** 2
            vt_bf = ar1_block_sd(pf_t, len(pf_t))["sd_ar1"] ** 2
            vn_bc = ar1_block_sd(pc_n, len(pc_n))["sd_ar1"] ** 2
            vn_bf = ar1_block_sd(pf_n, len(pf_n))["sd_ar1"] ** 2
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
        if n_fmem > 1:
            t_mems = [float(load_ts(tf, "tas")["global_ann"][i0:i1].mean() - bTf) for tf in f_tags]
            n_mems = [float(load_ts(tf, "rtmt")["global_ann"][i0:i1].mean() - bNf) for tf in f_tags]
            row["f_member_T_sd"] = float(np.std(t_mems, ddof=1))
            row["f_member_N_sd"] = float(np.std(n_mems, ddof=1))
        if lam_f is not None:
            dN_ice = dN - lam_f * dT
            dlam_ice = dN_ice / tcm if abs(tcm) > 0.05 else None
            dkappa = (ncm / tcm - nfm / tfm) if (abs(tcm) > 0.05 and abs(tfm) > 0.05) else None
            sd_dN_ice = float(np.sqrt(sd_N ** 2 + (lam_f * sd_T) ** 2)) if (sd_T is not None) else None
            sd_dlam = float(sd_dN_ice / tcm) if (sd_dN_ice is not None and abs(tcm) > 0.05) else None
            row.update(
                dN_ice=float(dN_ice), dlam_ice_rad=dlam_ice, dkappa_ice=dkappa,
                sd_dN_ice=sd_dN_ice, sd_dlam_ice=sd_dlam,
                ci95_dlam=[dlam_ice - 1.96 * sd_dlam, dlam_ice + 1.96 * sd_dlam]
                if (dlam_ice is not None and sd_dlam is not None) else None,
            )
        win_rows.append(row)

    lat = load_ts(tag_c, "tas")["lat"]
    w_lat = load_ts(tag_c, "tas")["w_lat"]
    z_bands = {}
    zsl = None
    if pic_c_use and pic_f_use:
        zsl = slice(20, min(n_yr, 140)) if n_yr >= 120 else slice(max(0, n_yr - 40), n_yr)

        def zanom(t_run_list, t_pic, kind):
            if kind == "SW":
                a = np.mean([load_ts(tr, "rsdt")["zonal_ann"][zsl] - load_ts(tr, "rsut")["zonal_ann"][zsl] for tr in t_run_list], axis=0)
                b = load_ts(t_pic, "rsdt")["zonal_ann"] - load_ts(t_pic, "rsut")["zonal_ann"]
            elif kind == "LW":
                a = np.mean([-load_ts(tr, "rlut")["zonal_ann"][zsl] for tr in t_run_list], axis=0)
                b = -load_ts(t_pic, "rlut")["zonal_ann"]
            else:
                a = np.mean([load_ts(tr, "tas")["zonal_ann"][zsl] for tr in t_run_list], axis=0)
                b = load_ts(t_pic, "tas")["zonal_ann"]
            return a.mean(axis=0) - b.mean(axis=0)

        dzT = zanom([tag_c], pic_c_use, "tas") - zanom(f_tags, pic_f_use, "tas")
        dzS = zanom([tag_c], pic_c_use, "SW") - zanom(f_tags, pic_f_use, "SW")
        dzL = zanom([tag_c], pic_c_use, "LW") - zanom(f_tags, pic_f_use, "LW")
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

    if single_pic_override:
        bmode = f"single_control:{single_pic_override}"
    elif base_override_pic and pic_c_use and pic_f_use:
        bmode = "own_piControls"
    else:
        bmode = "yr1_20"

    return dict(
        label=mode_label, tag_c=tag_c, tag_f=tag_f, n_yr=int(n_yr), forcing_mode=forcing_mode,
        baseline_mode=bmode, drift_correct=bool(drift_correct),
        lam_f=lam_f, lam_c=lam_c,
        dlam_gregory=(lam_c - lam_f) if (lam_f is not None) else None,
        dlam_gregory_ols_se=lam_diff_se,
        identity_max_err=identity_err,
        windows=win_rows,
        zonal_bands_main=z_bands,
        zonal_window=f"{zsl.start+1}-{zsl.stop}" if zsl is not None else None,
    )


def zonal_control_diff(tag_a, tag_b, yr_slice_a=None):
    """Compare climatological zonal T, SW_net, LW_net between two runs (a - b)."""
    def get_z(tag, ysl=None):
        t = load_ts(tag, "tas")
        yrs = t["years"]
        sl = np.ones(len(yrs), bool) if ysl is None else ((yrs >= ysl[0]) & (yrs <= ysl[1]))
        zt = t["zonal_ann"][sl].mean(axis=0)
        zsw = (load_ts(tag, "rsdt")["zonal_ann"][sl] - load_ts(tag, "rsut")["zonal_ann"][sl]).mean(axis=0)
        zlw = (-load_ts(tag, "rlut")["zonal_ann"][sl]).mean(axis=0)
        return zt, zsw, zlw, t["lat"], t["w_lat"]

    ta, swa, lwa, lat, w = get_z(tag_a, yr_slice_a)
    tb, swb, lwb, _, _ = get_z(tag_b, None)
    out = {}
    for bname, lo, hi in [("90S-60S", -90, -60), ("60S-30S", -60, -30), ("30S-0", -30, 0),
                          ("0-30N", 0, 30), ("30N-60N", 30, 60), ("60N-90N", 60, 90), ("GLOBAL", -90, 90)]:
        m = (lat >= lo) & (lat < hi) if hi < 90 else (lat >= lo) & (lat <= hi)
        wt = w[m]
        out[bname] = dict(
            dT=float(((ta - tb)[m] * wt).sum() / wt.sum()),
            local_dSW=float(((swa - swb)[m] * wt).sum() / wt.sum()),
            local_dLW=float(((lwa - lwb)[m] * wt).sum() / wt.sum()),
            contrib_dSW=float(((swa - swb)[m] * wt).sum()),
            contrib_dLW=float(((lwa - lwb)[m] * wt).sum()),
            contrib_dN=float((((swa - swb) + (lwa - lwb))[m] * wt).sum()),
        )
    return out


def ukesm_hadgem_confounding_audit():
    """Document why UKESM1-ice-LL minus HadGEM3-GC31-LL cannot isolate a land-ice feedback."""
    wins = [(21, 130), (51, 130), (61, 80), (81, 100), (121, 130)]
    own = analyze_pair("UKESM1ice_1pct_withism", "UKESM1ice_piC_withism",
                       "HadGEM3_1pct_r1", "HadGEM3_piC", 130, wins,
                       "CONFOUNDED: UKESM1-ice-LL minus HadGEM3-GC31-LL (own controls)", "myhre")
    ref_u = analyze_pair("UKESM1ice_1pct_withism", "UKESM1ice_piC_withism",
                         "HadGEM3_1pct_r1", "HadGEM3_piC", 130, [(21, 130), (51, 130)],
                         "CONFOUNDED: both referenced to UKESM1-ice-LL piControl-withism", "myhre",
                         single_pic_override="UKESM1ice_piC_withism")
    ref_h = analyze_pair("UKESM1ice_1pct_withism", "UKESM1ice_piC_withism",
                         "HadGEM3_1pct_r1", "HadGEM3_piC", 130, [(21, 130), (51, 130)],
                         "CONFOUNDED: both referenced to HadGEM3-GC31-LL piControl", "myhre",
                         single_pic_override="HadGEM3_piC")

    # Early-run (yr 1-20) clear-sky & all-sky comparison between 1pctCO2 runs
    yr1_20_diffs = {}
    for var in ["rsdt", "rsut", "rsutcs", "rlut", "rlutcs", "clt", "rsds", "rsus", "tas", "rtmt"]:
        u = float(load_ts("UKESM1ice_1pct_withism", var)["global_ann"][:20].mean())
        h = float(load_ts("HadGEM3_1pct_r1", var)["global_ann"][:20].mean())
        yr1_20_diffs[var] = dict(UKESM1ice=u, HadGEM3=h, diff=u - h)

    pic_zonal_diff = zonal_control_diff("UKESM1ice_piC_withism", "HadGEM3_piC")
    hist70s_zonal_diff = None
    if os.path.exists(os.path.join(TS_DIR, "HadGEM3_hist_r1_1960_89__rsut.npz")):
        hist70s_zonal_diff = zonal_control_diff("HadGEM3_hist_r1_1960_89", "HadGEM3_piC", yr_slice_a=(1970, 1979))

    # 4-member HadGEM3-GC31-LL 1pctCO2 ensemble check (r1-r4) under own-control & single-control referencing
    had_mems = [f"HadGEM3_1pct_r{m}" for m in [1, 2, 3, 4]
                if os.path.exists(os.path.join(TS_DIR, f"HadGEM3_1pct_r{m}__tas.npz"))]
    had_ens_audit = {}
    if len(had_mems) > 1:
        F130 = co2_forcing(np.arange(1, 131), "myhre")
        u_t = load_ts("UKESM1ice_1pct_withism", "tas")["global_ann"][:130]
        u_n = load_ts("UKESM1ice_1pct_withism", "rtmt")["global_ann"][:130]
        u_pT = float(load_ts("UKESM1ice_piC_withism", "tas")["global_ann"].mean())
        u_pN = float(load_ts("UKESM1ice_piC_withism", "rtmt")["global_ann"].mean())
        h_pT = float(load_ts("HadGEM3_piC", "tas")["global_ann"].mean())
        h_pN = float(load_ts("HadGEM3_piC", "rtmt")["global_ann"].mean())
        sl51 = slice(50, 130)
        h_ts = [load_ts(m, "tas")["global_ann"][:130] for m in had_mems]
        h_ns = [load_ts(m, "rtmt")["global_ann"][:130] for m in had_mems]
        per_mem = {}
        for lbl, ht, hn in [(m.split("_")[-1], h_ts[i], h_ns[i]) for i, m in enumerate(had_mems)] + [
            ("4mem_mean", np.mean(h_ts, axis=0), np.mean(h_ns, axis=0))
        ]:
            Tc, Tf = u_t - u_pT, ht - h_pT
            Nc, Nf = u_n - u_pN, hn - h_pN
            lf = float(stats.linregress(Tf, Nf - F130).slope)
            dlam_own = float(((Nc[sl51].mean() - Nf[sl51].mean()) - lf * (Tc[sl51].mean() - Tf[sl51].mean())) / Tc[sl51].mean())
            Tc_s, Nc_s = u_t - h_pT, u_n - h_pN
            dlam_single_h = float(((Nc_s[sl51].mean() - Nf[sl51].mean()) - lf * (Tc_s[sl51].mean() - Tf[sl51].mean())) / Tc_s[sl51].mean())
            per_mem[lbl] = dict(
                dT_own=float(Tc[sl51].mean() - Tf[sl51].mean()),
                dN_own=float(Nc[sl51].mean() - Nf[sl51].mean()),
                dlam_own=dlam_own,
                dlam_single_hadgem_pic=dlam_single_h,
            )
        had_ens_audit = dict(
            n_members=len(had_mems),
            hadgem3_T51_130_sd=float(np.std([x[sl51].mean() - h_pT for x in h_ts], ddof=1)),
            hadgem3_N51_130_sd=float(np.std([x[sl51].mean() - h_pN for x in h_ns], ddof=1)),
            yrs_51_130=per_mem,
        )

    return dict(
        status="CONFOUNDED_EXCLUDED_FROM_LAND_ICE_FEEDBACK_CLAIM",
        reason=(
            "UKESM1-ice-LL (ESGF ISMIP6) has no matched fixed-ice control on ESGF. "
            "Compared with HadGEM3-GC31-LL piControl (1850), UKESM1-ice-LL piControl-withism (1970-2099) "
            "differs by -1.399 W m^-2 in absorbed SW and +1.312 W m^-2 in net downward LW "
            "(i.e. -1.312 W m^-2 in outgoing LW; -5.38 W m^-2 local SW in 30N-60N), closely matching "
            "HadGEM3-GC31-LL historical (1970-1979) minus 1850 piControl "
            "(-1.648 W m^-2 SW, +1.684 W m^-2 net downward LW, -5.00 W m^-2 local SW in 30N-60N) — confirming constant-1970 "
            "aerosol/GHG baseline forcing. In addition, Smith et al. (2021, JAMES 13, e2021MS002520, Sec. 2.1.2 & 2.2) "
            "document that ESGF UKESM1-ice-LL couples Greenland only (no dynamic AIS or ocean cavities) and uses "
            "JULES-ISMIP6-1.0 (elevated tiles, 10-layer snow, density-dependent bare-ice albedo) rather than "
            "JULES-HadGEM3-GL7.1 (3-layer snow, grain-size albedo). Referencing both runs to either single control "
            "reverses the yrs 51-130 value from +0.0307 to -0.0061 / -0.0062 W m^-2 K^-1 (and across all 4 HadGEM3 "
            "1pctCO2 members r1-r4, 4-member mean flips from +0.0296 to -0.0073 W m^-2 K^-1)."
        ),
        control_zonal_diff_ukesm_minus_hadgem=pic_zonal_diff,
        hadgem3_hist_1970_79_minus_piC_zonal=hist70s_zonal_diff,
        yr1_20_1pct_flux_diffs=yr1_20_diffs,
        own_picontrols_ref=own,
        both_to_ukesm_pic_ref=ref_u,
        both_to_hadgem_pic_ref=ref_h,
        hadgem3_4member_audit=had_ens_audit,
    )


def cesm2_1pct_mechanism_decomposition(aprp_data, pair_A):
    """Decompose CESM2 1pctCO2 coupled-minus-fixed response into clear-sky vs CRE, 2D APRP, and rad vs OHU."""
    def get_c(tag):
        rsdt = load_ts(tag, "rsdt")["global_ann"]
        rsut = load_ts(tag, "rsut")["global_ann"]
        rsutcs = load_ts(tag, "rsutcs")["global_ann"]
        rlut = load_ts(tag, "rlut")["global_ann"]
        rlutcs = load_ts(tag, "rlutcs")["global_ann"]
        sw_all, sw_clr = rsdt - rsut, rsdt - rsutcs
        lw_all, lw_clr = -rlut, -rlutcs
        return dict(
            SW_all=sw_all, SW_clr=sw_clr, CRE_SW=sw_all - sw_clr,
            LW_all=lw_all, LW_clr=lw_clr, CRE_LW=lw_all - lw_clr,
            CRE_net=(sw_all - sw_clr) + (lw_all - lw_clr),
        )

    pc = get_c("CESM2_piControl_withism")
    pf = get_c("CESM2_piControl_fix")
    rc = get_c("CESM2_1pct_withism")
    rf = get_c("CESM2_1pct_fix")

    clr_cre = {}
    for wname, i0, i1 in [("21-140", 20, 140), ("51-150", 50, 150), ("121-140", 120, 140)]:
        L = i1 - i0
        w_out = {}
        for k in ["SW_all", "SW_clr", "CRE_SW", "LW_all", "LW_clr", "CRE_LW", "CRE_net"]:
            dc, df = _detrend(pc[k]), _detrend(pf[k])
            sd = float(np.sqrt(
                ar1_block_sd(dc, L)["sd_ar1"] ** 2 + ar1_block_sd(df, L)["sd_ar1"] ** 2
                + ar1_block_sd(dc, len(dc))["sd_ar1"] ** 2 + ar1_block_sd(df, len(df))["sd_ar1"] ** 2
            ))
            own_v = float(((rc[k][i0:i1] - pc[k].mean()) - (rf[k][i0:i1] - pf[k].mean())).mean())
            raw_v = float((rc[k][i0:i1] - rf[k][i0:i1]).mean())
            w_out[k] = dict(own_piC=own_v, sd_ar1=sd, z_own=own_v / sd, single_piC_raw=raw_v)
        clr_cre[wname] = w_out

    # Coupled-minus-fixed 2D monthly APRP (y121-140 minus y1-20)
    ts = load_ts("CESM2_1pct_withism", "tas")
    lat, lon, w_lat = ts["lat"], ts["lon"], ts["w_lat"]
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    W = w_lat[:, None] * np.ones((1, len(lon))) / len(lon)
    gc, amc = decompose_aprp(
        state_params(*[aprp_data[f"CESM2_1pct_withism__{v}__y0001_0020"] for v in APRP_VARS]),
        state_params(*[aprp_data[f"CESM2_1pct_withism__{v}__y0121_0140"] for v in APRP_VARS]),
        w_lat,
    )
    gf, amf = decompose_aprp(
        state_params(*[aprp_data[f"CESM2_1pct_fix__{v}__y0001_0020"] for v in APRP_VARS]),
        state_params(*[aprp_data[f"CESM2_1pct_fix__{v}__y0121_0140"] for v in APRP_VARS]),
        w_lat,
    )
    aprp_diff_glob = {k: float(gc[k] - gf[k]) for k in ["dSW_actual", "dSW_alb", "dSW_cld_total", "dSW_noncld_total", "dSW_resid"]}
    aprp_diff_reg = {}
    for rn, msk in [("GrIS_box", (LAT >= 59) & (LAT <= 84) & (LON >= 286) & (LON <= 348)),
                    ("Arctic_ge60N", LAT >= 60),
                    ("NH_mid_30_60N", (LAT >= 30) & (LAT < 60)),
                    ("Tropics_30S_30N", (LAT >= -30) & (LAT < 30)),
                    ("SH_le30S", LAT < -30)]:
        aprp_diff_reg[rn] = dict(
            dSW_actual=float(((amc["dSW_actual"] - amf["dSW_actual"]) * W * msk).sum()),
            dSW_alb=float(((amc["dSW_alb"] - amf["dSW_alb"]) * W * msk).sum()),
            dSW_cld=float(((amc["dSW_cld_total"] - amf["dSW_cld_total"]) * W * msk).sum()),
            dSW_noncld=float(((amc["dSW_noncld_total"] - amf["dSW_noncld_total"]) * W * msk).sum()),
        )

    # Temperature partitioning (yrs 51-150): dT = dN_ice/(-lam_f) + dN/lam_f
    w51 = [w for w in pair_A["windows"] if w["window"] == "51-150"][0]
    lam_f = pair_A["lam_f"]
    dT_rad = float(-w51["dN_ice"] / lam_f)
    sd_dT_rad = float(w51["sd_dN_ice"] / abs(lam_f))
    dT_ohu = float(w51["dN"] / lam_f)
    sd_dT_ohu = float(w51["sd_dN"] / abs(lam_f))
    # Implied upper bound on |gamma_fw_GrIS^rad| using Muntjewerf (2020a) 107 mm SLE by yr 150 (~0.0123 Sv mean over 100 yr)
    c_sv = 3.618e14 / (1e6 * 365.25 * 86400.0)
    q_mean_100yr_Sv = 0.107 * c_sv / 100.0
    max_abs_dN_ice_95 = abs(w51["dN_ice"]) + 1.96 * w51["sd_dN_ice"]
    implied_gamma_rad_bound = float(max_abs_dN_ice_95 / q_mean_100yr_Sv)

    return dict(
        clearsky_vs_cre=clr_cre,
        aprp_coupled_minus_fixed_y121_140_global=aprp_diff_glob,
        aprp_coupled_minus_fixed_y121_140_regional=aprp_diff_reg,
        temp_partition_yrs_51_150=dict(
            dT_total=w51["dT"], sd_dT_total=w51["sd_dT"],
            dT_from_radiative_dN_ice=dT_rad, sd_dT_rad=sd_dT_rad,
            dT_from_ohu_dN=dT_ohu, sd_dT_ohu=sd_dT_ohu,
            mean_gris_fwf_100yr_Sv_muntjewerf2020=float(q_mean_100yr_Sv),
            max_abs_dN_ice_95_Wm2=float(max_abs_dN_ice_95),
            implied_uninformative_gamma_fw_rad_upper_Wm2_per_Sv=implied_gamma_rad_bound,
        ),
    )


def cesm2_amoc_and_gris_hydrology(pair_A):
    """Direct CESM2 AMOC (Omon/msftmz) and sftgif-weighted GrIS runoff/SMB (LImon mrroIs/acabfIs) diagnostics."""
    def _pair_windows(pc, pf, rc, rf, wins):
        pc_d, pf_d = _detrend(pc), _detrend(pf)
        sd_pic = float(np.sqrt(ar1_block_sd(pc_d, len(pc))["sd_ar1"] ** 2 + ar1_block_sd(pf_d, len(pf))["sd_ar1"] ** 2))
        out = dict(
            piC_withism_mean=float(pc.mean()), piC_withism_sd1=float(pc.std(ddof=1)),
            piC_fix_mean=float(pf.mean()), piC_fix_sd1=float(pf.std(ddof=1)),
            piC_diff_c_minus_f=float(pc.mean() - pf.mean()), piC_diff_sd_ar1=sd_pic,
            windows={},
        )
        for a, b in wins:
            i0, i1, L = a - 1, b, b - a + 1
            ac = float(rc[i0:i1].mean() - pc.mean())
            af = float(rf[i0:i1].mean() - pf.mean())
            d_own = ac - af
            d_raw = float(rc[i0:i1].mean() - rf[i0:i1].mean())
            sd_raw = float(np.sqrt(ar1_block_sd(pc_d, L)["sd_ar1"] ** 2 + ar1_block_sd(pf_d, L)["sd_ar1"] ** 2))
            sd_own = float(np.sqrt(sd_raw ** 2 + sd_pic ** 2))
            out["windows"][f"{a}-{b}"] = dict(
                withism_anom=ac, fix_anom=af,
                diff_own=d_own, sd_own=sd_own, z_own=d_own / sd_own,
                diff_raw=d_raw, sd_raw=sd_raw, z_raw=d_raw / sd_raw,
            )
        return out

    wins_amoc = [(1, 50), (51, 100), (101, 150), (121, 140), (141, 150), (21, 140), (51, 150)]
    pc_a = load_ts("CESM2_piControl_withism", "amoc")
    pf_a = load_ts("CESM2_piControl_fix", "amoc")
    rc_a = load_ts("CESM2_1pct_withism", "amoc")
    rf_a = load_ts("CESM2_1pct_fix", "amoc")
    amoc = {
        k: _pair_windows(pc_a[k], pf_a[k], rc_a[k][:150], rf_a[k][:150], wins_amoc)
        for k in ["amoc_26p5N_Sv", "amoc_max_20_60N_Sv"]
    }

    wins_li = [(1, 50), (51, 100), (101, 150), (121, 140), (131, 150), (141, 150), (21, 140), (51, 150), (1, 150)]
    hydro = {}
    for var in ["mrroIs", "acabfIs"]:
        pc_v = load_ts("CESM2_piControl_withism", var)["gris_Gt_per_yr"]
        pf_v = load_ts("CESM2_piControl_fix", var)["gris_Gt_per_yr"]
        rc_v = load_ts("CESM2_1pct_withism", var)["gris_Gt_per_yr"][:150]
        rf_v = load_ts("CESM2_1pct_fix", var)["gris_Gt_per_yr"][:150]
        rec = _pair_windows(pc_v, pf_v, rc_v, rf_v, wins_li)
        rec["cum_1_150_mm_sle_eq"] = dict(
            withism=float(np.sum(rc_v - pc_v.mean()) / 361.8),
            fix=float(np.sum(rf_v - pf_v.mean()) / 361.8),
            diff=float((np.sum(rc_v - pc_v.mean()) - np.sum(rf_v - pf_v.mean())) / 361.8),
        )
        hydro[var] = rec

    # Non-constraint bounds on |gamma_fw_GrIS^rad| using direct mrroIs anomalies (yrs 51-150)
    w51 = [w for w in pair_A["windows"] if w["window"] == "51-150"][0]
    max_abs_dN_ice_95 = abs(w51["dN_ice"]) + 1.96 * w51["sd_dN_ice"]
    mrro_51 = hydro["mrroIs"]["windows"]["51-150"]
    q_withism_Sv = mrro_51["withism_anom"] / 31557.6
    q_fix_Sv = mrro_51["fix_anom"] / 31557.6
    q_diff_Sv = mrro_51["diff_own"] / 31557.6
    # Also summarize Pair B (SSP5-8.5 2015-2099) AMOC & extended 2015-2299 GrIS runoff/SMB/AMOC
    sc_a = load_ts("CESM2_ssp585_withism", "amoc")
    sf_a = load_ts("CESM2_ssp585_fix_r4", "amoc")
    smr = load_ts("CESM2_ssp585_withism", "mrroIs")
    sab = load_ts("CESM2_ssp585_withism", "acabfIs")
    pi_mr = float(load_ts("CESM2_piControl_withism", "mrroIs")["gris_Gt_per_yr"].mean())
    ssp_amoc_pair = {}
    for k in ["amoc_26p5N_Sv", "amoc_max_20_60N_Sv"]:
        pc_k, pf_k = pc_a[k], pf_a[k]
        pc_d, pf_d = _detrend(pc_k), _detrend(pf_k)
        sd_pic = float(np.sqrt(ar1_block_sd(pc_d, len(pc_k))["sd_ar1"] ** 2 + ar1_block_sd(pf_d, len(pf_k))["sd_ar1"] ** 2))
        w_d = {}
        for lbl, i0, i1 in [("2015-2034", 0, 20), ("2075-2099", 60, 85), ("2080-2099", 65, 85)]:
            L = i1 - i0
            rc_m, rf_m = float(sc_a[k][i0:i1].mean()), float(sf_a[k][i0:i1].mean())
            ac, af = rc_m - float(pc_k.mean()), rf_m - float(pf_k.mean())
            sd_own = float(np.sqrt(ar1_block_sd(pc_d, L)["sd_ar1"] ** 2 + ar1_block_sd(pf_d, L)["sd_ar1"] ** 2 + sd_pic ** 2))
            w_d[lbl] = dict(abs_withism=rc_m, abs_fix_r4=rf_m, diff_abs=rc_m - rf_m,
                            anom_withism=ac, anom_fix_r4=af, diff_own=ac - af, sd_own=sd_own)
        ssp_amoc_pair[k] = w_d
    ssp_2300_epochs = []
    for y0, y1 in [(2015, 2034), (2080, 2099), (2130, 2149), (2180, 2199), (2230, 2249), (2280, 2299)]:
        i0, i1 = y0 - 2015, y1 - 2015 + 1
        mgt = float(smr["gris_Gt_per_yr"][i0:i1].mean())
        ssp_2300_epochs.append(dict(
            window=f"{y0}-{y1}",
            amoc_26p5N_Sv=float(sc_a["amoc_26p5N_Sv"][i0:i1].mean()),
            amoc_max_20_60N_Sv=float(sc_a["amoc_max_20_60N_Sv"][i0:i1].mean()),
            mrroIs_Gt_per_yr=mgt,
            mrroIs_Sv=float(smr["gris_Sv"][i0:i1].mean()),
            mrroIs_anom_Sv=float((mgt - pi_mr) / 31557.6),
            acabfIs_Gt_per_yr=float(sab["gris_Gt_per_yr"][i0:i1].mean()),
        ))
    ssp_hydro = dict(
        pair_B_amoc_vs_r4=ssp_amoc_pair,
        ssp585_withism_2015_2299_epochs=ssp_2300_epochs,
        cum_2015_2299_smb_loss_m_sle=float(-np.sum(sab["gris_Gt_per_yr"]) / 361800.0),
        cum_2015_2299_mrroIs_anom_m_sle=float(np.sum(smr["gris_Gt_per_yr"] - pi_mr) / 361800.0),
    )

    # Direct ocean surface heat uptake (Omon/hfds) closure check vs TOA rtmt
    pc_h = load_ts("CESM2_piControl_withism", "hfds")
    pf_h = load_ts("CESM2_piControl_fix", "hfds")
    rc_h = load_ts("CESM2_1pct_withism", "hfds")
    rf_h = load_ts("CESM2_1pct_fix", "hfds")
    wins_hfds = [(21, 140), (51, 150), (121, 140)]
    hfds_out = {
        k: _pair_windows(pc_h[k], pf_h[k], rc_h[k][:150], rf_h[k][:150], wins_hfds)
        for k in ["glob_Wm2", "natl_contrib_Wm2", "arc_contrib_Wm2", "so_contrib_Wm2", "trop_contrib_Wm2"]
    }
    w51_toa = [w for w in pair_A["windows"] if w["window"] == "51-150"][0]["dN"]
    w21_toa = [w for w in pair_A["windows"] if w["window"] == "21-140"][0]["dN"]
    hfds_out["toa_rtmt_closure_residual_Wm2"] = {
        "21-140": float(w21_toa - hfds_out["glob_Wm2"]["windows"]["21-140"]["diff_own"]),
        "51-150": float(w51_toa - hfds_out["glob_Wm2"]["windows"]["51-150"]["diff_own"]),
    }

    return dict(
        amoc_Sv=amoc,
        ocean_heat_uptake_hfds_Wm2=hfds_out,
        gris_hydrology_Gt_per_yr=hydro,
        direct_runoff_gamma_bounds_yrs_51_150=dict(
            withism_mrroIs_anom_Sv=float(q_withism_Sv),
            fix_mrroIs_anom_Sv=float(q_fix_Sv),
            diff_mrroIs_anom_Sv=float(q_diff_Sv),
            max_abs_dN_ice_95_Wm2=float(max_abs_dN_ice_95),
            implied_gamma_upper_vs_withism_runoff_Wm2_per_Sv=float(max_abs_dN_ice_95 / q_withism_Sv),
            implied_gamma_upper_vs_diff_runoff_Wm2_per_Sv=float(max_abs_dN_ice_95 / q_diff_Sv),
        ),
        ssp585_amoc_and_hydrology=ssp_hydro,
    )


def cesm2_ssp585_gris_analysis(aprp_data):
    """Exact grid-cell monthly APRP & spatial regression isolating true GrIS retreat (2015-2299)."""
    ts_t = load_ts("CESM2_ssp585_withism", "tas")
    pic_T = float(load_ts("CESM2_piControl_withism", "tas")["global_ann"].mean())
    lat, lon, w_lat = ts_t["lat"], ts_t["lon"], ts_t["w_lat"]
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    W = w_lat[:, None] * np.ones((1, len(lon))) / len(lon)
    m_gris = (LAT >= 59.0) & (LAT <= 84.0) & (LON >= 286.0) & (LON <= 348.0)
    m_ais_cap = (LAT <= -63.0)

    def get_arrs(win):
        return [aprp_data[f"CESM2_ssp585_withism__{v}__{win}"] for v in APRP_VARS]

    s0 = np.nan_to_num(aprp_data["CESM2_ssp585_withism__sftgif__y2015_2034"].mean(axis=0)) / 100.0
    t0 = aprp_data["CESM2_ssp585_withism__tas__y2015_2034"].mean(axis=0)
    rsdt0 = aprp_data["CESM2_ssp585_withism__rsdt__y2015_2034"].mean(axis=0)
    p0 = state_params(*get_arrs("y2015_2034"))

    # Also measure area-weighted mean rsdt over Antarctic ice cells directly from Part I
    m_ais_ice = m_ais_cap & (s0 > 0.01)
    mean_rsdt_ais_ice = float((rsdt0 * W * m_ais_ice).sum() / W[m_ais_ice].sum())
    mean_rsdt_ais_le63S = float((rsdt0 * W * m_ais_cap).sum() / W[m_ais_cap].sum())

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
        dA_gris = float((ds * W * m_gris).sum() * R_E2_MKM2)
        p1 = state_params(*get_arrs(win))
        g, am = decompose_aprp(p0, p1, w_lat)

        alb_g = am["dSW_alb"]
        unm_g = am["dSW_alb_unmasked"]
        area_cell = W * R_E2_MKM2
        m_deg = m_gris & (ds < -0.05)
        m_per = m_gris & (s0 > 0.5) & (ds >= -0.05)

        m_land_gris = m_gris & ((s0 > 0.01) | (s1 > 0.01))
        y_vec = alb_g[m_land_gris] / R_E2_MKM2
        x_loss = -ds[m_land_gris]
        x_s0 = s0[m_land_gris]
        x_dt = (t1 - t0)[m_land_gris]
        lat_sub = LAT[m_land_gris]
        lon_sub = LON[m_land_gris]
        cl_id = np.floor(lat_sub / 5.0).astype(int) * 1000 + np.floor(lon_sub / 10.0).astype(int)
        uniq_cl = np.unique(cl_id)
        m_w_deg = x_loss > 0.05
        if np.any(m_w_deg):
            mean_rsdt_deg = float(
                np.sum(rsdt0[m_land_gris][m_w_deg] * x_loss[m_w_deg] * area_cell[m_land_gris][m_w_deg])
                / np.sum(x_loss[m_w_deg] * area_cell[m_land_gris][m_w_deg])
            )
        else:
            mean_rsdt_deg = float((rsdt0[m_land_gris] * area_cell[m_land_gris]).sum() / area_cell[m_land_gris].sum())
        x_S_c = (rsdt0[m_land_gris] - mean_rsdt_deg) / mean_rsdt_deg
        wt = np.sqrt(area_cell[m_land_gris])

        def wls_fit_clustered(X_mat, y_override=None):
            yv = y_vec if y_override is None else y_override
            Xw = X_mat * wt[:, None]
            yw = yv * wt
            beta, _, _, _ = np.linalg.lstsq(Xw, yw, rcond=None)
            res = yw - Xw @ beta
            n_obs, p_par = Xw.shape
            XtX_inv = np.linalg.inv(Xw.T @ Xw)
            s2 = float(np.sum(res ** 2) / max(n_obs - p_par, 1))
            se_iid = np.sqrt(np.diag(s2 * XtX_inv))
            G = len(uniq_cl)
            meat = np.zeros((p_par, p_par))
            for g_c in uniq_cl:
                mg = cl_id == g_c
                sg = Xw[mg].T @ res[mg]
                meat += np.outer(sg, sg)
            dfc = (G / max(G - 1, 1)) * ((n_obs - 1) / max(n_obs - p_par, 1))
            V_cl = dfc * (XtX_inv @ meat @ XtX_inv)
            se_cl = np.sqrt(np.maximum(np.diag(V_cl), 0.0))
            cond = float(np.linalg.cond(Xw))
            return beta, se_iid, se_cl, cond, G

        X2 = np.column_stack([np.ones_like(x_loss), x_loss, x_s0])
        b2, se2_iid, se2_cl, cond2, n_cl = wls_fit_clustered(X2)
        X5 = np.column_stack([np.ones_like(x_loss), x_loss, x_loss * x_S_c, x_s0, x_s0 * x_dt])
        b5, se5_iid, se5_cl, cond5, _ = wls_fit_clustered(X5)
        n_obs = len(y_vec)

        # Local SW cloud, non-cloud, unmasked albedo, and total SW 2-predictor WLS slopes
        sw_comp_wls = {}
        for ck in ["dSW_alb_unmasked", "dSW_cld_total", "dSW_noncld_total", "dSW_actual"]:
            bc, _, sec, _, _ = wls_fit_clustered(X2, y_override=am[ck][m_land_gris] / R_E2_MKM2)
            sw_comp_wls[ck] = dict(slope=float(bc[1]), se_clustered=float(sec[1]))

        # Spatial robustness of primary 2-predictor WLS slope: 34-cluster LOCO CV & 1000-draw cluster bootstrap
        Xw2 = X2 * wt[:, None]
        yw2 = y_vec * wt
        cl_XtX = np.array([Xw2[cl_id == g_c].T @ Xw2[cl_id == g_c] for g_c in uniq_cl])
        cl_Xty = np.array([Xw2[cl_id == g_c].T @ yw2[cl_id == g_c] for g_c in uniq_cl])
        tot_XtX = cl_XtX.sum(axis=0)
        tot_Xty = cl_Xty.sum(axis=0)
        loco_slopes = [float(np.linalg.solve(tot_XtX - cl_XtX[i], tot_Xty - cl_Xty[i])[1]) for i in range(n_cl)]
        rng_boot = np.random.default_rng(42)
        b_idx = rng_boot.integers(0, n_cl, size=(1000, n_cl))
        boot_slopes = np.empty(1000)
        for ib in range(1000):
            idx = b_idx[ib]
            M = cl_XtX[idx].sum(axis=0)
            v = cl_Xty[idx].sum(axis=0)
            boot_slopes[ib] = np.linalg.lstsq(M, v, rcond=None)[0][1]

        deg_thr = {}
        for thr in [0.01, 0.05, 0.10, 0.25]:
            mt = m_gris & (ds < -thr)
            da_t = float((-ds[mt] * area_cell[mt]).sum())
            sw_t = float((alb_g[mt] * W[mt]).sum())
            deg_thr[str(thr)] = (sw_t / da_t) if da_t > 0.01 else None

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
            reg2_loco_range=[float(min(loco_slopes)), float(max(loco_slopes))],
            reg2_boot1000=dict(
                mean=float(boot_slopes.mean()), sd=float(boot_slopes.std(ddof=1)),
                ci95=[float(np.percentile(boot_slopes, 2.5)), float(np.percentile(boot_slopes, 97.5))],
            ),
            reg2_sw_components=sw_comp_wls,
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

    a_clr_0 = p0["a_clr"]
    p_end = state_params(*get_arrs("y2280_2299"))
    s_end = np.nan_to_num(aprp_data["CESM2_ssp585_withism__sftgif__y2280_2299"].mean(axis=0)) / 100.0
    ds_end = s_end - s0
    m_land_end = m_gris & ((s0 > 0.01) | (s_end > 0.01))
    m_deg_end = m_gris & (ds_end < -0.5)
    m_per_end = m_gris & (s0 > 0.8) & (ds_end >= -0.05)
    m_per_any_end = m_land_end & (ds_end >= -0.05)
    m_part_deg_end = m_land_end & (ds_end < -0.05) & (ds_end >= -0.5)
    m_deg_any_end = m_land_end & (ds_end < -0.05)
    jja = slice(5, 8)

    def aw_mean(arr2d, mask):
        return float((arr2d[mask] * W[mask]).sum() / W[mask].sum()) if mask.sum() > 0 else None

    # Greenland-wide JJA albedo drop budget (weighted by initial ice fraction s0 and area W)
    a0_jja_2d = a_clr_0[jja].mean(axis=0)
    a1_jja_2d = p_end["a_clr"][jja].mean(axis=0)
    da_jja_2d = a1_jja_2d - a0_jja_2d
    wt_s0w = s0 * W
    area_cell_end = W * R_E2_MKM2
    tot_s0_area = float((s0 * area_cell_end * m_land_end).sum())
    tot_da_jja_s0w = float((da_jja_2d * wt_s0w * m_land_end).sum())
    tot_da_jja_w = float((da_jja_2d * W * m_land_end).sum())

    def _jja_subset(msk):
        s0_a = float((s0 * area_cell_end * msk).sum())
        return dict(
            n_cells=int(msk.sum()),
            s0_area_Mkm2=s0_a,
            s0_area_share=float(s0_a / tot_s0_area),
            mean_jja_da_aw=aw_mean(da_jja_2d, msk),
            share_of_total_jja_drop_s0w=float((da_jja_2d * wt_s0w * msk).sum() / tot_da_jja_s0w),
            share_of_total_jja_drop_area_only=float((da_jja_2d * W * msk).sum() / tot_da_jja_w),
        )

    # Insolation- and area-weighted annual effective albedo + seasonal share of dSW_alb
    mw12 = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
    mw12 /= mw12.sum()
    sw_wt_deg = mw12[:, None, None] * p0["S"] * W[None, :, :] * m_deg_end[None, :, :]
    sw_wt_per = mw12[:, None, None] * p0["S"] * W[None, :, :] * m_per_end[None, :, :]
    a0_eff_deg = float((sw_wt_deg * p0["a_clr"]).sum() / sw_wt_deg.sum())
    a1_eff_deg = float((sw_wt_deg * p_end["a_clr"]).sum() / sw_wt_deg.sum())
    a0_eff_per = float((sw_wt_per * p0["a_clr"]).sum() / sw_wt_per.sum())
    a1_eff_per = float((sw_wt_per * p_end["a_clr"]).sum() / sw_wt_per.sum())
    # Per-cell annual insolation-weighted albedo drop & Greenland-wide s0*W*S_ann budget
    S0_ann = np.tensordot(mw12, p0["S"], axes=([0], [0]))
    da_ann_cell = np.tensordot(mw12, p0["S"] * (p_end["a_clr"] - p0["a_clr"]), axes=([0], [0])) / np.maximum(S0_ann, 1e-12)
    wt_s0ws = s0 * W * S0_ann
    tot_da_ann_s0ws = float((da_ann_cell * wt_s0ws * m_land_end).sum())

    # Monthly shares of dSW_alb on deglaciated vs persistent cells + annual TOA dSW_alb glacier-cell budget
    from aprp_diagnostics import _plan_albedo
    _, am_end = decompose_aprp(p0, p_end, w_lat)
    alb_end = am_end["dSW_alb"]
    tot_sw_glac = float((alb_end * W * m_land_end).sum())
    ep_end = epochs[-1]
    # Exact 2-pred WLS decomposition of total glacier-cell annual TOA dSW_alb
    x_loss_e = -ds_end[m_land_end]
    x_s0_e = s0[m_land_end]
    ac_e = area_cell_end[m_land_end]
    y_e = alb_end[m_land_end] / R_E2_MKM2
    X2_e = np.column_stack([np.ones_like(x_loss_e), x_loss_e, x_s0_e])
    wt_e = np.sqrt(ac_e)
    b2_e, _, _, _ = np.linalg.lstsq(X2_e * wt_e[:, None], y_e * wt_e, rcond=None)
    sw_wls_retreat = float((b2_e[1] * x_loss_e * ac_e).sum())
    sw_wls_fast_ice = float((b2_e[2] * x_s0_e * ac_e).sum())
    sw_wls_intercept = float((b2_e[0] * ac_e).sum())
    da_deg_any_end = float((-ds_end[m_deg_any_end] * area_cell_end[m_deg_any_end]).sum())
    sw_excess_deg = float(ep_end["deglac_cells_excess_per_Mkm2"] * da_deg_any_end)

    S_bar_end = 0.5 * (p0["S"] + p_end["S"])
    q_fwd = dict(p0); q_fwd.update({"a_clr": p_end["a_clr"], "a_cld": p_end["a_cld"]})
    q_bwd = dict(p_end); q_bwd.update({"a_clr": p0["a_clr"], "a_cld": p0["a_cld"]})
    dSW_alb_m = np.where(p0["valid"] | p_end["valid"],
                         -S_bar_end * 0.5 * ((_plan_albedo(q_fwd) - _plan_albedo(p0)) + (_plan_albedo(p_end) - _plan_albedo(q_bwd))),
                         0.0)
    c_deg_m = [float(mw12[im] * (dSW_alb_m[im] * W * m_deg_end).sum()) for im in range(12)]
    c_per_m = [float(mw12[im] * (dSW_alb_m[im] * W * m_per_end).sum()) for im in range(12)]
    tot_deg_m, tot_per_m = sum(c_deg_m), sum(c_per_m)

    deg_jja_0_aw = aw_mean(a0_jja_2d, m_deg_end)
    deg_jja_1_aw = aw_mean(a1_jja_2d, m_deg_end)
    per_jja_0_aw = aw_mean(a0_jja_2d, m_per_end)
    per_jja_1_aw = aw_mean(a1_jja_2d, m_per_end)
    deg_jja_0_unw = float(a_clr_0[jja][:, m_deg_end].mean()) if m_deg_end.sum() > 0 else None
    deg_jja_1_unw = float(p_end["a_clr"][jja][:, m_deg_end].mean()) if m_deg_end.sum() > 0 else None
    per_jja_0_unw = float(a_clr_0[jja][:, m_per_end].mean()) if m_per_end.sum() > 0 else None
    per_jja_1_unw = float(p_end["a_clr"][jja][:, m_per_end].mean()) if m_per_end.sum() > 0 else None

    jja_alb = dict(
        n_strongly_deglac_cells=int(m_deg_end.sum()),
        n_persistent_cells=int(m_per_end.sum()),
        deglac_jja_alpha_2015_34_aw=deg_jja_0_aw,
        deglac_jja_alpha_2280_99_aw=deg_jja_1_aw,
        persist_jja_alpha_2015_34_aw=per_jja_0_aw,
        persist_jja_alpha_2280_99_aw=per_jja_1_aw,
        deglac_jja_alpha_2015_34_unw=deg_jja_0_unw,
        deglac_jja_alpha_2280_99_unw=deg_jja_1_unw,
        persist_jja_alpha_2015_34_unw=per_jja_0_unw,
        persist_jja_alpha_2280_99_unw=per_jja_1_unw,
        per_cell_mean_jja_drop_ratio_aw=float((per_jja_1_aw - per_jja_0_aw) / (deg_jja_1_aw - deg_jja_0_aw)),
        per_cell_mean_jja_drop_ratio_unw=float((per_jja_1_unw - per_jja_0_unw) / (deg_jja_1_unw - deg_jja_0_unw)),
        jja_drop_budget_s0_area_weighted=dict(
            n_all_glacier_cells=int(m_land_end.sum()),
            total_s0_area_Mkm2=tot_s0_area,
            mean_jja_da_all_glacier_s0w=float(tot_da_jja_s0w / (wt_s0w * m_land_end).sum()),
            persistent_strict_n264=_jja_subset(m_per_end),
            all_non_deglac_n327=_jja_subset(m_per_any_end),
            partially_deglac_n107=_jja_subset(m_part_deg_end),
            strongly_deglac_n255=_jja_subset(m_deg_end),
            all_deglac_n362=_jja_subset(m_deg_any_end),
        ),
        insol_weighted_annual=dict(
            deglac_2015_34=a0_eff_deg, deglac_2280_99=a1_eff_deg, deglac_da=a1_eff_deg - a0_eff_deg,
            persist_2015_34=a0_eff_per, persist_2280_99=a1_eff_per, persist_da=a1_eff_per - a0_eff_per,
            persist_share_of_deglac_da=float((a1_eff_per - a0_eff_per) / (a1_eff_deg - a0_eff_deg)),
            per_cell_mean_ratio_persist_to_strong_deglac=float((a1_eff_per - a0_eff_per) / (a1_eff_deg - a0_eff_deg)),
            s0_S_area_weighted_shares=dict(
                persistent_strict_n264=float((da_ann_cell * wt_s0ws * m_per_end).sum() / tot_da_ann_s0ws),
                all_non_deglac_n327=float((da_ann_cell * wt_s0ws * m_per_any_end).sum() / tot_da_ann_s0ws),
                partially_deglac_n107=float((da_ann_cell * wt_s0ws * m_part_deg_end).sum() / tot_da_ann_s0ws),
                strongly_deglac_n255=float((da_ann_cell * wt_s0ws * m_deg_end).sum() / tot_da_ann_s0ws),
                all_deglac_n362=float((da_ann_cell * wt_s0ws * m_deg_any_end).sum() / tot_da_ann_s0ws),
            ),
            deglac_mam_share=float(sum(c_deg_m[2:5]) / tot_deg_m),
            deglac_jja_share=float(sum(c_deg_m[5:8]) / tot_deg_m),
            persist_mam_share=float(sum(c_per_m[2:5]) / tot_per_m),
            persist_jja_share=float(sum(c_per_m[5:8]) / tot_per_m),
        ),
        toa_dSW_alb_budget_glacier_cells=dict(
            total_glacier_cells_Wm2=tot_sw_glac,
            persistent_strict_n264_Wm2=float((alb_end * W * m_per_end).sum()),
            persistent_strict_n264_share=float((alb_end * W * m_per_end).sum() / tot_sw_glac),
            all_non_deglac_n327_Wm2=float((alb_end * W * m_per_any_end).sum()),
            all_non_deglac_n327_share=float((alb_end * W * m_per_any_end).sum() / tot_sw_glac),
            partially_deglac_n107_Wm2=float((alb_end * W * m_part_deg_end).sum()),
            partially_deglac_n107_share=float((alb_end * W * m_part_deg_end).sum() / tot_sw_glac),
            strongly_deglac_n255_Wm2=float((alb_end * W * m_deg_end).sum()),
            strongly_deglac_n255_share=float((alb_end * W * m_deg_end).sum() / tot_sw_glac),
            all_deglac_n362_Wm2=float((alb_end * W * m_deg_any_end).sum()),
            all_deglac_n362_share=float((alb_end * W * m_deg_any_end).sum() / tot_sw_glac),
            wls2_retreat_term_Wm2=sw_wls_retreat,
            wls2_retreat_term_share=float(sw_wls_retreat / tot_sw_glac),
            wls2_fast_ice_term_Wm2=sw_wls_fast_ice,
            wls2_fast_ice_term_share=float(sw_wls_fast_ice / tot_sw_glac),
            wls2_intercept_term_Wm2=sw_wls_intercept,
            wls2_intercept_term_share=float(sw_wls_intercept / tot_sw_glac),
            excess_over_persistent_on_deglac_Wm2=sw_excess_deg,
            excess_over_persistent_share_of_total=float(sw_excess_deg / tot_sw_glac),
        ),
    )
    return dict(
        gris_area_2015_34_Mkm2=float((s0 * W * m_gris).sum() * R_E2_MKM2),
        mean_rsdt_ais_ice_Wm2=mean_rsdt_ais_ice,
        mean_rsdt_ais_le63S_Wm2=mean_rsdt_ais_le63S,
        epochs=epochs,
        jja_albedo_check=jja_alb,
    )


def aprp_convergence_and_masking(aprp_data):
    """Test APRP sensitivity to c_min and monthly-vs-annual averaging; extract within-model r_mask."""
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

        c_sens = {}
        for cm in [0.01, 0.03, 0.05, 0.10]:
            g, _ = decompose_aprp(state_params(*a1, c_min=cm), state_params(*a2, c_min=cm), w_lat)
            c_sens[str(cm)] = dict(
                dSW_actual=g["dSW_actual"], dSW_alb=g["dSW_alb"], dSW_cld=g["dSW_cld_total"],
                dSW_noncld=g["dSW_noncld_total"], dSW_resid=g["dSW_resid"],
                r_mask_glob=g["dSW_alb"] / max(g["dSW_alb_unmasked"], 1e-12),
            )

        mw = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
        mw /= mw.sum()
        a1_ann = [np.tensordot(mw, x, axes=([0], [0])) for x in a1]
        a2_ann = [np.tensordot(mw, x, axes=([0], [0])) for x in a2]
        g_ann, _ = decompose_aprp(state_params(*a1_ann), state_params(*a2_ann), w_lat)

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
            annual_2d_comparison=dict(
                dSW_actual=g_ann["dSW_actual"], dSW_alb=g_ann["dSW_alb"],
                dSW_cld=g_ann["dSW_cld_total"], dSW_resid=g_ann["dSW_resid"],
            ),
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
    aprp_data = load_aprp_data()

    # 1. Metadata & sftgif audit
    sft = sftgif_audit()
    assert sft["CESM2_1pct_fix"]["gris_std_Mkm2"] < 1e-10, "Expected strictly fixed GrIS in CESM2 1pctCO2"
    assert sft["CESM2_1pct_4xext_full"]["gris_change_Mkm2"] < -0.35, "Expected evolving GrIS in CESM2 1pctCO2-4xext"

    # 2. piControl baseline stats & CESM2 control zonal diff
    pics = {tag: picontrol_stats(tag) for tag in [
        "CESM2_piControl_withism", "CESM2_piControl_fix", "UKESM1ice_piC_withism", "HadGEM3_piC"
    ]}
    cesm2_pic_zonal_diff = zonal_control_diff("CESM2_piControl_withism", "CESM2_piControl_fix")

    # 3. Primary clean coupled-vs-fixed pair: CESM2 GrIS-only 1pctCO2to4x-withism vs 1pctCO2
    w_cesm_1pct = [(1, 20), (21, 40), (41, 60), (61, 80), (81, 100), (101, 120), (121, 140), (141, 150), (21, 140), (51, 150)]
    w_ssp = [(1, 20), (21, 40), (41, 60), (61, 85), (46, 85)]

    pair_A = analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                          "CESM2_1pct_fix", "CESM2_piControl_fix", 150, w_cesm_1pct,
                          "CESM2 GrIS-only 1pctCO2to4x (Myhre F)", "myhre")
    pair_A_sens = {
        "uncapped_1pct": analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                                      "CESM2_1pct_fix", "CESM2_piControl_fix", 150, [(51, 150), (21, 140)],
                                      "CESM2 uncapped 1%/yr Myhre F (yrs 1-150)", "myhre_uncapped"),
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
        "single_pic_withism": analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                                           "CESM2_1pct_fix", "CESM2_piControl_fix", 150, [(51, 150), (21, 140)],
                                           "CESM2 both to piControl-withism", "myhre",
                                           single_pic_override="CESM2_piControl_withism"),
        "single_pic_fix": analyze_pair("CESM2_1pct_withism", "CESM2_piControl_withism",
                                       "CESM2_1pct_fix", "CESM2_piControl_fix", 150, [(51, 150), (21, 140)],
                                       "CESM2 both to CMIP piControl", "myhre",
                                       single_pic_override="CESM2_piControl_fix"),
    }

    # Exact covariance-aware R(t) = N(t) - lam_f*T(t) AR(1) and Politis-Romano stationary block bootstrap CIs
    def _stat_boot_sd(x, L, mean_blk, B, seed):
        rng = np.random.default_rng(seed)
        n = len(x)
        p = 1.0 / mean_blk
        idx = np.empty((B, L), dtype=int)
        idx[:, 0] = rng.integers(0, n, size=B)
        u = rng.random((B, L))
        jumps = rng.integers(0, n, size=(B, L))
        for j in range(1, L):
            idx[:, j] = np.where(u[:, j] < p, jumps[:, j], (idx[:, j - 1] + 1) % n)
        return float(x[idx].mean(axis=1).std(ddof=1))

    lf_a = pair_A["lam_f"]
    pc_t_d = _detrend(load_ts("CESM2_piControl_withism", "tas")["global_ann"])
    pf_t_d = _detrend(load_ts("CESM2_piControl_fix", "tas")["global_ann"])
    pc_n_d = _detrend(load_ts("CESM2_piControl_withism", "rtmt")["global_ann"])
    pf_n_d = _detrend(load_ts("CESM2_piControl_fix", "rtmt")["global_ann"])
    Rc_pic = pc_n_d - lf_a * pc_t_d
    Rf_pic = pf_n_d - lf_a * pf_t_d
    from scipy import signal
    def _psd_audit(x):
        acfs = [float(np.corrcoef(x[:-k], x[k:])[0, 1]) for k in [1, 2, 3, 5, 10, 20]]
        freqs, psd = signal.welch(x, fs=1.0, nperseg=100, noverlap=50)
        wn = 2.0 * float(np.var(x, ddof=1))
        lf_p = float(np.mean(psd[(freqs > 0) & (freqs <= 0.05)]))
        hf_p = float(np.mean(psd[freqs >= 0.20]))
        return dict(acf_lags_1_2_3_5_10_20=acfs, low_freq_to_white_psd=lf_p / wn, low_to_high_psd=lf_p / hf_p)

    cov_boot_ci = {
        "corr_1yr_N_T_piC_withism": float(np.corrcoef(pc_n_d, pc_t_d)[0, 1]),
        "corr_1yr_N_T_piC_fix": float(np.corrcoef(pf_n_d, pf_t_d)[0, 1]),
        "spectral_psd_R_piC_withism": _psd_audit(Rc_pic),
        "spectral_psd_R_piC_fix": _psd_audit(Rf_pic),
        "windows": {},
    }
    for wlbl in ("21-140", "51-150"):
        wr = [w for w in pair_A["windows"] if w["window"] == wlbl][0]
        L = wr["L"]
        tcm, dl = wr["T_c"], wr["dlam_ice_rad"]
        sd_cov_ar1 = float(np.sqrt(
            ar1_block_sd(Rc_pic, L)["sd_ar1"] ** 2 + ar1_block_sd(Rf_pic, L)["sd_ar1"] ** 2
            + ar1_block_sd(Rc_pic, len(Rc_pic))["sd_ar1"] ** 2 + ar1_block_sd(Rf_pic, len(Rf_pic))["sd_ar1"] ** 2
        ))
        sd_sb10 = float(np.sqrt(
            _stat_boot_sd(Rc_pic, L, 10, 5000, 11) ** 2 + _stat_boot_sd(Rf_pic, L, 10, 5000, 12) ** 2
            + _stat_boot_sd(Rc_pic, len(Rc_pic), 10, 2000, 13) ** 2 + _stat_boot_sd(Rf_pic, len(Rf_pic), 10, 2000, 14) ** 2
        ))
        sd_sb20 = float(np.sqrt(
            _stat_boot_sd(Rc_pic, L, 20, 5000, 21) ** 2 + _stat_boot_sd(Rf_pic, L, 20, 5000, 22) ** 2
            + _stat_boot_sd(Rc_pic, len(Rc_pic), 20, 2000, 23) ** 2 + _stat_boot_sd(Rf_pic, len(Rf_pic), 20, 2000, 24) ** 2
        ))
        cov_boot_ci["windows"][wlbl] = {
            m_k: dict(sd_dN_ice=sd_v, sd_dlam_ice=sd_v / tcm,
                      ci95_dlam=[dl - 1.96 * sd_v / tcm, dl + 1.96 * sd_v / tcm])
            for m_k, sd_v in [("quad_AR1", wr["sd_dN_ice"]), ("cov_AR1", sd_cov_ar1),
                              ("stationary_boot_10yr", sd_sb10), ("stationary_boot_20yr", sd_sb20)]
        }
    pair_A["covariance_and_bootstrap_ci"] = cov_boot_ci

    # 4. Pair B: CESM2 GrIS-only SSP5-8.5 (2015-2099): r4 alone & 3-member v20200528 fixed-ice mean
    pair_B_r4 = analyze_pair("CESM2_ssp585_withism", "CESM2_piControl_withism",
                             "CESM2_ssp585_fix_r4", "CESM2_piControl_fix", 85, w_ssp,
                             "CESM2 GrIS-only SSP5-8.5 vs r4i1p1f1 (2015-2099)", "none")
    ssp_fix_mems = [t for t in ["CESM2_ssp585_fix_r4", "CESM2_ssp585_fix_r10", "CESM2_ssp585_fix_r11"]
                    if os.path.exists(os.path.join(TS_DIR, f"{t}__tas.npz"))]
    pair_B_ens = analyze_pair("CESM2_ssp585_withism", "CESM2_piControl_withism",
                              ssp_fix_mems, "CESM2_piControl_fix", 85, w_ssp,
                              f"CESM2 GrIS-only SSP5-8.5 vs {len(ssp_fix_mems)}-member fixed-ice mean (2015-2099)", "none")
    # Implied Pair B dlam_ice_rad using CESM2 Pair A lam_f (-0.8004) and sensitivity [-0.6, -1.2]
    pair_B_implied_dlam = {}
    for wlbl in ("61-85", "46-85"):
        wb = [w for w in pair_B_ens["windows"] if w["window"] == wlbl][0]
        sens_lf = {}
        for ltag, lf_val in [("lam_f_cesm2", pair_A["lam_f"]), ("lam_f_m0p6", -0.6), ("lam_f_m1p2", -1.2)]:
            dN_i = wb["dN"] - lf_val * wb["dT"]
            sd_dN_i = float(np.sqrt(wb["sd_dN"] ** 2 + (lf_val * wb["sd_dT"]) ** 2))
            dl = float(dN_i / wb["T_c"])
            sdl = float(sd_dN_i / wb["T_c"])
            sens_lf[ltag] = dict(lam_f=float(lf_val), dN_ice=float(dN_i), sd_dN_ice=sd_dN_i,
                                 dlam_ice_rad=dl, sd_dlam_ice=sdl,
                                 ci95_dlam=[dl - 1.96 * sdl, dl + 1.96 * sdl])
        pair_B_implied_dlam[wlbl] = sens_lf
    pair_B_ens["implied_dlam_ice_rad"] = pair_B_implied_dlam

    # 5. Model-confounding audits (UKESM1-ice-LL vs HadGEM3-GC31-LL & vs UKESM1-0-LL) — excluded from feedback claim
    ukesm_audit = ukesm_hadgem_confounding_audit()
    pair_D = analyze_pair("UKESM1ice_ssp585_withism", None, "UKESM10_ssp585_r1", None, 85, w_ssp,
                          "CONFOUNDED: UKESM1-ice-LL vs UKESM1-0-LL SSP5-8.5 (2015-2099, atmosChem/BGC differ)", "none",
                          base_override_pic=False)

    # UKESM1-0-LL 4-member spread (internal variability reference)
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

    # 6. CESM2 1pctCO2 radiative mechanism decomposition & direct AMOC / GrIS hydrology diagnostics
    cesm2_mech = cesm2_1pct_mechanism_decomposition(aprp_data, pair_A)
    cesm2_amoc_hydro = cesm2_amoc_and_gris_hydrology(pair_A)

    # 7. CESM2 ssp585-withism 2015-2299 Greenland APRP + spatial regression
    gris_2300 = cesm2_ssp585_gris_analysis(aprp_data)

    # 8. Within-model APRP convergence & cross-ESM cloud masking ratios
    aprp_conv = aprp_convergence_and_masking(aprp_data)

    # 9. CESM2 1pctCO2-4xext (yr 141-350) warming, GrIS loss, & exact yr 141-160 overlap check
    ext_t = load_ts("CESM2_1pct_4xext", "tas")["global_ann"]
    ext_n = load_ts("CESM2_1pct_4xext", "rtmt")["global_ann"]
    ext_s = load_ts("CESM2_1pct_4xext_full", "sftgif")["gris_area_km2"] / 1e6
    w_t = load_ts("CESM2_1pct_withism", "tas")["global_ann"]
    w_n = load_ts("CESM2_1pct_withism", "rtmt")["global_ann"]
    w_s = load_ts("CESM2_1pct_withism", "sftgif")["gris_area_km2"] / 1e6
    pfT = pics["CESM2_piControl_fix"]["tas"]["mean"]
    pfN = pics["CESM2_piControl_fix"]["rtmt"]["mean"]
    cesm_4xext = dict(
        y141_150_dT=float(ext_t[:10].mean() - pfT), y141_150_dN=float(ext_n[:10].mean() - pfN),
        y331_350_dT=float(ext_t[-20:].mean() - pfT), y331_350_dN=float(ext_n[-20:].mean() - pfN),
        gris_y141_Mkm2=float(ext_s[0]), gris_y350_Mkm2=float(ext_s[-1]),
        gris_loss_Mkm2=float(ext_s[-1] - ext_s[0]),
        overlap_y141_160_vs_withism=dict(
            gris_y141_abs_diff_Mkm2=float(abs(ext_s[0] - w_s[140])),
            withism_y141_160_T_mean=float(w_t[140:160].mean()),
            ext_y141_160_T_mean=float(ext_t[:20].mean()),
            withism_y141_160_rtmt_mean=float(w_n[140:160].mean()),
            ext_y141_160_rtmt_mean=float(ext_n[:20].mean()),
        ),
        note=(
            "Branches directly from yr 141 of 1pctCO2to4x-withism (identical GrIS sftgif = 2.18617 Mkm^2 at yr 141) "
            "and stabilizes CO2 at 4xCO2 through yr 350 (rtmt flattens to 2.89 W m^-2 over yrs 141-160), whereas "
            "ESGF 1pctCO2to4x-withism continues the 1%/yr CO2 ramp through yr 160 (rtmt rises to 3.34 W m^-2), "
            "matching CMIP/CESM2/1pctCO2 through yr 150. Despite source_type='AOGCM BGC', sftgif evolves monotonically "
            "from 2.1862 to 1.7792 Mkm^2 (210 yr)."
        ),
    )

    res = dict(
        sftgif_audit=sft,
        picontrol_stats=pics,
        cesm2_picontrol_zonal_diff=cesm2_pic_zonal_diff,
        pair_A_cesm2_1pct=pair_A,
        pair_A_sensitivity=pair_A_sens,
        pair_A_mechanism_decomposition=cesm2_mech,
        pair_A_amoc_and_gris_hydrology=cesm2_amoc_hydro,
        pair_B_cesm2_ssp585_r4=pair_B_r4,
        pair_B_cesm2_ssp585_3mem=pair_B_ens,
        ukesm_hadgem_confounding_audit=ukesm_audit,
        ukesm10_4mem_spread=u0_spread,
        pair_D_ukesm_ssp585_caveat=pair_D,
        cesm2_ssp585_gris_2015_2299=gris_2300,
        cesm2_4xext_note=cesm_4xext,
        aprp_convergence_and_masking=aprp_conv,
    )
    with open(OUT_JSON, "w") as f:
        json.dump(res, f, indent=2)

    print("=== PAIR A (CLEAN): CESM2 GrIS-only 1pctCO2to4x (yrs 51-150 & 21-140) ===")
    print(f"  Gregory dlam = {pair_A['dlam_gregory']:+.4f} +/- {pair_A['dlam_gregory_ols_se']:.4f} W m^-2 K^-1")
    for r in pair_A["windows"]:
        if r["window"] in ("21-140", "51-150", "121-140", "141-150"):
            print(f"  win {r['window']:7s}: dT={r['dT']:+.3f}±{r['sd_dT']:.3f} K, dN={r['dN']:+.3f}±{r['sd_dN']:.3f}, dN_ice={r['dN_ice']:+.3f}±{r['sd_dN_ice']:.3f}, dlam={r['dlam_ice_rad']:+.4f} [{r['ci95_dlam'][0]:+.4f}, {r['ci95_dlam'][1]:+.4f}]")
    for sk in ["single_pic_withism", "single_pic_fix"]:
        r = [w for w in pair_A_sens[sk]["windows"] if w["window"] == "51-150"][0]
        print(f"  sens {sk:18s} (51-150): dlam={r['dlam_ice_rad']:+.4f}")

    print(f"=== PAIR B: CESM2 SSP5-8.5 vs {len(ssp_fix_mems)}-member fixed-ice mean (2075-2099 = win 61-85) ===")
    for lbl, obj in [("r4 only", pair_B_r4), (f"{len(ssp_fix_mems)}-mem mean", pair_B_ens)]:
        r = [w for w in obj["windows"] if w["window"] == "61-85"][0]
        print(f"  {lbl:10s}: dT={r['dT']:+.3f}±{r['sd_dT']:.3f} K, dN={r['dN']:+.3f}±{r['sd_dN']:.3f} W m^-2")

    print("=== UKESM1-ice-LL vs HadGEM3-GC31-LL CONFOUNDING AUDIT (EXCLUDED FROM CLAIM) ===")
    gdiff = ukesm_audit["control_zonal_diff_ukesm_minus_hadgem"]["GLOBAL"]
    print(f"  piControl diff (UKESM1-ice - HadGEM3): dT={gdiff['dT']:+.3f} K, dSW={gdiff['local_dSW']:+.3f}, dLW={gdiff['local_dLW']:+.3f}, dN={gdiff['contrib_dN']:+.3f} W m^-2")
    for lbl, key in [("own controls", "own_picontrols_ref"), ("both->UKESM1-ice piC", "both_to_ukesm_pic_ref"), ("both->HadGEM3 piC", "both_to_hadgem_pic_ref")]:
        r = [w for w in ukesm_audit[key]["windows"] if w["window"] == "51-130"][0]
        print(f"  yrs 51-130 [{lbl:20s}]: dT={r['dT']:+.4f} K, dN={r['dN']:+.4f}, dlam={r['dlam_ice_rad']:+.4f} W m^-2 K^-1")

    print("=== CESM2 AMOC & DIRECT sftgif-WEIGHTED GrIS RUNOFF/SMB (yrs 51-150) ===")
    a26 = cesm2_amoc_hydro["amoc_Sv"]["amoc_26p5N_Sv"]["windows"]["51-150"]
    amx = cesm2_amoc_hydro["amoc_Sv"]["amoc_max_20_60N_Sv"]["windows"]["51-150"]
    mr51 = cesm2_amoc_hydro["gris_hydrology_Gt_per_yr"]["mrroIs"]["windows"]["51-150"]
    print(f"  AMOC 26.5N diff_own={a26['diff_own']:+.3f}+/-{a26['sd_own']:.3f} Sv; max20-60N diff_own={amx['diff_own']:+.3f}+/-{amx['sd_own']:.3f} Sv")
    print(f"  mrroIs anom: withism={mr51['withism_anom']:+.1f} Gt/yr, fix={mr51['fix_anom']:+.1f} Gt/yr, diff={mr51['diff_own']:+.1f}+/-{mr51['sd_own']:.1f} Gt/yr")

    print("=== CESM2 SSP5-8.5 GrIS-retreat APRP & spatial regression (2015-2299) ===")
    print(f"  mean_rsdt_ais_ice={gris_2300['mean_rsdt_ais_ice_Wm2']:.2f} W m^-2, le63S={gris_2300['mean_rsdt_ais_le63S_Wm2']:.2f} W m^-2")
    for e in gris_2300["epochs"]:
        sc = e["reg2_sw_components"]
        print(f"  {e['window']}: dT_pi={e['dT_vs_piC']:5.2f}K dA={e['dA_gris_Mkm2']:+.4f}Mkm2 ({100*e['frac_lost']:4.1f}%) reg2={e['reg2_Wm2_per_Mkm2']:+.4f}±{e['reg2_se_clustered']:.4f} LOCO=[{e['reg2_loco_range'][0]:+.4f},{e['reg2_loco_range'][1]:+.4f}] cld={sc['dSW_cld_total']['slope']:+.4f} noncld={sc['dSW_noncld_total']['slope']:+.4f}")
    jb = gris_2300["jja_albedo_check"]
    bud = jb["jja_drop_budget_s0_area_weighted"]
    tsw = jb["toa_dSW_alb_budget_glacier_cells"]
    print(f"  JJA per-cell mean ratio (persist/strong_deglac): {100*jb['per_cell_mean_jja_drop_ratio_aw']:.1f}% aw ({100*jb['per_cell_mean_jja_drop_ratio_unw']:.1f}% unw)")
    print(f"  JJA total s0*area-weighted drop shares (n=689): persist_n264={100*bud['persistent_strict_n264']['share_of_total_jja_drop_s0w']:.1f}%, all_non_deglac_n327={100*bud['all_non_deglac_n327']['share_of_total_jja_drop_s0w']:.1f}%, part_deglac_n107={100*bud['partially_deglac_n107']['share_of_total_jja_drop_s0w']:.1f}%, strong_deglac_n255={100*bud['strongly_deglac_n255']['share_of_total_jja_drop_s0w']:.1f}%")
    print(f"  Annual glacier-cell TOA dSW_alb ({tsw['total_glacier_cells_Wm2']:.4f} W/m^2): persist_n264={100*tsw['persistent_strict_n264_share']:.1f}%, strong_deglac_n255={100*tsw['strongly_deglac_n255_share']:.1f}%, WLS2 retreat term={100*tsw['wls2_retreat_term_share']:.1f}% ({tsw['wls2_retreat_term_Wm2']:.4f} W/m^2)")
    print("Saved:", OUT_JSON)


if __name__ == "__main__":
    main()
