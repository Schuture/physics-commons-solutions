#!/usr/bin/env python3
"""
Analysis of selected Roskilde Glass and Time spectra for PC-003234.

Analyses:
  1. Per-spectrum QC, peak-normalization, model-free metrics (w_1/2, asym, beta_min
     across fit-window & smoothing sensitivity), and residual at +2.0 dec.
  2. Descriptive model comparison: fixed GG(2,0.5), CD(0.5), KWW(0.5),
     KWW(0.67) [PRX 2026], liquid-specific GG(2,b), CD(b), KWW(b), and 2-param HN(a,g).
     Reports log10 RMSE, max abs error, AIC/BIC under N_eff & noise-floor sensitivity,
     and fit-window sensitivity ([-0.8, 1.2], [-0.8, 1.5], [-0.8, 2.0], [-1.0, 2.5]).
  3. Cross-check against published Nielsen et al. (2009) 1MinimumSlope table (53 liquids).
  4. Temperature-window & TTS collapse analysis (drift slopes d beta_min / d log10 f_max
     and d w_1/2 / d log10 f_max with OLS standard errors).
  5. High-pressure isochronal superposition (126HT, 5PPE, DEP, Glycerol).
  6. Paired Dielectric vs Shear (G'' & J''_ret where resolved) vs Bulk (K'') at matched
     relaxation time, plus 5-isomer octanol series (2M3H..6M3H at 182.5 K) and explicit
     two-component Debye + alpha decomposition on monoalcohols.
  7. Class summaries and leave-one-liquid-out prediction errors for shape parameters.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMBA_NUM_THREADS", "1")

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import optimize, stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import load_roskilde as lr
import theory_analysis as ta

OUT_DIR = Path(__file__).resolve().parent / "results"
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Fast precomputed lookup tables for GG(2, beta) and KWW(beta)
# ---------------------------------------------------------------------------

class ModelLibrary:
    def __init__(self, cache_path: Path | None = None):
        self.dl = np.linspace(-3.0, 4.5, 1501)  # step 0.005 dec around peak
        self.w = 10.0 ** self.dl
        self.gg_betas = np.round(np.arange(0.20, 1.305, 0.02), 4)
        self.kww_betas = np.round(np.arange(0.26, 1.005, 0.03), 4)
        if cache_path and cache_path.exists():
            d = np.load(cache_path)
            self.gg_tab = d["gg_tab"]
            self.kww_tab = d["kww_tab"]
            self.gg_betas = d["gg_betas"]
            self.kww_betas = d["kww_betas"]
            self.dl = d["dl"]
            self.w = 10.0 ** self.dl
        else:
            print("Precomputing GG(2, beta) and KWW(beta) lookup tables...")
            self.gg_tab = np.empty((len(self.gg_betas), len(self.dl)))
            for i, b in enumerate(self.gg_betas):
                y = ta.gg_chi_pp(self.w, 2.0, float(b))
                # Shift peak to dl = 0 and normalize peak to 1
                im = int(np.argmax(y))
                lwm = self.dl[im]
                y2 = ta.gg_chi_pp(10.0 ** (self.dl + lwm), 2.0, float(b))
                self.gg_tab[i] = np.log10(np.maximum(y2 / np.max(y2), 1e-30))

            self.kww_tab = np.empty((len(self.kww_betas), len(self.dl)))
            # Coarse grid in log10(w) (step 0.10 dec) then linear interp to self.dl
            dl_c = np.linspace(-3.0, 4.5, 76)
            for i, b in enumerate(self.kww_betas):
                if abs(b - 1.0) < 1e-9:
                    yc = ta.debye_chi_pp(10.0 ** dl_c)
                elif abs(b - 0.5) < 1e-9:
                    yc = ta.kww_chi_pp_half_exact(10.0 ** dl_c)
                else:
                    yc = ta.kww_chi_pp(10.0 ** dl_c, float(b))
                im = int(np.argmax(yc))
                lwm0 = dl_c[im]
                grid_ref = np.linspace(lwm0 - 0.15, lwm0 + 0.15, 9)
                yr = ta.kww_chi_pp(10.0 ** grid_ref, float(b))
                lwm = float(grid_ref[int(np.argmax(yr))])
                if abs(b - 1.0) < 1e-9:
                    y2 = ta.debye_chi_pp(10.0 ** (dl_c + lwm))
                elif abs(b - 0.5) < 1e-9:
                    y2 = ta.kww_chi_pp_half_exact(10.0 ** (dl_c + lwm))
                else:
                    y2 = ta.kww_chi_pp(10.0 ** (dl_c + lwm), float(b))
                y2 = np.log10(np.maximum(y2 / np.max(y2), 1e-30))
                self.kww_tab[i] = np.interp(self.dl, dl_c, y2)

            if cache_path:
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                np.savez_compressed(cache_path, dl=self.dl, gg_betas=self.gg_betas,
                                    kww_betas=self.kww_betas, gg_tab=self.gg_tab, kww_tab=self.kww_tab)

        # Also precompute the fixed templates at beta=0.50 and KWW(0.67)
        y_gg50 = ta.gg_chi_pp(self.w, 2.0, 0.50)
        lwm = self.dl[int(np.argmax(y_gg50))]
        y_gg50 = ta.gg_chi_pp(10.0 ** (self.dl + lwm), 2.0, 0.50)
        self.gg_050 = np.log10(np.maximum(y_gg50 / np.max(y_gg50), 1e-30))

        y_cd50 = ta.cd_chi_pp(self.w, 0.50)
        lwm = self.dl[int(np.argmax(y_cd50))]
        y_cd50 = ta.cd_chi_pp(10.0 ** (self.dl + lwm), 0.50)
        self.cd_050 = np.log10(np.maximum(y_cd50 / np.max(y_cd50), 1e-30))

        y_kw50 = ta.kww_chi_pp_half_exact(self.w)
        lwm = self.dl[int(np.argmax(y_kw50))]
        y_kw50 = ta.kww_chi_pp_half_exact(10.0 ** (self.dl + lwm))
        self.kww_050 = np.log10(np.maximum(y_kw50 / np.max(y_kw50), 1e-30))

        dl_c = np.linspace(-3.0, 4.5, 181)
        yk = ta.kww_chi_pp(10.0 ** dl_c, 0.67)
        lwm = dl_c[int(np.argmax(yk))]
        yk = ta.kww_chi_pp(10.0 ** (dl_c + lwm), 0.67)
        self.kww_067 = np.interp(self.dl, dl_c, np.log10(np.maximum(yk / np.max(yk), 1e-30)))

        # CD table for fast grid init
        self.cd_betas = np.round(np.arange(0.20, 1.005, 0.02), 4)
        self.cd_tab = np.empty((len(self.cd_betas), len(self.dl)))
        for i, b in enumerate(self.cd_betas):
            yc = ta.cd_chi_pp(self.w, float(b))
            lwm = self.dl[int(np.argmax(yc))]
            y2 = ta.cd_chi_pp(10.0 ** (self.dl + lwm), float(b))
            self.cd_tab[i] = np.log10(np.maximum(y2 / np.max(y2), 1e-30))

    def eval_gg(self, x, beta):
        # Linear interpolation in beta between tabulated rows
        bf = np.clip(beta, self.gg_betas[0], self.gg_betas[-1])
        idx = int(np.searchsorted(self.gg_betas, bf) - 1)
        idx = max(0, min(idx, len(self.gg_betas) - 2))
        t = (bf - self.gg_betas[idx]) / (self.gg_betas[idx + 1] - self.gg_betas[idx])
        curve = (1.0 - t) * self.gg_tab[idx] + t * self.gg_tab[idx + 1]
        return np.interp(x, self.dl, curve)

    def eval_kww(self, x, beta):
        bf = np.clip(beta, self.kww_betas[0], self.kww_betas[-1])
        idx = int(np.searchsorted(self.kww_betas, bf) - 1)
        idx = max(0, min(idx, len(self.kww_betas) - 2))
        t = (bf - self.kww_betas[idx]) / (self.kww_betas[idx + 1] - self.kww_betas[idx])
        curve = (1.0 - t) * self.kww_tab[idx] + t * self.kww_tab[idx + 1]
        return np.interp(x, self.dl, curve)

    def eval_cd(self, x, beta):
        bf = np.clip(beta, self.cd_betas[0], self.cd_betas[-1])
        idx = int(np.searchsorted(self.cd_betas, bf) - 1)
        idx = max(0, min(idx, len(self.cd_betas) - 2))
        t = (bf - self.cd_betas[idx]) / (self.cd_betas[idx + 1] - self.cd_betas[idx])
        curve = (1.0 - t) * self.cd_tab[idx] + t * self.cd_tab[idx + 1]
        return np.interp(x, self.dl, curve)

    def eval_hn(self, x, alpha, gamma):
        y = ta.hn_chi_pp(10.0 ** x, alpha, gamma)
        return np.log10(np.maximum(y, 1e-30))


# ---------------------------------------------------------------------------
# Peak finding & model-free metrics
# ---------------------------------------------------------------------------

def extract_peak_and_metrics(rec: lr.SpectrumRecord):
    lf = np.log10(rec.freq_Hz)
    ly = np.log10(rec.loss)
    n = len(lf)
    if n < 12:
        return None, "too_few_pts"

    # Find highest peak that is strictly interior (avoid conductivity upturn at lowest f!)
    # Identify interior local maxima (within +/-2 points)
    peaks = []
    for i in range(2, n - 2):
        if ly[i] >= np.max(ly[max(0, i - 2):min(n, i + 3)]):
            peaks.append(i)
    if not peaks:
        return None, "no_interior_peak"
    # Pick the tallest interior peak (ignoring sharp 1-point noise spikes: require neighbors close)
    valid_peaks = []
    for i in peaks:
        if ly[i] - max(ly[i - 1], ly[i + 1]) < 0.25:
            valid_peaks.append(i)
    if not valid_peaks:
        return None, "spike_only"
    ip = max(valid_peaks, key=lambda i: ly[i])

    # Local quadratic on near-peak points, falling back to up to 7 neighbors.
    near = np.where((np.abs(lf - lf[ip]) <= 0.45) & (ly >= ly[ip] - 0.12))[0]
    if len(near) < 5:
        near = np.arange(max(0, ip - 3), min(n, ip + 4))
    if len(near) >= 4:
        c = np.polyfit(lf[near] - lf[ip], ly[near], 2)
        if c[0] < -1e-4:
            dx = -c[1] / (2.0 * c[0])
            if abs(dx) <= 0.35:
                lfm = lf[ip] + dx
                lym = float(c[0] * dx * dx + c[1] * dx + c[2])
            else:
                lfm, lym = float(lf[ip]), float(ly[ip])
        else:
            lfm, lym = float(lf[ip]), float(ly[ip])
    else:
        lfm, lym = float(lf[ip]), float(ly[ip])

    dl = lf - lfm
    lyn = ly - lym  # log10(loss / loss_max)

    # Check coverage on left and right
    lo_dec = float(-dl[0])
    hi_dec = float(dl[-1])

    # Detect low-freq DC conductivity upturn: walk left from peak while lyn decreases
    i_left_min = 0
    for i in range(ip - 1, 0, -1):
        if lyn[i - 1] > lyn[i] + 0.015 and lyn[i] < -0.15:
            i_left_min = i
            break

    # Half-max crossings (walking outward from ip to avoid DC-cond or secondary peaks)
    dl_lo = None
    for i in range(ip, i_left_min, -1):
        if lyn[i - 1] <= -np.log10(2.0) <= lyn[i]:
            t = (-np.log10(2.0) - lyn[i - 1]) / (lyn[i] - lyn[i - 1] + 1e-30)
            dl_lo = float(dl[i - 1] + t * (dl[i] - dl[i - 1]))
            break
    dl_hi = None
    for i in range(ip, n - 1):
        if lyn[i] >= -np.log10(2.0) >= lyn[i + 1]:
            t = (-np.log10(2.0) - lyn[i]) / (lyn[i + 1] - lyn[i] + 1e-30)
            dl_hi = float(dl[i] + t * (dl[i + 1] - dl[i]))
            break

    w_half = float(dl_hi - dl_lo) if (dl_lo is not None and dl_hi is not None) else None
    asym = float(dl_hi / (-dl_lo)) if (dl_lo is not None and dl_hi is not None and dl_lo < 0) else None

    # Local quadratic derivative d(log10 loss)/d(log10 f) on high-frequency side
    def min_slope_in_window(half_win_dec, om_max):
        if hi_dec < min(0.8, om_max - 0.1):
            return None, None
        slopes = []
        locs = []
        # Evaluate at data points with 0.12 <= dl <= om_max
        for i in range(ip, n):
            if dl[i] < 0.12 or dl[i] > om_max:
                continue
            win = np.where((np.abs(dl - dl[i]) <= half_win_dec) & (dl >= 0.0))[0]
            if len(win) < 4:
                continue
            cw = np.polyfit(dl[win] - dl[i], lyn[win], 2)
            slopes.append(float(cw[1]))
            locs.append(float(dl[i]))
        if not slopes:
            return None, None
        idx_m = int(np.argmin(slopes))
        return float(-slopes[idx_m]), float(locs[idx_m])

    # Check if there is a clear second peak (beta-peak or alpha-peak below Debye)
    sec_peaks_lo = [k for k in valid_peaks if k < ip and dl[k] < -0.5]
    sec_peaks_hi = [k for k in valid_peaks if k > ip and dl[k] > 0.5]

    # Also detect DC conductivity slope on low-freq side
    dc_cond = False
    if i_left_min > 0 and lyn[0] > lyn[i_left_min] + 0.08:
        dc_cond = True

    b15, loc15 = min_slope_in_window(0.20, 1.5)
    b20, loc20 = min_slope_in_window(0.20, 2.0)
    b25, loc25 = min_slope_in_window(0.20, 2.5)
    b20_w35, _ = min_slope_in_window(0.35, 2.0)

    # Low-freq dielectric strength proxy if real part exists (guard uncalibrated bridge scales like DC705 JCP130)
    deps_proxy = None
    if rec.real is not None and rec.modality in ("diel", "diel_highP"):
        lo_r = rec.real[i_left_min:max(i_left_min + 3, 4)]
        hi_r = rec.real[-4:]
        if np.all(np.isfinite(lo_r)) and np.all(np.isfinite(hi_r)):
            dv = float(np.median(lo_r) - np.median(hi_r))
            if 0 < dv <= 1e5:
                deps_proxy = dv

    meta = {
        "log10_fmax": lfm,
        "log10_ymax": lym,
        "lo_dec": lo_dec,
        "hi_dec": hi_dec,
        "dl_lo": dl_lo,
        "dl_hi": dl_hi,
        "w_half": w_half,
        "asym": asym,
        "beta_min_1.5": b15,
        "beta_min_2.0": b20,
        "beta_min_2.5": b25,
        "beta_min_2.0_w35": b20_w35,
        "loc_beta_min_2.0": loc20,
        "dc_cond_flag": int(dc_cond),
        "n_sec_peaks_lo": len(sec_peaks_lo),
        "n_sec_peaks_hi": len(sec_peaks_hi),
        "_other_hi_maxima_x": dl[sec_peaks_hi],
        "deps_proxy": deps_proxy,
        "T_times_ymax": float(rec.temp_K * (10.0 ** lym)),
        "T_times_deps": float(rec.temp_K * deps_proxy) if deps_proxy is not None else None,
        "_dl": dl,
        "_lyn": lyn,
        "_i_left_min": i_left_min,
        "_n": n,
    }
    return meta, "ok"


# ---------------------------------------------------------------------------
# Fitting competing models in log10(chi'' / chi''_max)
# ---------------------------------------------------------------------------

def peak_coverage_reason(meta):
    """Reason for excluding an extracted peak before fitting, in QC order."""
    if meta["lo_dec"] < 0.6:
        return "cov_lo_lt_0.6"
    if meta["hi_dec"] < 1.2:
        return "cov_hi_lt_1.2"
    if meta["w_half"] is None:
        return "cov_no_whalf"
    if meta["w_half"] < 1.10:
        return "sub_debye_artifact"
    return "ok"


def window_mask(dl, lyn, i_left_min, win=(-0.8, 1.5)):
    """Select measured points without rebinning or extrapolation."""
    return ((np.arange(len(dl)) >= i_left_min) & (dl >= win[0]) &
            (dl <= win[1]) & (lyn >= -2.5))


def fit_fixed(lib, x, y, template_y):
    def res(p):
        return p[0] + np.interp(x - p[1], lib.dl, template_y) - y
    r = optimize.least_squares(res, [0.0, 0.0], bounds=([-0.5, -0.5], [0.5, 0.5]), xtol=1e-6, ftol=1e-6)
    rmse = float(np.sqrt(np.mean(r.fun ** 2)))
    maxe = float(np.max(np.abs(r.fun)))
    return {"rmse": rmse, "max_err": maxe, "amp": float(r.x[0]), "shift": float(r.x[1]), "k": 2}


def fit_1p(x, y, eval_fn, grid_b, b_lo, b_hi):
    # Quick coarse scan for global minimum
    best_b = grid_b[0]
    best_s = np.inf
    for bg in grid_b:
        yp = eval_fn(x, bg)
        s = float(np.mean((yp - y) ** 2))
        if s < best_s:
            best_s = s
            best_b = bg
    def res(p):
        return p[0] + eval_fn(x - p[1], p[2]) - y
    r = optimize.least_squares(res, [0.0, 0.0, float(best_b)],
                               bounds=([-0.5, -0.5, b_lo], [0.5, 0.5, b_hi]), xtol=1e-6, ftol=1e-6)
    rmse = float(np.sqrt(np.mean(r.fun ** 2)))
    maxe = float(np.max(np.abs(r.fun)))
    return {"rmse": rmse, "max_err": maxe, "beta": float(r.x[2]), "amp": float(r.x[0]), "shift": float(r.x[1]), "k": 3}


def fit_gg_free(lib, x, y):
    """Original GG fit. The caller checks coverage and flags any short diagnostic fits."""
    return fit_1p(x, y, lib.eval_gg, np.arange(0.25, 1.15, 0.05), 0.20, 1.30)


def fit_models_on_window(lib: ModelLibrary, dl, lyn, i_left_min, win=(-0.8, 1.5), sigma_ref=0.015):
    mk = window_mask(dl, lyn, i_left_min, win)
    x = dl[mk]
    y = lyn[mk]
    if len(x) < 10:
        return None
    span = float(x[-1] - x[0])
    if span < 1.2:
        return None
    # Heuristic number of independent points for the model ranking sensitivity test.
    n_eff = max(6.0, 3.0 * span)

    def fit_hn():
        # Start from best CD fit
        def res(p):
            amp, sh, a, g = p
            yp = lib.eval_hn(x - sh, a, g)
            # Peak-normalize? Free amp handles scaling!
            return amp + yp - y
        best_s = np.inf
        p_init = [0.3, 0.0, 0.9, 0.5]
        for a0 in [0.65, 0.85, 0.98]:
            for g0 in [0.35, 0.55, 0.80]:
                yp = lib.eval_hn(x, a0, g0)
                amp0 = float(np.median(y - yp))
                s = float(np.mean((amp0 + yp - y) ** 2))
                if s < best_s:
                    best_s = s
                    p_init = [amp0, 0.0, a0, g0]
        r = optimize.least_squares(res, p_init,
                                   bounds=([-2.0, -0.8, 0.25, 0.15], [3.0, 0.8, 1.0, 1.5]),
                                   xtol=1e-6, ftol=1e-6, max_nfev=250)
        rmse = float(np.sqrt(np.mean(r.fun ** 2)))
        maxe = float(np.max(np.abs(r.fun)))
        return {"rmse": rmse, "max_err": maxe, "alpha": float(r.x[2]), "gamma": float(r.x[3]),
                "beta_eff": float(r.x[2] * r.x[3]), "k": 4}

    res_gg50 = fit_fixed(lib, x, y, lib.gg_050)
    res_cd50 = fit_fixed(lib, x, y, lib.cd_050)
    res_kw50 = fit_fixed(lib, x, y, lib.kww_050)
    res_kw67 = fit_fixed(lib, x, y, lib.kww_067)
    res_gg = fit_gg_free(lib, x, y)
    res_cd = fit_1p(x, y, lib.eval_cd, np.arange(0.25, 1.00, 0.05), 0.20, 1.00)
    res_kw = fit_1p(x, y, lib.eval_kww, np.arange(0.30, 1.00, 0.05), 0.26, 1.00)
    res_hn = fit_hn()

    def bic(m):
        return float(n_eff * (m["rmse"] / sigma_ref) ** 2 + m["k"] * np.log(n_eff))

    def aic(m):
        return float(n_eff * (m["rmse"] / sigma_ref) ** 2 + 2.0 * m["k"])

    models = {
        "GG2_0.5": res_gg50, "CD_0.5": res_cd50, "KWW_0.5": res_kw50, "KWW_0.67": res_kw67,
        "GG2_free": res_gg, "CD_free": res_cd, "KWW_free": res_kw, "HN_free": res_hn,
    }
    bics = {k: bic(v) for k, v in models.items()}
    aics = {k: aic(v) for k, v in models.items()}
    best_bic = min(bics, key=bics.get)
    best_aic = min(aics, key=aics.get)

    # Compute excess-wing residual relative to GG2_free at +2.0 dec (if covered)
    ew_20 = None
    m20 = np.where((dl >= 1.85) & (dl <= 2.15))[0]
    if len(m20) >= 1:
        pred = res_gg["amp"] + lib.eval_gg(dl[m20] - res_gg["shift"], res_gg["beta"])
        ew_20 = float(np.median(lyn[m20] - pred))

    return {
        "n_pts": int(len(x)),
        "span_dec": float(span),
        "n_eff": float(n_eff),
        "models": models,
        "bics": bics,
        "aics": aics,
        "best_bic": best_bic,
        "best_aic": best_aic,
        "dBIC_GG2free_minus_GG2_0.5": float(bics["GG2_free"] - bics["GG2_0.5"]),
        "dBIC_HN_minus_GG2_0.5": float(bics["HN_free"] - bics["GG2_0.5"]),
        "ew_excess_at_2.0": ew_20,
    }


# ---------------------------------------------------------------------------
# Two-component Debye + GG(2, beta) decomposition for monoalcohols
# ---------------------------------------------------------------------------

def debye_alpha_decomp(lib: ModelLibrary, dl, lyn, i_left_min):
    """
    Fit log10[ (1-f)*GG_2(x - sh_a, beta_a) + f*Debye(x - sh_d) ] (unit-area components)
    to a monoalcohol dielectric spectrum (e.g., 2-butanol, 2E1H, 5M3H, 6M3H).
    Uses DL relative to the global (Debye) peak so sh_d ~ 0 and sh_a > 0.
    """
    idx = np.arange(len(dl))
    mk = (idx >= i_left_min) & (dl >= -0.9) & (dl <= 2.8) & (lyn >= -3.0)
    x = dl[mk]
    y = lyn[mk]
    if len(x) < 15:
        return None
    # Convert GG lookup to unit area (2/pi)*int = 1: note GG_tab is peak-normalized; scale to unit area
    def unit_gg(xv, beta):
        # GG integral ratio relative to Debye: integrate numerically on lib.dl
        yv = 10.0 ** lib.eval_gg(lib.dl, beta)
        area = float(np.trapezoid(yv, lib.dl * np.log(10.0)) * 2.0 / np.pi)
        return (10.0 ** lib.eval_gg(xv, beta)) / area

    def unit_deb(xv):
        w = 10.0 ** xv
        return w / (1.0 + w * w)

    # Precompute quick grids for initial guess
    best_cost = np.inf
    p0 = [0.0, 0.85, 0.0, 0.8, 0.5]
    for f0 in [0.5, 0.75, 0.90]:
        for sa0 in [0.4, 0.9, 1.4, 2.0]:
            ya = unit_gg(x - sa0, 0.50)
            yd = unit_deb(x)
            pred = np.log10(np.maximum((1.0 - f0) * ya + f0 * yd, 1e-30))
            amp0 = float(np.median(y - pred))
            cost = float(np.mean((amp0 + pred - y) ** 2))
            if cost < best_cost:
                best_cost = cost
                p0 = [amp0, f0, 0.0, sa0, 0.50]

    def res_fix(p):
        amp, f, sd, sa = p
        pred = np.log10(np.maximum((1.0 - f) * unit_gg(x - sa, 0.50) + f * unit_deb(x - sd), 1e-30))
        return amp + pred - y

    r_fix = optimize.least_squares(res_fix, p0[:4], bounds=([-1.0, 0.0, -0.3, 0.1], [2.5, 0.999, 0.3, 3.5]), xtol=1e-6)
    rmse_fix = float(np.sqrt(np.mean(r_fix.fun ** 2)))

    def res_free(p):
        amp, f, sd, sa, ba = p
        pred = np.log10(np.maximum((1.0 - f) * unit_gg(x - sa, ba) + f * unit_deb(x - sd), 1e-30))
        return amp + pred - y

    r_free = optimize.least_squares(
        res_free, [r_fix.x[0], r_fix.x[1], r_fix.x[2], r_fix.x[3], 0.50],
        bounds=([-1.0, 0.0, -0.3, 0.1, 0.25], [2.5, 0.999, 0.3, 3.5, 1.0]), xtol=1e-6
    )
    rmse_free = float(np.sqrt(np.mean(r_free.fun ** 2)))
    f_est = float(r_free.x[1])
    gK_eff = 1.0 / max(1.0 - f_est, 1e-4)
    return {
        "n_pts": int(len(x)),
        "fixed_GG2_0.5": {
            "f_Debye": float(r_fix.x[1]),
            "one_over_1_minus_f_Debye": float(1.0 / max(1.0 - r_fix.x[1], 1e-4)),
            "log10_r_wd_over_wa": float(r_fix.x[2] - r_fix.x[3]),
            "rmse_log10": rmse_fix,
        },
        "free_GG2_beta": {
            "f_Debye": f_est,
            "one_over_1_minus_f_Debye": float(gK_eff),
            "log10_r_wd_over_wa": float(r_free.x[2] - r_free.x[3]),
            "beta_alpha_resid": float(r_free.x[4]),
            "rmse_log10": rmse_free,
        },
    }


# ---------------------------------------------------------------------------
# Main analysis pipeline
# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path(".tmp/PC-003234"))
    args = ap.parse_args()

    extracted = args.data_dir / "extracted"
    cache = args.data_dir / "model_lib_cache.npz"
    lib = ModelLibrary(cache_path=cache)

    duplicate_log = []
    records = lr.load_all(extracted, duplicate_log)
    print(f"Loaded {len(records)} spectrum records.")

    # 1. Process every spectrum
    per_spec = []
    passed_objs = []  # store (record, meta, fit_primary)
    qc_fail = defaultdict(int)
    for rec in records:
        meta, status = extract_peak_and_metrics(rec)
        if status != "ok":
            qc_fail[status] += 1
            continue
        reason = peak_coverage_reason(meta)
        if reason != "ok":
            if reason.startswith("cov_"):
                qc_fail["insufficient_peak_coverage"] += 1
            qc_fail[reason] += 1
            continue
        fit_p = fit_models_on_window(lib, meta["_dl"], meta["_lyn"], meta["_i_left_min"], win=(-0.8, 1.5))
        if fit_p is None:
            qc_fail["fit_window_too_sparse"] += 1
            continue

        # Sensitivity windows
        fit_w12 = fit_models_on_window(lib, meta["_dl"], meta["_lyn"], meta["_i_left_min"], win=(-0.8, 1.2))
        fit_w20 = fit_models_on_window(lib, meta["_dl"], meta["_lyn"], meta["_i_left_min"], win=(-0.8, 2.0))
        fit_w25 = fit_models_on_window(lib, meta["_dl"], meta["_lyn"], meta["_i_left_min"], win=(-1.0, 2.5))

        row = {
            "dataset": rec.dataset,
            "liquid": rec.liquid,
            "chem_class": rec.chem_class,
            "modality": rec.modality,
            "temp_K": round(rec.temp_K, 3),
            "pres_MPa": round(rec.pres_MPa, 2),
            "log10_fmax": round(meta["log10_fmax"], 4),
            "log10_ymax": round(meta["log10_ymax"], 4),
            "lo_dec": round(meta["lo_dec"], 3),
            "hi_dec": round(meta["hi_dec"], 3),
            "w_half": round(meta["w_half"], 4),
            "asym": round(meta["asym"], 4) if meta["asym"] is not None else None,
            "beta_min_1.5": round(meta["beta_min_1.5"], 4) if meta["beta_min_1.5"] is not None else None,
            "beta_min_2.0": round(meta["beta_min_2.0"], 4) if meta["beta_min_2.0"] is not None else None,
            "beta_min_2.5": round(meta["beta_min_2.5"], 4) if meta["beta_min_2.5"] is not None else None,
            "beta_min_2.0_w35": round(meta["beta_min_2.0_w35"], 4) if meta["beta_min_2.0_w35"] is not None else None,
            "dc_cond_flag": meta["dc_cond_flag"],
            "n_sec_hi": meta["n_sec_peaks_hi"],
            "n_sec_lo": meta["n_sec_peaks_lo"],
            "T_times_deps": round(meta["T_times_deps"], 2) if meta["T_times_deps"] is not None else None,
            # Primary window [-0.8, 1.5]
            "rmse_GG2_0.5": fit_p["models"]["GG2_0.5"]["rmse"],
            "rmse_CD_0.5": round(fit_p["models"]["CD_0.5"]["rmse"], 5),
            "rmse_KWW_0.5": round(fit_p["models"]["KWW_0.5"]["rmse"], 5),
            "rmse_KWW_0.67": round(fit_p["models"]["KWW_0.67"]["rmse"], 5),
            "beta_GG2_free": round(fit_p["models"]["GG2_free"]["beta"], 4),
            "rmse_GG2_free": round(fit_p["models"]["GG2_free"]["rmse"], 5),
            "beta_CD_free": round(fit_p["models"]["CD_free"]["beta"], 4),
            "rmse_CD_free": round(fit_p["models"]["CD_free"]["rmse"], 5),
            "beta_KWW_free": round(fit_p["models"]["KWW_free"]["beta"], 4),
            "rmse_KWW_free": round(fit_p["models"]["KWW_free"]["rmse"], 5),
            "alpha_HN": round(fit_p["models"]["HN_free"]["alpha"], 4),
            "gamma_HN": round(fit_p["models"]["HN_free"]["gamma"], 4),
            "rmse_HN": round(fit_p["models"]["HN_free"]["rmse"], 5),
            "best_bic": fit_p["best_bic"],
            "best_aic": fit_p["best_aic"],
            "dBIC_GG2free_vs_0.5": round(fit_p["dBIC_GG2free_minus_GG2_0.5"], 3),
            "ew_excess_2.0": round(fit_p["ew_excess_at_2.0"], 4) if fit_p["ew_excess_at_2.0"] is not None else None,
            # Window sensitivity
            "rmse_GG2_0.5_w12": round(fit_w12["models"]["GG2_0.5"]["rmse"], 5) if fit_w12 else None,
            "rmse_GG2_0.5_w20": round(fit_w20["models"]["GG2_0.5"]["rmse"], 5) if fit_w20 else None,
            "rmse_GG2_0.5_w25": round(fit_w25["models"]["GG2_0.5"]["rmse"], 5) if fit_w25 else None,
            "rmse_KWW0.67_w20": round(fit_w20["models"]["KWW_0.67"]["rmse"], 5) if fit_w20 else None,
            "beta_GG2_w20": round(fit_w20["models"]["GG2_free"]["beta"], 4) if fit_w20 else None,
            "beta_KWW_w20": round(fit_w20["models"]["KWW_free"]["beta"], 4) if fit_w20 else None,
            "beta_CD_w20": round(fit_w20["models"]["CD_free"]["beta"], 4) if fit_w20 else None,
        }
        per_spec.append(row)
        passed_objs.append((rec, meta, fit_p, row))

    print(f"QC passed: {len(per_spec)} / {len(records)} spectra. Fail counts: {dict(qc_fail)}")
    with open(OUT_DIR / "per_spectrum_metrics.csv", "w", newline="") as f:
        w = csv.DictWriter(f, lineterminator="\n", fieldnames=list(per_spec[0].keys()))
        w.writeheader()
        w.writerows(per_spec)

    # 2. Cross-check against Nielsen 2009 1MinimumSlope table
    ms_table = lr.load_nielsen_minslope_table(extracted)
    ms_by_liq = defaultdict(list)
    for x in ms_table:
        ms_by_liq[x["abbrev"]].append(x)
    # Retain the original file-stem matching rule for a reproducible
    # audit of the previous 85 matches. This is a subset, not a census.
    # "Xyl" is a header, not a file stem, so this rule misses Xylitol.
    legacy_alias = {"Glycerol": "Gly", "Sorbitol": "Sor", "Xylitol": "Xyl",
                    "5PPE": "PPE"}
    diffs_b, diffs_w = [], []
    matched_entries = set()
    debye_hwhm = np.log10(2.0 + np.sqrt(3.0))
    for rec, meta, _, _ in passed_objs:
        if rec.dataset != "JCP130_2009":
            continue
        ab = legacy_alias.get(rec.liquid, rec.liquid)
        if ab not in ms_by_liq:
            continue
        cand = min(ms_by_liq[ab], key=lambda x: abs(x["temp_K"] - rec.temp_K))
        if (abs(cand["temp_K"] - rec.temp_K) < 0.6 and
                abs(cand["log10_fmax"] - meta["log10_fmax"]) < 0.15):
            matched_entries.add((ab, cand["temp_K"], cand["log10_fmax"]))
            if meta["beta_min_2.0"] is not None:
                diffs_b.append(meta["beta_min_2.0"] - cand["beta_min"])
            # Table column 5 is Nielsen's dimensionless right half-width,
            # not the full width used elsewhere in this analysis.
            diffs_w.append(meta["dl_hi"] / debye_hwhm - cand["right_half_width_in_Debye_units"])
    crosscheck = {
        "selection": "Original JCP130_2009 file-stem subset, nearest T with |dT| < 0.6 K and |dlog10_fmax| < 0.15",
        "n_matched_spectra": len(diffs_w),
        "n_distinct_table_entries": len(matched_entries),
        "n_with_slope": len(diffs_b),
        "right_half_width_Debye_divisor_dec": float(debye_hwhm),
        "right_half_width_Debye_units_median_diff": float(np.median(diffs_w)),
        "right_half_width_Debye_units_iqr_diff": float(np.subtract(*np.percentile(diffs_w, [75, 25]))),
        "beta_min_median_diff": float(np.median(diffs_b)),
        "beta_min_iqr_diff": float(np.subtract(*np.percentile(diffs_b, [75, 25]))),
        "beta_min_median_abs_diff": float(np.median(np.abs(diffs_b))),
    }
    print(f"Nielsen 2009 comparison: {len(diffs_w)} right widths, {len(diffs_b)} slopes, "
          f"median slope-magnitude difference {crosscheck['beta_min_median_diff']:+.6f}")

    # Direct comparison with Fig. 6, separate from the legacy check. Use
    # published file names and also include JCP123_2005, the source of the
    # exact DC704 temperature matches. Do not pool loosely matched scans.
    focus = {}
    for liquid, stem in (("DC704", "DC704"), ("5PPE", "PPE"), ("Glycerol", "Gly"), ("TPE", "TPE")):
        tab = sorted(ms_by_liq[stem], key=lambda r: r["temp_K"])
        signed = [r["alpha_min"] for r in tab]
        pairs = []
        for cand in tab:
            hits = [(r, m, row) for r, m, _, row in passed_objs
                    if r.modality == "diel" and r.liquid == liquid
                    and abs(r.temp_K - cand["temp_K"]) < 0.001
                    and abs(m["log10_fmax"] - cand["log10_fmax"]) < 0.15]
            if len(hits) == 1:
                r, m, row = hits[0]
                pairs.append({
                    "source": r.dataset, "T_K": round(r.temp_K, 3),
                    "table_alpha_min": round(cand["alpha_min"], 6),
                    "our_beta_min_2.0": row["beta_min_2.0"],
                    "our_beta_GG2": row["beta_GG2_free"],
                    "our_fixed_RMSE": row["rmse_GG2_0.5"],
                })
        focus[liquid] = {
            "table_file": "1MinimumSlope/" + stem + ".dat",
            "n_table": len(tab),
            "table_T_K": [round(tab[0]["temp_K"], 4), round(tab[-1]["temp_K"], 4)],
            "table_alpha_min_range": [round(min(signed), 6), round(max(signed), 6)],
            "table_alpha_min_cold_to_hot": [round(signed[0], 6), round(signed[-1], 6)],
            "n_same_T_QC_pairs": len(pairs),
            "pairs": pairs,
        }

    # 3. Per-liquid x modality summary + TTS collapse + drift slopes
    groups = defaultdict(list)
    for obj in passed_objs:
        rec, meta, fit_p, row = obj
        if rec.modality == "diel_highP":
            continue
        groups[(rec.liquid, rec.modality, rec.chem_class)].append(obj)

    rng = np.random.default_rng(42)
    liq_summary = []
    for (liq, mod, cclass), objs in sorted(groups.items()):
        objs.sort(key=lambda o: o[0].temp_K)
        # Prefer primary dataset if duplicate liquid appears in multiple datasets
        temps = np.array([o[0].temp_K for o in objs])
        lfms = np.array([o[1]["log10_fmax"] for o in objs])
        whs = np.array([o[3]["w_half"] for o in objs])
        b20s = np.array([o[3]["beta_min_2.0"] for o in objs if o[3]["beta_min_2.0"] is not None])
        lfms_b = np.array([o[1]["log10_fmax"] for o in objs if o[3]["beta_min_2.0"] is not None])
        rmse_gg50 = np.array([o[3]["rmse_GG2_0.5"] for o in objs])
        rmse_cd50 = np.array([o[3]["rmse_CD_0.5"] for o in objs])
        rmse_kw50 = np.array([o[3]["rmse_KWW_0.5"] for o in objs])
        rmse_kw67 = np.array([o[3]["rmse_KWW_0.67"] for o in objs])
        b_gg = np.array([o[3]["beta_GG2_free"] for o in objs])
        b_cd = np.array([o[3]["beta_CD_free"] for o in objs])
        b_kw = np.array([o[3]["beta_KWW_free"] for o in objs])
        rmse_gg_f = np.array([o[3]["rmse_GG2_free"] for o in objs])
        rmse_hn = np.array([o[3]["rmse_HN"] for o in objs])
        a_hn = np.array([o[3]["alpha_HN"] for o in objs])
        g_hn = np.array([o[3]["gamma_HN"] for o in objs])
        rmse_gg50_w20 = np.array([o[3]["rmse_GG2_0.5_w20"] for o in objs if o[3]["rmse_GG2_0.5_w20"] is not None])
        ew20 = np.array([o[3]["ew_excess_2.0"] for o in objs if o[3]["ew_excess_2.0"] is not None])

        # TTS collapse RMS across temperatures on common grid [-0.8, 1.5]
        tts_rms_15 = None
        if len(objs) >= 2:
            grid = np.linspace(-0.8, 1.5, 47)
            mat = []
            for o in objs:
                dl_o, lyn_o = o[1]["_dl"], o[1]["_lyn"]
                if dl_o[0] <= -0.6 and dl_o[-1] >= 1.3:
                    val = np.interp(grid, dl_o, lyn_o, left=np.nan, right=np.nan)
                    mat.append(val)
            if len(mat) >= 2:
                M = np.vstack(mat)
                supported = np.sum(np.isfinite(M), axis=0) >= 2
                stds = np.nanstd(M[:, supported], axis=0, ddof=1)
                ok = np.isfinite(stds)
                if np.any(ok):
                    tts_rms_15 = float(np.sqrt(np.nanmean(stds[ok] ** 2)))

        # Drift slope dw1/2 / d(log10 fmax) and dbeta / d(log10 fmax)
        dw_slope, dw_se = None, None
        db_slope, db_se = None, None
        if len(objs) >= 4 and (np.max(lfms) - np.min(lfms)) >= 0.8:
            lr_w = stats.linregress(lfms, whs)
            dw_slope, dw_se = float(lr_w.slope), float(lr_w.stderr)
        if len(b20s) >= 4 and (np.max(lfms_b) - np.min(lfms_b)) >= 0.8:
            lr_b = stats.linregress(lfms_b, b20s)
            db_slope, db_se = float(lr_b.slope), float(lr_b.stderr)

        # Apply the cutoff before rounding. Keep the old 5-decimal rule
        # (round each scan, then round the median) as a sensitivity check.
        med_gg50 = float(np.median(rmse_gg50))
        legacy_gg50 = round(float(np.median([round(float(v), 5) for v in rmse_gg50])), 5)
        med_kw67 = float(np.median(rmse_kw67))
        med_cd50 = float(np.median(rmse_cd50))
        med_kw50 = float(np.median(rmse_kw50))
        # Also evaluate LOW-T (deeply supercooled) subset: log10 fmax <= 1.5 (tau >= 5 ms)
        deep_mk = lfms <= 1.5
        n_deep = int(np.sum(deep_mk))
        med_gg50_deep = float(np.median(rmse_gg50[deep_mk])) if n_deep >= 1 else None
        med_kw67_deep = float(np.median(rmse_kw67[deep_mk])) if n_deep >= 1 else None
        med_bgg_deep = float(np.median(b_gg[deep_mk])) if n_deep >= 1 else None
        med_wh_deep = float(np.median(whs[deep_mk])) if n_deep >= 1 else None
        b20_deep_vals = [o[3]["beta_min_2.0"] for o in objs if o[1]["log10_fmax"] <= 1.5 and o[3]["beta_min_2.0"] is not None]
        med_b20_deep = float(np.median(b20_deep_vals)) if b20_deep_vals else None

        # Best BIC model fraction
        bic_counts = defaultdict(int)
        for o in objs:
            bic_counts[o[3]["best_bic"]] += 1
        top_bic = max(bic_counts, key=bic_counts.get)

        liq_summary.append({
            "liquid": liq,
            "modality": mod,
            "chem_class": cclass,
            "n_spec": len(objs),
            "n_deep_fmax_le_1.5": n_deep,
            "T_min_K": round(float(np.min(temps)), 2),
            "T_max_K": round(float(np.max(temps)), 2),
            "log10_fmax_min": round(float(np.min(lfms)), 2),
            "log10_fmax_max": round(float(np.max(lfms)), 2),
            "med_w_half": round(float(np.median(whs)), 4),
            "iqr_w_half": round(float(np.subtract(*np.percentile(whs, [75, 25]))), 4) if len(whs) > 1 else 0.0,
            "med_beta_min_2.0": round(float(np.median(b20s)), 4) if len(b20s) else None,
            "med_beta_GG2": round(float(np.median(b_gg)), 4),
            "iqr_beta_GG2": round(float(np.subtract(*np.percentile(b_gg, [75, 25]))), 4) if len(b_gg) > 1 else 0.0,
            "med_beta_CD": round(float(np.median(b_cd)), 4),
            "med_beta_KWW": round(float(np.median(b_kw)), 4),
            "med_alpha_HN": round(float(np.median(a_hn)), 4),
            "med_gamma_HN": round(float(np.median(g_hn)), 4),
            "med_rmse_GG2_0.5": med_gg50,
            "legacy_round5_med_rmse_GG2_0.5": legacy_gg50,
            "med_rmse_CD_0.5": round(med_cd50, 5),
            "med_rmse_KWW_0.5": round(med_kw50, 5),
            "med_rmse_KWW_0.67": round(med_kw67, 5),
            "med_rmse_GG2_free": round(float(np.median(rmse_gg_f)), 5),
            "med_rmse_HN": round(float(np.median(rmse_hn)), 5),
            "med_rmse_GG2_0.5_w20": round(float(np.median(rmse_gg50_w20)), 5) if len(rmse_gg50_w20) else None,
            "med_ew_excess_2.0": round(float(np.median(ew20)), 4) if len(ew20) else None,
            "deep_med_w_half": round(med_wh_deep, 4) if med_wh_deep is not None else None,
            "deep_med_beta_min_2.0": round(med_b20_deep, 4) if med_b20_deep is not None else None,
            "deep_med_beta_GG2": round(med_bgg_deep, 4) if med_bgg_deep is not None else None,
            "deep_med_rmse_GG2_0.5": round(med_gg50_deep, 5) if med_gg50_deep is not None else None,
            "deep_med_rmse_KWW_0.67": round(med_kw67_deep, 5) if med_kw67_deep is not None else None,
            "tts_rms_15": round(tts_rms_15, 5) if tts_rms_15 is not None else None,
            "dw_dlogf": round(dw_slope, 4) if dw_slope is not None else None,
            "dw_se": round(dw_se, 4) if dw_se is not None else None,
            "db_dlogf": round(db_slope, 4) if db_slope is not None else None,
            "db_se": round(db_se, 4) if db_se is not None else None,
            "top_bic_model": top_bic,
            "compat_GG2_0.5_t015": int(med_gg50 <= 0.015),
            "compat_GG2_0.5_t025": int(med_gg50 <= 0.025),
            "compat_GG2_0.5_t040": int(med_gg50 <= 0.040),
        })

    with open(OUT_DIR / "liquid_modality_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, lineterminator="\n", fieldnames=list(liq_summary[0].keys()))
        w.writeheader()
        w.writerows(liq_summary)

    # 4. Paired Dielectric vs Shear_G at matched log10 fmax (and bulk_K where present!)
    paired_rows = []
    by_liq_mod = defaultdict(list)
    for o in passed_objs:
        if o[0].modality in ("diel", "shear_G", "bulk_K"):
            by_liq_mod[(o[0].liquid, o[0].modality)].append(o)

    all_liqs = sorted(set(k[0] for k in by_liq_mod))
    for liq in all_liqs:
        d_list = by_liq_mod.get((liq, "diel"), [])
        s_list = by_liq_mod.get((liq, "shear_G"), [])
        if not (d_list and s_list):
            continue
        # Find closest pair in log10_fmax, preferring deeply supercooled (log10_fmax near 0.5)
        best_pair = None
        best_score = np.inf
        for do in d_list:
            for so in s_list:
                dfm = abs(do[1]["log10_fmax"] - so[1]["log10_fmax"])
                # Penalize matching far from tau ~ 0.05s only mildly
                score = dfm + 0.03 * abs(do[1]["log10_fmax"] - 0.5)
                if score < best_score:
                    best_score = score
                    best_pair = (do, so)
        do, so = best_pair
        dfm = abs(do[1]["log10_fmax"] - so[1]["log10_fmax"])
        # Also compute matched-TEMPERATURE timescale decoupling log10(fmax_G / fmax_diel)
        best_T = min(((d, s) for d in d_list for s in s_list), key=lambda p: abs(p[0][0].temp_K - p[1][0].temp_K))
        dT = abs(best_T[0][0].temp_K - best_T[1][0].temp_K)
        decouple = float(best_T[1][1]["log10_fmax"] - best_T[0][1]["log10_fmax"]) if dT <= 1.5 else None

        # Compare normalized spectra directly on overlapping [-0.8, 1.5]
        g_cmp = np.linspace(-0.8, 1.5, 47)
        yd = np.interp(g_cmp, do[1]["_dl"], do[1]["_lyn"], left=np.nan, right=np.nan)
        ys = np.interp(g_cmp, so[1]["_dl"], so[1]["_lyn"], left=np.nan, right=np.nan)
        ok = np.isfinite(yd) & np.isfinite(ys)
        diel_vs_shear_rms = float(np.sqrt(np.mean((yd[ok] - ys[ok]) ** 2))) if np.sum(ok) >= 10 else None

        # Bulk K if available
        k_list = by_liq_mod.get((liq, "bulk_K"), [])
        k_rmse_gg, k_wh, k_bgg = None, None, None
        if k_list:
            ko = min(k_list, key=lambda o: abs(o[1]["log10_fmax"] - so[1]["log10_fmax"]))
            k_rmse_gg = ko[3]["rmse_GG2_0.5"]
            k_wh = ko[3]["w_half"]
            k_bgg = ko[3]["beta_GG2_free"]

        paired_rows.append({
            "liquid": liq,
            "chem_class": do[0].chem_class,
            "T_diel_K": do[3]["temp_K"],
            "T_shear_K": so[3]["temp_K"],
            "log10_fmax_diel": do[3]["log10_fmax"],
            "log10_fmax_shear": so[3]["log10_fmax"],
            "delta_log10_fmax": round(float(dfm), 3),
            "decouple_log10_fG_over_fd_sameT": round(decouple, 3) if decouple is not None else None,
            "diel_w_half": do[3]["w_half"],
            "shear_w_half": so[3]["w_half"],
            "diff_w_half_d_minus_s": round(do[3]["w_half"] - so[3]["w_half"], 4),
            "diel_beta_min_2.0": do[3]["beta_min_2.0"],
            "shear_beta_min_2.0": so[3]["beta_min_2.0"],
            "diff_beta_min_d_minus_s": round(do[3]["beta_min_2.0"] - so[3]["beta_min_2.0"], 4) if (do[3]["beta_min_2.0"] and so[3]["beta_min_2.0"]) else None,
            "diel_beta_GG2": do[3]["beta_GG2_free"],
            "shear_beta_GG2": so[3]["beta_GG2_free"],
            "diel_rmse_GG2_0.5": do[3]["rmse_GG2_0.5"],
            "shear_rmse_GG2_0.5": so[3]["rmse_GG2_0.5"],
            "diel_rmse_KWW_0.67": do[3]["rmse_KWW_0.67"],
            "shear_rmse_KWW_0.67": so[3]["rmse_KWW_0.67"],
            "diel_vs_shear_rms_log10": round(diel_vs_shear_rms, 5) if diel_vs_shear_rms is not None else None,
            "T_times_deps_diel": do[3]["T_times_deps"],
            "bulk_K_w_half": k_wh,
            "bulk_K_beta_GG2": k_bgg,
            "bulk_K_rmse_GG2_0.5": k_rmse_gg,
        })

    with open(OUT_DIR / "paired_diel_shear.csv", "w", newline="") as f:
        w = csv.DictWriter(f, lineterminator="\n", fieldnames=list(paired_rows[0].keys()))
        w.writeheader()
        w.writerows(paired_rows)

    # 5. Monoalcohol Debye + alpha decomposition (2-butanol, 2E1H, 5M3H, 6M3H)
    mono_decomp = []
    for liq in ["2-butanol", "2E1H", "5M3H", "6M3H"]:
        d_list = [o for o in passed_objs if o[0].liquid == liq and o[0].modality == "diel" and o[1]["hi_dec"] >= 2.0]
        if not d_list:
            continue
        # Pick the best-resolved dielectric spectrum near log10 fmax ~ 1.0 (so both Debye and alpha fit cleanly)
        d_list.sort(key=lambda o: abs(o[1]["log10_fmax"] - 0.8))
        for o in d_list[:3]:
            dc = debye_alpha_decomp(lib, o[1]["_dl"], o[1]["_lyn"], o[1]["_i_left_min"])
            if dc is None:
                continue
            mono_decomp.append({
                "liquid": liq, "temp_K": o[3]["temp_K"], "log10_fmax_Debye": o[3]["log10_fmax"],
                **dc
            })
            print(f"  Debye+alpha {liq} T={o[3]['temp_K']}K: f={dc['free_GG2_beta']['f_Debye']:.3f}, "
                  f"1/(1-f)={dc['free_GG2_beta']['one_over_1_minus_f_Debye']:.2f}, log10(r)={dc['free_GG2_beta']['log10_r_wd_over_wa']:.2f}, "
                  f"beta_resid={dc['free_GG2_beta']['beta_alpha_resid']:.3f} (rmse={dc['free_GG2_beta']['rmse_log10']:.4f}), "
                  f"fix0.5_rmse={dc['fixed_GG2_0.5']['rmse_log10']:.4f}")

    # 6. High-pressure isochronal superposition (JCP139_2013_HP)
    hp_results = {}
    hp_groups = defaultdict(list)
    for o in passed_objs:
        if o[0].modality == "diel_highP":
            hp_groups[o[0].liquid].append(o)
    for liq, objs in sorted(hp_groups.items()):
        # Cluster into isochronal groups with |delta log10 fmax| <= 0.25
        objs.sort(key=lambda o: o[1]["log10_fmax"])
        clusters = []
        for o in objs:
            placed = False
            for cl in clusters:
                if abs(o[1]["log10_fmax"] - np.mean([x[1]["log10_fmax"] for x in cl])) <= 0.25:
                    cl.append(o)
                    placed = True
                    break
            if not placed:
                clusters.append([o])
        iso_stats = []
        for cl in clusters:
            if len(cl) < 2:
                continue
            ps = [x[0].pres_MPa for x in cl]
            if max(ps) - min(ps) < 20.0:
                continue
            grid = np.linspace(-0.8, 1.5, 47)
            M = np.vstack([np.interp(grid, x[1]["_dl"], x[1]["_lyn"], left=np.nan, right=np.nan) for x in cl])
            supported = np.sum(np.isfinite(M), axis=0) >= 2
            rms = float(np.sqrt(np.mean(np.nanstd(M[:, supported], axis=0, ddof=1) ** 2)))
            whs = [x[3]["w_half"] for x in cl]
            bggs = [x[3]["beta_GG2_free"] for x in cl]
            rggs = [x[3]["rmse_GG2_0.5"] for x in cl]
            iso_stats.append({
                "n": len(cl),
                "mean_log10_fmax": round(float(np.mean([x[1]["log10_fmax"] for x in cl])), 3),
                "T_range_K": [round(float(min(x[0].temp_K for x in cl)), 1), round(float(max(x[0].temp_K for x in cl)), 1)],
                "P_range_MPa": [round(float(min(ps)), 1), round(float(max(ps)), 1)],
                "isochronal_rms_log10": round(rms, 5),
                "w_half_range": [round(min(whs), 4), round(max(whs), 4)],
                "beta_GG2_range": [round(min(bggs), 4), round(max(bggs), 4)],
                "rmse_GG2_0.5_range": [round(min(rggs), 5), round(max(rggs), 5)],
            })
        # Also correlate pressure with beta_GG2 across all spectra of this liquid
        ps_all = np.array([x[0].pres_MPa for x in objs])
        b_all = np.array([x[3]["beta_GG2_free"] for x in objs])
        w_all = np.array([x[3]["w_half"] for x in objs])
        hp_results[liq] = {
            "n_spec": len(objs),
            "P_min_MPa": float(np.min(ps_all)),
            "P_max_MPa": float(np.max(ps_all)),
            "corr_P_beta_GG2_spearman": round(float(stats.spearmanr(ps_all, b_all).statistic), 3) if len(objs) >= 4 else None,
            "corr_P_w_half_spearman": round(float(stats.spearmanr(ps_all, w_all).statistic), 3) if len(objs) >= 4 else None,
            "isochronal_groups": iso_stats,
        }
        print(f"  High-P {liq} (n={len(objs)}, P={np.min(ps_all):.0f}-{np.max(ps_all):.0f} MPa): "
              f"{len(iso_stats)} isochronal groups; rho(P, beta_GG2)={hp_results[liq]['corr_P_beta_GG2_spearman']}")

    # 7. Leave-one-liquid-out median estimates of GG and KWW parameters across
    #    (a) all ambient diel liquids (excluding monoalcohols)
    #    (b) all shear_G liquids (excluding GlyWat mixtures & PIB680 oligomer & monoalcohols)
    #    (c) apolar/weakly polar vdW diel liquids
    #    (d) all shear_G liquids
    def loo_best_beta(subset_rows, beta_col):
        vals = np.array([r[beta_col] for r in subset_rows if r[beta_col] is not None])
        if len(vals) < 3:
            return None
        # Also bootstrap median beta CI (2000 resamples)
        boots = [float(np.median(rng.choice(vals, size=len(vals), replace=True))) for _ in range(2000)]
        # LOO MAE & RMSE of median
        loo_abs = [abs(vals[i] - np.median(np.delete(vals, i))) for i in range(len(vals))]
        return {
            "n_liquids": int(len(vals)),
            "median": round(float(np.median(vals)), 4),
            "ci95_median": [round(float(np.percentile(boots, 2.5)), 4), round(float(np.percentile(boots, 97.5)), 4)],
            "iqr": round(float(np.subtract(*np.percentile(vals, [75, 25]))), 4),
            "min": round(float(np.min(vals)), 4),
            "max": round(float(np.max(vals)), 4),
            "loo_mae": round(float(np.mean(loo_abs)), 4),
        }

    subsets = {
        "diel_all": [r for r in liq_summary if r["modality"] == "diel"],
        "diel_no_monoalcohols": [r for r in liq_summary if r["modality"] == "diel" and "monoalcohol" not in r["chem_class"]],
        "diel_apolar_weakly_polar_vdW": [r for r in liq_summary if r["modality"] == "diel" and r["chem_class"] in ("apolar_vdW", "apolar_vdW_siloxane", "weakly_polar_vdW")],
        "diel_polar_vdW": [r for r in liq_summary if r["modality"] == "diel" and r["chem_class"].startswith("polar_vdW")],
        "diel_H_bonded_polyol": [r for r in liq_summary if r["modality"] == "diel" and r["chem_class"] == "H_bonded_polyol"],
        "shear_all": [r for r in liq_summary if r["modality"] == "shear_G"],
        "shear_molecular_no_mix_no_olig": [r for r in liq_summary if r["modality"] == "shear_G" and r["chem_class"] not in ("H_bonded_mixture", "oligomer_polybutadiene", "oligomer_polyisobutylene")],
        "shear_apolar_weakly_polar_vdW": [r for r in liq_summary if r["modality"] == "shear_G" and r["chem_class"] in ("apolar_vdW", "apolar_vdW_siloxane", "weakly_polar_vdW")],
        "shear_H_bonded_and_monoalc": [r for r in liq_summary if r["modality"] == "shear_G" and (r["chem_class"].startswith("H_bonded") or "monoalcohol" in r["chem_class"]) and r["chem_class"] != "H_bonded_mixture"],
        "bulk_K_all": [r for r in liq_summary if r["modality"] == "bulk_K"],
    }
    subset_stats = {}
    for sname, srows in subsets.items():
        r_gg50 = np.array([r["med_rmse_GG2_0.5"] for r in srows])
        r_cd50 = np.array([r["med_rmse_CD_0.5"] for r in srows])
        r_kw50 = np.array([r["med_rmse_KWW_0.5"] for r in srows])
        r_kw67 = np.array([r["med_rmse_KWW_0.67"] for r in srows])
        r_ggf = np.array([r["med_rmse_GG2_free"] for r in srows])
        subset_stats[sname] = {
            "n_liquids": len(srows),
            "liquids": [r["liquid"] for r in srows],
            "beta_GG2": loo_best_beta(srows, "med_beta_GG2"),
            "beta_CD": loo_best_beta(srows, "med_beta_CD"),
            "beta_KWW": loo_best_beta(srows, "med_beta_KWW"),
            "beta_min_2.0": loo_best_beta(srows, "med_beta_min_2.0"),
            "w_half": loo_best_beta(srows, "med_w_half"),
            "median_rmse_GG2_0.5": round(float(np.median(r_gg50)), 5) if len(r_gg50) else None,
            "median_rmse_CD_0.5": round(float(np.median(r_cd50)), 5) if len(r_cd50) else None,
            "median_rmse_KWW_0.5": round(float(np.median(r_kw50)), 5) if len(r_kw50) else None,
            "median_rmse_KWW_0.67": round(float(np.median(r_kw67)), 5) if len(r_kw67) else None,
            "median_rmse_GG2_free": round(float(np.median(r_ggf)), 5) if len(r_ggf) else None,
            "n_compat_GG2_0.5_t015": int(np.sum(r_gg50 <= 0.015)),
            "n_compat_GG2_0.5_t025": int(np.sum(r_gg50 <= 0.025)),
            "compat_GG2_0.5_t025_liquids": [r["liquid"] for r in srows if r["med_rmse_GG2_0.5"] <= 0.025],
            "legacy_round5_n_compat_GG2_0.5_t025": int(sum(
                r["legacy_round5_med_rmse_GG2_0.5"] <= 0.025 for r in srows)),
            "n_compat_GG2_0.5_t040": int(np.sum(r_gg50 <= 0.040)),
            "n_compat_KWW_0.67_t025": int(np.sum(r_kw67 <= 0.025)),
            "n_compat_CD_0.5_t025": int(np.sum(r_cd50 <= 0.025)),
            "n_compat_KWW_0.5_t025": int(np.sum(r_kw50 <= 0.025)),
            "n_GG2_0.5_beats_KWW_0.67": int(np.sum(r_gg50 < r_kw67)),
        }
        print(f"  SUBSET {sname:32s} n={len(srows):2d} | bGG={subset_stats[sname]['beta_GG2']['median'] if subset_stats[sname]['beta_GG2'] else None} | "
              f"bKW={subset_stats[sname]['beta_KWW']['median'] if subset_stats[sname]['beta_KWW'] else None} | "
              f"rmse GG(2,0.5)={subset_stats[sname]['median_rmse_GG2_0.5']:.4f} vs KWW(.67)={subset_stats[sname]['median_rmse_KWW_0.67']:.4f} "
              f"vs CD(.5)={subset_stats[sname]['median_rmse_CD_0.5']:.4f} | "
              f"compat(.025) GG={subset_stats[sname]['n_compat_GG2_0.5_t025']}/{len(srows)} KW67={subset_stats[sname]['n_compat_KWW_0.67_t025']}/{len(srows)}")

    # 8. Aggregate BIC model preference across ALL spectra (non-monoalcohol diel & shear)
    #    at 3 noise floors sigma_ref = 0.005, 0.015, 0.030
    bic_sens = {}
    for sigma in [0.005, 0.015, 0.030]:
        for label, pred in [
            ("diel_no_mono", lambda r: r["modality"] == "diel" and "monoalcohol" not in r["chem_class"]),
            ("shear_molecular", lambda r: r["modality"] == "shear_G" and r["chem_class"] not in ("H_bonded_mixture", "oligomer_polybutadiene", "oligomer_polyisobutylene")),
        ]:
            sub_o = [o for o in passed_objs if pred(o[3])]
            counts = defaultdict(int)
            for o in sub_o:
                neff = o[2]["n_eff"]
                ms = o[2]["models"]
                bics = {k: neff * (v["rmse"] / sigma) ** 2 + v["k"] * np.log(neff) for k, v in ms.items()}
                counts[min(bics, key=bics.get)] += 1
            bic_sens[f"{label}_sigma_{sigma}"] = dict(counts)

    # 9. Correlation tests in paired diel-vs-shear dataset & octanol isomer series
    octanol = [r for r in paired_rows if r["liquid"] in ("2M3H", "3M3H", "4M3H", "5M3H", "6M3H")]
    # The additional Nielsen summary data are not raw spectra.
    nielsen_summary = []
    for ab, rows_n in sorted(ms_by_liq.items()):
        # Take the lowest tabulated temperature without identifying it with T_g.
        low = min(rows_n, key=lambda x: x["temp_K"])
        nielsen_summary.append({
            "abbrev": ab, "name": low["name"], "T_low_K": low["temp_K"],
            "log10_fmax_low": round(low["log10_fmax"], 3),
            "beta_min_low": round(low["beta_min"], 4),
            "right_half_width_Debye_units_low": round(low["right_half_width_in_Debye_units"], 4),
            "n_temps": len(rows_n),
        })
    dbaf = [x for x in nielsen_summary if x["abbrev"] == "DBAF"]

    summary = {
        "n_total_records": len(records),
        "n_qc_passed": len(per_spec),
        "qc_fail_counts": dict(qc_fail),
        "numerical_overlaps_removed": duplicate_log,
        "records_by_dataset": {
            name: {"before_qc": sum(rec.dataset == name for rec in records),
                   "after_qc": sum(row["dataset"] == name for row in per_spec)}
            for name in sorted({rec.dataset for rec in records})
        },
        "nielsen_2009_crosscheck": crosscheck,
        "nielsen_Fig6_comparison": focus,
        "subset_stats": subset_stats,
        "bic_sensitivity": bic_sens,
        "paired_diel_shear_count": len(paired_rows),
        "octanol_isomers_182.5K": octanol,
        "monoalcohol_debye_alpha_decomp": mono_decomp,
        "high_pressure_isochronal": hp_results,
        "nielsen_53_liquids_count": len(nielsen_summary),
        "nielsen_DBAF_protic_ionic_liquid": dbaf,
    }
    with open(OUT_DIR / "analysis_summary.json", "w") as f:
        json.dump(summary, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"Saved results to {OUT_DIR}")


if __name__ == "__main__":
    main()
