#!/usr/bin/env python3
"""
PC-001252: Carbon-cycle tipping and warming as CO2 emissions decline.

Self-contained, single-process analysis combining:
  1. Multi-model audit & budget-closure-verified extraction of 9 TIPMIP Phase 1
     Earth System Models across 7 emissions-driven branches (esm-piControl,
     esm-up2p0, esm-up2p0-gwl2p0, esm-up2p0-gwl4p0, esm-up2p0-gwl2p0-50y-dn2p0,
     esm-up2p0-gwl4p0-50y-dn2p0, esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0).
  2. Terrestrial carbon release (vegetation dieback vs soil carbon loss vs
     CO2-drawdown loss), abruptness diagnostics, and 4->2 overshoot hysteresis.
  3. AMOC weakening/collapse classification, normalized ocean carbon sink
     efficiency (within-model 4C/2C ratio + cross-model regressions with LOO
     and partial controls), biological pump (epc100, intpp), and ocean vertical
     stratification (dissic, o2, no3, thetao, so).
  4. Exact aqueous carbonate-chemistry Revelle factor R(pCO2, T) and analytical
     competing-nonlinearity diagnostic Psi(C_bg, T_bg).
  5. Coupled 4-box state-dependent CO2 IRF (Joos 2013 / FaIR-AR6 form, calibrated
     to TIPMIP ocean-only & full-system budgets with out-of-sample tests) +
     Geoffroy et al. (2013) 2-layer EBM (RK4 + analytical expm verification +
     dt convergence table over dt = 2.0 .. 0.0625 yr).
  6. Counterfactual dCO2(t), dT(t), feedback amplification, and additional CDR
     required under:
       - Empirical TIPMIP post-cessation land carbon anomalies (9 ESMs in 2C/4C; 8 with co2mass in 4>2)
       - Empirical TIPMIP out-of-sample AMOC/4C ocean-sink suppression
       - Canonical vegetation dieback, AMOC ocean release, permafrost/CLIMBER-X
         scale, and compounding tipping benchmarks across 4 declining-emissions
         pathways (gwl2p0, gwl4p0, 2dn, 4>2) and ECS = 2, 3, 4, 5 K.

Repro (using bundled compact extracted data):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -u analyze_carbon_tipping.py

Repro (re-extracting from public TIPMIP postprocessed NetCDFs):
  git clone https://github.com/eikekoehn/TIPMIP_carbon_cycle.git tipmip_raw && \
  git -C tipmip_raw checkout 18b82693cc622227256945ec11c6e76a0fa35cc8 && \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 -u analyze_carbon_tipping.py --rebuild-from-raw \
      --raw-root tipmip_raw/01_postprocessed_data
"""

from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy import linalg, optimize, stats

# ---------------------------------------------------------------------------
# Physical constants
# ---------------------------------------------------------------------------
SEC_PER_YR = 365.0 * 86400.0
M_AIR_KG = 5.1352e18
M_CO2 = 44.0095
M_AIR = 28.9647
M_C = 12.011
KGCO2_PER_PPM = M_AIR_KG * (M_CO2 / M_AIR) * 1e-6      # 7.802719e12 kg CO2 / ppm
PGC_PER_PPM = KGCO2_PER_PPM * (M_C / M_CO2) * 1e-12    # 2.129450 PgC / ppm
PGC_PER_KGCO2 = (M_C / M_CO2) * 1e-12
GTCO2_PER_PGC = M_CO2 / M_C                            # 3.6640996 GtCO2 / PgC

# Joos et al. (2013) multi-model mean CO2 IRF (100 GtC pulse into PD background)
JOOS_A = np.array([0.2173, 0.2240, 0.2824, 0.2763], dtype=float)
JOOS_TAU = np.array([1.0e12, 394.4, 36.54, 4.304], dtype=float)  # yr; mode 0 is permanent

# AR6 / Geoffroy et al. (2013) multi-model-mean 2-layer EBM parameters
F_2X_DEFAULT = 3.93      # W m^-2 (IPCC AR6 Ch. 7 central estimate)
C_MIX_DEFAULT = 8.2      # W yr m^-2 K^-1
C_DEEP_DEFAULT = 109.0   # W yr m^-2 K^-1
GAMMA_DEFAULT = 0.70     # W m^-2 K^-1
EPS_DEFAULT = 1.28       # deep-ocean heat uptake efficacy

# Millar et al. (2017) FaIR v1.0/v1.3 benchmark IRF parameters
MILLAR_R0 = 35.0         # yr
MILLAR_RC = 0.019        # yr / PgC
MILLAR_RT = 4.165        # yr / K

# TIPMIP inventory
MODELS = [
    "ACCESS-ESM1-5",
    "CESM2",
    "EC-Earth3-ESM-1",
    "GFDL-ESM2M",
    "GISSE2.1-G-CC2",
    "IPSL-CM6-ESMCO2",
    "MIROC-ES2L",
    "NorESM2-LM",
    "UKESM1-2",
]
EXPS = [
    "esm-piControl",
    "esm-up2p0",
    "esm-up2p0-gwl2p0",
    "esm-up2p0-gwl4p0",
    "esm-up2p0-gwl2p0-50y-dn2p0",
    "esm-up2p0-gwl4p0-50y-dn2p0",
    "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0",
]
SHORT_EXP = {
    "esm-piControl": "piC",
    "esm-up2p0": "up2",
    "esm-up2p0-gwl2p0": "2C",
    "esm-up2p0-gwl4p0": "4C",
    "esm-up2p0-gwl2p0-50y-dn2p0": "2dn",
    "esm-up2p0-gwl4p0-50y-dn2p0": "4dn",
    "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0": "4>2",
}
GLOBAL_VARS = [
    "tas", "tos", "co2mass", "fco2antt", "fgco2", "nbp", "npp",
    "cVeg", "cSoil", "cLand", "cLitter", "cCwd", "epc100", "intpp",
]
VP_VARS = ["dissic", "o2", "no3", "thetao", "so"]
VP_LAYERS = [
    ("0_100m", 0.0, 100.0),
    ("100_300m", 100.0, 300.0),
    ("300_1000m", 300.0, 1000.0),
    ("1000_2000m", 1000.0, 2000.0),
    ("gt2000m", 2000.0, 1e5),
]
# Fixed AMOC classification thresholds (specified a priori, end-state 4C vs piC mean)
AMOC_COLLAPSE_THRESH = -0.40
AMOC_MODERATE_THRESH = -0.15


def json_sanitize(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): json_sanitize(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [json_sanitize(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, np.ndarray):
        return json_sanitize(obj.tolist())
    return obj


# ---------------------------------------------------------------------------
# 1. Raw TIPMIP extraction with strict unit parsing
# ---------------------------------------------------------------------------
def _find_nc(raw_root: Path, cat: str, var: str, m: str, e: str) -> Path | None:
    d = raw_root / cat / var / m / e
    if not d.is_dir():
        return None
    fs = sorted(d.rglob("*.nc"))
    if not fs:
        return None
    yr = [x for x in fs if "/yearly/" in str(x)]
    return yr[0] if yr else fs[0]


def _decode_attr(val: Any) -> str:
    if isinstance(val, bytes):
        return val.decode("utf-8", "ignore")
    if isinstance(val, np.ndarray) and val.size == 1:
        return _decode_attr(val.item())
    return str(val)


def _convert_flux_pgcyr(arr: np.ndarray, units: str) -> tuple[np.ndarray, str]:
    u = units.lower().strip()
    if "mmol/m^3 cm/s" in u:
        return arr * 1e-5 * M_C * 1e-15 * SEC_PER_YR, "mmol/m^3*cm/s*m2->PgC/yr"
    if re.match(r"^gc[\s/]", u):
        return arr * 1e-15 * SEC_PER_YR, "gC/s->PgC/yr"
    if re.match(r"^mol[\s/]", u):
        return arr * M_C * 1e-15 * SEC_PER_YR, "molC/s->PgC/yr"
    if re.match(r"^kg", u):
        return arr * 1e-12 * SEC_PER_YR, "kgC/s->PgC/yr"
    raise ValueError(f"Unrecognized flux units: {units!r}")


def _convert_stock_pgc(arr: np.ndarray, units: str) -> tuple[np.ndarray, str]:
    u = units.lower().strip()
    if re.match(r"^gc[\s/]", u):
        return arr * 1e-15, "gC->PgC"
    if re.match(r"^kg", u):
        return arr * 1e-12, "kgC->PgC"
    raise ValueError(f"Unrecognized stock units: {units!r}")


def _to_annual(arr: np.ndarray, fp: Path) -> np.ndarray:
    s = str(fp)
    if "/monthly/" in s and arr.ndim == 1 and len(arr) >= 12:
        ny = len(arr) // 12
        return arr[: ny * 12].reshape(ny, 12).mean(axis=1)
    if "/daily/" in s and arr.ndim == 1 and len(arr) >= 365:
        ny = len(arr) // 365
        return arr[: ny * 365].reshape(ny, 365).mean(axis=1)
    return arr


def extract_from_raw(raw_root: Path, out_gz: Path) -> dict[str, Any]:
    import h5py  # only needed when rebuilding from raw NetCDFs

    data: dict[str, Any] = {"models": MODELS, "exps": EXPS, "series": {}, "vp": {}, "units_log": {}}
    for m in MODELS:
        data["series"][m] = {}
        data["vp"][m] = {}
        data["units_log"][m] = {}
        for e in EXPS:
            se: dict[str, list[float]] = {}
            for v in GLOBAL_VARS:
                fp = _find_nc(raw_root, "global_time_series", v, m, e)
                if fp is None:
                    continue
                with h5py.File(fp, "r") as f:
                    cands = [
                        (k, f[k].size)
                        for k in f.keys()
                        if f[k].dtype.kind in ("i", "u", "f")
                        and f[k].ndim >= 1
                        and f[k].size > 10
                        and k.lower() not in (
                            "time", "year", "time_bnds", "bnds", "lat", "lon",
                            "z_t", "lev", "olevel", "string21", "string1024", "strlen", "str_len",
                        )
                    ]
                    vk = max(cands, key=lambda x: x[1])[0]
                    arr = np.array(f[vk][()], dtype=float).squeeze()
                    u = _decode_attr(f[vk].attrs.get("units", ""))
                    tu = _decode_attr(f["time"].attrs.get("units", "")) if "time" in f else ""
                arr = _to_annual(arr, fp)
                if v in ("fgco2", "nbp", "npp", "fco2antt", "epc100", "intpp"):
                    arr, conv = _convert_flux_pgcyr(arr, u)
                elif v in ("cVeg", "cSoil", "cLand", "cLitter", "cCwd"):
                    arr, conv = _convert_stock_pgc(arr, u)
                elif v == "co2mass":
                    if "ppm" in u.lower():
                        conv = "ppm->ppm"
                    else:
                        arr = arr / KGCO2_PER_PPM
                        conv = "kgCO2->ppm"
                else:
                    conv = f"raw({u})"
                se[v] = np.round(arr, 6).tolist()
                if e == "esm-up2p0-gwl4p0" or (m == "ACCESS-ESM1-5" and e == "esm-piControl" and v in ("cLand", "nbp")):
                    data["units_log"][m][v] = {"raw_units": u, "conv": conv, "time_units": tu, "n_yr": int(len(arr))}

            # AMOC
            av = "MOC" if m == "CESM2" else ("msftmz" if m == "NorESM2-LM" else "msftyz")
            fp_a = _find_nc(raw_root, "amoc_time_series", av, m, e)
            if fp_a is not None:
                with h5py.File(fp_a, "r") as f:
                    vk = "amoc_at_26p5"
                    arr = np.array(f[vk][()], dtype=float).squeeze()
                    u = _decode_attr(f[vk].attrs.get("units", ""))
                sc = 1e-9 if "kg" in u.lower() else 1.0
                se["amoc"] = np.round(arr * sc, 6).tolist()
                if e == "esm-up2p0-gwl4p0":
                    data["units_log"][m]["amoc"] = {"raw_units": u, "var": av, "n_yr": int(len(arr))}
            data["series"][m][e] = se

            # Vertical profiles (annual mean per fixed depth layer)
            vp_e: dict[str, dict[str, list[float]]] = {}
            for v in VP_VARS:
                fp_v = _find_nc(raw_root, "vertical_profiles", v, m, e)
                if fp_v is None:
                    continue
                with h5py.File(fp_v, "r") as f:
                    zcands = [k for k in f.keys() if k.lower() in ("z_t", "lev", "olevel", "depth")]
                    if not zcands:
                        continue
                    zk = zcands[0]
                    z = np.array(f[zk][()], dtype=float)
                    zu = _decode_attr(f[zk].attrs.get("units", ""))
                    if "centi" in zu.lower():
                        z = z * 0.01
                    vk = [k for k in f.keys() if k.startswith(v)][0]
                    a = np.array(f[vk][()], dtype=float)
                    u = _decode_attr(f[vk].attrs.get("units", ""))
                # Convert mol/m3 -> mmol/m3 for biogeochemical tracers
                if v in ("dissic", "o2", "no3") and "mmol" not in u.lower():
                    a = a * 1e3
                ny = a.shape[0] // 12 if "/monthly/" in str(fp_v) else a.shape[0]
                if "/monthly/" in str(fp_v):
                    a = a[: ny * 12].reshape(ny, 12, a.shape[1]).mean(axis=1)
                layers: dict[str, list[float]] = {}
                for lname, z0, z1 in VP_LAYERS:
                    idx = np.where((z >= z0) & (z < z1))[0]
                    if idx.size == 0:
                        continue
                    with np.errstate(all="ignore"):
                        vals = np.nanmean(a[:, idx], axis=1)
                    vals = np.where(np.isfinite(vals), vals, np.nan)
                    # Compact summary: keep annual series for key branches
                    layers[lname] = [None if math.isnan(x) else round(float(x), 5) for x in vals]
                vp_e[v] = layers
                if e == "esm-up2p0-gwl4p0":
                    data["units_log"][m][f"vp_{v}"] = {"raw_units": u, "z_units": zu, "nz": int(len(z))}
            if vp_e:
                data["vp"][m][e] = vp_e

    out_gz.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(out_gz, "wt", encoding="utf-8") as gz:
        json.dump(data, gz, separators=(",", ":"))
    return data


def load_dataset(data_gz: Path, raw_root: Path | None, rebuild: bool) -> dict[str, Any]:
    if rebuild:
        if raw_root is None or not raw_root.is_dir():
            raise FileNotFoundError(f"Raw TIPMIP path not found: {raw_root}")
        print(f"[extract] Rebuilding {data_gz} from {raw_root} ...")
        return extract_from_raw(raw_root, data_gz)
    with gzip.open(data_gz, "rt", encoding="utf-8") as gz:
        return json.load(gz)


def arr(ds: dict[str, Any], m: str, e: str, v: str) -> np.ndarray | None:
    vals = ds["series"].get(m, {}).get(e, {}).get(v)
    if vals is None:
        return None
    return np.array([np.nan if x is None else float(x) for x in vals], dtype=float)


def lin_slope_per_century(y: np.ndarray | None) -> float:
    if y is None or np.sum(np.isfinite(y)) < 20:
        return float("nan")
    t = np.arange(len(y), dtype=float)
    ok = np.isfinite(y)
    return float(np.polyfit(t[ok], y[ok], 1)[0] * 100.0)


def max_window_loss(y: np.ndarray | None, win: int) -> dict[str, float]:
    """Most negative rolling `win`-yr rate (dX/dt, PgC/yr) and fraction of net loss."""
    if y is None or len(y) < win + 1:
        return {"max_loss_rate_pgcyr": float("nan"), "start_yr": float("nan"),
                "window_change_pgc": float("nan"), "mean_rate_pgcyr": float("nan"),
                "abruptness_ratio": float("nan")}
    diffs = (y[win:] - y[:-win]) / float(win)
    idx = int(np.nanargmin(diffs))
    min_rate = float(diffs[idx])
    mean_rate = float((y[-1] - y[0]) / float(len(y) - 1))
    ratio = float(min_rate / mean_rate) if (mean_rate < -1e-4) else float("nan")
    return {
        "max_loss_rate_pgcyr": min_rate,
        "start_yr": float(idx),
        "window_change_pgc": float(y[idx + win] - y[idx]),
        "mean_rate_pgcyr": mean_rate,
        "abruptness_ratio": ratio,
    }


def _safe_corr(x: np.ndarray, y: np.ndarray) -> dict[str, Any]:
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 4:
        return {"n": int(n), "pearson_r": float("nan"), "pearson_p": float("nan")}
    r, p = stats.pearsonr(x, y)
    rho, sp = stats.spearmanr(x, y)
    loo_r = []
    if n >= 5:
        for i in range(n):
            mask = np.ones(n, dtype=bool)
            mask[i] = False
            loo_r.append(float(stats.pearsonr(x[mask], y[mask])[0]))
    slope, intercept = np.polyfit(x, y, 1)
    res: dict[str, Any] = {
        "n": int(n),
        "pearson_r": float(r),
        "pearson_p": float(p),
        "spearman_rho": float(rho),
        "spearman_p": float(sp),
        "slope": float(slope),
        "intercept": float(intercept),
        "loo_r_min": float(min(loo_r)) if loo_r else float("nan"),
        "loo_r_max": float(max(loo_r)) if loo_r else float("nan"),
    }
    if n <= 8:
        xm = x - float(np.mean(x))
        ym = y - float(np.mean(y))
        denom = math.sqrt(float(np.dot(xm, xm) * np.dot(ym, ym)))
        if denom > 0.0:
            xm_l = xm.tolist()
            ym_l = ym.tolist()
            obs = float(r)
            ge_one = 0
            ge_two = 0
            n_tot = 0
            for perm in itertools.permutations(ym_l):
                dot_v = sum(a * b for a, b in zip(xm_l, perm))
                rp = dot_v / denom
                if (obs >= 0.0 and rp >= obs - 1e-12) or (obs < 0.0 and rp <= obs + 1e-12):
                    ge_one += 1
                if abs(rp) >= abs(obs) - 1e-12:
                    ge_two += 1
                n_tot += 1
            res["exact_perm_n"] = int(n_tot)
            res["exact_perm_p_two_sided"] = float(ge_two / n_tot)
            res["exact_perm_p_one_sided"] = float(ge_one / n_tot)
    return res


# ---------------------------------------------------------------------------
# 2. Audit, Land Carbon, Hysteresis, AMOC & Ocean Stratification
# ---------------------------------------------------------------------------
def run_budget_and_pic_audit(ds: dict[str, Any]) -> dict[str, Any]:
    pic_stats: dict[str, Any] = {}
    budgets: dict[str, Any] = {}
    for m in MODELS:
        co2_p = arr(ds, m, "esm-piControl", "co2mass")
        tas_p = arr(ds, m, "esm-piControl", "tas")
        fg_p = arr(ds, m, "esm-piControl", "fgco2")
        nb_p = arr(ds, m, "esm-piControl", "nbp")
        cv_p = arr(ds, m, "esm-piControl", "cVeg")
        cs_p = arr(ds, m, "esm-piControl", "cSoil")
        cl_p = arr(ds, m, "esm-piControl", "cLand")
        am_p = arr(ds, m, "esm-piControl", "amoc")
        pic_stats[m] = {
            "tas_mean_K": float(np.nanmean(tas_p)),
            "tas_drift_K_per_c": lin_slope_per_century(tas_p),
            "co2_mean_ppm": float(np.nanmean(co2_p)),
            "co2_drift_ppm_per_c": lin_slope_per_century(co2_p),
            "fgco2_mean_pgcyr": float(np.nanmean(fg_p)) if fg_p is not None else float("nan"),
            "nbp_mean_pgcyr": float(np.nanmean(nb_p)) if nb_p is not None else float("nan"),
            "cVeg_drift_pgc_per_c": lin_slope_per_century(cv_p),
            "cSoil_drift_pgc_per_c": lin_slope_per_century(cs_p),
            "cLand_drift_pgc_per_c": lin_slope_per_century(cl_p),
            "amoc_mean_sv": float(np.nanmean(am_p)) if am_p is not None else float("nan"),
            "amoc_sd_sv": float(np.nanstd(am_p)) if am_p is not None else float("nan"),
            "amoc_drift_sv_per_c": lin_slope_per_century(am_p),
        }

        budgets[m] = {}
        for e in ["esm-up2p0", "esm-up2p0-gwl2p0", "esm-up2p0-gwl4p0",
                  "esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl4p0-50y-dn2p0",
                  "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0"]:
            co2 = arr(ds, m, e, "co2mass")
            fg = arr(ds, m, e, "fgco2")
            nb = arr(ds, m, e, "nbp")
            em = arr(ds, m, e, "fco2antt")
            cl = arr(ds, m, e, "cLand")
            cv = arr(ds, m, e, "cVeg")
            cs = arr(ds, m, e, "cSoil")
            clt = arr(ds, m, e, "cLitter")
            if co2 is None or fg is None:
                continue
            n = min(len(co2), len(fg), len(em) if em is not None else 10**6)
            if nb is not None:
                n = min(n, len(nb))
            dA = float((co2[n - 1] - co2[0]) * PGC_PER_PPM)
            cO = float(np.nansum(fg[:n]))
            cE = float(np.nansum(em[:n])) if em is not None else 0.0
            cN = float(np.nansum(nb[:n])) if nb is not None else float("nan")
            dL = float(cl[n - 1] - cl[0]) if (cl is not None and len(cl) >= n) else float("nan")
            dV = float(cv[n - 1] - cv[0]) if (cv is not None and len(cv) >= n) else float("nan")
            dS = float(cs[n - 1] - cs[0]) if (cs is not None and len(cs) >= n) else float("nan")
            dLt = float(clt[n - 1] - clt[0]) if (clt is not None and len(clt) >= n) else float("nan")
            res_nbp = float(dA + cO + cN - cE) if math.isfinite(cN) else float("nan")
            res_dL = float(dA + cO + dL - cE) if math.isfinite(dL) else float("nan")
            budgets[m][SHORT_EXP[e]] = {
                "N_yr": int(n),
                "dAtm_pgc": dA,
                "cum_fgco2_pgc": cO,
                "cum_nbp_pgc": cN,
                "dLand_pgc": dL,
                "dVeg_pgc": dV,
                "dSoil_pgc": dS,
                "dLitter_pgc": dLt,
                "cum_E_pgc": cE,
                "resid_nbp_pgc": res_nbp,
                "resid_dLand_pgc": res_dL,
                "resid_nbp_pgcyr": float(res_nbp / n) if math.isfinite(res_nbp) else float("nan"),
            }
    return {"picontrol": pic_stats, "budgets": budgets}


def budget_consistent_land_flux(ds: dict[str, Any], m: str, e: str, n: int) -> tuple[np.ndarray, str]:
    """Return annual land carbon uptake F_land(t) [PgC/yr], positive into land,
    choosing the budget-verified series per model:
      - EC-Earth3-ESM-1: d(cLand)/dt (nbp has +0.25 PgC/yr bias vs d(cLand) & atm+ocn!)
      - ACCESS-ESM1-5:   E_ant - dAtm/dt - fgco2 (nbp/cLand absent outside piC)
      - All other 7:     nbp (closes global carbon budget to <0.08 PgC/yr in 2C/4C/4>2, <=0.15 in 4dn, +0.269 in MIROC up2)
    """
    if m == "EC-Earth3-ESM-1":
        cl = arr(ds, m, e, "cLand")
        if cl is not None and len(cl) >= n:
            fl = np.zeros(n, dtype=float)
            fl[1:] = np.diff(cl[:n])
            fl[0] = fl[1] if n > 1 else 0.0
            return fl, "d(cLand)/dt"
    if m == "ACCESS-ESM1-5":
        co2 = arr(ds, m, e, "co2mass")
        fg = arr(ds, m, e, "fgco2")
        em = arr(ds, m, e, "fco2antt")
        dA = np.zeros(n, dtype=float)
        dA[1:] = np.diff(co2[:n]) * PGC_PER_PPM
        dA[0] = dA[1] if n > 1 else 0.0
        em_a = em[:n] if em is not None else np.zeros(n)
        return em_a - dA - fg[:n], "inferred(E-dAtm-fgco2)"
    nb = arr(ds, m, e, "nbp")
    return nb[:n].copy(), "nbp"


def analyze_land_carbon(ds: dict[str, Any], audit: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {"branches": {}, "hysteresis_4to2_vs_2C": {}, "drawdown_vs_ze": {}}
    target_exps = [
        "esm-up2p0-gwl2p0", "esm-up2p0-gwl4p0",
        "esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl4p0-50y-dn2p0",
        "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0",
    ]
    for m in MODELS:
        pic = audit["picontrol"][m]
        t0 = pic["tas_mean_K"]
        nb_drift = pic["nbp_mean_pgcyr"] if math.isfinite(pic["nbp_mean_pgcyr"]) else 0.0
        cl_drift_yr = pic["cLand_drift_pgc_per_c"] / 100.0 if math.isfinite(pic["cLand_drift_pgc_per_c"]) else 0.0
        cv_drift_yr = pic["cVeg_drift_pgc_per_c"] / 100.0 if math.isfinite(pic["cVeg_drift_pgc_per_c"]) else 0.0
        cs_drift_yr = pic["cSoil_drift_pgc_per_c"] / 100.0 if math.isfinite(pic["cSoil_drift_pgc_per_c"]) else 0.0

        mres: dict[str, Any] = {}
        for e in target_exps:
            se_k = SHORT_EXP[e]
            co2 = arr(ds, m, e, "co2mass")
            tas = arr(ds, m, e, "tas")
            fg = arr(ds, m, e, "fgco2")
            nb = arr(ds, m, e, "nbp")
            cl_raw = arr(ds, m, e, "cLand")
            if tas is None:
                continue
            if m == "ACCESS-ESM1-5":
                if co2 is None or fg is None:
                    continue
                n = min(len(co2), len(tas), len(fg))
            elif m == "EC-Earth3-ESM-1":
                if cl_raw is None:
                    continue
                n = min(len(tas), len(cl_raw))
                if co2 is not None:
                    n = min(n, len(co2))
            else:
                if nb is None:
                    continue
                n = min(len(tas), len(nb))
                if co2 is not None:
                    n = min(n, len(co2))
            fl, fl_src = budget_consistent_land_flux(ds, m, e, n)
            cv = arr(ds, m, e, "cVeg")
            cs = arr(ds, m, e, "cSoil")
            cl = cl_raw
            npp = arr(ds, m, e, "npp")
            clt = arr(ds, m, e, "cLitter")

            def delta_end_start(x: np.ndarray | None, drift_yr: float, nn: int = n) -> float:
                if x is None or len(x) < nn:
                    return float("nan")
                raw = float(np.nanmean(x[nn - 10:nn]) - np.nanmean(x[:5]))
                return raw - drift_yr * float(nn - 7.5)

            def delta_raw(x: np.ndarray | None, nn: int = n) -> float:
                if x is None or len(x) < nn:
                    return float("nan")
                return float(x[nn - 1] - x[0])

            d_fl_drift = nb_drift if fl_src == "nbp" else (cl_drift_yr if fl_src == "d(cLand)/dt" else 0.0)
            cum_fl = float(np.nansum(fl))
            cum_fl_dc = float(cum_fl - d_fl_drift * n)
            # Matched-window 270 yr for 2C/4C
            n270 = min(270, n)
            cum_fl_270 = float(np.nansum(fl[:n270]))
            cum_fl_270_dc = float(cum_fl_270 - d_fl_drift * n270)

            dV_raw = delta_raw(cv)
            dS_raw = delta_raw(cs)
            dL_raw = delta_raw(cl)
            dV_dc = delta_end_start(cv, cv_drift_yr)
            dS_dc = delta_end_start(cs, cs_drift_yr)
            dL_dc = delta_end_start(cl, cl_drift_yr)
            dV_pct = float(100.0 * dV_raw / cv[0]) if (cv is not None and cv[0] > 0) else float("nan")
            dS_pct = float(100.0 * dS_raw / cs[0]) if (cs is not None and cs[0] > 0) else float("nan")
            dL_pct = float(100.0 * dL_raw / cl[0]) if (cl is not None and cl[0] > 0) else float("nan")

            npp_s = float(np.nanmean(npp[:10])) if npp is not None else float("nan")
            npp_e = float(np.nanmean(npp[-20:])) if npp is not None else float("nan")
            # Implied heterotrophic+disturbance loss: Rh = NPP - F_land
            rh_mean = float(np.nanmean(npp[:n] - fl[:n])) if (npp is not None and len(npp) >= n) else float("nan")
            co2_s = float(np.nanmean(co2[:5])) if co2 is not None else float("nan")
            co2_e = float(np.nanmean(co2[max(0, n - 30):n])) if co2 is not None else float("nan")
            co2_chg = float(co2_e - co2_s) if co2 is not None else float("nan")
            # Budget-implied dCO2 for zero-emission branches lacking co2mass (e.g. GISSE2.1-G-CC2 4>2)
            em_br = arr(ds, m, e, "fco2antt")
            implied_dco2 = float("nan")
            if fg is not None and len(fg) >= n:
                em_sum = float(np.nansum(em_br[:n])) if (em_br is not None and len(em_br) >= n) else 0.0
                implied_dco2 = float((em_sum - float(np.nansum(fg[:n])) - cum_fl) / PGC_PER_PPM)

            mres[se_k] = {
                "N_yr": int(n),
                "fl_source": fl_src,
                "has_co2mass": bool(co2 is not None),
                "dT_start": float(np.nanmean(tas[:5]) - t0),
                "dT_end30": float(np.nanmean(tas[max(0, n - 30):n]) - t0),
                "co2_start_ppm": co2_s,
                "co2_end30_ppm": co2_e,
                "co2_change_ppm": co2_chg,
                "budget_implied_dCO2_ppm": implied_dco2,
                "cum_Fland_pgc": cum_fl,
                "cum_Fland_dc_pgc": cum_fl_dc,
                "cum_Fland_270_pgc": cum_fl_270,
                "cum_Fland_270_dc_pgc": cum_fl_270_dc,
                "dVeg_raw_pgc": dV_raw,
                "dVeg_dc_pgc": dV_dc,
                "dVeg_pct": dV_pct,
                "dSoil_raw_pgc": dS_raw,
                "dSoil_dc_pgc": dS_dc,
                "dSoil_pct": dS_pct,
                "dLand_raw_pgc": dL_raw,
                "dLand_dc_pgc": dL_dc,
                "dLand_pct": dL_pct,
                "dLitter_raw_pgc": delta_raw(clt),
                "npp_start_pgcyr": npp_s,
                "npp_end_pgcyr": npp_e,
                "rh_implied_mean_pgcyr": rh_mean,
                "abrupt_cVeg_30y": max_window_loss(cv[:n] if cv is not None else None, 30),
                "abrupt_cVeg_50y": max_window_loss(cv[:n] if cv is not None else None, 50),
                "abrupt_cSoil_50y": max_window_loss(cs[:n] if cs is not None else None, 50),
                "abrupt_cLand_50y": max_window_loss(cl[:n] if cl is not None else None, 50),
                "abrupt_Fland_50y": {
                    "min_50y_mean_pgcyr": float(np.min(np.convolve(fl, np.ones(50) / 50.0, mode="valid"))) if len(fl) >= 50 else float("nan"),
                    "yr_start": float(np.argmin(np.convolve(fl, np.ones(50) / 50.0, mode="valid"))) if len(fl) >= 50 else float("nan"),
                },
            }
        out["branches"][m] = mres

        # Hysteresis: 4>2 end (last 30 yr) vs 2C end (last 30 yr)
        co2_2 = arr(ds, m, "esm-up2p0-gwl2p0", "co2mass")
        co2_42 = arr(ds, m, "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "co2mass")
        if "2C" in mres and "4>2" in mres:
            tas_2 = arr(ds, m, "esm-up2p0-gwl2p0", "tas")
            tas_42 = arr(ds, m, "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "tas")
            cl_2 = arr(ds, m, "esm-up2p0-gwl2p0", "cLand")
            cl_42 = arr(ds, m, "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "cLand")
            cv_2 = arr(ds, m, "esm-up2p0-gwl2p0", "cVeg")
            cv_42 = arr(ds, m, "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "cVeg")
            cs_2 = arr(ds, m, "esm-up2p0-gwl2p0", "cSoil")
            cs_42 = arr(ds, m, "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0", "cSoil")
            em_up = arr(ds, m, "esm-up2p0", "fco2antt")
            em_4d = arr(ds, m, "esm-up2p0-gwl4p0-50y-dn2p0", "fco2antt")
            n2 = mres["2C"]["N_yr"]
            n42 = mres["4>2"]["N_yr"]
            def ed(a: np.ndarray | None, b: np.ndarray | None) -> float:
                if a is None or b is None:
                    return float("nan")
                return float(np.nanmean(b[-30:]) - np.nanmean(a[-30:]))
            co2_up = arr(ds, m, "esm-up2p0", "co2mass")
            co2_4 = arr(ds, m, "esm-up2p0-gwl4p0", "co2mass")
            co2_4d = arr(ds, m, "esm-up2p0-gwl4p0-50y-dn2p0", "co2mass")
            e_diff_pgc = float("nan")
            if all(x is not None for x in (co2_up, co2_2, co2_4, co2_4d, co2_42, em_up, em_4d)):
                i2 = int(np.argmin(np.abs(co2_up - co2_2[0])))
                i4 = int(np.argmin(np.abs(co2_up - co2_4[0])))
                i42 = int(np.argmin(np.abs(co2_4d - co2_42[0])))
                e_2c = float(np.nansum(em_up[:i2]))
                e_42 = float(np.nansum(em_up[:i4]) + np.nansum(em_4d[:i42]))
                e_diff_pgc = e_42 - e_2c
            out["hysteresis_4to2_vs_2C"][m] = {
                "N_2C": int(n2),
                "N_4to2": int(n42),
                "has_co2mass": bool(co2_42 is not None),
                "dT_4to2_minus_2C": ed(tas_2, tas_42),
                "dCO2_4to2_minus_2C_ppm": ed(co2_2, co2_42),
                "est_dEcum_4to2_minus_2C_pgc": e_diff_pgc,
                "dcLand_4to2_minus_2C_pgc": ed(cl_2, cl_42),
                "dcVeg_4to2_minus_2C_pgc": ed(cv_2, cv_42),
                "dcSoil_4to2_minus_2C_pgc": ed(cs_2, cs_42),
                "Fland_during_4to2_pgc": mres["4>2"]["cum_Fland_pgc"],
                "Fland_dc_during_4to2_pgc": mres["4>2"]["cum_Fland_dc_pgc"],
                "CO2_rebound_4to2_ppm": mres["4>2"]["co2_change_ppm"],
                "dT_change_4to2_K": mres["4>2"]["dT_end30"] - mres["4>2"]["dT_start"],
            }

        # Contrast CO2-drawdown vegetation drop (4dn) vs warming-driven ZE loss (4C)
        if "4dn" in mres and "4C" in mres:
            out["drawdown_vs_ze"][m] = {
                "dVeg_4C_pct": mres["4C"]["dVeg_pct"],
                "dVeg_4dn_pct": mres["4dn"]["dVeg_pct"],
                "dSoil_4C_pct": mres["4C"]["dSoil_pct"],
                "dSoil_4dn_pct": mres["4dn"]["dSoil_pct"],
                "co2_end_4C_ppm": mres["4C"]["co2_end30_ppm"],
                "co2_end_4dn_ppm": mres["4dn"]["co2_end30_ppm"],
                "dT_end_4dn_K": mres["4dn"]["dT_end30"],
            }
    # Summary net-source counts across all available models
    n_4c_tot = sum(1 for m in MODELS if "4C" in out["branches"][m])
    n_4c_src_raw = sum(1 for m in MODELS if "4C" in out["branches"][m] and out["branches"][m]["4C"]["cum_Fland_pgc"] < 0)
    n_4c_src_dc = sum(1 for m in MODELS if "4C" in out["branches"][m] and out["branches"][m]["4C"]["cum_Fland_dc_pgc"] < 0)
    n_42_tot = sum(1 for m in MODELS if "4>2" in out["branches"][m])
    n_42_src_raw = sum(1 for m in MODELS if "4>2" in out["branches"][m] and out["branches"][m]["4>2"]["cum_Fland_pgc"] < 0)
    n_42_src_dc = sum(1 for m in MODELS if "4>2" in out["branches"][m] and out["branches"][m]["4>2"]["cum_Fland_dc_pgc"] < 0)
    n_42_co2 = sum(1 for m in MODELS if "4>2" in out["branches"][m] and out["branches"][m]["4>2"]["has_co2mass"])
    out["summary_counts"] = {
        "gwl4p0_total": int(n_4c_tot),
        "gwl4p0_net_sources_raw": int(n_4c_src_raw),
        "gwl4p0_net_sources_dc": int(n_4c_src_dc),
        "r4to2_total": int(n_42_tot),
        "r4to2_net_sources_raw": int(n_42_src_raw),
        "r4to2_net_sources_dc": int(n_42_src_dc),
        "r4to2_with_co2mass": int(n_42_co2),
    }
    return out


def analyze_amoc_ocean(ds: dict[str, Any], audit: dict[str, Any]) -> dict[str, Any]:
    out: dict[str, Any] = {"models": {}, "vertical_profiles": {}, "correlations": {}}
    amoc_rows = []
    for m in MODELS:
        pic = audit["picontrol"][m]
        c0 = pic["co2_mean_ppm"]
        a0 = pic["amoc_mean_sv"]
        fg_drift = pic["fgco2_mean_pgcyr"] if math.isfinite(pic["fgco2_mean_pgcyr"]) else 0.0

        m_info: dict[str, Any] = {"has_amoc": math.isfinite(a0), "amoc_piC_sv": a0, "amoc_piC_sd_sv": pic["amoc_sd_sv"]}
        for e in ["esm-up2p0-gwl2p0", "esm-up2p0-gwl4p0",
                  "esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl4p0-50y-dn2p0",
                  "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0"]:
            se_k = SHORT_EXP[e]
            am = arr(ds, m, e, "amoc")
            fg = arr(ds, m, e, "fgco2")
            co2 = arr(ds, m, e, "co2mass")
            epc = arr(ds, m, e, "epc100")
            ipp = arr(ds, m, e, "intpp")
            if fg is None or co2 is None:
                continue
            n = min(len(fg), len(co2))
            n270 = min(270, n)
            ex_co2 = co2[:n] - c0
            ex_int = float(np.nansum(ex_co2))
            ex_int_270 = float(np.nansum(ex_co2[:n270]))
            cum_fg = float(np.nansum(fg[:n]))
            cum_fg_dc = float(cum_fg - fg_drift * n)
            cum_fg_270 = float(np.nansum(fg[:n270]))
            cum_fg_270_dc = float(cum_fg_270 - fg_drift * n270)
            # Excess-CO2-normalized sink efficiency: PgC / (ppm*yr)
            eta = float(cum_fg_dc / ex_int) if abs(ex_int) > 100.0 else float("nan")
            eta_270 = float(cum_fg_270_dc / ex_int_270) if abs(ex_int_270) > 100.0 else float("nan")
            # Log-CO2 (weak-Revelle-adjusted) efficiency: PgC / (yr) per unit ln(C/C0)
            ln_int_270 = float(np.nansum(np.log(np.maximum(co2[:n270], 100.0) / c0)))
            eta_ln_270 = float(cum_fg_270_dc / ln_int_270) if abs(ln_int_270) > 1.0 else float("nan")

            # Also raw fgco2 / dCO2_start
            dco2_0 = float(np.nanmean(co2[:5]) - c0)
            entry: dict[str, Any] = {
                "N_yr": int(n),
                "cum_fgco2_pgc": cum_fg,
                "cum_fgco2_dc_pgc": cum_fg_dc,
                "cum_fgco2_270_dc_pgc": cum_fg_270_dc,
                "excess_co2_int_270_ppmyr": ex_int_270,
                "eta_ocn_pgc_per_ppmyr": eta,
                "eta_ocn_270_pgc_per_ppmyr": eta_270,
                "eta_ln_270_pgcyr_per_ln": eta_ln_270,
                "dCO2_start_ppm": dco2_0,
                "cum_fg_270_per_dCO2start": float(cum_fg_270_dc / dco2_0) if abs(dco2_0) > 5 else float("nan"),
                "intpp_start_pgcyr": float(np.nanmean(ipp[:10])) if ipp is not None else float("nan"),
                "intpp_end_pgcyr": float(np.nanmean(ipp[-20:])) if ipp is not None else float("nan"),
                "intpp_pct": float(100.0 * (np.nanmean(ipp[-20:]) - np.nanmean(ipp[:10])) / np.nanmean(ipp[:10])) if ipp is not None else float("nan"),
                "epc100_start_pgcyr": float(np.nanmean(epc[:10])) if epc is not None else float("nan"),
                "epc100_end_pgcyr": float(np.nanmean(epc[-20:])) if epc is not None else float("nan"),
                "epc100_pct": float(100.0 * (np.nanmean(epc[-20:]) - np.nanmean(epc[:10])) / np.nanmean(epc[:10])) if epc is not None else float("nan"),
            }
            if am is not None and len(am) >= 30:
                roll10 = np.convolve(am, np.ones(10) / 10.0, mode="valid")
                # Matched 270 yr end window if available
                n_a = min(270, len(am))
                am_s = float(np.nanmean(am[:10]))
                am_e = float(np.nanmean(am[-30:]))
                am_e270 = float(np.nanmean(am[n_a - 30:n_a]))
                entry.update({
                    "amoc_start10_sv": am_s,
                    "amoc_min10_sv": float(np.nanmin(roll10)),
                    "amoc_end30_sv": am_e,
                    "amoc_end270_sv": am_e270,
                    "amoc_frac_end": float((am_e - a0) / a0),
                    "amoc_frac_end270": float((am_e270 - a0) / a0),
                    "amoc_frac_min10": float((np.nanmin(roll10) - a0) / a0),
                    "amoc_mean270_frac": float((np.nanmean(am[:n_a]) - a0) / a0),
                })
            m_info[se_k] = entry

        # Classify AMOC response in 4C
        if m_info["has_amoc"] and "4C" in m_info:
            f4 = m_info["4C"]["amoc_frac_end"]
            if f4 <= AMOC_COLLAPSE_THRESH:
                cls = "severe_weakening_or_collapse"
            elif f4 <= AMOC_MODERATE_THRESH:
                cls = "moderate_persistent_weakening"
            else:
                cls = "resilient_or_recovering"
            m_info["amoc_4C_class"] = cls
            m_info["damoc_frac_4C_minus_2C"] = m_info["4C"]["amoc_frac_end270"] - m_info["2C"]["amoc_frac_end270"]
            m_info["damoc_mean270_4C_minus_2C"] = m_info["4C"]["amoc_mean270_frac"] - m_info["2C"]["amoc_mean270_frac"]
            m_info["eta_ratio_4C_over_2C"] = m_info["4C"]["eta_ocn_270_pgc_per_ppmyr"] / m_info["2C"]["eta_ocn_270_pgc_per_ppmyr"]
            m_info["eta_ln_ratio_4C_over_2C"] = m_info["4C"]["eta_ln_270_pgcyr_per_ln"] / m_info["2C"]["eta_ln_270_pgcyr_per_ln"]
            m_info["fgco2_ratio_4C_over_2C"] = m_info["4C"]["cum_fgco2_270_dc_pgc"] / m_info["2C"]["cum_fgco2_270_dc_pgc"]
            amoc_rows.append({
                "model": m,
                "damoc_frac": m_info["damoc_frac_4C_minus_2C"],
                "damoc_mean": m_info["damoc_mean270_4C_minus_2C"],
                "amoc_4C_frac": f4,
                "eta_ratio": m_info["eta_ratio_4C_over_2C"],
                "eta_ln_ratio": m_info["eta_ln_ratio_4C_over_2C"],
                "fg_ratio": m_info["fgco2_ratio_4C_over_2C"],
                "co2_4C_2C_ratio": (m_info["4C"]["dCO2_start_ppm"]) / (m_info["2C"]["dCO2_start_ppm"]),
                "dT_4C_end": float(np.nanmean(arr(ds, m, "esm-up2p0-gwl4p0", "tas")[240:270]) - pic["tas_mean_K"]),
                "dT_2C_end": float(np.nanmean(arr(ds, m, "esm-up2p0-gwl2p0", "tas")[240:270]) - pic["tas_mean_K"]),
                "intpp_4C_pct": m_info["4C"]["intpp_pct"],
            })
        else:
            m_info["amoc_4C_class"] = "no_amoc_data"
            m_info["eta_ratio_4C_over_2C"] = m_info["4C"]["eta_ocn_270_pgc_per_ppmyr"] / m_info["2C"]["eta_ocn_270_pgc_per_ppmyr"]
            m_info["eta_ln_ratio_4C_over_2C"] = m_info["4C"]["eta_ln_270_pgcyr_per_ln"] / m_info["2C"]["eta_ln_270_pgcyr_per_ln"]
            m_info["fgco2_ratio_4C_over_2C"] = m_info["4C"]["cum_fgco2_270_dc_pgc"] / m_info["2C"]["cum_fgco2_270_dc_pgc"]
        out["models"][m] = m_info

    # Cross-model correlations (n=8 ESMs with AMOC)
    x_end = np.array([r["damoc_frac"] for r in amoc_rows])
    x_mean = np.array([r["damoc_mean"] for r in amoc_rows])
    x_4f = np.array([r["amoc_4C_frac"] for r in amoc_rows])
    y_eta = np.array([r["eta_ratio"] for r in amoc_rows])
    y_etaln = np.array([r["eta_ln_ratio"] for r in amoc_rows])
    y_fg = np.array([r["fg_ratio"] for r in amoc_rows])
    z_co2 = np.array([r["co2_4C_2C_ratio"] for r in amoc_rows])
    z_dT = np.array([r["dT_4C_end"] - r["dT_2C_end"] for r in amoc_rows])

    # Partial correlation controlling for CO2 ratio and dT difference
    def partial_corr(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> dict[str, float]:
        A = np.column_stack([np.ones_like(z), z])
        rx = x - A @ np.linalg.lstsq(A, x, rcond=None)[0]
        ry = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
        r, _ = stats.pearsonr(rx, ry)
        df = len(x) - 3
        t_stat = r * math.sqrt(df / max(1.0 - r * r, 1e-12))
        p_val = float(2.0 * stats.t.sf(abs(t_stat), df))
        return {"partial_r": float(r), "p": p_val, "df": int(df)}

    # Explicit leave-GISS-out check (n=7) for damoc_end vs eta_ratio
    no_giss = np.array([r["model"] != "GISSE2.1-G-CC2" for r in amoc_rows])
    # Also check 4dn AMOC recovery vs ocean outgassing magnitude
    dn_amoc = []
    dn_out = []
    for r in amoc_rows:
        ai = out["models"][r["model"]]
        if "4dn" in ai and "amoc_frac_end" in ai["4dn"]:
            dn_amoc.append(ai["4dn"]["amoc_frac_end"])
            dn_out.append(ai["4dn"]["eta_ocn_270_pgc_per_ppmyr"])

    out["correlations"] = {
        "damoc_end_vs_eta_ratio": _safe_corr(x_end, y_eta),
        "damoc_end_vs_eta_ratio_no_GISS": _safe_corr(x_end[no_giss], y_eta[no_giss]),
        "damoc_mean_vs_eta_ratio": _safe_corr(x_mean, y_eta),
        "amoc_4C_frac_vs_eta_ratio": _safe_corr(x_4f, y_eta),
        "damoc_end_vs_eta_ln_ratio": _safe_corr(x_end, y_etaln),
        "damoc_end_vs_fgco2_ratio": _safe_corr(x_end, y_fg),
        "co2_ratio_vs_eta_ratio": _safe_corr(z_co2, y_eta),
        "dT_diff_vs_eta_ratio": _safe_corr(z_dT, y_eta),
        "partial_damoc_end_vs_eta_ctrl_co2ratio": partial_corr(x_end, y_eta, z_co2),
        "partial_damoc_end_vs_eta_ctrl_dTdiff": partial_corr(x_end, y_eta, z_dT),
        "partial_damoc_mean_vs_eta_ctrl_co2ratio": partial_corr(x_mean, y_eta, z_co2),
        "partial_damoc_mean_vs_eta_ctrl_dTdiff": partial_corr(x_mean, y_eta, z_dT),
        "amoc_4dn_end_vs_eta_4dn": _safe_corr(np.array(dn_amoc), np.array(dn_out)),
        "rows": amoc_rows,
    }

    # Vertical profiles: matched yr 240..270 of 4C minus piC mean AND minus 2C yr 240..270 AND start->270
    vp_out: dict[str, Any] = {}
    for m, evp in ds.get("vp", {}).items():
        if "esm-up2p0-gwl4p0" not in evp or "esm-piControl" not in evp:
            continue
        m_vp: dict[str, Any] = {}
        for v in VP_VARS:
            if v not in evp["esm-up2p0-gwl4p0"] or v not in evp["esm-piControl"]:
                continue
            v_info: dict[str, Any] = {}
            for lname, _, _ in VP_LAYERS:
                p0 = evp["esm-piControl"].get(v, {}).get(lname)
                p4 = evp["esm-up2p0-gwl4p0"].get(v, {}).get(lname)
                p2 = evp.get("esm-up2p0-gwl2p0", {}).get(v, {}).get(lname)
                if not p0 or not p4:
                    continue
                a0_v = np.array([np.nan if x is None else x for x in p0], dtype=float)
                a4_v = np.array([np.nan if x is None else x for x in p4], dtype=float)
                n4 = min(270, len(a4_v))
                pi_m = float(np.nanmean(a0_v))
                s4 = float(np.nanmean(a4_v[:5]))
                e4 = float(np.nanmean(a4_v[n4 - 30:n4]))
                d_4_minus_2 = float("nan")
                if p2:
                    a2_v = np.array([np.nan if x is None else x for x in p2], dtype=float)
                    n2 = min(270, len(a2_v))
                    d_4_minus_2 = float(e4 - np.nanmean(a2_v[n2 - 30:n2]))
                v_info[lname] = {
                    "piC": pi_m,
                    "4C_start_minus_piC": s4 - pi_m,
                    "4C_270_minus_piC": e4 - pi_m,
                    "4C_270_minus_start": e4 - s4,
                    "4C_minus_2C_270": d_4_minus_2,
                }
            # Deep-to-surface penetration ratio for dissic
            if v == "dissic" and "0_100m" in v_info and "gt2000m" in v_info:
                ds_pi = v_info["0_100m"]["4C_270_minus_piC"]
                dd_pi = v_info["gt2000m"]["4C_270_minus_piC"]
                ds_ze = v_info["0_100m"]["4C_270_minus_start"]
                dd_ze = v_info["gt2000m"]["4C_270_minus_start"]
                v_info["deep_to_sfc_ratio_from_piC"] = float(dd_pi / ds_pi) if abs(ds_pi) > 1.0 else float("nan")
                v_info["deep_to_sfc_ratio_in_4C"] = float(dd_ze / ds_ze) if abs(ds_ze) > 1.0 else float("nan")
                # Also ratio vs 2C
                ds_42 = v_info["0_100m"]["4C_minus_2C_270"]
                dd_42 = v_info["gt2000m"]["4C_minus_2C_270"]
                v_info["deep_to_sfc_ratio_4C_minus_2C"] = float(dd_42 / ds_42) if (math.isfinite(ds_42) and abs(ds_42) > 1.0) else float("nan")
            m_vp[v] = v_info
        vp_out[m] = m_vp
    out["vertical_profiles"] = vp_out
    return out


# ---------------------------------------------------------------------------
# 3. Exact Aqueous Carbonate Chemistry & Revelle Factor R(pCO2, T)
# ---------------------------------------------------------------------------
def seawater_carbonate_state(pco2_ppm: float, T_C: float, S: float = 35.0, alk_umol_kg: float = 2300.0) -> dict[str, float]:
    """Solve equilibrium marine carbonate system (Weiss 1974; Millero 1995 / Dickson 1990
    parameterizations at 1 atm, S=35, ALK=2300 umol/kg) and compute exact Revelle factor
    R = (d ln pCO2 / d ln DIC)|_{ALK,T,S} by central difference."""
    TK = T_C + 273.15
    # Weiss (1974) K0 [mol kg^-1 atm^-1]
    ln_K0 = (
        -60.2409 + 93.4517 * (100.0 / TK) + 23.3585 * math.log(TK / 100.0)
        + S * (0.023517 - 0.023656 * (TK / 100.0) + 0.0047036 * (TK / 100.0) ** 2)
    )
    K0 = math.exp(ln_K0)
    # Mehrbach refit by Dickson & Millero (1987) (total/seawater scale, standard accuracy)
    pK1 = (3670.7 / TK - 62.008 + 9.7944 * math.log(TK) - 0.0118 * S + 0.000116 * S * S)
    pK2 = (1394.7 / TK + 4.777 - 0.0184 * S + 0.000118 * S * S)
    K1 = 10.0 ** (-pK1)
    K2 = 10.0 ** (-pK2)
    # Dickson (1990) KB
    ln_KB = (
        (-8966.90 - 2890.53 * S**0.5 - 77.942 * S + 1.728 * S**1.5 - 0.0996 * S**2) / TK
        + 148.0248 + 137.1942 * S**0.5 + 1.62142 * S
        - (24.4344 + 25.085 * S**0.5 + 0.2474 * S) * math.log(TK)
        + 0.053105 * S**0.5 * TK
    )
    KB = math.exp(ln_KB)
    # Millero (1995) KW
    ln_KW = (
        148.9652 - 13847.26 / TK - 23.6521 * math.log(TK)
        + (118.67 / TK - 5.977 + 1.0495 * math.log(TK)) * S**0.5 - 0.01615 * S
    )
    KW = math.exp(ln_KW)
    BT = 4.16e-4 * (S / 35.0)
    TA = alk_umol_kg * 1e-6

    def solve_dic(p_ppm: float) -> tuple[float, float]:
        p_atm = p_ppm * 1e-6
        def f(log_h: float) -> float:
            H = 10.0 ** log_h
            return (K0 * p_atm * (K1 / H + 2.0 * K1 * K2 / (H * H))
                    + BT * KB / (H + KB) + KW / H - H - TA)
        log_h = optimize.brentq(f, -10.5, -5.5, xtol=1e-13)
        H = 10.0 ** log_h
        dic = K0 * p_atm * (1.0 + K1 / H + K1 * K2 / (H * H))
        return dic, -log_h

    dic, pH = solve_dic(pco2_ppm)
    eps = 1e-4
    dic_p, _ = solve_dic(pco2_ppm * math.exp(eps))
    dic_m, _ = solve_dic(pco2_ppm * math.exp(-eps))
    dln_dic_dln_p = (math.log(dic_p) - math.log(dic_m)) / (2.0 * eps)
    revelle = 1.0 / dln_dic_dln_p
    return {
        "pCO2_ppm": float(pco2_ppm),
        "T_C": float(T_C),
        "pH": float(pH),
        "DIC_umol_kg": float(dic * 1e6),
        "K0_mol_kg_atm": float(K0),
        "Revelle_factor": float(revelle),
    }


def compute_revelle_table() -> dict[str, Any]:
    rows = []
    # Representative surface ocean warming: ~0.75 * global dT
    cases = [
        ("PI_280_18C", 280.0, 18.0),
        ("PD_420_19C", 420.0, 19.0),
        ("GWL2C_450_19p5C", 450.0, 19.5),
        ("GWL2C_550_19p5C", 550.0, 19.5),
        ("GWL4C_750_21C", 750.0, 21.0),
        ("GWL4C_900_21C", 900.0, 21.0),
        ("GWL4C_1100_21C", 1100.0, 21.0),
        ("IsoT_900_18C", 900.0, 18.0),
    ]
    for label, p, t in cases:
        st = seawater_carbonate_state(p, t)
        st["label"] = label
        rows.append(st)
    # Approximate equilibrium two-box ocean-atm airborne fraction: AF_eq = 1 / (1 + M_ocn_eff/(R * M_atm))
    # Calibrate M_ocn_eff/M_atm so AF_eq(280, 18C) = 0.2173 (Joos 2013 a0)!
    R0 = seawater_carbonate_state(280.0, 18.0)["Revelle_factor"]
    K0_0 = seawater_carbonate_state(280.0, 18.0)["K0_mol_kg_atm"]
    # Ocean carbon buffer capacity scales as (M_ocn * K0 / R) vs M_atm!
    # Wait: dC_ocn / dC_atm = (DIC_0 * V_ocn / (R * C_atm_0)) = beta_0 * (DIC/DIC0) * (R0/R) * (p0/p)
    # At constant alkalinity & DIC variation: (dDIC / dpCO2) = (DIC / pCO2) / R
    # Check ratio explicitly relative to 280 ppm:
    st0 = seawater_carbonate_state(280.0, 18.0)
    cap0 = (st0["DIC_umol_kg"] / st0["pCO2_ppm"]) / st0["Revelle_factor"]
    af0 = JOOS_A[0]
    b0 = (1.0 / af0) - 1.0  # ocean/atm partition factor at PI = 3.602
    for r in rows:
        cap = (r["DIC_umol_kg"] / r["pCO2_ppm"]) / r["Revelle_factor"]
        b = b0 * (cap / cap0)
        af_eq = 1.0 / (1.0 + b)
        # Competition ratio Psi_eq = (AF_eq / AF_0) * (280 / pCO2)
        r["dDIC_dpCO2_rel_PI"] = float(cap / cap0)
        r["AF_eq_ocean_only_est"] = float(af_eq)
        r["Psi_eq_vs_PI"] = float((af_eq / af0) * (280.0 / r["pCO2_ppm"]))
    # Also compute 4C (900 ppm, 21C) vs 2C (450 ppm, 19.5C)
    st2 = [r for r in rows if r["label"] == "GWL2C_450_19p5C"][0]
    st4 = [r for r in rows if r["label"] == "GWL4C_900_21C"][0]
    psi_4_over_2 = (st4["AF_eq_ocean_only_est"] / st2["AF_eq_ocean_only_est"]) * (st2["pCO2_ppm"] / st4["pCO2_ppm"])
    return {"cases": rows, "AF_eq_ratio_900_over_450": float(st4["AF_eq_ocean_only_est"] / st2["AF_eq_ocean_only_est"]),
            "Psi_eq_900_over_450": float(psi_4_over_2)}


# ---------------------------------------------------------------------------
# 4. Coupled 4-box State-Dependent CO2 IRF + Geoffroy 2-layer EBM
# ---------------------------------------------------------------------------
# Scalar constants for zero-allocation RK4 inner loops
_A0, _A1, _A2, _A3 = float(JOOS_A[0]), float(JOOS_A[1]), float(JOOS_A[2]), float(JOOS_A[3])
_T0, _T1, _T2, _T3 = float(JOOS_TAU[0]), float(JOOS_TAU[1]), float(JOOS_TAU[2]), float(JOOS_TAU[3])
_INV_T0, _INV_T1, _INV_T2, _INV_T3 = 1.0 / _T0, 1.0 / _T1, 1.0 / _T2, 1.0 / _T3
_AL_LOG_MIN = math.log(0.02)
_AL_LOG_MAX = math.log(150.0)
_ALPHA_LOG_GRID = np.linspace(_AL_LOG_MIN, _AL_LOG_MAX, 4096)
_ALPHA_GRID = np.exp(_ALPHA_LOG_GRID)
_IIRF_GRID = np.array([
    float(np.sum(JOOS_A * (a * JOOS_TAU) * (1.0 - np.exp(-100.0 / (a * JOOS_TAU)))))
    for a in _ALPHA_GRID
], dtype=float)
_IIRF_LO = float(_IIRF_GRID[0])
_IIRF_HI = float(_IIRF_GRID[-1])
_IIRF_LIST = _IIRF_GRID.tolist()
_ALOG_LIST = _ALPHA_LOG_GRID.tolist()
from bisect import bisect_right as _bisect_right


def iirf100_of_alpha(alpha: float, H: float = 100.0) -> float:
    x0, x1, x2, x3 = alpha * _T0, alpha * _T1, alpha * _T2, alpha * _T3
    return (
        _A0 * x0 * (-math.expm1(-H / x0))
        + _A1 * x1 * (-math.expm1(-H / x1))
        + _A2 * x2 * (-math.expm1(-H / x2))
        + _A3 * x3 * (-math.expm1(-H / x3))
    )


def _diirf100_dalpha(alpha: float, H: float = 100.0) -> float:
    u0 = H / (alpha * _T0); e0 = math.exp(-u0)
    u1 = H / (alpha * _T1); e1 = math.exp(-u1)
    u2 = H / (alpha * _T2); e2 = math.exp(-u2)
    u3 = H / (alpha * _T3); e3 = math.exp(-u3)
    return (
        _A0 * _T0 * (1.0 - e0 - u0 * e0)
        + _A1 * _T1 * (1.0 - e1 - u1 * e1)
        + _A2 * _T2 * (1.0 - e2 - u2 * e2)
        + _A3 * _T3 * (1.0 - e3 - u3 * e3)
    )


def solve_alpha(target_iirf: float, lo: float = 0.02, hi: float = 150.0) -> tuple[float, bool]:
    # Fast binary-search lookup + Newton polish (scalar floats, ~1e-12 exact vs brentq)
    capped = False
    if target_iirf >= 97.0:
        target_iirf = 97.0
        capped = True
    elif target_iirf <= 2.5:
        target_iirf = 2.5
        capped = True
    if target_iirf <= _IIRF_LO:
        return lo, True
    if target_iirf >= _IIRF_HI:
        return hi, True
    i = _bisect_right(_IIRF_LIST, target_iirf)
    if i <= 0:
        a = lo
    elif i >= 4096:
        a = hi
    else:
        y0, y1 = _IIRF_LIST[i - 1], _IIRF_LIST[i]
        w = (target_iirf - y0) / (y1 - y0)
        a = math.exp(_ALOG_LIST[i - 1] + w * (_ALOG_LIST[i] - _ALOG_LIST[i - 1]))
    for _ in range(2):
        f = iirf100_of_alpha(a) - target_iirf
        if abs(f) < 1e-11:
            break
        df = _diirf100_dalpha(a)
        if df <= 0.0:
            break
        a = a - f / df
        if a < lo:
            a = lo
        elif a > hi:
            a = hi
    return a, capped


def erf_co2_log(C_ppm: float, C0_ppm: float, F2x: float = F_2X_DEFAULT) -> float:
    return (F2x / math.log(2.0)) * math.log(max(C_ppm, 50.0) / C0_ppm)


def erf_co2_meinshausen2020(C_ppm: float, C0_ppm: float, N0_ppb: float = 270.0) -> float:
    """Meinshausen et al. (2020) Table 3 / Etminan (2016) CO2 ERF formula (fixed N2O),
    scaled slightly so F(2*C0)/F(C0) matches F2x? Here raw Etminan+AR6 tropospheric adj."""
    a1, b1, c1, d1 = -2.4785e-7, 7.5906e-4, -2.1492e-3, 5.2488
    Cmax = C0_ppm - b1 / (2.0 * a1)
    def alpha_p(C: float) -> float:
        if C <= C0_ppm:
            return d1
        if C >= Cmax:
            return d1 - b1 * b1 / (4.0 * a1)
        return d1 + a1 * (C - C0_ppm) ** 2 + b1 * (C - C0_ppm)
    aN = c1 * math.sqrt(N0_ppb)
    return (alpha_p(C_ppm) + aN) * math.log(max(C_ppm, 50.0) / C0_ppm)


def simulate_ocean_irf_only(
    E_tot_pgcyr: np.ndarray,
    T_anom_K: np.ndarray,
    r0: float,
    ru: float,
    rT: float,
    dt: float = 0.5,
    C0_ppm: float = 285.0,
    allow_neg_cacc: bool = True,
) -> dict[str, np.ndarray]:
    """Simulate carbon cycle with prescribed annual total emissions E_tot (= E_ant - F_land)
    and prescribed annual warming T_anom using zero-allocation scalar RK4 on the 4-box IRF."""
    n_yr = len(E_tot_pgcyr)
    steps_per_yr = int(round(1.0 / dt))
    hdt = 0.5 * dt
    dt6 = dt / 6.0
    c0 = c1 = c2 = c3 = s = 0.0
    dC_out = np.zeros(n_yr, dtype=float)
    sink_yr = np.zeros(n_yr, dtype=float)
    alpha_yr = np.zeros(n_yr, dtype=float)
    cap_hits = 0
    inv_ppm = 1.0 / PGC_PER_PPM
    E_list = E_tot_pgcyr.tolist()
    T_list = T_anom_K.tolist()

    for yr_i in range(n_yr):
        E_val = E_list[yr_i]
        T_val = T_list[yr_i]
        b0, b1, b2, b3 = _A0 * E_val, _A1 * E_val, _A2 * E_val, _A3 * E_val
        base_iirf = r0 + rT * T_val
        prev_s = s
        al1 = 1.0
        for _ in range(steps_per_yr):
            ca = s if (allow_neg_cacc or s > 0.0) else 0.0
            al1, cap = solve_alpha(base_iirf + ru * ca)
            if cap:
                cap_hits += 1
            ia = 1.0 / al1
            o0, o1, o2, o3 = c0 * ia * _INV_T0, c1 * ia * _INV_T1, c2 * ia * _INV_T2, c3 * ia * _INV_T3
            k10, k11, k12, k13 = b0 - o0, b1 - o1, b2 - o2, b3 - o3
            k1s = o0 + o1 + o2 + o3

            s2 = s + hdt * k1s
            ca2 = s2 if (allow_neg_cacc or s2 > 0.0) else 0.0
            al2, _ = solve_alpha(base_iirf + ru * ca2)
            ia2 = 1.0 / al2
            o0 = (c0 + hdt * k10) * ia2 * _INV_T0; o1 = (c1 + hdt * k11) * ia2 * _INV_T1
            o2 = (c2 + hdt * k12) * ia2 * _INV_T2; o3 = (c3 + hdt * k13) * ia2 * _INV_T3
            k20, k21, k22, k23 = b0 - o0, b1 - o1, b2 - o2, b3 - o3
            k2s = o0 + o1 + o2 + o3

            s3 = s + hdt * k2s
            ca3 = s3 if (allow_neg_cacc or s3 > 0.0) else 0.0
            al3, _ = solve_alpha(base_iirf + ru * ca3)
            ia3 = 1.0 / al3
            o0 = (c0 + hdt * k20) * ia3 * _INV_T0; o1 = (c1 + hdt * k21) * ia3 * _INV_T1
            o2 = (c2 + hdt * k22) * ia3 * _INV_T2; o3 = (c3 + hdt * k23) * ia3 * _INV_T3
            k30, k31, k32, k33 = b0 - o0, b1 - o1, b2 - o2, b3 - o3
            k3s = o0 + o1 + o2 + o3

            s4 = s + dt * k3s
            ca4 = s4 if (allow_neg_cacc or s4 > 0.0) else 0.0
            al4, _ = solve_alpha(base_iirf + ru * ca4)
            ia4 = 1.0 / al4
            o0 = (c0 + dt * k30) * ia4 * _INV_T0; o1 = (c1 + dt * k31) * ia4 * _INV_T1
            o2 = (c2 + dt * k32) * ia4 * _INV_T2; o3 = (c3 + dt * k33) * ia4 * _INV_T3
            k40, k41, k42, k43 = b0 - o0, b1 - o1, b2 - o2, b3 - o3
            k4s = o0 + o1 + o2 + o3

            c0 += dt6 * (k10 + 2.0 * (k20 + k30) + k40)
            c1 += dt6 * (k11 + 2.0 * (k21 + k31) + k41)
            c2 += dt6 * (k12 + 2.0 * (k22 + k32) + k42)
            c3 += dt6 * (k13 + 2.0 * (k23 + k33) + k43)
            s += dt6 * (k1s + 2.0 * (k2s + k3s) + k4s)
        dC_out[yr_i] = c0 + c1 + c2 + c3
        sink_yr[yr_i] = s - prev_s
        alpha_yr[yr_i] = al1
    return {
        "CO2_ppm": C0_ppm + dC_out * inv_ppm,
        "dAtm_pgc": dC_out,
        "fgco2_pgcyr": sink_yr,
        "S_ocn_cum_pgc": np.cumsum(sink_yr),
        "alpha": alpha_yr,
        "cap_hits": np.array([cap_hits], dtype=int),
    }


def simulate_coupled(
    E_ant_pgcyr: np.ndarray,
    F_nat_emit_pgcyr: np.ndarray,
    r0: float,
    ru: float,
    rT: float,
    ECS: float = 3.0,
    C0_ppm: float = 285.0,
    dt: float = 0.5,
    y0: np.ndarray | None = None,
    forcing_mode: str = "log",
    eps: float = EPS_DEFAULT,
    F2x: float = F_2X_DEFAULT,
    C_mix: float = C_MIX_DEFAULT,
    C_deep: float = C_DEEP_DEFAULT,
    gamma: float = GAMMA_DEFAULT,
    fixed_T_for_irf: np.ndarray | None = None,
    fixed_Cacc_for_irf: np.ndarray | None = None,
    use_linear_alpha: float | None = None,
    allow_neg_cacc: bool = True,
    substep_mode: str = "rk4",
) -> dict[str, Any]:
    """Full coupled 4-box CO2 IRF + Geoffroy 2-layer EBM.
    State y = [C0, C1, C2, C3, S_sink, T_mix, T_deep].
    `F_nat_emit_pgcyr` is additional natural carbon emission INTO the atmosphere (+PgC/yr).
    """
    n_yr = len(E_ant_pgcyr)
    steps_per_yr = int(round(1.0 / dt))
    assert abs(steps_per_yr * dt - 1.0) < 1e-10, f"1/dt must be integer, got dt={dt}"
    lam = F2x / ECS

    y = np.zeros(7, dtype=float) if y0 is None else y0.copy().astype(float)
    hist_y = np.zeros((n_yr, 7), dtype=float)
    hist_alpha = np.zeros(n_yr, dtype=float)
    hist_rf = np.zeros(n_yr, dtype=float)
    cap_hits_yr = np.zeros(n_yr, dtype=int)
    cap_hits = 0

    def rf_of(C_ppm: float) -> float:
        if forcing_mode == "meinshausen2020":
            return erf_co2_meinshausen2020(C_ppm, C0_ppm)
        return erf_co2_log(C_ppm, C0_ppm, F2x)

    if substep_mode == "rk4":
        # Zero-allocation scalar RK4 (identical math to array RK4, ~20x faster for 2,000-yr runs)
        c0, c1, c2, c3, s, tm, td = (float(y[0]), float(y[1]), float(y[2]),
                                     float(y[3]), float(y[4]), float(y[5]), float(y[6]))
        hdt = 0.5 * dt
        dt6 = dt / 6.0
        inv_ppm = 1.0 / PGC_PER_PPM
        inv_cmix = 1.0 / C_mix
        inv_cdeep = 1.0 / C_deep
        eg = eps * gamma
        f_log_scale = F2x / math.log(2.0)
        is_log = (forcing_mode == "log")
        lin_al = use_linear_alpha
        has_fT = fixed_T_for_irf is not None
        has_fC = fixed_Cacc_for_irf is not None
        fT_list = fixed_T_for_irf.tolist() if has_fT else None
        fC_list = fixed_Cacc_for_irf.tolist() if has_fC else None
        E_tot_list = (E_ant_pgcyr + F_nat_emit_pgcyr).tolist()

        for yr_i in range(n_yr):
            E_val = E_tot_list[yr_i]
            b0, b1, b2, b3 = _A0 * E_val, _A1 * E_val, _A2 * E_val, _A3 * E_val
            fT_val = fT_list[yr_i] if has_fT else 0.0
            fC_val = fC_list[yr_i] if has_fC else 0.0
            al_rec = 1.0
            rf_rec = 0.0
            yr_caps = 0
            for _ in range(steps_per_yr):
                # Stage 1
                cp = C0_ppm + (c0 + c1 + c2 + c3) * inv_ppm
                rf1 = f_log_scale * math.log((cp if cp > 50.0 else 50.0) / C0_ppm) if is_log else rf_of(cp)
                if lin_al is not None:
                    al1, cap1 = lin_al, False
                else:
                    ca1 = fC_val if has_fC else s
                    if not allow_neg_cacc and ca1 < 0.0:
                        ca1 = 0.0
                    ti1 = fT_val if has_fT else tm
                    al1, cap1 = solve_alpha(r0 + ru * ca1 + rT * ti1)
                if cap1:
                    yr_caps += 1
                al_rec, rf_rec = al1, rf1
                ia = 1.0 / al1
                o0, o1, o2, o3 = c0 * ia * _INV_T0, c1 * ia * _INV_T1, c2 * ia * _INV_T2, c3 * ia * _INV_T3
                k10, k11, k12, k13 = b0 - o0, b1 - o1, b2 - o2, b3 - o3
                k1s = o0 + o1 + o2 + o3
                k1m = (rf1 - lam * tm - eg * (tm - td)) * inv_cmix
                k1d = gamma * (tm - td) * inv_cdeep

                # Stage 2
                c0_2, c1_2, c2_2, c3_2 = c0 + hdt * k10, c1 + hdt * k11, c2 + hdt * k12, c3 + hdt * k13
                s2, tm2, td2 = s + hdt * k1s, tm + hdt * k1m, td + hdt * k1d
                cp = C0_ppm + (c0_2 + c1_2 + c2_2 + c3_2) * inv_ppm
                rf2 = f_log_scale * math.log((cp if cp > 50.0 else 50.0) / C0_ppm) if is_log else rf_of(cp)
                if lin_al is not None:
                    al2 = lin_al
                else:
                    ca2 = fC_val if has_fC else s2
                    if not allow_neg_cacc and ca2 < 0.0:
                        ca2 = 0.0
                    ti2 = fT_val if has_fT else tm2
                    al2, _ = solve_alpha(r0 + ru * ca2 + rT * ti2)
                ia = 1.0 / al2
                o0, o1, o2, o3 = c0_2 * ia * _INV_T0, c1_2 * ia * _INV_T1, c2_2 * ia * _INV_T2, c3_2 * ia * _INV_T3
                k20, k21, k22, k23 = b0 - o0, b1 - o1, b2 - o2, b3 - o3
                k2s = o0 + o1 + o2 + o3
                k2m = (rf2 - lam * tm2 - eg * (tm2 - td2)) * inv_cmix
                k2d = gamma * (tm2 - td2) * inv_cdeep

                # Stage 3
                c0_3, c1_3, c2_3, c3_3 = c0 + hdt * k20, c1 + hdt * k21, c2 + hdt * k22, c3 + hdt * k23
                s3, tm3, td3 = s + hdt * k2s, tm + hdt * k2m, td + hdt * k2d
                cp = C0_ppm + (c0_3 + c1_3 + c2_3 + c3_3) * inv_ppm
                rf3 = f_log_scale * math.log((cp if cp > 50.0 else 50.0) / C0_ppm) if is_log else rf_of(cp)
                if lin_al is not None:
                    al3 = lin_al
                else:
                    ca3 = fC_val if has_fC else s3
                    if not allow_neg_cacc and ca3 < 0.0:
                        ca3 = 0.0
                    ti3 = fT_val if has_fT else tm3
                    al3, _ = solve_alpha(r0 + ru * ca3 + rT * ti3)
                ia = 1.0 / al3
                o0, o1, o2, o3 = c0_3 * ia * _INV_T0, c1_3 * ia * _INV_T1, c2_3 * ia * _INV_T2, c3_3 * ia * _INV_T3
                k30, k31, k32, k33 = b0 - o0, b1 - o1, b2 - o2, b3 - o3
                k3s = o0 + o1 + o2 + o3
                k3m = (rf3 - lam * tm3 - eg * (tm3 - td3)) * inv_cmix
                k3d = gamma * (tm3 - td3) * inv_cdeep

                # Stage 4
                c0_4, c1_4, c2_4, c3_4 = c0 + dt * k30, c1 + dt * k31, c2 + dt * k32, c3 + dt * k33
                s4, tm4, td4 = s + dt * k3s, tm + dt * k3m, td + dt * k3d
                cp = C0_ppm + (c0_4 + c1_4 + c2_4 + c3_4) * inv_ppm
                rf4 = f_log_scale * math.log((cp if cp > 50.0 else 50.0) / C0_ppm) if is_log else rf_of(cp)
                if lin_al is not None:
                    al4 = lin_al
                else:
                    ca4 = fC_val if has_fC else s4
                    if not allow_neg_cacc and ca4 < 0.0:
                        ca4 = 0.0
                    ti4 = fT_val if has_fT else tm4
                    al4, _ = solve_alpha(r0 + ru * ca4 + rT * ti4)
                ia = 1.0 / al4
                o0, o1, o2, o3 = c0_4 * ia * _INV_T0, c1_4 * ia * _INV_T1, c2_4 * ia * _INV_T2, c3_4 * ia * _INV_T3
                k40, k41, k42, k43 = b0 - o0, b1 - o1, b2 - o2, b3 - o3
                k4s = o0 + o1 + o2 + o3
                k4m = (rf4 - lam * tm4 - eg * (tm4 - td4)) * inv_cmix
                k4d = gamma * (tm4 - td4) * inv_cdeep

                c0 += dt6 * (k10 + 2.0 * (k20 + k30) + k40)
                c1 += dt6 * (k11 + 2.0 * (k21 + k31) + k41)
                c2 += dt6 * (k12 + 2.0 * (k22 + k32) + k42)
                c3 += dt6 * (k13 + 2.0 * (k23 + k33) + k43)
                s += dt6 * (k1s + 2.0 * (k2s + k3s) + k4s)
                tm += dt6 * (k1m + 2.0 * (k2m + k3m) + k4m)
                td += dt6 * (k1d + 2.0 * (k2d + k3d) + k4d)

            cap_hits += yr_caps
            cap_hits_yr[yr_i] = yr_caps
            hist_y[yr_i, 0] = c0; hist_y[yr_i, 1] = c1; hist_y[yr_i, 2] = c2; hist_y[yr_i, 3] = c3
            hist_y[yr_i, 4] = s; hist_y[yr_i, 5] = tm; hist_y[yr_i, 6] = td
            hist_alpha[yr_i] = al_rec
            hist_rf[yr_i] = rf_rec
        y = hist_y[-1].copy()
    else:
        for yr_i in range(n_yr):
            E_val = float(E_ant_pgcyr[yr_i] + F_nat_emit_pgcyr[yr_i])
            yr_caps = 0
            for _ in range(steps_per_yr):
                # Exact matrix exponential for linear autonomous sub-step at frozen alpha & linearised forcing
                # (used only to cross-check RK4 on linear constant-alpha test!)
                al = float(use_linear_alpha) if use_linear_alpha is not None else solve_alpha(
                    r0 + ru * (y[4] if allow_neg_cacc else max(y[4], 0.0)) + rT * y[5]
                )[0]
                C_ppm = C0_ppm + float(np.sum(y[:4])) / PGC_PER_PPM
                rf = rf_of(C_ppm)
                # Carbon boxes exact expm (diagonal, cancellation-free via expm1)
                rates = 1.0 / (al * JOOS_TAU)
                x_r = rates * dt
                old_c = y[:4].copy()
                phi = np.array([
                    dt if xr < 1e-10 else (-math.expm1(-xr) / rr)
                    for rr, xr in zip(rates, x_r)
                ], dtype=float)
                em = np.exp(-x_r)
                y[:4] = old_c * em + JOOS_A * E_val * phi
                y[4] += float(np.sum(old_c - y[:4] + JOOS_A * E_val * dt))
                # 2-layer EBM exact expm
                A2 = np.array([
                    [-(lam + eps * gamma) / C_mix, eps * gamma / C_mix],
                    [gamma / C_deep, -gamma / C_deep],
                ])
                M3 = np.zeros((3, 3), dtype=float)
                M3[:2, :2] = A2 * dt
                M3[0, 2] = (rf / C_mix) * dt
                v = np.array([y[5], y[6], 1.0])
                v = linalg.expm(M3) @ v
                y[5], y[6] = v[0], v[1]
                al_rec, rf_rec = al, rf
            cap_hits_yr[yr_i] = yr_caps
            hist_y[yr_i] = y
            hist_alpha[yr_i] = al_rec
            hist_rf[yr_i] = rf_rec

    CO2 = C0_ppm + np.sum(hist_y[:, :4], axis=1) / PGC_PER_PPM
    return {
        "CO2_ppm": CO2,
        "T_K": hist_y[:, 5],
        "T_deep_K": hist_y[:, 6],
        "S_sink_pgc": hist_y[:, 4],
        "alpha": hist_alpha,
        "RF_wm2": hist_rf,
        "final_state": y,
        "cap_hits": int(cap_hits),
        "cap_hits_yr": cap_hits_yr,
        "mass_cons_err_pgc": float(
            np.sum(hist_y[-1, :4]) + hist_y[-1, 4] - np.sum(E_ant_pgcyr + F_nat_emit_pgcyr)
        ),
    }


def _reconstruct_full_tipmip_series(ds: dict[str, Any], m: str, br: str, audit: dict[str, Any]) -> dict[str, Any] | None:
    """Stitch up2p0 -> {2C, 4C, 2dn, 4dn, 4>2} consistently for ocean-only IRF calibration."""
    co2_up = arr(ds, m, "esm-up2p0", "co2mass")
    fg_up = arr(ds, m, "esm-up2p0", "fgco2")
    em_up = arr(ds, m, "esm-up2p0", "fco2antt")
    tas_up = arr(ds, m, "esm-up2p0", "tas")
    co2_br = arr(ds, m, br, "co2mass")
    fg_br = arr(ds, m, br, "fgco2")
    em_br = arr(ds, m, br, "fco2antt")
    tas_br = arr(ds, m, br, "tas")
    if any(x is None for x in (co2_up, fg_up, em_up, tas_up, co2_br, fg_br, tas_br)):
        return None
    t0 = audit["picontrol"][m]["tas_mean_K"]
    c0 = audit["picontrol"][m]["co2_mean_ppm"]
    fg_d = audit["picontrol"][m]["fgco2_mean_pgcyr"]
    if not math.isfinite(fg_d):
        fg_d = 0.0

    def stitch_segment(e_name: str, stop_at_co2: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray] | None:
        c = arr(ds, m, e_name, "co2mass")
        fg = arr(ds, m, e_name, "fgco2")
        em = arr(ds, m, e_name, "fco2antt")
        ta = arr(ds, m, e_name, "tas")
        if any(x is None for x in (c, fg, ta)):
            return None
        n = min(len(c), len(fg), len(ta), len(em) if em is not None else 10**6)
        if stop_at_co2 is not None:
            # Match closest CO2 index at branch point
            n = int(np.argmin(np.abs(c[:n] - stop_at_co2)))
            n = max(n, 1)
        fl, _ = budget_consistent_land_flux(ds, m, e_name, n)
        em_a = em[:n] if em is not None else np.zeros(n)
        return (em_a - fl, fg[:n] - fg_d, c[:n], ta[:n] - t0)

    if br == "esm-up2p0":
        seg = stitch_segment("esm-up2p0")
        assert seg is not None
        return {"E_tot": seg[0], "fg": seg[1], "co2": seg[2], "T": seg[3], "branch_idx": 0, "c0": c0}
    if br in ("esm-up2p0-gwl2p0", "esm-up2p0-gwl4p0"):
        s1 = stitch_segment("esm-up2p0", stop_at_co2=co2_br[0])
        s2 = stitch_segment(br)
        if s1 is None or s2 is None:
            return None
        return {
            "E_tot": np.concatenate([s1[0], s2[0]]),
            "fg": np.concatenate([s1[1], s2[1]]),
            "co2": np.concatenate([s1[2], s2[2]]),
            "T": np.concatenate([s1[3], s2[3]]),
            "branch_idx": len(s1[0]),
            "c0": c0,
        }
    if br in ("esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl4p0-50y-dn2p0"):
        base = "esm-up2p0-gwl2p0" if "gwl2p0-50y" in br else "esm-up2p0-gwl4p0"
        c_base = arr(ds, m, base, "co2mass")
        s1 = stitch_segment("esm-up2p0", stop_at_co2=c_base[0])
        s2 = stitch_segment(base)
        if s1 is None or s2 is None:
            return None
        # Exact 50 yr ZE before dn2p0 per protocol
        s2 = tuple(x[:50] for x in s2)  # type: ignore
        s3 = stitch_segment(br)
        if s3 is None:
            return None
        return {
            "E_tot": np.concatenate([s1[0], s2[0], s3[0]]),
            "fg": np.concatenate([s1[1], s2[1], s3[1]]),
            "co2": np.concatenate([s1[2], s2[2], s3[2]]),
            "T": np.concatenate([s1[3], s2[3], s3[3]]),
            "branch_idx": len(s1[0]) + 50,
            "c0": c0,
        }
    if br == "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0":
        c4 = arr(ds, m, "esm-up2p0-gwl4p0", "co2mass")
        s1 = stitch_segment("esm-up2p0", stop_at_co2=c4[0])
        s2 = stitch_segment("esm-up2p0-gwl4p0")
        if s1 is None or s2 is None:
            return None
        s2 = tuple(x[:50] for x in s2)  # type: ignore
        s3 = stitch_segment("esm-up2p0-gwl4p0-50y-dn2p0", stop_at_co2=co2_br[0])
        s4 = stitch_segment(br)
        if s3 is None or s4 is None:
            return None
        return {
            "E_tot": np.concatenate([s1[0], s2[0], s3[0], s4[0]]),
            "fg": np.concatenate([s1[1], s2[1], s3[1], s4[1]]),
            "co2": np.concatenate([s1[2], s2[2], s3[2], s4[2]]),
            "T": np.concatenate([s1[3], s2[3], s3[3], s4[3]]),
            "branch_idx": len(s1[0]) + 50 + len(s3[0]),
            "c0": c0,
        }
    return None


def calibrate_ocean_irf(ds: dict[str, Any], audit: dict[str, Any]) -> dict[str, Any]:
    """Fit ocean-only state-dependent Joos/FaIR IRF (r0, ru, rT) to each ESM.
    Two calibration protocols:
      (a) Full-ensemble fit on {2C, 4C, 2dn, 4dn, (4>2)} (reports RMSE in ppm and PgC).
      (b) Pre-collapse / low-warming fit on {2C, 2dn} -> out-of-sample prediction of {4C, 4dn, 4>2}!
          The cumulative fgco2 residual in 4C directly estimates each ESM's excess
          4C ocean-sink anomaly relative to its own 2C-calibrated carbonate/thermal baseline!
    """
    full_fits: dict[str, Any] = {}
    oos_4c_anomalies: dict[str, Any] = {}
    oos_4c_fixed_ru: dict[str, Any] = {}
    # Pooled multi-model fit (equal weight per model)
    for m in MODELS:
        print(f"      fitting {m} ...", flush=True)
        segs_all = {}
        for br in ["esm-up2p0-gwl2p0", "esm-up2p0-gwl4p0",
                   "esm-up2p0-gwl2p0-50y-dn2p0", "esm-up2p0-gwl4p0-50y-dn2p0",
                   "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0"]:
            seg = _reconstruct_full_tipmip_series(ds, m, br, audit)
            if seg is not None:
                segs_all[SHORT_EXP[br]] = seg
        if "2C" not in segs_all or "4C" not in segs_all:
            continue

        def resid_fn(p: np.ndarray, keys: list[str]) -> np.ndarray:
            r0, ru, rT = float(p[0]), float(p[1]), float(p[2])
            rs = []
            for k in keys:
                s = segs_all[k]
                sim = simulate_ocean_irf_only(s["E_tot"], s["T"], r0, ru, rT, dt=1.0, C0_ppm=s["c0"])
                # Fit cumulative ocean uptake & CO2 (scaled to comparable O(1) units)
                obs_S = np.cumsum(s["fg"])
                rs.append((sim["S_ocn_cum_pgc"] - obs_S) / 50.0)
                rs.append((sim["CO2_ppm"] - s["co2"]) / 25.0)
            return np.concatenate(rs)

        # (a) Full fit
        fit_keys = list(segs_all.keys())
        opt = optimize.least_squares(
            resid_fn, x0=np.array([65.0, 0.025, 3.0]),
            bounds=([10.0, 0.0, 0.0], [95.0, 0.25, 20.0]),
            args=(fit_keys,), max_nfev=80,
        )
        r0, ru, rT = [float(v) for v in opt.x]
        br_metrics = {}
        for k, s in segs_all.items():
            sim = simulate_ocean_irf_only(s["E_tot"], s["T"], r0, ru, rT, dt=1.0, C0_ppm=s["c0"])
            bi = s["branch_idx"]
            br_metrics[k] = {
                "rmse_co2_ppm": float(np.sqrt(np.mean((sim["CO2_ppm"] - s["co2"]) ** 2))),
                "rmse_co2_branch_ppm": float(np.sqrt(np.mean((sim["CO2_ppm"][bi:] - s["co2"][bi:]) ** 2))),
                "rmse_Socn_pgc": float(np.sqrt(np.mean((sim["S_ocn_cum_pgc"] - np.cumsum(s["fg"])) ** 2))),
                "end_Socn_err_pgc": float(sim["S_ocn_cum_pgc"][-1] - np.sum(s["fg"])),
                "cap_hits": int(sim["cap_hits"][0]),
            }
        full_fits[m] = {"r0": r0, "ru": ru, "rT": rT, "branches": br_metrics}

        # (b) Out-of-sample fit on 2C + 2dn ONLY -> test on 4C!
        tr_keys = [k for k in ("2C", "2dn") if k in segs_all]
        opt_tr = optimize.least_squares(
            resid_fn, x0=np.array([65.0, 0.025, 3.0]),
            bounds=([10.0, 0.0, 0.0], [95.0, 0.25, 20.0]),
            args=(tr_keys,), max_nfev=80,
        )
        tr0, tru, trT = [float(v) for v in opt_tr.x]
        s4 = segs_all["4C"]
        bi4 = s4["branch_idx"]
        sim4 = simulate_ocean_irf_only(s4["E_tot"], s4["T"], tr0, tru, trT, dt=1.0, C0_ppm=s4["c0"])
        obs_S4 = np.cumsum(s4["fg"])
        # Ocean uptake anomaly inside gwl4p0 branch (predicted minus observed; + means LESS uptake than predicted from 2C!)
        n4_br = len(s4["fg"]) - bi4
        n_m = min(270, n4_br)
        pred_4c_gain_270 = float(sim4["S_ocn_cum_pgc"][bi4 + n_m - 1] - sim4["S_ocn_cum_pgc"][bi4 - 1])
        obs_4c_gain_270 = float(obs_S4[bi4 + n_m - 1] - obs_S4[bi4 - 1])
        pred_4c_gain_end = float(sim4["S_ocn_cum_pgc"][-1] - sim4["S_ocn_cum_pgc"][bi4 - 1])
        obs_4c_gain_end = float(obs_S4[-1] - obs_S4[bi4 - 1])
        oos_4c_anomalies[m] = {
            "train_r0": tr0, "train_ru": tru, "train_rT": trT,
            "train_rmse_2C_Socn_pgc": float(np.sqrt(np.mean(
                (simulate_ocean_irf_only(segs_all["2C"]["E_tot"], segs_all["2C"]["T"], tr0, tru, trT, dt=1.0, C0_ppm=s4["c0"])["S_ocn_cum_pgc"] - np.cumsum(segs_all["2C"]["fg"])) ** 2
            ))),
            "pre_branch_Socn_err_pgc": float(sim4["S_ocn_cum_pgc"][bi4 - 1] - obs_S4[bi4 - 1]),
            "branch_start_CO2_err_ppm": float(sim4["CO2_ppm"][bi4] - s4["co2"][bi4]),
            "pred_4C_gain_270_pgc": pred_4c_gain_270,
            "obs_4C_gain_270_pgc": obs_4c_gain_270,
            "suppression_4C_270_pgc": pred_4c_gain_270 - obs_4c_gain_270,
            "suppression_4C_270_pct": float(100.0 * (pred_4c_gain_270 - obs_4c_gain_270) / pred_4c_gain_270) if abs(pred_4c_gain_270) > 1 else float("nan"),
            "pred_4C_gain_end_pgc": pred_4c_gain_end,
            "obs_4C_gain_end_pgc": obs_4c_gain_end,
            "suppression_4C_end_pgc": pred_4c_gain_end - obs_4c_gain_end,
            "rmse_4C_co2_ppm": float(np.sqrt(np.mean((sim4["CO2_ppm"][bi4:] - s4["co2"][bi4:]) ** 2))),
        }

        # (c) Out-of-sample sensitivity check fixing Millar's r_u = 0.019 yr/PgC
        def resid_fn_fixed_ru(p2: np.ndarray, keys: list[str]) -> np.ndarray:
            return resid_fn(np.array([p2[0], MILLAR_RC, p2[1]]), keys)

        opt_ru = optimize.least_squares(
            resid_fn_fixed_ru, x0=np.array([55.0, 2.0]),
            bounds=([10.0, 0.0], [95.0, 20.0]),
            args=(tr_keys,), max_nfev=80,
        )
        fr0, frT = float(opt_ru.x[0]), float(opt_ru.x[1])
        sim4_ru = simulate_ocean_irf_only(s4["E_tot"], s4["T"], fr0, MILLAR_RC, frT, dt=1.0, C0_ppm=s4["c0"])
        pred_4c_ru_270 = float(sim4_ru["S_ocn_cum_pgc"][bi4 + n_m - 1] - sim4_ru["S_ocn_cum_pgc"][bi4 - 1])
        oos_4c_fixed_ru[m] = {
            "train_r0": fr0, "train_ru": MILLAR_RC, "train_rT": frT,
            "pre_branch_Socn_err_pgc": float(sim4_ru["S_ocn_cum_pgc"][bi4 - 1] - obs_S4[bi4 - 1]),
            "branch_start_CO2_err_ppm": float(sim4_ru["CO2_ppm"][bi4] - s4["co2"][bi4]),
            "pred_4C_gain_270_pgc": pred_4c_ru_270,
            "obs_4C_gain_270_pgc": obs_4c_gain_270,
            "suppression_4C_270_pgc": pred_4c_ru_270 - obs_4c_gain_270,
            "suppression_4C_270_pct": float(100.0 * (pred_4c_ru_270 - obs_4c_gain_270) / pred_4c_ru_270) if abs(pred_4c_ru_270) > 1 else float("nan"),
            "rmse_4C_co2_ppm": float(np.sqrt(np.mean((sim4_ru["CO2_ppm"][bi4:] - s4["co2"][bi4:]) ** 2))),
        }

    # Multi-model median ocean-only IRF parameters
    med_r0 = float(np.median([v["r0"] for v in full_fits.values()]))
    med_ru = float(np.median([v["ru"] for v in full_fits.values()]))
    med_rT = float(np.median([v["rT"] for v in full_fits.values()]))
    return {
        "per_model_full_fit": full_fits,
        "per_model_oos_2C_to_4C": oos_4c_anomalies,
        "per_model_oos_2C_to_4C_fixed_ru_0p019": oos_4c_fixed_ru,
        "median_ocean_only_params": {"r0": med_r0, "ru": med_ru, "rT": med_rT},
    }


# ---------------------------------------------------------------------------
# 5. Numerical Verification: Analytical Exact Solution & dt Convergence
# ---------------------------------------------------------------------------
def run_numerical_verification(r0: float, ru: float, rT: float) -> dict[str, Any]:
    """(a) Exact analytical pulse-response test for linear constant-alpha IRF + 2-layer EBM.
       (b) RK4 time-step convergence table over dt = 2.0, 1.0, 0.5, 0.25, 0.125, 0.0625 yr
           on the full nonlinear state-dependent 4>2 overshoot + tipping benchmark."""
    # (a) Analytical check: 100 PgC step pulse at t=0, fixed alpha=1.0
    n_yr = 200
    E_p = np.zeros(n_yr)
    E_p[0] = 100.0
    Z = np.zeros(n_yr)
    sim_lin = simulate_coupled(E_p, Z, r0, ru, rT, ECS=3.0, C0_ppm=285.0, dt=0.125, use_linear_alpha=1.0)
    sim_exp = simulate_coupled(E_p, Z, r0, ru, rT, ECS=3.0, C0_ppm=285.0, dt=0.125, use_linear_alpha=1.0, substep_mode="expm_frozen")
    # Exact closed-form integral of 1-yr uniform emission E0 on [0,1] into 4-box IRF at t=1..200
    t_grid = np.arange(1, n_yr + 1, dtype=float)
    exact_dC = np.zeros(n_yr, dtype=float)
    for i in range(4):
        tau = JOOS_TAU[i]
        # After t=1: C_i(t) = a_i * E0 * tau * (-expm1(-1/tau)) * exp(-(t-1)/tau) (cancellation-free)
        c1 = JOOS_A[i] * 100.0 * tau * (-math.expm1(-1.0 / tau))
        exact_dC += c1 * np.exp(-(t_grid - 1.0) / tau)
    exact_co2 = 285.0 + exact_dC / PGC_PER_PPM
    # Also exact 2-layer EBM step-forcing analytical test (F = F2x = 3.93 W/m^2 constant)
    lam = F_2X_DEFAULT / 3.0
    A2 = np.array([[-(lam + EPS_DEFAULT * GAMMA_DEFAULT) / C_MIX_DEFAULT, EPS_DEFAULT * GAMMA_DEFAULT / C_MIX_DEFAULT],
                   [GAMMA_DEFAULT / C_DEEP_DEFAULT, -GAMMA_DEFAULT / C_DEEP_DEFAULT]])
    eigvals, eigvecs = np.linalg.eig(A2)
    T_eq = np.linalg.solve(-A2, np.array([F_2X_DEFAULT / C_MIX_DEFAULT, 0.0]))
    c_vec = np.linalg.solve(eigvecs, -T_eq)
    exact_T200 = float((T_eq + eigvecs @ (c_vec * np.exp(eigvals * 200.0)))[0].real)
    # Check constant forcing via fixed CO2 = 2*C0 (initial state C0 = 285 ppm extra)
    y0_2x = np.array([285.0 * PGC_PER_PPM, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    sim_2x = simulate_coupled(Z, Z, r0, ru, rT, ECS=3.0, C0_ppm=285.0, dt=0.25, y0=y0_2x, use_linear_alpha=1e9)
    lin_err_rk4 = float(np.max(np.abs(sim_lin["CO2_ppm"] - exact_co2)))
    lin_err_expm = float(np.max(np.abs(sim_exp["CO2_ppm"] - exact_co2)))
    ebm_err_200 = float(abs(sim_2x["T_K"][-1] - exact_T200))

    # (b) Nonlinear dt convergence table (overshoot rampup + ZE + rampdown + tipping pulse)
    E_nl = np.zeros(300)
    E_nl[:100] = 12.0
    E_nl[150:220] = -12.0
    F_tip = np.zeros(300)
    F_tip[100:200] = 2.0  # 200 PgC over 100 yr
    dts = [1.0, 0.5, 0.25, 0.125, 0.0625]  # include dt=0.0625 as reference ("one step beyond")
    runs = {}
    for dt in dts:
        runs[dt] = simulate_coupled(E_nl, F_tip, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=3.0, C0_ppm=285.0, dt=dt)
    ref = runs[0.0625]
    conv_table = []
    for dt in dts[:-1]:
        r = runs[dt]
        conv_table.append({
            "dt_yr": dt,
            "co2_end_ppm": float(r["CO2_ppm"][-1]),
            "T_end_K": float(r["T_K"][-1]),
            "co2_linf_err_ppm": float(np.max(np.abs(r["CO2_ppm"] - ref["CO2_ppm"]))),
            "T_linf_err_K": float(np.max(np.abs(r["T_K"] - ref["T_K"]))),
            "co2_end_err_ppm": float(abs(r["CO2_ppm"][-1] - ref["CO2_ppm"][-1])),
            "T_end_err_K": float(abs(r["T_K"][-1] - ref["T_K"][-1])),
            "mass_cons_err_pgc": r["mass_cons_err_pgc"],
        })
    # Observed convergence order between dt=0.5 and 0.25 vs 0.125
    e1, e2 = conv_table[1]["T_linf_err_K"], conv_table[2]["T_linf_err_K"]
    obs_order = float(math.log2(e1 / e2)) if (e1 > 0 and e2 > 0) else float("nan")
    # Also check forcing formula comparison (log vs Meinshausen 2020) at 450, 900, 1100 ppm
    rf_comp = []
    for cp in [450.0, 570.0, 900.0, 1100.0]:
        f_log = erf_co2_log(cp, 285.0)
        f_m20 = erf_co2_meinshausen2020(cp, 285.0)
        rf_comp.append({"CO2_ppm": cp, "RF_log_wm2": f_log, "RF_M2020_wm2": f_m20,
                        "pct_diff": float(100.0 * (f_m20 - f_log) / f_log)})
    # (c) 2,000-yr RK4 dt convergence (dt=0.5 vs 0.125) across all ECS=2..5 compound runs
    #     and Meinshausen (2020) ERF structural check at ECS=3.0 K
    long_dt_check: dict[str, Any] = {}
    max_long_dt_err = 0.0
    for ecs_v in [2.0, 3.0, 4.0, 5.0]:
        pws_v = build_canonical_pathways(MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_v, dt=0.5, post_yr=2001)
        ek_v = f"ECS_{ecs_v:.1f}"
        long_dt_check[ek_v] = {}
        for pw_n in ["2C", "4C", "4>2"]:
            E_v, ts_v = pws_v[pw_n]["E"], pws_v[pw_n]["tip_start"]
            Ft_v = (make_tipping_pulse(len(E_v), ts_v, 200.0, 100, "box")
                    + make_tipping_pulse(len(E_v), ts_v, 150.0, 200, "box"))
            b5 = simulate_coupled(E_v, np.zeros_like(E_v), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_v, dt=0.5)
            s5 = simulate_coupled(E_v, Ft_v, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_v, dt=0.5)
            b1 = simulate_coupled(E_v, np.zeros_like(E_v), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_v, dt=0.125)
            s1 = simulate_coupled(E_v, Ft_v, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_v, dt=0.125)
            err_v = float(np.max(np.abs((s5["T_K"][ts_v:] - b5["T_K"][ts_v:]) - (s1["T_K"][ts_v:] - b1["T_K"][ts_v:]))))
            max_long_dt_err = max(max_long_dt_err, err_v)
            long_dt_check[ek_v][pw_n] = {"dT_linf_0p5_vs_0p125_K": err_v}

    m2020_check: dict[str, Any] = {}
    pws_m3 = build_canonical_pathways(MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=3.0, dt=0.5, post_yr=2001)
    for pw_n in ["2C", "4C", "4>2"]:
        E_v, ts_v = pws_m3[pw_n]["E"], pws_m3[pw_n]["tip_start"]
        Ft_v = (make_tipping_pulse(len(E_v), ts_v, 200.0, 100, "box")
                + make_tipping_pulse(len(E_v), ts_v, 150.0, 200, "box"))
        bm = simulate_coupled(E_v, np.zeros_like(E_v), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=3.0, dt=0.5, forcing_mode="meinshausen2020")
        sm = simulate_coupled(E_v, Ft_v, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=3.0, dt=0.5, forcing_mode="meinshausen2020")
        dTm = sm["T_K"][ts_v:] - bm["T_K"][ts_v:]
        im_m = int(np.argmax(dTm[:2001]))
        m2020_check[pw_n] = {
            "dT_200_K": float(dTm[200]),
            "dT_349_K": float(dTm[349]),
            "dT_max_2000_K": float(dTm[im_m]),
            "t_max_2000_yr": int(im_m),
            "cap_hits_2000": int(sm["cap_hits"]),
        }

    return {
        "linear_irf_max_err_rk4_ppm": lin_err_rk4,
        "linear_irf_max_err_expm_ppm": lin_err_expm,
        "ebm_2xCO2_T200_exact_K": exact_T200,
        "ebm_2xCO2_T200_err_K": ebm_err_200,
        "dt_convergence_vs_0p0625": conv_table,
        "ref_0p0625": {"CO2_end_ppm": float(ref["CO2_ppm"][-1]), "T_end_K": float(ref["T_K"][-1]),
                       "mass_cons_err_pgc": ref["mass_cons_err_pgc"]},
        "observed_order_T_linf": obs_order,
        "long_2000yr_dt_0p5_vs_0p125": long_dt_check,
        "max_long_2000yr_dt_err_K": max_long_dt_err,
        "forcing_formula_comparison": rf_comp,
        "meinshausen2020_compound_ECS3_2000yr": m2020_check,
    }


# ---------------------------------------------------------------------------
# 6. Counterfactual Pathway Simulator (TIPMIP Empirical + Canonical + CDR)
# ---------------------------------------------------------------------------
def build_canonical_pathways(
    r0: float, ru: float, rT: float, ECS: float, C0_ppm: float = 285.0,
    rate_pgcyr: float = 12.0, post_yr: int = 350, dt: float = 0.25,
) -> dict[str, dict[str, Any]]:
    """Construct TIPMIP-style pathways calibrated to hit GWL=2.0 C and 4.0 C at chosen ECS:
      - 2C:  ramp up at +rate until T=2.0 K, then 0 emissions for `post_yr`
      - 4C:  ramp up at +rate until T=4.0 K, then 0 emissions for `post_yr`
      - 2dn: ramp up to 2.0 K, 50 yr ZE, ramp down at -rate until T=0.0 K (capped 180 yr), then 0
      - 4>2: ramp up to 4.0 K, 50 yr ZE, ramp down at -rate until T=2.0 K, then 0 for `post_yr`
    Also returns branching index `t0` where declining/zero-emission phase begins."""
    def run_to_threshold(T_target: float, E_rate: float, y_start: np.ndarray | None,
                         max_yr: int = 500, direction: int = +1) -> tuple[np.ndarray, int]:
        E_arr = np.full(max_yr, E_rate, dtype=float)
        sim = simulate_coupled(E_arr, np.zeros(max_yr), r0, ru, rT, ECS=ECS, C0_ppm=C0_ppm, dt=dt, y0=y_start)
        cond = (sim["T_K"] >= T_target) if direction > 0 else (sim["T_K"] <= T_target)
        idx = int(np.argmax(cond)) if np.any(cond) else max_yr - 1
        return E_arr[: idx + 1], idx + 1

    e_up2, n_up2 = run_to_threshold(2.0, +rate_pgcyr, None, 500, +1)
    e_up4, n_up4 = run_to_threshold(4.0, +rate_pgcyr, None, 700, +1)

    E_2C = np.concatenate([e_up2, np.zeros(post_yr)])
    E_4C = np.concatenate([e_up4, np.zeros(post_yr)])

    # 2dn: 50 yr ZE then -rate until T<=0.0 K (or max 180 yr), then 200 yr ZE
    s_2ze50 = simulate_coupled(np.concatenate([e_up2, np.zeros(50)]), np.zeros(n_up2 + 50),
                               r0, ru, rT, ECS=ECS, C0_ppm=C0_ppm, dt=dt)
    e_2dn_seg, n_2dn = run_to_threshold(0.0, -rate_pgcyr, s_2ze50["final_state"], 220, -1)
    E_2dn = np.concatenate([e_up2, np.zeros(50), e_2dn_seg, np.zeros(200)])

    # 4>2: 50 yr ZE then -rate until T<=2.0 K, then post_yr ZE
    s_4ze50 = simulate_coupled(np.concatenate([e_up4, np.zeros(50)]), np.zeros(n_up4 + 50),
                               r0, ru, rT, ECS=ECS, C0_ppm=C0_ppm, dt=dt)
    e_4dn_seg, n_4dn = run_to_threshold(2.0, -rate_pgcyr, s_4ze50["final_state"], 300, -1)
    E_4to2 = np.concatenate([e_up4, np.zeros(50), e_4dn_seg, np.zeros(post_yr)])

    return {
        "2C": {"E": E_2C, "tip_start": n_up2, "cum_E_at_start": float(np.sum(e_up2))},
        "4C": {"E": E_4C, "tip_start": n_up4, "cum_E_at_start": float(np.sum(e_up4))},
        "2dn": {"E": E_2dn, "tip_start": n_up2 + 50, "cum_E_at_start": float(np.sum(e_up2)),
                "dn_dur": n_2dn, "cum_E_net": float(np.sum(E_2dn))},
        "4>2": {"E": E_4to2, "tip_start": n_up4 + 50 + n_4dn, "cum_E_at_start": float(np.sum(E_4to2)),
                "dn_dur": n_4dn, "cum_E_net": float(np.sum(E_4to2))},
    }


def make_tipping_pulse(n_yr: int, start_yr: int, total_pgc: float, dur_yr: int, shape: str = "box") -> np.ndarray:
    f = np.zeros(n_yr, dtype=float)
    end_yr = min(start_yr + dur_yr, n_yr)
    if end_yr <= start_yr:
        return f
    if shape == "box":
        f[start_yr:end_yr] = total_pgc / float(dur_yr)
    elif shape == "logistic":
        t = np.arange(end_yr - start_yr, dtype=float) + 0.5
        t_mid = 0.5 * dur_yr
        k = 8.0 / dur_yr
        s = 1.0 / (1.0 + np.exp(-k * (t - t_mid)))
        w = np.gradient(s)
        w = np.maximum(w, 0.0)
        f[start_yr:end_yr] = total_pgc * (w / np.sum(w))
    return f


def compute_extra_cdr(
    E_base: np.ndarray, F_tip: np.ndarray, tip_start: int, eval_yr: int,
    r0: float, ru: float, rT: float, ECS: float, C0_ppm: float = 285.0, dt: float = 0.5,
) -> dict[str, float]:
    """Exact extra constant CDR (over [tip_start, eval_yr], duration = eval_yr - tip_start)
    needed to restore atmospheric CO2 OR surface temperature T at `eval_yr` to baseline."""
    base = simulate_coupled(E_base, np.zeros_like(E_base), r0, ru, rT, ECS=ECS, C0_ppm=C0_ppm, dt=dt)
    target_co2 = float(base["CO2_ppm"][eval_yr])
    target_T = float(base["T_K"][eval_yr])
    dur = eval_yr - tip_start
    total_tip = float(np.sum(F_tip[: eval_yr + 1]))

    def res_co2(cdr_total: float) -> float:
        cdr = make_tipping_pulse(len(E_base), tip_start, -cdr_total, dur)
        s = simulate_coupled(E_base + cdr, F_tip, r0, ru, rT, ECS=ECS, C0_ppm=C0_ppm, dt=dt)
        return float(s["CO2_ppm"][eval_yr] - target_co2)

    def res_T(cdr_total: float) -> float:
        cdr = make_tipping_pulse(len(E_base), tip_start, -cdr_total, dur)
        s = simulate_coupled(E_base + cdr, F_tip, r0, ru, rT, ECS=ECS, C0_ppm=C0_ppm, dt=dt)
        return float(s["T_K"][eval_yr] - target_T)

    cdr_co2 = float(optimize.brentq(res_co2, 0.0, 2.5 * max(total_tip, 50.0), xtol=1e-2))
    cdr_T = float(optimize.brentq(res_T, 0.0, 2.5 * max(total_tip, 50.0), xtol=1e-2))
    return {
        "tip_released_by_eval_pgc": total_tip,
        "cdr_to_restore_CO2_pgc": cdr_co2,
        "cdr_to_restore_CO2_gtco2": cdr_co2 * GTCO2_PER_PGC,
        "cdr_CO2_ratio": cdr_co2 / total_tip if total_tip > 0 else float("nan"),
        "cdr_to_restore_T_pgc": cdr_T,
        "cdr_to_restore_T_gtco2": cdr_T * GTCO2_PER_PGC,
        "cdr_T_ratio": cdr_T / total_tip if total_tip > 0 else float("nan"),
    }


def run_counterfactual_suite(
    ds: dict[str, Any], audit: dict[str, Any], calib: dict[str, Any], amoc_res: dict[str, Any]
) -> dict[str, Any]:
    out: dict[str, Any] = {
        "empirical_land_attribution": {},
        "empirical_amoc_4C_ocean_attribution": {},
        "empirical_amoc_4C_ocean_attribution_fixed_ru_0p019": {},
        "canonical_benchmarks_millar_ar6": {},
        "canonical_benchmarks_ocean_irf_check": {},
        "feedback_amplification_table": [],
        "compound_feedback_decomposition": {},
        "compound_crossover_2C_over_4to2": {},
        "compound_trajectories_ECS3": {},
        "extra_cdr_to_restore_2C_and_4C": {},
        "kaufhold_2025_climberx_scale": {},
    }

    # --- Exp 1: Empirical TIPMIP post-cessation land carbon attribution ---
    # Counterfactual: remove each ESM's actual post-cessation land flux (set F_land = 0 in branch)
    # using that ESM's calibrated ocean-only IRF + standard ECS=3.0 K 2-layer EBM!
    # Also compute piControl-drift-corrected sensitivity for every branch.
    for m, fit in calib["per_model_full_fit"].items():
        r0, ru, rT = fit["r0"], fit["ru"], fit["rT"]
        pic = audit["picontrol"][m]
        c0 = pic["co2_mean_ppm"]
        nb_drift = pic["nbp_mean_pgcyr"] if math.isfinite(pic["nbp_mean_pgcyr"]) else 0.0
        cl_drift_yr = pic["cLand_drift_pgc_per_c"] / 100.0 if math.isfinite(pic["cLand_drift_pgc_per_c"]) else 0.0
        m_attr: dict[str, Any] = {}
        for br in ["esm-up2p0-gwl2p0", "esm-up2p0-gwl4p0", "esm-up2p0-gwl4p0-50y-dn2p0-gwl2p0"]:
            seg = _reconstruct_full_tipmip_series(ds, m, br, audit)
            if seg is None:
                continue
            bi = seg["branch_idx"]
            n_tot = len(seg["E_tot"])
            # Actual branch land flux (+ = sink, - = source)
            n_br = n_tot - bi
            fl_br, fl_src = budget_consistent_land_flux(ds, m, br, n_br)
            d_fl_drift = nb_drift if fl_src == "nbp" else (cl_drift_yr if fl_src == "d(cLand)/dt" else 0.0)
            fl_br_dc = fl_br - d_fl_drift
            # Counterfactual total flux if post-cessation land flux had been 0 (add +fl_br back!)
            E_act = seg["E_tot"].copy()
            E_no_land = E_act.copy()
            E_no_land[bi:] = E_act[bi:] + fl_br  # removes -fl_br -> sets F_land=0 in branch
            E_no_land_dc = E_act.copy()
            E_no_land_dc[bi:] = E_act[bi:] + fl_br_dc

            sim_act = simulate_coupled(E_act, np.zeros(n_tot), r0, ru, rT, ECS=3.0, C0_ppm=c0, dt=0.5,
                                       fixed_T_for_irf=seg["T"])
            sim_cf = simulate_coupled(E_no_land, np.zeros(n_tot), r0, ru, rT, ECS=3.0, C0_ppm=c0, dt=0.5,
                                      fixed_T_for_irf=seg["T"])
            sim_cf_dc = simulate_coupled(E_no_land_dc, np.zeros(n_tot), r0, ru, rT, ECS=3.0, C0_ppm=c0, dt=0.5,
                                         fixed_T_for_irf=seg["T"])
            # Also with dynamic T feedback (true coupled dT_CO2!)
            sim_act_dyn = simulate_coupled(E_act, np.zeros(n_tot), r0, ru, rT, ECS=3.0, C0_ppm=c0, dt=0.5)
            sim_cf_dyn = simulate_coupled(E_no_land, np.zeros(n_tot), r0, ru, rT, ECS=3.0, C0_ppm=c0, dt=0.5)

            d_co2_end = float(sim_act["CO2_ppm"][-1] - sim_cf["CO2_ppm"][-1])
            d_T_end = float(sim_act["T_K"][-1] - sim_cf["T_K"][-1])
            d_co2_dc = float(sim_act["CO2_ppm"][-1] - sim_cf_dc["CO2_ppm"][-1])
            d_T_dc = float(sim_act["T_K"][-1] - sim_cf_dc["T_K"][-1])
            d_co2_dyn = float(sim_act_dyn["CO2_ppm"][-1] - sim_cf_dyn["CO2_ppm"][-1])
            d_T_dyn = float(sim_act_dyn["T_K"][-1] - sim_cf_dyn["T_K"][-1])
            m_attr[SHORT_EXP[br]] = {
                "fl_source": fl_src,
                "N_branch": int(n_br),
                "cum_Fland_branch_pgc": float(np.sum(fl_br)),
                "cum_Fland_branch_dc_pgc": float(np.sum(fl_br_dc)),
                "dCO2_from_land_ppm": d_co2_end,
                "dT_from_land_K": d_T_end,
                "dCO2_from_land_dc_ppm": d_co2_dc,
                "dT_from_land_dc_K": d_T_dc,
                "dCO2_from_land_with_Tfb_ppm": d_co2_dyn,
                "dT_from_land_with_Tfb_K": d_T_dyn,
                "actual_ESM_dT_change_K": float(np.mean(seg["T"][-30:]) - np.mean(seg["T"][bi:bi + 5])),
            }
        out["empirical_land_attribution"][m] = m_attr

    # --- Exp 2: Empirical TIPMIP out-of-sample 4C ocean-sink suppression -> dCO2, dT_CO2 ---
    # Propagate each model's 2C-to-4C suppressed ocean uptake (free r_u AND fixed Millar r_u=0.019)
    for m, oos in calib["per_model_oos_2C_to_4C"].items():
        seg4 = _reconstruct_full_tipmip_series(ds, m, "esm-up2p0-gwl4p0", audit)
        if seg4 is None:
            continue
        c0 = seg4["c0"]
        bi4 = seg4["branch_idx"]
        sim_pred = simulate_ocean_irf_only(
            seg4["E_tot"], seg4["T"], oos["train_r0"], oos["train_ru"], oos["train_rT"], dt=0.5, C0_ppm=c0
        )
        sup_rate = np.zeros_like(seg4["E_tot"])
        sup_rate[bi4:] = sim_pred["fgco2_pgcyr"][bi4:] - seg4["fg"][bi4:]
        sim_base = simulate_coupled(seg4["E_tot"], np.zeros_like(sup_rate), oos["train_r0"], oos["train_ru"], oos["train_rT"],
                                    ECS=3.0, C0_ppm=c0, dt=0.5)
        sim_with_sup = simulate_coupled(seg4["E_tot"], sup_rate, oos["train_r0"], oos["train_ru"], oos["train_rT"],
                                        ECS=3.0, C0_ppm=c0, dt=0.5)
        n270 = min(bi4 + 270, len(sup_rate))
        out["empirical_amoc_4C_ocean_attribution"][m] = {
            "amoc_4C_class": amoc_res["models"][m]["amoc_4C_class"],
            "amoc_4C_frac_end": amoc_res["models"][m]["4C"].get("amoc_frac_end", float("nan")),
            "suppression_270_pgc": oos["suppression_4C_270_pgc"],
            "suppression_270_pct": oos["suppression_4C_270_pct"],
            "suppression_end_pgc": oos["suppression_4C_end_pgc"],
            "dCO2_at_270_ppm": float(sim_with_sup["CO2_ppm"][n270 - 1] - sim_base["CO2_ppm"][n270 - 1]),
            "dT_CO2_at_270_K": float(sim_with_sup["T_K"][n270 - 1] - sim_base["T_K"][n270 - 1]),
            "dCO2_end_ppm": float(sim_with_sup["CO2_ppm"][-1] - sim_base["CO2_ppm"][-1]),
            "dT_CO2_end_K": float(sim_with_sup["T_K"][-1] - sim_base["T_K"][-1]),
            "train_rmse_2C_Socn_pgc": oos["train_rmse_2C_Socn_pgc"],
            "rmse_4C_co2_ppm": oos["rmse_4C_co2_ppm"],
        }

        oos_ru = calib["per_model_oos_2C_to_4C_fixed_ru_0p019"][m]
        sim_pred_ru = simulate_ocean_irf_only(
            seg4["E_tot"], seg4["T"], oos_ru["train_r0"], oos_ru["train_ru"], oos_ru["train_rT"], dt=0.5, C0_ppm=c0
        )
        sup_rate_ru = np.zeros_like(seg4["E_tot"])
        sup_rate_ru[bi4:] = sim_pred_ru["fgco2_pgcyr"][bi4:] - seg4["fg"][bi4:]
        sim_base_ru = simulate_coupled(seg4["E_tot"], np.zeros_like(sup_rate_ru), oos_ru["train_r0"], oos_ru["train_ru"], oos_ru["train_rT"],
                                       ECS=3.0, C0_ppm=c0, dt=0.5)
        sim_with_sup_ru = simulate_coupled(seg4["E_tot"], sup_rate_ru, oos_ru["train_r0"], oos_ru["train_ru"], oos_ru["train_rT"],
                                           ECS=3.0, C0_ppm=c0, dt=0.5)
        out["empirical_amoc_4C_ocean_attribution_fixed_ru_0p019"][m] = {
            "amoc_4C_class": amoc_res["models"][m]["amoc_4C_class"],
            "suppression_270_pgc": oos_ru["suppression_4C_270_pgc"],
            "suppression_270_pct": oos_ru["suppression_4C_270_pct"],
            "dCO2_at_270_ppm": float(sim_with_sup_ru["CO2_ppm"][n270 - 1] - sim_base_ru["CO2_ppm"][n270 - 1]),
            "dT_CO2_at_270_K": float(sim_with_sup_ru["T_K"][n270 - 1] - sim_base_ru["T_K"][n270 - 1]),
            "pre_branch_Socn_err_pgc": oos_ru["pre_branch_Socn_err_pgc"],
            "branch_start_CO2_err_ppm": oos_ru["branch_start_CO2_err_ppm"],
        }

    # --- Exp 3: Canonical Tipping Benchmarks (Millar/AR6 full land+ocean IRF) ---
    # Extended to post_yr=2001 (years 0..2000 after pulse onset) to report BOTH
    # fixed-horizon year-349 warming (matching the 300-500 yr TIPMIP horizon, zero cap hits)
    # AND 0-2000 yr multi-century maxima (explicitly flagging interior vs endpoint & cap hits).
    scenarios = [
        ("veg_50PgC_50y", 50.0, 50, "box"),
        ("veg_100PgC_50y", 100.0, 50, "box"),
        ("veg_100PgC_100y", 100.0, 100, "box"),
        ("veg_200PgC_100y", 200.0, 100, "box"),
        ("veg_200PgC_100y_logistic", 200.0, 100, "logistic"),
        ("amoc_ocn_100PgC_200y", 100.0, 200, "box"),
        ("amoc_ocn_150PgC_200y", 150.0, 200, "box"),
        ("amoc_ocn_200PgC_200y", 200.0, 200, "box"),
        ("compound_100veg_100ocn", 200.0, 150, "box"),
        ("compound_200veg_150ocn", 350.0, 150, "box"),
    ]
    ecs_list = [2.0, 3.0, 4.0, 5.0]
    for ecs in ecs_list:
        pws = build_canonical_pathways(MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs, dt=0.5, post_yr=2001)
        e_key = f"ECS_{ecs:.1f}"
        out["canonical_benchmarks_millar_ar6"][e_key] = {}
        comp_dT_by_pw: dict[str, np.ndarray] = {}
        for pw_name in ["2C", "4C", "2dn", "4>2"]:
            pw = pws[pw_name]
            E_b = pw["E"]
            ts = pw["tip_start"]
            n_post = len(E_b) - ts
            base = simulate_coupled(E_b, np.zeros_like(E_b), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs, dt=0.5)
            base_nofb = simulate_coupled(
                E_b, np.zeros_like(E_b), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs, dt=0.5,
                fixed_T_for_irf=base["T_K"], fixed_Cacc_for_irf=base["S_sink_pgc"],
            )
            has_349_pw = (n_post >= 350)
            pw_res: dict[str, Any] = {
                "tip_start_yr": int(ts),
                "post_horizon_yr": int(n_post - 1),
                "base_CO2_at_start_ppm": float(base["CO2_ppm"][ts]),
                "base_T_at_start_K": float(base["T_K"][ts]),
                "base_CO2_plus200_ppm": float(base["CO2_ppm"][min(ts + 200, len(E_b) - 1)]),
                "base_T_plus200_K": float(base["T_K"][min(ts + 200, len(E_b) - 1)]),
                "base_CO2_plus349_ppm": float(base["CO2_ppm"][ts + 349]) if has_349_pw else float("nan"),
                "base_T_plus349_K": float(base["T_K"][ts + 349]) if has_349_pw else float("nan"),
                "base_cap_hits_349": int(np.sum(base["cap_hits_yr"][: min(ts + 350, len(E_b))])),
                "base_cap_hits_2000": int(base["cap_hits"]),
                "cum_E_at_start_pgc": pw["cum_E_at_start"],
                "cases": {},
            }
            for sc_name, tot, dur, shp in scenarios:
                if sc_name == "compound_100veg_100ocn":
                    F_tip = (make_tipping_pulse(len(E_b), ts, 100.0, 100, "box")
                             + make_tipping_pulse(len(E_b), ts, 100.0, 200, "box"))
                elif sc_name == "compound_200veg_150ocn":
                    F_tip = (make_tipping_pulse(len(E_b), ts, 200.0, 100, "box")
                             + make_tipping_pulse(len(E_b), ts, 150.0, 200, "box"))
                else:
                    F_tip = make_tipping_pulse(len(E_b), ts, tot, dur, shp)

                sim = simulate_coupled(E_b, F_tip, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs, dt=0.5)
                sim_nofb = simulate_coupled(
                    E_b, F_tip, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs, dt=0.5,
                    fixed_T_for_irf=base["T_K"], fixed_Cacc_for_irf=base["S_sink_pgc"],
                )
                dC = sim["CO2_ppm"] - base["CO2_ppm"]
                dT = sim["T_K"] - base["T_K"]
                dT_nf = sim_nofb["T_K"] - base_nofb["T_K"]
                dC_nf = sim_nofb["CO2_ppm"] - base_nofb["CO2_ppm"]
                dC_p = dC[ts:]
                dT_p = dT[ts:]
                i100 = min(ts + 100, len(E_b) - 1)
                i200 = min(ts + 200, len(E_b) - 1)
                has_300 = (len(dT_p) > 300)
                has_349 = (len(dT_p) > 349)
                t_dc_pk = int(np.argmax(dC_p))
                if has_349:
                    win349 = dT_p[:350]
                    t_max_349 = int(np.argmax(win349))
                    dt_max_349 = float(win349[t_max_349])
                    is_int_349 = bool(0 < t_max_349 < 349)
                else:
                    t_max_349 = None
                    dt_max_349 = float("nan")
                    is_int_349 = None
                has_2000 = (len(dT_p) >= 2001)
                if has_2000:
                    win2k = dT_p[:2001]
                    t_max_2000 = int(np.argmax(win2k))
                    dt_max_2000 = float(win2k[t_max_2000])
                    is_int_2000 = bool(0 < t_max_2000 < 2000)
                    dt_2000 = float(win2k[2000])
                else:
                    t_max_2000 = None
                    dt_max_2000 = float("nan")
                    is_int_2000 = None
                    dt_2000 = float("nan")
                caps_349 = int(np.sum(sim["cap_hits_yr"][: min(ts + 350, len(E_b))]))
                caps_all = int(sim["cap_hits"])
                post_caps = np.where(sim["cap_hits_yr"][ts:] > 0)[0]
                first_cap_yr = int(post_caps[0]) if len(post_caps) > 0 else None
                rel200 = float(np.sum(F_tip[: i200 + 1]))
                af200 = float(dC[i200] * PGC_PER_PPM / rel200) if rel200 > 0 else float("nan")
                pw_res["cases"][sc_name] = {
                    "dCO2_100_ppm": float(dC[i100]),
                    "dCO2_200_ppm": float(dC[i200]),
                    "dCO2_300_ppm": float(dC_p[300]) if has_300 else float("nan"),
                    "dCO2_349_ppm": float(dC_p[349]) if has_349 else float("nan"),
                    "dCO2_peak_ppm": float(dC_p[t_dc_pk]),
                    "t_dCO2_peak_yr": int(t_dc_pk),
                    "dT_100_K": float(dT[i100]),
                    "dT_200_K": float(dT[i200]),
                    "dT_300_K": float(dT_p[300]) if has_300 else float("nan"),
                    "dT_349_K": float(dT_p[349]) if has_349 else float("nan"),
                    "dT_max_349_K": dt_max_349,
                    "t_max_349_yr": t_max_349,
                    "is_interior_max_349": is_int_349,
                    "dT_max_2000_K": dt_max_2000,
                    "t_max_2000_yr": t_max_2000,
                    "is_interior_max_2000": is_int_2000,
                    "dT_2000_K": dt_2000,
                    "dCO2_nofb_200_ppm": float(dC_nf[i200]),
                    "dT_nofb_200_K": float(dT_nf[i200]),
                    "fb_amp_ratio_dT_200": float(dT[i200] / dT_nf[i200]) if dT_nf[i200] > 1e-6 else float("nan"),
                    "AF_200": af200,
                    "dT_per_100PgC_349_K": float(dT_p[349] / (tot / 100.0)) if has_349 else float("nan"),
                    "dT_per_100PgC_max2000_K": float(dt_max_2000 / (tot / 100.0)) if has_2000 else float("nan"),
                    "cap_hits_349": caps_349,
                    "cap_hits_2000": caps_all,
                    "first_cap_hit_yr": first_cap_yr,
                }
                if sc_name == "compound_200veg_150ocn" and pw_name in ("2C", "4C", "4>2"):
                    comp_dT_by_pw[pw_name] = dT_p[:2001].copy()
            out["canonical_benchmarks_millar_ar6"][e_key][pw_name] = pw_res

        # Record exact crossover year where 2C overtakes 4>2 on compound_200veg_150ocn
        dt2_c, dt42_c = comp_dT_by_pw["2C"], comp_dT_by_pw["4>2"]
        cross_idx = np.where((np.arange(len(dt2_c)) > 50) & (dt2_c >= dt42_c))[0]
        cy = int(cross_idx[0]) if len(cross_idx) > 0 else None
        out["compound_crossover_2C_over_4to2"][e_key] = {
            "crossover_yr": cy,
            "dT_at_crossover_K": float(dt2_c[cy]) if cy is not None else float("nan"),
        }
        if abs(ecs - 3.0) < 1e-9:
            yrs_s = sorted(set(list(range(0, 2001, 5)) + [349, 563, 809, 998, 1599]))
            out["compound_trajectories_ECS3"] = {
                "years": yrs_s,
                "2C_dT_K": [round(float(comp_dT_by_pw["2C"][y]), 5) for y in yrs_s],
                "4C_dT_K": [round(float(comp_dT_by_pw["4C"][y]), 5) for y in yrs_s],
                "4>2_dT_K": [round(float(comp_dT_by_pw["4>2"][y]), 5) for y in yrs_s],
            }

    # Structural check: repeat veg_200PgC_100y and amoc_ocn_150PgC_200y with TIPMIP median ocean-only IRF
    mp = calib["median_ocean_only_params"]
    pws_oc = build_canonical_pathways(mp["r0"], mp["ru"], mp["rT"], ECS=3.0, dt=0.5, post_yr=2001)
    for pw_name in ["2C", "4C", "4>2"]:
        pw = pws_oc[pw_name]
        E_b, ts = pw["E"], pw["tip_start"]
        base = simulate_coupled(E_b, np.zeros_like(E_b), mp["r0"], mp["ru"], mp["rT"], ECS=3.0, dt=0.5)
        res_pw = {}
        for sc_name, tot, dur in [("veg_200PgC_100y", 200.0, 100), ("amoc_ocn_150PgC_200y", 150.0, 200)]:
            F_tip = make_tipping_pulse(len(E_b), ts, tot, dur, "box")
            sim = simulate_coupled(E_b, F_tip, mp["r0"], mp["ru"], mp["rT"], ECS=3.0, dt=0.5)
            dC_p = sim["CO2_ppm"][ts:] - base["CO2_ppm"][ts:]
            dT_p = sim["T_K"][ts:] - base["T_K"][ts:]
            t_m2k = int(np.argmax(dT_p[:2001]))
            res_pw[sc_name] = {
                "base_CO2_start_ppm": float(base["CO2_ppm"][ts]),
                "dCO2_200_ppm": float(dC_p[200]),
                "dT_200_K": float(dT_p[200]),
                "dT_349_K": float(dT_p[349]),
                "dCO2_peak_ppm": float(np.max(dC_p)),
                "dT_max_2000_K": float(dT_p[t_m2k]),
                "t_max_2000_yr": int(t_m2k),
                "is_interior_max_2000": bool(0 < t_m2k < 2000),
                "AF_200": float(dC_p[200] * PGC_PER_PPM / tot),
            }
        out["canonical_benchmarks_ocean_irf_check"][pw_name] = res_pw

    # Also record Psi(4C vs 2C) directly from the dynamic coupled model (ECS=3.0, veg_100PgC_50y & compound)
    e3 = out["canonical_benchmarks_millar_ar6"]["ECS_3.0"]
    c2_bg = e3["2C"]["base_CO2_at_start_ppm"]
    c4_bg = e3["4C"]["base_CO2_at_start_ppm"]
    sc_test = "veg_100PgC_50y"
    psi_dyn_100 = (e3["4C"]["cases"][sc_test]["dT_100_K"] / e3["2C"]["cases"][sc_test]["dT_100_K"])
    psi_dyn_200 = (e3["4C"]["cases"][sc_test]["dT_200_K"] / e3["2C"]["cases"][sc_test]["dT_200_K"])
    psi_dyn_349 = (e3["4C"]["cases"][sc_test]["dT_349_K"] / e3["2C"]["cases"][sc_test]["dT_349_K"])
    psi_dyn_m2k = (e3["4C"]["cases"][sc_test]["dT_max_2000_K"] / e3["2C"]["cases"][sc_test]["dT_max_2000_K"])
    af_ratio_200 = (e3["4C"]["cases"][sc_test]["AF_200"] / e3["2C"]["cases"][sc_test]["AF_200"])
    out["dynamic_competing_nonlinearity_ECS3"] = {
        "scenario": sc_test,
        "C_bg_2C_ppm": c2_bg,
        "C_bg_4C_ppm": c4_bg,
        "log_forcing_ratio_C2_over_C4": c2_bg / c4_bg,
        "AF_ratio_4C_over_2C_t200": af_ratio_200,
        "dCO2_ratio_4C_over_2C_t200": e3["4C"]["cases"][sc_test]["dCO2_200_ppm"] / e3["2C"]["cases"][sc_test]["dCO2_200_ppm"],
        "dT_ratio_4C_over_2C_t100": psi_dyn_100,
        "dT_ratio_4C_over_2C_t200": psi_dyn_200,
        "dT_ratio_4C_over_2C_t349": psi_dyn_349,
        "dT_ratio_4C_over_2C_max2000": psi_dyn_m2k,
        "dT_ratio_4C_over_2C_compound_t349": (
            e3["4C"]["cases"]["compound_200veg_150ocn"]["dT_349_K"]
            / e3["2C"]["cases"]["compound_200veg_150ocn"]["dT_349_K"]
        ),
        "dT_ratio_4C_over_2C_compound_max2000": (
            e3["4C"]["cases"]["compound_200veg_150ocn"]["dT_max_2000_K"]
            / e3["2C"]["cases"]["compound_200veg_150ocn"]["dT_max_2000_K"]
        ),
        "dCO2_ratio_4C_over_2C_compound_peak": (
            e3["4C"]["cases"]["compound_200veg_150ocn"]["dCO2_peak_ppm"]
            / e3["2C"]["cases"]["compound_200veg_150ocn"]["dCO2_peak_ppm"]
        ),
    }

    # --- Exp 4: Feedback amplification summary (ECS = 2..5) & Kaufhold 2025 scale ---
    for ecs in ecs_list:
        ek = f"ECS_{ecs:.1f}"
        for pw_name in ["2C", "4C", "4>2"]:
            c_rec = out["canonical_benchmarks_millar_ar6"][ek][pw_name]["cases"]["compound_200veg_150ocn"]
            out["feedback_amplification_table"].append({
                "ECS": ecs, "pathway": pw_name,
                "dCO2_200_ppm": c_rec["dCO2_200_ppm"],
                "dCO2_nofb_200_ppm": c_rec["dCO2_nofb_200_ppm"],
                "dT_200_K": c_rec["dT_200_K"],
                "dT_nofb_200_K": c_rec["dT_nofb_200_K"],
                "fb_amp_ratio": c_rec["fb_amp_ratio_dT_200"],
                "dT_349_K": c_rec["dT_349_K"],
                "dT_max_349_K": c_rec["dT_max_349_K"],
                "t_max_349_yr": c_rec["t_max_349_yr"],
                "dT_max_2000_K": c_rec["dT_max_2000_K"],
                "t_max_2000_yr": c_rec["t_max_2000_yr"],
                "is_interior_max_2000": c_rec["is_interior_max_2000"],
                "cap_hits_349": c_rec["cap_hits_349"],
                "cap_hits_2000": c_rec["cap_hits_2000"],
                "first_cap_hit_yr": c_rec["first_cap_hit_yr"],
            })

    # Feedback decomposition (Full vs No-fb vs T-fb-only vs Cacc-fb-only) for ECS=3 and ECS=5
    for ecs_d in [3.0, 5.0]:
        ek_d = f"ECS_{ecs_d:.1f}"
        pws_d = build_canonical_pathways(MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5, post_yr=2001)
        out["compound_feedback_decomposition"][ek_d] = {}
        for pw_n in ["2C", "4C", "4>2"]:
            E_b, ts = pws_d[pw_n]["E"], pws_d[pw_n]["tip_start"]
            F_tip = (make_tipping_pulse(len(E_b), ts, 200.0, 100, "box")
                     + make_tipping_pulse(len(E_b), ts, 150.0, 200, "box"))
            bf = simulate_coupled(E_b, np.zeros_like(E_b), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5)
            sf = simulate_coupled(E_b, F_tip, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5)
            bn = simulate_coupled(E_b, np.zeros_like(E_b), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5,
                                  fixed_T_for_irf=bf["T_K"], fixed_Cacc_for_irf=bf["S_sink_pgc"])
            sn = simulate_coupled(E_b, F_tip, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5,
                                  fixed_T_for_irf=bf["T_K"], fixed_Cacc_for_irf=bf["S_sink_pgc"])
            bt = simulate_coupled(E_b, np.zeros_like(E_b), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5,
                                  fixed_Cacc_for_irf=bf["S_sink_pgc"])
            st = simulate_coupled(E_b, F_tip, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5,
                                  fixed_Cacc_for_irf=bf["S_sink_pgc"])
            bc = simulate_coupled(E_b, np.zeros_like(E_b), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5,
                                  fixed_T_for_irf=bf["T_K"])
            sc = simulate_coupled(E_b, F_tip, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs_d, dt=0.5,
                                  fixed_T_for_irf=bf["T_K"])
            dec: dict[str, Any] = {}
            for tag, bb, ss in [("full", bf, sf), ("no_fb", bn, sn), ("T_fb_only", bt, st), ("Cacc_fb_only", bc, sc)]:
                dT_p = ss["T_K"][ts:] - bb["T_K"][ts:]
                im_d = int(np.argmax(dT_p[:2001]))
                dec[tag] = {
                    "dT_200_K": float(dT_p[200]),
                    "dT_349_K": float(dT_p[349]),
                    "dT_max_2000_K": float(dT_p[im_d]),
                    "t_max_2000_yr": int(im_d),
                }
            dec["peak_amp_full_over_nofb"] = float(dec["full"]["dT_max_2000_K"] / dec["no_fb"]["dT_max_2000_K"])
            out["compound_feedback_decomposition"][ek_d][pw_n] = dec

    # Kaufhold et al. (2025) CLIMBER-X ECS=5 land loss scales: 240 PgC (SSP1-2.6), 380 PgC (SSP2-4.5)
    pws5 = build_canonical_pathways(MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=5.0, dt=0.5, post_yr=2001)
    for tag, pw_name, pgc_loss in [("SSP126_scale_240PgC_on_2C", "2C", 240.0),
                                   ("SSP245_scale_380PgC_on_4C", "4C", 380.0)]:
        pw = pws5[pw_name]
        E_b, ts = pw["E"], pw["tip_start"]
        base = simulate_coupled(E_b, np.zeros_like(E_b), MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=5.0, dt=0.5)
        F_tip = make_tipping_pulse(len(E_b), ts, pgc_loss, 200, "box")
        sim = simulate_coupled(E_b, F_tip, MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=5.0, dt=0.5)
        dC_p = sim["CO2_ppm"][ts:] - base["CO2_ppm"][ts:]
        dT_p = sim["T_K"][ts:] - base["T_K"][ts:]
        t_m2k = int(np.argmax(dT_p[:2001]))
        out["kaufhold_2025_climberx_scale"][tag] = {
            "ECS": 5.0, "pathway": pw_name, "land_loss_pgc": pgc_loss,
            "dCO2_200_ppm": float(dC_p[200]),
            "dT_200_K": float(dT_p[200]),
            "dT_349_K": float(dT_p[349]),
            "dT_max_2000_K": float(dT_p[t_m2k]),
            "t_max_2000_yr": int(t_m2k),
            "is_interior_max_2000": bool(0 < t_m2k < 2000),
            "cap_hits_2000": int(sim["cap_hits"]),
        }

    # --- Exp 5: Additional CDR needed to restore baseline CO2 / T (ECS=3.0 and 5.0) ---
    for ecs in [3.0, 5.0]:
        pws = build_canonical_pathways(MILLAR_R0, MILLAR_RC, MILLAR_RT, ECS=ecs, dt=0.5, post_yr=350)
        e_key = f"ECS_{ecs:.1f}"
        out["extra_cdr_to_restore_2C_and_4C"][e_key] = {}
        for pw_name in ["2C", "4C", "4>2"]:
            pw = pws[pw_name]
            E_b, ts = pw["E"], pw["tip_start"]
            F_v200 = make_tipping_pulse(len(E_b), ts, 200.0, 100, "box")
            F_comp = F_v200 + make_tipping_pulse(len(E_b), ts, 150.0, 200, "box")
            out["extra_cdr_to_restore_2C_and_4C"][e_key][pw_name] = {
                "veg_200PgC_restore_at_200y": compute_extra_cdr(E_b, F_v200, ts, ts + 200, MILLAR_R0, MILLAR_RC, MILLAR_RT, ecs),
                "compound_350PgC_restore_at_200y": compute_extra_cdr(E_b, F_comp, ts, ts + 200, MILLAR_R0, MILLAR_RC, MILLAR_RT, ecs),
            }

    return out


def write_summary_csv(
    csv_path: Path, audit: dict[str, Any], land: dict[str, Any],
    amoc: dict[str, Any], calib: dict[str, Any], cf: dict[str, Any],
) -> None:
    fields = [
        "model", "amoc_piC_sv", "amoc_4C_frac_end", "amoc_4C_class",
        "damoc_frac_4C_minus_2C", "eta_2C_270", "eta_4C_270", "eta_ratio_4C_over_2C",
        "gwl4p0_dVeg_pgc", "gwl4p0_dSoil_pgc", "gwl4p0_cum_Fland_pgc",
        "gwl4p0_Fland_dCO2_ppm", "gwl4p0_Fland_dT_K",
        "oos_4C_ocn_suppression_270_pgc", "oos_4C_dCO2_ppm", "oos_4C_dT_CO2_K",
        "r4to2_minus_2C_dcLand_pgc", "r4to2_cum_Fland_pgc", "r4to2_CO2_rebound_ppm",
        "r4to2_dT_change_K", "budget_resid_4C_pgcyr",
    ]
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for m in MODELS:
            ai = amoc["models"][m]
            lb = land["branches"][m]
            hy = land["hysteresis_4to2_vs_2C"].get(m, {})
            la = cf["empirical_land_attribution"].get(m, {}).get("4C", {})
            oa = cf["empirical_amoc_4C_ocean_attribution"].get(m, {})
            b4 = audit["budgets"][m].get("4C", {})
            w.writerow({
                "model": m,
                "amoc_piC_sv": f"{ai['amoc_piC_sv']:.2f}" if math.isfinite(ai["amoc_piC_sv"]) else "",
                "amoc_4C_frac_end": f"{ai['4C']['amoc_frac_end']:.3f}" if "amoc_frac_end" in ai.get("4C", {}) else "",
                "amoc_4C_class": ai["amoc_4C_class"],
                "damoc_frac_4C_minus_2C": f"{ai['damoc_frac_4C_minus_2C']:.3f}" if "damoc_frac_4C_minus_2C" in ai else "",
                "eta_2C_270": f"{ai['2C']['eta_ocn_270_pgc_per_ppmyr']:.5f}",
                "eta_4C_270": f"{ai['4C']['eta_ocn_270_pgc_per_ppmyr']:.5f}",
                "eta_ratio_4C_over_2C": f"{ai['eta_ratio_4C_over_2C']:.3f}",
                "gwl4p0_dVeg_pgc": f"{lb['4C']['dVeg_raw_pgc']:.1f}" if math.isfinite(lb["4C"]["dVeg_raw_pgc"]) else "",
                "gwl4p0_dSoil_pgc": f"{lb['4C']['dSoil_raw_pgc']:.1f}" if math.isfinite(lb["4C"]["dSoil_raw_pgc"]) else "",
                "gwl4p0_cum_Fland_pgc": f"{lb['4C']['cum_Fland_pgc']:.1f}",
                "gwl4p0_Fland_dCO2_ppm": f"{la.get('dCO2_from_land_ppm', float('nan')):.2f}" if la else "",
                "gwl4p0_Fland_dT_K": f"{la.get('dT_from_land_K', float('nan')):.3f}" if la else "",
                "oos_4C_ocn_suppression_270_pgc": f"{oa.get('suppression_270_pgc', float('nan')):.1f}" if oa else "",
                "oos_4C_dCO2_ppm": f"{oa.get('dCO2_at_270_ppm', float('nan')):.2f}" if oa else "",
                "oos_4C_dT_CO2_K": f"{oa.get('dT_CO2_at_270_K', float('nan')):.3f}" if oa else "",
                "r4to2_minus_2C_dcLand_pgc": f"{hy['dcLand_4to2_minus_2C_pgc']:.1f}" if hy and math.isfinite(hy.get("dcLand_4to2_minus_2C_pgc", float("nan"))) else "",
                "r4to2_cum_Fland_pgc": f"{hy['Fland_during_4to2_pgc']:.1f}" if hy and math.isfinite(hy.get("Fland_during_4to2_pgc", float("nan"))) else "",
                "r4to2_CO2_rebound_ppm": f"{hy['CO2_rebound_4to2_ppm']:.1f}" if hy and math.isfinite(hy.get("CO2_rebound_4to2_ppm", float("nan"))) else "",
                "r4to2_dT_change_K": f"{hy['dT_change_4to2_K']:.2f}" if hy and math.isfinite(hy.get("dT_change_4to2_K", float("nan"))) else "",
                "budget_resid_4C_pgcyr": f"{b4.get('resid_nbp_pgcyr', float('nan')):.4f}" if math.isfinite(b4.get("resid_nbp_pgcyr", float("nan"))) else "",
            })


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuild-from-raw", action="store_true")
    ap.add_argument("--raw-root", type=str, default="tipmip_raw/01_postprocessed_data")
    args = ap.parse_args()

    out_dir = Path(__file__).resolve().parent
    data_gz = out_dir / "data" / "tipmip_extracted_ts.json.gz"
    ds = load_dataset(data_gz, Path(args.raw_root), args.rebuild_from_raw)
    print(f"[load] Loaded TIPMIP extracted data ({len(ds['models'])} ESMs, {data_gz.stat().st_size/1024:.1f} KB)")

    print("[1/6] Auditing piControl drifts & carbon budgets ...")
    audit = run_budget_and_pic_audit(ds)
    print("[2/6] Analyzing land carbon losses, abruptness, and 4->2 hysteresis ...")
    land = analyze_land_carbon(ds, audit)
    print("[3/6] Analyzing AMOC, ocean sink efficiency, and vertical stratification ...")
    amoc = analyze_amoc_ocean(ds, audit)
    print("[4/6] Computing exact seawater carbonate chemistry & Revelle factor ...")
    revelle = compute_revelle_table()
    print("[5/6] Calibrating state-dependent Joos/FaIR ocean-only IRF to TIPMIP ...")
    calib = calibrate_ocean_irf(ds, audit)
    mp = calib["median_ocean_only_params"]
    print(f"      median ocean-only IRF params: r0={mp['r0']:.2f} yr, ru={mp['ru']:.4f} yr/PgC, rT={mp['rT']:.3f} yr/K")
    print("[6/6] Running numerical verification & counterfactual tipping suite ...")
    verif = run_numerical_verification(MILLAR_R0, MILLAR_RC, MILLAR_RT)
    cf = run_counterfactual_suite(ds, audit, calib, amoc)

    bundle = {
        "metadata": {
            "problem_id": "PC-001252",
            "models": MODELS,
            "source_data": {
                "repo_url": "https://github.com/eikekoehn/TIPMIP_carbon_cycle",
                "commit": "18b82693cc622227256945ec11c6e76a0fa35cc8",
                "subdir": "01_postprocessed_data",
                "bundled_file": "data/tipmip_extracted_ts.json.gz",
            },
            "constants": {
                "PGC_PER_PPM": PGC_PER_PPM,
                "GTCO2_PER_PGC": GTCO2_PER_PGC,
                "JOOS_A": JOOS_A.tolist(),
                "JOOS_TAU": JOOS_TAU.tolist(),
                "JOOS_iIRF100_alpha1": iirf100_of_alpha(1.0),
                "MILLAR_R0": MILLAR_R0, "MILLAR_RC": MILLAR_RC, "MILLAR_RT": MILLAR_RT,
                "F_2X": F_2X_DEFAULT, "C_MIX": C_MIX_DEFAULT, "C_DEEP": C_DEEP_DEFAULT,
                "GAMMA": GAMMA_DEFAULT, "EPS": EPS_DEFAULT,
            },
            "amoc_thresholds": {"collapse": AMOC_COLLAPSE_THRESH, "moderate": AMOC_MODERATE_THRESH},
            "units_log": ds.get("units_log", {}),
        },
        "audit": audit,
        "land_carbon": land,
        "amoc_ocean": amoc,
        "revelle_carbonate": revelle,
        "ocean_irf_calibration": calib,
        "numerical_verification": verif,
        "counterfactual_suite": cf,
    }

    out_json = out_dir / "analysis_outputs.json"
    with out_json.open("w", encoding="utf-8") as fh:
        json.dump(json_sanitize(bundle), fh, indent=2)
    csv_path = out_dir / "summary_tables.csv"
    write_summary_csv(csv_path, audit, land, amoc, calib, cf)

    # Concise stdout summary for quick inspection
    print("\n=== VERIFICATION ===")
    print(f"  Joos iIRF100(alpha=1): {iirf100_of_alpha(1.0):.3f} yr")
    print(f"  Linear IRF max err: RK4={verif['linear_irf_max_err_rk4_ppm']:.2e} ppm, expm={verif['linear_irf_max_err_expm_ppm']:.2e} ppm")
    print(f"  2-layer EBM 2xCO2 T(200) exact={verif['ebm_2xCO2_T200_exact_K']:.6f} K, err={verif['ebm_2xCO2_T200_err_K']:.2e} K")
    print(f"  Nonlinear dt=0.5 L_inf err vs 0.0625: dCO2={verif['dt_convergence_vs_0p0625'][1]['co2_linf_err_ppm']:.2e} ppm, dT={verif['dt_convergence_vs_0p0625'][1]['T_linf_err_K']:.2e} K (order~{verif['observed_order_T_linf']:.2f})")
    print(f"  Mass cons err (dt=0.0625): {verif['ref_0p0625']['mass_cons_err_pgc']:.2e} PgC")

    print("\n=== AMOC vs OCEAN SINK EFFICIENCY RATIO (4C/2C, n=8) ===")
    for k in ["damoc_end_vs_eta_ratio", "damoc_mean_vs_eta_ratio", "amoc_4C_frac_vs_eta_ratio",
              "damoc_end_vs_eta_ln_ratio", "partial_damoc_mean_vs_eta_ctrl_co2ratio", "partial_damoc_mean_vs_eta_ctrl_dTdiff"]:
        print(f"  {k:42s}: {amoc['correlations'][k]}")

    print("\n=== DYNAMIC COMPETING NONLINEARITY (ECS=3.0, veg_100PgC_50y) ===")
    print(" ", cf["dynamic_competing_nonlinearity_ECS3"])
    print(f"  Revelle Psi_eq(900/450): {revelle['Psi_eq_900_over_450']:.3f}, AF_eq ratio: {revelle['AF_eq_ratio_900_over_450']:.3f}")

    print("\n=== OOS 2C->4C OCEAN SUPPRESSION (PgC, ppm, K) ===")
    for m, v in cf["empirical_amoc_4C_ocean_attribution"].items():
        print(f"  {m:16s} [{v['amoc_4C_class']:30s}]: sup270={v['suppression_270_pgc']:+6.1f} PgC ({v['suppression_270_pct']:+5.1f}%) | dCO2={v['dCO2_at_270_ppm']:+5.1f} ppm | dT_CO2={v['dT_CO2_at_270_K']:+.3f} K")

    print("\n=== EMPIRICAL LAND ATTRIBUTION (4C and 4>2) ===")
    sc = land["summary_counts"]
    print(f"  Net land sources: 4C={sc['gwl4p0_net_sources_raw']}/{sc['gwl4p0_total']} raw ({sc['gwl4p0_net_sources_dc']}/{sc['gwl4p0_total']} dc); "
          f"4>2={sc['r4to2_net_sources_raw']}/{sc['r4to2_total']} raw ({sc['r4to2_net_sources_dc']}/{sc['r4to2_total']} dc; {sc['r4to2_with_co2mass']}/{sc['r4to2_total']} with co2mass)")
    for m, v in cf["empirical_land_attribution"].items():
        s4 = v.get("4C", {})
        s42 = v.get("4>2", {})
        fl42 = land["branches"][m].get("4>2", {}).get("cum_Fland_pgc", float("nan"))
        s42_str = (f"dCO2={s42['dCO2_from_land_ppm']:+5.1f}ppm dT={s42['dT_from_land_K']:+.3f}K"
                   if "dCO2_from_land_ppm" in s42 else "NA (no co2mass)")
        print(f"  {m:16s}: 4C F_L={s4.get('cum_Fland_branch_pgc',0):+6.1f} -> dCO2={s4.get('dCO2_from_land_ppm',0):+5.1f}ppm dT={s4.get('dT_from_land_K',0):+.3f}K | 4>2 F_L={fl42:+6.1f} -> {s42_str}")

    print("\n=== COMPOUND 350 PgC WARMING (year-349 vs 0-2000 yr max) ===")
    for row in cf["feedback_amplification_table"]:
        flag = "interior" if row["is_interior_max_2000"] else "rising@2000"
        cap_s = f", cap@yr{row['first_cap_hit_yr']}" if row["first_cap_hit_yr"] is not None else ""
        print(f"  ECS={row['ECS']:.0f} {row['pathway']:3s}: dT200={row['dT_200_K']:.3f} K | dT349={row['dT_349_K']:.3f} K (max349={row['dT_max_349_K']:.3f}@yr{row['t_max_349_yr']}) | max2k={row['dT_max_2000_K']:.3f} K @ yr {row['t_max_2000_yr']} ({flag}{cap_s})")

    print(f"\n[done] Wrote {out_json} ({out_json.stat().st_size/1024:.1f} KB) and {csv_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
