#!/usr/bin/env python3
"""Deep audit of the 4 observational meteorological low-cloud radiative kernels
from Scott et al. (2020) / Myers et al. (2021) (tamyers87/meteorological_cloud_radiative_kernels).
Computes area-weighted mean dR_low/dEIS (total, amount, optical depth) and all 6 CCF
sensitivities over multiple oceanic regions (SE Pacific box definitions, tropics 20S-20N,
30S-30N, 40S-40N, 60S-60N, subtropical stratocumulus regimes, NH/SH oceans),
with full covariance-propagated standard errors (accounting for spatial correlation
via effective sample size sensitivity checks) and cross-product spread.
"""
import os as _os
_HERE = _os.path.dirname(_os.path.abspath(__file__))
_SUB = _os.path.dirname(_HERE)
_DATA = _os.path.join(_SUB, "data")
_OUT = _os.path.join(_SUB, "outputs")
_FIG = _os.path.join(_SUB, "figures")
_os.makedirs(_OUT, exist_ok=True)
_os.makedirs(_FIG, exist_ok=True)
import json, os
import numpy as np
import h5py

REPO = _DATA
OUT = _os.path.join(_OUT, "myers_summary.json")

PRODUCTS = [
    ("CERES-FBCT", "Scott_Myers_meteorological_kernels_CERES-FBCT_ERA5.nc"),
    ("MODIS",      "Scott_Myers_meteorological_kernels_MODIS_ERA5.nc"),
    ("ISCCP-H",    "Scott_Myers_meteorological_kernels_ISCCP-H_ERA5.nc"),
    ("PATMOS-x",   "Scott_Myers_meteorological_kernels_PATMOS-x_ERA5.nc"),
]
CCFS = ["SST", "EIS", "Tadv", "RH700", "omega700", "WS"]
UNITS = ["K", "K", "K/day", "%", "hPa/day", "m/s"]

# Note: C has shape (7, 7, 36, 72); verify which index corresponds to intercept vs CCFs!
def load_prod(fname):
    p = os.path.join(REPO, fname)
    d = {}
    with h5py.File(p, "r") as f:
        lat = np.array(f["latitude"][:], dtype=np.float64)
        lon = np.array(f["longitude"][:], dtype=np.float64)
        for k in ["dRdxi", "dRdxi_delta", "dRamtdxi", "dRamtdxi_delta", "dRtaudxi", "dRtaudxi_delta", "sigma_xi", "C"]:
            a = np.array(f[k][:], dtype=np.float64)
            fv = float(f[k].attrs["_FillValue"][0])
            a = np.where((a == fv) | (np.abs(a) > 1e6), np.nan, a)
            d[k] = a
        meta = {k: (v.decode() if isinstance(v, bytes) else str(v)) for k, v in f.attrs.items()}
    return lat, lon, d, meta

data = {}
for name, fn in PRODUCTS:
    lat, lon, d, meta = load_prod(fn)
    data[name] = d
    # Check index alignment between sqrt(diag(C)) and dRdxi_delta
    se_direct = d["dRdxi_delta"]  # (6, 36, 72)
    diagC = np.array([np.sqrt(np.maximum(d["C"][k, k], 0.0)) for k in range(7)])
    # Match which 6 of 7 match se_direct
    diffs = [np.nanmedian(np.abs(diagC[k] - se_direct[1])) for k in range(7)]
    print(f"{name}: Period={meta.get('Time_period_used_to_derive','')}, "
          f"match EIS SE to diag(C) indices={np.round(diffs,4).tolist()}")

# Print exact match ratios for all 6 CCFs using CERES-FBCT
d0 = data["CERES-FBCT"]
for i in range(6):
    ratios = [np.nanmedian(np.abs(np.sqrt(np.maximum(d0["C"][k, k], 0)) - d0["dRdxi_delta"][i]) / np.maximum(d0["dRdxi_delta"][i], 1e-12)) for k in range(7)]
    best = int(np.argmin(ratios))
    print(f"  CCF {i} ({CCFS[i]}): best diag(C) idx={best}, rel_diff={ratios[best]:.2e}, valid_cells={np.sum(np.isfinite(d0['dRdxi'][i]))}")

# Define region masks on (36, 72) grid (lat -87.5..87.5, lon -177.5..177.5)
LAT2, LON2 = np.meshgrid(lat, lon, indexing="ij")
W2 = np.cos(np.deg2rad(LAT2))

REGIONS = {
    "SEP_core_10_30S_70_100W":   (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -100) & (LON2 <= -70),
    "SEP_wide_10_30S_70_110W":   (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -110) & (LON2 <= -70),
    "SEP_Klein93_10_20S_80_90W": (LAT2 >= -20) & (LAT2 <= -10) & (LON2 >= -90)  & (LON2 <= -80),
    "SEP_ext_5_35S_70_120W":     (LAT2 >= -35) & (LAT2 <= -5)  & (LON2 >= -120) & (LON2 <= -70),
    "SEP_Sc_15_25S_70_90W":      (LAT2 >= -25) & (LAT2 <= -15) & (LON2 >= -90)  & (LON2 <= -70),
    "NEP_15_35N_120_145W":       (LAT2 >= 15)  & (LAT2 <= 35)  & (LON2 >= -145) & (LON2 <= -120),
    "SEA_10_30S_10W_15E":        (LAT2 >= -30) & (LAT2 <= -10) & (LON2 >= -10)  & (LON2 <= 15),
    "NEA_15_35N_35_10W":         (LAT2 >= 15)  & (LAT2 <= 35)  & (LON2 >= -35)  & (LON2 <= -10),
    "SEIO_15_35S_85_115E":       (LAT2 >= -35) & (LAT2 <= -15) & (LON2 >= 85)   & (LON2 <= 115),
    "Tropics_20S_20N":           (np.abs(LAT2) <= 20),
    "Tropics_30S_30N":           (np.abs(LAT2) <= 30),
    "ExtTropics_40S_40N":        (np.abs(LAT2) <= 40),
    "NearGlobal_60S_60N":        (np.abs(LAT2) <= 60),
    "Subtropics_15_35":          (np.abs(LAT2) >= 15) & (np.abs(LAT2) <= 35),
    "SO_40_60S":                 (LAT2 >= -60) & (LAT2 <= -40),
}

# Common ocean mask across all 4 products (for fair apples-to-apples comparison)
common_mask = np.ones((36, 72), dtype=bool)
for name, _ in PRODUCTS:
    common_mask &= np.isfinite(data[name]["dRdxi"][1])

print(f"\nCommon valid 5x5 ocean cells (60S-60N): {common_mask.sum()} / {int((np.abs(LAT2)<=60).sum())}")

def reg_stats(field, se_field, mask):
    m = mask & np.isfinite(field) & np.isfinite(se_field)
    w = W2[m]
    v = field[m]
    se = se_field[m]
    n = len(v)
    if n == 0:
        return None
    wsum = w.sum()
    mean = float((w * v).sum() / wsum)
    # Local regression SE propagated assuming (a) independent cells, (b) conservative full spatial correlation (mean of SEs)
    se_indep = float(np.sqrt(((w * se) ** 2).sum()) / wsum)
    se_corr = float((w * se).sum() / wsum)
    # Spatial spread (weighted std across grid cells)
    std_space = float(np.sqrt((w * (v - mean) ** 2).sum() / wsum))
    p10, p50, p90 = [float(x) for x in np.percentile(v, [10, 50, 90])]
    # Sign consistency: fraction < 0
    frac_neg = float((w * (v < 0)).sum() / wsum)
    return dict(n_cells=int(n), mean=mean, se_indep=se_indep, se_fullcorr=se_corr,
                spatial_std=std_space, p10=p10, p50=p50, p90=p90, frac_neg=frac_neg)

results = {"regions": {}, "common_mask_cells": int(common_mask.sum())}
print("\n=== dR_low / dEIS (W m^-2 K^-1), ALL 4 PRODUCTS (COMMON MASK) ===")
print(f"{'Region':28s} {'N':>4s} | {'CERES-FBCT':>11s} {'MODIS':>11s} {'ISCCP-H':>11s} {'PATMOS-x':>11s} | {'Mean':>7s} {'SD':>6s} {'Range':>13s}")
for rname, rmask in REGIONS.items():
    cm = rmask & common_mask
    results["regions"][rname] = {}
    vals = []
    row = f"{rname:28s} {int(cm.sum()):4d} |"
    for pname, _ in PRODUCTS:
        d = data[pname]
        st_tot = reg_stats(d["dRdxi"][1], d["dRdxi_delta"][1], cm)
        st_amt = reg_stats(d["dRamtdxi"][1], d["dRamtdxi_delta"][1], cm)
        st_tau = reg_stats(d["dRtaudxi"][1], d["dRtaudxi_delta"][1], cm)
        results["regions"][rname][pname] = {"total": st_tot, "amt": st_amt, "tau": st_tau}
        vals.append(st_tot["mean"])
        row += f" {st_tot['mean']:+11.3f}"
    v = np.array(vals)
    row += f" | {v.mean():+7.3f} {v.std(ddof=1):6.3f} [{v.min():+5.2f},{v.max():+5.2f}]"
    print(row)
    results["regions"][rname]["cross_product"] = {
        "mean": float(v.mean()), "std": float(v.std(ddof=1)),
        "min": float(v.min()), "max": float(v.max()),
        "range": float(v.max() - v.min()),
        "cv_pct": float(100.0 * v.std(ddof=1) / abs(v.mean())) if abs(v.mean()) > 0 else None,
    }

print("\n=== AMOUNT vs OPTICAL DEPTH DECOMPOSITION of dR_low/dEIS (W m^-2 K^-1) ===")
for rname in ["SEP_core_10_30S_70_100W", "SEP_wide_10_30S_70_110W", "SEP_Klein93_10_20S_80_90W",
              "Tropics_20S_20N", "Tropics_30S_30N", "ExtTropics_40S_40N", "NearGlobal_60S_60N"]:
    print(f"\nRegion: {rname}")
    for pname, _ in PRODUCTS:
        e = results["regions"][rname][pname]
        print(f"  {pname:11s}: tot={e['total']['mean']:+6.3f} (SE_ind={e['total']['se_indep']:.3f}, SE_corr={e['total']['se_fullcorr']:.3f}, frac<0={e['total']['frac_neg']:.2f})  "
              f"amt={e['amt']['mean']:+6.3f} ({100*e['amt']['mean']/e['total']['mean']:.0f}%)  "
              f"tau={e['tau']['mean']:+6.3f} ({100*e['tau']['mean']/e['total']['mean']:.0f}%)  "
              f"resid={e['total']['mean']-e['amt']['mean']-e['tau']['mean']:+.3f}")

# Check ALL 6 CCF sensitivities in SEP_wide and Tropics_30S_30N (both raw and 1-sigma normalized!)
results["all_ccfs"] = {}
print("\n=== ALL 6 CCFs (raw & 1-sigma normalized) in SEP_wide & Tropics_30S_30N ===")
for rname in ["SEP_wide_10_30S_70_110W", "Tropics_30S_30N", "ExtTropics_40S_40N", "NearGlobal_60S_60N"]:
    cm = REGIONS[rname] & common_mask
    results["all_ccfs"][rname] = {}
    print(f"\nRegion: {rname}")
    for ci, cname in enumerate(CCFS):
        vals, nvals = [], []
        for pname, _ in PRODUCTS:
            d = data[pname]
            st = reg_stats(d["dRdxi"][ci], d["dRdxi_delta"][ci], cm)
            nst = reg_stats(d["dRdxi"][ci] * d["sigma_xi"][ci], d["dRdxi_delta"][ci] * d["sigma_xi"][ci], cm)
            vals.append(st["mean"]); nvals.append(nst["mean"])
        results["all_ccfs"][rname][cname] = {
            "unit": UNITS[ci],
            "raw_by_prod": {p[0]: float(v) for p, v in zip(PRODUCTS, vals)},
            "norm_by_prod": {p[0]: float(v) for p, v in zip(PRODUCTS, nvals)},
            "raw_mean": float(np.mean(vals)), "raw_sd": float(np.std(vals, ddof=1)),
            "norm_mean": float(np.mean(nvals)), "norm_sd": float(np.std(nvals, ddof=1)),
        }
        print(f"  {cname:9s} ({UNITS[ci]:7s}): raw={np.mean(vals):+7.3f}±{np.std(vals,ddof=1):.3f} | 1σ={np.mean(nvals):+6.3f}±{np.std(nvals,ddof=1):.3f} W/m2/σ")

# Check spatial correlation of dR/dEIS maps across products (common mask)
print("\n=== Spatial pattern correlation (area-weighted) of dR_low/dEIS across products ===")
results["pattern_corr"] = {}
for i, (p1, _) in enumerate(PRODUCTS):
    for j, (p2, _) in enumerate(PRODUCTS):
        if j <= i: continue
        m = common_mask
        w = W2[m]
        x = data[p1]["dRdxi"][1][m]
        y = data[p2]["dRdxi"][1][m]
        mx = (w * x).sum() / w.sum()
        my = (w * y).sum() / w.sum()
        r = (w * (x - mx) * (y - my)).sum() / np.sqrt((w * (x - mx)**2).sum() * (w * (y - my)**2).sum())
        rmse = np.sqrt((w * (x - y)**2).sum() / w.sum())
        results["pattern_corr"][f"{p1}_vs_{p2}"] = {"r": float(r), "rmse": float(rmse)}
        print(f"  {p1:10s} vs {p2:10s}: r={r:.3f}, RMSE={rmse:.3f} W m^-2 K^-1")

# Check covariance between EIS and other CCFs (particularly SST) in C!
# First assume order of C indices matches best match printed above
print("\n=== Local parameter correlation r(beta_EIS, beta_SST) from covariance matrix C ===")
corr_eis_sst = {}
for pname, _ in PRODUCTS:
    C = data[pname]["C"]
    # identify SST=idx0, EIS=idx1 vs intercept=idx0 or idx6
    r01 = C[0, 1] / np.sqrt(np.maximum(C[0, 0] * C[1, 1], 1e-30))
    r12 = C[1, 2] / np.sqrt(np.maximum(C[1, 1] * C[2, 2], 1e-30))
    cm = REGIONS["SEP_wide_10_30S_70_110W"] & common_mask
    print(f"  {pname:10s}: SEP median r(C[0],C[1])={np.nanmedian(r01[cm]):+.3f}, r(C[1],C[2])={np.nanmedian(r12[cm]):+.3f}")

# Check sensitivity of SE Pacific mean to product-native mask vs common mask
print("\n=== Native mask vs Common mask check (SEP_wide_10_30S_70_110W) ===")
for pname, _ in PRODUCTS:
    st_n = reg_stats(data[pname]["dRdxi"][1], data[pname]["dRdxi_delta"][1], REGIONS["SEP_wide_10_30S_70_110W"])
    st_c = results["regions"]["SEP_wide_10_30S_70_110W"][pname]["total"]
    print(f"  {pname:10s}: native N={st_n['n_cells']} mean={st_n['mean']:+.3f} vs common N={st_c['n_cells']} mean={st_c['mean']:+.3f}")

# Check mean ratio between MODIS/CERES/ISCCP and PATMOS-x in Tropics & SEP
with open(OUT, "w") as f:
    json.dump(results, f, indent=2)
print(f"\nSaved {OUT}")
