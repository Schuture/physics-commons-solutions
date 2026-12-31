#!/usr/bin/env python3
"""
Module 1: Multi-model global lower-mantle broad-plume tomography extraction
and synthetic resolution/damping invariance test.

Uses 3 global S-wave tomography models (NetCDF-3 classic format):
  - SEMUCB-WM1 (French & Romanowicz 2014, 2015) — full-waveform SEM hybrid (primary)
  - SEISGLOB2 (Durand et al. 2017) — normal modes + surface/body waves
  - S40RTS (Ritsema et al. 2011) — travel times + surface waves + normal modes

Key design choices to prevent bias and double-counting:
  1. Remove global area-weighted spherical mean at each depth.
  2. Segment connected slow regions on the sphere (periodic lon, pole-aware BFS)
     at multiple thresholds: absolute (-0.3%, -0.5%, -0.7%, -1.0%) and
     relative to depth-slice RMS (-0.75σ, -1.0σ, -1.5σ, -2.0σ).
  3. Associate each connected component (never summing overlapping circles!)
     with Hoggard et al. (2020) Table 2 magmatic (48) and amagmatic (5 African)
     hotspots, as well as the French & Romanowicz (2015) deep-rooted hotspot subset.
  4. Report both area A, equivalent radius R_eq = sqrt(A/pi), peak/mean dlnVs,
     the linear integral I = int_A (-dlnVs) dA [m^2], and the quadratic integral
     I2 = int_A (-dlnVs)^2 dA [m^2] (plus effective number of plumes and
     merger statistics).
  5. Run synthetic spherical-harmonic filtering + damping tests verifying
     conservation of I and Poiseuille flux scaling invariance Q_H ~ I^2 / eta_eff.
"""

import argparse
import hashlib
import json
import os
from collections import deque

import numpy as np
from scipy.io import netcdf_file
from scipy.special import sph_harm_y

BASE_DIR = os.path.dirname(os.path.abspath(__file__))


EARTH_RADIUS_M = 6371.0e3

# Coordinates (lat, lon) of Hoggard et al. (2020) Table 2 swells (48 magmatic + 5 amagmatic African)
# Standard geographic locations of hotspot centers (deg N, deg E in [-180, 180]).
# Subset tag 'fr15' marks major deep-rooted / clearly or somewhat resolved hotspots discussed by
# French & Romanowicz (2015, Nature 525:95-99; verified list from Nature/PubMed abstract & Steinberger 2025/open literature).
# Note: Association uses connected-component Voronoi deduplication, so nearby Pacific/African hotspots
# falling in the same broad conduit are counted ONLY ONCE in the regional integral.
HOTSPOTS = {
    # 48 magmatic swells in Hoggard et al. (2020) Table 2
    "Afar":            ( 11.5,   41.5, "mag", 3.29, True),
    "Ascension":       ( -7.9,  -14.4, "mag", 0.36, False),
    "Azores":          ( 38.7,  -28.0, "mag", 0.85, False),
    "Baja":            ( 27.0, -113.0, "mag", 0.00, False),
    "Balleny":         (-67.6,  164.8, "mag", 2.22, False),
    "Bermuda":         ( 32.3,  -64.8, "mag", 0.34, False),
    "Bouvet":          (-54.4,    3.4, "mag", 0.37, False),
    "Bowie":           ( 53.3, -135.6, "mag", 0.51, False),
    "Cameroon":        (  4.2,    9.2, "mag", 1.09, True),
    "Canary":          ( 28.0,  -17.0, "mag", 0.93, True),
    "CapeVerde":       ( 15.0,  -24.0, "mag", 2.36, True),
    "Caroline":        (  5.0,  163.0, "mag", 0.99, True),
    "Cobb":            ( 46.0, -130.0, "mag", 0.51, False),
    "Comores":         (-11.7,   43.3, "mag", 1.04, True),
    "Crozet":          (-46.4,   51.8, "mag", 1.16, True),
    "Discovery":       (-42.0,    0.0, "mag", 0.43, False),
    "Easter":          (-27.1, -109.4, "mag", 0.06, True),
    "EastAustralia":   (-37.0,  144.0, "mag", 0.00, False),
    "Eifel":           ( 50.2,    6.8, "mag", 0.05, False),
    "Fernando":        ( -3.8,  -32.4, "mag", 0.65, False),
    "Galapagos":       ( -0.4,  -91.6, "mag", 1.88, True),
    "GreatMeteor":     ( 30.0,  -28.5, "mag", 0.85, False),
    "Hawaii":          ( 19.4, -155.3, "mag", 2.78, True),
    "Hoggar":          ( 23.0,    6.0, "mag", 0.23, False),
    "Iceland":         ( 64.1,  -17.5, "mag", 4.07, True),
    "JuanFernandez":   (-33.6,  -78.8, "mag", 1.15, False),
    "Kerguelen":       (-49.3,   69.5, "mag", 1.12, True),
    "LordHowe":        (-31.5,  159.1, "mag", 0.00, False),
    "Louisville":      (-53.6, -140.6, "mag", 0.19, True),
    "Macdonald":       (-29.0, -140.3, "mag", 0.63, True),
    "MarieByrd":       (-76.0, -125.0, "mag", 1.19, False),
    "Marion":          (-46.9,   37.8, "mag", 1.16, True),
    "Marquesas":       ( -9.8, -139.0, "mag", 0.88, True),
    "Meteor":          (-52.0,    1.0, "mag", 0.37, False),
    "Pitcairn":        (-25.1, -130.1, "mag", 0.29, True),
    "Raton":           ( 36.8, -104.0, "mag", 1.21, False),
    "Reunion":         (-21.1,   55.5, "mag", 2.02, True),
    "Samoa":           (-14.2, -169.5, "mag", 2.23, True),
    "SanFelix":        (-26.3,  -80.1, "mag", 1.15, False),
    "Socorro":         ( 18.8, -110.9, "mag", 0.37, False),
    "StHelena":        (-16.0,   -5.7, "mag", 0.36, True),
    "StPaul":          (-38.7,   77.5, "mag", 0.00, False),
    "Tahiti":          (-17.5, -149.5, "mag", 1.49, True),
    "Tasmantid":       (-40.0,  156.0, "mag", 0.00, False),
    "Tibesti":         ( 21.0,   17.0, "mag", 0.19, False),
    "Trindade":        (-20.5,  -29.3, "mag", 1.52, False),
    "Tristan":         (-37.1,  -12.3, "mag", 0.43, True),
    "Yellowstone":     ( 44.5, -110.5, "mag", 1.21, False),
    # 5 amagmatic African domes in Hoggard et al. (2020) Table 2
    "Angola":          (-12.5,   15.0, "amag", 1.58, False),
    "Atlas":           ( 32.0,   -5.0, "amag", 0.75, False),
    "FoutaDjallon":    ( 11.0,  -12.0, "amag", 1.00, False),
    "Namibia":         (-22.0,   16.0, "amag", 1.00, False),
    "SouthAfrica":     (-29.0,   25.0, "amag", 1.83, False),
}


def sha256_file(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def load_tomo(path):
    with netcdf_file(path, "r", mmap=False) as f:
        dep = np.asarray(f.variables["depth"].data, dtype=np.float64).copy()
        lat = np.asarray(f.variables["latitude"].data, dtype=np.float64).copy()
        lon = np.asarray(f.variables["longitude"].data, dtype=np.float64).copy()
        v = np.asarray(f.variables["v"].data, dtype=np.float64).copy()
    # Deduplicate periodic endpoint longitude (e.g. -180 and +180 both present in SEMUCB-WM1)
    if len(lon) > 1 and np.isclose((lon[-1] - lon[0]) % 360.0, 0.0):
        lon = lon[:-1]
        v = v[:, :, :-1]
    # Normalize lon to [-180, 180)
    lon = ((lon + 180.0) % 360.0) - 180.0
    order = np.argsort(lon)
    lon = lon[order]
    v = v[:, :, order]
    # Remove poles if latitude hits +-90 for uniform cell-area weighting (or handle via exact sin bounds)
    if lat[0] > lat[-1]:
        lat = lat[::-1]
        v = v[:, ::-1, :]
    return dep, lat, lon, v


def cell_areas_at_radius(lat, lon, r_m):
    """Exact spherical patch area (m^2) at radius r_m for each (lat, lon) grid cell."""
    nlat = len(lat)
    nlon = len(lon)
    dlon = np.deg2rad(360.0 / nlon)
    # Construct latitude bin edges clipped to [-90, 90]
    edges = np.empty(nlat + 1)
    edges[1:-1] = 0.5 * (lat[:-1] + lat[1:])
    edges[0] = max(-90.0, lat[0] - 0.5 * (lat[1] - lat[0]))
    edges[-1] = min(90.0, lat[-1] + 0.5 * (lat[-1] - lat[-2]))
    dsin = np.sin(np.deg2rad(edges[1:])) - np.sin(np.deg2rad(edges[:-1]))
    area_row = (r_m ** 2) * dlon * dsin
    return np.broadcast_to(area_row[:, None], (nlat, nlon)).copy()


def downsample_grid(lat, lon, sl, step=2):
    """Optional stride downsampling for grid-resolution convergence check."""
    if step == 1:
        return lat, lon, sl
    return lat[::step], lon[::step], sl[::step, ::step]


def spherical_components(mask):
    """4-connected components on a periodic-longitude lat-lon grid with pole-row collapse."""
    nlat, nlon = mask.shape
    labels = np.zeros((nlat, nlon), dtype=np.int32)
    cur = 0
    for i in range(nlat):
        for j in range(nlon):
            if mask[i, j] and labels[i, j] == 0:
                cur += 1
                q = deque([(i, j)])
                labels[i, j] = cur
                while q:
                    r, c = q.popleft()
                    # East / West (periodic)
                    for nc in ((c - 1) % nlon, (c + 1) % nlon):
                        if mask[r, nc] and labels[r, nc] == 0:
                            labels[r, nc] = cur
                            q.append((r, nc))
                    # North / South
                    if r > 0 and mask[r - 1, c] and labels[r - 1, c] == 0:
                        labels[r - 1, c] = cur
                        q.append((r - 1, c))
                    if r < nlat - 1 and mask[r + 1, c] and labels[r + 1, c] == 0:
                        labels[r + 1, c] = cur
                        q.append((r + 1, c))
                    # Pole crossing if at r==0 or r==nlat-1
                    if r == 0:
                        oc = (c + nlon // 2) % nlon
                        if mask[0, oc] and labels[0, oc] == 0:
                            labels[0, oc] = cur
                            q.append((0, oc))
                    if r == nlat - 1:
                        oc = (c + nlon // 2) % nlon
                        if mask[nlat - 1, oc] and labels[nlat - 1, oc] == 0:
                            labels[nlat - 1, oc] = cur
                            q.append((nlat - 1, oc))
    return labels, cur


def unit_vecs(lat_deg, lon_deg):
    la = np.deg2rad(lat_deg)
    lo = np.deg2rad(lon_deg)
    return np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)


def analyze_slice(depth_km, lat, lon, raw_sl, thresh_pct, assoc_deg=8.0):
    """Analyze a single depth slice at threshold thresh_pct (negative, in %)."""
    r_m = EARTH_RADIUS_M - depth_km * 1e3
    area = cell_areas_at_radius(lat, lon, r_m)
    tot_area = area.sum()
    mean_v = float(np.sum(raw_sl * area) / tot_area)
    sl = raw_sl - mean_v  # zero-mean anomaly in %
    rms_pct = float(np.sqrt(np.sum((sl ** 2) * area) / tot_area))
    neg_all = np.maximum(-sl, 0.0) / 100.0  # fractional positive deficit for all slow cells
    I_all_neg = float(np.sum(neg_all * area))
    I2_all_neg = float(np.sum((neg_all ** 2) * area))
    frac_area_slow_all = float(np.sum(area[sl < 0]) / tot_area)

    mask = sl <= thresh_pct
    labels, ncomp = spherical_components(mask)

    # Precompute grid unit vectors for hotspot association (angular distance <= assoc_deg)
    gx, gy, gz = unit_vecs(lat[:, None], lon[None, :])
    gz = np.broadcast_to(gz, (len(lat), len(lon)))
    comp_ids_mag = set()
    comp_ids_all_hs = set()
    comp_ids_fr15 = set()
    hotspot_hits = {}
    if ncomp > 0:
        for hname, (hlat, hlon, htype, hqb, hfr) in HOTSPOTS.items():
            hx, hy, hz = unit_vecs(hlat, hlon)
            cosang = gx * hx + gy * hy + gz * hz
            near = cosang >= np.cos(np.deg2rad(assoc_deg))
            hit_lbls = np.unique(labels[near])
            hit_lbls = hit_lbls[hit_lbls > 0]
            if len(hit_lbls) > 0:
                # Pick label with most negative dlnVs within assoc_deg
                best_lbl = None
                best_val = 0.0
                for lbl in hit_lbls:
                    m = near & (labels == lbl)
                    vmin = float(sl[m].min())
                    if vmin < best_val:
                        best_val = vmin
                        best_lbl = int(lbl)
                hotspot_hits[hname] = best_lbl
                comp_ids_all_hs.add(best_lbl)
                if htype == "mag":
                    comp_ids_mag.add(best_lbl)
                if hfr:
                    comp_ids_fr15.add(best_lbl)

    comps = []
    for lbl in range(1, ncomp + 1):
        m = labels == lbl
        A = float(area[m].sum())
        if A <= 0:
            continue
        vals_frac = (-sl[m]) / 100.0
        I1 = float(np.sum(vals_frac * area[m]))
        I2 = float(np.sum((vals_frac ** 2) * area[m]))
        R_eq_km = float(np.sqrt(A / np.pi) / 1e3)
        # Weight centroid by deficit
        wx = float(np.sum(gx[m] * vals_frac * area[m]) / max(I1, 1e-30))
        wy = float(np.sum(gy[m] * vals_frac * area[m]) / max(I1, 1e-30))
        wz = float(np.sum(gz[m] * vals_frac * area[m]) / max(I1, 1e-30))
        norm = np.sqrt(wx * wx + wy * wy + wz * wz) + 1e-30
        clat = float(np.rad2deg(np.arcsin(np.clip(wz / norm, -1, 1))))
        clon = float(np.rad2deg(np.arctan2(wy, wx)))
        comps.append({
            "lbl": lbl,
            "area_km2": A / 1e6,
            "R_eq_km": R_eq_km,
            "I_m2": I1,
            "I2_m2": I2,
            "I_sq_m4": I1 ** 2,
            "mean_dvs_pct": float(-100.0 * I1 / A),
            "min_dvs_pct": float(sl[m].min()),
            "clat": clat,
            "clon": clon,
            "is_mag": lbl in comp_ids_mag,
            "is_hs": lbl in comp_ids_all_hs,
            "is_fr15": lbl in comp_ids_fr15,
            "hotspots": sorted([k for k, v in hotspot_hits.items() if v == lbl]),
        })

    def agg(sub):
        if not sub:
            return {"n_comp": 0, "area_frac": 0.0, "I_m2": 0.0, "I2_m2": 0.0,
                    "sum_I_sq_m4": 0.0, "R_eq_median_km": 0.0, "R_eq_max_km": 0.0,
                    "mean_dvs_pct": 0.0, "min_dvs_pct": 0.0}
        As = np.array([c["area_km2"] * 1e6 for c in sub])
        Is = np.array([c["I_m2"] for c in sub])
        I2s = np.array([c["I2_m2"] for c in sub])
        Rs = np.array([c["R_eq_km"] for c in sub])
        return {
            "n_comp": len(sub),
            "area_frac": float(As.sum() / tot_area),
            "I_m2": float(Is.sum()),
            "I2_m2": float(I2s.sum()),
            "sum_I_sq_m4": float(np.sum(Is ** 2)),  # Key Poiseuille scaling invariant!
            "R_eq_median_km": float(np.median(Rs)),
            "R_eq_max_km": float(Rs.max()),
            "mean_dvs_pct": float(-100.0 * Is.sum() / As.sum()),
            "min_dvs_pct": float(min(c["min_dvs_pct"] for c in sub)),
        }

    # Filter out tiny grid-noise speckles (< 100 km eq. radius) for component counts only
    mag_c = [c for c in comps if c["is_mag"]]
    hs_c = [c for c in comps if c["is_hs"]]
    fr_c = [c for c in comps if c["is_fr15"]]
    # Broad conduits: components with R_eq <= 1200 km (separate isolated conduits from merged LLSVP sheets!)
    broad_c = [c for c in comps if 100.0 <= c["R_eq_km"] <= 1200.0]

    return {
        "depth_km": float(depth_km),
        "r_m": float(r_m),
        "mean_removed_pct": mean_v,
        "rms_pct": rms_pct,
        "thresh_pct": float(thresh_pct),
        "frac_area_slow_all": frac_area_slow_all,
        "I_all_neg_m2": I_all_neg,
        "I2_all_neg_m2": I2_all_neg,
        "n_hotspots_matched_mag": sum(1 for k, v in hotspot_hits.items() if HOTSPOTS[k][2] == "mag"),
        "n_hotspots_matched_all": len(hotspot_hits),
        "n_hotspots_matched_fr15": sum(1 for k, v in hotspot_hits.items() if HOTSPOTS[k][4]),
        "all_comp": agg(comps),
        "mag_comp": agg(mag_c),
        "hs_comp": agg(hs_c),
        "fr15_comp": agg(fr_c),
        "broad_only_comp": agg(broad_c),
        "largest_comps": sorted(comps, key=lambda c: -c["I_m2"])[:12],
    }


def synthetic_filtering_test():
    """
    Test conservation of I = int (-dlnVs) dA and bias of naive R_app vs Poiseuille I^2
    under spherical-harmonic truncation (L_max = 12, 20, 32, 40) and damping f_damp.
    Uses a single Gaussian plume at the equator (phi=0, lat=0) where we compute exact
    Legendre-polynomial low-pass filtering (fast, exact, 1D axisymmetric!).
    """
    from numpy.polynomial.legendre import legval, leggauss
    # Axisymmetric Gaussian plume centered at theta = 0 (North Pole), r = R_earth - 1800 km
    r_m = EARTH_RADIUS_M - 1800e3
    mu, w_gl = leggauss(360)  # cos(theta) quadrature nodes
    theta = np.arccos(mu)
    s_m = r_m * theta  # arc distance from plume center

    results = []
    for R_true_km in [100.0, 150.0, 200.0, 300.0, 400.0]:
        R_true = R_true_km * 1e3
        amp_true = 0.03  # -3% peak dlnVs
        f_true = amp_true * np.exp(-(s_m / R_true) ** 2)  # Gaussian plume (1/e radius = R_true)
        # Remove global mean so it's pure anomaly (like tomography)
        f_mean = 0.5 * np.sum(f_true * w_gl)
        f_anom = f_true - f_mean
        I_true = 2.0 * np.pi * (r_m ** 2) * np.sum(f_true * w_gl)
        # Analytical integral of Gaussian on plane: pi * R^2 * amp
        I_analytic = np.pi * (R_true ** 2) * amp_true
        I2_true = 2.0 * np.pi * (r_m ** 2) * np.sum((f_true ** 2) * w_gl)

        # Compute Legendre expansion coefficients c_l = ((2l+1)/2) * int f(mu) P_l(mu) dmu
        L_calc = 80
        P = np.zeros((L_calc + 1, len(mu)))
        P[0] = 1.0
        P[1] = mu
        for l in range(1, L_calc):
            P[l + 1] = ((2 * l + 1) * mu * P[l] - l * P[l - 1]) / (l + 1)
        c_l = np.array([(2 * l + 1) * 0.5 * np.sum(f_anom * P[l] * w_gl) for l in range(L_calc + 1)])

        for L_max, f_damp, taper_deg in [
            (24, 1.0, 0.0), (32, 1.0, 0.0), (40, 1.0, 0.0),
            (32, 1.0, 3.0), (32, 0.7, 3.0), (32, 0.5, 3.0),
            (40, 0.7, 2.5), (40, 0.5, 2.5), (24, 0.7, 4.0),
        ]:
            l_arr = np.arange(L_max + 1)
            if taper_deg > 0.0:
                sig_rad = np.deg2rad(taper_deg)
                g_taper = np.exp(-0.5 * l_arr * (l_arr + 1) * (sig_rad ** 2))
            else:
                g_taper = np.ones(L_max + 1)
            f_filt = f_damp * np.sum((c_l[:L_max + 1] * g_taper)[:, None] * P[:L_max + 1, :], axis=0)
            # Peak and area above threshold (0.3%, 0.5%, or 30% of peak)
            I_nofilt_clip = 2.0 * np.pi * (r_m ** 2) * np.sum(np.maximum(f_filt, 0.0) * w_gl)
            peak_app = float(f_filt.max())
            # 1/e radius proxy from area > peak/e
            m_e = f_filt >= peak_app / np.e
            A_e = 2.0 * np.pi * (r_m ** 2) * np.sum(w_gl[m_e])
            R_app_km = float(np.sqrt(A_e / np.pi) / 1e3)
            I_e = 2.0 * np.pi * (r_m ** 2) * np.sum(f_filt[m_e] * w_gl[m_e])
            # Fraction at absolute 0.5% contour
            m_05 = f_filt >= 0.005
            A_05 = 2.0 * np.pi * (r_m ** 2) * np.sum(w_gl[m_05])
            I_05 = 2.0 * np.pi * (r_m ** 2) * np.sum(f_filt[m_05] * w_gl[m_05])
            results.append({
                "R_true_km": R_true_km,
                "L_max": L_max,
                "taper_deg": taper_deg,
                "f_damp": f_damp,
                "I_true_vs_analytic_ratio": float(I_true / I_analytic),
                "peak_rec_frac": float(peak_app / amp_true),
                "R_app_1e_km": R_app_km,
                "R_inflate": float(R_app_km / R_true_km),
                "I_pos_rec_frac": float(I_nofilt_clip / I_true),
                "I_1e_rec_frac": float(I_e / I_true),
                "I_05pct_rec_frac": float(I_05 / I_true),
                "I_05pct_sq_over_Itrue_sq": float((I_05 / I_true) ** 2),
                "naive_Rapp_sq_times_peak_over_true": float(((R_app_km / R_true_km) ** 2) * (peak_app / amp_true)),
                "A_05_km2": float(A_05 / 1e6),
            })
    return results


def sh_spectral_decomposition(lat, lon, raw_sl, depth_km, Lmax=40, assoc_deg=8.0):
    """
    Compute the spherical harmonic degree power spectrum (l=0..Lmax) of a depth slice
    and decompose it into planetary degrees (l=1..5, giant LLSVP/superplume lobes) vs.
    conduit-scale degrees (l>=6, half-wavelength < ~2400 km at 1800 km depth).
    """
    r_m = EARTH_RADIUS_M - depth_km * 1e3
    area = cell_areas_at_radius(lat, lon, r_m)
    tot = area.sum()
    sl0 = raw_sl - float(np.sum(raw_sl * area) / tot)
    var = float(np.sum((sl0 ** 2) * area) / tot)
    nlat, nlon = sl0.shape
    w_lat = area[:, 0] * nlon / (2.0 * np.pi * (r_m ** 2))
    F = np.fft.rfft(sl0, axis=1) / nlon
    theta = np.deg2rad(90.0 - lat)

    power_l = np.zeros(Lmax + 1)
    F_lp = np.zeros_like(F)
    F_hp = np.zeros_like(F)
    F_cum = {L: np.zeros_like(F) for L in [5, 8, 12, 16, 24, 40]}
    clm_L1_5 = []
    for m in range(0, Lmax + 1):
        mult = 1.0 if m == 0 else 2.0
        for l in range(m, Lmax + 1):
            Y = sph_harm_y(l, m, theta, np.zeros_like(theta)).real
            clm = 2.0 * np.pi * np.sum(F[:, m] * Y * w_lat)
            power_l[l] += mult * (abs(clm) ** 2) / (4.0 * np.pi)
            term = clm * Y
            for L in F_cum:
                if 1 <= l <= L:
                    F_cum[L][:, m] += term
            if 1 <= l <= 5:
                F_lp[:, m] += term
                clm_L1_5.append([int(l), int(m), float(clm.real), float(clm.imag)])
            elif l >= 6:
                F_hp[:, m] += term

    sl_lp = np.fft.irfft(F_lp * nlon, n=nlon, axis=1)
    sl_hp = np.fft.irfft(F_hp * nlon, n=nlon, axis=1)
    cum = np.cumsum(power_l) / max(var, 1e-30)

    # Cumulative -0.5% slow area and R_max by truncation degree L
    cum_area_by_L = {}
    for L in [5, 8, 12, 16, 24, 40]:
        slL = np.fft.irfft(F_cum[L] * nlon, n=nlon, axis=1)
        rL = analyze_slice(depth_km, lat, lon, slL, -0.5, assoc_deg=assoc_deg)
        cum_area_by_L[str(L)] = {
            "mag_area_pct": float(rL["mag_comp"]["area_frac"] * 100.0),
            "mag_R_max_km": float(rL["mag_comp"]["R_eq_max_km"]),
            "mag_n_comp": int(rL["mag_comp"]["n_comp"]),
            "mag_I_e10": float(rL["mag_comp"]["I_m2"] / 1e10),
            "all_area_pct": float(rL["all_comp"]["area_frac"] * 100.0),
        }

    # Spatial breakdown of extra -0.5% slow area unlocked by l>=6 (LLSVP flanks vs hotspot axes)
    gx, gy, gz = unit_vecs(lat[:, None], lon[None, :])
    gz = np.broadcast_to(gz, (nlat, nlon))
    near_mag8 = np.zeros((nlat, nlon), dtype=bool)
    near_fr15_8 = np.zeros((nlat, nlon), dtype=bool)
    for _, (hlat, hlon, htype, _, hfr) in HOTSPOTS.items():
        hx, hy, hz = unit_vecs(hlat, hlon)
        near_h = (gx * hx + gy * hy + gz * hz) >= np.cos(np.deg2rad(assoc_deg))
        if htype == "mag":
            near_mag8 |= near_h
        if hfr:
            near_fr15_8 |= near_h
    m_extra = (sl0 <= -0.5) & (~(sl_lp <= -0.5))
    a_extra = float(np.sum(area[m_extra]))
    m_flank = (sl_lp <= -0.25) & (sl_lp > -0.50)
    extra_breakdown = {
        "extra_area_pct": float(a_extra / tot * 100.0),
        "frac_on_L1_5_flank": float(np.sum(area[m_extra & m_flank]) / max(a_extra, 1e-30)),
        "frac_within_8deg_fr15": float(np.sum(area[m_extra & near_fr15_8]) / max(a_extra, 1e-30)),
        "frac_within_8deg_mag48": float(np.sum(area[m_extra & near_mag8]) / max(a_extra, 1e-30)),
    }

    def slim(res):
        return {
            "rms_pct": res["rms_pct"],
            "mag_comp": res["mag_comp"],
            "all_comp": res["all_comp"],
            "n_hotspots_matched_mag": res["n_hotspots_matched_mag"],
        }

    return {
        "depth_km": float(depth_km),
        "rms_full_pct": float(np.sqrt(var)),
        "power_by_degree": power_l.tolist(),
        "cum_var_frac": {str(L): float(cum[L]) for L in [5, 8, 12, 16, 20, 24, 32, Lmax]},
        "band_var_frac": {
            "L1_5": float(np.sum(power_l[1:6]) / max(var, 1e-30)),
            "L6_12": float(np.sum(power_l[6:13]) / max(var, 1e-30)),
            "L13_20": float(np.sum(power_l[13:21]) / max(var, 1e-30)),
            "L21_30": float(np.sum(power_l[21:31]) / max(var, 1e-30)),
            "L31_40": float(np.sum(power_l[31:41]) / max(var, 1e-30)),
        },
        "cumulative_area_by_L": cum_area_by_L,
        "extra_05_area_breakdown": extra_breakdown,
        "L1_5_clm": clm_L1_5,
        "L1_5_slice_05": slim(analyze_slice(depth_km, lat, lon, sl_lp, -0.5, assoc_deg=assoc_deg)),
        "Lge6_slice_05": slim(analyze_slice(depth_km, lat, lon, sl_hp, -0.5, assoc_deg=assoc_deg)),
        "Lge6_slice_03": slim(analyze_slice(depth_km, lat, lon, sl_hp, -0.3, assoc_deg=assoc_deg)),
    }


def stacked_plume_radial_profile(lat, lon, raw_sl, depth_km=1800.0):
    """
    Extract azimuthally averaged radial dlnVs(r) profiles around the 22 French &
    Romanowicz (2015) deep-rooted hotspots on the native grid (re-centered on the
    local L>=6 minimum within 8 deg to allow modest plume tilt; retaining plumes
    with conduit-scale anomaly <= -0.25%), and fit forward-filtered Gaussian radii
    R_true directly to the stacked L>=6 profile.
    """
    from numpy.polynomial.legendre import leggauss
    r_m = EARTH_RADIUS_M - depth_km * 1e3
    area = cell_areas_at_radius(lat, lon, r_m)
    tot = area.sum()
    sl_full = raw_sl - float(np.sum(raw_sl * area) / tot)

    # Reconstruct L>=6 band on native grid
    nlat, nlon = sl_full.shape
    w_lat = area[:, 0] * nlon / (2.0 * np.pi * (r_m ** 2))
    F = np.fft.rfft(sl_full, axis=1) / nlon
    theta = np.deg2rad(90.0 - lat)
    F_hp = np.zeros_like(F)
    Lmax = 40
    for m in range(0, Lmax + 1):
        for l in range(max(m, 6), Lmax + 1):
            Y = sph_harm_y(l, m, theta, np.zeros_like(theta)).real
            clm = 2.0 * np.pi * np.sum(F[:, m] * Y * w_lat)
            F_hp[:, m] += clm * Y
    sl_hp = np.fft.irfft(F_hp * nlon, n=nlon, axis=1)

    gx, gy, gz = unit_vecs(lat[:, None], lon[None, :])
    gz = np.broadcast_to(gz, (nlat, nlon))
    r_bins = np.linspace(0.0, 1200.0, 13)  # 100 km bins (always populated on 1-deg grid)
    r_mid = 0.5 * (r_bins[:-1] + r_bins[1:])
    r_eval = np.concatenate([[0.0], r_mid])

    fr15 = sorted([(k, v[0], v[1], v[3]) for k, v in HOTSPOTS.items() if v[4]], key=lambda x: -x[3])
    profs_full, profs_hp = [], []
    from scipy.stats import spearmanr
    r1e_full_indiv, r1e_hp_indiv = [], []
    qb_all_fr15, I_full_8_fr15, I_hp_8_fr15 = [], [], []
    for hname, hlat, hlon, hqb in fr15:
        hx, hy, hz = unit_vecs(hlat, hlon)
        near = (gx * hx + gy * hy + gz * hz) >= np.cos(np.deg2rad(8.0))
        qb_all_fr15.append(hqb)
        I_full_8_fr15.append(float(np.sum(np.maximum(-sl_full[near] / 100.0, 0.0) * area[near])) / 1e10)
        I_hp_8_fr15.append(float(np.sum(np.maximum(-sl_hp[near] / 100.0, 0.0) * area[near])) / 1e10)
        i_min = int(np.argmin(np.where(near, sl_hp, 99.0)))
        ri, ci = np.unravel_index(i_min, sl_hp.shape)
        pk_hp = float(sl_hp[ri, ci])
        pk_full = float(sl_full[ri, ci])
        if pk_hp > -0.25:
            continue
        cx, cy, cz = unit_vecs(lat[ri], lon[ci])
        dist_km = r_m * np.arccos(np.clip(gx * cx + gy * cy + gz * cz, -1.0, 1.0)) / 1e3
        pf, ph = [pk_full], [pk_hp]
        for b in range(len(r_mid)):
            mb = (dist_km >= r_bins[b]) & (dist_km < r_bins[b + 1])
            if np.any(mb):
                pf.append(float(np.sum(sl_full[mb] * area[mb]) / np.sum(area[mb])))
                ph.append(float(np.sum(sl_hp[mb] * area[mb]) / np.sum(area[mb])))
            else:
                pf.append(np.nan)
                ph.append(np.nan)
        pf, ph = np.array(pf), np.array(ph)
        profs_full.append(pf)
        profs_hp.append(ph)
        nh = ph / abs(pk_hp)
        ic = np.where(nh >= -1.0 / np.e)[0]
        if len(ic) > 0 and ic[0] > 0:
            r1e_hp_indiv.append(float(np.interp(-1.0 / np.e, [nh[ic[0] - 1], nh[ic[0]]], [r_eval[ic[0] - 1], r_eval[ic[0]]])))
        if pk_full < -0.1:
            nf = pf / abs(pk_full)
            icf = np.where(nf >= -1.0 / np.e)[0]
            if len(icf) > 0 and icf[0] > 0:
                r1e_full_indiv.append(float(np.interp(-1.0 / np.e, [nf[icf[0] - 1], nf[icf[0]]], [r_eval[icf[0] - 1], r_eval[icf[0]]])))

    stack_f = np.nanmean(profs_full, axis=0)
    stack_h = np.nanmean(profs_hp, axis=0)
    nh_s = stack_h / abs(stack_h[0])
    nf_s = stack_f / abs(stack_f[0])
    ic_h = np.where(nh_s >= -1.0 / np.e)[0][0]
    r1e_sh = float(np.interp(-1.0 / np.e, [nh_s[ic_h - 1], nh_s[ic_h]], [r_eval[ic_h - 1], r_eval[ic_h]]))
    ic_f = np.where(nf_s >= -1.0 / np.e)[0]
    r1e_sf = float(np.interp(-1.0 / np.e, [nf_s[ic_f[0] - 1], nf_s[ic_f[0]]], [r_eval[ic_f[0] - 1], r_eval[ic_f[0]]])) if len(ic_f) > 0 else float("nan")

    # Fit forward-filtered Gaussian conduit radius R_true directly to the L>=6 stacked radial profile
    mu, w_gl = leggauss(240)
    s_gl = r_m * np.arccos(mu)
    P_gl = np.zeros((Lmax + 1, len(mu)))
    P_gl[0] = 1.0
    P_gl[1] = mu
    for l in range(1, Lmax):
        P_gl[l + 1] = ((2 * l + 1) * mu * P_gl[l] - l * P_gl[l - 1]) / (l + 1)
    mu_ev = np.cos((r_eval * 1e3) / r_m)
    P_ev = np.zeros((Lmax + 1, len(r_eval)))
    P_ev[0] = 1.0
    P_ev[1] = mu_ev
    for l in range(1, Lmax):
        P_ev[l + 1] = ((2 * l + 1) * mu_ev * P_ev[l] - l * P_ev[l - 1]) / (l + 1)

    # Fine grid for point-source PSF 1/e radius in the L>=6 band
    r_fine = np.linspace(0.0, 1200.0, 1201)
    mu_fine = np.cos((r_fine * 1e3) / r_m)
    P_fine = np.zeros((Lmax + 1, len(r_fine)))
    P_fine[0] = 1.0
    P_fine[1] = mu_fine
    for l in range(1, Lmax):
        P_fine[l + 1] = ((2 * l + 1) * mu_fine * P_fine[l] - l * P_fine[l - 1]) / (l + 1)

    # Precompute Legendre coefficients on [100..600] km and unrestricted [0, 20..600] km grids
    R_grid = np.linspace(100.0, 600.0, 51)
    R_unr_grid = np.array([0.0] + list(np.linspace(20.0, 600.0, 59)))
    c_delta_full = (2 * np.arange(Lmax + 1) + 1) * 0.5
    c_grid = np.zeros((len(R_grid), Lmax + 1))
    for ir, R_try in enumerate(R_grid):
        f_true = np.exp(-(s_gl / (R_try * 1e3)) ** 2)
        f_anom = f_true - 0.5 * np.sum(f_true * w_gl)
        for l in range(Lmax + 1):
            c_grid[ir, l] = (2 * l + 1) * 0.5 * np.sum(f_anom * P_gl[l] * w_gl)
    c_unr = np.zeros((len(R_unr_grid), Lmax + 1))
    c_unr[0] = c_delta_full
    for ir, R_try in enumerate(R_unr_grid[1:], start=1):
        f_true = np.exp(-(s_gl / (R_try * 1e3)) ** 2)
        f_anom = f_true - 0.5 * np.sum(f_true * w_gl)
        for l in range(Lmax + 1):
            c_unr[ir, l] = (2 * l + 1) * 0.5 * np.sum(f_anom * P_gl[l] * w_gl)

    profs_hp_arr = np.array(profs_hp)
    n_p = len(profs_hp_arr)
    rng_boot = np.random.default_rng(2026)

    def fit_filter_spec(Lm, sg):
        l_arr = np.arange(Lm + 1)
        g_tap = np.exp(-0.5 * l_arr * (l_arr + 1) * (np.deg2rad(sg) ** 2)) if sg > 0.0 else np.ones(Lm + 1)
        mask = (l_arr >= 6) & (l_arr <= Lm)
        # Point-source (delta function) PSF 1/e width in the L>=6 band
        psf = -np.sum((c_delta_full[:Lm + 1][mask] * g_tap[mask])[:, None] * P_fine[:Lm + 1][mask, :], axis=0)
        psf = psf / abs(psf[0])
        psf_r1e = float(r_fine[np.where(psf >= -1.0 / np.e)[0][0]])

        preds = np.zeros((len(R_grid), len(r_eval)))
        for ir in range(len(R_grid)):
            pr = -np.sum((c_grid[ir, :Lm + 1][mask] * g_tap[mask])[:, None] * P_ev[:Lm + 1][mask, :], axis=0)
            preds[ir] = pr / abs(pr[0])
        errs = np.sqrt(np.mean((preds[:, mfit] - nh_s[None, mfit]) ** 2, axis=1))
        ib = int(np.argmin(errs))
        best_R, best_err, best_pred = float(R_grid[ib]), float(errs[ib]), preds[ib].tolist()

        # Bootstrap 68% CI across the n_p FR15 plumes
        b_Rs = []
        for _ in range(500):
            ii = rng_boot.integers(0, n_p, size=n_p)
            sb = np.nanmean(profs_hp_arr[ii], axis=0)
            nhb = sb / abs(sb[0])
            eb = np.sqrt(np.mean((preds[:, mfit] - nhb[None, mfit]) ** 2, axis=1))
            b_Rs.append(R_grid[int(np.argmin(eb))])
        b16, b84 = np.percentile(b_Rs, [16, 84])

        # Unrestricted search down to R_true = 0 (point source)
        unr_errs = []
        for ir in range(len(R_unr_grid)):
            pr = -np.sum((c_unr[ir, :Lm + 1][mask] * g_tap[mask])[:, None] * P_ev[:Lm + 1][mask, :], axis=0)
            pr = pr / abs(pr[0])
            unr_errs.append(float(np.sqrt(np.mean((pr[mfit] - nh_s[mfit]) ** 2))))
        iu = int(np.argmin(unr_errs))

        return {
            "best_R_true_km": best_R,
            "rmse_norm": best_err,
            "boot_68_ci_km": [float(b16), float(b84)],
            "hit_lower_bound": bool(best_R <= 100.0),
            "psf_R_1e_km": psf_r1e,
            "unrestricted_best_R_true_km": float(R_unr_grid[iu]),
            "unrestricted_rmse_norm": float(unr_errs[iu]),
            "pred_norm_profile": best_pred,
        }

    mfit = r_eval <= 850.0
    fits = {flab: fit_filter_spec(Lm, sg) for flab, Lm, sg in [("L24_s3.5", 24, 3.5), ("L32_s3.0", 32, 3.0), ("L40_s2.5", 40, 2.5)]}
    fits_sharp = {flab: fit_filter_spec(Lm, 0.0) for flab, Lm in [("L24_s0.0", 24), ("L32_s0.0", 32), ("L40_s0.0", 40)]}

    # Profile-shape sensitivity at L32, 3.0 deg (flat-topped super-Gaussian p=4 & top-hat)
    shape_sens = {}
    l32_arr = np.arange(33)
    g32 = np.exp(-0.5 * l32_arr * (l32_arr + 1) * (np.deg2rad(3.0) ** 2))
    m32 = (l32_arr >= 6) & (l32_arr <= 32)
    for sh_name, fn_sh in [
        ("super_gaussian_p4", lambda s, R: np.exp(-(s / R) ** 4)),
        ("top_hat", lambda s, R: (s <= R).astype(float)),
    ]:
        best_R_sh, best_e_sh = None, 1e9
        for R_try in R_grid:
            f_t = fn_sh(s_gl, R_try * 1e3)
            f_a = f_t - 0.5 * np.sum(f_t * w_gl)
            c_sh = np.array([(2 * l + 1) * 0.5 * np.sum(f_a * P_gl[l] * w_gl) for l in range(33)])
            pr = -np.sum((c_sh[m32] * g32[m32])[:, None] * P_ev[:33][m32, :], axis=0)
            pr = pr / abs(pr[0])
            err = float(np.sqrt(np.mean((pr[mfit] - nh_s[mfit]) ** 2)))
            if err < best_e_sh:
                best_e_sh, best_R_sh = err, float(R_try)
        shape_sens[sh_name] = {"best_R_true_km": best_R_sh, "rmse_norm": best_e_sh}

    rho_full, p_full = spearmanr(qb_all_fr15, I_full_8_fr15)
    rho_hp, p_hp = spearmanr(qb_all_fr15, I_hp_8_fr15)

    return {
        "n_fr15_plumes": len(profs_hp),
        "r_eval_km": r_eval.tolist(),
        "full_stack_dvs_pct": stack_f.tolist(),
        "Lge6_stack_dvs_pct": stack_h.tolist(),
        "Lge6_stack_norm": nh_s.tolist(),
        "full_stack_R_1e_km": r1e_sf,
        "full_indiv_median_R_1e_km": float(np.nanmedian(r1e_full_indiv)) if r1e_full_indiv else float("nan"),
        "Lge6_stack_R_1e_km": r1e_sh,
        "Lge6_indiv_median_R_1e_km": float(np.nanmedian(r1e_hp_indiv)) if r1e_hp_indiv else float("nan"),
        "Lge6_indiv_p16_R_1e_km": float(np.nanpercentile(r1e_hp_indiv, 16)) if r1e_hp_indiv else float("nan"),
        "Lge6_indiv_p84_R_1e_km": float(np.nanpercentile(r1e_hp_indiv, 84)) if r1e_hp_indiv else float("nan"),
        "gaussian_fits_Lge6": fits,
        "gaussian_fits_Lge6_sharp": fits_sharp,
        "shape_sensitivity_L32": shape_sens,
        "fr15_qb_correlation": {
            "n_hotspots": len(fr15),
            "spearman_I_full_8deg": float(rho_full),
            "p_I_full_8deg": float(p_full),
            "spearman_I_hp_8deg": float(rho_hp),
            "p_I_hp_8deg": float(p_hp),
        },
    }


def radial_stack_synthetic_twin_test():
    """
    Closed-loop synthetic-twin check of stacked_plume_radial_profile:
    Place 22 circular Gaussian conduits of known R_true (150, 290, 380 km) at the
    real Earth FR15 hotspot coordinates on a 1-deg grid at 1800 km, filter with
    L32, sigma=3.0 deg, and pass the synthetic map through the identical radial-stack
    extractor to test filter-mismatch bias and outer-tail sidelobe behavior.
    """
    from numpy.polynomial.legendre import leggauss
    r_m = EARTH_RADIUS_M - 1800.0e3
    lat1 = np.linspace(-90.0, 90.0, 181)
    lon1 = np.arange(-180.0, 180.0, 1.0)
    gx1, gy1, gz1 = unit_vecs(lat1[:, None], lon1[None, :])
    gz1 = np.broadcast_to(gz1, (len(lat1), len(lon1)))
    fr15_hs = sorted([(k, v[0], v[1], v[3]) for k, v in HOTSPOTS.items() if v[4]], key=lambda x: -x[3])

    mu, w_gl = leggauss(240)
    s_gl = r_m * np.arccos(mu)
    Lm = 32
    P_gl = np.zeros((Lm + 1, len(mu)))
    P_gl[0] = 1.0
    P_gl[1] = mu
    for l in range(1, Lm):
        P_gl[l + 1] = ((2 * l + 1) * mu * P_gl[l] - l * P_gl[l - 1]) / (l + 1)
    theta_tab = np.linspace(0.0, np.pi, 901)
    mu_tab = np.cos(theta_tab)
    P_tab = np.zeros((Lm + 1, len(theta_tab)))
    P_tab[0] = 1.0
    P_tab[1] = mu_tab
    for l in range(1, Lm):
        P_tab[l + 1] = ((2 * l + 1) * mu_tab * P_tab[l] - l * P_tab[l - 1]) / (l + 1)

    l_arr = np.arange(Lm + 1)
    g = np.exp(-0.5 * l_arr * (l_arr + 1) * (np.deg2rad(3.0) ** 2))
    mask = (l_arr >= 1) & (l_arr <= Lm)
    out = []
    for R_in in [150.0, 290.0, 380.0]:
        f_true = np.exp(-(s_gl / (R_in * 1e3)) ** 2)
        f_anom = f_true - 0.5 * np.sum(f_true * w_gl)
        c_l = np.array([(2 * l + 1) * 0.5 * np.sum(f_anom * P_gl[l] * w_gl) for l in range(Lm + 1)])
        prof = -0.70 * 4.6 * np.sum((c_l[mask] * g[mask])[:, None] * P_tab[mask, :], axis=0)
        sl_syn = np.zeros_like(gx1)
        for _, hlat, hlon, _ in fr15_hs:
            hx, hy, hz = unit_vecs(hlat, hlon)
            gam = np.arccos(np.clip(gx1 * hx + gy1 * hy + gz1 * hz, -1.0, 1.0))
            sl_syn += np.interp(gam, theta_tab, prof)
        rs = stacked_plume_radial_profile(lat1, lon1, sl_syn, 1800.0)
        out.append({
            "R_true_input_km": R_in,
            "input_filter": "L32_s3.0",
            "n_fr15_plumes": rs["n_fr15_plumes"],
            "Lge6_stack_R_1e_km": rs["Lge6_stack_R_1e_km"],
            "tail_norm_850km": float(rs["Lge6_stack_norm"][9]),
            "fits": {
                fk: {"best_R_true_km": rs["gaussian_fits_Lge6"][fk]["best_R_true_km"],
                     "rmse_norm": rs["gaussian_fits_Lge6"][fk]["rmse_norm"]}
                for fk in ["L24_s3.5", "L32_s3.0", "L40_s2.5"]
            },
        })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tomo-dir", default=".tmp/plume-heat")
    ap.add_argument("--out", default=os.path.join(BASE_DIR, "data", "tomography_summary.json"))
    ap.add_argument("--grid-step", type=int, default=1, help="1=native 1-deg, 2=2-deg for convergence check")
    args = ap.parse_args()

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    target_depths = [1000, 1200, 1400, 1500, 1600, 1800, 2000, 2200, 2400, 2500, 2600, 2700, 2800]
    abs_thresholds = [-0.3, -0.5, -0.7, -1.0]
    rel_sigmas = [-0.75, -1.0, -1.5, -2.0]

    models = [
        ("SEMUCB-WM1", "SEMUCB-WM1_dvs.nc", "French & Romanowicz (2014, 2015)"),
        ("SEISGLOB2", "SEISGLOB2_dvs.nc", "Durand et al. (2017)"),
        ("S40RTS", "S40RTS_dvs.nc", "Ritsema et al. (2011)"),
    ]

    out = {"models": {}, "hotspots_count": {
        "mag": sum(1 for v in HOTSPOTS.values() if v[2] == "mag"),
        "amag": sum(1 for v in HOTSPOTS.values() if v[2] == "amag"),
        "fr15": sum(1 for v in HOTSPOTS.values() if v[4]),
    }}

    for name, fname, ref in models:
        path = os.path.join(args.tomo_dir, fname)
        dep, lat, lon, v = load_tomo(path)
        sha = sha256_file(path)
        print(f"Processing {name} ({fname}, sha256={sha[:12]}..., grid={v.shape}, step={args.grid_step})")
        mres = {"reference": ref, "file": fname, "sha256": sha,
                "native_shape": list(v.shape), "grid_step": args.grid_step,
                "slices_abs": {}, "slices_sigma": {}, "assoc_sensitivity": {}}

        for td in target_depths:
            idx = int(np.argmin(np.abs(dep - td)))
            d_act = float(dep[idx])
            sl_lat, sl_lon, sl = downsample_grid(lat, lon, v[idx], step=args.grid_step)
            mres["slices_abs"][str(td)] = {}
            for thr in abs_thresholds:
                res = analyze_slice(d_act, sl_lat, sl_lon, sl, thr, assoc_deg=8.0)
                if thr != -0.5 or td not in (1500, 1800, 2000, 2500):
                    res.pop("largest_comps", None)
                mres["slices_abs"][str(td)][f"{thr:.1f}"] = res
            # Compute rms first for sigma thresholds
            rms = mres["slices_abs"][str(td)]["-0.5"]["rms_pct"]
            mres["slices_sigma"][str(td)] = {}
            for sfac in rel_sigmas:
                thr = sfac * rms
                res = analyze_slice(d_act, sl_lat, sl_lon, sl, thr, assoc_deg=8.0)
                res.pop("largest_comps", None)
                mres["slices_sigma"][str(td)][f"{sfac:.2f}"] = res

        # Association-radius sensitivity at 1800 km, -0.5%
        idx18 = int(np.argmin(np.abs(dep - 1800)))
        sl_lat, sl_lon, sl18 = downsample_grid(lat, lon, v[idx18], step=args.grid_step)
        # Distinct local minima (<= -0.5%, 11x11 box, |lat| < 80 deg) on 1800 km slice
        from scipy.ndimage import minimum_filter
        area18 = cell_areas_at_radius(sl_lat, sl_lon, EARTH_RADIUS_M - float(dep[idx18]) * 1e3)
        sl18_zm = sl18 - float(np.sum(sl18 * area18) / area18.sum())
        box_sz = max(3, int(round(11.0 / args.grid_step)))
        fmin18 = minimum_filter(sl18_zm, size=(box_sz, box_sz), mode=("nearest", "wrap"))
        mres["n_local_minima_1800_05"] = int(np.sum((sl18_zm == fmin18) & (sl18_zm <= -0.5) & (np.abs(sl_lat)[:, None] < 80.0)))
        # Spherical harmonic degree power spectrum & L<=5 vs L>=6 decomposition at 1800 km (2-deg grid if native 1-deg)
        sh_step = 2 if len(lat) > 120 else 1
        sh_lat, sh_lon, sh_sl = downsample_grid(lat, lon, v[idx18], step=sh_step)
        mres["sh_1800"] = sh_spectral_decomposition(sh_lat, sh_lon, sh_sl, float(dep[idx18]), Lmax=40, assoc_deg=8.0)
        # Empirical stacked FR15 radial plume profiles & forward-filtered R_true fits on native grid
        mres["radial_stack_1800"] = stacked_plume_radial_profile(sl_lat, sl_lon, sl18, float(dep[idx18]))
        # Multi-depth radial-stack summary at 1500 and 2000 km
        mres["radial_stack_multidepth"] = {}
        for z_md in [1500, 2000]:
            idx_md = int(np.argmin(np.abs(dep - z_md)))
            la_m, lo_m, sl_m = downsample_grid(lat, lon, v[idx_md], step=args.grid_step)
            rs_m = stacked_plume_radial_profile(la_m, lo_m, sl_m, float(dep[idx_md]))
            mres["radial_stack_multidepth"][str(z_md)] = {
                "depth_km": float(dep[idx_md]),
                "n_fr15_plumes": rs_m["n_fr15_plumes"],
                "Lge6_stack_R_1e_km": rs_m["Lge6_stack_R_1e_km"],
                "gaussian_fits_Lge6": {
                    fk: {"best_R_true_km": rs_m["gaussian_fits_Lge6"][fk]["best_R_true_km"],
                         "rmse_norm": rs_m["gaussian_fits_Lge6"][fk]["rmse_norm"]}
                    for fk in ["L24_s3.5", "L32_s3.0", "L40_s2.5"]
                },
            }
        for adeg in [4.0, 6.0, 8.0, 10.0, 12.0]:
            r = analyze_slice(float(dep[idx18]), sl_lat, sl_lon, sl18, -0.5, assoc_deg=adeg)
            r.pop("largest_comps", None)
            mres["assoc_sensitivity"][f"{adeg:.0f}"] = {
                "mag_I_m2": r["mag_comp"]["I_m2"],
                "mag_sum_I_sq_m4": r["mag_comp"]["sum_I_sq_m4"],
                "mag_n_comp": r["mag_comp"]["n_comp"],
                "mag_n_hs": r["n_hotspots_matched_mag"],
                "hs_I_m2": r["hs_comp"]["I_m2"],
                "hs_n_comp": r["hs_comp"]["n_comp"],
            }

        # Print concise headline table at 1800 km, -0.5% and -1.0 sigma
        s18 = mres["slices_abs"]["1800"]["-0.5"]
        print(f"  1800 km, -0.5%: rms={s18['rms_pct']:.2f}%, "
              f"mag={s18['mag_comp']['n_comp']} comps ({s18['n_hotspots_matched_mag']}/48 hs), "
              f"I_mag={s18['mag_comp']['I_m2']/1e10:.2f}e10 m2, sumI2={s18['mag_comp']['sum_I_sq_m4']/1e20:.2f}e20 m4, "
              f"R_med={s18['mag_comp']['R_eq_median_km']:.0f} km, R_max={s18['mag_comp']['R_eq_max_km']:.0f} km | "
              f"all_comp={s18['all_comp']['n_comp']}, I_all={s18['all_comp']['I_m2']/1e10:.2f}e10 m2, "
              f"I_all_neg={s18['I_all_neg_m2']/1e10:.2f}e10 m2")
        rs18 = mres["radial_stack_1800"]
        fit_strs = []
        for fk in ["L24_s3.5", "L32_s3.0", "L40_s2.5"]:
            fv = rs18["gaussian_fits_Lge6"][fk]
            lb = "*" if fv["hit_lower_bound"] else ""
            fit_strs.append(f"{fk}: {fv['best_R_true_km']:.0f}{lb} km (RMSE={fv['rmse_norm']:.3f}, unr={fv['unrestricted_best_R_true_km']:.0f})")
        print(f"  1800 km L>=6 FR15 radial stack (n={rs18['n_fr15_plumes']}, R1/e={rs18['Lge6_stack_R_1e_km']:.0f} km, "
              f"indiv=[{rs18['Lge6_indiv_p16_R_1e_km']:.0f},{rs18['Lge6_indiv_p84_R_1e_km']:.0f}], local_min={mres['n_local_minima_1800_05']}): " + " | ".join(fit_strs))
        eb = mres["sh_1800"]["extra_05_area_breakdown"]
        ca = mres["sh_1800"]["cumulative_area_by_L"]
        print(f"  1800 km cum -0.5% mag area: l<=5={ca['5']['mag_area_pct']:.2f}%, l<=12={ca['12']['mag_area_pct']:.2f}% (n={ca['12']['mag_n_comp']}), "
              f"l<=40={ca['40']['mag_area_pct']:.2f}% | extra area on l<=5 flanks={eb['frac_on_L1_5_flank']*100:.1f}%, "
              f"within 8deg mag48={eb['frac_within_8deg_mag48']*100:.1f}%")
        out["models"][name] = mres

    # Grid resolution convergence check on SEMUCB-WM1 at 1800 km, -0.5% (step=4, 2, 1)
    dep, lat, lon, v = load_tomo(os.path.join(args.tomo_dir, "SEMUCB-WM1_dvs.nc"))
    idx18 = int(np.argmin(np.abs(dep - 1800)))
    grid_conv = []
    for step in [4, 2, 1]:
        sla, slo, sll = downsample_grid(lat, lon, v[idx18], step=step)
        r = analyze_slice(float(dep[idx18]), sla, slo, sll, -0.5, assoc_deg=8.0)
        grid_conv.append({
            "step_deg": step, "shape": list(sll.shape),
            "rms_pct": r["rms_pct"],
            "mag_I_m2": r["mag_comp"]["I_m2"],
            "mag_sum_I_sq_m4": r["mag_comp"]["sum_I_sq_m4"],
            "mag_n_comp": r["mag_comp"]["n_comp"],
            "all_I_m2": r["all_comp"]["I_m2"],
            "I_all_neg_m2": r["I_all_neg_m2"],
        })
    out["grid_convergence_semucb_1800"] = grid_conv

    # Synthetic filtering test & closed-loop radial-stack twin test
    out["synthetic_filtering"] = synthetic_filtering_test()
    out["radial_stack_synthetic_twin"] = radial_stack_synthetic_twin_test()

    with open(args.out, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
