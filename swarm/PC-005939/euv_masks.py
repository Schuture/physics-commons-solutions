"""EUV coronal-hole segmentation (optically-thin limb-brightening corrected dual-threshold EZSEG/CHMAP
and single-threshold sweeps) with exact longitude-periodic connected-component labeling and exact
Heinemann+24 Eq. (1) flux estimator.
"""

import numpy as np
from scipy.ndimage import label, binary_dilation
from io_solar import WB_PER_G_RSUN2, R_SUN_CM


def correct_limb_brightening(aia, th, b0_deg=0.0, beta=0.85, mu_floor=0.22):
    """Optically-thin coronal limb-brightening correction for SDO/AIA 193 A synoptic maps.

    In Earth-view synoptic maps built from central-meridian strips, viewing cosine at latitude lat is
    mu_view = cos(lat - B0). An optically-thin coronal shell brightens as LB(mu_view) = mu_view^(-beta),
    verified empirically against PSI's official deconvolved CHMAP EUV map (CHD 5950, CR 2153) where
    beta ~ 0.85 reproduces the measured latitudinal ratio from equator to +/-75 deg.

    Returns (aia_corr, i_qs, lb_factor_1d) where i_qs (denoted I_45 in the text) is the unweighted
    45th-percentile reference intensity over |lat| <= 60 deg (above which ~60.3% of the solid-angle
    area of that latitude band lies).
    """
    lat = 0.5 * np.pi - th
    b0 = np.deg2rad(b0_deg)
    mu_v = np.cos(np.clip(lat - b0, -0.49 * np.pi, 0.49 * np.pi))
    lb_factor = np.clip(mu_v, mu_floor, 1.0) ** (-beta)
    aia_corr = aia / lb_factor[:, None]
    eq_mask = np.abs(np.rad2deg(lat)) <= 60.0
    vals = aia_corr[eq_mask]
    vals = vals[np.isfinite(vals) & (vals > 0)]
    i_qs = float(np.percentile(vals, 45))
    return aia_corr, i_qs, lb_factor


def periodic_connected_components(mask):
    """8-connected component labeling on (N_theta, N_phi) mask with EXACT periodic wraparound in phi."""
    struct8 = np.ones((3, 3), dtype=int)
    lbl, ncomp = label(mask, structure=struct8)
    if ncomp <= 1:
        return lbl, ncomp
    parent = np.arange(ncomp + 1)

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    def union(u, v):
        ru, rv = find(u), find(v)
        if ru != rv:
            if ru < rv:
                parent[rv] = ru
            else:
                parent[ru] = rv

    nt, _ = mask.shape
    for j in range(nt):
        u = lbl[j, 0]
        if u == 0:
            continue
        for dj in (-1, 0, 1):
            jj = j + dj
            if 0 <= jj < nt:
                v = lbl[jj, -1]
                if v > 0:
                    union(u, v)

    remap = np.zeros(ncomp + 1, dtype=int)
    nxt = 0
    for c in range(1, ncomp + 1):
        r = find(c)
        if remap[r] == 0:
            nxt += 1
            remap[r] = nxt
        remap[c] = remap[r]
    return remap[lbl], nxt


def periodic_dilate(mask, radius_px=5):
    """Binary dilation with exact periodic wraparound in longitude phi."""
    pad = radius_px
    padded = np.concatenate([mask[:, -pad:], mask, mask[:, :pad]], axis=1)
    y, x = np.ogrid[-pad : pad + 1, -pad : pad + 1]
    disk = (x * x + y * y) <= pad * pad
    dil = binary_dilation(padded, structure=disk)
    return dil[:, pad:-pad]


def ezseg_dual_threshold(aia_corr, i_qs, weights, seed_frac=0.32, outer_frac=0.52,
                         min_area_km2=0.0, max_lat_deg=90.0, th=None):
    """Caplan et al. (2016) / Heinemann et al. (2024) dual-threshold seeded region-growing CH mask."""
    seed_mask = np.isfinite(aia_corr) & (aia_corr < seed_frac * i_qs)
    outer_mask = np.isfinite(aia_corr) & (aia_corr < outer_frac * i_qs)
    if th is not None and max_lat_deg < 90.0:
        lat_deg = np.abs(90.0 - np.rad2deg(th))
        valid_lat = lat_deg <= max_lat_deg
        seed_mask &= valid_lat[:, None]
        outer_mask &= valid_lat[:, None]

    lbl, ncomp = periodic_connected_components(outer_mask)
    if ncomp == 0:
        return np.zeros_like(outer_mask, dtype=bool), np.zeros_like(lbl), 0

    r_sun_km = R_SUN_CM * 1e-5
    pix_area_km2 = (r_sun_km ** 2) * weights

    keep = np.zeros(ncomp + 1, dtype=bool)
    for c in range(1, ncomp + 1):
        cm = (lbl == c)
        if np.any(seed_mask & cm):
            if min_area_km2 <= 0.0 or np.sum(pix_area_km2[cm]) >= min_area_km2:
                keep[c] = True

    final_mask = keep[lbl]
    final_lbl, final_n = periodic_connected_components(final_mask)
    return final_mask, final_lbl, final_n


def compute_euv_ch_flux_estimator(br, weights, ch_lbl, n_holes):
    """Exact Heinemann et al. (2024) Eq. (1) coronal-hole flux estimator:
      Phi_EUV = sum_{i=1}^{n_holes} | int_{CH_i} B_r dA |   [in 10^14 Wb]
    """
    phi_abs_net = 0.0
    phi_uns_total = 0.0
    for c in range(1, n_holes + 1):
        cm = (ch_lbl == c)
        w_c = weights[cm]
        b_c = br[cm]
        f_signed = float(np.sum(b_c * w_c) * WB_PER_G_RSUN2 / 1e14)
        f_uns = float(np.sum(np.abs(b_c) * w_c) * WB_PER_G_RSUN2 / 1e14)
        phi_abs_net += abs(f_signed)
        phi_uns_total += f_uns
    mask = ch_lbl > 0
    return {
        "phi_euv_1e14Wb": float(phi_abs_net),
        "phi_euv_unsigned_1e14Wb": float(phi_uns_total),
        "area_frac": float(np.sum(weights[mask]) / (4.0 * np.pi)),
        "n_holes": int(n_holes),
    }
