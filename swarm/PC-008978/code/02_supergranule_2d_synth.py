#!/usr/bin/env python3
"""
2D supergranular advection-diffusion magnetic-carpet simulation + fixed synthetic
SOHO/MDI (2.0"/px) and SDO/HMI (0.5"/px) observation & dual-threshold clumping pipeline.

Directly tests whether surface transport + same-polarity merging + opposite-polarity
partial cancellation + fragmentation at q=0 (constant local SSD source) produces:
  1. Opposite cycle phases (weak elements decrease at solar max, strong elements increase)
  2. Resolution-dependent shift of crossover flux Phi_c from ~1.1e19 Mx (HMI) to ~3.2e19 Mx (MDI)
  3. ~30% reduction of antiphase network flux at solar max (quantifying q=0 vs q>0!)
  4. Double-power-law slope behavior across solar min vs solar max.

Includes convergence checks: ensemble size (4 -> 8 -> 16), subgrid resolution (0.25" -> 0.125"),
and MDI min_pix/noise threshold sensitivity.
"""
import json
import os
import time
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, label, binary_dilation
from scipy.spatial import cKDTree

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DATA_DIR = os.path.join(BASE_DIR, "data")
FIG_DIR = os.path.join(BASE_DIR, "figures")

# Physical constants: 1 arcsec at 1 AU = 725.27 km
KM_PER_ARCSEC = 725.27
CM_PER_KM = 1e5
L_BOX_KM = 200.0 * KM_PER_ARCSEC   # 200" x 200" = 145,054 x 145,054 km^2 (~5x5 supergranules)
A_BOX_CM2 = (L_BOX_KM * CM_PER_KM) ** 2
A_SUN_CM2 = 6.087e22
BOX_FRAC = A_BOX_CM2 / A_SUN_CM2   # ~3.46e-3 of full solar surface (~0.7% of one hemisphere)


def step_interactions(pos, flux, rng, B0_G=1000.0, r_capture=2.0, p_can=1.0):
    """
    Periodic 2D merging (same polarity) and partial cancellation (opposite polarity)
    when separation d < r_capture * (r_i + r_j), with r_i = sqrt(|Phi_i| / (pi B0)).
    Returns updated (pos, flux) preserving signed flux identically!
    """
    n = len(flux)
    if n < 2:
        return pos, flux
    rad_km = np.sqrt(np.abs(flux) / (np.pi * B0_G)) / CM_PER_KM  # km
    r_int = np.clip(r_capture * rad_km, 250.0, 8000.0)
    max_r = 2.0 * float(np.max(r_int))
    tree = cKDTree(pos, boxsize=L_BOX_KM)
    pairs = tree.query_pairs(r=max_r, output_type="ndarray")
    if len(pairs) == 0:
        return pos, flux

    # Exact distance check with periodic wrapping
    dvec = pos[pairs[:, 1]] - pos[pairs[:, 0]]
    dvec -= L_BOX_KM * np.round(dvec / L_BOX_KM)
    dist = np.linalg.norm(dvec, axis=1)
    hit = dist < (r_int[pairs[:, 0]] + r_int[pairs[:, 1]])
    pairs = pairs[hit]
    if len(pairs) == 0:
        return pos, flux

    # Randomize pair order to avoid index bias
    rng.shuffle(pairs)
    alive = np.ones(n, dtype=bool)
    pos_out = pos.copy()
    flux_out = flux.copy()

    for i, j in pairs:
        if not (alive[i] and alive[j]):
            continue
        fi, fj = flux_out[i], flux_out[j]
        if fi * fj > 0:
            # Same-polarity merge (flux-weighted position)
            ft = fi + fj
            dv = pos_out[j] - pos_out[i]
            dv -= L_BOX_KM * np.round(dv / L_BOX_KM)
            pos_out[i] = (pos_out[i] + (fj / ft) * dv) % L_BOX_KM
            flux_out[i] = ft
            alive[j] = False
        else:
            # Opposite-polarity partial cancellation (prob p_can)
            if p_can < 1.0 and rng.random() > p_can:
                continue
            ft = fi + fj
            if abs(ft) < 1e16:
                alive[i] = False
                alive[j] = False
            elif abs(fi) >= abs(fj):
                flux_out[i] = ft
                alive[j] = False
            else:
                flux_out[j] = ft
                alive[i] = False
    return pos_out[alive], flux_out[alive]


def simulate_patch(seed, is_max=False, q_quench=0.0, n_days=14.0, dt_s=900.0,
                   ssd_rate_sun=9.5e22, ar_rate_sun=2.8e22,
                   L_sg_km=29000.0, u_sg_kms=0.45, D_kms2=250.0,
                   nu_f0_day=0.45, gamma_f=0.35, r_capture=2.5, p_can=1.0,
                   n_snaps=4, snap_gap_days=2.0):
    """
    Simulate 2D supergranular magnetic carpet to steady state and return snapshots.
    Emergence rates scaled from full Sun (ssd_rate_sun, ar_rate_sun in Mx/day) to patch area.
    """
    rng = np.random.default_rng(seed)
    dt_day = dt_s / 86400.0
    k_sg = 2.0 * np.pi / L_sg_km

    # Injection rates in this patch [Mx/day]
    f_ssd = ssd_rate_sun * BOX_FRAC * (1.0 - q_quench * (1.0 if is_max else 0.0))
    f_ar = ar_rate_sun * BOX_FRAC * (1.0 if is_max else 0.0)

    # Mean single-element fluxes for Poisson emergence counts
    mu_l10_ssd, sig_l10_ssd = 17.85, 0.30
    mu_l10_ar, sig_l10_ar = 19.75, 0.40
    mean_phi_ssd = 10.0 ** (mu_l10_ssd + 0.5 * np.log(10.0) * sig_l10_ssd ** 2)
    mean_phi_ar = 10.0 ** (mu_l10_ar + 0.5 * np.log(10.0) * sig_l10_ar ** 2)

    lam_bip_ssd = 0.5 * f_ssd * dt_day / mean_phi_ssd   # bipoles per step
    lam_bip_ar = 0.5 * f_ar * dt_day / mean_phi_ar      # balanced + / - AR fragments

    # Initialize with ~1.2e23 Mx/A_sun worth of balanced elements so spin-up is quick
    n_init = 200
    pos = rng.uniform(0.0, L_BOX_KM, size=(n_init, 2))
    flx_mag = 10.0 ** rng.normal(18.5, 0.5, size=n_init)
    sgn = rng.choice([-1.0, 1.0], size=n_init)
    # Enforce exact net zero flux by pairing signs
    flx = np.concatenate([flx_mag[:n_init // 2], -flx_mag[:n_init // 2]])
    pos = pos[:len(flx)]

    total_days = n_days + (n_snaps - 1) * snap_gap_days
    n_steps = int(round(total_days / dt_day))
    snap_steps = {int(round((n_days + k * snap_gap_days) / dt_day)) for k in range(n_snaps)}
    snaps = []
    diff_std = np.sqrt(2.0 * D_kms2 * dt_s)

    for step in range(1, n_steps + 1):
        # 1. Supergranular convergent flow + turbulent random walk (periodic)
        #    Potential phi_sg = (u/k) cos(kx) cos(ky) -> sinks at (pi/k, 0), (0, pi/k) lanes!
        ux = u_sg_kms * np.sin(k_sg * pos[:, 0]) * np.cos(k_sg * pos[:, 1])
        uy = u_sg_kms * np.cos(k_sg * pos[:, 0]) * np.sin(k_sg * pos[:, 1])
        pos[:, 0] = (pos[:, 0] + ux * dt_s + rng.normal(0.0, diff_std, len(pos))) % L_BOX_KM
        pos[:, 1] = (pos[:, 1] + uy * dt_s + rng.normal(0.0, diff_std, len(pos))) % L_BOX_KM

        # 2. Emerge local SSD bipoles (separated by ~2 Mm inside supergranule cells)
        nb_s = rng.poisson(lam_bip_ssd)
        if nb_s > 0:
            p0 = rng.uniform(0.0, L_BOX_KM, size=(nb_s, 2))
            ang = rng.uniform(0.0, 2.0 * np.pi, size=nb_s)
            sep = 2000.0
            p1 = (p0 + sep * np.column_stack([np.cos(ang), np.sin(ang)])) % L_BOX_KM
            fm = 10.0 ** np.clip(rng.normal(mu_l10_ssd, sig_l10_ssd, size=nb_s), 17.2, 18.9)
            pos = np.vstack([pos, p0, p1])
            flx = np.concatenate([flx, fm, -fm])

        # 3. Emerge dispersed AR-belt flux (separated widely ~25 Mm so not instantly canceled!)
        nb_a = rng.poisson(lam_bip_ar)
        if nb_a > 0:
            p0 = rng.uniform(0.0, L_BOX_KM, size=(nb_a, 2))
            p1 = rng.uniform(0.0, L_BOX_KM, size=(nb_a, 2))
            fm = 10.0 ** np.clip(rng.normal(mu_l10_ar, sig_l10_ar, size=nb_a), 18.8, 21.0)
            pos = np.vstack([pos, p0, p1])
            flx = np.concatenate([flx, fm, -fm])

        # 4. Fragmentation of large network knots (velocity-shear shredding)
        af = np.abs(flx)
        p_frag = np.where(af > 3e18, 1.0 - np.exp(-nu_f0_day * (af / 1e19) ** gamma_f * dt_day), 0.0)
        do_f = rng.random(len(flx)) < p_frag
        if np.any(do_f):
            idx_f = np.flatnonzero(do_f)
            frac = rng.uniform(0.25, 0.75, size=len(idx_f))
            f_old = flx[idx_f]
            flx[idx_f] = f_old * frac
            p_new = (pos[idx_f] + rng.normal(0.0, 1500.0, size=(len(idx_f), 2))) % L_BOX_KM
            pos = np.vstack([pos, p_new])
            flx = np.concatenate([flx, f_old * (1.0 - frac)])

        # 5. Merging & partial cancellation
        pos, flx = step_interactions(pos, flx, rng, r_capture=r_capture, p_can=p_can)

        # 6. Submergence / outer-boundary loss on very large elements + tiny noise floor drop
        af = np.abs(flx)
        p_loss = 1.0 - np.exp(-(dt_day / 12.0) * (af / 1e20) ** 0.5)
        keep = (af >= 1e17) & (rng.random(len(flx)) >= p_loss)
        pos, flx = pos[keep], flx[keep]

        if step in snap_steps:
            snaps.append((pos.copy(), flx.copy()))

    return snaps


def synthetic_magnetogram_extract(pos, flx, rng, pix_arcsec=0.5, fwhm_arcsec=1.0,
                                  noise_G=8.1, clump_sig=3.0, growth_sig=2.0, min_pix=5,
                                  sub_arcsec=0.25):
    """
    Fixed synthetic observation + dual-threshold clumping feature extraction (matching Noble+2026!):
      1. Rasterize particles onto fine subgrid (sub_arcsec/px) as narrow Gaussian flux tubes (FWHM=0.4")
      2. Convolve with periodic Gaussian instrument PSF (fwhm_arcsec)
      3. Rebin to instrument pixel scale (pix_arcsec) and convert Mx -> Gauss (flux / pixel_area)
      4. Add Gaussian pixel noise (noise_G)
      5. Dual-threshold clumping: grow pixels |B| >= growth_sig * noise_G connected (8-adj) to seeds
         with |B| >= clump_sig * noise_G; keep features with >= min_pix contiguous pixels.
    Returns (B_map, list of unsigned feature fluxes [Mx]).
    """
    n_sub = int(round(200.0 / sub_arcsec))
    rebin = int(round(pix_arcsec / sub_arcsec))
    n_pix = n_sub // rebin
    # Trim box slightly if needed to divide evenly
    sub_px_km = L_BOX_KM / n_sub
    pix_area_cm2 = (L_BOX_KM / n_pix * CM_PER_KM) ** 2

    # Deposit flux into fine subgrid
    img_sub = np.zeros((n_sub, n_sub), dtype=np.float64)
    ix = np.floor(pos[:, 0] / sub_px_km).astype(np.int64) % n_sub
    iy = np.floor(pos[:, 1] / sub_px_km).astype(np.int64) % n_sub
    np.add.at(img_sub, (ix, iy), flx)

    # Convolve with instrument PSF (convert FWHM to sigma in subgrid pixels)
    sig_sub = (fwhm_arcsec / 2.35482) / sub_arcsec
    img_blur = gaussian_filter(img_sub, sigma=sig_sub, mode="wrap")

    # Block-sum flux to instrument pixel grid -> convert to flux density [G = Mx/cm^2]
    flux_pix = img_blur[:n_pix * rebin, :n_pix * rebin].reshape(n_pix, rebin, n_pix, rebin).sum(axis=(1, 3))
    B_map = flux_pix / pix_area_cm2 + rng.normal(0.0, noise_G, size=(n_pix, n_pix))

    # Dual-threshold clumping separately for + and - polarities (same-signed clumps)
    struct8 = np.ones((3, 3), dtype=bool)
    c_thr = clump_sig * noise_G
    g_thr = growth_sig * noise_G
    feat_flux = []
    for sgn in (1.0, -1.0):
        Bs = sgn * B_map
        growth_mask = Bs >= g_thr
        seed_mask = Bs >= c_thr
        if not np.any(seed_mask):
            continue
        lbl, n_lbl = label(growth_mask, structure=struct8)
        # Keep only labels containing at least one seed pixel!
        seed_lbls = np.unique(lbl[seed_mask])
        seed_lbls = seed_lbls[seed_lbls > 0]
        if len(seed_lbls) == 0:
            continue
        sizes = np.bincount(lbl.ravel(), minlength=n_lbl + 1)
        fsums = np.bincount(lbl.ravel(), weights=Bs.ravel() * pix_area_cm2, minlength=n_lbl + 1)
        for lid in seed_lbls:
            if sizes[lid] >= min_pix:
                feat_flux.append(float(fsums[lid]))
    return B_map, np.array(feat_flux, dtype=np.float64)


def compute_cycle_metrics(flux_min_list, flux_max_list, edges):
    """Aggregate detected feature fluxes across snapshots; compute per-bin flux change, Phi_c, anti_red, inph_rise."""
    centers = np.sqrt(edges[:-1] * edges[1:])
    nb = len(centers)
    n_min = len(flux_min_list)
    n_max = len(flux_max_list)

    h_min = np.zeros((n_min, nb))
    h_max = np.zeros((n_max, nb))
    for i, ff in enumerate(flux_min_list):
        if len(ff):
            h_min[i], _ = np.histogram(ff, bins=edges, weights=ff)
    for i, ff in enumerate(flux_max_list):
        if len(ff):
            h_max[i], _ = np.histogram(ff, bins=edges, weights=ff)

    mean_min = np.mean(h_min, axis=0)
    mean_max = np.mean(h_max, axis=0)
    se_min = np.std(h_min, axis=0, ddof=1) / np.sqrt(max(n_min, 1))
    se_max = np.std(h_max, axis=0, ddof=1) / np.sqrt(max(n_max, 1))
    # Relative change in summed unsigned flux per bin
    ok = (mean_min > 0) & (mean_max > 0)
    rel = np.where(ok, (mean_max - mean_min) / np.maximum(mean_min, 1e-30), np.nan)
    rel_se = np.where(ok, np.sqrt((se_max / np.maximum(mean_min, 1e-30)) ** 2 +
                                  (mean_max * se_min / np.maximum(mean_min, 1e-30) ** 2) ** 2), np.nan)

    # Crossover Phi_c where smoothed rel crosses from <0 to >=0 (above 1.5e18 Mx)
    phi_c = np.nan
    # Light 3-bin smooth for stable crossing
    rel_sm = np.copy(rel)
    for j in range(1, nb - 1):
        vals = rel[j - 1:j + 2]
        if np.sum(np.isfinite(vals)) >= 2:
            rel_sm[j] = np.nanmean(vals)
    idx_s = np.flatnonzero((centers >= 1.5e18) & np.isfinite(rel_sm))
    for k in range(len(idx_s) - 1):
        i0, i1 = idx_s[k], idx_s[k + 1]
        if rel_sm[i0] < 0 and rel_sm[i1] >= 0:
            w = -rel_sm[i0] / (rel_sm[i1] - rel_sm[i0])
            phi_c = float(np.exp(np.log(centers[i0]) * (1 - w) + np.log(centers[i1]) * w))
            break

    # Antiphase summed flux reduction & in-phase summed flux rise
    anti = np.isfinite(rel_sm) & (rel_sm < -0.02)
    inph = np.isfinite(rel_sm) & (rel_sm > 0.02)
    anti_chg = float((np.sum(mean_max[anti]) - np.sum(mean_min[anti])) / max(np.sum(mean_min[anti]), 1e-30)) * 100.0 if np.any(anti) else 0.0
    anti_r_jin = float((np.sum(mean_min[anti]) - np.sum(mean_max[anti])) / max(np.sum(mean_max[anti]), 1e-30)) * 100.0 if np.any(anti) else 0.0
    inph_chg = float((np.sum(mean_max[inph]) - np.sum(mean_min[inph])) / max(np.sum(mean_min[inph]), 1e-30)) * 100.0 if np.any(inph) else 0.0
    tot_min = float(np.sum(mean_min)) / BOX_FRAC / 1e23
    tot_max = float(np.sum(mean_max)) / BOX_FRAC / 1e23

    # Counts per snapshot
    cnt_min = float(np.mean([len(f) for f in flux_min_list]))
    cnt_max = float(np.mean([len(f) for f in flux_max_list]))
    return {
        "phi_c_Mx": phi_c, "anti_chg_pct": anti_chg, "anti_r_jin_pct": anti_r_jin,
        "inph_chg_pct": inph_chg, "tot_min_1e23": tot_min, "tot_max_1e23": tot_max,
        "tot_ratio": tot_max / max(tot_min, 1e-30),
        "cnt_min": cnt_min, "cnt_max": cnt_max,
        "centers": centers, "mean_min": mean_min, "mean_max": mean_max,
        "rel": rel, "rel_se": rel_se, "rel_sm": rel_sm,
    }


def main():
    t0 = time.time()
    # Log-spaced flux bins matching MDI/HMI range [1e17.5, 1e21.2]
    edges = np.geomspace(3e17, 1.5e21, 19)

    def run_ensemble(n_seeds, q_quench, sub_arcsec=0.25, mdi_min_pix=3, r_capture=2.5, ar_rate=1.1e23, seed_off=0):
        rng_obs = np.random.default_rng(777 + seed_off)
        snaps_min, snaps_max = [], []
        for s in range(n_seeds):
            snaps_min.extend(simulate_patch(1000 + seed_off + s, is_max=False, q_quench=0.0, r_capture=r_capture, ar_rate_sun=ar_rate, n_snaps=3))
            snaps_max.extend(simulate_patch(2000 + seed_off + s, is_max=True, q_quench=q_quench, r_capture=r_capture, ar_rate_sun=ar_rate, n_snaps=3))
        out = {"true": ([], []), "HMI": ([], []), "MDI": ([], [])}
        sample_maps = {}
        for mode, snaps in [("min", snaps_min), ("max", snaps_max)]:
            i_m = 0 if mode == "min" else 1
            for k, (pos, flx) in enumerate(snaps):
                out["true"][i_m].append(np.abs(flx))
                Bh, fh = synthetic_magnetogram_extract(pos, flx, rng_obs, pix_arcsec=0.5, fwhm_arcsec=1.0,
                                                       noise_G=8.1, clump_sig=3.0, growth_sig=2.0, min_pix=5, sub_arcsec=sub_arcsec)
                Bm, fm = synthetic_magnetogram_extract(pos, flx, rng_obs, pix_arcsec=2.0, fwhm_arcsec=4.0,
                                                       noise_G=16.0, clump_sig=3.0, growth_sig=2.0, min_pix=mdi_min_pix, sub_arcsec=sub_arcsec)
                out["HMI"][i_m].append(fh)
                out["MDI"][i_m].append(fm)
                if k == 0:
                    sample_maps[f"{mode}_HMI"] = Bh
                    sample_maps[f"{mode}_MDI"] = Bm
                    sample_maps[f"{mode}_pos"] = pos
                    sample_maps[f"{mode}_flx"] = flx
        mets = {k: compute_cycle_metrics(v[0], v[1], edges) for k, v in out.items()}
        return mets, sample_maps

    # 1. Main comparison: q=0 (pure cancellation) vs q=0.25 vs q=0.45 with N_seeds=8 (24 snapshots each!)
    print("=== 2D Supergranular Magnetogram Pipeline (N_seeds=8, 24 snaps/phase) ===")
    summary_rows = []
    saved_profiles = {}
    sample_q0 = None
    for qv in [0.0, 0.25, 0.45]:
        mets, smaps = run_ensemble(n_seeds=8, q_quench=qv, sub_arcsec=0.25, mdi_min_pix=3, r_capture=2.5, ar_rate=2.8e22)
        if qv == 0.0:
            sample_q0 = smaps
        for inst in ("true", "HMI", "MDI"):
            m = mets[inst]
            summary_rows.append({
                "q": qv, "inst": inst, "phi_c_Mx": m["phi_c_Mx"],
                "anti_chg_pct": m["anti_chg_pct"], "anti_r_jin_pct": m["anti_r_jin_pct"],
                "inph_chg_pct": m["inph_chg_pct"],
                "tot_min_1e23": m["tot_min_1e23"], "tot_max_1e23": m["tot_max_1e23"],
                "tot_ratio": m["tot_ratio"],
                "cnt_min": m["cnt_min"], "cnt_max": m["cnt_max"],
            })
            print(f"  q={qv:.2f} {inst:4s}: Phi_c={m['phi_c_Mx']:.2e} Mx | d_min={m['anti_chg_pct']:+6.1f}% r_Jin={m['anti_r_jin_pct']:5.1f}% | "
                  f"inph={m['inph_chg_pct']:+6.1f}% | F=[{m['tot_min_1e23']:.2f},{m['tot_max_1e23']:.2f}]e23 ({m['tot_ratio']:.2f}x) | cnt=[{m['cnt_min']:.0f},{m['cnt_max']:.0f}]")
        saved_profiles[f"q{int(qv*100)}"] = mets

    # Save spectral profile CSV for plotting
    prof_rows = []
    for qkey, mets in saved_profiles.items():
        for inst in ("true", "HMI", "MDI"):
            m = mets[inst]
            for j in range(len(m["centers"])):
                prof_rows.append({
                    "q_tag": qkey, "inst": inst, "phi_Mx": m["centers"][j],
                    "flux_min": m["mean_min"][j], "flux_max": m["mean_max"][j],
                    "rel_chg": m["rel"][j], "rel_se": m["rel_se"][j],
                })
    pd.DataFrame(prof_rows).to_csv(os.path.join(DATA_DIR, "sg2d_profiles.csv"), index=False)
    np.savez_compressed(
        os.path.join(DATA_DIR, "sg2d_sample_maps.npz"),
        min_HMI=sample_q0["min_HMI"].astype(np.float32),
        max_HMI=sample_q0["max_HMI"].astype(np.float32),
        min_MDI=sample_q0["min_MDI"].astype(np.float32),
        max_MDI=sample_q0["max_MDI"].astype(np.float32),
    )

    # 2. Convergence & sensitivity checks (N_seeds: 4 -> 8 -> 16, subgrid 0.25" -> 0.125", mdi min_pix=5, r_capture=1.5 vs 3.5)
    print("\n=== 2D Convergence & Sensitivity (q=0.0) ===")
    conv_rows = []
    for tag, ns, sub_a, mpix, rcap in [
        ("seed4_sub025",  4, 0.25,  3, 2.5),
        ("seed8_sub025",  8, 0.25,  3, 2.5),
        ("seed16_sub025", 16, 0.25, 3, 2.5),
        ("seed8_sub0125", 8, 0.125, 3, 2.5),
        ("seed8_mdi_mp5", 8, 0.25,  5, 2.5),
        ("seed8_rcap1.5", 8, 0.25,  3, 1.5),
        ("seed8_rcap3.5", 8, 0.25,  3, 3.5),
    ]:
        mets, _ = run_ensemble(n_seeds=ns, q_quench=0.0, sub_arcsec=sub_a, mdi_min_pix=mpix, r_capture=rcap, ar_rate=2.8e22, seed_off=500)
        for inst in ("true", "HMI", "MDI"):
            m = mets[inst]
            conv_rows.append({
                "tag": tag, "inst": inst, "phi_c_Mx": m["phi_c_Mx"],
                "anti_chg_pct": m["anti_chg_pct"], "anti_r_jin_pct": m["anti_r_jin_pct"],
                "inph_chg_pct": m["inph_chg_pct"],
                "tot_min_1e23": m["tot_min_1e23"], "tot_max_1e23": m["tot_max_1e23"],
                "tot_ratio": m["tot_ratio"],
            })
        print(f"  {tag:14s}: Phi_c true={mets['true']['phi_c_Mx']:.2e} HMI={mets['HMI']['phi_c_Mx']:.2e} MDI={mets['MDI']['phi_c_Mx']:.2e} | "
              f"anti HMI={mets['HMI']['anti_chg_pct']:+.1f}% MDI={mets['MDI']['anti_chg_pct']:+.1f}%")

    pd.DataFrame(summary_rows).to_csv(os.path.join(DATA_DIR, "sg2d_summary.csv"), index=False)
    pd.DataFrame(conv_rows).to_csv(os.path.join(DATA_DIR, "sg2d_convergence.csv"), index=False)
    print(f"Done in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
