#!/usr/bin/env python3
"""
Controlled resolution-degradation experiment explaining WHEN degrading from
SDO/HMI (0.5"/px, FWHM=1.0", sigma=8.0 G / Mod-L 6.0 G) to SOHO/MDI
(2.0"/px, FWHM=4.0", sigma=16.0 G) shifts the crossover flux Phi_c UPWARD
(~1.1e19 -> ~3.2e19 Mx, observed) vs DOWNWARD (as in unclustered mixed-polarity
sg2d baseline).

Also runs a clean interior-only (n0[j] > 1e-6) finite-difference verification
of exact_jacobian(m, n0) from 04_analytical_and_powerlaw_check.py.
"""
import importlib.util
import json
import os
import time
import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
CODE_DIR = os.path.join(ROOT, "submission/PC-008978/code")
DATA_DIR = os.path.join(ROOT, "submission/PC-008978/data")

spec2 = importlib.util.spec_from_file_location("sg02", os.path.join(CODE_DIR, "02_supergranule_2d_synth.py"))
sg02 = importlib.util.module_from_spec(spec2)
spec2.loader.exec_module(sg02)

L_BOX_KM = sg02.L_BOX_KM
KM_PER_ARCSEC = sg02.KM_PER_ARCSEC
BOX_FRAC = sg02.BOX_FRAC
extract = sg02.synthetic_magnetogram_extract
compute_metrics = sg02.compute_cycle_metrics


def make_clustered_snapshot(rng, is_max=False, anti_drop=0.30, ar_excess_frac=0.53,
                            cluster_mode="unipolar_rosette", cluster_sig_arcsec=1.6, n_per_cluster=4):
    """
    Generate balanced 2D quiet-Sun snapshot with known intrinsic crossover Phi_c_true = 1.0e19 Mx:
      - Antiphase weak network population: Phi in [3e17, 1.0e19] Mx, drops by anti_drop at solar max
      - In-phase strong population: Phi in [1.0e19, 1.2e20] Mx, rises so total flux matches ratio (1 + ar_excess_frac)
    cluster_mode:
      - 'uniform'          : random positions (mixed-polarity PSF cancellation dominates)
      - 'mixed_lane'       : both polarities share supergranular lane hubs (strong PSF cancellation)
      - 'unipolar_rosette' : same-polarity fragments cluster in unipolar rosettes of width cluster_sig_arcsec
                             (same-polarity PSF blending dominates -> shifts apparent Phi_c UPWARD!)
    """
    # Exact intrinsic flux spectrum (dN/dPhi ~ Phi^-1.85 below 1e19, Phi^-2.7 above 1e19)
    def sample_pop(n_tot, l10_lo, l10_hi, slope):
        u = rng.random(n_tot)
        p1, p2 = 10.0 ** l10_lo, 10.0 ** l10_hi
        g = slope + 1.0
        if abs(g) < 1e-6:
            return p1 * (p2 / p1) ** u
        return (p1 ** g + u * (p2 ** g - p1 ** g)) ** (1.0 / g)

    # Number of elements per 200"x200" patch (~1.1e23 Mx solar min)
    n_anti_min = 420
    n_inph_min = 30
    n_anti = int(round(n_anti_min * (1.0 - anti_drop if is_max else 1.0)))
    # Choose in-phase count so solar max total flux increases by ~ar_excess_frac (default 0.53 -> 1.53x!)
    n_inph = int(round(n_inph_min * (1.0 + 3.8 * ar_excess_frac if is_max else 1.0)))
    # Force even counts for exact polarity balance
    n_anti = (n_anti // 2) * 2
    n_inph = (n_inph // 2) * 2

    f_anti = sample_pop(n_anti, 17.6, 19.05, -1.75)
    f_inph = sample_pop(n_inph, 19.05, 20.6, -2.55)
    flx = np.concatenate([f_anti[:n_anti // 2], -f_anti[:n_anti // 2],
                          f_inph[:n_inph // 2], -f_inph[:n_inph // 2]])
    sgn = np.sign(flx)
    pos = np.zeros((len(flx), 2), dtype=np.float64)
    sig_km = cluster_sig_arcsec * KM_PER_ARCSEC

    if cluster_mode == "uniform":
        pos = rng.uniform(0.0, L_BOX_KM, size=(len(flx), 2))
    elif cluster_mode == "mixed_lane":
        n_hubs = 25
        hubs = rng.uniform(0.0, L_BOX_KM, size=(n_hubs, 2))
        hid = rng.integers(0, n_hubs, size=len(flx))
        pos = (hubs[hid] + rng.normal(0.0, sig_km * 1.5, size=(len(flx), 2))) % L_BOX_KM
    elif cluster_mode == "unipolar_rosette":
        # Separate + and - unipolar rosette centers separated across lanes
        for pol in (1.0, -1.0):
            idx = np.flatnonzero(sgn == pol)
            n_cl = max(1, int(round(len(idx) / n_per_cluster)))
            centers = rng.uniform(0.0, L_BOX_KM, size=(n_cl, 2))
            cid = np.arange(len(idx)) % n_cl
            pos[idx] = (centers[cid] + rng.normal(0.0, sig_km, size=(len(idx), 2))) % L_BOX_KM
    else:
        raise ValueError(cluster_mode)
    return pos, flx


def verify_jacobian_interior():
    spec4 = importlib.util.spec_from_file_location("an04", os.path.join(CODE_DIR, "04_analytical_and_powerlaw_check.py"))
    an04 = importlib.util.module_from_spec(spec4)
    spec4.loader.exec_module(an04)
    base_kw = dict(n_bins=80, phi_min=1e17, phi_max=1e22,
                   K0=1.2e-4, kernel_p=0.5, can_ratio=1.0,
                   nu_f0=0.40, gamma_f=0.35, phi_f_ref=1e19,
                   tau_diff0=35.0, phi_diff_ref=1.5e21, diff_p=0.5)
    m = an04.SmoluchowskiQS(**base_kw)
    S_ssd = m.make_source(4.0e22, 17.8, 0.35)
    n0, it0, res0 = an04.solve_steady_newton(m, S_ssd)
    J = an04.exact_jacobian(m, n0)
    errs = []
    tested = 0
    for j in range(m.N):
        if n0[j] <= 1e-6:
            continue
        eps = 1e-6
        dj = np.zeros(m.N)
        dj[j] = eps * n0[j]
        jcol_fd = (m.rhs(n0 + dj, S_ssd) - m.rhs(n0 - dj, S_ssd)) / (2.0 * dj[j])
        err = np.linalg.norm(J[:, j] - jcol_fd) / max(np.linalg.norm(jcol_fd), 1e-30)
        errs.append((j, float(m.phi[j]), float(err)))
        tested += 1
    max_e = max(e[2] for e in errs)
    worst = max(errs, key=lambda x: x[2])
    print(f"[JACOBIAN INTERIOR CHECK] tested={tested}/{m.N} bins (n0>1e-6), max_rel_err={max_e:.3e} (worst bin {worst[0]}, Phi={worst[1]:.2e})")
    return {"tested_bins": tested, "total_bins": m.N, "max_rel_err": max_e, "worst_phi_Mx": worst[1]}


def main():
    t0 = time.time()
    jac_chk = verify_jacobian_interior()

    edges = np.geomspace(3e17, 1.5e21, 23)
    instruments = [
        ("HMI_ModL", 0.5, 1.0, 6.0, 5),   # post-April 2016 Noble+2026 (5.974 G)
        ("HMI_pre",  0.5, 1.0, 8.0, 5),   # pre-April 2016 Noble+2026 (7.993 G)
        ("MDI",      2.0, 4.0, 16.0, 3),  # SOHO/MDI 2"/px
    ]
    cases = [
        ("uniform_1.5x",          "uniform",          1.6, 0.53, 1),
        ("mixed_lane_1.5x",       "mixed_lane",       1.6, 0.53, 4),
        ("rosette_sig1.2_c4_1.5", "unipolar_rosette", 1.2, 0.53, 4),
        ("rosette_sig1.6_c6_1.5", "unipolar_rosette", 1.6, 0.53, 6),
        ("rosette_sig1.6_c6_3.0", "unipolar_rosette", 1.6, 2.00, 6),
    ]
    n_snaps = 30
    rng = np.random.default_rng(2026)
    rows = []
    print("\n=== Controlled Resolution-Shift Experiment (intrinsic Phi_c = 1.12e19 Mx, anti_drop=-30%) ===")
    for cname, mode, sig_a, ar_ex, npc in cases:
        out = {"true": ([], [])}
        for iname, *_ in instruments:
            out[iname] = ([], [])
        for s in range(n_snaps):
            for im, is_max in [(0, False), (1, True)]:
                pos, flx = make_clustered_snapshot(rng, is_max=is_max, anti_drop=0.30,
                                                   ar_excess_frac=ar_ex, cluster_mode=mode,
                                                   cluster_sig_arcsec=sig_a, n_per_cluster=npc)
                out["true"][im].append(np.abs(flx))
                for iname, px, fwhm, noi, mp in instruments:
                    _, ff = extract(pos, flx, rng, pix_arcsec=px, fwhm_arcsec=fwhm,
                                    noise_G=noi, clump_sig=3.0, growth_sig=2.0, min_pix=mp, sub_arcsec=0.25)
                    out[iname][im].append(ff)
        line = f"  {cname:22s}:"
        for k in ["true", "HMI_ModL", "HMI_pre", "MDI"]:
            met = compute_metrics(out[k][0], out[k][1], edges)
            rows.append({
                "case": cname, "mode": mode, "sig_arcsec": sig_a, "ar_excess": ar_ex, "n_per_cluster": npc,
                "inst": k, "phi_c_Mx": met["phi_c_Mx"], "anti_chg_pct": met["anti_chg_pct"],
                "inph_chg_pct": met["inph_chg_pct"], "tot_min_1e23": met["tot_min_1e23"],
                "tot_max_1e23": met["tot_max_1e23"], "cnt_min": met["cnt_min"], "cnt_max": met["cnt_max"],
            })
            line += f" {k}={met['phi_c_Mx']:.2e}({met['anti_chg_pct']:+.0f}%)"
        print(line, flush=True)

    pd.DataFrame(rows).to_csv(os.path.join(DATA_DIR, "resolution_shift_test.csv"), index=False)

    # Update analytical_summary.json with clean interior Jacobian FD error
    asum_path = os.path.join(DATA_DIR, "analytical_summary.json")
    if os.path.exists(asum_path):
        asum = json.load(open(asum_path))
        asum["jacobian_interior_fd_check"] = jac_chk
        with open(asum_path, "w") as f:
            json.dump(asum, f, indent=2)
    print(f"Done in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
