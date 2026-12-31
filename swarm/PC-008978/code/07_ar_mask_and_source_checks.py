#!/usr/bin/env python3
"""
Supplementary reproducibility checks for the PC-008978 active-region exclusion analysis:
  1. Exact analytical (120 G, >=80 px) HMI mask threshold for axisymmetric Gaussian magnetic
     structures: A_120(Phi, B_pk) = (Phi / B_pk) * ln(B_pk / 120 G) <= Phi / (e * 120 G),
     linking survival at Jin et al. (2026)'s 4.2e20 Mx ceiling to supergranule-scale widths.
  2. High-resolution PDE grid convergence (N = 40 -> 80 -> 160) directly at the AR-excluded
     HMI-matched raw-monthly solution (Phi <= 4.2e20 Mx, far = 1.0, q = 0 / 0.134 / 0.050).
  3. AR dispersal source-spectrum sensitivity (Gaussian mu_ar = 19.6, 20.1, 20.6 and
     power-law S_AR ~ Phi^-1.9, plus combined power-law SSD+AR) under uncut, 4.2e20,
     3.0e20, and 1.0e20 Mx active-region cuts.
  4. Non-circular 2D synthetic HMI test applying Jin et al. (2026)'s literal (|B| >= 120 G,
     >= 80 px) AR mask and (|B| >= 8.1 G, >= 9 px) QR extractor directly to 400"x400"
     magnetograms sampled from the PDE's Cycle 25 solar-min/max spectra (far=1.0, q=0)
     under monotonic field-flux scaling laws B_eff(Phi) (zero hardcoding at 4.2e20 Mx).
"""
from concurrent.futures import ProcessPoolExecutor
import importlib.util
import os
import time
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, label

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
CODE_DIR = os.path.join(BASE_DIR, "code")
DATA_DIR = os.path.join(BASE_DIR, "data")

spec1 = importlib.util.spec_from_file_location("s01", os.path.join(CODE_DIR, "01_smoluchowski_model.py"))
s01 = importlib.util.module_from_spec(spec1)
spec1.loader.exec_module(s01)

spec6 = importlib.util.spec_from_file_location("s06", os.path.join(CODE_DIR, "06_robustness_checks.py"))
s06 = importlib.util.module_from_spec(spec6)
spec6.loader.exec_module(s06)

BASE_KW = dict(n_bins=80, phi_min=1e17, phi_max=1e22, K0=1.2e-4, kernel_p=0.5, can_ratio=1.0,
               nu_f0=0.40, gamma_f=0.35, phi_f_ref=1e19, tau_diff0=35.0, phi_diff_ref=1.5e21, diff_p=0.5)
F_SSD = 4.0e22


def _source_worker(args):
    ar_tag, far, qv, acts_u = args
    m = s01.SmoluchowskiQS(**BASE_KW)
    if ar_tag == "pl_both_m1.75_m1.9":
        Ss = m.make_source(F_SSD, 17.1, 18.6, power_slope=-1.75)
        Sa = m.make_source(F_SSD * far, 19.3, 21.8, power_slope=-1.9)
    elif ar_tag == "pl_ar_m1.9":
        Ss = m.make_source(F_SSD, 17.8, 0.35)
        Sa = m.make_source(F_SSD * far, 19.3, 21.8, power_slope=-1.9)
    else:
        mu = float(ar_tag.split("_")[1])
        Ss = m.make_source(F_SSD, 17.8, 0.35)
        Sa = m.make_source(F_SSD * far, mu, 0.45)
    sn = s01.run_cycle_cn(m, Ss, Sa, acts_u, q_quench=qv, b_sat=0.8, nsub=6)
    return ar_tag, far, qv, sn


def main():
    t0 = time.time()
    n_workers = min(2, os.cpu_count() or 1)
    silso = s01.load_silso()
    acts_m = silso["act_raw"].to_numpy()
    m_hmi = (((silso["yr"] > 2010) | ((silso["yr"] == 2010) & (silso["mo"] >= 4))) &
             ((silso["yr"] < 2025) | ((silso["yr"] == 2025) & (silso["mo"] <= 6)))).to_numpy()
    m_c24 = (((silso["yr"] > 2010) | ((silso["yr"] == 2010) & (silso["mo"] >= 4))) &
             ((silso["yr"] < 2019) | ((silso["yr"] == 2019) & (silso["mo"] <= 12)))).to_numpy()
    m_c25 = (((silso["yr"] > 2019) | ((silso["yr"] == 2019) & (silso["mo"] >= 12))) &
             ((silso["yr"] < 2025) | ((silso["yr"] == 2025) & (silso["mo"] <= 6)))).to_numpy()

    # 1. Exact analytical Gaussian (120 G, >=80 px) HMI mask criterion
    km_per_arcsec = 725.27
    cm_per_km = 1e5
    pix_area_cm2 = (0.5 * km_per_arcsec * cm_per_km) ** 2
    A_80 = 80.0 * pix_area_cm2
    phi_min_gauss = float(np.e * 120.0 * A_80)
    print(f"[1. EXACT GAUSSIAN (120 G, 80 px) MASK CRITERION] Phi_min = e * 120 G * A_80 = {phi_min_gauss:.3e} Mx")
    g_rows = []
    bs_lo = np.geomspace(120.001, 326.193, 6000)
    bs_hi = np.geomspace(326.193, 1.0e5, 6000)
    for phi in [3.5e19, 5.0e19, 1.0e20, 2.0e20, 3.0e20, 4.2e20, 6.0e20, 1.0e21]:
        b_lo = float(bs_lo[np.argmin(np.abs((phi / bs_lo) * np.log(bs_lo / 120.0) - A_80))])
        b_hi = float(bs_hi[np.argmin(np.abs((phi / bs_hi) * np.log(bs_hi / 120.0) - A_80))])
        fwhm_min_as = float(2.35482 * np.sqrt(phi / (2.0 * np.pi * b_lo)) / cm_per_km / km_per_arcsec)
        g_rows.append({
            "phi_Mx": phi, "phi_min_any_gauss_Mx": phi_min_gauss,
            "B_pk_masked_lo_G": b_lo, "B_pk_masked_hi_G": b_hi,
            "diffuse_survival_fwhm_min_arcsec": fwhm_min_as,
            "diffuse_survival_fwhm_min_Mm": fwhm_min_as * km_per_arcsec / 1000.0,
        })
        print(f"  Phi={phi:.1e}: masked for B_pk in [{b_lo:6.1f}, {b_hi:7.0f}] G; diffuse survival needs FWHM > {fwhm_min_as:4.1f}\" ({fwhm_min_as*km_per_arcsec/1000:.1f} Mm)")
    pd.DataFrame(g_rows).to_csv(os.path.join(DATA_DIR, "robustness_gaussian_mask_exact.csv"), index=False)

    # 2. Direct N=40 -> 80 -> 160 grid convergence at the AR-excluded HMI match (raw_monthly, far=1.0)
    print("\n[2. N=40 -> 80 -> 160 CONVERGENCE AT AR-EXCLUDED HMI MATCH (raw_monthly, far=1.0, Phi <= 4.2e20 Mx)]:", flush=True)
    conv_rows = []
    for nb in [40, 80, 160]:
        kw = dict(BASE_KW); kw["n_bins"] = nb
        mn = s01.SmoluchowskiQS(**kw)
        Ss = mn.make_source(F_SSD, 17.8, 0.35)
        Sa = mn.make_source(F_SSD * 1.0, 20.1, 0.45)
        rec = {"n_bins": nb}
        for qv, tag in [(0.0, "q0"), (0.134, "qC24"), (0.050, "qC25")]:
            sn = s01.run_cycle_cn(mn, Ss, Sa, acts_m, q_quench=qv, b_sat=0.8, nsub=8)
            sh = s01.window_metrics(mn, sn, acts_m, m_hmi, phi_qr_max=4.2e20)
            s24 = s01.window_metrics(mn, sn, acts_m, m_c24, anti_bins_ref=sh["bins"], phi_qr_max=4.2e20)
            s25 = s01.window_metrics(mn, sn, acts_m, m_c25, anti_bins_ref=sh["bins"], phi_qr_max=4.2e20)
            if tag == "q0":
                rec["phi_c_hmi_Mx"] = sh["phi_c"]
                rec["c24_dmin_q0_pct"] = s24["anti_ext_dmin_pct"]
                rec["c25_dmin_q0_pct"] = s25["anti_ext_dmin_pct"]
                rec["c24_rat_q0"] = s24["tot_ext_rat"]
                rec["c25_rat_q0"] = s25["tot_ext_rat"]
            elif tag == "qC24":
                rec["c24_rat_at_q0134"] = s24["tot_ext_rat"]
                rec["c24_rjin_at_q0134_pct"] = s24["anti_ext_rjin_pct"]
            else:
                rec["c25_rat_at_q0050"] = s25["tot_ext_rat"]
                rec["c25_rjin_at_q0050_pct"] = s25["anti_ext_rjin_pct"]
        conv_rows.append(rec)
        print(f"  N={nb:3d}: Phi_c={rec['phi_c_hmi_Mx']:.3e} | C24(0.134) rat={rec['c24_rat_at_q0134']:.3f}x rJin={rec['c24_rjin_at_q0134_pct']:.2f}% | "
              f"C25(0.050) rat={rec['c25_rat_at_q0050']:.3f}x rJin={rec['c25_rjin_at_q0050_pct']:.2f}%", flush=True)
    pd.DataFrame(conv_rows).to_csv(os.path.join(DATA_DIR, "robustness_ar_cut_grid_conv.csv"), index=False)

    # 3. AR dispersal source-spectrum sensitivity across active-region cuts
    print("\n[3. AR SOURCE-SPECTRUM SENSITIVITY ACROSS ACTIVE-REGION CUTS (raw_monthly, p=0.5)]:", flush=True)
    m = s01.SmoluchowskiQS(**BASE_KW)
    fars = [0.50, 0.65, 0.80, 1.00, 1.15, 1.35, 1.75, 2.50]
    qs = [0.0, 0.05, 0.12, 0.20, 0.30, 0.45]
    ar_tags = ["mu_19.6", "mu_20.1", "mu_20.6", "pl_ar_m1.9", "pl_both_m1.75_m1.9"]
    tasks = [(t, f, q, acts_m) for t in ar_tags for f in fars for q in qs]
    snaps = {}
    if n_workers > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for t, f, q, sn in ex.map(_source_worker, tasks):
                snaps[(t, f, q)] = sn
    else:
        for task in tasks:
            t, f, q, sn = _source_worker(task)
            snaps[(t, f, q)] = sn

    src_rows = []
    for t in ar_tags:
        smap = {(f, q): snaps[(t, f, q)] for f in fars for q in qs}
        print(f"  -- Source: {t} --")
        for cname in ["uncut_1.0e22", "cut_4.2e20", "cut_3.0e20", "cut_1.0e20"]:
            m24, m25 = s06._solve_joint_match(m, smap, acts_m, m_hmi, m_c24, m_c25, fars, qs, cname)
            src_rows.append({
                "ar_source": t, "ar_rule": cname,
                "c24_far_match": m24["far"], "c24_q_req": m24["q"], "c24_q_eff_pct": m24["q_eff"],
                "c24_surf_share_pct": m24["surf"], "c24_max_rat": m24["rmax"],
                "c25_far_match": m25["far"], "c25_q_req": m25["q"], "c25_q_eff_pct": m25["q_eff"],
                "c25_surf_share_pct": m25["surf"], "c25_max_rat": m25["rmax"],
                "phi_c_hmi_at_c25_Mx": m25["phi_c"],
            })
            print(f"    {cname:12s} | C24: far={m24['far']:5.3f} q={m24['q']:5.3f} (surf={m24['surf']:5.1f}%, max={m24['rmax']:.2f}x) | "
                  f"C25: far={m25['far']:5.3f} q={m25['q']:5.3f} (surf={m25['surf']:5.1f}%, max={m25['rmax']:.2f}x)", flush=True)
    pd.DataFrame(src_rows).to_csv(os.path.join(DATA_DIR, "robustness_ar_source_spectrum.csv"), index=False)

    # 4. Non-circular 2D literal (120 G, >=80 px) AR mask + (8.1 G, >=9 px) QR extractor on PDE C25 spectra
    print("\n[4. NON-CIRCULAR 2D LITERAL (120 G, 80 px) MASK ON PDE C25 SPECTRA (far=1.0, q=0)]:", flush=True)
    sn_ref = s01.run_cycle_cn(m, m.make_source(F_SSD, 17.8, 0.35), m.make_source(F_SSD * 1.0, 20.1, 0.45),
                              acts_m, q_quench=0.0, b_sat=0.8, nsub=8)
    n_min_c25 = sn_ref[m_c25][np.argmin(acts_m[m_c25])]
    n_max_c25 = sn_ref[m_c25][np.argmax(acts_m[m_c25])]
    n_pix, pix_arc = 800, 0.5
    pix_km = pix_arc * km_per_arcsec
    pix_area = (pix_km * cm_per_km) ** 2
    patch_frac = (n_pix * n_pix * pix_area) / 6.087e22
    sig_psf_px = (1.0 / 2.35482) / pix_arc
    struct8 = np.ones((3, 3), dtype=bool)
    ok_g = m.phi >= 3e17
    phis_g = m.phi[ok_g]

    laws = [
        ("const_1000G_compact",   lambda p, r: 1000.0),
        ("const_200G_uniform",    lambda p, r: 200.0),
        ("lognorm_100G_0.25dex",  lambda p, r: 10.0 ** r.normal(np.log10(100.0), 0.25)),
        ("lognorm_80G_0.25dex",   lambda p, r: 10.0 ** r.normal(np.log10(80.0), 0.25)),
        ("pl_50G_p0.25_0.15dex",  lambda p, r: 50.0 * (p / 1e19) ** 0.25 * 10.0 ** r.normal(0.0, 0.15)),
        ("pl_40G_p0.30_0.15dex",  lambda p, r: 40.0 * (p / 1e19) ** 0.30 * 10.0 ** r.normal(0.0, 0.15)),
    ]
    lit_rows = []
    for lname, b_fn in laws:
        out_pair = []
        for seed, n_bin in [(10, n_min_c25), (20, n_max_c25)]:
            rng = np.random.default_rng(seed)
            cnt_m = 2.0 * n_bin[ok_g] * patch_frac
            tots, maxs, nars = [], [], []
            for _ in range(10):
                B = np.zeros((n_pix, n_pix), dtype=np.float64)
                cnts = rng.poisson(cnt_m)
                for phi_v, c in zip(phis_g, cnts):
                    if c == 0:
                        continue
                    sgns = rng.choice([-1.0, 1.0], size=c)
                    xs = rng.uniform(0, n_pix, size=c)
                    ys = rng.uniform(0, n_pix, size=c)
                    for sgn, x0, y0 in zip(sgns, xs, ys):
                        be = b_fn(phi_v, rng)
                        r_px = np.sqrt(phi_v / (np.pi * be)) / (pix_km * cm_per_km)
                        if r_px < 0.7:
                            B[int(y0) % n_pix, int(x0) % n_pix] += sgn * phi_v / pix_area
                        else:
                            ri = int(np.ceil(r_px)) + 1
                            ix = np.arange(-ri, ri + 1)
                            dx, dy = np.meshgrid(ix, ix)
                            msk = (dx * dx + dy * dy) <= r_px * r_px
                            if np.any(msk):
                                B[(int(y0) + dy[msk]) % n_pix, (int(x0) + dx[msk]) % n_pix] += sgn * phi_v / (msk.sum() * pix_area)
                B_obs = gaussian_filter(B, sigma=sig_psf_px, mode="wrap") + rng.normal(0.0, 2.7, size=(n_pix, n_pix))
                ar_mask = np.zeros((n_pix, n_pix), dtype=bool)
                nar = 0
                for sgn in (1.0, -1.0):
                    lbl, nl = label(sgn * B_obs >= 120.0, structure=struct8)
                    if nl > 0:
                        sz = np.bincount(lbl.ravel())
                        big = np.flatnonzero(sz[1:] >= 80) + 1
                        if len(big):
                            ar_mask |= np.isin(lbl, big)
                            nar += len(big)
                B_qr = np.where(ar_mask, 0.0, B_obs)
                f_qr = []
                for sgn in (1.0, -1.0):
                    lbl, nl = label(sgn * B_qr >= 8.1, structure=struct8)
                    if nl > 0:
                        sz = np.bincount(lbl.ravel())
                        fs = np.bincount(lbl.ravel(), weights=sgn * B_qr.ravel() * pix_area)
                        f_qr.extend(fs[np.flatnonzero(sz[1:] >= 9) + 1].tolist())
                tots.append(sum(f_qr) / patch_frac / 1e23)
                maxs.append(max(f_qr) if f_qr else 0.0)
                nars.append(nar)
            out_pair.append((float(np.mean(tots)), float(np.percentile(maxs, 90)), float(np.max(maxs)), float(np.mean(nars))))
        r0, r1 = out_pair
        lit_rows.append({
            "field_law": lname,
            "f_qr_min_1e23": r0[0], "f_qr_max_1e23": r1[0], "f_qr_ratio": r1[0] / max(r0[0], 1e-30),
            "p90_max_qr_clump_Mx": r1[1], "max_qr_clump_Mx": r1[2],
            "mean_ar_masked_min": r0[3], "mean_ar_masked_max": r1[3],
        })
        print(f"  {lname:22s}: F_QR=[{r0[0]:.3f}, {r1[0]:.3f}]e23 ({r1[0]/r0[0]:.2f}x) | p90/max_QR={r1[1]:.2e}/{r1[2]:.2e} Mx | nAR={r1[3]:.1f}", flush=True)
    pd.DataFrame(lit_rows).to_csv(os.path.join(DATA_DIR, "robustness_2d_literal_ar_mask.csv"), index=False)
    print(f"\nDone in {time.time() - t0:.1f}s!")


if __name__ == "__main__":
    main()
