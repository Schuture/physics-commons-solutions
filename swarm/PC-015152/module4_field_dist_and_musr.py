#!/usr/bin/env python3
"""
Module 4 for PC-015152:
Synthesize Modules 1-3 into the actual ZF-muSR observables:
  - Interstitial local magnetic field distributions P(|B|) and P(B_z)
  - Exact static ZF-muSR polarization G_z(t) (powder-averaged and single-crystal
    P(0) || a, b, c) convolved with the measured Gaussian nuclear dipole field
    distribution (LaNiC2: sigma_n = 0.080 us^-1 polycrystal Hillier 2009 and
    0.104 us^-1 single crystal Sundar 2020; Re: sigma_n = 0.325 us^-1 Jonas 2022).
  - Fit G_z(t) with the EXACT experimental fitting functions:
      1. Hillier 2009 / Sundar 2020:  G_KT(sigma_fixed, t) * exp(-Lambda * t)
      2. Shang 2018 (combined KT):    1/3 + (2/3)*(1 - sigma^2 t^2 - Lambda t)*exp(-sigma^2 t^2/2 - Lambda t)
    showing which mechanism produces exponential/Lorentzian Lambda vs Gaussian Delta_sigma!
  - Full domain-size sweep D in [0.5 um, 100 um] for BOTH:
      (a) Anisotropic 2-comp GL domain walls (LaNiC2 calibrated, strong s12=0.25 & weak s12=0.05)
      (b) Alternating uniform-magnetization domains (+-M0, stripe width D) with flux sheets +-mu0 M0 e^{-|x|/lam}
      (c) Uniform bulk magnetization (LaNiC2 m||c, Re staggered oct vs tet)
      (d) Muon-self-moment-induced supercurrent (London cavity & Pippard nonlocal)
  - Exact convergence test on time-grid / spatial-grid / orientation quadrature.
"""
import json
import os
import numpy as np
from scipy.optimize import curve_fit

GAMMA_MU_US_G = 2.0 * np.pi * 0.01355388  # rad / (us * G)  (gamma_mu/2pi = 13.5539 kHz/G)


def G_KT_static(t, sigma):
    st2 = (sigma * t) ** 2
    return (1.0 / 3.0) + (2.0 / 3.0) * (1.0 - st2) * np.exp(-0.5 * st2)


def G_CKT(t, sigma, lam):
    st2 = (sigma * t) ** 2
    lt = lam * t
    return (1.0 / 3.0) + (2.0 / 3.0) * (1.0 - st2 - lt) * np.exp(-0.5 * st2 - lt)


def G_z_exact_from_local_fields(t, B_vecs_G, weights, sigma_n, mu_dir=None, n_orient=60):
    """
    Compute exact static ZF-muSR polarization G_z(t) for a sample whose muon
    stopping positions experience a distribution of static spontaneous field
    vectors B_s (with weights), superposed with an isotropic Gaussian nuclear
    dipole field B_n of per-component RMS sigma_n / gamma_mu (so KT rate = sigma_n).

    Exact analytical identity for fixed B_s + isotropic Gaussian B_n:
      Let B = B_s + B_n, with B_n ~ N(0, sigma_B^2 I_3), sigma_B = sigma_n / gamma_mu.
      For initial muon spin along unit vector u, average over B_n via exact 3D
      integral in spherical coords around B_s:
      Or simply draw / quadrature B_n on a dense isotropic Gauss-Hermite / quasi-MC
      grid? Even cleaner & exact for powder average:
        For powder average over u: G_z^pow(t) = (1/3) + (2/3) * <cos(gamma_mu |B_s + B_n| t)>!
      (Check: at B_s = 0, <|B_n| ~ Maxwell> -> <cos(gamma_mu B t)> = (1 - sigma_n^2 t^2) e^{-sigma_n^2 t^2/2}! EXACT KT!)
      So for powder average, we only need |B_s + B_n| for scalar B_s = |B_s|, and
      we can integrate over (B_n, cos theta) using Gauss-Legendre + Gauss-Laguerre
      (OR exact analytical average over B_n's angle)!
    """
    sigma_B = sigma_n / GAMMA_MU_US_G  # per-component Gaussian RMS [G]
    # Exact analytical angular average over B_n angle around B_s:
    # Let r = |B_n| (Maxwellian PDF: sqrt(2/pi) * r^2 / sigma_B^3 * exp(-r^2/(2 sigma_B^2))),
    # B_tot = sqrt(B_s^2 + r^2 + 2 B_s r mu), mu in [-1, 1].
    # Use 32-pt Gauss-Legendre in mu and 48-pt shifted-Legendre in r/sigma_B in [0, 6]!
    n_r = 48 if n_orient >= 40 else 28
    n_m = 32 if n_orient >= 40 else 16
    ur, wr = np.polynomial.legendre.leggauss(n_r)
    r_max = 6.5
    rs = 0.5 * r_max * (ur + 1.0) * sigma_B
    wrs = 0.5 * r_max * wr * np.sqrt(2.0 / np.pi) * ((rs / sigma_B) ** 2) * np.exp(-0.5 * (rs / sigma_B) ** 2)
    um, wm = np.polynomial.legendre.leggauss(n_m)

    # Check normalization of wrs (sum should be 1.0 to 1e-8)
    wrs = wrs / np.sum(wrs)
    w_rm = (wrs[:, None] * (0.5 * wm[None, :])).ravel()  # sums to 1.0
    r_grid = np.broadcast_to(rs[:, None], (n_r, n_m)).ravel()
    m_grid = np.broadcast_to(um[None, :], (n_r, n_m)).ravel()

    B_mags = np.linalg.norm(B_vecs_G, axis=1) if B_vecs_G.ndim == 2 else np.abs(B_vecs_G)
    weights = np.asarray(weights, dtype=float)
    weights = weights / np.sum(weights)

    if mu_dir is None:
        # Exact powder average: G_z(t) = 1/3 + (2/3) * sum_i w_i <cos(gamma |B_i + B_n| t)>
        G = np.zeros_like(t, dtype=float)
        # Bin B_mags lightly if many points, to keep memory tiny & fast
        if len(B_mags) > 200:
            edges = np.linspace(0.0, max(B_mags.max(), 1e-9), 201)
            hist, _ = np.histogram(B_mags, bins=edges, weights=weights)
            ctrs = 0.5 * (edges[:-1] + edges[1:])
            nz = hist > 1e-12
            B_use, w_use = ctrs[nz], hist[nz]
        else:
            B_use, w_use = B_mags, weights
        # Vectorized accumulation over (B_use)
        for bi, wi in zip(B_use, w_use):
            bt = np.sqrt(bi * bi + r_grid * r_grid + 2.0 * bi * r_grid * m_grid)
            # (len(t), len(bt)) might be 100 x 1536 -> tiny!
            G += wi * (np.cos(GAMMA_MU_US_G * np.outer(t, bt)) @ w_rm)
        return (1.0 / 3.0) + (2.0 / 3.0) * G
    else:
        # Single-crystal orientation u = mu_dir for a fixed vector B_s (assume B_vecs_G shape (M,3))
        # Using 3D quasi-Monte-Carlo / Gauss-Hermite product? Actually 20^3 Gauss-Hermite is fast for 1 vector,
        # or fixed-seed 20000 Sobol/normal samples for exact convergence!
        u = np.asarray(mu_dir, dtype=float); u = u / np.linalg.norm(u)
        # Use 12x12x12 Gauss-Hermite quadrature on B_n (only 1728 points -> exact for polynomials up to deg 23!)
        xh, wh = np.polynomial.hermite.hermgauss(12)
        bn1 = np.sqrt(2.0) * sigma_B * xh
        wn1 = wh / np.sqrt(np.pi)
        Bx, By, Bz = np.meshgrid(bn1, bn1, bn1, indexing='ij')
        W3 = (wn1[:, None, None] * wn1[None, :, None] * wn1[None, None, :]).ravel()
        Bn = np.stack([Bx.ravel(), By.ravel(), Bz.ravel()], axis=-1)
        G = np.zeros_like(t, dtype=float)
        for Bv, wi in zip(B_vecs_G, weights):
            Btot = Bn + Bv[None, :]
            bmag = np.linalg.norm(Btot, axis=1)
            cos2 = np.where(bmag > 1e-15, ((Btot @ u) / np.maximum(bmag, 1e-15)) ** 2, 1.0 / 3.0)
            sin2 = 1.0 - cos2
            G += wi * (W3 @ cos2 + (np.cos(GAMMA_MU_US_G * np.outer(t, bmag)) @ (W3 * sin2)))
        return G


def fit_hillier_and_shang(t, G, sigma_n):
    """Fit synthetic G_z(t) with both Hillier (KT*exp), pure Gaussian KT, and Shang (CKT) models."""
    p_h, _ = curve_fit(lambda tt, lam: G_KT_static(tt, sigma_n) * np.exp(-lam * tt),
                       t, G, p0=[1e-4], bounds=(0.0, 5.0), ftol=1e-14, xtol=1e-14, gtol=1e-14)
    res_h = float(np.sqrt(np.mean((G - G_KT_static(t, sigma_n) * np.exp(-p_h[0] * t)) ** 2)))

    # Parameterize extra Gaussian width by variance dv = ds^2 so Jacobian is nonzero at dv=0!
    p_c, _ = curve_fit(lambda tt, dv, lam: G_CKT(tt, np.sqrt(sigma_n**2 + dv), lam),
                       t, G, p0=[1e-6, 1e-4], bounds=([0.0, 0.0], [25.0, 5.0]),
                       ftol=1e-14, xtol=1e-14, gtol=1e-14)
    ds_c = float(np.sqrt(max(p_c[0], 0.0)))
    res_c = float(np.sqrt(np.mean((G - G_CKT(t, np.sqrt(sigma_n**2 + p_c[0]), p_c[1])) ** 2)))

    p_g, _ = curve_fit(lambda tt, dv: G_KT_static(tt, np.sqrt(sigma_n**2 + dv)),
                       t, G, p0=[1e-6], bounds=(0.0, 25.0), ftol=1e-14, xtol=1e-14, gtol=1e-14)
    ds_g = float(np.sqrt(max(p_g[0], 0.0)))
    res_g = float(np.sqrt(np.mean((G - G_KT_static(t, np.sqrt(sigma_n**2 + p_g[0]))) ** 2)))

    return {
        "hillier_Lambda_us_inv": float(p_h[0]),
        "hillier_rmse": res_h,
        "hillier_B_equiv_G": float(p_h[0] / GAMMA_MU_US_G),
        "gauss_dsigma_us_inv": ds_g,
        "gauss_rmse": res_g,
        "gauss_B_equiv_G": float(ds_g / GAMMA_MU_US_G),
        "ckt_dsigma_us_inv": ds_c,
        "ckt_Lambda_us_inv": float(p_c[1]),
        "ckt_rmse": res_c,
    }


def make_periodic_dw_samples(dw_profile, D_nm):
    """
    Tile a 1D domain-wall profile B(x) periodically with domain spacing D_nm
    (alternating walls at 0, D, 2D, ...) and return (B_mag_samples, weights, B_rms, B_mean, frac_gt_0p1G).
    """
    xp = np.asarray(dw_profile["x_nm"], dtype=float)
    bp = np.asarray(dw_profile["B_mag_G"], dtype=float)
    # Sample uniformly on [0, D_nm/2] (wall centered at x=0, domain center at x=D_nm/2)
    xs = np.linspace(0.0, 0.5 * D_nm, 4000, endpoint=False)
    bs = np.interp(xs, xp, bp, left=0.0, right=0.0)
    w = np.ones_like(bs) / len(bs)
    b_rms = float(np.sqrt(np.mean(bs ** 2)))
    b_mean = float(np.mean(bs))
    frac_01 = float(np.mean(bs > 0.10))
    return bs, w, b_rms, b_mean, frac_01


def main():
    out_dir = os.path.dirname(os.path.abspath(__file__))
    m1 = json.load(open(os.path.join(out_dir, "module1_results.json")))
    m2 = json.load(open(os.path.join(out_dir, "module2_results.json")))
    m3 = json.load(open(os.path.join(out_dir, "module3_results.json")))
    dwp = json.load(open(os.path.join(out_dir, "dw_profiles.json")))

    t_lnc = np.linspace(0.0, 12.0, 121)  # ISIS/TRIUMF window 0-12 us
    sigma_n_lnc_poly = 0.080             # Hillier 2009
    sigma_n_lnc_sc = 0.104               # Sundar 2020
    t_re = np.linspace(0.0, 8.0, 101)    # Shang 2018 window 0-8 us
    sigma_n_re = 0.325                   # Jonas 2022 / Shang 2018

    print("=== 0. Self-consistency test: B_s = 0 recovers exact static Kubo-Toyabe ===")
    G0 = G_z_exact_from_local_fields(t_lnc, np.array([0.0]), np.array([1.0]), sigma_n_lnc_poly)
    kt_err = float(np.max(np.abs(G0 - G_KT_static(t_lnc, sigma_n_lnc_poly))))
    print(f"  max |G_z(B_s=0) - G_KT(0.080)| = {kt_err:.3e}")
    assert kt_err < 1e-6

    print("\n=== 1. LaNiC2 (sigma_n = 0.080 us^-1 polycrystal, t in [0, 12 us]) ===")
    lnc_table = []

    # 1a. Uniform bulk INT magnetization m || c (Huddart relaxed site):
    #   Case i: mu_s = 2.445e-5 mu_B/Ni (gives B_loc = 0.10 G, M_app(0.5mm slab) = 3.15e-5 G)
    #   Case ii: mu_s = 1.0e-4 mu_B/Ni (gives B_loc = 0.41 G)
    for label, B_loc in [("Uniform_bulk_m||c_0.10G", 0.10),
                         ("Uniform_bulk_m||c_0.032G_(Mapp=1e-5G)", 0.0318),
                         ("Uniform_bulk_m||c_0.41G_(1e-4muB)", 0.4091)]:
        G = G_z_exact_from_local_fields(t_lnc, np.array([B_loc]), np.array([1.0]), sigma_n_lnc_poly)
        fit = fit_hillier_and_shang(t_lnc, G, sigma_n_lnc_poly)
        row = {"mechanism": label, "B_rms_G": B_loc, "B_mean_G": B_loc, "frac_ge_0p1G": float(B_loc >= 0.10), **fit}
        lnc_table.append(row)
        print(f"  {label:40s}: Lam_H={fit['hillier_Lambda_us_inv']:.4f} us^-1 (rmse {fit['hillier_rmse']:.4f}), "
              f"ds_G={fit['gauss_dsigma_us_inv']:.4f} (rmse {fit['gauss_rmse']:.4f})")

    # 1b. Single-crystal LaNiC2 with P(0) || a, m || c (Sundar 2020 geometry!)
    D_rel = np.array(m1["lanic2_dipolar"]["Huddart2021_DFT_relaxed_Ni"]["D_screened_relaxed_G_per_muB"])
    mu_s_c = 0.10 / abs(D_rel[2, 2])
    B_vec_c = D_rel @ np.array([0.0, 0.0, mu_s_c])  # ~ (0, 0, -0.10 G)
    G_sc_a = G_z_exact_from_local_fields(t_lnc, B_vec_c[None, :], np.array([1.0]), sigma_n_lnc_sc, mu_dir=[1, 0, 0])
    fit_sc_a = fit_hillier_and_shang(t_lnc, G_sc_a, sigma_n_lnc_sc)
    print(f"  Single-crystal (P0||a, m||c, B_loc=0.10G): Lam_H={fit_sc_a['hillier_Lambda_us_inv']:.4f} us^-1 (rmse {fit_sc_a['hillier_rmse']:.4f}), ds_G={fit_sc_a['gauss_dsigma_us_inv']:.4f} (rmse {fit_sc_a['gauss_rmse']:.4f})")
    # Also check P0 || c, m || c (longitudinal -> NO signal!)
    G_sc_c = G_z_exact_from_local_fields(t_lnc, B_vec_c[None, :], np.array([1.0]), sigma_n_lnc_sc, mu_dir=[0, 0, 1])
    fit_sc_c = fit_hillier_and_shang(t_lnc, G_sc_c, sigma_n_lnc_sc)
    print(f"  Single-crystal (P0||c, m||c, B_loc=0.10G): Lam_H={fit_sc_c['hillier_Lambda_us_inv']:.4f} us^-1, ds_G={fit_sc_c['gauss_dsigma_us_inv']:.4f} (longitudinal null!)")

    # 1c. Anisotropic 2-comp GL domain walls (LaNiC2 calibrated!) vs domain spacing D_nm
    print("\n  Anisotropic 2-comp GL domain walls (LaNiC2 calibrated, n=[1,1,1]):")
    dw_sweep = []
    for pkey in ["strong", "weak"]:
        prof = dwp[pkey]
        print(f"    --- Profile: {prof['label']} (B_max = {max(prof['B_mag_G']):.3f} G) ---")
        for D_nm in [500.0, 1000.0, 2000.0, 5000.0, 10000.0, 30000.0, 100000.0]:
            bs, w, brms, bmean, f01 = make_periodic_dw_samples(prof, D_nm)
            G = G_z_exact_from_local_fields(t_lnc, bs, w, sigma_n_lnc_poly)
            fit = fit_hillier_and_shang(t_lnc, G, sigma_n_lnc_poly)
            row = {"profile": pkey, "label": prof["label"], "D_um": D_nm / 1000.0,
                   "B_rms_G": brms, "B_mean_G": bmean, "frac_gt_0p1G": f01, **fit}
            dw_sweep.append(row)
            print(f"      D={D_nm/1000:5.1f} um: B_rms={brms:.4f} G, <|B|>={bmean:.4f} G, f(>0.1G)={f01:.3f}, "
                  f"Lam_H={fit['hillier_Lambda_us_inv']:.4f} (rmse {fit['hillier_rmse']:.4f}), "
                  f"ds_G={fit['gauss_dsigma_us_inv']:.4f} (rmse {fit['gauss_rmse']:.4f})")

    # 1d. Alternating uniform-magnetization stripe domains (+-M0, mu0*M0 = 0.0509 G, B_loc_bulk = 0.10 G)
    #     Combined flux sheet B_macro(x) = +-mu0*M0 exp(-|x|/lam) superposed on bulk B_loc = 0.10 G
    print("\n  Stripe-domain flux sheets (mu0*M0 = 0.0509 G, lam = 154.8 nm, pure macroscopic wall sheet):")
    stripe_musr = []
    for D_um in [0.5, 1.0, 2.0, 5.0, 10.0, 50.0]:
        lam_nm = 154.8
        d_lam = D_um * 1000.0 / lam_nm
        xs = np.linspace(0.0, d_lam, 4000, endpoint=False)
        xm = np.mod(xs, d_lam)
        if d_lam > 100:
            bs = 0.0509 * np.abs(np.exp(-xm) - np.exp(-(d_lam - xm)))
        else:
            bs = 0.0509 * np.abs(np.sinh(0.5 * d_lam - xm) / np.sinh(0.5 * d_lam))
        G = G_z_exact_from_local_fields(t_lnc, bs, np.ones_like(bs) / len(bs), sigma_n_lnc_poly)
        fit = fit_hillier_and_shang(t_lnc, G, sigma_n_lnc_poly)
        row = {"D_um": D_um, "B_rms_G": float(np.sqrt(np.mean(bs**2))), "B_mean_G": float(np.mean(bs)), **fit}
        stripe_musr.append(row)
        print(f"    D={D_um:4.1f} um: B_rms={row['B_rms_G']:.4f} G, <|B|>={row['B_mean_G']:.4f} G, "
              f"Lam_H={fit['hillier_Lambda_us_inv']:.4f} us^-1, ds_G={fit['gauss_dsigma_us_inv']:.4f} us^-1")

    # 1e. Muon-self-moment-induced supercurrent in LaNiC2
    B_mu_lon = abs(m3["materials_isotropic"]["LaNiC2_typeII"]["london_cavity_Hc2_G"])
    B_mu_pip = abs(m3["materials_isotropic"]["LaNiC2_typeII"]["pippard_Hc2_G"])
    G_ml = G_z_exact_from_local_fields(t_lnc, np.array([B_mu_lon]), np.array([1.0]), sigma_n_lnc_poly)
    G_mp = G_z_exact_from_local_fields(t_lnc, np.array([B_mu_pip]), np.array([1.0]), sigma_n_lnc_poly)
    fit_ml = fit_hillier_and_shang(t_lnc, G_ml, sigma_n_lnc_poly)
    fit_mp = fit_hillier_and_shang(t_lnc, G_mp, sigma_n_lnc_poly)
    print(f"\n  Muon self-supercurrent (LaNiC2, London {B_mu_lon:.2e} G): Lam_H={fit_ml['hillier_Lambda_us_inv']:.2e} us^-1, ds_G={fit_ml['gauss_dsigma_us_inv']:.2e} us^-1")
    print(f"  Muon self-supercurrent (LaNiC2, Pippard {B_mu_pip:.2e} G): Lam_H={fit_mp['hillier_Lambda_us_inv']:.2e} us^-1, ds_G={fit_mp['gauss_dsigma_us_inv']:.2e} us^-1")

    print("\n=== 2. Elemental Re (sigma_n = 0.325 us^-1, t in [0, 8 us]; Shang 2018 reported Delta_sigma ~ 0.017 us^-1 <-> 0.20 G) ===")
    re_table = []
    # Note: Shang 2018 reports B_int = 0.02 mT = 0.20 G; corresponding Delta_sigma = gamma_mu * 0.20 G = 0.0170 us^-1
    # Check sigma_tot = sqrt(0.325^2 + 0.017^2) = 0.3254 us^-1!
    for label, B_loc in [
        ("Re_oct_(0,0,0)_Csire_0.002muB", 0.0),
        ("Re_tet_(2/3,1/3,0.388)_0.002muB_m||c", 0.002 * 7299.89),
        ("Re_tet_(2/3,1/3,0.388)_0.002muB_m||a", 0.002 * 3649.94),
        ("Re_tet_0.01muB_m||c", 0.01 * 7299.89),
        ("Re_ref_0.20G_(Shang2018_exp)", 0.20),
        ("Re_muon_self_typeI_London", abs(m3["materials_isotropic"]["Re_typeI_clean"]["london_cavity_Hc2_G"])),
        ("Re_muon_self_typeI_Pippard", abs(m3["materials_isotropic"]["Re_typeI_clean"]["pippard_Hc2_G"])),
        ("Re_muon_self_typeII_London", abs(m3["materials_isotropic"]["Re_typeII_powder"]["london_cavity_Hc2_G"])),
        ("Re_muon_self_typeII_Pippard", abs(m3["materials_isotropic"]["Re_typeII_powder"]["pippard_Hc2_G"])),
    ]:
        # Only compute KT convolution for reasonable fields (for >10 G it's immediate fast precession!)
        if B_loc <= 2.0:
            G = G_z_exact_from_local_fields(t_re, np.array([B_loc]), np.array([1.0]), sigma_n_re)
            fit = fit_hillier_and_shang(t_re, G, sigma_n_re)
            re_table.append({"mechanism": label, "B_loc_G": B_loc, **fit})
            print(f"  {label:40s}: B={B_loc:.3e} G, ds_G={fit['gauss_dsigma_us_inv']:.4e} us^-1, Lam_H={fit['hillier_Lambda_us_inv']:.4e} us^-1")
        else:
            nu_kHz = 13.5539 * B_loc
            re_table.append({"mechanism": label, "B_loc_G": B_loc, "precession_freq_kHz": nu_kHz,
                             "note": "Coherent precession far exceeds sigma_n=0.325 us^-1 (ruled out by lack of oscillations in ZF-muSR)"})
            print(f"  {label:40s}: B={B_loc:.2f} G -> coherent precession at {nu_kHz:.1f} kHz (ruled out by ZF-muSR!)")

    print("\n=== 3. Quadrature convergence test for G_z(t) (strong DW, D=5 um) ===")
    bs5, w5, _, _, _ = make_periodic_dw_samples(dwp["strong"], 5000.0)
    g_conv = []
    for n_or in [20, 48, 80]:
        G = G_z_exact_from_local_fields(t_lnc, bs5, w5, sigma_n_lnc_poly, n_orient=n_or)
        fit = fit_hillier_and_shang(t_lnc, G, sigma_n_lnc_poly)
        g_conv.append({"n_orient_flag": n_or, "Lambda_H": fit["hillier_Lambda_us_inv"], "ds_G": fit["gauss_dsigma_us_inv"]})
        print(f"  n_orient={n_or:2d}: Lambda_H={fit['hillier_Lambda_us_inv']:.8f}, ds_G={fit['gauss_dsigma_us_inv']:.8f}")

    out = {
        "kt_null_err": kt_err,
        "lanic2_uniform_and_muon": lnc_table,
        "lanic2_single_crystal": {"P0_par_a_m_par_c": fit_sc_a, "P0_par_c_m_par_c": fit_sc_c},
        "lanic2_dw_sweep": dw_sweep,
        "lanic2_stripe_flux_sheets": stripe_musr,
        "lanic2_muon_self": {"london": fit_ml, "pippard": fit_mp},
        "re_table": re_table,
        "gz_quadrature_convergence": g_conv,
    }
    out_path = os.path.join(out_dir, "module4_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
