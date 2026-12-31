#!/usr/bin/env python3
"""
Complementary experimental and astrophysical bounds on photon couplings M_gamma
of Z_2-symmetric symmetron models:

    S = int d^4x sqrt(-g) [ (M_Pl^2/2) R - (1/2)(d phi)^2 - V(phi)
                            - (beta_m / (2 M_Pl^2)) rho_m phi^2 - (1/4) F^2
                            - (1 / (4 M_gamma^2)) phi^2 F^2
                            + (1 / M_e^4) d_mu phi d_nu phi T_e^{mu nu} ]

with V(phi) = -(1/2) mu^2 phi^2 + (1/4) lambda phi^4,
     beta_gamma = M_Pl^2 / M_gamma^2,
     rho_* = mu^2 M_Pl^2 / beta_m,
     phi_0(rho) = (mu/sqrt(lambda)) sqrt(1 - rho/rho_*) Theta(rho_* - rho),
     m_s^2(rho) = 2 mu^2 (1 - rho/rho_*) for rho < rho_*,
                  mu^2 (rho/rho_* - 1)   for rho > rho_*.

Linearizing around phi_0(rho) yields the effective linear photon coupling:
    1 / M_gamma^{eff}(rho) = 2 phi_0(rho) / M_gamma^2
    beta_gamma^{cham,eff}(rho) = 2 beta_gamma phi_0(rho) / M_Pl.

The mixing parameter D = 2 M_Pl^2/(M_gamma^2 sqrt(lambda)) matches the
magnitude of the vertex of Banks, Davis & Visinelli (2604.09283), Eq. (17).
Linear estimates below are isolated production or CAST rate levels. The
separate photon-pair calculation in pair_production.py enforces optical
depth cuts before returning a conditional cooling interval.
"""

import json
import os
import numpy as np

import chameleon_bounds as cb
import pair_production as pp
from pair_production import sym_rho_star, sym_profile, pair_prod_bounds

PI = cb.PI
ALPHA = cb.ALPHA
M_E = cb.M_E
M_PL = cb.M_PL
M_PL_GEV = cb.M_PL_GEV
HBARC_CM = cb.HBARC_CM
G_CM3_TO_EV4 = cb.G_CM3_TO_EV4
RHO_PB = cb.RHO_PB
OUT_DIR = cb.OUT_DIR


def sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid, z1, z2, w_arr, mu_eV, beta_m,
                                             b_profile="mid", mode="full_sun", n_gl=64):
    """
    Compute dN_dot / dw divided by (beta_gamma^{BDV} / sqrt(lambda))^2 [dimensionless].
    Note: for our canonical M_gamma in L = -phi^2 F^2 / (4 M_gamma^2),
          beta_gamma^{BDV} / sqrt(lambda) = 2 * M_PL^2 / (sqrt(lambda) * M_gamma^2).
    mode = 'full_sun': transverse Primakoff + full B(r) across ALL broken-phase radii rho(r) < rho_*
                       with local phi_0(r) and m_s(r).
    mode = 'tach_bdv': uses a BDV (2604.09283) style tachocline-only benchmark
                       (R_t = 0.7 R_sun, dr = 0.01 R_sun, B_t = 30 T, angular factor 2/3).
    """
    if mode == "tach_bdv":
        it = int(np.argmin(np.abs(grid["rFrac"] - 0.70)))
        rho_t = float(grid["rho"][it])
        rs = sym_rho_star(mu_eV, beta_m)
        if rho_t >= rs:
            return np.zeros_like(w_arr), np.zeros_like(w_arr)
        sphi0 = mu_eV * np.sqrt(1.0 - rho_t / rs)
        ms2 = 2.0 * mu_eV**2 * (1.0 - rho_t / rs)
        dN_B = (sphi0 / M_PL)**2 * cb.magnetic_shell_per_bg2(
            grid, z1, z2, w_arr, Bt_T=30., ms2=ms2)
        return np.zeros_like(w_arr), dN_B

    # Full-Sun broken-phase integration (Primakoff + full B)
    r = grid["r"]; rf = grid["rFrac"]; T = grid["T"]; rho = grid["rho"]
    ne = grid["ne"]; nH = grid["nH"]; nHe3 = grid["nHe3"]; nHe4 = grid["nHe4"]
    wp2 = grid["wp"] ** 2; kappa2 = grid["kappa"] ** 2
    sphi0, ms2, broken = sym_profile(rho, mu_eV, beta_m)
    if not np.any(broken):
        return np.zeros_like(w_arr), np.zeros_like(w_arr)

    # Weight (sqrt(lambda)*phi_0(r) / M_PL)^2 turns chameleon rate (per bg_cham^2) into symmetron rate (per (bg_BDV/sqrt(lam))^2)
    w_sym = (sphi0 / M_PL) ** 2
    B_arr = cb.b_solar_ev2(rf, profile=b_profile)
    x_gl, w_gl = np.polynomial.legendre.leggauss(n_gl)
    pref_P = ALPHA / (4.0 * PI * M_PL**2)
    ang_B = 0.8

    dN_P = np.zeros_like(w_arr)
    dN_B = np.zeros_like(w_arr)
    for iw, w in enumerate(w_arr):
        mask = broken & (w * w > wp2) & (w * w > ms2) & (T > 0.0)
        if not np.any(mask):
            continue
        rr = r[mask]; Tr = T[mask]; ner = ne[mask]; ws = w_sym[mask]
        mg2 = wp2[mask]; ms2r = ms2[mask]; k2 = kappa2[mask]
        xT = w / Tr
        bose = np.where(xT < 500.0, 1.0 / np.expm1(np.clip(xT, 1e-12, 500.0)), 0.0)
        kg = np.sqrt(w * w - mg2); kp = np.sqrt(w * w - ms2r)
        u = kg / (2.0 * kp) + kp / (2.0 * kg)
        v = k2 / (2.0 * kg * kp)
        Ival = cb.primakoff_I_uv(u, v, x_gl, w_gl)
        sumZ2n = k2 * Tr / (4.0 * PI * ALPHA)
        int_P = np.zeros_like(r)
        int_P[mask] = pref_P * ws * (rr**2) * sumZ2n * bose * (w**2) * (kp / kg) * Ival
        dN_P[iw] = np.trapezoid(int_P, r)

        Br = B_arr[mask]
        if b_profile != "zero" and np.any(Br > 0.0):
            g1 = cb.gaunt_lookup(z1, Tr, w)
            g2 = cb.gaunt_lookup(z2, Tr, w)
            p1 = 64.0 * PI**2 * ALPHA**3 / (3.0 * M_E**2 * w**3)
            p3 = np.sqrt(M_E * ner**2 / (2.0 * PI * Tr))
            p4 = -np.expm1(-np.clip(xT, 0.0, 500.0))
            ions = nH[mask] * g1 + 4.0 * g2 * (nHe4[mask] + nHe3[mask])
            Gam = p1 * p3 * p4 * ions + 8.0 * PI * ALPHA**2 * ner / (3.0 * M_E**2)
            num = w * ((w * w - ms2r) ** 1.5) * Gam
            den = (mg2 - ms2r) ** 2 + (w * Gam) ** 2
            int_B = np.zeros_like(r)
            int_B[mask] = (2.0 * ang_B / (PI * M_PL**2)) * ws * (rr**2) * (Br**2) * (num / den) * bose
            dN_B[iw] = np.trapezoid(int_B, r)
    return dN_P, dN_B


def bdv_to_Mg_GeV(bg_bdv_ov_sqrtlam, lam=1.0):
    """Convert beta_gamma^{BDV} / sqrt(lambda) to M_gamma [GeV] in L = -phi^2 F^2 / (4 M_gamma^2)."""
    if not np.isfinite(bg_bdv_ov_sqrtlam) or bg_bdv_ov_sqrtlam <= 0.0:
        return 0.0
    bg_our = 0.5 * bg_bdv_ov_sqrtlam * np.sqrt(lam)
    return float(M_PL_GEV / np.sqrt(bg_our))


def sym_hb_primakoff_bdv(mu_eV, beta_m):
    """Broken-phase HB single-scalar Primakoff level for D."""
    rho_hb = pp.HB["rho_g_cm3"] * G_CM3_TO_EV4
    sphi0, ms2, broken = sym_profile(rho_hb, mu_eV, beta_m)
    if not bool(broken):
        return np.inf
    eps_bg2, _, _ = cb.hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e4, T_keV=8.6, m_eV=float(np.sqrt(ms2)))
    if eps_bg2 <= 0.0:
        return np.inf
    eps0, _, _ = cb.hb_primakoff_eps_per_bg2(rho_g_cm3=1.0e4, T_keV=8.6, m_eV=0.0)
    bg_ayala = M_PL_GEV * 6.6e-11
    bg_cham_hb = np.sqrt((eps0 * bg_ayala**2) / eps_bg2)
    return float(bg_cham_hb * M_PL / sphi0)


def sym_cast_recast_bdv(grid, z1, z2, mu_eV, beta_m, b_profile="mid", N_w=120):
    """
    Flux-and-coherence-reweighted CAST 2018 GridPix sensitivity proxy for Z_2
    symmetron (proxy only, not a CAST exclusion).
    Model flux over the cut interval times the bore coherence factor.
    Only used for the light, coherent benchmarks specified in the text.
    """
    _, ms2_pb, _ = sym_profile(RHO_PB, mu_eV, beta_m)
    if float(np.sqrt(ms2_pb)) >= 5000.0:
        return np.inf
    w_keV = np.linspace(0.2, 10.0, N_w)
    w_eV = w_keV * 1e3
    dP, dB = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(grid, z1, z2, w_eV, mu_eV, beta_m, b_profile=b_profile, mode="full_sun")
    dN_full = dP + dB
    if np.max(dN_full) <= 0.0:
        return np.inf
    # Vacuum mass in CAST bore (rho_vac = 1e-12 g/cm^3 << rho_* when tachocline broken)
    rho_vac = 1.0e-12 * G_CM3_TO_EV4
    sphi_vac, ms2_vac, br_vac = sym_profile(rho_vac, mu_eV, beta_m)
    if not bool(br_vac):
        return np.inf
    # Approximate geometric cut for the existence of a broken-phase bore.
    R_bore_ev = 2.15 / HBARC_CM
    if mu_eV * R_bore_ev <= PI / np.sqrt(2.0):
        return np.inf
    L_ev = 926.0 / HBARC_CM
    x_coh = float(ms2_vac) * L_ev / (4.0 * w_eV)
    form_new = np.sinc(x_coh / PI)**2
    # One power of the squared local vertex is in the full solar source.
    # A second factor (sqrt(lambda) phi_bore/M_PL)^2 weights reconversion.
    dN_tach_ref = cb.cast_reference_spectrum(grid, z1, z2, w_eV)
    sig_ref = float(np.trapezoid(dN_tach_ref, w_eV))
    sig_new = float(np.trapezoid(dN_full * form_new, w_eV)) * ((sphi_vac / M_PL) ** 2)
    if sig_new <= 0.0:
        return np.inf
    return float(5.7e10 * (sig_ref / sig_new) ** 0.25)


def log_level(value):
    return float(np.log10(value)) if 0. < value < np.inf else None


def solar_levels(grid, z1, z2, w, mu, bm, n_gl=64):
    """Compare isolated solar linear production with a nominal thin shell."""
    args = (grid, z1, z2, w, mu, bm)
    _, bt = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(*args, mode="tach_bdv")
    p, b = sym_solar_spectrum_per_bgbdv_ov_sqrtlam2(*args, n_gl=n_gl)
    ds, _, _ = cb.solar_luminosity_bound(p+b, w)
    dt, _, _ = cb.solar_luminosity_bound(bt, w)
    lp = np.trapezoid(w*p, w)
    lb = np.trapezoid(w*b, w)
    return {
        "log10_bg_tach": log_level(dt), "log10_bg_full": log_level(ds),
        "gain_dex": log_level(dt/ds) if np.isfinite(ds) else None,
        "gain_ratio": cb.finite(dt/ds) if np.isfinite(ds) else None,
        "L_P_over_L_B": float(lp/lb) if lb > 0. else None,
        "Mg_full_lam1_GeV": cb.finite(bdv_to_Mg_GeV(ds)),
        "Mg_full_lam1e-6_GeV": cb.finite(bdv_to_Mg_GeV(ds, lam=1e-6)),
    }


def point(solar, grid, w, mu, bm, op, profile, rho_t):
    pair = pair_prod_bounds(solar, mu, bm, opacities=op, profile=profile)
    rs = sym_rho_star(mu, bm)
    _, mxe, br = sym_profile(cb.RHO_XE, mu, bm)
    _, mr, br_rock = sym_profile(cb.RHO_ROCK, mu, bm)
    out = {
        "mu_eV": mu, "beta_m": bm, "rho_star_over_rho_t": float(rs/rho_t),
        "rho_star_g_cm3": float(rs/G_CM3_TO_EV4),
        "broken_xe": bool(br), "broken_rock": bool(br_rock),
        "ms_rock_xe_max_eV": float(np.sqrt(max(mxe, mr))),
        "pair_prod": pair,
    }
    # Omit a linear level if even the nucleon-only core column fails the
    # escape test. No inference about emission from a thinner outer shell.
    keys = ("log10_bg_tach", "log10_bg_full", "gain_dex", "gain_ratio", "L_P_over_L_B",
            "Mg_full_lam1_GeV", "Mg_full_lam1e-6_GeV", "log10_bg_cast",
            "log10_bg_hb", "Mg_hb_lam1_GeV")
    out.update(dict.fromkeys(keys))
    if pair["sun"]["status"] == "thin_window":
        z1, z2 = solar["Z1"], solar["Z2"]
        out.update(solar_levels(grid, z1, z2, w, mu, bm))
        # Avoid unresolved, very rapid oscillations of the bore sinc factor.
        if mu <= 1.e-3:
            out["log10_bg_cast"] = log_level(sym_cast_recast_bdv(grid, z1, z2, mu, bm))
    if pair["hb"]["status"] == "thin_window":
        dh = sym_hb_primakoff_bdv(mu, bm)
        out.update(log10_bg_hb=log_level(dh),
                   Mg_hb_lam1_GeV=cb.finite(bdv_to_Mg_GeV(dh)))
    return out


def linear_convergence(solar, bm_near):
    configs = [(100, 150, 64, 30), (200, 200, 64, 30), (400, 300, 64, 30),
               (800, 500, 64, 30), (None, 800, 64, 30), (None, 800, 128, 30),
               (None, 800, 128, 50)]
    conv = []
    for nr, nw, ngl, cut in configs:
        gr = cb.build_solar_grid(solar, N_r=nr)
        w = np.geomspace(10., cut*1.e3, nw)
        it = np.argmin(abs(gr["rFrac"] - .7))
        rec = dict(N_r=len(gr["r"]), N_w=nw, N_GL=ngl, wmax_keV=cut,
                   sample_rf=gr["rFrac"][it])
        for label, bm in [("reference", 1.e15), ("near_tach", bm_near)]:
            rec[label] = solar_levels(gr, solar["Z1"], solar["Z2"], w, 1.e-3, bm, ngl)
        conv.append(rec)
    return conv


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    solar, _, _ = cb.load_data()
    grid = cb.build_solar_grid(solar)
    w = np.geomspace(10., 30000., 300)
    it = np.argmin(abs(grid["rFrac"] - .7))
    rho_t = float(grid["rho"][it])
    rho_core = float(grid["rho"][0])
    op = pp.opacity_inputs(solar)
    profile = pp.solar_scan_profile(solar)
    mu_grid = {"0.1meV": 1e-4, "1meV": 1e-3, "1eV": 1., "1keV": 1.e3,
               "1MeV": 1.e6, "1GeV": 1.e9}

    def record(mu, bm):
        return point(solar, grid, w, mu, bm, op, profile, rho_t)

    benchmarks = {}
    for name, mu in mu_grid.items():
        table = {}
        for tag, rs in [("core_broken", 1.e4*rho_core), ("core_screened", .1*rho_core),
                        ("near_tach_cut", 1.5*rho_t)]:
            bm = (mu*M_PL)**2 / rs
            row = record(mu, bm)
            table[tag] = row
            print(name, tag, f"beta_m={bm:.6g}", "Sun, HB, SN windows [GeV]",
                  *(row["pair_prod"][k]["window_GeV"] for k in pp.STARS))
        benchmarks[name] = table
    ref = record(1.e-3, 1.e15)
    near = benchmarks["1meV"]["near_tach_cut"]
    print("1 meV reference, solar log10 D (tach, full), gain (dex)",
          ref["log10_bg_tach"], ref["log10_bg_full"], ref["gain_dex"])
    print("1 meV near tachocline, solar log10 D (tach, full), gain (dex)",
          near["log10_bg_tach"], near["log10_bg_full"], near["gain_dex"])

    curves = {}
    for name in ("1meV", "1eV", "1keV", "1MeV"):
        mu = mu_grid[name]
        bmax = (mu*M_PL)**2 / rho_t
        samples = list(np.geomspace(1., .98*bmax, 28))
        # Explicit sampling on both sides of opacity cuts avoids interpolating
        # a window into the opaque region. Include the three table points.
        for star in pp.STARS:
            bc = op[star]["beta_m_tauN1"]
            samples.extend(bc*x for x in (.5, .9, .99, .999, 1., 1.2) if bc*x < bmax)
        samples.extend(r["beta_m"] for r in benchmarks[name].values())
        samples.extend((mu*M_PL)**2/x for x in (rho_core, pp.HB["rho_g_cm3"]*G_CM3_TO_EV4))
        samples.append(1.e15)
        curves[name] = [record(mu, bm) for bm in sorted(set(samples))]
        print("Scan", name, len(curves[name]), "points")

    out = {
        "scope": {
            "pair_prod": ("Conditional open intervals only in the light, two-opacity model, "
                          "refining Olive & Pospelov (0709.3825), Cox et al. (2412.17308), and "
                          "Gan et al. (2504.11522, Eq. F4 / HTML Eq. 197) with Bose statistics, "
                          "plasma mass, local symmetron mass, full AGSS09 solar profile, and "
                          "photon+nucleon escape boundaries. Null = no exclusion. See status "
                          "for the reason. No thick-regime inference."),
            "linear": ("All log10_bg values are log10 D for single-channel levels, D = "
                       "2 M_Pl^2/(sqrt(lambda) M_gamma^2). CAST is a sensitivity proxy only. A level alone is not a joint exclusion. "
                       "Apply transparency, background and coherence conditions in solution.md."),
            "detector": "Only density phases and masses are evaluated. No recoil or electron-scale limits.",
        },
        "meta": {
            "M_PL_GeV": M_PL_GEV, "m_N_GeV": pp.M_N*1.e-9,
            "rho_t_eV4": rho_t, "rho_core_eV4": rho_core,
            "rho_t_g_cm3": rho_t/G_CM3_TO_EV4, "rho_core_g_cm3": rho_core/G_CM3_TO_EV4,
            "rho_rock_g_cm3": cb.RHO_ROCK/G_CM3_TO_EV4, "rho_xe_g_cm3": cb.RHO_XE/G_CM3_TO_EV4,
            "rho_pb_g_cm3": RHO_PB/G_CM3_TO_EV4,
            "HB": pp.HB, "SN": pp.SN,
            "solar_column_Nr": len(solar["r"])+1, "mass_ratio_max": pp.MASS_RATIO_MAX,
            "pair_grid": [pp.N_SUN, pp.N_P, pp.N_C, pp.PMAX],
        },
        "normalization": pp.normalization_checks(),
        "prior_comparisons": pp.prior_pair_comparisons(solar),
        "opacities": op,
        "tauGamma_thermal_to_typical": pp.mean_opacity_ratio(),
        "pair_convergence": pp.convergence(solar),
        "direct_solar_check_1eV_core_broken_GeV": pp.solar_upper(
            pp.solar_profile(solar, None), 1., benchmarks["1eV"]["core_broken"]["beta_m"]),
        "convergence": linear_convergence(solar, near["beta_m"]),
        "reference_1meV_bm1e15": ref,
        "benchmarks": benchmarks,
        "curves": curves,
    }
    path = os.path.join(OUT_DIR, "symmetron_results.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Saved", os.path.basename(path))


if __name__ == "__main__":
    main()
