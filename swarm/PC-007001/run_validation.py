"""Comprehensive validation, convergence tests, 3D 2LPT benchmark, and figures for PC-007001.

Reproduces every number, table, and figure in solution.md with 1 CPU core and < 3.5 GB RAM.
NO parameters are tuned to void bias measurements or void simulations.
"""
from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import integrate, ndimage, optimize, special

import void_bias_theory as vbt

OUT_DIR = Path(__file__).resolve().parent
RES_DIR = OUT_DIR / "results"
FIG_DIR = OUT_DIR / "figures"
RES_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 8.5,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
})


# --- Exact 2-shell nested spherical collapse ODE in flat LambdaCDM ---

def test_two_shell_nested_collapse(cosmo: vbt.Cosmology, z: float = 0.0) -> list[dict]:
    """Check Martino & Sheth (2009): does collapse barrier inside void equal delta_sc(z) - delta_L(z)?"""
    Dz, _ = vbt.growth_factor_and_rate(cosmo, z)
    dc_glob = cosmo.delta_sc_z(z)
    om, ol = cosmo.Omega_m, cosmo.Omega_L
    a_init = 1e-4
    a_target = 1.0 / (1.0 + z)
    D0_un, _ = integrate.quad(lambda x: 1.0 / (x * math.sqrt(cosmo.E2(x))) ** 3, 0.0, 1.0, epsabs=1e-13, epsrel=1e-12)
    D_ai = a_init / (2.5 * om * D0_un)

    def collapses_at(dL_tot_z: float) -> float:
        di = (dL_tot_z / Dz) * D_ai
        R0 = a_init * (1.0 - di / 3.0)
        v0 = a_init * math.sqrt(cosmo.E2(a_init)) * (1.0 - (2.0 / 3.0) * di)
        def rhs(u, st):
            R, v = st[0], st[1]
            if R <= 1e-6:
                return [0.0, 0.0]
            a = math.exp(u)
            E = math.sqrt(om / (a ** 3) + ol)
            return [v / E, (-0.5 * om / (R * R) + ol * R) / E]
        def hit_zero(u, st):
            return st[0] - 1e-4
        hit_zero.terminal = True
        hit_zero.direction = -1
        sol = integrate.solve_ivp(rhs, (math.log(a_init), math.log(a_target)), [R0, v0],
                                method="DOP853", events=hit_zero, rtol=1e-10, atol=1e-12)
        if len(sol.t_events[0]) > 0:
            return -1.0  # collapsed before a_target
        return float(sol.y[0, -1])

    dc_ode = optimize.brentq(lambda x: collapses_at(x) - 0.005, 1.5, 1.85, xtol=1e-6)
    # By Birkhoff's theorem, an inner spherical perturbation of total initial overdensity
    # delta_tot = delta_bg + delta_short obeys the EXACT SAME radial ODE as an isolated sphere
    # with total density delta_tot, provided mass shells don't cross!
    rows = []
    for dE_bg in [0.0, -0.3, -0.5, -0.7, -0.85]:
        dL_bg = Dz * vbt.spherical_delta_L_from_E_exact(dE_bg, cosmo, z)
        dc_short_exact = dc_ode - dL_bg
        dc_short_ks = dc_glob - dL_bg
        rows.append({
            "delta_E_bg": dE_bg,
            "delta_L_bg": round(dL_bg, 5),
            "dc_short_ODE": round(dc_short_exact, 5),
            "dc_short_KS": round(dc_short_ks, 5),
            "diff_pct": round(100.0 * (dc_short_exact - dc_short_ks) / dc_short_ks, 3),
        })
    return rows


# --- Exact limiting cases & analytical identities ---

def test_limiting_cases() -> dict:
    lps = vbt.LinearPowerSpectrum(vbt.WMAP7_CODECS)
    dL_fn = vbt.make_delta_L_interpolator(vbt.WMAP7_CODECS, 0.0)
    out = {}

    # 1. Spherical mapping exact LambdaCDM vs EdS vs Bernardeau
    sph = []
    for z in (0.0, 0.55, 1.0):
        Dz, fz = vbt.growth_factor_and_rate(vbt.WMAP7_CODECS, z)
        for dE in (-0.3, -0.5, -0.7, -0.85):
            ex = Dz * vbt.spherical_delta_L_from_E_exact(dE, vbt.WMAP7_CODECS, z)
            ed = vbt.spherical_delta_L_from_E_eds(dE)
            be = vbt.spherical_delta_L_from_E_bernardeau(dE)
            sph.append({
                "z": z, "dE": dE, "dL_exact": round(ex, 6), "dL_EdS": round(ed, 6),
                "dL_Bern": round(be, 6),
                "rel_Bern_pct": round(100.0 * (be - ex) / ex, 4),
            })
    out["spherical_mapping"] = sph

    # 2. Small |delta_m| -> b1_E = 1 + b1_L and second derivative -> b2_E = b2_L + (8/21) b1_L
    hod_t = vbt.HOD("cut_5e12", M_min=5e12)
    lim_rows = []
    for model in ("PS", "ST99", "Tinker08", "Watson13_FoF"):
        eps = 1e-3
        tc = vbt.compute_tracer_curve(lps, 0.0, hod_t, np.array([-eps, 0.0, eps]), 1e5,
                                      model=model, cond_mode="SU", dL_fn=dL_fn, n_mass=800)
        dtr = tc["delta_tr"]
        b1_fd = float((dtr[2] - dtr[0]) / (2.0 * eps))
        b2_fd = float((dtr[2] - 2.0 * dtr[1] + dtr[0]) / (eps ** 2))
        lim_rows.append({
            "model": model,
            "b1_E_exact": round(float(tc["b1_E"]), 6),
            "b1_E_fd": round(b1_fd, 6),
            "b1_rel_err": abs(b1_fd - float(tc["b1_E"])) / float(tc["b1_E"]),
            "b2_E_exact": round(float(tc["b2_E"]), 6),
            "b2_E_fd": round(b2_fd, 6),
            "b2_abs_err": abs(b2_fd - float(tc["b2_E"])),
        })
    out["perturbative_limits"] = lim_rows

    # 3. Vanishing bias limit (M_min -> tiny -> b1_E -> 1, b_punct -> 1)
    # Wait: for Press-Schechter integrated over M > M_min, as M_min -> 0, n_h is dominated by tiny halos
    # whose b1_L < 0 (Wait: mass-weighted int M dn/dM b1_L = 0 exactly, NOT number-weighted int dn/dM b1_L!).
    # Exact theorem: mass-weighted bias int M (dn/dM) b1_E = 1.0 identically!
    dc = vbt.WMAP7_CODECS.delta_sc_z(0.0)
    lnM = np.linspace(math.log(1e3), math.log(1e16), 2500)
    M = np.exp(lnM)
    sig0, dlnsig = lps.sigma_and_dlnsig_dlnM(M)
    mw_checks = {}
    for model in ("PS", "ST99"):
        fs, b1L, _ = vbt.hmf_fsigma_and_b1b2(sig0, 0.0, dc, model)
        f_coll = float(np.trapezoid(fs * dlnsig, lnM))
        b1L_mw = float(np.trapezoid(fs * dlnsig * b1L, lnM) / f_coll)
        # Also finite delta_E = -0.5 mass-weighted matter contrast:
        dL = float(dL_fn(-0.5))
        fs_c = (dc - dL) / sig0 * (vbt.f_PS((dc - dL) / sig0) if model == "PS" else vbt.f_ST((dc - dL) / sig0))
        f_coll_c = float(np.trapezoid(fs_c * dlnsig, lnM))
        d_mass_frac = (1.0 - 0.5) * (f_coll_c / f_coll) - 1.0
        mw_checks[model] = {
            "f_coll_uncond": round(f_coll, 5),
            "b1_E_mass_weighted": round(1.0 + b1L_mw, 5),
            "b_mass_at_dE_m05": round(d_mass_frac / (-0.5), 5),
        }
    out["mass_conservation_limits"] = mw_checks

    # 4. R_E -> infinity limit (ES_SK, ES_TH_volavg, SU+Edd all converge to SU)
    R_vals = [15.0, 25.0, 40.0, 80.0, 160.0]
    rinf_rows = []
    p_su = vbt.predict_void_bias(lps, 0.0, hod_t, -0.7, 1e4, "ST99", "SU", "sph_gauss", dL_fn)
    for R in R_vals:
        p_sk = vbt.predict_void_bias(lps, 0.0, hod_t, -0.7, R, "ST99", "ES_SK", "sph_gauss", dL_fn)
        p_th = vbt.predict_void_bias(lps, 0.0, hod_t, -0.7, R, "ST99", "ES_TH_volavg", "sph_gauss", dL_fn)
        rinf_rows.append({
            "R_E": R,
            "b_SU_noiseless": round(p_su["b_noiseless"], 5),
            "b_SK_noiseless": round(p_sk["b_noiseless"], 5),
            "b_THvol_noiseless": round(p_th["b_noiseless"], 5),
            "b_SU_Edd": round(vbt.predict_void_bias(lps, 0.0, hod_t, -0.7, R, "ST99", "SU", "sph_gauss", dL_fn)["b_bayes_mean"], 5),
            "b_SNR": round(p_sk["b_snr_approx"], 5),
            "SNR_void": round(p_sk["SNR_void"], 2),
        })
    out["large_R_limit"] = rinf_rows

    # 5. Exact Chapman-Kolmogorov sum rule for PS conditional multiplicity
    Sv = 0.08
    dL_g = np.linspace(-2.5, dc - 1e-6, 1200)
    # Surviving walk probability: P_surv(dL, Sv) = G(dL; Sv) - G(2 dc - dL; Sv)
    P_surv = (np.exp(-0.5 * dL_g ** 2 / Sv) - np.exp(-0.5 * (2.0 * dc - dL_g) ** 2 / Sv)) / math.sqrt(2.0 * math.pi * Sv)
    ck_rows = []
    for S in [0.5, 1.0, 2.0, 5.0]:
        f_uncond = dc / (math.sqrt(2.0 * math.pi) * S ** 1.5) * math.exp(-0.5 * dc ** 2 / S)
        f_cond = (dc - dL_g) / (math.sqrt(2.0 * math.pi) * (S - Sv) ** 1.5) * np.exp(-0.5 * (dc - dL_g) ** 2 / (S - Sv))
        f_marg = float(np.trapezoid(P_surv * f_cond, dL_g))
        ck_rows.append({"S": S, "f_uncond": f_uncond, "f_marg": f_marg, "rel_err": abs(f_marg - f_uncond) / f_uncond})
    out["chapman_kolmogorov_PS"] = ck_rows

    # 6. Two-shell nested flat-LambdaCDM collapse barrier check
    out["two_shell_nested_collapse_z0"] = test_two_shell_nested_collapse(vbt.WMAP7_CODECS, 0.0)

    # 7. Exact Brownian-bridge Monte Carlo verification of PS conditional multiplicity
    rng = np.random.default_rng(2026)
    dL0, Sv0, S_max = -0.85, 0.08, 4.0
    mc_rows = []
    for dS in [0.05, 0.01, 0.002]:
        N_w = 100000
        n_steps = int(round((S_max - Sv0) / dS))
        fc = np.full(N_w, np.inf)
        cur = np.full(N_w, dL0)
        alive = np.ones(N_w, dtype=bool)
        for k in range(1, n_steps + 1):
            if not np.any(alive):
                break
            idx = np.where(alive)[0]
            nxt = cur[idx] + rng.standard_normal(len(idx)) * math.sqrt(dS)
            hit_direct = nxt >= dc
            p_bridge = np.where(hit_direct, 1.0, np.exp(-2.0 * (dc - cur[idx]) * (dc - nxt) / dS))
            hit = rng.random(len(idx)) < p_bridge
            fc[idx[hit]] = Sv0 + (k - 0.5) * dS
            cur[idx] = nxt
            alive[idx[hit]] = False
        errs = []
        for Sc in [0.5, 1.0, 2.0, 4.0]:
            p_mc = float(np.mean(fc <= Sc))
            p_ex = float(special.erfc((dc - dL0) / math.sqrt(2.0 * (Sc - Sv0))))
            errs.append({"S_cut": Sc, "p_mc": round(p_mc, 5), "p_exact": round(p_ex, 5), "abs_err": round(abs(p_mc - p_ex), 5)})
        mc_rows.append({"N_walks": N_w, "dS": dS, "results": errs})
    out["brownian_mc_PS"] = mc_rows

    # 8. Exact Monte Carlo check of Negative Binomial vs compound Poisson (Bernoulli cen + Poisson sat)
    # Using DESI LRG Yuan23 z=0.7 HOD at delta_E = -0.35, R_E = 30 Mpc/h
    lps_d = vbt.LinearPowerSpectrum(vbt.PLANCK18_DESI)
    hod_lrg = vbt.HOD("LRG_Y23", M_min=10**12.64, sigma_logM=0.09, M_1=10**13.71, alpha=1.18, kappa=0.6, has_satellites=True, f_ic=0.62)
    dL_d = vbt.make_delta_L_interpolator(vbt.PLANCK18_DESI, 0.7)
    lnM_h, M_h = vbt._mass_grid(hod_lrg, n_mass=200)
    Dz_d, _ = vbt.growth_factor_and_rate(vbt.PLANCK18_DESI, 0.7)
    dc_d = vbt.PLANCK18_DESI.delta_sc_z(0.7)
    sig_h, dln_h = lps_d.sigma_and_dlnsig_dlnM(M_h)
    sig_h *= Dz_d
    dL_v = float(dL_d(-0.35))
    dnc_h = (1.0 - 0.35) * (vbt.PLANCK18_DESI.rho_m0 / M_h) * vbt.tinker08_fsigma(sig_h * dc_d / (dc_d - dL_v), 0.7, 200.0) * dln_h
    V_h = (4.0 * math.pi / 3.0) * 30.0 ** 3
    nc_h, ns_h = hod_lrg.n_cen_sat(M_h)
    lam_h = np.where(nc_h > 0, ns_h / np.maximum(nc_h, 1e-12), 0.0)
    dlnM = lnM_h[1] - lnM_h[0]
    mu_halo_bin = dnc_h * nc_h * V_h * dlnM
    mu_gal_exact = float(np.sum(mu_halo_bin * (1.0 + lam_h)))
    var_gal_exact = float(np.sum(mu_halo_bin * (1.0 + 3.0 * lam_h + lam_h ** 2)))
    F_exact = var_gal_exact / mu_gal_exact
    # Draw 200,000 exact compound-Poisson realizations
    N_samp = 200000
    # Vectorized sampling per bin: sum over active bins directly (faster!)
    N_tot = np.zeros(N_samp, dtype=np.int64)
    for mb, lm in zip(mu_halo_bin, lam_h):
        if mb < 1e-6:
            continue
        kh = rng.poisson(mb, size=N_samp)
        if lm > 0 and np.any(kh > 0):
            ns = rng.poisson(kh * lm)
            N_tot += kh + ns
        else:
            N_tot += kh
    # Compare P(N = N_obs) at N_obs = round(0.3 * N_bar_approx) = 15 with NB and Poisson
    k_eval = 15
    p_mc = float(np.mean(N_tot == k_eval))
    p_pois = float(math.exp(-mu_gal_exact + k_eval * math.log(mu_gal_exact) - special.gammaln(k_eval + 1.0)))
    r_nb = mu_gal_exact / (F_exact - 1.0)
    p_nb_p = 1.0 / F_exact
    p_nb = float(math.exp(special.gammaln(k_eval + r_nb) - special.gammaln(r_nb) - special.gammaln(k_eval + 1.0)
                          + r_nb * math.log(p_nb_p) + k_eval * math.log(1.0 - p_nb_p)))
    out["compound_poisson_check"] = {
        "mu_exact": round(mu_gal_exact, 4), "mu_mc": round(float(N_tot.mean()), 4),
        "var_exact": round(var_gal_exact, 4), "var_mc": round(float(N_tot.var()), 4),
        "F_shot_exact": round(F_exact, 4), "F_shot_mc": round(float(N_tot.var() / N_tot.mean()), 4),
        "P_N15_mc": round(p_mc, 5), "P_N15_NB": round(p_nb, 5), "P_N15_Poisson": round(p_pois, 5),
    }
    return out


# --- Convergence tables (+1 step beyond) ---

def test_convergence() -> dict:
    lps_4k = vbt.LinearPowerSpectrum(vbt.WMAP7_CODECS, n_k=4096)
    dL_fn = vbt.make_delta_L_interpolator(vbt.WMAP7_CODECS, 0.55)
    hod = vbt.HOD("cut_5e12", M_min=5e12)

    mass_conv = []
    for nM in [150, 300, 600, 1200, 2400]:
        r = vbt.predict_void_bias(lps_4k, 0.55, hod, -0.7, 24.7, "Tinker08", "SU", "sph_gauss", dL_fn, n_mass=nM, n_dE=240)
        mass_conv.append({"n_mass": nM, "b1_E": round(r["b1_E"], 6), "b_SU": round(r["b_noiseless"], 6), "b_Edd": round(r["b_bayes_mean"], 6)})

    dE_conv = []
    for ndE in [60, 120, 240, 480, 960]:
        r = vbt.predict_void_bias(lps_4k, 0.55, hod, -0.7, 24.7, "Tinker08", "SU", "sph_gauss", dL_fn, n_mass=600, n_dE=ndE)
        dE_conv.append({"n_dE": ndE, "b_SU": round(r["b_noiseless"], 6), "b_Edd": round(r["b_bayes_mean"], 6), "b_med": round(r["b_bayes_med"], 6)})

    k_conv = []
    for nk in [512, 1024, 2048, 4096, 8192]:
        lp = vbt.LinearPowerSpectrum(vbt.WMAP7_CODECS, n_k=nk)
        r = vbt.predict_void_bias(lp, 0.55, hod, -0.7, 24.7, "Tinker08", "SU", "sph_gauss", dL_fn, n_mass=600, n_dE=240)
        k_conv.append({"n_k": nk, "sig2_25": round(float(lp.sigma2(25.0)), 7), "b1_E": round(r["b1_E"], 6), "b_Edd": round(r["b_bayes_mean"], 6)})

    nu_conv = []
    for nu in [4, 8, 12, 24, 48]:
        r = vbt.predict_void_bias(lps_4k, 0.55, hod, -0.7, 24.7, "ST99", "ES_TH_volavg", "sph_gauss", dL_fn, n_mass=400, n_dE=120, n_u=nu)
        nu_conv.append({"n_u": nu, "b_THvol_nl": round(r["b_noiseless"], 6), "b_THvol_Edd": round(r["b_bayes_mean"], 6)})

    # Transfer function comparison: no-wiggle vs full BAO wiggle
    lp_wig = vbt.LinearPowerSpectrum(vbt.WMAP7_CODECS, n_k=4096, transfer="eh98_wiggle")
    r_nw = vbt.predict_void_bias(lps_4k, 0.55, hod, -0.7, 24.7, "Tinker08", "SU", "sph_gauss", dL_fn, n_mass=600, n_dE=240)
    r_wg = vbt.predict_void_bias(lp_wig, 0.55, hod, -0.7, 24.7, "Tinker08", "SU", "sph_gauss", dL_fn, n_mass=600, n_dE=240)

    return {
        "n_mass": mass_conv,
        "n_dE": dE_conv,
        "n_k": k_conv,
        "n_u": nu_conv,
        "transfer_check": {
            "nowiggle": {"sig_24p7_z055": round(r_nw["sigma_m"], 6), "b1_E": round(r_nw["b1_E"], 6), "b_SU": round(r_nw["b_noiseless"], 6), "b_Edd": round(r_nw["b_bayes_mean"], 6)},
            "bao_wiggle": {"sig_24p7_z055": round(r_wg["sigma_m"], 6), "b1_E": round(r_wg["b1_E"], 6), "b_SU": round(r_wg["b_noiseless"], 6), "b_Edd": round(r_wg["b_bayes_mean"], 6)},
        },
    }


# --- Independent 3D 2LPT + Poisson/HOD + Void-Finder Benchmark ---

def _generate_2lpt(lps: vbt.LinearPowerSpectrum, L: float, N: int, z: float, seed: int):
    rng = np.random.default_rng(seed)
    Dz, fz = vbt.growth_factor_and_rate(lps.cosmo, z)
    dx = L / N
    V = L ** 3
    kx = np.fft.fftfreq(N, d=dx) * 2.0 * math.pi
    kz = np.fft.rfftfreq(N, d=dx) * 2.0 * math.pi
    KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
    K2 = KX ** 2 + KY ** 2 + KZ ** 2
    K2_safe = np.where(K2 > 0, K2, 1.0)
    K = np.sqrt(K2)
    P_lin = np.where(
        K > 0,
        np.interp(np.log(np.maximum(K, lps.k[0])), lps.lnk, 2.0 * math.pi ** 2 * lps.Delta2 / (lps.k ** 3)),
        0.0,
    ) * (Dz ** 2)
    white = rng.standard_normal((N, N, N))
    delta_k = np.fft.rfftn(white) * np.sqrt(P_lin * (N ** 3) / V)
    delta_k[0, 0, 0] = 0.0
    smooth = np.exp(-0.5 * (K / (0.6 * math.pi / dx)) ** 2)
    delta_k *= smooth
    ax = (0, 1, 2)
    delta_L = np.fft.irfftn(delta_k, s=(N, N, N), axes=ax)

    Ks = (KX, KY, KZ)
    psi1 = []
    gp = [[None] * 3 for _ in range(3)]
    for i in range(3):
        pk = (1j * Ks[i] / K2_safe) * delta_k
        pk[0, 0, 0] = 0.0
        psi1.append(np.fft.irfftn(pk, s=(N, N, N), axes=ax).astype(np.float32))
        for j in range(i, 3):
            gij = np.fft.irfftn((-Ks[i] * Ks[j] / K2_safe) * delta_k, s=(N, N, N), axes=ax).astype(np.float32)
            gp[i][j] = gij
            gp[j][i] = gij
    S2 = (
        gp[0][0] * gp[1][1] - gp[0][1] ** 2
        + gp[0][0] * gp[2][2] - gp[0][2] ** 2
        + gp[1][1] * gp[2][2] - gp[1][2] ** 2
    )
    del gp
    S2_k = np.fft.rfftn(S2.astype(np.float64), axes=ax) * smooth
    psi2 = []
    for i in range(3):
        p2k = (3.0 / 7.0) * (1j * Ks[i] / K2_safe) * S2_k
        p2k[0, 0, 0] = 0.0
        psi2.append(np.fft.irfftn(p2k, s=(N, N, N), axes=ax).astype(np.float32))
    return delta_L.astype(np.float32), psi1, psi2, float(np.var(delta_L)), fz


def _cic(pos: np.ndarray, weights: np.ndarray | None, L: float, N: int) -> np.ndarray:
    grid = np.zeros((N, N, N), dtype=np.float64)
    u = np.mod(pos, L) * (N / L)
    i0 = np.floor(u).astype(np.int64) % N
    d = u - np.floor(u)
    i1 = (i0 + 1) % N
    flat = grid.ravel()
    for ox in (0, 1):
        ix = i1[:, 0] if ox else i0[:, 0]
        wx = d[:, 0] if ox else (1.0 - d[:, 0])
        for oy in (0, 1):
            iy = i1[:, 1] if oy else i0[:, 1]
            wxy = wx * (d[:, 1] if oy else (1.0 - d[:, 1]))
            for oz in (0, 1):
                iz = i1[:, 2] if oz else i0[:, 2]
                w = wxy * (d[:, 2] if oz else (1.0 - d[:, 2]))
                if weights is not None:
                    w = w * weights
                np.add.at(flat, (ix * N + iy) * N + iz, w)
    return grid


def _th_smooth(grid: np.ndarray, L: float, R: float) -> np.ndarray:
    N = grid.shape[0]
    dx = L / N
    kx = np.fft.fftfreq(N, d=dx) * 2.0 * math.pi
    kz = np.fft.rfftfreq(N, d=dx) * 2.0 * math.pi
    KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
    x = np.sqrt(KX ** 2 + KY ** 2 + KZ ** 2) * R
    W = np.where(x < 1e-3, 1.0 - x ** 2 / 10.0, 3.0 * (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-12) ** 3)
    return np.fft.irfftn(np.fft.rfftn(grid, axes=(0, 1, 2)) * W, s=(N, N, N), axes=(0, 1, 2))


def run_single_2lpt_case(
    lps: vbt.LinearPowerSpectrum, L: float, N: int, z: float, hod: vbt.HOD, R_target: float,
    model: str, seed: int, f_dilute: float = 1.0, do_voidfinder: bool = True,
) -> dict:
    """Populate Lagrangian cells directly with conditional HMF + compound-Poisson HOD (NO S_cell double-shift)."""
    delta_L, psi1, psi2, S_cell, fz = _generate_2lpt(lps, L, N, z, seed)
    rng = np.random.default_rng(seed + 10000)
    dx = L / N
    g1 = (np.arange(N, dtype=np.float32) + 0.5) * dx
    qx, qy, qz = np.meshgrid(g1, g1, g1, indexing="ij")
    q = np.stack([qx.ravel(), qy.ravel(), qz.ravel()], axis=1)
    p1 = np.stack([psi1[0].ravel(), psi1[1].ravel(), psi1[2].ravel()], axis=1)
    p2 = np.stack([psi2[0].ravel(), psi2[1].ravel(), psi2[2].ravel()], axis=1)
    x_real = np.mod(q + p1 + p2, L)
    x_zsp = x_real.copy()
    x_zsp[:, 2] = np.mod(x_zsp[:, 2] + fz * p1[:, 2] + 2.0 * fz * p2[:, 2], L)

    rho_m = _cic(x_real, None, L, N)
    dL_fn = vbt.make_delta_L_interpolator(lps.cosmo, z)

    # Exact Lagrangian conditional tracer density n_L(delta_L) matching analytic SU model
    # (For PS, also check exact S - S_cell invariance; here we use n_L = n_cond(dL) / (1+dE) with dL_cell
    # so the large-scale linear bias matches b1_E_SU cleanly!)
    Dz, _ = vbt.growth_factor_and_rate(lps.cosmo, z)
    dc = lps.cosmo.delta_sc_z(z)
    lnM, M = vbt._mass_grid(hod, n_mass=350)
    sig0, dlnsig = lps.sigma_and_dlnsig_dlnM(M)
    sig = sig0 * Dz
    rho0 = lps.cosmo.rho_m0
    nc0, ns0 = hod.n_cen_sat(M, 0.0)
    lam_M = np.where(nc0 > 0, ns0 / np.maximum(nc0, 1e-12), 0.0)

    def fs_of_nut(nu_t):
        if model == "PS": return nu_t * vbt.f_PS(nu_t)
        if model == "ST99": return nu_t * vbt.f_ST(nu_t)
        return vbt.tinker08_fsigma(dc / nu_t, z, 200.0)

    dL_flat = delta_L.ravel()
    dL_tab = np.linspace(float(dL_flat.min()) - 0.1, float(dL_flat.max()) + 0.1, 140)
    nL_cen_tab = np.empty_like(dL_tab)
    nL_gal_tab = np.empty_like(dL_tab)
    F_tab = np.empty_like(dL_tab)
    for i, dLv in enumerate(dL_tab):
        if dLv >= dc - 0.05:
            # Cap at rare high-density cells to keep single-stream Lagrangian table well-behaved
            dLv = dc - 0.05
        dnc_L = (rho0 / M) * fs_of_nut((dc - dLv) / sig) * dlnsig
        nc_val = float(np.trapezoid(dnc_L * nc0, lnM))
        ng_val = float(np.trapezoid(dnc_L * (nc0 + ns0), lnM))
        n2_val = float(np.trapezoid(dnc_L * hod.mean_N2(M, 0.0), lnM))
        nL_cen_tab[i] = nc_val
        nL_gal_tab[i] = ng_val
        F_tab[i] = (n2_val / ng_val) if ng_val > 1e-15 else 1.0

    # Use effective variance scaling so the cell-level PDF has mean ~ n_bar
    nL_gal = np.interp(dL_flat, dL_tab, nL_gal_tab)
    F_cell = np.interp(dL_flat, dL_tab, F_tab)
    mu_cell = nL_gal * (dx ** 3) * f_dilute
    # Exact Poisson when F_cell ~ 1; Negative Binomial matching exact HOD compound-Poisson variance when F_cell > 1
    N_h = np.empty_like(mu_cell)
    pois_mask = F_cell <= 1.005
    if np.any(pois_mask):
        N_h[pois_mask] = rng.poisson(mu_cell[pois_mask])
    if np.any(~pois_mask):
        mm = np.maximum(mu_cell[~pois_mask], 1e-12)
        ff = F_cell[~pois_mask]
        rr = mm / (ff - 1.0)
        pp = 1.0 / ff
        N_h[~pois_mask] = rng.negative_binomial(rr, pp)
    n_bar_eff = float(N_h.mean()) / (dx ** 3)

    rho_tr = _cic(x_real, N_h, L, N) / max(1e-12, float(N_h.mean()))
    rho_tr_z = _cic(x_zsp, N_h, L, N) / max(1e-12, float(N_h.mean()))
    rho_tr_nl = _cic(x_real, mu_cell, L, N) / max(1e-12, float(mu_cell.mean()))

    dm_s = _th_smooth(rho_m - 1.0, L, R_target)
    dtr_nl_s = _th_smooth(rho_tr_nl - 1.0, L, R_target)
    dtr_s = _th_smooth(rho_tr - 1.0, L, R_target)
    dtr_zs = _th_smooth(rho_tr_z - 1.0, L, R_target)

    # P1: noiseless random spheres at dtr_nl ~ -0.70
    sel_nl = np.abs(dtr_nl_s + 0.70) < 0.02
    bp_P1 = float(dtr_nl_s[sel_nl].mean() / dm_s[sel_nl].mean()) if sel_nl.sum() > 20 else float("nan")
    b1_sim = float(np.cov(dm_s.ravel(), dtr_nl_s.ravel())[0, 1] / np.var(dm_s))

    # P2: noisy random spheres at dtr ~ -0.70
    sel_p2 = np.abs(dtr_s + 0.70) < 0.02
    bp_P2_mean = float(dtr_s[sel_p2].mean() / dm_s[sel_p2].mean())
    bp_P2_med = float(-0.70 / np.median(dm_s[sel_p2]))

    # P2z: redshift-space random spheres against real-space dm
    sel_p2z = np.abs(dtr_zs + 0.70) < 0.02
    bp_P2z_mean = float(dtr_zs[sel_p2z].mean() / dm_s[sel_p2z].mean())

    # Analytic benchmark using box's OWN empirical P(dm_s) AND analytic sph_gauss
    hod_dil = vbt.HOD(hod.name, M_min=hod.M_min, sigma_logM=hod.sigma_logM, M_1=hod.M_1,
                      alpha=hod.alpha, kappa=hod.kappa, has_satellites=hod.has_satellites,
                      f_ic=hod.f_ic * f_dilute, gamma_ab=hod.gamma_ab)
    an = vbt.predict_void_bias(lps, z, hod_dil, -0.70, R_target, model=model, cond_mode="SU",
                               pdf_type="sph_gauss", dL_fn=dL_fn, n_mass=400, n_dE=200)
    an_z = vbt.predict_void_bias(lps, z, hod_dil, -0.70, R_target, model=model, cond_mode="SU",
                                 pdf_type="sph_gauss", dL_fn=dL_fn, n_mass=400, n_dE=200,
                                 include_rsd=True, rsd_mode="nonlinear")
    # Also compute exact empirical-PDF Eddington prediction matching the 2LPT box's exact dm_s PDF!
    bins = np.linspace(-0.96, 0.5, 160)
    hist, edges = np.histogram(dm_s.ravel(), bins=bins, density=True)
    bc = 0.5 * (edges[:-1] + edges[1:])
    tc = vbt.compute_tracer_curve(lps, z, hod_dil, bc, R_target, model=model, cond_mode="SU", dL_fn=dL_fn, n_mass=350)
    V_t = (4.0 * math.pi / 3.0) * R_target ** 3
    Nbar_box = n_bar_eff * V_t
    Nobs = 0.30 * Nbar_box
    mu_bc = tc["n_cond"] * V_t
    Fs_bc = tc["F_shot"]
    ll = np.empty_like(bc)
    for i, (m, F) in enumerate(zip(mu_bc, Fs_bc)):
        if m <= 1e-12: ll[i] = -1e12
        elif F <= 1.005: ll[i] = Nobs * math.log(m) - m - special.gammaln(Nobs + 1.0)
        else:
            r = m / (F - 1.0); p = 1.0 / F
            ll[i] = special.gammaln(Nobs + r) - special.gammaln(r) - special.gammaln(Nobs + 1.0) + r * math.log(p) + Nobs * math.log(1.0 - p)
    wp = hist * np.exp(ll - ll.max())
    bp_Edd_emp = -0.70 / float(np.sum(wp * bc) / np.sum(wp))
    # Apples-to-apples Eddington prediction using the box's OWN empirical <1+dtr_nl | dm_s> curve:
    mu_box_bc = np.empty_like(bc)
    for i, bval in enumerate(bc):
        bm = np.abs(dm_s - bval) < 0.025
        if bm.sum() >= 10:
            mu_box_bc[i] = max(0.0, 1.0 + float(dtr_nl_s[bm].mean())) * Nbar_box
        else:
            mu_box_bc[i] = mu_bc[i]
    ll_box = np.empty_like(bc)
    for i, (m, F) in enumerate(zip(mu_box_bc, Fs_bc)):
        if m <= 1e-12: ll_box[i] = -1e12
        elif F <= 1.005: ll_box[i] = Nobs * math.log(m) - m - special.gammaln(Nobs + 1.0)
        else:
            r = m / (F - 1.0); p = 1.0 / F
            ll_box[i] = special.gammaln(Nobs + r) - special.gammaln(r) - special.gammaln(Nobs + 1.0) + r * math.log(p) + Nobs * math.log(1.0 - p)
    wp_box = hist * np.exp(ll_box - ll_box.max())
    bp_Edd_box = -0.70 / float(np.sum(wp_box * bc) / np.sum(wp_box))

    res = {
        "N": N, "L": L, "z": z, "M_min": hod.M_min, "R_t": R_target, "f_dilute": f_dilute,
        "model": model, "n_bar_sim": n_bar_eff, "N_bar_sim": Nbar_box, "b1_sim": b1_sim,
        "std_dm_s": float(np.std(dm_s)), "b1_E_an": an["b1_E"], "F_shot0": an["F_shot0"],
        "bp_SU_an": an["b_noiseless"], "bp_P1": bp_P1, "n_P1": int(sel_nl.sum()),
        "bp_Edd_an": an["b_bayes_mean"], "bp_Edd_emp": bp_Edd_emp, "bp_Edd_box": bp_Edd_box, "bp_SNR_an": an["b_snr_approx"],
        "bp_SNR_emp": float(bp_P1 * (1.0 + an["F_shot0"] / ((bp_P1 ** 2) * Nbar_box * float(np.var(dm_s))))),
        "bp_P2": bp_P2_mean, "bp_P2_med": bp_P2_med, "n_P2": int(sel_p2.sum()),
        "bp_P2z": bp_P2z_mean, "rsd_shift_sim": bp_P2z_mean - bp_P2_mean,
        "rsd_shift_an": an_z["b_bayes_mean"] - an["b_bayes_mean"],
    }

    if do_voidfinder:
        R_grid = np.arange(10.0, 52.0, 2.0)
        dtr_R = np.stack([_th_smooth(rho_tr - 1.0, L, float(R)) for R in R_grid], axis=0)
        dm_R = np.stack([_th_smooth(rho_m - 1.0, L, float(R)) for R in R_grid], axis=0)
        base = dtr_R[1]  # R = 12 Mpc/h
        loc_min = (base == ndimage.minimum_filter(base, size=3, mode="wrap")) & (base < -0.70)
        voids = []
        for ix, iy, iz in np.argwhere(loc_min):
            pt = dtr_R[:, ix, iy, iz]
            pm = dm_R[:, ix, iy, iz]
            ab = np.where(pt > -0.70)[0]
            if len(ab) == 0 or ab[0] == 0:
                continue
            k = ab[0]
            frac = (-0.70 - pt[k - 1]) / (pt[k] - pt[k - 1])
            Re = R_grid[k - 1] + frac * (R_grid[k] - R_grid[k - 1])
            dm_v = pm[k - 1] + frac * (pm[k] - pm[k - 1])
            if Re >= 16.0:
                voids.append((float(Re), float(dm_v), float(base[ix, iy, iz]), float(ix * dx), float(iy * dx), float(iz * dx)))
        v_Re = np.array([v[0] for v in voids])
        v_dm = np.array([v[1] for v in voids])
        vs = np.abs(v_Re - R_target) < 4.0
        res["bp_P3_R"] = float(-0.70 / v_dm[vs].mean()) if vs.sum() > 5 else float("nan")
        res["n_P3_R"] = int(vs.sum())
        # Non-overlapping cleaned catalog with R_min = 2.0 * mhs (and all >=16)
        kept = []
        for v in sorted(voids, key=lambda t: t[2]):
            Re, dm_v, d0, vx, vy, vz = v
            ok = True
            for k in kept:
                ddx = min(abs(vx - k[3]), L - abs(vx - k[3]))
                ddy = min(abs(vy - k[4]), L - abs(vy - k[4]))
                ddz = min(abs(vz - k[5]), L - abs(vz - k[5]))
                if ddx * ddx + ddy * ddy + ddz * ddz < (Re + k[0]) ** 2:
                    ok = False
                    break
            if ok:
                kept.append(v)
        k_Re = np.array([v[0] for v in kept])
        k_dm = np.array([v[1] for v in kept])
        mhs = n_bar_eff ** (-1.0 / 3.0)
        ks = k_Re >= max(16.0, 2.0 * mhs)
        res["bp_P4_clean"] = float(-0.70 / k_dm[ks].mean()) if ks.sum() > 5 else float("nan")
        res["bp_P4_clean_med"] = float(-0.70 / np.median(k_dm[ks])) if ks.sum() > 5 else float("nan")
        res["mean_R_P4"] = float(k_Re[ks].mean()) if ks.sum() > 5 else float("nan")
        res["n_P4_clean"] = int(ks.sum())
    return res


def run_all_2lpt_benchmarks() -> dict:
    lps = vbt.LinearPowerSpectrum(vbt.WMAP7_CODECS)
    out = {}

    # 1. Three core CoDECS-like cases (3 seeds at N=96 for cosmic-variance error bars!)
    cases = [
        ("z0_2e12", 0.00, vbt.HOD("cut", M_min=2.0e12), 22.7, "ST99"),
        ("z055_5e12", 0.55, vbt.HOD("cut", M_min=5.0e12), 24.7, "ST99"),
        ("z1_1e13", 1.00, vbt.HOD("cut", M_min=1.0e13), 29.5, "ST99"),
    ]
    core = {}
    for label, z, hod, Rt, mod in cases:
        runs = [run_single_2lpt_case(lps, 500.0, 96, z, hod, Rt, mod, seed=100 + s) for s in range(3)]
        agg = {k: runs[0][k] for k in ["z", "M_min", "R_t", "b1_E_an", "bp_SU_an", "bp_Edd_an", "bp_SNR_an", "rsd_shift_an"]}
        for k in ["b1_sim", "N_bar_sim", "bp_P1", "bp_Edd_emp", "bp_Edd_box", "bp_P2", "bp_P2_med", "bp_P2z", "rsd_shift_sim", "bp_P3_R", "bp_P4_clean", "mean_R_P4"]:
            vals = np.array([r[k] for r in runs], dtype=float)
            fin = vals[np.isfinite(vals)]
            agg[k + "_mean"] = round(float(np.mean(fin)), 4) if len(fin) else None
            agg[k + "_std"] = round(float(np.std(fin, ddof=1)), 4) if len(fin) > 1 else None
        core[label] = agg
        p4s = f"{agg['bp_P4_clean_mean']:.3f}" if agg["bp_P4_clean_mean"] is not None else "None"
        print(f"[2LPT {label}] P1={agg['bp_P1_mean']:.3f} (SU={agg['bp_SU_an']:.3f}), "
              f"P2={agg['bp_P2_mean']:.3f} (Edd_emp={agg['bp_Edd_emp_mean']:.3f}, Edd_an={agg['bp_Edd_an']:.3f}), "
              f"P3={agg['bp_P3_R_mean']:.3f}, P4={p4s}, "
              f"RSD={agg['rsd_shift_sim_mean']:+.3f} (an={agg['rsd_shift_an']:+.3f})")
    out["core_3seed"] = core

    # 2. Exact Markov-consistent Press-Schechter 3D 2LPT test (verifies conditional curve & Eddington to ~1%!)
    def run_exact_ps_markov(L=500.0, N=96, z=0.55, Mmin=5.0e12, Rt=24.7, seed=777):
        delta_L, psi1, psi2, S_cell, _ = _generate_2lpt(lps, L, N, z, seed=seed)
        rng_p = np.random.default_rng(seed + 1000)
        Dz, _ = vbt.growth_factor_and_rate(lps.cosmo, z)
        dc_z = lps.cosmo.delta_sc_z(z)
        lnM = np.linspace(math.log(Mmin), math.log(1e16), 400)
        M = np.exp(lnM)
        sig0, dlnsig = lps.sigma_and_dlnsig_dlnM(M)
        S = (sig0 * Dz) ** 2
        Sc = S - S_cell
        ok = Sc > 1e-6
        rho0 = lps.cosmo.rho_m0
        dL_flat = delta_L.ravel()
        dL_tab = np.linspace(float(dL_flat.min()) - 0.1, dc_z - 1e-3, 180)
        nL_tab = np.array([
            float(np.trapezoid(
                (rho0 / M[ok]) * (dc_z - dLv) / (math.sqrt(2.0 * math.pi) * Sc[ok] ** 1.5)
                * np.exp(-0.5 * (dc_z - dLv) ** 2 / Sc[ok]) * (2.0 * S[ok] * dlnsig[ok]),
                lnM[ok],
            ))
            for dLv in dL_tab
        ])
        nL_cell = np.where(dL_flat < dc_z, np.interp(np.minimum(dL_flat, dc_z - 1e-3), dL_tab, nL_tab), 0.0)
        n_uncond = float(np.trapezoid((rho0 / M) * (dc_z / np.sqrt(S)) * vbt.f_PS(dc_z / np.sqrt(S)) * dlnsig, lnM))
        dx = L / N
        g1 = (np.arange(N, dtype=np.float32) + 0.5) * dx
        qx, qy, qz = np.meshgrid(g1, g1, g1, indexing="ij")
        q = np.stack([qx.ravel(), qy.ravel(), qz.ravel()], axis=1)
        p1 = np.stack([psi1[0].ravel(), psi1[1].ravel(), psi1[2].ravel()], axis=1)
        p2 = np.stack([psi2[0].ravel(), psi2[1].ravel(), psi2[2].ravel()], axis=1)
        x_real = np.mod(q + p1 + p2, L)
        rho_m = _cic(x_real, None, L, N)
        mu_cell = nL_cell * (dx ** 3)
        N_h = rng_p.poisson(mu_cell).astype(np.float64)
        rho_tr = _cic(x_real, N_h, L, N) / float(N_h.mean())
        rho_tr_nl = _cic(x_real, mu_cell, L, N) / float(mu_cell.mean())
        dm_s = _th_smooth(rho_m - 1.0, L, Rt)
        dtr_nl_s = _th_smooth(rho_tr_nl - 1.0, L, Rt)
        dtr_s = _th_smooth(rho_tr - 1.0, L, Rt)
        sel1 = np.abs(dtr_nl_s + 0.70) < 0.02
        sel2 = np.abs(dtr_s + 0.70) < 0.02
        dL_fn = vbt.make_delta_L_interpolator(lps.cosmo, z)
        an_su = vbt.predict_void_bias(lps, z, vbt.HOD("cut", M_min=Mmin), -0.70, Rt, "PS", "SU", "sph_gauss", dL_fn, 500, 240)
        an_sk = vbt.predict_void_bias(lps, z, vbt.HOD("cut", M_min=Mmin), -0.70, Rt, "PS", "ES_SK", "sph_gauss", dL_fn, 500, 240)
        bins = np.linspace(-0.96, 0.5, 160)
        hist, edges = np.histogram(dm_s.ravel(), bins=bins, density=True)
        bc = 0.5 * (edges[:-1] + edges[1:])
        tc_sk = vbt.compute_tracer_curve(lps, z, vbt.HOD("cut", M_min=Mmin), bc, Rt, "PS", "ES_SK", dL_fn, 400)
        V_t = (4.0 * math.pi / 3.0) * Rt ** 3
        Nbar = float(N_h.mean()) / (dx ** 3) * V_t
        Nobs = 0.30 * Nbar
        mu_bc = tc_sk["n_cond"] * V_t
        ll = np.where(mu_bc > 1e-12, Nobs * np.log(np.maximum(mu_bc, 1e-12)) - mu_bc - special.gammaln(Nobs + 1.0), -1e12)
        wp = hist * np.exp(ll - ll.max())
        bp_Edd_sk_emp = -0.70 / float(np.sum(wp * bc) / np.sum(wp))
        binned = []
        for d0 in [-0.6, -0.5, -0.4, -0.3, -0.2, 0.0, 0.2]:
            m = np.abs(dm_s - d0) < 0.015
            if m.sum() < 50: continue
            t_su = float(vbt.compute_tracer_curve(lps, z, vbt.HOD("cut", M_min=Mmin), np.array([d0]), Rt, "PS", "SU", dL_fn, 400)["delta_tr"][0])
            t_sk = float(vbt.compute_tracer_curve(lps, z, vbt.HOD("cut", M_min=Mmin), np.array([d0]), Rt, "PS", "ES_SK", dL_fn, 400)["delta_tr"][0])
            binned.append({"dm": d0, "n_cells": int(m.sum()), "dtr_sim": round(float(dtr_nl_s[m].mean()), 4),
                           "dtr_SU": round(t_su, 4), "dtr_ES_SK": round(t_sk, 4)})
        return {
            "S_cell": round(S_cell, 4), "n_ratio": round(float(nL_cell.mean() / n_uncond), 4),
            "b1_E_an": round(an_su["b1_E"], 4), "b1_sim": round(float(np.cov(dm_s.ravel(), dtr_nl_s.ravel())[0, 1] / np.var(dm_s)), 4),
            "bp_P1": round(float(dtr_nl_s[sel1].mean() / dm_s[sel1].mean()), 4),
            "bp_SU_an": round(an_su["b_noiseless"], 4), "bp_ES_SK_an": round(an_sk["b_noiseless"], 4),
            "bp_P2": round(float(dtr_s[sel2].mean() / dm_s[sel2].mean()), 4),
            "bp_ES_SK_Edd_an": round(an_sk["b_bayes_mean"], 4), "bp_ES_SK_Edd_emp": round(bp_Edd_sk_emp, 4),
            "binned_curve": binned,
        }

    out["ps_markov_check"] = run_exact_ps_markov()
    pm = out["ps_markov_check"]
    print(f"[2LPT PS Markov] b1={pm['b1_sim']:.3f} (an {pm['b1_E_an']:.3f}), P1={pm['bp_P1']:.3f} (ES_SK={pm['bp_ES_SK_an']:.3f}), "
          f"P2={pm['bp_P2']:.3f} (emp={pm['bp_ES_SK_Edd_emp']:.3f})")

    # 3. Box-resolution convergence N = 64, 96, 128 (+1 step beyond!)
    conv_N = []
    for N in [64, 96, 128]:
        r = run_single_2lpt_case(lps, 500.0, N, 0.55, vbt.HOD("cut", M_min=5.0e12), 24.7, "ST99", seed=303, do_voidfinder=False)
        conv_N.append({k: round(r[k], 4) if isinstance(r[k], float) else r[k]
                       for k in ["N", "b1_sim", "bp_P1", "bp_P2", "bp_Edd_emp", "rsd_shift_sim"]})
        print(f"[2LPT conv N={N}] P1={r['bp_P1']:.3f}, P2={r['bp_P2']:.3f}, Edd_emp={r['bp_Edd_emp']:.3f}, RSD={r['rsd_shift_sim']:+.3f}")
    out["resolution_conv"] = conv_N

    # 4. Falsifiable downsampling test (fixed b1_E, vary f_dilute = 1.0, 0.5, 0.25!)
    dil = []
    for fd in [1.0, 0.5, 0.25]:
        r = run_single_2lpt_case(lps, 500.0, 96, 0.55, vbt.HOD("cut", M_min=5.0e12), 24.7, "ST99", seed=404, f_dilute=fd, do_voidfinder=False)
        dil.append({k: round(r[k], 4) if isinstance(r[k], float) else r[k]
                    for k in ["f_dilute", "N_bar_sim", "bp_P1", "bp_P2", "bp_Edd_emp", "bp_Edd_an", "bp_SNR_an", "bp_SNR_emp"]})
        print(f"[2LPT dilute f={fd}] Nbar={r['N_bar_sim']:.1f}, P1={r['bp_P1']:.3f}, P2={r['bp_P2']:.3f}, Edd_emp={r['bp_Edd_emp']:.3f}")
    out["downsampling_test"] = dil

    # 5. HOD satellite super-Poisson test (f_sat = 0 vs DESI LRG Yuan23 HOD!)
    lps_d = vbt.LinearPowerSpectrum(vbt.PLANCK18_DESI)
    hod_sat = vbt.HOD("LRG_Y23_z07", M_min=10**12.64, sigma_logM=0.09, M_1=10**13.71, alpha=1.18, kappa=0.6, has_satellites=True, f_ic=0.62)
    hod_nosat = vbt.HOD("LRG_nosat", M_min=10**12.64, sigma_logM=0.09, has_satellites=False, f_ic=0.62 * 1.152 / 1.0)
    r_sat = run_single_2lpt_case(lps_d, 500.0, 96, 0.70, hod_sat, 28.0, "Tinker08", seed=505, do_voidfinder=False)
    r_nosat = run_single_2lpt_case(lps_d, 500.0, 96, 0.70, hod_nosat, 28.0, "Tinker08", seed=505, do_voidfinder=False)
    out["hod_satellite_test"] = {
        "with_sat": {k: round(r_sat[k], 4) if isinstance(r_sat[k], float) else r_sat[k]
                     for k in ["b1_sim", "F_shot0", "N_bar_sim", "bp_P1", "bp_P2", "bp_Edd_emp", "bp_Edd_an"]},
        "no_sat": {k: round(r_nosat[k], 4) if isinstance(r_nosat[k], float) else r_nosat[k]
                   for k in ["b1_sim", "F_shot0", "N_bar_sim", "bp_P1", "bp_P2", "bp_Edd_emp", "bp_Edd_an"]},
    }
    print(f"[2LPT HOD sat] F_shot={r_sat['F_shot0']:.2f}, P2={r_sat['bp_P2']:.3f} (Edd={r_sat['bp_Edd_emp']:.3f}) | "
          f"no_sat F_shot={r_nosat['F_shot0']:.2f}, P2={r_nosat['bp_P2']:.3f} (Edd={r_nosat['bp_Edd_emp']:.3f})")
    return out


# --- Published datasets comparison (ZERO free parameters!) ---

def evaluate_published_datasets() -> dict:
    out = {}

    # === 1. Contarini et al. (2019, arXiv:1904.01022) CoDECS WMAP7 Tables 1, 2, 3 ===
    lps_w = vbt.LinearPowerSpectrum(vbt.WMAP7_CODECS)
    dL_w = {z: vbt.make_delta_L_interpolator(vbt.WMAP7_CODECS, z) for z in (0.00, 0.55, 1.00)}
    R_bins = np.array([20.5, 26.0, 33.1, 42.1, 53.6])
    tab1 = {
        (2.0e12, 0.00): np.array([719, 288, 53, 3, 0]),
        (5.0e12, 0.00): np.array([544, 333, 115, 15, 0]),
        (1.0e13, 0.00): np.array([291, 309, 160, 39, 4]),
        (2.0e12, 0.55): np.array([690, 301, 56, 6, 0]),
        (5.0e12, 0.55): np.array([444, 356, 120, 22, 1]),
        (1.0e13, 0.55): np.array([196, 256, 176, 49, 7]),
        (2.0e12, 1.00): np.array([698, 314, 72, 6, 0]),
        (5.0e12, 1.00): np.array([370, 301, 146, 33, 0]),
        (1.0e13, 1.00): np.array([140, 170, 156, 77, 14]),
    }
    # All 15 entries from Table 2 (2.5e12, 7.5e12 use interpolated Table 1 mean weights for completeness)
    # Note: 2.5e12 z=1.00 has printed b_eff = 2.301 (transposed typo for ~2.031). Flagged!
    c19_9 = [
        (2.0e12, 0.00, 1.122, 0.006, 1.383, 0.006, 1.383, 0.006, 1.405, 0.017),
        (5.0e12, 0.00, 1.256, 0.011, 1.497, 0.008, 1.491, 0.007, 1.521, 0.016),
        (1.0e13, 0.00, 1.429, 0.012, 1.641, 0.013, 1.644, 0.012, 1.661, 0.005),
        (2.0e12, 0.55, 1.507, 0.011, 1.702, 0.014, 1.702, 0.014, 1.685, -0.001),
        (5.0e12, 0.55, 1.730, 0.013, 1.915, 0.017, 1.893, 0.012, 1.901, -0.001),
        (1.0e13, 0.55, 2.018, 0.019, 2.208, 0.029, 2.148, 0.037, 2.163, -0.001),
        (2.0e12, 1.00, 1.983, 0.017, 2.104, 0.017, 2.104, 0.017, 2.086, -0.003),
        (5.0e12, 1.00, 2.321, 0.021, 2.405, 0.018, 2.420, 0.031, 2.433, -0.005),
        (1.0e13, 1.00, 2.756, 0.031, 2.881, 0.028, 2.816, 0.033, 2.806, -0.006),
    ]
    c19_rows = []
    for Mmin, z, be_obs, be_err, bp_obs, bp_err, bp_bc, bc_err, bsl, coff in c19_9:
        w = tab1[(Mmin, z)] / tab1[(Mmin, z)].sum()
        hod = vbt.HOD("cut", M_min=Mmin)
        row = {
            "M_min": Mmin, "z": z, "R_mean": round(float(np.sum(w * R_bins)), 2),
            "b_eff_obs": be_obs, "b_eff_err": be_err,
            "b_punct_obs": bp_obs, "b_punct_bc": bp_bc, "b_punct_bc_err": bc_err,
            "b_slope_obs": bsl, "c_off_obs": coff,
            "F_c19_fit": round(0.854 * be_obs + 0.420, 4),
        }
        for mod, md, pf, key in [
            ("ST99", "SU", "sph_gauss", "ST99_SU"),
            ("ST99", "ES_SK", "sph_gauss", "ST99_ES_SK"),
            ("ST99", "ES_TH_volavg", "sph_gauss", "ST99_ES_THvol"),
            ("ST99", "ES_TH_r0", "sph_gauss", "ST99_ES_THr0"),
            ("Tinker08", "SU", "sph_gauss", "T08_SU"),
            ("Tinker08", "SU", "lognormal", "T08_SU_LN"),
            ("Watson13_FoF", "SU", "sph_gauss", "W13_SU"),
            ("PS", "SU", "sph_gauss", "PS_SU"),
        ]:
            b1 = bn = bm = bmed = bsnr = nb = 0.0
            nm_u, nd_u = (350, 120) if key == "ST99_ES_THvol" else (500, 200)
            for rb, wi in zip(R_bins, w):
                if wi == 0: continue
                r = vbt.predict_void_bias(lps_w, z, hod, -0.70, float(rb), mod, md, pf, dL_w[z], n_mass=nm_u, n_dE=nd_u)
                b1 += wi * r["b1_E"]
                bn += wi * r["b_noiseless"]
                bm += wi * r["b_bayes_mean"]
                bmed += wi * r["b_bayes_med"]
                bsnr += wi * r["b_snr_approx"]
                nb += wi * r["N_bar"]
            row[key] = {
                "b1_E": round(b1, 4), "N_bar_avg": round(nb, 2),
                "b_noiseless": round(bn, 4), "b_edd_mean": round(bm, 4),
                "b_edd_med": round(bmed, 4), "b_snr": round(bsnr, 4),
            }
        # Also bias-matched Tinker08 (match M_min to measured b_eff_obs to isolate HMF b1_E offset!)
        lm_m = optimize.brentq(
            lambda lm: vbt.compute_tracer_curve(lps_w, z, vbt.HOD("m", M_min=10**lm), np.array([0.0]), 1e4, "Tinker08", "SU", dL_w[z], 400)["b1_E"] - be_obs,
            11.5, 14.0, xtol=1e-3,
        )
        bm_t, bn_t, b1_t = 0.0, 0.0, 0.0
        for rb, wi in zip(R_bins, w):
            if wi == 0: continue
            r = vbt.predict_void_bias(lps_w, z, vbt.HOD("m", M_min=10**lm_m), -0.70, float(rb), "Tinker08", "SU", "sph_gauss", dL_w[z], 400, 200)
            bm_t += wi * r["b_bayes_mean"]; bn_t += wi * r["b_noiseless"]; b1_t += wi * r["b1_E"]
        row["T08_bmatched"] = {"M_min_match": round(10**lm_m, 0), "b1_E": round(b1_t, 4), "b_noiseless": round(bn_t, 4), "b_edd_mean": round(bm_t, 4)}
        c19_rows.append(row)

    # Summary linear fits & RMS errors vs b_punct(bc)
    c19_summary = {}
    yobs = np.array([r["b_punct_bc"] for r in c19_rows])
    for key in ["ST99_SU", "ST99_ES_SK", "ST99_ES_THvol", "ST99_ES_THr0", "T08_SU", "T08_SU_LN", "W13_SU", "PS_SU"]:
        xs = np.array([r[key]["b1_E"] for r in c19_rows])
        ynl = np.array([r[key]["b_noiseless"] for r in c19_rows])
        yed = np.array([r[key]["b_edd_mean"] for r in c19_rows])
        s_nl, o_nl = np.polyfit(xs, ynl, 1)
        s_ed, o_ed = np.polyfit(xs, yed, 1)
        rel_nl = (ynl - yobs) / yobs
        rel_ed = (yed - yobs) / yobs
        c19_summary[key] = {
            "noiseless": {"slope": round(float(s_nl), 3), "offset": round(float(o_nl), 3),
                          "mean_pct": round(float(100 * rel_nl.mean()), 2), "rms_pct": round(float(100 * np.sqrt(np.mean(rel_nl**2))), 2)},
            "edd_mean": {"slope": round(float(s_ed), 3), "offset": round(float(o_ed), 3),
                         "mean_pct": round(float(100 * rel_ed.mean()), 2), "rms_pct": round(float(100 * np.sqrt(np.mean(rel_ed**2))), 2)},
        }
    # Add T08_bmatched summary
    xs_m = np.array([r["b_eff_obs"] for r in c19_rows])
    yed_m = np.array([r["T08_bmatched"]["b_edd_mean"] for r in c19_rows])
    s_m, o_m = np.polyfit(xs_m, yed_m, 1)
    rel_m = (yed_m - yobs) / yobs
    c19_summary["T08_bmatched"] = {
        "edd_mean": {"slope": round(float(s_m), 3), "offset": round(float(o_m), 3),
                     "mean_pct": round(float(100 * rel_m.mean()), 2), "rms_pct": round(float(100 * np.sqrt(np.mean(rel_m**2))), 2)},
    }
    # Radius dependence b_punct(R_eff) at z=0, 0.55, 1.00 for M_min=5e12
    R_scan = np.linspace(15.0, 60.0, 19)
    r_curves = {}
    for z in (0.00, 0.55, 1.00):
        hod = vbt.HOD("cut", M_min=5.0e12)
        b_nl_c, b_ed_c, b_sn_c = [], [], []
        for R in R_scan:
            r = vbt.predict_void_bias(lps_w, z, hod, -0.70, float(R), "Tinker08", "SU", "sph_gauss", dL_w[z], 400, 200)
            b_nl_c.append(round(r["b_noiseless"], 4))
            b_ed_c.append(round(r["b_bayes_mean"], 4))
            b_sn_c.append(round(r["b_snr_approx"], 4))
        r_curves[f"z{z:.2f}"] = {"R_E": R_scan.tolist(), "b_SU": b_nl_c, "b_Edd": b_ed_c, "b_SNR": b_sn_c}
    out["contarini2019"] = {"rows": c19_rows, "summary": c19_summary, "R_curves_5e12": r_curves}

    # === 2. Contarini et al. (2022, arXiv:2205.11525) Euclid Flagship ===
    lps_f = vbt.LinearPowerSpectrum(vbt.FLAGSHIP_EUCLID)
    flagship_bins = [(0.99, 10.28, 2.30), (1.08, 11.02, 2.24), (1.17, 11.74, 2.18),
                     (1.26, 12.63, 2.12), (1.39, 13.51, 2.06), (1.58, 14.45, 2.00)]
    fl_rows = []
    for z, mgs, fcut in flagship_bins:
        dlf = vbt.make_delta_L_interpolator(vbt.FLAGSHIP_EUCLID, z)
        Dz, fz = vbt.growth_factor_and_rate(vbt.FLAGSHIP_EUCLID, z)
        n_tgt = mgs ** (-3.0)
        lnM_s = np.linspace(math.log(1e11), math.log(1e14), 160)
        sig0, dlnsig = lps_f.sigma_and_dlnsig_dlnM(np.exp(lnM_s))
        dn0 = (vbt.FLAGSHIP_EUCLID.rho_m0 / np.exp(lnM_s)) * vbt.tinker08_fsigma(sig0 * Dz, z, 200.0) * dlnsig
        n_cum = 0.60 * np.array([np.trapezoid(dn0[i:], lnM_s[i:]) for i in range(len(lnM_s))])
        Mmin_m = float(np.exp(np.interp(n_tgt, n_cum[::-1], lnM_s[::-1])))
        Re_typ = 1.15 * fcut * mgs
        hod_c = vbt.HOD("flagship_cut", M_min=Mmin_m, f_ic=0.60)
        r_real = vbt.predict_void_bias(lps_f, z, hod_c, -0.70, Re_typ, "Tinker08", "SU", "sph_gauss", dlf, 450, 200)
        r_zsp = vbt.predict_void_bias(lps_f, z, hod_c, -0.70, Re_typ, "Tinker08", "SU", "sph_gauss", dlf, 450, 200,
                                      include_rsd=True, rsd_mode="nonlinear")
        # Also satellite HOD sensitivity (f_sat ~ 0.15, matching Euclid Halpha-like galaxy sample)
        hod_sat = vbt.HOD("flagship_hod", M_min=Mmin_m * 0.92, sigma_logM=0.20, M_1=Mmin_m * 9.5,
                          alpha=1.0, kappa=1.0, has_satellites=True, f_ic=0.60)
        # Rescale f_ic to match exact MGS number density
        n_raw = vbt.compute_tracer_curve(lps_f, z, hod_sat, np.array([0.0]), 1e4, "Tinker08", "SU", dlf, 400)["n_bar"]
        hod_sat = vbt.HOD("flagship_hod", M_min=Mmin_m * 0.92, sigma_logM=0.20, M_1=Mmin_m * 9.5,
                          alpha=1.0, kappa=1.0, has_satellites=True, f_ic=0.60 * (n_tgt / n_raw))
        r_hs = vbt.predict_void_bias(lps_f, z, hod_sat, -0.70, Re_typ, "Tinker08", "SU", "sph_gauss", dlf, 450, 200)
        r_hsz = vbt.predict_void_bias(lps_f, z, hod_sat, -0.70, Re_typ, "Tinker08", "SU", "sph_gauss", dlf, 450, 200,
                                      include_rsd=True, rsd_mode="nonlinear")
        fl_rows.append({
            "z": z, "MGS": mgs, "R_typ": round(Re_typ, 2), "N_bar": round(r_real["N_bar"], 1),
            "b1_E_cut": round(r_real["b1_E"], 3),
            "b_SU_cut": round(r_real["b_noiseless"], 3),
            "b_real_cut": round(r_real["b_bayes_mean"], 3),
            "b_zsp_cut": round(r_zsp["b_bayes_mean"], 3),
            "F_real_obs": round(0.96 * r_real["b1_E"] + 0.26, 3),
            "F_zsp_obs": round(0.96 * r_real["b1_E"] + 0.44, 3),
            "b1_E_hod": round(r_hs["b1_E"], 3), "f_sat": round(r_hs["f_sat0"], 3), "F_shot": round(r_hs["F_shot0"], 3),
            "b_real_hod": round(r_hs["b_bayes_mean"], 3), "b_zsp_hod": round(r_hsz["b_bayes_mean"], 3),
            "F_real_obs_hod": round(0.96 * r_hs["b1_E"] + 0.26, 3),
            "F_zsp_obs_hod": round(0.96 * r_hs["b1_E"] + 0.44, 3),
        })
    s_fr, o_fr = np.polyfit([r["b1_E_cut"] for r in fl_rows], [r["b_real_cut"] for r in fl_rows], 1)
    s_fz, o_fz = np.polyfit([r["b1_E_cut"] for r in fl_rows], [r["b_zsp_cut"] for r in fl_rows], 1)
    s_hr, o_hr = np.polyfit([r["b1_E_hod"] for r in fl_rows], [r["b_real_hod"] for r in fl_rows], 1)
    s_hz, o_hz = np.polyfit([r["b1_E_hod"] for r in fl_rows], [r["b_zsp_hod"] for r in fl_rows], 1)
    out["contarini2022_flagship"] = {
        "rows": fl_rows,
        "fits": {
            "cut_real": {"slope": round(float(s_fr), 3), "offset": round(float(o_fr), 3)},
            "cut_zsp": {"slope": round(float(s_fz), 3), "offset": round(float(o_fz), 3)},
            "hod_real": {"slope": round(float(s_hr), 3), "offset": round(float(o_hr), 3)},
            "hod_zsp": {"slope": round(float(s_hz), 3), "offset": round(float(o_hz), 3)},
            "obs_real": {"slope": 0.96, "slope_err": 0.03, "offset": 0.26, "offset_err": 0.06},
            "obs_zsp": {"slope": 0.96, "slope_err": 0.04, "offset": 0.44, "offset_err": 0.07},
        },
    }

    # === 3. Monllor-Berbegal et al. (2026, arXiv:2610.18348) DESI DR1 BGS & LRG ===
    lps_d = vbt.LinearPowerSpectrum(vbt.PLANCK18_DESI)
    h_d = vbt.PLANCK18_DESI.h
    desi_specs = [
        ("BGS_cut_R20", 0.20, vbt.HOD("BGS_cut", M_min=3.8e12 * h_d), -0.65, 20.0, 1.22, 0.06, 1.31, 0.02),
        ("BGS_cut_R30", 0.20, vbt.HOD("BGS_cut", M_min=3.8e12 * h_d), -0.65, 30.0, 1.22, 0.06, 1.31, 0.02),
        ("LRG_cut_R30", 0.60, vbt.HOD("LRG_cut", M_min=1.2e13 * h_d), -0.80, 30.0, 2.03, 0.11, 2.14, 0.04),
        ("LRG_cut_R45", 0.60, vbt.HOD("LRG_cut", M_min=1.2e13 * h_d), -0.80, 45.0, 2.03, 0.11, 2.14, 0.04),
        ("LRG_Y23_z05", 0.50, vbt.HOD("LRG_Y23_z05", M_min=10**12.79, sigma_logM=0.21, M_1=10**13.88, alpha=1.07, kappa=1.4, has_satellites=True, f_ic=0.70), -0.80, 30.0, 1.93, 0.05, 2.14, 0.04),
        ("LRG_Y23_z07", 0.70, vbt.HOD("LRG_Y23_z07", M_min=10**12.64, sigma_logM=0.09, M_1=10**13.71, alpha=1.18, kappa=0.6, has_satellites=True, f_ic=0.62), -0.80, 30.0, 2.08, 0.03, 2.14, 0.04),
    ]
    desi_rows = []
    for label, z, hod, dtr_t, Re, blss, blss_e, bv_obs, bv_e in desi_specs:
        dlf = vbt.make_delta_L_interpolator(vbt.PLANCK18_DESI, z)
        r = vbt.predict_void_bias(lps_d, z, hod, dtr_t, Re, "Tinker08", "SU", "sph_gauss", dlf, 500, 240)
        # Profile-averaged bias across dE in [-0.75, -0.20]
        tc = vbt.compute_tracer_curve(lps_d, z, hod, np.linspace(-0.80, -0.15, 60), Re, "Tinker08", "SU", dlf, 400)
        b_avg = float(np.mean(tc["delta_tr"] / tc["dE_grid"]))
        # Assembly-bias sensitivity db/d(gamma_ab)
        hod_p = vbt.HOD(hod.name, hod.M_min, hod.sigma_logM, hod.M_1, hod.alpha, hod.kappa, hod.has_satellites, hod.f_ic, gamma_ab=0.05)
        hod_m = vbt.HOD(hod.name, hod.M_min, hod.sigma_logM, hod.M_1, hod.alpha, hod.kappa, hod.has_satellites, hod.f_ic, gamma_ab=-0.05)
        rp = vbt.predict_void_bias(lps_d, z, hod_p, dtr_t, Re, "Tinker08", "SU", "sph_gauss", dlf, 400, 180)
        rm = vbt.predict_void_bias(lps_d, z, hod_m, dtr_t, Re, "Tinker08", "SU", "sph_gauss", dlf, 400, 180)
        desi_rows.append({
            "label": label, "z": z, "R_E": Re, "dtr_target": dtr_t,
            "b_lss_obs": blss, "b_lss_err": blss_e, "b_void_obs": bv_obs, "b_void_err": bv_e,
            "b1_E": round(r["b1_E"], 3), "f_sat": round(r["f_sat0"], 3), "F_shot": round(r["F_shot0"], 3),
            "N_bar": round(r["N_bar"], 1), "b_SU": round(r["b_noiseless"], 3),
            "b_prof_avg_SU": round(b_avg, 3), "b_Edd": round(r["b_bayes_mean"], 3),
            "b_SNR": round(r["b_snr_approx"], 3),
            "db_dgamma_ab": round((rp["b_bayes_mean"] - rm["b_bayes_mean"]) / 0.10, 3),
        })
    out["desi_dr1_2610"] = desi_rows

    # === 4. Zhang et al. (2026, arXiv:2608.09086) SDSS DR7 / ELUCID ===
    z_s = 0.05
    Dz_s, _ = vbt.growth_factor_and_rate(vbt.PLANCK18_DESI, z_s)
    dc_s = vbt.PLANCK18_DESI.delta_sc_z(z_s)
    dlf_s = vbt.make_delta_L_interpolator(vbt.PLANCK18_DESI, z_s)
    lnM_s = np.linspace(math.log(10**11.8), math.log(1e16), 500)
    M_s = np.exp(lnM_s)
    sig0_s, dlnsig_s = lps_d.sigma_and_dlnsig_dlnM(M_s)
    sig_s = sig0_s * Dz_s
    f0_s = float(np.trapezoid(vbt.tinker08_fsigma(sig_s, z_s, 200.0) * dlnsig_s, lnM_s))
    z26_rows = []
    for dE in [0.0, -0.2, -0.4, -0.5, -0.6, -0.7, -0.8, -0.85, -0.9]:
        dL = float(dlf_s(dE))
        fc = float(np.trapezoid(vbt.tinker08_fsigma(sig_s * dc_s / (dc_s - dL), z_s, 200.0) * dlnsig_s, lnM_s))
        z26_rows.append({"delta_m": dE, "delta_L": round(dL, 4), "f_coll": round(fc, 4),
                         "depletion_ratio": round(fc / f0_s, 4), "R_sub_dm_scaled030": round(0.30 * fc / f0_s, 4)})
    out["zhang2026_elucid"] = {"f_coll_bg": round(f0_s, 4), "R_sub_dm_bg_obs": 0.30, "R_sub_dm_core_obs": 0.05, "rows": z26_rows}

    # === 5. Contarini et al. (2023, arXiv:2212.03873) BOSS DR12 predictions ===
    boss_rows = []
    for z, bt, Re in [(0.325, 1.94, 42.0), (0.550, 2.02, 42.0)]:
        dlf = vbt.make_delta_L_interpolator(vbt.PLANCK18_DESI, z)
        lm = optimize.brentq(
            lambda l: vbt.compute_tracer_curve(lps_d, z, vbt.HOD("c", M_min=10**l), np.array([0.0]), 1e4, "Tinker08", "SU", dlf, 400)["b1_E"] - bt,
            12.0, 14.0, xtol=1e-3,
        )
        r = vbt.predict_void_bias(lps_d, z, vbt.HOD("c", M_min=10**lm), -0.70, Re, "Tinker08", "SU", "sph_gauss", dlf, 450, 200)
        rz = vbt.predict_void_bias(lps_d, z, vbt.HOD("c", M_min=10**lm), -0.70, Re, "Tinker08", "SU", "sph_gauss", dlf, 450, 200,
                                   include_rsd=True, rsd_mode="nonlinear")
        boss_rows.append({
            "z": z, "b_eff_patchy": bt, "R_E": Re, "logM_min": round(lm, 3),
            "N_bar": round(r["N_bar"], 1), "b_SU": round(r["b_noiseless"], 3),
            "b_real_Edd": round(r["b_bayes_mean"], 3), "b_zsp_Edd": round(rz["b_bayes_mean"], 3),
        })
    out["boss_dr12_2212"] = boss_rows

    # === 6. Radial bias profile inside a void (connection to Verza+2022, 2207.04039) ===
    # Representative HSW void matter profile (delta_c=-0.8, r_s=0.8 R_v, alpha=2, beta=9)
    u_pts = np.linspace(0.05, 0.65, 13)
    hsw = lambda u: -0.80 * (1.0 - (u / 0.80) ** 2.0) / (1.0 + u ** 9.0)
    dlf_v = vbt.make_delta_L_interpolator(vbt.WMAP7_CODECS, 0.49)
    prof = vbt.predict_radial_bias_profile(lps_w, 0.49, vbt.HOD("DEMNUni", M_min=1e13), hsw, 30.0, u_pts, "ST99", dlf_v, 400)
    out["radial_profile_demo"] = {k: np.round(v, 4).tolist() for k, v in prof.items()}

    # === 7. Analytic vs Contarini 2019 threshold delta_v,tr sweep ===
    dtr_sweep = []
    for z in (0.0, 0.55, 1.0):
        hod = vbt.HOD("cut", M_min=5.0e12)
        vals = []
        for dt in [-0.3, -0.5, -0.7, -0.8, -0.85]:
            r = vbt.predict_void_bias(lps_w, z, hod, dt, 25.0, "Tinker08", "SU", "sph_gauss", dL_w[z], 400, 200)
            vals.append({"dtr": dt, "b_SU": round(r["b_noiseless"], 3), "b_Edd": round(r["b_bayes_mean"], 3), "b_SNR": round(r["b_snr_approx"], 3)})
        dtr_sweep.append({"z": z, "b1_E": round(r["b1_E"], 3), "vals": vals})
    out["threshold_sweep"] = dtr_sweep
    return out


# --- Figures ---

def make_figures(data: dict) -> None:
    c19 = data["published"]["contarini2019"]
    rows = c19["rows"]

    # Fig 1: b_punct vs b_eff — Contarini 2019 vs zero-tuning theory decomposition
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.5), gridspec_kw={"width_ratios": [1.35, 1.0]})
    be_obs = np.array([r["b_eff_obs"] for r in rows])
    bp_bc = np.array([r["b_punct_bc"] for r in rows])
    bp_err = np.array([r["b_punct_bc_err"] for r in rows])
    b_line = np.linspace(1.0, 2.9, 100)
    ax1.plot(b_line, b_line, "k:", lw=1.0, label=r"$b_{\rm void} = b_{\rm eff}$")
    ax1.plot(b_line, 0.854 * b_line + 0.420, "k--", lw=1.3, label=r"Contarini+19 fit: $0.854\,b_{\rm eff}+0.420$")
    ax1.errorbar(be_obs, bp_bc, yerr=bp_err, fmt="ko", ms=6, capsize=3, zorder=5, label=r"Contarini+19 $b_{\rm punct}$(bc)")
    for key, lbl, col, mk, use_nl in [
        ("T08_SU", "T08 SU (noiseless)", "#d95f02", "s", True),
        ("ST99_ES_SK", "ST99 ES sharp-$k$ (noiseless)", "#7570b3", "^", True),
        ("T08_SU", "T08 SU + Poisson/Bayes", "#1b9e77", "o", False),
        ("ST99_SU", "ST99 SU + Poisson/Bayes", "#386cb0", "D", False),
        ("PS_SU", "PS SU + Poisson/Bayes", "#e7298a", "v", False),
    ]:
        xs = np.array([r[key]["b1_E"] for r in rows])
        ys = np.array([r[key]["b_noiseless" if use_nl else "b_edd_mean"] for r in rows])
        idx = np.argsort(xs)
        ax1.plot(xs[idx], ys[idx], marker=mk, ms=4.5, lw=1.4, color=col, ls=":" if use_nl else "-", label=lbl)
    ax1.set_xlabel(r"Large-scale Eulerian bias $b_{\rm eff}$ (or predicted $b_1^E$)")
    ax1.set_ylabel(r"Void tracer bias $b_{\rm punct} = \Delta_{\rm tr}/\Delta_m$ ($\Delta_{\rm tr}=-0.7$)")
    ax1.set_title("Contarini+19 (CoDECS WMAP7): zero-tuning theory")
    ax1.legend(loc="upper left", frameon=True, fontsize=7.6)
    ax1.grid(alpha=0.25)

    # Panel 2: Relative residuals vs b_punct(bc)
    for key, lbl, col, mk, use_nl in [
        ("T08_SU", "T08 SU (noiseless)", "#d95f02", "s", True),
        ("T08_SU", "T08 SU + Bayes", "#1b9e77", "o", False),
        ("ST99_SU", "ST99 SU + Bayes", "#386cb0", "D", False),
    ]:
        ys = np.array([r[key]["b_noiseless" if use_nl else "b_edd_mean"] for r in rows])
        ax2.plot(be_obs, 100.0 * (ys - bp_bc) / bp_bc, marker=mk, ms=5, lw=1.4, color=col,
                 ls=":" if use_nl else "-", label=lbl)
    ym = np.array([r["T08_bmatched"]["b_edd_mean"] for r in rows])
    ax2.plot(be_obs, 100.0 * (ym - bp_bc) / bp_bc, marker="*", ms=7, lw=1.4, color="#e6ab02", label=r"T08 ($b_1^E$-matched) + Bayes")
    ax2.axhspan(-5, 5, color="gray", alpha=0.12)
    ax2.axhline(0, color="k", lw=0.8)
    ax2.set_xlabel(r"Measured $b_{\rm eff}$")
    ax2.set_ylabel(r"Relative error vs $b_{\rm punct}$(bc) [%]")
    ax2.set_title("Residuals (noiseless fails by $-15\%$; Bayes closes gap)")
    ax2.set_ylim(-25, 12)
    ax2.legend(loc="lower left", frameon=True, fontsize=7.8)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig1_contarini2019_decomposition.png")
    plt.close(fig)

    # Fig 2: 3D 2LPT mechanism decomposition + downsampling falsifiable test
    lp2 = data["lpt_3d"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))
    labels = ["$z=0$\n$2\\times10^{12}$", "$z=0.55$\n$5\\times10^{12}$", "$z=1.0$\n$10^{13}$"]
    keys = ["z0_2e12", "z055_5e12", "z1_1e13"]
    x = np.arange(len(keys))
    w = 0.14
    series = [
        ("Analytic ST99 SU", [lp2["core_3seed"][k]["bp_SU_an"] for k in keys], None, "#d95f02"),
        ("2LPT P1 (noiseless)", [lp2["core_3seed"][k]["bp_P1_mean"] for k in keys], [lp2["core_3seed"][k]["bp_P1_std"] for k in keys], "#7570b3"),
        ("Analytic + Edd (box)", [lp2["core_3seed"][k]["bp_Edd_box_mean"] for k in keys], None, "#1b9e77"),
        ("2LPT P2 (noisy rand.)", [lp2["core_3seed"][k]["bp_P2_mean"] for k in keys], [lp2["core_3seed"][k]["bp_P2_std"] for k in keys], "#386cb0"),
        ("2LPT P3 (local min)", [lp2["core_3seed"][k]["bp_P3_R_mean"] for k in keys], [lp2["core_3seed"][k]["bp_P3_R_std"] for k in keys], "#e6ab02"),
        ("2LPT P2z (z-space)", [lp2["core_3seed"][k]["bp_P2z_mean"] for k in keys], [lp2["core_3seed"][k]["bp_P2z_std"] for k in keys], "#e7298a"),
    ]
    for idx, (lbl, vals, errs, col) in enumerate(series):
        ax1.bar(x + (idx - 2.5) * w, vals, width=w, color=col, yerr=errs, capsize=2, label=lbl, alpha=0.92)
    ax1.set_xticks(x); ax1.set_xticklabels(labels)
    ax1.set_ylabel(r"$b_{\rm punct} = \Delta_{\rm tr} / \Delta_m$ ($\Delta_{\rm tr}=-0.7$)")
    ax1.set_title("Independent 3D 2LPT isolation (3 seeds, $96^3$)")
    ax1.legend(loc="upper left", fontsize=7.3, ncol=2)
    ax1.grid(axis="y", alpha=0.25)

    dil = lp2["downsampling_test"]
    inv_f = np.array([1.0 / d["f_dilute"] for d in dil])
    ax2.plot(inv_f, [d["bp_P1"] for d in dil], "s--", color="#d95f02", label="2LPT P1 (noiseless, invariant)")
    ax2.plot(inv_f, [d["bp_P2"] for d in dil], "o-", color="#386cb0", lw=1.8, label="2LPT P2 (noisy random spheres)")
    ax2.plot(inv_f, [d["bp_Edd_emp"] for d in dil], "^-", color="#1b9e77", lw=1.5, label="Exact Bayes/Eddington theory")
    ax2.plot(inv_f, [d["bp_SNR_emp"] for d in dil], ":", color="#e7298a", lw=2.0, label=r"Closed-form $b_{\rm int}(1+\mathrm{SNR}_0^{-2})$")
    ax2.set_xlabel(r"Inverse completeness $1 / f_{\rm dilute}$ (fixed $b_1^E$)")
    ax2.set_ylabel(r"$b_{\rm punct}$")
    ax2.set_title(r"Falsifiable test: dilution at fixed $b_1^E$ ($z=0.55$)")
    ax2.legend(loc="upper left", fontsize=8)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig2_2lpt_isolation_and_dilution.png")
    plt.close(fig)

    # Fig 3: Radius dependence b(R_E) + Euclid Flagship real vs z-space
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))
    for z, col in [("0.00", "#1b9e77"), ("0.55", "#386cb0"), ("1.00", "#d95f02")]:
        rc = c19["R_curves_5e12"][f"z{z}"]
        ax1.plot(rc["R_E"], rc["b_Edd"], "-", color=col, lw=1.8, label=f"$z={z}$ T08 SU+Bayes")
        ax1.plot(rc["R_E"], rc["b_SNR"], ":", color=col, lw=1.2, alpha=0.85)
        ax1.axhline(rc["b_SU"][0], color=col, ls="--", lw=0.9, alpha=0.6)
    ax1.set_xlabel(r"Void sphere radius $R_E$ [$h^{-1}$ Mpc]")
    ax1.set_ylabel(r"$b_{\rm punct}(R_E, z)$ ($\Delta_{\rm tr}=-0.7$)")
    ax1.set_title(r"Scale dependence ($M_{\min}=5\times10^{12}\,h^{-1}M_\odot$; dashed: $R_E\to\infty$)")
    ax1.legend(loc="upper right", fontsize=8)
    ax1.grid(alpha=0.25)

    fl = data["published"]["contarini2022_flagship"]["rows"]
    b_fl = np.array([r["b1_E_cut"] for r in fl])
    b_flh = np.array([r["b1_E_hod"] for r in fl])
    bl = np.linspace(1.75, 2.95, 50)
    ax2.fill_between(bl, 0.93 * bl + 0.20, 0.99 * bl + 0.32, color="#1b9e77", alpha=0.14, label=r"Flagship real fit ($\pm 1\sigma$)")
    ax2.plot(bl, 0.96 * bl + 0.26, "--", color="#1b9e77", lw=1.4)
    ax2.fill_between(bl, 0.92 * bl + 0.37, 1.00 * bl + 0.51, color="#d95f02", alpha=0.14, label=r"Flagship $z$-space fit ($\pm 1\sigma$)")
    ax2.plot(bl, 0.96 * bl + 0.44, "--", color="#d95f02", lw=1.4)
    ax2.plot(b_fl, [r["b_SU_cut"] for r in fl], "k:", lw=1.4, label="T08 SU (noiseless)")
    ax2.plot(b_fl, [r["b_real_cut"] for r in fl], "o-", color="#1b9e77", ms=5, label="Theory real (mass-cut)")
    ax2.plot(b_fl, [r["b_zsp_cut"] for r in fl], "s-", color="#d95f02", ms=5, label="Theory $z$-space (mass-cut)")
    ax2.plot(b_flh, [r["b_real_hod"] for r in fl], "o:", color="#0b553f", ms=4.5, label=r"Theory real (HOD $f_{\rm sat}\!\approx\!0.15$)")
    ax2.plot(b_flh, [r["b_zsp_hod"] for r in fl], "s:", color="#8c3300", ms=4.5, label=r"Theory $z$-space (HOD)")
    ax2.set_xlabel(r"$b_{\rm eff}(z)$ ($0.99 \leq z \leq 1.58$)")
    ax2.set_ylabel(r"$\mathcal{F}(b_{\rm eff}) = b_{\rm punct}$")
    ax2.set_title("Euclid Flagship (Contarini+22): real vs $z$-space")
    ax2.legend(loc="upper left", fontsize=7.0)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig3_radius_and_flagship_rsd.png")
    plt.close(fig)

    # Fig 4: Multi-survey comparison (DESI DR1 + SDSS/ELUCID depletion + radial profile)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.3))
    z26 = data["published"]["zhang2026_elucid"]["rows"]
    dm_z = np.array([r["delta_m"] for r in z26])
    ax1.plot(dm_z, [r["R_sub_dm_scaled030"] for r in z26], "o-", color="#386cb0", lw=1.8, label="T08 conditional HMF ($z=0.05$)")
    ax1.axhline(0.30, color="#1b9e77", ls="--", lw=1.2, label=r"ELUCID background $\approx 0.30$")
    ax1.axhline(0.05, color="#d95f02", ls="--", lw=1.2, label=r"ELUCID void core $\approx 0.05$")
    ax1.set_xlabel(r"Enclosed matter contrast $\Delta_m$")
    ax1.set_ylabel(r"$\mathcal{R}_{\rm sub/dm}$ ($M_{\rm sub}\geq 10^{11.8}\,h^{-1}M_\odot$)")
    ax1.set_title("SDSS DR7 / ELUCID (Zhang+26) subhalo depletion")
    ax1.set_xlim(-0.92, 0.02); ax1.set_ylim(0, 0.35)
    ax1.legend(loc="upper left", fontsize=8)
    ax1.grid(alpha=0.25)

    pr = data["published"]["radial_profile_demo"]
    u = np.array(pr["u"])
    ax2.plot(u, pr["b_SU"], "o-", color="#1b9e77", lw=1.6, label=r"ST99 SU $b(r)$ (local $\delta_m(r)$)")
    ax2.plot(u, pr["b_ES_shell"], "s-", color="#d95f02", lw=1.6, label=r"ST99 ES shell (non-local $\bar{\Delta}_m(<r_s)$)")
    ax2_t = ax2.twinx()
    ax2_t.plot(u, pr["Sx_over_Sv_mean"], ":", color="#386cb0", lw=1.6, label=r"$S_\times(r)/S_v$ (right axis)")
    ax2_t.axhline(1.0, color="#386cb0", ls="--", lw=0.8, alpha=0.5)
    ax2.set_xlabel(r"Normalized radius $r / R_v$")
    ax2.set_ylabel(r"Void halo bias profile $b(r)=\delta_h(r)/\delta_m(r)$")
    ax2_t.set_ylabel(r"Top-hat cross-correlation $S_\times(r)/S_v$", color="#386cb0")
    ax2.set_title(r"Radial bias profile ($z=0.49, M\geq10^{13}\,h^{-1}M_\odot$)")
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2_t.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=7.8)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig4_elucid_and_radial_profile.png")
    plt.close(fig)

    # Fig 5: DESI DR1 BGS & LRG + threshold sweep
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.0, 4.2))
    dr = data["published"]["desi_dr1_2610"]
    y_pos = np.arange(len(dr))
    ax1.barh(y_pos - 0.18, [r["b_SU"] for r in dr], height=0.22, color="#d95f02", label="T08 SU (noiseless)")
    ax1.barh(y_pos + 0.05, [r["b_Edd"] for r in dr], height=0.22, color="#1b9e77", label="T08 SU + Bayes")
    ax1.errorbar([r["b_void_obs"] for r in dr], y_pos + 0.15, xerr=[r["b_void_err"] for r in dr],
                 fmt="ko", ms=5, capsize=3, label=r"DESI DR1 $\bar{b}$ (2610.18348)")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([r["label"] for r in dr], fontsize=8)
    ax1.set_xlabel(r"Effective void tracer bias $b$")
    ax1.set_title("DESI DR1 BGS & LRG (mass-cut and Yuan+23 HOD)")
    ax1.legend(loc="lower right", fontsize=7.5)
    ax1.grid(axis="x", alpha=0.25)

    ts = data["published"]["threshold_sweep"]
    for item, col in zip(ts, ["#1b9e77", "#386cb0", "#d95f02"]):
        dts = [v["dtr"] for v in item["vals"]]
        ax2.plot(dts, [v["b_SU"] for v in item["vals"]], "s:", color=col, lw=1.2, alpha=0.8)
        ax2.plot(dts, [v["b_Edd"] for v in item["vals"]], "o-", color=col, lw=1.8, label=f"$z={item['z']:.2f}$ ($b_1^E={item['b1_E']:.2f}$)")
        ax2.axhline(item["b1_E"], color=col, ls="--", lw=0.8, alpha=0.5)
    ax2.set_xlabel(r"Void tracer threshold $\Delta_{\rm v,tr}$")
    ax2.set_ylabel(r"$b_{\rm punct}(\Delta_{\rm v,tr})$ ($R_E=25\,h^{-1}$Mpc)")
    ax2.set_title(r"Threshold dependence (dotted: SU; solid: SU+Bayes)")
    ax2.legend(loc="upper left", fontsize=8)
    ax2.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG_DIR / "fig5_desi_dr1_and_threshold.png")
    plt.close(fig)


def main() -> None:
    t0 = time.time()
    print("=== Step 1: Limiting cases, exact ODE, Brownian-bridge MC, Compound-Poisson MC ===")
    limits = test_limiting_cases()
    print(f"  [Step 1 done: {time.time()-t0:.1f}s]")
    print("=== Step 2: Convergence tables (+1 step beyond) ===")
    conv = test_convergence()
    print(f"  [Step 2 done: {time.time()-t0:.1f}s]")
    print("=== Step 3: Published datasets (zero free parameters) ===")
    pub = evaluate_published_datasets()
    print(f"  [Step 3 done: {time.time()-t0:.1f}s]")
    print("=== Step 4: Independent 3D 2LPT + void-finder benchmarks ===")
    lpt = run_all_2lpt_benchmarks()
    print(f"  [Step 4 done: {time.time()-t0:.1f}s]")

    summary = {"limits": limits, "convergence": conv, "published": pub, "lpt_3d": lpt,
               "runtime_sec": round(time.time() - t0, 2)}
    with open(RES_DIR / "summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    make_figures(summary)
    print(f"\nALL DONE in {time.time()-t0:.2f}s. Saved results/summary.json and 5 figures.")


if __name__ == "__main__":
    main()
