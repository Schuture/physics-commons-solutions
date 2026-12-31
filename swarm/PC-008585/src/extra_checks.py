"""Supplementary rigor checks for PC-008585:
1. Cosmology V_c(z=4) & ERDF normalization & no-double-counting checks.
2. Exact Hill 3-body horizon (t_end) & timestep convergence check.
3. Anchored Hills/Classical extrapolation sensitivity table across M_BH in [1e4, 1e7] M_sun.
4. Extended Sobol check including 10x classical CO-fraction (eta_bh) uncertainty [0.01, 0.10].
5. Comparison of Fiducial vs Babak+2017 Table 1 total intrinsic rates (z <= 4.5).
6. Redshift slices of mass-integrated intrinsic rates [Gpc^-3 yr^-1].
7. Mass-segregated Dehnen inner BH cusp reconciliation at Sersante+26's 4e6 M_sun anchor.
8. Sersante+26 Eq. (16) t_comb = 100 Myr SE cutoff scan across all 8 masses.
9. First-principles Robson, Cornish & Liu (2019) 4-yr LISA SNR >= 20 Table 3 sensitivity check.
10. Expanded 10-factor Sobol diagnostic adding Wet_Table2_interp & Hills_extrap_model.
11. Mass-segregated Dehnen (gamma_BH=2.0) + t_comb=100 Myr Hills/Classical scaling scan across [1e4, 1e7] M_sun.
12. Legacy ad-hoc flux-exponent cosmic-rate ablation across M_BH in [1e4, 1e7] M_sun.
13. Out-of-sample Alush+26 Table 1 validation (m_CO = 1.4 & 50 M_sun) and 5-seed MC statistical uncertainty.
"""

import json
import os
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from constants import (
    G_CGS, C_CGS, M_SUN, PC_CM, AU_CM, GPC_CM, YR_SEC,
    dVc_dz_Gpc3, comoving_distance_Mpc, luminosity_distance_Gpc, sigma_gultekin09_cms,
)
from stage1_rel_losscone import run_mc_S_curve, compute_legacy_ablation_rate, compute_mc_emri_rate
from stage3_intrinsic_rates import (
    erdf_xi, build_rate_density, bhmf_total_Mpc3, phi_agn_xue_Mpc3,
    gamma_wet_yr, f_nsc_neumayer2020, agn_redshift_boost_shen2020, hills_per_galaxy_grid,
    XUE_TABLE3,
)
from stage2_hills_scaling import (
    _parabolic_R, _hill_accel, _xs_u, bbh_loss_cone_flux, evolve_captured_bhs_se_cutoff,
)
import numba as nb

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")


@nb.njit
def hill_conv_test(beta, t_scale, dt_scale, n_trials=1200, seed_base=54321):
    t_start = max(-18.0, min(-5.0, -np.sqrt(2.0 / beta**3) * np.sqrt(max(1.0, 5.0*beta - 1.0)) * (1.0 + (5.0*beta - 1.0)/3.0)))
    t_end = min(60.0, max(10.0, -1.6 * t_start)) * t_scale
    t_start *= t_scale
    n_sep = 0
    ds = np.zeros(n_trials)
    for k in range(n_trials):
        state = np.uint64(seed_base) + np.uint64(k) * np.uint64(2654435761)
        state, u1 = _xs_u(state); state, u2 = _xs_u(state); state, u3 = _xs_u(state)
        ci = 2.0*u1 - 1.0; si = np.sqrt(max(0.0, 1.0 - ci*ci))
        Om = 2.0*np.pi*u2; phi0 = 2.0*np.pi*u3
        cO, sO, cp, sp = np.cos(Om), np.sin(Om), np.cos(phi0), np.sin(phi0)
        x = cO*cp - sO*sp*ci; y = sO*cp + cO*sp*ci; z = sp*si
        vx = -cO*sp - sO*cp*ci; vy = -sO*sp + cO*cp*ci; vz = cp*si
        t = t_start
        for _ in range(40000):
            if t >= t_end:
                break
            r = np.sqrt(x*x + y*y + z*z)
            dt = 0.025 * dt_scale * min(1.0, max(0.05, r**1.5))
            if r < 0.2:
                dt = min(dt, 0.002 * dt_scale)
            if t + dt > t_end:
                dt = t_end - t
            h2 = 0.5*dt
            k1x, k1y, k1z = vx, vy, vz
            k1vx, k1vy, k1vz = _hill_accel(x, y, z, t, beta)
            k2x, k2y, k2z = vx+h2*k1vx, vy+h2*k1vy, vz+h2*k1vz
            k2vx, k2vy, k2vz = _hill_accel(x+h2*k1x, y+h2*k1y, z+h2*k1z, t+h2, beta)
            k3x, k3y, k3z = vx+h2*k2vx, vy+h2*k2vy, vz+h2*k2vz
            k3vx, k3vy, k3vz = _hill_accel(x+h2*k2x, y+h2*k2y, z+h2*k2z, t+h2, beta)
            k4x, k4y, k4z = vx+dt*k3vx, vy+dt*k3vy, vz+dt*k3vz
            k4vx, k4vy, k4vz = _hill_accel(x+dt*k3x, y+dt*k3y, z+dt*k3z, t+dt, beta)
            x += (dt/6.0)*(k1x+2*k2x+2*k3x+k4x); y += (dt/6.0)*(k1y+2*k2y+2*k3y+k4y); z += (dt/6.0)*(k1z+2*k2z+2*k3z+k4z)
            vx += (dt/6.0)*(k1vx+2*k2vx+2*k3vx+k4vx); vy += (dt/6.0)*(k1vy+2*k2vy+2*k3vy+k4vy); vz += (dt/6.0)*(k1vz+2*k2vz+2*k3vz+k4vz)
            t += dt
        r_e = np.sqrt(x*x+y*y+z*z)
        if 0.5*(vx*vx+vy*vy+vz*vz) - 1.0/max(r_e, 1e-12) > 0.0:
            Rx1, Ry1, _ = _parabolic_R(t_end-1e-3, beta)
            Rx2, Ry2, _ = _parabolic_R(t_end+1e-3, beta)
            Vx, Vy = (Rx2-Rx1)/2e-3, (Ry2-Ry1)/2e-3
            Rx, Ry, R = _parabolic_R(t_end, beta)
            ds[n_sep] = abs(0.5*(Vx*vx + Vy*vy) + 0.5*(x*Rx + y*Ry)/(R*R*R))
            n_sep += 1
    return n_sep / n_trials, np.median(ds[:n_sep]) if n_sep > 0 else 0.0


def main():
    s1 = json.load(open(os.path.join(DATA_DIR, "stage1_results.json")))
    s2 = json.load(open(os.path.join(DATA_DIR, "stage2_results.json")))

    # 1. Cosmology & ERDF checks
    dc4 = comoving_distance_Mpc(4.0)
    vc4 = (4.0 * np.pi / 3.0) * (dc4 * 1e-3) ** 3
    vc4_int, _ = quad(lambda z: dVc_dz_Gpc3(z), 0.0, 4.0)
    assert abs(vc4 - vc4_int) / vc4 < 1e-8
    g = np.linspace(-3.0, 0.0, 2001)
    n1 = float(np.trapezoid(erdf_xi(g, "xi1"), g))
    n2 = float(np.trapezoid(erdf_xi(g, "xi2"), g))
    assert abs(n1 - 1.0) < 1e-5 and abs(n2 - 1.0) < 1e-5
    print(f"Cosmology check: D_c(z=4) = {dc4:.1f} Mpc, V_c(z<=4) = {vc4:.1f} Gpc^3 (integral={vc4_int:.1f})")
    print(f"ERDF norm check: xi1={n1:.8f}, xi2={n2:.8f}")

    # 2. Hill 3-body t_end & dt convergence
    hill_conv = []
    for ts, dts in [(1.0, 1.0), (2.0, 1.0), (1.0, 0.5)]:
        fs, dm = hill_conv_test(1.0, ts, dts, n_trials=1200)
        hill_conv.append({"t_scale": ts, "dt_scale": dts, "f_sep": float(fs), "D_med": float(dm)})
        print(f"Hill 3-body conv (beta=1, t_scale={ts}, dt_scale={dts}): f_sep={fs:.4f}, D_med={dm:.4f}")

    # 3. Anchored Hills/Classical extrapolation sensitivity table across M_BH [1e4, 1e7]
    _, _, hc_s1mc, af_s1mc, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "s1_mc15")
    _, _, hc_lf_s1mc, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "logflat", "s1_mc15")
    _, _, hc_an, af_an, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "analytic_orig")
    _, _, hc_dm1, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "deh_mc1")
    _, _, hc_dm4, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "deh_mc4")
    _, _, hc_dep, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "deh_mc1_depcap")
    _, _, hc_s1dep, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "s1_mc15_depcap")

    print(f"\nAnchored Hills/Classical extrapolation table (afac s1_mc15={af_s1mc:.4f}, analytic={af_an:.4f}):")
    anc_rows = []
    for i, (rf, rh, ru) in enumerate(zip(s2["mass_grid_fixed_01AU"], s2["mass_grid_heavy_20_20"], s2["mass_grid_unequal_15_5"])):
        row = {
            "Mbh_msun": rf["Mbh_msun"],
            "HC_s1mc15_mu1_anc": float(hc_s1mc[i]),
            "HC_lf_s1mc15_mu1_anc": float(hc_lf_s1mc[i]),
            "HC_s1mc15_mu02_anc": float(0.2 * hc_s1mc[i]),
            "HC_analytic_mu1_anc": float(hc_an[i]),
            "HC_deh_mc4_mu1_anc": float(hc_dm4[i]),
            "HC_deh_mc1_mu1_anc": float(hc_dm1[i]),
            "HC_s1mc15_depcap_mu1_anc": float(hc_s1dep[i]),
            "HC_deh_mc1_depcap_mu1_anc": float(hc_dep[i]),
            "HC_heavy_s1mc15_mu1_anc": float(rh["Hills_to_Class_s1mc15_mu1"] * af_s1mc),
            "HC_unequal_s1mc15_mu1_anc": float(ru["Hills_to_Class_s1mc15_mu1"] * af_s1mc),
            "frac_rt_10Gyr": float(rf["frac_rt_10Gyr"]),
            "dep_cap_fac": float(rf["dep_cap_fac"]),
            "f_pinhole": float(rf["f_pinhole"]),
            "a_hard_AU": float(rf["a_hard_AU"]),
        }
        anc_rows.append(row)
        print(f"  M={row['Mbh_msun']:7.1e}: s1MC15={row['HC_s1mc15_mu1_anc']:.3f}, dehMC4={row['HC_deh_mc4_mu1_anc']:.3f}, "
              f"dehMC1={row['HC_deh_mc1_mu1_anc']:.3f}, analyt={row['HC_analytic_mu1_anc']:.3f}, "
              f"depcap(dehMC1)={row['HC_deh_mc1_depcap_mu1_anc']:.3f}, frac_rt_10Gyr={row['frac_rt_10Gyr']:.2f}")

    # 4. Extended Sobol including 10x classical CO-fraction (eta_bh in [0.01, 0.10], revised primary!)
    logM = np.linspace(4.0, 7.0, 25); z = np.linspace(0.0, 4.0, 21)
    vw = dVc_dz_Gpc3(z) / (1.0 + z)
    c_bar = bhmf_total_Mpc3(logM, "Barausse12"); c_gai = bhmf_total_Mpc3(logM, "Gair10")
    fnsc_lo = f_nsc_neumayer2020(logM, "low"); fnsc_hi = f_nsc_neumayer2020(logM, "unity")
    Ms1 = np.log10([r["Mbh_msun"] for r in s1["mass_grid"]])
    g_k9 = 10.0 ** np.interp(logM, Ms1, np.log10([r["R_3D_Kerr09_yr"] for r in s1["mass_grid"]]))
    g_kep = 10.0 ** np.interp(logM, Ms1, np.log10([r["R_2D_Kepler_yr"] for r in s1["mass_grid"]]))
    Ms2, g_h_mu1, _, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "s1_mc15")
    h_anc = 10.0 ** np.interp(logM, Ms2, np.log10(np.maximum(g_h_mu1, 1e-30)))
    loglE = np.linspace(-3.0, 0.0, 31); lm2d, le2d = np.meshgrid(logM, loglE, indexing="ij")
    gw_w1 = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0, "linear") * erdf_xi(loglE, "xi1")[None, :], loglE, axis=1)
    gw_n1 = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0, "linear") * erdf_xi(loglE, "xi1")[None, :], loglE, axis=1)
    gw_w2 = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0, "linear") * erdf_xi(loglE, "xi2")[None, :], loglE, axis=1)
    gw_n2 = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0, "linear") * erdf_xi(loglE, "xi2")[None, :], loglE, axis=1)
    ez1 = np.array([[np.clip(agn_redshift_boost_shen2020(lm, zv, "xi1"), 0.2, 50.0) for zv in z] for lm in logM])
    ez2 = np.array([[np.clip(agn_redshift_boost_shen2020(lm, zv, "xi2"), 0.2, 50.0) for zv in z] for lm in logM])
    phi1 = phi_agn_xue_Mpc3(logM, "Phi1"); phi2 = phi_agn_xue_Mpc3(logM, "Phi2"); phi3 = phi_agn_xue_Mpc3(logM, "Phi3")

    def eval_ext(U):
        N_tot = U.shape[0]
        out = np.zeros(N_tot)
        cs = 1024
        lcb = np.log10(c_bar)[None, :]; lcg = np.log10(c_gai)[None, :]
        lfl = np.log10(fnsc_lo)[None, :]; lfh = np.log10(fnsc_hi)[None, :]
        lp1 = np.log10(np.maximum(phi1, 1e-30))[None, :]
        lp2 = np.log10(np.maximum(phi2, 1e-30))[None, :]
        lp3 = np.log10(np.maximum(phi3, 1e-30))[None, :]
        le1 = np.log10(np.maximum(ez1, 1e-30)); le2 = np.log10(np.maximum(ez2, 1e-30))
        lgw_w1 = np.log10(np.maximum(gw_w1, 1e-30))[None, :]
        lgw_w2 = np.log10(np.maximum(gw_w2, 1e-30))[None, :]
        lgw_n1 = np.log10(np.maximum(gw_n1, 1e-30))[None, :]
        lgw_n2 = np.log10(np.maximum(gw_n2, 1e-30))[None, :]
        for s0 in range(0, N_tot, cs):
            Uc = U[s0:s0 + cs]
            u0, u1, u2, u3, u4, u5, u6, u7 = [Uc[:, j:j+1] for j in range(8)]
            n_tot = 10.0 ** ((1.0 - u0)*lcb + u0*lcg)
            fnsc = 10.0 ** ((1.0 - u1)*lfl + u1*lfh)
            m_eta = 10.0 ** (u2 * 1.0)
            m_rel = 10.0 ** (u3 * np.log10(g_k9 / g_kep)[None, :])
            mu_b = 10.0 ** (np.log10(0.02) + u4*(np.log10(0.50) - np.log10(0.02)))
            phi_0 = np.where(u5 < 0.5, 10.0**((1.0 - 2*u5)*lp1 + 2*u5*lp2), 10.0**((2.0 - 2*u5)*lp2 + (2*u5 - 1.0)*lp3))
            w_xi2 = np.clip(2.0*u5 - 1.0, 0.0, 1.0)[:, :, None]
            ez_c = 10.0 ** ((1.0 - w_xi2)*le1[None, :, :] + w_xi2*le2[None, :, :])
            n_agn_z = np.minimum(phi_0[:, :, None] * ez_c, n_tot[:, :, None])
            n_quies_z = n_tot[:, :, None] - n_agn_z
            Vz_agn = np.trapezoid(n_agn_z * vw[None, None, :], z, axis=2) * 1e9
            Vz_qui = np.trapezoid(n_quies_z * vw[None, None, :], z, axis=2) * 1e9
            gw_w = 10.0 ** ((1.0 - w_xi2[:, :, 0])*lgw_w1 + w_xi2[:, :, 0]*lgw_w2)
            gw_n = 10.0 ** ((1.0 - w_xi2[:, :, 0])*lgw_n1 + w_xi2[:, :, 0]*lgw_n2)
            tau_b = np.clip(100.0 / (10.0**(np.log10(20.0)+u7*(np.log10(100.0)-np.log10(20.0)))), 1.0, 5.0)
            gw_eff = 10.0 ** ((1.0 - u6)*np.log10(np.maximum(gw_w*tau_b, 1e-30)) + u6*np.log10(np.maximum(gw_n, 1e-30)))
            R_wet = np.trapezoid(Vz_agn * gw_eff, logM, axis=1)
            R_cls = np.trapezoid(Vz_qui * fnsc * (1.0 - mu_b) * (g_kep[None, :]*m_rel*m_eta), logM, axis=1)
            R_hil = np.trapezoid(Vz_qui * fnsc * (mu_b * h_anc[None, :] * m_eta), logM, axis=1)
            out[s0:s0 + Uc.shape[0]] = np.log10(R_cls + R_hil + R_wet)
        return out

    rng = np.random.default_rng(77)
    n_b = 16384
    A, B = rng.random((n_b, 8)), rng.random((n_b, 8))
    yA, yB = eval_ext(A), eval_ext(B)
    vY = float(np.var(np.concatenate([yA, yB])))
    ext_names = ["BHMF", "NSC_occ", "CO_frac_10x", "GR_Kerr_spin", "Hills_mu_b", "AGN_demog", "Wet_recoil", "AGN_life"]
    ext_ST = []
    print(f"\nExtended Sobol (CO_frac in [0.01, 0.10], n={n_b}): p5/p50/p95={[round(x,2) for x in np.percentile(yA, [5,50,95])]}")
    for i, nm in enumerate(ext_names):
        AB = A.copy(); AB[:, i] = B[:, i]
        yAB = eval_ext(AB)
        st = float(0.5 * np.mean((yA - yAB)**2) / vY)
        s1i = float(np.mean(yB * (yAB - yA)) / vY)
        ext_ST.append({"factor": nm, "S1": s1i, "ST": st})
        print(f"  {nm:14s}: S1={s1i:.3f}, ST={st:.3f}")

    # 5. z <= 4.5 cosmic comparison vs Babak+2017 Table 1
    z45 = np.linspace(0.0, 4.5, 46)
    lm49 = np.linspace(4.0, 7.0, 49)
    vw45 = dVc_dz_Gpc3(z45) / (1.0 + z45)
    d45_fid = build_rate_density(lm49, z45, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], bhmf_model="Barausse12", class_mode="Kerr09")
    d45_g10 = build_rate_density(lm49, z45, s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], bhmf_model="Gair10", class_mode="Schw")
    tot45_fid = float(np.trapezoid(np.trapezoid(d45_fid["R_total"] * vw45[None, :], z45, axis=1), lm49))
    cls45_fid = float(np.trapezoid(np.trapezoid(d45_fid["R_class"] * vw45[None, :], z45, axis=1), lm49))
    cls45_g10 = float(np.trapezoid(np.trapezoid(d45_g10["R_class"] * vw45[None, :], z45, axis=1), lm49))
    print(f"\nBabak+2017 comparison (z <= 4.5): Fiducial class={cls45_fid:.1f}, tot={tot45_fid:.1f} yr^-1 (Babak M1: 1600, M10: 1520); "
          f"Gair10 class={cls45_g10:.1f} yr^-1 (Babak M5: 140, M11: 13)")

    # 6. Redshift slice of total R_c [Gpc^-3 yr^-1] integrated over M_BH in [1e4, 1e7]
    npz = np.load(os.path.join(DATA_DIR, "stage3_grids.npz"))
    zg = npz["z_grid"]; lmg = npz["logM_grid"]
    z_slices = []
    print("\nRedshift evolution of mass-integrated intrinsic rate [Gpc^-3 yr^-1] (M in [1e4, 1e7]):")
    for zv in [0.0, 0.5, 1.0, 2.0, 3.0, 4.0]:
        iz = int(np.argmin(np.abs(zg - zv)))
        fc = float(np.trapezoid(npz["fid_class"][:, iz], lmg))
        fh = float(np.trapezoid(npz["fid_hills"][:, iz], lmg))
        fw = float(np.trapezoid(npz["fid_wet"][:, iz], lmg))
        fw_log = float(np.trapezoid(npz["fid_wet_log10"][:, iz], lmg))
        nw = float(np.trapezoid(npz["noint_wet"][:, iz], lmg))
        ow100 = float(np.trapezoid(npz["opt100_wet"][:, iz], lmg))
        ow20 = float(np.trapezoid(npz["opt_wet"][:, iz], lmg))
        z_slices.append({
            "z": zv, "fid_class": fc, "fid_hills": fh, "fid_wet_lin": fw,
            "fid_wet_log10": fw_log, "opt_wet_100Myr": ow100, "opt_wet_20Myr": ow20, "wet_noint": nw,
        })
        print(f"  z={zv:.1f}: cls={fc:.3f}, hil={fh:.3f}, wet_fid(lin/log)={fw:.4f}/{fw_log:.4f}, "
              f"wet_opt(100/20Myr)={ow100:.3f}/{ow20:.3f}, wet_noint={nw:.3f}")

    # 7. Physical reconciliation check at Sersante+26's 4e6 M_sun anchor:
    #    mass-segregated Dehnen inner cusp (conserving N_BH = 80,000) + t_comb = 100 Myr SE cutoff
    print("\n=== 7. Mass-segregated Dehnen anchor reconciliation (M=4e6, sigma=88 km/s, N_BH=80,000) ===")
    gh_10g = s2["sersante_anchor"]["Gamma_hills_yr"]
    gh_se100 = gh_10g * (s2["sersante_anchor_decomposition"]["ours_f_cap_emri_tcomb100Myr"] / s2["sersante_anchor"]["f_cap_emri"])
    seg_anchor_rows = []
    for g_bh in [1.50, 1.75, 2.00, 2.15]:
        Mbh = 4e6 * M_SUN; m_s = M_SUN; m_bh = 10.0 * M_SUN
        sig0 = 88.0e5; r_inf = G_CGS * Mbh / sig0**2; r_a = 4.0 * r_inf
        rg = G_CGS * Mbh / C_CGS**2; r_inf_rg = r_inf / rg; q_rel = m_bh / Mbh
        N_s = 20.0 * 4e6; N_bh = 0.01 * N_s / 10.0
        r_g = np.geomspace(max(100.0 * rg, 1e-4 * r_inf), 4.0 * r_inf, 23)
        n_s = (3.0 / (8.0 * np.pi)) * N_s * r_a / (r_g**1.5 * (r_g + r_a) ** 2.5)
        n_bh = ((3.0 - g_bh) / (4.0 * np.pi)) * N_bh * r_a / (r_g**g_bh * (r_g + r_a) ** (4.0 - g_bh))
        M_enc = Mbh + N_s * m_s * (r_g / (r_g + r_a)) ** 1.5 + N_bh * m_bh * (r_g / (r_g + r_a)) ** (3.0 - g_bh)
        vc = np.sqrt(G_CGS * M_enc / r_g); P_r = 2.0 * np.pi * r_g / vc; sig1d = vc / np.sqrt(2.5)
        D_r = (G_CGS**2 * (m_s**2 * np.log(0.4*Mbh/m_s) * n_s + m_bh**2 * np.log(0.4*Mbh/m_bh) * n_bh)) / (0.34 * sig1d**3)
        R_lc = np.minimum(16.0 * rg / r_g, 0.99); DP = D_r * P_r; q_r = DP / R_lc
        alpha_r = (q_r**2 + q_r**4) ** 0.25; ln_inv = np.maximum(np.log(1.0 / R_lc), 0.5)
        dG_cap = (4.0 * np.pi * r_g**3 * n_bh / P_r) * (q_r * R_lc) / ((alpha_r - 1.0) * (1.0 - R_lc) + ln_inv) * YR_SEC
        S_arr = np.array([
            run_mc_S_curve(r_g[i]/rg, 800, 1, 0.0, q_rel, DP[i], 1.5, 0.025, np.uint64(707 + i*100003), max(10.0*r_inf_rg, 3.0*r_g[i]/rg), True, 0.2)[0]
            for i in range(len(r_g))
        ])
        r_c = float(np.trapezoid(dG_cap * S_arr, np.log(r_g)))
        row_seg = {
            "gamma_bh": g_bh, "R_class_yr": r_c, "ratio_to_sersante_class": r_c / 1.344e-7,
            "HC_10Gyr": gh_10g / r_c, "HC_tcomb100Myr": gh_se100 / r_c,
        }
        seg_anchor_rows.append(row_seg)
        print(f"  gamma_BH={g_bh:.2f}: R_class={r_c:.3e} yr^-1 (ref 1.344e-7, {r_c/1.344e-7:.2f}x) | "
              f"H(10Gyr)/C={gh_10g/r_c:.3f}, H(t_comb=100Myr)/C={gh_se100/r_c:.3f} (ref 0.116)")

    # 8. Sersante+26 Eq. (16) t_comb = 100 Myr SE cutoff scan across all 8 masses
    beta_arr = np.array([r["beta"] for r in s2["hill_3body_table"]])
    fsep_arr = np.array([r["f_sep"] for r in s2["hill_3body_table"]])
    dmed_arr = np.array([r["D_med"] for r in s2["hill_3body_table"]])
    se100_mass_scan = []
    print("\n=== 8. Sersante+26 t_comb = 100 Myr SE cutoff scan across [1e4, 1e7] M_sun ===")
    for rf in s2["mass_grid_fixed_01AU"]:
        M = rf["Mbh_msun"]
        flux = bbh_loss_cone_flux(M, 10.0, 10.0, 0.1, mu_b=1.0, use_evap_cutoff=True)
        rng_m = np.random.default_rng(int(M) % 9999 + 1)
        is_pin = rng_m.random(2500) < flux["f_pinhole"]
        u_m = rng_m.random(2500)
        bs = np.where(is_pin, 1.0 / (1.0 - u_m * (1.0 - 1.0 / 8.0)), 1.0)
        bs = bs[rng_m.random(2500) < np.interp(bs, beta_arr, fsep_arr)]
        D_m = np.clip(np.interp(bs, beta_arr, dmed_arr) * np.exp(rng_m.normal(0.0, 0.35, len(bs))), 0.1, 2.0)
        Mbh = M * M_SUN; mb = 20.0 * M_SUN; rg = G_CGS * Mbh / C_CGS**2
        rt = 0.1 * AU_CM * (Mbh / mb) ** (1.0 / 3.0)
        rp_cm = rt / bs; a_cm = (0.1 * AU_CM / D_m) * (Mbh / mb) ** (2.0 / 3.0)
        D_cap = np.interp(a_cm, flux["r_grid"], flux["D_r"])
        P_cap = 2.0 * np.pi * np.sqrt(a_cm**3 / (G_CGS * Mbh))
        o = evolve_captured_bhs_se_cutoff(
            a_cm / rg, rp_cm / rg, D_cap * P_cap, P_cap, 10.0 / M, 1.5, flux["r_inf_pc"] * PC_CM / rg,
            100.0, seed_base=int(M) % 9999 + 778
        )
        f100 = float(np.mean(o == 1))
        se100_mass_scan.append({"Mbh_msun": M, "f_cap_10Gyr": rf["f_cap_emri"], "f_cap_tcomb100Myr": f100})
        print(f"  M={M:7.1e}: f_cap(10Gyr)={rf['f_cap_emri']:.3f}, f_cap(t_comb=100Myr)={f100:.3f}")

    # 9. First-principles Robson, Cornish & Liu (2019) 4-yr LISA SNR>=20 horizon check for Xue+26 Table 3
    def lisa_Sn(f):
        L = 2.5e9; f_star = 19.09e-3
        P_oms = (1.5e-11)**2 * (1.0 + (2e-3 / f)**4)
        P_acc = (3e-15)**2 * (1.0 + (0.4e-3 / f)**2) * (1.0 + (f / 8e-3)**4)
        S_inst = (10.0 / (3.0 * L**2)) * (P_oms + 2.0 * (1.0 + np.cos(f / f_star)**2) * P_acc / (2.0 * np.pi * f)**4) * (1.0 + 0.6 * (f / f_star)**2)
        S_c = 9e-45 * f**(-7.0/3.0) * np.exp(-f**0.138 - 221.0 * f * np.sin(521.0 * f)) * (1.0 + np.tanh(1680.0 * (0.00113 - f)))
        return S_inst + S_c

    def emri_snr(M_smbh, m_bh, z_v, T_yr=4.0, r_isco=6.0):
        zp1 = 1.0 + z_v; Mz = M_smbh * zp1 * M_SUN; mz = m_bh * zp1 * M_SUN
        M_c = (Mz**3 * mz**3 / (Mz + mz)) ** 0.2
        f_isco = C_CGS**3 / (np.pi * G_CGS * Mz * (r_isco**1.5))
        pref = (5.0 / 256.0) * (C_CGS**5 / (G_CGS * M_c)**(5.0 / 3.0))
        f_init = (f_isco**(-8.0 / 3.0) + T_yr * YR_SEC * (np.pi**(8.0 / 3.0)) / pref) ** (-3.0 / 8.0)
        f_lo, f_hi = max(f_init, 1e-4), min(f_isco, 0.1)
        if f_hi <= f_lo:
            return 0.0
        D_L = luminosity_distance_Gpc(z_v) * GPC_CM
        fg = np.geomspace(f_lo, f_hi, 300)
        pref_h2 = (2.0 / (3.0 * np.pi**(4.0 / 3.0))) * ((G_CGS * M_c / C_CGS**3)**(5.0 / 3.0)) * (C_CGS / D_L)**2
        return float(np.sqrt(max(0.0, np.trapezoid(pref_h2 * fg**(-7.0 / 3.0) / lisa_Sn(fg), fg))))

    def zmax_phys(M_smbh, m_bh, r_isco):
        if emri_snr(M_smbh, m_bh, 0.01, 4.0, r_isco) < 20.0:
            return 0.0
        if emri_snr(M_smbh, m_bh, 4.0, 4.0, r_isco) >= 20.0:
            return 4.0
        return float(brentq(lambda zv: emri_snr(M_smbh, m_bh, zv, 4.0, r_isco) - 20.0, 0.01, 4.0, xtol=1e-3))

    lisa_phys_check = []
    z_l = np.linspace(0.01, 4.0, 80); dVc_l = dVc_dz_Gpc3(z_l) * 1e9
    lm_l = np.linspace(4.75, 7.25, 51); le_l = np.linspace(-3.0, 0.0, 31)
    lm2_l, le2_l = np.meshgrid(np.clip(lm_l, 5.0, 7.0), le_l, indexing="ij")
    G_l = gamma_wet_yr(lm2_l, le2_l, True, 100.0, "linear")
    print("\n=== 9. Physical Robson+19 LISA SNR>=20 Table 3 sensitivity ===")
    for m_bh, r_isco, tag in [(30.0, 6.0, "Schw_30Msun"), (50.0, 6.0, "Schw_50Msun"), (40.0, 2.32, "Kerr09_40Msun")]:
        zm_5 = [zmax_phys(10**x, m_bh, r_isco) for x in [5.0, 5.5, 6.0, 6.5, 7.0]]
        zm_g = np.array([zmax_phys(10**x, m_bh, r_isco) for x in lm_l])
        vfac = np.array([np.trapezoid(dVc_l * (z_l <= zmi) / (1.0 + z_l), z_l) for zmi in zm_g])
        rats = {}
        for xi in ["xi1", "xi2"]:
            gb = np.trapezoid(G_l * erdf_xi(le_l, xi)[None, :], le_l, axis=1)
            for phi in ["Phi1", "Phi2", "Phi3", "Phi4"]:
                det = float(np.trapezoid(phi_agn_xue_Mpc3(lm_l, phi) * gb * vfac, lm_l))
                rats[f"{xi}_{phi}"] = det / XUE_TABLE3[(xi, phi)]
        lisa_phys_check.append({
            "case": tag, "m_bh": m_bh, "r_isco_rg": r_isco, "zmax_1e5_to_1e7": zm_5,
            "ratio_min": min(rats.values()), "ratio_max": max(rats.values()), "ratios": rats,
        })
        print(f"  {tag:14s}: z_max={[round(x,2) for x in zm_5]} | Table3 ratio range=[{min(rats.values()):.2f}, {max(rats.values()):.2f}]")

    # 10. 10-factor Sobol diagnostic adding Wet_Table2_interp & Hills_extrap_model
    g_sch = 10.0 ** np.interp(logM, Ms1, np.log10([r["R_2D_SchwGeo_yr"] for r in s1["mass_grid"]]))
    g_sha = 10.0 ** np.interp(logM, Ms1, np.log10([r["R_shallow_Kerr09_yr"] for r in s1["mass_grid"]]))
    g_seg = 10.0 ** np.interp(logM, Ms1, np.log10([r["R_segreg_Kerr09_yr"] for r in s1["mass_grid"]]))
    m_sha = g_sha / g_k9; m_seg = g_seg / g_k9; rel_sch = g_sch / g_kep; rel_k9 = g_k9 / g_kep
    _, gh_lo, _, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "deh_mc1_depcap")
    _, gh_mi, _, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "s1_mc15")
    _, gh_hi, _, _, _ = hills_per_galaxy_grid(s1["mass_grid"], s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], "fixed", "analytic_orig")
    lh_lo = np.interp(logM, Ms2, np.log10(np.maximum(gh_lo, 1e-30)))[None, :]
    lh_mi = np.interp(logM, Ms2, np.log10(np.maximum(gh_mi, 1e-30)))[None, :]
    lh_hi = np.interp(logM, Ms2, np.log10(np.maximum(gh_hi, 1e-30)))[None, :]
    gw10 = {}
    for imode in ["log10", "linear"]:
        gw10[(imode, "w1")] = np.log10(np.maximum(np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0, imode) * erdf_xi(loglE, "xi1")[None, :], loglE, axis=1), 1e-30))[None, :]
        gw10[(imode, "n1")] = np.log10(np.maximum(np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0, imode) * erdf_xi(loglE, "xi1")[None, :], loglE, axis=1), 1e-30))[None, :]
        gw10[(imode, "w2")] = np.log10(np.maximum(np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0, imode) * erdf_xi(loglE, "xi2")[None, :], loglE, axis=1), 1e-30))[None, :]
        gw10[(imode, "n2")] = np.log10(np.maximum(np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0, imode) * erdf_xi(loglE, "xi2")[None, :], loglE, axis=1), 1e-30))[None, :]

    def eval10(U):
        N = U.shape[0]; ot, ow, oh = np.zeros(N), np.zeros(N), np.zeros(N)
        lcb = np.log10(c_bar)[None, :]; lcg = np.log10(c_gai)[None, :]
        lfl = np.log10(fnsc_lo)[None, :]; lfh = np.log10(fnsc_hi)[None, :]
        lp1 = np.log10(np.maximum(phi1, 1e-30))[None, :]; lp2 = np.log10(np.maximum(phi2, 1e-30))[None, :]; lp3 = np.log10(np.maximum(phi3, 1e-30))[None, :]
        le1 = np.log10(np.maximum(ez1, 1e-30)); le2 = np.log10(np.maximum(ez2, 1e-30))
        for s0 in range(0, N, 1024):
            Uc = U[s0:s0 + 1024]
            u0, u1, u2, u3, u4, u5, u6, u7, u8, u9 = [Uc[:, j:j+1] for j in range(10)]
            n_tot = 10.0 ** ((1 - u0)*lcb + u0*lcg)
            fnsc = 10.0 ** ((1 - u1)*lfl + u1*lfh)
            m_cusp = np.where(u2 < 0.5, 10.0**((1 - 2*u2)*np.log10(m_sha)[None, :]), 10.0**((2*u2 - 1)*np.log10(m_seg)[None, :]))
            m_rel = np.where(u3 < 0.5, 10.0**(2*u3*np.log10(rel_sch)[None, :]), 10.0**((2 - 2*u3)*np.log10(rel_sch)[None, :] + (2*u3 - 1)*np.log10(rel_k9)[None, :]))
            mu_b = 10.0 ** (np.log10(0.02) + u4*(np.log10(0.50) - np.log10(0.02)))
            phi_0 = np.where(u5 < 0.5, 10.0**((1 - 2*u5)*lp1 + 2*u5*lp2), 10.0**((2 - 2*u5)*lp2 + (2*u5 - 1)*lp3))
            w_xi2 = np.clip(2*u5 - 1.0, 0.0, 1.0)[:, :, None]
            ez_c = 10.0 ** ((1 - w_xi2)*le1[None, :, :] + w_xi2*le2[None, :, :])
            n_agn_z = np.minimum(phi_0[:, :, None]*ez_c, n_tot[:, :, None])
            n_qui_z = n_tot[:, :, None] - n_agn_z
            Vz_agn = np.trapezoid(n_agn_z * vw[None, None, :], z, axis=2) * 1e9
            Vz_qui = np.trapezoid(n_qui_z * vw[None, None, :], z, axis=2) * 1e9
            lgw_w = (1 - u8)*((1 - w_xi2[:, :, 0])*gw10[("log10", "w1")] + w_xi2[:, :, 0]*gw10[("log10", "w2")]) + u8*((1 - w_xi2[:, :, 0])*gw10[("linear", "w1")] + w_xi2[:, :, 0]*gw10[("linear", "w2")])
            lgw_n = (1 - u8)*((1 - w_xi2[:, :, 0])*gw10[("log10", "n1")] + w_xi2[:, :, 0]*gw10[("log10", "n2")]) + u8*((1 - w_xi2[:, :, 0])*gw10[("linear", "n1")] + w_xi2[:, :, 0]*gw10[("linear", "n2")])
            tau_b = np.clip(100.0 / (10.0**(np.log10(20.0) + u7*(np.log10(100.0) - np.log10(20.0)))), 1.0, 5.0)
            gw_eff = 10.0 ** ((1 - u6)*(lgw_w + np.log10(tau_b)) + u6*lgw_n)
            h_gal = 10.0 ** np.where(u9 < 0.5, (1 - 2*u9)*lh_lo + 2*u9*lh_mi, (2 - 2*u9)*lh_mi + (2*u9 - 1)*lh_hi)
            R_cls = np.trapezoid(Vz_qui * fnsc * (1 - mu_b) * (g_kep[None, :]*m_rel*m_cusp), logM, axis=1)
            R_hil = np.trapezoid(Vz_qui * fnsc * (mu_b * h_gal), logM, axis=1)
            R_wet = np.trapezoid(Vz_agn * gw_eff, logM, axis=1)
            s1i = s0 + Uc.shape[0]
            ot[s0:s1i] = np.log10(R_cls + R_hil + R_wet)
            ow[s0:s1i] = np.log10(R_wet / np.maximum(R_cls, 1e-30))
            oh[s0:s1i] = np.log10(R_hil / np.maximum(R_cls, 1e-30))
        return ot, ow, oh

    rng10 = np.random.default_rng(2026)
    A10, B10 = rng10.random((16384, 10)), rng10.random((16384, 10))
    yAt, yAw, yAh = eval10(A10); yBt, yBw, yBh = eval10(B10)
    vt, vwc, vhc = np.var(np.concatenate([yAt, yBt])), np.var(np.concatenate([yAw, yBw])), np.var(np.concatenate([yAh, yBh]))
    n10 = ["BHMF_slope_model", "NSC_occupation", "Cusp_slope_segreg", "GR_Kerr_spin",
           "Hills_binary_frac", "AGN_demography_ERDF", "Wet_recoil_toggle", "AGN_lifetime",
           "Wet_Table2_interp", "Hills_extrap_model"]
    sobol10 = []
    print("\n=== 10. 10-factor Sobol diagnostic (including Wet_Table2_interp & Hills_extrap_model) ===")
    for i, nm in enumerate(n10):
        AB = A10.copy(); AB[:, i] = B10[:, i]
        yt, yw, yh = eval10(AB)
        row10 = {
            "factor": nm,
            "ST_tot": float(0.5 * np.mean((yAt - yt)**2) / vt),
            "ST_wet_over_class": float(0.5 * np.mean((yAw - yw)**2) / vwc),
            "ST_hills_over_class": float(0.5 * np.mean((yAh - yh)**2) / vhc),
        }
        sobol10.append(row10)
        print(f"  {nm:22s}: ST(R_tot)={row10['ST_tot']:.3f} | ST(wet/cls)={row10['ST_wet_over_class']:.3f} | ST(hil/cls)={row10['ST_hills_over_class']:.3f}")

    # 11. Mass-segregated Dehnen (gamma_BH=2.0) + Sersante Eq. (16) t_comb=100 Myr scaling across all 8 masses
    print("\n=== 11. Mass-segregated Dehnen (gamma_BH=2.0) + t_comb=100 Myr scaling across [1e4, 1e7] M_sun ===")
    s1m = {r["Mbh_msun"]: r for r in s1["mass_grid"]}
    se_map = {r["Mbh_msun"]: r["f_cap_tcomb100Myr"] for r in se100_mass_scan}
    seg2_raw = []
    for rf in s2["mass_grid_fixed_01AU"]:
        M = rf["Mbh_msun"]
        Mbh = M * M_SUN; m_s = M_SUN; m_bh = 10.0 * M_SUN
        sig0 = sigma_gultekin09_cms(M); r_inf = G_CGS * Mbh / sig0**2; r_a = 4.0 * r_inf
        rg = G_CGS * Mbh / C_CGS**2; r_inf_rg = r_inf / rg; q_rel = m_bh / Mbh
        N_s = 20.0 * M; N_bh = 0.01 * N_s / 10.0
        r_g = np.geomspace(max(100.0 * rg, 1e-4 * r_inf), 4.0 * r_inf, 20)
        n_s = (3.0 / (8.0 * np.pi)) * N_s * r_a / (r_g**1.5 * (r_g + r_a) ** 2.5)
        n_bh = (1.0 / (4.0 * np.pi)) * N_bh * r_a / (r_g**2.0 * (r_g + r_a) ** 2.0)
        M_enc = Mbh + N_s * m_s * (r_g / (r_g + r_a)) ** 1.5 + N_bh * m_bh * (r_g / (r_g + r_a))
        vc = np.sqrt(G_CGS * M_enc / r_g); P_r = 2.0 * np.pi * r_g / vc; sig1d = vc / np.sqrt(2.5)
        D_r = (G_CGS**2 * (m_s**2 * np.log(0.4*Mbh/m_s) * n_s + m_bh**2 * np.log(0.4*Mbh/m_bh) * n_bh)) / (0.34 * sig1d**3)
        R_lc = np.minimum(16.0 * rg / r_g, 0.99); DP = D_r * P_r; q_r = DP / R_lc
        alpha_r = (q_r**2 + q_r**4) ** 0.25; ln_inv = np.maximum(np.log(1.0 / R_lc), 0.5)
        dG_cap = (4.0 * np.pi * r_g**3 * n_bh / P_r) * (q_r * R_lc) / ((alpha_r - 1.0) * (1.0 - R_lc) + ln_inv) * YR_SEC
        S_arr = np.array([
            run_mc_S_curve(r_g[i]/rg, 800, 1, 0.0, q_rel, DP[i], 1.5, 0.025, np.uint64(808 + i*100003), max(10.0*r_inf_rg, 3.0*r_g[i]/rg), True, 0.2)[0]
            for i in range(len(r_g))
        ])
        rc = float(np.trapezoid(dG_cap * S_arr, np.log(r_g)))
        gh100 = rf["Gamma_hills_yr"] * (se_map[M] / rf["f_cap_emri"])
        dep = rf["dep_cap_fac"]
        seg2_raw.append((M, rc, gh100, gh100 / rc, (gh100 * dep) / rc))
    u4_s2 = next(x[3] for x in seg2_raw if x[0] == 4e6)
    ud4_s2 = next(x[4] for x in seg2_raw if x[0] == 4e6)
    seg2_rows = []
    for M, rc, gh100, unc, uncd in seg2_raw:
        row_s2 = {
            "Mbh_msun": M, "R_class_g20_yr": rc, "Gamma_hills_se100_yr": gh100,
            "uncal_HC_g20_se100": unc, "HC_anc_g20_se100_nodep": unc * 0.116 / u4_s2,
            "HC_anc_g20_se100_depcap": uncd * 0.116 / ud4_s2,
        }
        seg2_rows.append(row_s2)
        print(f"  M={M:7.1e}: R_cls(g2.0)={rc:.3e}, uncal_HC={unc:.3f}, "
              f"anc_HC(nodep)={row_s2['HC_anc_g20_se100_nodep']:.3f}, anc_HC(depcap)={row_s2['HC_anc_g20_se100_depcap']:.3f}")
    # Fiducial z<=4 cosmic Hills totals for both segregated+SE100 models
    lm_s2 = np.linspace(4.0, 7.0, 49); z_s2 = np.linspace(0.0, 4.0, 41); vw_s2 = dVc_dz_Gpc3(z_s2) / (1.0 + z_s2)
    Ms2_l = np.log10([x["Mbh_msun"] for x in seg2_rows])
    n_tot_s2 = bhmf_total_Mpc3(lm_s2, "Barausse12"); n_agn0_s2 = phi_agn_xue_Mpc3(lm_s2, "Phi2")
    fnsc_s2 = f_nsc_neumayer2020(lm_s2, "fiducial")
    nq_s2 = np.zeros((len(lm_s2), len(z_s2)))
    for iz, zv in enumerate(z_s2):
        ea = np.clip([agn_redshift_boost_shen2020(lm, zv, "xi1") for lm in lm_s2], 0.2, 50.0)
        nq_s2[:, iz] = n_tot_s2 - np.minimum(n_agn0_s2 * ea, n_tot_s2)
    seg2_cosmic = {}
    for lbl, key in [("nodep", "HC_anc_g20_se100_nodep"), ("depcap", "HC_anc_g20_se100_depcap")]:
        gh_arr = np.array([x[key] * s1m[x["Mbh_msun"]]["R_2D_SchwGeo_yr"] for x in seg2_rows])
        gh_g = 0.2 * (10.0 ** np.interp(lm_s2, Ms2_l, np.log10(np.maximum(gh_arr, 1e-30))))
        Rh = nq_s2 * fnsc_s2[:, None] * gh_g[:, None] * 1e9
        seg2_cosmic[lbl] = {
            "fid_z0_hills": float(np.trapezoid(Rh[:, 0], lm_s2)),
            "fid_cosmic_hills": float(np.trapezoid(np.trapezoid(Rh * vw_s2[None, :], z_s2, axis=1), lm_s2)),
        }
        print(f"  Fiducial Hills (seg_g2.0 + t_comb=100Myr, {lbl:6s}): z=0={seg2_cosmic[lbl]['fid_z0_hills']:.4f} Gpc^-3/yr, z<=4={seg2_cosmic[lbl]['fid_cosmic_hills']:.2f} yr^-1")

    # 12. Legacy ad-hoc flux-exponent cosmic-rate ablation across M_BH in [1e4, 1e7] (Round 2 Point 1 check)
    print("\n=== 12. Legacy ad-hoc flux-exponent cosmic-rate ablation (3D Kerr chi=0.9, fiducial host/wet/Hills) ===")
    s3_res = json.load(open(os.path.join(DATA_DIR, "stage3_results.json")))
    fid_h4 = s3_res["summaries"]["fiducial"]["cosmic_hills"]
    fid_w4 = s3_res["summaries"]["fiducial"]["cosmic_wet"]
    fid_h0 = s3_res["summaries"]["fiducial"]["z0_hills"]
    fid_w0 = s3_res["summaries"]["fiducial"]["z0_wet"]
    M_leg = [r["Mbh_msun"] for r in s1["mass_grid"]]
    logM_leg = np.log10(M_leg)
    legacy_cosmic_abl = []
    for tag_l, uFE_l, gexp_l in [
        ("legacy_Kerr09_noFE_exp0.0", False, 0.0),
        ("legacy_Kerr09_noFE_exp2.0", False, 2.0),
        ("legacy_Kerr09_FE_exp2.0",   True,  2.0),
        ("legacy_Kerr09_noFE_exp3.5", False, 3.5),
    ]:
        r_m = np.array([compute_legacy_ablation_rate(M, 2, 0.9, uFE_l, gexp_l, n_a=20, n_orbits=500, F_safe=0.05) for M in M_leg])
        g_interp = 10.0 ** np.interp(lm_s2, logM_leg, np.log10(np.maximum(r_m, 1e-30)))
        R_cls_l = nq_s2 * fnsc_s2[:, None] * (1.0 - 0.2) * g_interp[:, None] * 1e9
        c0_l = float(np.trapezoid(R_cls_l[:, 0], lm_s2))
        c4_l = float(np.trapezoid(np.trapezoid(R_cls_l * vw_s2[None, :], z_s2, axis=1), lm_s2))
        row_l = {
            "variant": tag_l, "use_FE": uFE_l, "geo_exp": gexp_l,
            "R_1e6_yr": float(r_m[4]), "R_4e6_yr": float(r_m[6]),
            "fid_z0_class": c0_l, "fid_z0_tot_with_rev_HW": c0_l + fid_h0 + fid_w0,
            "fid_cosmic_class": c4_l, "fid_cosmic_tot_with_rev_HW": c4_l + fid_h4 + fid_w4,
        }
        legacy_cosmic_abl.append(row_l)
        print(f"  {tag_l:28s}: R(1e6)={r_m[4]:.2e}, R(4e6)={r_m[6]:.2e} | z=0 cls={c0_l:.3f} | z<=4 cls={c4_l:5.1f}, tot={c4_l+fid_h4+fid_w4:5.1f} yr^-1")

    # 13. Out-of-sample Alush+26 Table 1 validation (m_CO = 1.4 & 50 M_sun, 12 extra entries)
    #     + 5-seed MC statistical uncertainty on 10 M_sun benchmarks
    print("\n=== 13. Out-of-sample Alush+26 Table 1 (1.4 & 50 M_sun) + 5-seed MC error bars ===")
    alush_oos_specs = [
        (1e6,  1.4, 1e-2,  "2D_Kepler", 0, 0.0, 7.4e-9),
        (1e6,  1.4, 1e-2,  "2D_Geod",   1, 0.0, 1.9e-8),
        (1e6,  1.4, 1e-2,  "3D_0.9",    2, 0.9, 4.0e-8),
        (1e4,  1.4, 1e-2,  "2D_Kepler", 0, 0.0, 4.2e-8),
        (1e4,  1.4, 1e-2,  "2D_Geod",   1, 0.0, 8.1e-8),
        (1e4,  1.4, 1e-2,  "3D_0.9",    2, 0.9, 1.0e-7),
        (1e6, 50.0, 5e-3,  "2D_Kepler", 0, 0.0, 9.6e-10),
        (1e6, 50.0, 5e-3,  "2D_Geod",   1, 0.0, 1.8e-9),
        (1e6, 50.0, 5e-3,  "3D_0.9",    2, 0.9, 1.9e-9),
        (1e4, 50.0, 5e-3,  "2D_Kepler", 0, 0.0, 1.0e-9),
        (1e4, 50.0, 5e-3,  "2D_Geod",   1, 0.0, 1.0e-9),
        (1e4, 50.0, 5e-3,  "3D_0.9",    2, 0.9, 1.0e-9),
    ]
    alush_oos_rows = []
    for M_o, mco_o, eta_o, lbl_o, mode_o, chi_o, ref_o in alush_oos_specs:
        r_o = compute_mc_emri_rate(
            M_o, mode=mode_o, chi=chi_o, m_co_msun=mco_o, gamma_star=1.75, gamma_bh=1.75,
            eta_bh=eta_o, n_a=24, n_orbits=800, F_safe=0.025, seed_base=101,
        )
        row_o = {
            "Mbh_msun": M_o, "m_co_msun": mco_o, "eta_bh": eta_o, "label": lbl_o,
            "rate_ours_yr": r_o["rate_emri_yr"], "rate_alush_yr": ref_o,
            "ratio_ours_to_alush": r_o["rate_emri_yr"] / ref_o, "cliff_frac": r_o["cliff_frac"],
        }
        alush_oos_rows.append(row_o)
        print(f"  OOS M={M_o:.0e} m_CO={mco_o:4.1f} {lbl_o:10s}: ours={r_o['rate_emri_yr']:.3e}, Alush26={ref_o:.2e} (ratio={row_o['ratio_ours_to_alush']:.2f})")

    mc_multiseed_err = []
    for M_e, lbl_e, mode_e, chi_e in [
        (1e6, "2D_Kepler", 0, 0.0),
        (1e6, "2D_Geod",   1, 0.0),
        (1e6, "3D_0.9",    2, 0.9),
        (4e6, "3D_0.9",    2, 0.9),
    ]:
        vals_e = [
            compute_mc_emri_rate(M_e, mode=mode_e, chi=chi_e, n_a=24, n_orbits=1000, F_safe=0.025, seed_base=sd)["rate_emri_yr"]
            for sd in [42, 1001, 2002, 3003, 4004]
        ]
        mu_e = float(np.mean(vals_e)); sd_e = float(np.std(vals_e, ddof=1))
        mc_multiseed_err.append({
            "Mbh_msun": M_e, "label": lbl_e, "n_seeds": 5, "n_orbits_per_bin": 1000,
            "mean_yr": mu_e, "std_yr": sd_e, "rel_1sigma": sd_e / mu_e, "seed_rates_yr": vals_e,
        })
        print(f"  5-seed M={M_e:.0e} {lbl_e:10s}: mean={mu_e:.3e} +/- {sd_e:.2e} (rel 1sigma={100*sd_e/mu_e:.1f}%)")

    out = {
        "Dc_z4_Mpc": dc4, "Vc_z4_Gpc3": vc4, "erdf_norm": [n1, n2],
        "hill_3body_conv": hill_conv,
        "anchored_hc_table": anc_rows,
        "extended_sobol": ext_ST,
        "extended_sobol_p5_p50_p95": [float(x) for x in np.percentile(yA, [5, 50, 95])],
        "babak_z45": {"fid_class": cls45_fid, "fid_total": tot45_fid, "gair10_class": cls45_g10},
        "z_slices_Gpc3_yr": z_slices,
        "segregated_dehnen_anchor_reconciliation": seg_anchor_rows,
        "se100_mass_scan": se100_mass_scan,
        "lisa_robson19_table3_sensitivity": lisa_phys_check,
        "sobol_10factor_audit": sobol10,
        "sobol_10factor_p5_p50_p95": [float(x) for x in np.percentile(yAt, [5, 50, 95])],
        "segregated_dehnen_g20_mass_scan": seg2_rows,
        "segregated_dehnen_g20_cosmic_fid": seg2_cosmic,
        "legacy_flux_exponent_cosmic_ablation": legacy_cosmic_abl,
        "alush_table1_out_of_sample_1p4_50": alush_oos_rows,
        "mc_multiseed_uncertainty": mc_multiseed_err,
    }
    with open(os.path.join(DATA_DIR, "extra_checks.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved extra_checks.json")


if __name__ == "__main__":
    main()
