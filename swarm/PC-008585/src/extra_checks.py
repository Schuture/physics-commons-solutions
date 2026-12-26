"""Supplementary rigor checks for PC-008585:
1. Cosmology V_c(z=4) & ERDF normalization & no-double-counting checks.
2. Exact Hill 3-body horizon (t_end) & timestep convergence check.
3. Exact Sersante-anchored Hills/Classical table across M_BH in [1e4, 1e7] M_sun.
4. Extended Sobol check including 10x classical CO-fraction (eta_bh) uncertainty [0.01, 0.10].
5. Note on single-bin Wilson 1-sigma MC binomial errors for S(a_0).
6. Comparison of Fiducial vs Babak+2017 Table 1 total intrinsic rates (z <= 4.5).
"""

import json
import numpy as np
from scipy.integrate import quad
from constants import dVc_dz_Gpc3, comoving_distance_Mpc
from stage3_intrinsic_rates import erdf_xi, sobol_variance_decomposition, build_rate_density, bhmf_total_Mpc3, phi_agn_xue_Mpc3, gamma_wet_yr, f_nsc_neumayer2020, agn_redshift_boost_shen2020
from stage2_hills_scaling import _parabolic_R, _hill_accel, _xs_u, _xs_n
import numba as nb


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
    s1 = json.load(open("work/PC-008585/data/stage1_results.json"))
    s2 = json.load(open("work/PC-008585/data/stage2_results.json"))
    s3 = json.load(open("work/PC-008585/data/stage3_results.json"))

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

    # 3. Anchored Hills/Classical table across M_BH [1e4, 1e7]
    hc_4e6_fix = next(r["Hills_to_Class_same_NSC_mu1"] for r in s2["mass_grid_fixed_01AU"] if r["Mbh_msun"] == 4e6)
    afac = 0.116 / hc_4e6_fix
    print(f"\nAnchored Hills/Classical table (anchor_fac={afac:.4f}, mu_b=1.0 vs mu_b=0.2):")
    anc_rows = []
    for rf, rl, rh, ru in zip(s2["mass_grid_fixed_01AU"], s2["mass_grid_logflat"], s2["mass_grid_heavy_20_20"], s2["mass_grid_unequal_15_5"]):
        row = {
            "Mbh_msun": rf["Mbh_msun"],
            "HC_fix_mu1_anc": rf["Hills_to_Class_same_NSC_mu1"] * afac,
            "HC_lf_mu1_anc": rl["Hills_to_Class_mu1"] * afac,
            "HC_fix_mu02_anc": 0.2 * rf["Hills_to_Class_same_NSC_mu1"] * afac,
            "HC_heavy_mu1_anc": rh["Hills_to_Class_same_NSC_mu1"] * afac,
            "HC_unequal_mu1_anc": ru["Hills_to_Class_same_NSC_mu1"] * afac,
            "f_pinhole": rf["f_pinhole"],
            "a_hard_AU": rf["a_hard_AU"],
        }
        anc_rows.append(row)
        print(f"  M={row['Mbh_msun']:7.1e}: fix(mu=1)={row['HC_fix_mu1_anc']:.3f}, lf(mu=1)={row['HC_lf_mu1_anc']:.3f}, "
              f"fix(mu=0.2)={row['HC_fix_mu02_anc']:.3f}, 20+20={row['HC_heavy_mu1_anc']:.3f}, 15+5={row['HC_unequal_mu1_anc']:.3f}")

    # 4. Extended Sobol including 10x eta_bh (classical CO fraction [0.01, 0.10] bracketing Babak+2017!)
    logM = np.linspace(4.0, 7.0, 25); z = np.linspace(0.0, 4.0, 21)
    vw = dVc_dz_Gpc3(z) / (1.0 + z)
    V_tot = float(np.trapezoid(vw, z))
    c_bar = bhmf_total_Mpc3(logM, "Barausse12"); c_gai = bhmf_total_Mpc3(logM, "Gair10")
    fnsc_lo = f_nsc_neumayer2020(logM, "low"); fnsc_hi = f_nsc_neumayer2020(logM, "unity")
    Ms1 = np.log10([r["Mbh_msun"] for r in s1["mass_grid"]])
    g_k9 = 10.0 ** np.interp(logM, Ms1, np.log10([r["R_3D_Kerr09_yr"] for r in s1["mass_grid"]]))
    g_kep = 10.0 ** np.interp(logM, Ms1, np.log10([r["R_2D_Kepler_yr"] for r in s1["mass_grid"]]))
    Ms2 = np.log10([r["Mbh_msun"] for r in s2["mass_grid_fixed_01AU"]])
    h_anc = 10.0 ** np.interp(logM, Ms2, np.log10([r["Gamma_hills_s1matched_yr"] * afac for r in s2["mass_grid_fixed_01AU"]]))
    loglE = np.linspace(-3.0, 0.0, 31); lm2d, le2d = np.meshgrid(logM, loglE, indexing="ij")
    gw_w1 = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0) * erdf_xi(loglE, "xi1")[None, :], loglE, axis=1)
    gw_n1 = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0) * erdf_xi(loglE, "xi1")[None, :], loglE, axis=1)
    gw_w2 = np.trapezoid(gamma_wet_yr(lm2d, le2d, True, 100.0) * erdf_xi(loglE, "xi2")[None, :], loglE, axis=1)
    gw_n2 = np.trapezoid(gamma_wet_yr(lm2d, le2d, False, 100.0) * erdf_xi(loglE, "xi2")[None, :], loglE, axis=1)
    ez1 = np.array([[np.clip(agn_redshift_boost_shen2020(lm, zv, "xi1"), 0.2, 50.0) for zv in z] for lm in logM])
    ez2 = np.array([[np.clip(agn_redshift_boost_shen2020(lm, zv, "xi2"), 0.2, 50.0) for zv in z] for lm in logM])
    Vz1 = np.trapezoid(ez1 * vw[None, :], z, axis=1); Vz2 = np.trapezoid(ez2 * vw[None, :], z, axis=1)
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

    # 6. Check max binomial 1-sigma error on S(a_0) (n=1500 => sqrt(0.25/1500)=0.013)
    print(f"\nMC binomial 1-sigma half-width bound at S=0.5: n=1500 -> {np.sqrt(0.25/1500):.4f}, n=3600 -> {np.sqrt(0.25/3600):.4f}")

    # 7. Exact z=0..4 redshift slice of total R_c [Gpc^-3 yr^-1] integrated over M_BH in [1e4, 1e7]
    npz = np.load("work/PC-008585/data/stage3_grids.npz")
    zg = npz["z_grid"]; lmg = npz["logM_grid"]
    z_slices = []
    print("\nRedshift evolution of mass-integrated intrinsic rate [Gpc^-3 yr^-1] (M in [1e4, 1e7]):")
    for zv in [0.0, 0.5, 1.0, 2.0, 3.0, 4.0]:
        iz = int(np.argmin(np.abs(zg - zv)))
        fc = float(np.trapezoid(npz["fid_class"][:, iz], lmg))
        fh = float(np.trapezoid(npz["fid_hills"][:, iz], lmg))
        fw = float(np.trapezoid(npz["fid_wet"][:, iz], lmg))
        nw = float(np.trapezoid(npz["noint_wet"][:, iz], lmg))
        ow = float(np.trapezoid(npz["opt_wet"][:, iz], lmg))
        z_slices.append({"z": zv, "fid_class": fc, "fid_hills": fh, "fid_wet": fw, "wet_noint": nw, "opt_wet": ow})
        print(f"  z={zv:.1f}: cls={fc:.3f}, hil={fh:.3f}, wet(fid)={fw:.4f}, wet(opt)={ow:.3f}, wet(noint)={nw:.3f}")

    out = {
        "Dc_z4_Mpc": dc4, "Vc_z4_Gpc3": vc4, "erdf_norm": [n1, n2],
        "hill_3body_conv": hill_conv,
        "anchored_hc_table": anc_rows,
        "extended_sobol": ext_ST,
        "extended_sobol_p5_p50_p95": [float(x) for x in np.percentile(yA, [5, 50, 95])],
        "babak_z45": {"fid_class": cls45_fid, "fid_total": tot45_fid, "gair10_class": cls45_g10},
        "z_slices_Gpc3_yr": z_slices,
    }
    with open("work/PC-008585/data/extra_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved work/PC-008585/data/extra_checks.json")


if __name__ == "__main__":
    main()
