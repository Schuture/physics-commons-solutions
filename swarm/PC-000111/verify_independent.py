#!/usr/bin/env python3
"""
PC-000111 Independent Cross-Verification Script (fast ~8 s standalone verifier).

Provides three independent checks beyond qi_analysis.py:
  1. First-principles CLW scaling law Omega_phi^tracker ~ N^2 and envelope-theorem
     verification of why Delta_chi^2_tracker scales as N^2 (not N^4) via the non-zero
     DESI DR2 + CMB gradient at the LCDM boundary.
  2. Independent implicit stiff ODE solver (Radau) cross-check against DOP853 on both
     rolling-tracker and flat-floor end-to-end benchmarks, plus direct GL32 vs scipy.quad
     verification on the sharply varying rolling-tracker f_DE(z).
  3. DESI DR2 BAO-only (no CMB theta_* prior) vs joint DESI DR2 + CMB tracker check.
"""
import json, os, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize, brentq
import qi_analysis as q


def main():
    t0 = time.time()
    out_dir = os.path.dirname(os.path.abspath(__file__))
    out = {}

    # 1. First-principles CLW scaling law & envelope-theorem linearity in epsilon
    print("[1] FIRST-PRINCIPLES CLW TRACKER SCALING LAW & ENVELOPE-THEOREM CHECK")
    scaling_rows = {}
    for n in [1, 2, 3, 4]:
        x_tr = (40.0 / (254.5 - 40.0)) ** (1.0 / (2 * n))
        Ns_list = [0.25, 0.5, 1.0, 2.0, 4.0]
        rows = []
        for Ns in Ns_list:
            r = q.evolve_exp_plateau_from_xfrz(n, Ns, x_tr, tune_vfloor=False, chi2_lcdm=15.314563)
            rows.append({
                "N_Mpl": Ns, "Ode_cmb": float(r["Ode_cmb"]), "Ode_cmb_over_N2": float(r["Ode_cmb"] / Ns**2),
                "one_plus_w0": float(1.0 + r["w0"]), "dchi2": float(r["dchi2"]), "dchi2_over_N2": float(r["dchi2"] / Ns**2),
            })
        lN = np.log([x["N_Mpl"] for x in rows[1:]])
        p_ode = float(np.polyfit(lN, np.log([max(x["Ode_cmb"], 1e-30) for x in rows[1:]]), 1)[0])
        p_chi = float(np.polyfit(lN, np.log([max(x["dchi2"], 1e-30) for x in rows[1:]]), 1)[0])
        scaling_rows[str(n)] = {"slope_Ode_cmb_vs_N": p_ode, "slope_dchi2_vs_N": p_chi, "points": rows}
        print(f"  n={n}: d(ln Ode_cmb)/d(ln N)={p_ode:.3f}, d(ln dchi2)/d(ln N)={p_chi:.3f}, dchi2(N=1)={rows[2]['dchi2']:+.3f}")

    # Envelope-theorem linearity check at LCDM boundary (n=3, N=1.0 tracker perturbation f_eps = 1 + eps*(f_DE - 1))
    h_fid = q.H0_FID / 100.0; Om0 = 0.3002
    Or0 = q.OMEGA_GAMMA_H2 * (1.0 + q.N_EFF_SM * (7.0/8.0) * (4.0/11.0)**(4.0/3.0)) / (h_fid**2)
    Ode0 = 1.0 - Om0 - Or0
    x_tr3 = (40.0 / (254.5 - 40.0)) ** (1.0 / 6.0)
    def _VdV3(phi):
        ax = abs(phi); x6 = ax**6; den = 1.0 + x6
        Vh = Ode0 * np.exp(min(254.5 * x6 / den, 650.0)) if ax <= 1 else Ode0 * np.exp(min(254.5 / (1.0 + ax**(-6)), 650.0))
        dVh = np.sign(phi) * Vh * (6.0 * 254.5) * (ax**5 / den**2 if ax <= 1 else ax**(-7) / (1.0 + ax**(-6))**2)
        return Vh, dVh
    Vh_i, _ = _VdV3(x_tr3); z_s = max(1e5, (1e8 * Vh_i / Or0)**0.25); N_i = -np.log1p(z_s)
    E2_i = Om0 * np.exp(-3.0 * N_i) + Or0 * np.exp(-4.0 * N_i) + Vh_i
    def _ode3(N_ef, Y):
        phi, pi, lnE = Y; rr = Or0 * np.exp(-4.0 * N_ef); rm = Om0 * np.exp(-3.0 * N_ef); Vh, dVh = _VdV3(phi); E2 = np.exp(2.0 * lnE)
        tp = (rr + 1.5 * rm + 3.0 * Vh) / E2
        return [pi, -tp * pi - 3.0 * dVh / E2, -3.0 + tp]
    s3 = solve_ivp(_ode3, [N_i, 0.0], [x_tr3, 0.0, 0.5 * np.log(E2_i)], rtol=1e-10, atol=1e-12, method="DOP853", dense_output=True)
    p0, pi0, lnE0 = s3.y[0, -1], s3.y[1, -1], s3.y[2, -1]; Vh0, _ = _VdV3(p0); Kh0 = (pi0**2 / 6.0) * np.exp(2.0 * lnE0)
    z_tb = np.concatenate([[0.0], np.geomspace(1e-3, 1500.0, 120)])
    f_tb = [((s3.sol(-np.log1p(z))[1]**2 / 6.0) * np.exp(2.0 * s3.sol(-np.log1p(z))[2]) + _VdV3(s3.sol(-np.log1p(z))[0])[0]) / (Kh0 + Vh0) for z in z_tb]
    cs_f3 = CubicSpline(np.log1p(z_tb), np.log(np.maximum(f_tb, 1e-300)))
    c_l = q.fit_chi2_fde_fast(lambda z: np.ones_like(z), tol=1e-8)
    env_rows = []
    for eps in [-0.25, -0.1, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0]:
        dc = float(q.fit_chi2_fde_fast(lambda z, e=eps: np.maximum(1e-6, 1.0 + e * (np.exp(cs_f3(np.log1p(z))) - 1.0)), tol=1e-7) - c_l)
        env_rows.append({"eps": eps, "dchi2": dc, "dchi2_over_eps": float(dc / eps)})
    grad_lcdm = float((env_rows[2]["dchi2"] - env_rows[1]["dchi2"]) / 0.2)
    print(f"  Envelope-theorem gradient d(chi2)/d(eps)|_LCDM = {grad_lcdm:+.4f} (>0 -> Delta chi2 ~ Omega_phi ~ N^2!)")
    out["clw_scaling_and_envelope"] = {"by_n": scaling_rows, "envelope_eps_scan": env_rows, "dchi2_deps_at_LCDM": grad_lcdm}

    # 2. Independent implicit Radau solver vs DOP853 & rolling-tracker GL32 vs scipy.quad
    print("\n[2] INDEPENDENT RADAU SOLVER & ROLLING-TRACKER GL32 vs scipy.quad")
    radau_rows = []
    for n_b, N_b, T_b in [(3, 4.0, 2.07e7), (3, 5.41, 1.65e6)]:
        tr = q.build_self_consistent_trajectory("exp_plateau", n_b, N_b, rtol=1e-11)
        r_inf = q.match_Treh_on_trajectory(tr, T_b)
        lt_dop = q.evolve_exp_plateau_end_to_end(tr, r_inf, chi2_lcdm=15.314563, rtol=1e-10, neq_rtol=1e-10)
        c_val = np.log(r_inf["V_scale"] / q.RHO_DE_MPL4)
        V_inf, g_s = r_inf["V_scale"], r_inf["g_star_reh"]
        x_e, px_e, _, _, _ = tr.eval_bg(tr.N_end)
        phi_e, pi_e = N_b * x_e, N_b * px_e
        rho_m0 = 3.0 * q.H0_MPL**2 * Om0
        ln_a0_aeq = np.log(T_b / q.T0_GEV) + (1.0 / 3.0) * np.log(g_s / q.G_S0)
        N_0 = lt_dop["N_eq"] + ln_a0_aeq
        def _VdV(phi):
            ax = abs(phi) / N_b
            if ax == 0.0: return V_inf * np.exp(-c_val), 0.0
            if ax <= 1.0:
                x2n = ax**(2 * n_b); den = 1.0 + x2n; V = V_inf * np.exp(-c_val / den)
                return V, np.sign(phi) * V * (2.0 * n_b * c_val / N_b) * (ax**(2 * n_b - 1)) / (den * den)
            ix = 1.0 / ax; ix2n = ix**(2 * n_b); den = 1.0 + ix2n; V = V_inf * np.exp(-c_val * ix2n / den)
            return V, np.sign(phi) * V * (2.0 * n_b * c_val / N_b) * (ix**(2 * n_b + 1)) / (den * den)
        def _ode(N_ef, Y):
            phi, pi, lnH = Y; zln = N_0 - N_ef; rm = rho_m0 * np.exp(3.0 * zln); rr, Dr = q.sm_rhor_fast(zln)
            V, dV = _VdV(phi); H2 = np.exp(2.0 * np.clip(lnH, -350.0, 100.0))
            tp = ((1.0 - Dr / 6.0) * rr + 0.5 * rm + V) / H2
            return [pi, -tp * pi - dV / H2, -3.0 + tp]
        rr_i, _ = q.sm_rhor_fast(N_0); rm_i = rho_m0 * np.exp(3.0 * N_0); V_i, _ = _VdV(phi_e)
        lnH_i = np.log(np.sqrt((rr_i + rm_i + V_i) / (3.0 - 0.5 * pi_e**2)))
        N_mid = min(N_0 - 15.0, lt_dop["N_eq"] + 8.0)
        s1 = solve_ivp(_ode, [0.0, N_mid], [phi_e, pi_e, lnH_i], rtol=1e-10, atol=1e-12, method="Radau", max_step=0.05)
        s2 = solve_ivp(_ode, [N_mid, N_0], s1.y[:, -1], rtol=1e-10, atol=1e-12, method="Radau", dense_output=True)
        p0, pi0, lnH0 = s2.y[0, -1], s2.y[1, -1], s2.y[2, -1]; V0, _ = _VdV(p0); K0 = 0.5 * np.exp(2.0 * lnH0) * pi0**2
        w0_rad = float((K0 - V0) / (K0 + V0)); phi_frz_rad = float(s1.y[0, -1] / N_b)
        f_tb_r = [(0.5 * np.exp(2.0 * s2.sol(N_0 - np.log1p(z))[2]) * s2.sol(N_0 - np.log1p(z))[1]**2 + _VdV(s2.sol(N_0 - np.log1p(z))[0])[0]) / (K0 + V0) for z in z_tb]
        cs_fr = CubicSpline(np.log1p(z_tb), np.log(np.maximum(f_tb_r, 1e-300)))
        tot_gl, _, _, x_bf = q.fit_chi2_detailed(lambda z: np.exp(cs_fr(np.log1p(z))), include_ede_in_rs=False, tol=1e-7)
        h, ob, obc = x_bf
        Or_l = q.OMEGA_GAMMA_H2 * (1.0 + (q.N_EFF_SM - 1.0) * (7.0 / 8.0) * (4.0 / 11.0)**(4.0 / 3.0)) / (h * h)
        Ode_l = 1.0 - (obc + q.OMEGA_NU_H2) / (h * h) - Or_l
        def _EoZ_sc(z):
            f_nu = np.sqrt(1.0 + (0.00880 * (1.0 + z))**2)
            return np.sqrt(max(1e-30, (obc / h**2) * (1.0 + z)**3 + (q.OMEGA_NU_H2 / h**2) * f_nu * (1.0 + z)**3 + Or_l * (1.0 + z)**4 + Ode_l * float(np.exp(cs_fr(np.log1p(z))))))
        tot_quad = float(q.chi2_desi_cmb_from_EoZ(h, ob, obc, _EoZ_sc))
        dchi2_rad = float(tot_gl - 15.3145625448)
        rec = {
            "n": n_b, "N_Mpl": N_b, "Treh_GeV": T_b,
            "dop853_phi_frz_N": lt_dop["phi_frz_N"], "radau_phi_frz_N": phi_frz_rad,
            "abs_diff_phi_frz_N": float(abs(lt_dop["phi_frz_N"] - phi_frz_rad)),
            "dop853_w0": lt_dop["w0"], "radau_w0": w0_rad, "abs_diff_w0": float(abs(lt_dop["w0"] - w0_rad)),
            "dop853_dchi2": lt_dop["dchi2"], "radau_dchi2": dchi2_rad, "abs_diff_dchi2": float(abs(lt_dop["dchi2"] - dchi2_rad)),
            "gl32_vs_quad_abs_diff": float(abs(tot_gl - tot_quad)),
        }
        radau_rows.append(rec)
        print(f"  ({n_b}, {N_b}, {T_b:.2e}): DOP853 vs Radau |d(phi_frz/N)|={rec['abs_diff_phi_frz_N']:.2e}, |dw0|={rec['abs_diff_w0']:.2e}, |d(dchi2)|={rec['abs_diff_dchi2']:.2e} | GL32 vs quad={rec['gl32_vs_quad_abs_diff']:.2e}")
    out["radau_and_rolling_quad_check"] = radau_rows

    # 3. DESI DR2 BAO-only (no CMB theta_* prior) check on tracker
    print("\n[3] DESI DR2 BAO-ONLY (NO CMB PRIOR) CHECK ON TRACKER")
    def _fit_bao_only(fde_vec_func):
        def obj(p):
            h, obc = p; ob = 0.02237
            if h < 0.45 or h > 0.90 or obc < 0.08 or obc > 0.25: return 1e12
            Or_l = q.OMEGA_GAMMA_H2 * (1.0 + (q.N_EFF_SM - 1.0) * (7.0 / 8.0) * (4.0 / 11.0)**(4.0 / 3.0)) / (h * h)
            Ode = 1.0 - (obc + q.OMEGA_NU_H2) / (h * h) - Or_l
            if Ode <= 0.05: return 1e12
            def EoZ(z):
                f_nu = np.sqrt(1.0 + (0.00880 * (1.0 + z))**2)
                return np.sqrt(np.maximum(1e-30, (obc / h**2) * (1.0 + z)**3 + (q.OMEGA_NU_H2 / h**2) * f_nu * (1.0 + z)**3 + Or_l * (1.0 + z)**4 + Ode * fde_vec_func(z)))
            zd = q.z_drag_eh(ob, obc); rd = q.RD_CAL * q.sound_horizon_fast(ob, obc, zd)
            z_g = np.array([0.0, 0.295, 0.510, 0.706, 0.934, 1.321, 1.484, 2.330])
            u_g = np.log1p(z_g); du = np.diff(u_g)
            z_p = np.expm1(u_g[:-1, None] + du[:, None] * q._GL32_T[None, :])
            dm_v = np.concatenate([[0.0], (q.C_KMS / (100.0 * h)) * np.cumsum(du * np.sum(q._GL32_WT[None, :] * (1.0 + z_p) / EoZ(z_p), axis=1))])
            z_ev = np.array([q.DESI_BGS[0]] + [row[0] for row in q.DESI_2D]); E_ev = EoZ(z_ev)
            z_bgs, dv_o, s_dv = q.DESI_BGS
            c2 = (((z_bgs * dm_v[1]**2 * (q.C_KMS / (100.0 * h * E_ev[0])))**(1.0 / 3.0) / rd - dv_o) / s_dv)**2
            for idx, (z_i, dm_o, s_dm, dh_o, s_dh, r_mh) in enumerate(q.DESI_2D):
                dx = (dm_v[idx + 2] / rd - dm_o) / s_dm; dy = ((q.C_KMS / (100.0 * h * E_ev[idx + 1])) / rd - dh_o) / s_dh
                c2 += (dx * dx + dy * dy - 2.0 * r_mh * dx * dy) / (1.0 - r_mh * r_mh)
            return float(c2)
        res = minimize(obj, [0.684, 0.140], method="Nelder-Mead", options={"xatol": 1e-7, "fatol": 1e-7})
        return float(res.fun), res.x

    bao_l, x_bl = _fit_bao_only(lambda z: np.ones_like(z))
    bao_rows = []
    for n, Ns in [(2, 3.0), (3, 3.0), (3, 4.0), (3, 5.41)]:
        x_tr = (40.0 / (254.5 - 40.0)) ** (1.0 / (2 * n))
        def _VdV_b(phi, n=n, Ns=Ns):
            ax = abs(phi) / Ns; x2n = ax**(2 * n); den = 1.0 + x2n
            Vh = Ode0 * np.exp(min(254.5 * x2n / den, 650.0)) if ax <= 1 else Ode0 * np.exp(min(254.5 / (1.0 + ax**(-2 * n)), 650.0))
            dVh = np.sign(phi) * Vh * (2.0 * n * 254.5 / Ns) * (ax**(2 * n - 1) / den**2 if ax <= 1 else ax**(-2 * n - 1) / (1.0 + ax**(-2 * n))**2)
            return Vh, dVh
        Vh_i, _ = _VdV_b(x_tr * Ns); z_st = max(1e5, (1e8 * Vh_i / Or0)**0.25); N_st = -np.log1p(z_st)
        E2_st = Om0 * np.exp(-3.0 * N_st) + Or0 * np.exp(-4.0 * N_st) + Vh_i
        def _ode_b(N_ef, Y):
            phi, pi, lnE = Y; rr = Or0 * np.exp(-4.0 * N_ef); rm = Om0 * np.exp(-3.0 * N_ef); Vh, dVh = _VdV_b(phi); E2 = np.exp(2.0 * lnE)
            tp = (rr + 1.5 * rm + 3.0 * Vh) / E2
            return [pi, -tp * pi - 3.0 * dVh / E2, -3.0 + tp]
        sb = solve_ivp(_ode_b, [N_st, 0.0], [x_tr * Ns, 0.0, 0.5 * np.log(E2_st)], rtol=1e-10, atol=1e-12, method="DOP853", dense_output=True)
        p0, pi0, lnE0 = sb.y[0, -1], sb.y[1, -1], sb.y[2, -1]; Vh0, _ = _VdV_b(p0); Kh0 = (pi0**2 / 6.0) * np.exp(2.0 * lnE0)
        z_t2 = np.concatenate([[0.0], np.geomspace(1e-3, 10.0, 80)])
        f_t2 = [((sb.sol(-np.log1p(z))[1]**2 / 6.0) * np.exp(2.0 * sb.sol(-np.log1p(z))[2]) + _VdV_b(sb.sol(-np.log1p(z))[0])[0]) / (Kh0 + Vh0) for z in z_t2]
        cs_fb = CubicSpline(np.log1p(z_t2), np.log(np.maximum(f_t2, 1e-300)))
        b_tr, x_bt = _fit_bao_only(lambda z: np.exp(cs_fb(np.log1p(z))))
        rec_b = {"n": n, "N_Mpl": Ns, "dchi2_BAO_only": float(b_tr - bao_l), "h_BAO_only": float(x_bt[0]), "Om_BAO_only": float((x_bt[1] + q.OMEGA_NU_H2) / x_bt[0]**2)}
        bao_rows.append(rec_b)
        print(f"  Tracker ({n}, N={Ns:4.2f}) BAO-only: dchi2={rec_b['dchi2_BAO_only']:+.3f} (h={rec_b['h_BAO_only']:.4f}, Om={rec_b['Om_BAO_only']:.4f})")
    out["desi_bao_only_check"] = {"lcdm_bao_only_chi2": bao_l, "lcdm_h": float(x_bl[0]), "lcdm_Om": float((x_bl[1] + q.OMEGA_NU_H2) / x_bl[0]**2), "trackers": bao_rows}

    # 4. Freezing-tracker w_phi(z) redshift profile & CPL (w0, wa) projection (contrasting with thawing hilltop!)
    print("\n[4] FREEZING-TRACKER w_phi(z) PROFILE & CPL (w0, wa) PROJECTION")
    profile_rows = []
    z_prof = [0.0, 0.5, 1.0, 2.0, 10.0, 100.0, 1090.0]
    z_cpl = np.linspace(0.0, 2.0, 41)
    a_cpl = 1.0 / (1.0 + z_cpl)
    for n, Ns in [(2, 3.0), (3, 3.0), (3, 4.0), (3, 5.41)]:
        x_tr = (40.0 / (254.5 - 40.0)) ** (1.0 / (2 * n))
        def _VdV_p(phi, n=n, Ns=Ns):
            ax = abs(phi) / Ns; x2n = ax**(2 * n); den = 1.0 + x2n
            Vh = Ode0 * np.exp(min(254.5 * x2n / den, 650.0)) if ax <= 1 else Ode0 * np.exp(min(254.5 / (1.0 + ax**(-2 * n)), 650.0))
            dVh = np.sign(phi) * Vh * (2.0 * n * 254.5 / Ns) * (ax**(2 * n - 1) / den**2 if ax <= 1 else ax**(-2 * n - 1) / (1.0 + ax**(-2 * n))**2)
            return Vh, dVh
        Vh_i, _ = _VdV_p(x_tr * Ns); z_st = max(1e5, (1e8 * Vh_i / Or0)**0.25); N_st = -np.log1p(z_st)
        E2_st = Om0 * np.exp(-3.0 * N_st) + Or0 * np.exp(-4.0 * N_st) + Vh_i
        def _ode_p(N_ef, Y):
            phi, pi, lnE = Y; rr = Or0 * np.exp(-4.0 * N_ef); rm = Om0 * np.exp(-3.0 * N_ef); Vh, dVh = _VdV_p(phi); E2 = np.exp(2.0 * lnE)
            tp = (rr + 1.5 * rm + 3.0 * Vh) / E2
            return [pi, -tp * pi - 3.0 * dVh / E2, -3.0 + tp]
        sp = solve_ivp(_ode_p, [N_st, 0.0], [x_tr * Ns, 0.0, 0.5 * np.log(E2_st)], rtol=1e-10, atol=1e-12, method="DOP853", dense_output=True)
        def _w_om_at(z):
            ph, pi, lnE = sp.sol(-np.log1p(z))
            Vh, _ = _VdV_p(ph); E2 = np.exp(2.0 * lnE); Kh = (pi**2 / 6.0) * E2
            return float((Kh - Vh) / (Kh + Vh)), float((Kh + Vh) / E2)
        w_vals = {str(z): _w_om_at(z)[0] for z in z_prof}
        om_vals = {str(z): _w_om_at(z)[1] for z in z_prof}
        w_fit = np.array([_w_om_at(z)[0] for z in z_cpl])
        w0_c, wa_c = np.linalg.lstsq(np.column_stack([np.ones_like(a_cpl), 1.0 - a_cpl]), w_fit, rcond=None)[0]
        rec_p = {"n": n, "N_Mpl": Ns, "w_of_z": w_vals, "Omega_phi_of_z": om_vals, "w0_cpl": float(w0_c), "wa_cpl": float(wa_c)}
        profile_rows.append(rec_p)
        print(f"  Tracker ({n}, N={Ns:4.2f}): w(0,0.5,1,2,10,1090)=({w_vals['0.0']:.4f}, {w_vals['0.5']:.3f}, {w_vals['1.0']:.3f}, {w_vals['2.0']:.3f}, {w_vals['10.0']:.3f}, {w_vals['1090.0']:+.3f}) | CPL=({w0_c:.3f}, {wa_c:+.3f})")
    out["freezing_tracker_profiles"] = profile_rows

    # 5. Full-N KKLTI attractor accuracy curve (N in [0.01, 5.4] M_Pl) & Exp Plateau -r/8 shift
    print("\n[5] FULL-N KKLTI ATTRACTOR ACCURACY CURVE & EXP PLATEAU -r/8 SHIFT")
    fullN_kklti = []
    for fam in ["kklt_plateau", "exp_plateau"]:
        for n in [1, 2, 3, 4]:
            pts_k = []
            for sc in [0.01, 0.1, 0.5, 1.0, 3.0, 5.4]:
                tr_k = q.build_self_consistent_trajectory(fam, n, sc)
                if tr_k is None: continue
                rk = q.match_Treh_on_trajectory(tr_k, 1e8 if fam == "exp_plateau" else 1e12)
                if rk is None: continue
                mu_e = float((tr_k.c_val**(1.0 / (2 * n))) * sc) if fam == "exp_plateau" else float(sc)
                ns_k = float(q.kklti_attractor_ns(n, rk["N_star"]))
                diff = float(rk["ns"] - ns_k)
                pts_k.append({
                    "N_Mpl": sc, "mu_eff_Mpl": mu_e, "N_star": float(rk["N_star"]),
                    "ns_exact": float(rk["ns"]), "ns_KKLTI": ns_k, "diff_ns": diff,
                    "r_exact": float(rk["r"]), "diff_over_r": float(diff / rk["r"]) if rk["r"] > 1e-12 else None,
                })
            fullN_kklti.append({"family": fam, "n": n, "points": pts_k})
            p_hi = pts_k[-1]
            print(f"  {fam:12s} n={n} at N={p_hi['N_Mpl']:.1f} (mu={p_hi['mu_eff_Mpl']:5.2f}): diff_ns={p_hi['diff_ns']:+.2e}, r={p_hi['r_exact']:.3e}, diff/r={p_hi['diff_over_r']:+.4f}")
    out["full_N_kklti_accuracy"] = fullN_kklti

    # 6. CMB-dataset sensitivity of unconditional (N <= N_safe(n)) Exp Plateau viability
    print("\n[6] CMB-DATASET SENSITIVITY UNDER UNCONDITIONAL N <= N_safe(n) BOUND")
    res_main = json.load(open(os.path.join(out_dir, "results_summary.json")))
    n_safe_map = {int(k): v["N_safe_dchi2_4"] for k, v in res_main["late_time_plateau"]["N_safe_bounds"].items()}
    logT_ds = np.linspace(np.log10(q.T_BBN_GEV), 15.0, 64)
    ds_sens = {}
    for n in [1, 2, 3, 4]:
        N_cap = n_safe_map[n]
        pts_u = []
        for sc in np.geomspace(1e-3, N_cap, 20):
            tr_u = q.build_self_consistent_trajectory("exp_plateau", n, sc)
            if tr_u is None: continue
            for lT in logT_ds:
                ru = q.match_Treh_on_trajectory(tr_u, 10.0**lT)
                if ru is not None: pts_u.append((sc, 10.0**lT, ru))
        ds_sens[str(n)] = {}
        for dname, dcfg in q.OBS_DATASETS.items():
            ok = [p for p in pts_u if p[2]["r"] <= dcfg["r_max95"] and p[2]["dneff_gw"] <= dcfg["dneff_cons"]]
            v1 = [p for p in ok if abs(p[2]["ns"] - dcfg["ns_mean"]) <= dcfg["ns_sig"]]
            v2 = [p for p in ok if abs(p[2]["ns"] - dcfg["ns_mean"]) <= 2.0 * dcfg["ns_sig"]]
            min_z = min(abs(p[2]["ns"] - dcfg["ns_mean"]) / dcfg["ns_sig"] for p in ok)
            ds_sens[str(n)][dname] = {
                "viable_1sig": len(v1) > 0, "viable_2sig": len(v2) > 0, "min_sigma": float(min_z),
                "scale_range_1sig": [float(min(p[0] for p in v1)), float(max(p[0] for p in v1))] if v1 else None,
            }
        print(f"  Exp Plateau n={n} (N<={N_cap:.3f}): P-ACT-LB 1s={ds_sens[str(n)]['P_ACT_LB_BK18']['viable_1sig']} ({ds_sens[str(n)]['P_ACT_LB_BK18']['min_sigma']:.2f}s) | P-ACT 1s={ds_sens[str(n)]['P_ACT_BK18']['viable_1sig']} ({ds_sens[str(n)]['P_ACT_BK18']['min_sigma']:.2f}s) | Planck 1s={ds_sens[str(n)]['Planck_BK18']['viable_1sig']} ({ds_sens[str(n)]['Planck_BK18']['min_sigma']:.2f}s)")
    out["unconditional_dataset_sensitivity"] = ds_sens

    # 7. Self-consistent ODE <-> likelihood fixed-point iteration (updating ODE Om0, h to best-fit!)
    print("\n[7] SELF-CONSISTENT ODE <-> LIKELIHOOD FIXED-POINT ITERATION")
    def _evolve_tracker_at_bg(n_s, N_s, Om_bg, h_bg, tune_floor=True):
        Or_bg = q.OMEGA_GAMMA_H2 * (1.0 + q.N_EFF_SM * (7.0/8.0) * (4.0/11.0)**(4.0/3.0)) / (h_bg**2)
        Ode_bg = 1.0 - Om_bg - Or_bg
        x_tr = (40.0 / (254.5 - 40.0)) ** (1.0 / (2 * n_s))
        def _run_lv(ln_vf):
            def _VdV(phi):
                ax = abs(phi) / N_s
                if ax == 0.0: return np.exp(ln_vf), 0.0
                if ax <= 1.0:
                    x2n = ax**(2 * n_s); den = 1.0 + x2n; Vh = np.exp(min(ln_vf + 254.5 * x2n / den, 650.0))
                    return Vh, np.sign(phi) * Vh * (2.0 * n_s * 254.5 / N_s) * (ax**(2 * n_s - 1)) / (den * den)
                ix = 1.0 / ax; ix2n = ix**(2 * n_s); den = 1.0 + ix2n; Vh = np.exp(min(ln_vf + 254.5 / den, 650.0))
                return Vh, np.sign(phi) * Vh * (2.0 * n_s * 254.5 / N_s) * (ix**(2 * n_s + 1)) / (den * den)
            Vh_i, _ = _VdV(x_tr * N_s); z_st = max(1e5, (1e8 * Vh_i / Or_bg)**0.25); N_st = -np.log1p(z_st)
            E2_i = Om_bg * np.exp(-3.0 * N_st) + Or_bg * np.exp(-4.0 * N_st) + Vh_i
            def _ode(N_ef, Y):
                phi, pi, lnE = Y; rr = Or_bg * np.exp(-4.0 * N_ef); rm = Om_bg * np.exp(-3.0 * N_ef); Vh, dVh = _VdV(phi); E2 = np.exp(2.0 * lnE)
                tp = (rr + 1.5 * rm + 3.0 * Vh) / E2
                return [pi, -tp * pi - 3.0 * dVh / E2, -3.0 + tp]
            sol = solve_ivp(_ode, [N_st, 0.0], [x_tr * N_s, 0.0, 0.5 * np.log(E2_i)], rtol=1e-10, atol=1e-12, method="DOP853", dense_output=True)
            return float(np.exp(2.0 * sol.y[2, -1])), sol, _VdV
        lv0 = np.log(Ode_bg)
        lv_sol = brentq(lambda lv: _run_lv(lv)[0] - 1.0, lv0 - 2.0, lv0 + 0.5, xtol=1e-6) if tune_floor else lv0
        E2_0, sol, _VdV = _run_lv(lv_sol)
        p0, pi0, lnE0 = sol.y[0, -1], sol.y[1, -1], sol.y[2, -1]; Vh0, _ = _VdV(p0); Kh0 = (pi0**2 / 6.0) * E2_0
        w0 = float((Kh0 - Vh0) / (Kh0 + Vh0))
        z_t = np.concatenate([[0.0], np.geomspace(1e-3, 1500.0, 120)])
        f_t = [((sol.sol(-np.log1p(z))[1]**2 / 6.0) * np.exp(2.0 * sol.sol(-np.log1p(z))[2]) + _VdV(sol.sol(-np.log1p(z))[0])[0]) / (Kh0 + Vh0) for z in z_t]
        cs_f = CubicSpline(np.log1p(z_t), np.log(np.maximum(f_t, 1e-300)))
        tot, _, _, x_bf = q.fit_chi2_detailed(lambda z: np.exp(cs_f(np.log1p(z))), include_ede_in_rs=False, tol=1e-6)
        h_new = float(x_bf[0]); Om_new = float((x_bf[2] + q.OMEGA_NU_H2) / (h_new**2))
        return float(tot - 15.3145625448), w0, h_new, Om_new

    sc_rows = []
    for n_s, N_s in [(2, n_safe_map[2]), (3, n_safe_map[3]), (4, n_safe_map[4]), (2, 3.0), (3, 3.0), (3, 4.0), (3, 5.41)]:
        Om_c, h_c = 0.3002, 0.68388
        dc_fid, w0_fid, h_c, Om_c = _evolve_tracker_at_bg(n_s, N_s, Om_c, h_c, tune_floor=True)
        for _ in range(4):
            dc_sc, w0_sc, h_n, Om_n = _evolve_tracker_at_bg(n_s, N_s, Om_c, h_c, tune_floor=True)
            if abs(Om_n - Om_c) < 1e-5 and abs(h_n - h_c) < 1e-5:
                Om_c, h_c = Om_n, h_n; break
            Om_c, h_c = Om_n, h_n
        rec_sc = {
            "n": n_s, "N_Mpl": float(N_s), "dchi2_fid_tuned": dc_fid, "dchi2_selfcons": dc_sc,
            "w0_fid_tuned": w0_fid, "w0_selfcons": w0_sc, "h_selfcons": h_c, "Om_selfcons": Om_c,
        }
        sc_rows.append(rec_sc)
        print(f"  ({n_s}, N={N_s:5.3f}): fid_tuned dchi2={dc_fid:+6.2f} (w0={w0_fid:.4f}) -> self-consistent dchi2={dc_sc:+6.2f} (w0={w0_sc:.4f}, h={h_c:.4f}, Om={Om_c:.4f})")
    out["self_consistent_ode_likelihood"] = sc_rows

    # 8. Exact continuous brentq phase-stripe width & spacing (incl. n=2 top edge N=3.66 M_Pl!)
    print("\n[8] EXACT CONTINUOUS brentq PHASE-STRIPE WIDTH & SPACING")
    stripe_rows = []
    for n_st, N_st, T_c in [(2, 3.661768, 2.0e7), (3, 4.0, 5.0e6), (4, 3.5, 1.5e6)]:
        tr_st = q.build_self_consistent_trajectory("exp_plateau", n_st, N_st, rtol=1e-10)
        dln_half = 1.45 * N_st
        lnT_scan = np.linspace(np.log(T_c) - dln_half, np.log(T_c) + dln_half, 33)
        vals = []
        for lT in lnT_scan:
            r_st = q.match_Treh_on_trajectory(tr_st, float(np.exp(lT)))
            if r_st is None: continue
            lt_st = q.evolve_exp_plateau_end_to_end(tr_st, r_st, chi2_lcdm=15.314563)
            vals.append((float(lT), lt_st["dchi2"], lt_st["phi_frz_N"], r_st["ns"], r_st["dneff_gw"]))
        def _dc_at(lT):
            r_x = q.match_Treh_on_trajectory(tr_st, float(np.exp(lT)))
            return q.evolve_exp_plateau_end_to_end(tr_st, r_x, chi2_lcdm=15.314563)["dchi2"] - 4.0
        l_edge = r_edge = None; mid_pt = None
        for i in range(len(vals) - 1):
            if vals[i][1] > 4.0 and vals[i+1][1] <= 4.0 and l_edge is None:
                l_edge = float(brentq(_dc_at, vals[i][0], vals[i+1][0], xtol=1e-3))
                mid_pt = vals[i+1]
            elif vals[i][1] <= 4.0 and vals[i+1][1] > 4.0 and l_edge is not None:
                r_edge = float(brentq(_dc_at, vals[i][0], vals[i+1][0], xtol=1e-3))
                break
        width_lnT = float(r_edge - l_edge) if (l_edge is not None and r_edge is not None) else None
        xc_map = {2: 0.1766, 3: 0.3249, 4: 0.428}
        width_ana = float(2.0 * xc_map[n_st] * N_st / np.sqrt(8.0 / 3.0))
        rec_st = {
            "n": n_st, "N_Mpl": float(N_st),
            "stripe_T_lo_GeV": float(np.exp(l_edge)) if l_edge is not None else None,
            "stripe_T_hi_GeV": float(np.exp(r_edge)) if r_edge is not None else None,
            "stripe_width_dlnT": width_lnT, "analytic_width_dlnT": width_ana,
            "sample_inside_ns": float(mid_pt[3]) if mid_pt is not None else None,
            "sample_inside_dneff": float(mid_pt[4]) if mid_pt is not None else None,
            "sample_inside_dchi2": float(mid_pt[1]) if mid_pt is not None else None,
        }
        stripe_rows.append(rec_st)
        if width_lnT is not None:
            print(f"  ({n_st}, N={N_st:.2f}): exact stripe T_reh in [{rec_st['stripe_T_lo_GeV']:.3e}, {rec_st['stripe_T_hi_GeV']:.3e}] GeV | width dlnT={width_lnT:.3f} (analytic {width_ana:.3f}) | inside: ns={rec_st['sample_inside_ns']:.5f}, dNeff={rec_st['sample_inside_dneff']:.3f}, dchi2={rec_st['sample_inside_dchi2']:+.3f}")
        else:
            print(f"  ({n_st}, N={N_st:.2f}): bracket incomplete (l_edge={l_edge}, r_edge={r_edge})")
    out["exact_brentq_phase_stripes"] = stripe_rows

    out_path = os.path.join(out_dir, "verify_independent_summary.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted in {time.time() - t0:.2f} s! Saved {out_path}")


if __name__ == "__main__":
    main()
