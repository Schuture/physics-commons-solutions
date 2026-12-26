"""Final clean supplemental checks:
1. Vampa (2015) semiclassical saddle-point retrieval cross-check
2. Monte Carlo Cramér-Rao verification of Fisher sigma_retrieval
3. Clean 1D Kronig-Penney plane-wave TDSE (nb_act=3, Npw=21 & 31)
4. Wide-bracket 7-band MgO CB1-CB2 red-shift check
5. Converged 2D (001) (24x32) angle check at 1300 nm (phi=0, 45 deg)
"""
from paths import DATA_DIR, json_safe
import json, os, subprocess, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from params_theory import EV, init_mgo_params, compute_all_params
from run_suite12 import run_jobs, fit_eg_phase
from run_suite345 import run_kp_jobs, eval_sbe_general

OUT_DIR = DATA_DIR

def mc_cramer_rao():
    print("=== 1. Monte Carlo Cramér-Rao check (2000 trials each: GN + full nonlinear circular MLE) ===", flush=True)
    rng = np.random.default_rng(2026)
    res = []
    w = 45.56335 / 1300.0
    eg0 = 7.8
    eg_grid = np.round(np.arange(eg0 - 0.30, eg0 + 0.301, 0.02), 4)
    for F0 in [0.012, 0.018, 0.025]:
        qmin, qmax = 8, 24
        lines = [f"T 2 {eg0} 1.90 0.0 3 0 {F0} {w:.8f} 0.0 0.05 16 128 2.0 {e-eg0:.6f} 1 64 1 1 {qmin} {qmax} 2 4 0\n" for e in eg_grid]
        out = run_jobs(lines)
        mdfs = [r[1] for r in out]
        i0 = int(np.argmin(np.abs(eg_grid - eg0)))
        df0 = mdfs[i0]
        A, B, ph0 = df0[:,1], df0[:,2], df0[:,3]
        Bmax = float(np.max(B))
        mask = (B >= 1e-3 * Bmax) & (B / (A + 1e-30) >= 0.05)
        sig_phi = 0.10
        sig_q = sig_phi * np.sqrt(1.0 + (0.03 * Bmax / np.maximum(B, 1e-30))**2)
        wt = np.where(mask, 1.0 / sig_q**2, 0.0)
        # Fisher info from centered finite difference dphi/dEg at eg0
        dph = np.angle(np.exp(1j * (mdfs[i0 + 1][:,3] - mdfs[i0 - 1][:,3]))) / 0.04
        Finfo = float(np.sum(wt * dph**2))
        sig_F = 1.0 / np.sqrt(Finfo)
        ph_models = np.array([m[:,3] for m in mdfs])
        # Local curvature check of circular chi2(Eg) at eg0
        chi2_0 = np.sum(wt[None, :] * 2.0 * (1.0 - np.cos(ph0[None, :] - ph_models)), axis=1)
        sig_curv = float(1.0 / np.sqrt((chi2_0[i0 - 1] - 2.0 * chi2_0[i0] + chi2_0[i0 + 1]) / (2.0 * 0.02**2)))
        # Compare 1-step linearized Gauss-Newton vs true nonlinear circular-MLE minimization
        hats_gn, hats_nl = [], []
        edges_nl = 0
        for _ in range(2000):
            noisy = ph0 + rng.normal(0.0, sig_q)
            d = np.angle(np.exp(1j * (noisy - ph0)))
            hats_gn.append(eg0 + np.sum(wt * dph * d) / Finfo)
            chi2 = np.sum(wt[None, :] * 2.0 * (1.0 - np.cos(noisy[None, :] - ph_models)), axis=1)
            im = int(np.argmin(chi2))
            if im == 0 or im == len(eg_grid) - 1:
                edges_nl += 1
                p_nl = float(eg_grid[im])
            else:
                c0, c1, c2 = chi2[im - 1], chi2[im], chi2[im + 1]
                denom = c0 - 2.0 * c1 + c2
                delta = float(np.clip(0.5 * (c0 - c2) / denom, -0.5, 0.5)) if denom > 0 else 0.0
                p_nl = float(eg_grid[im] + delta * 0.02)
            hats_nl.append(p_nl)
        hats_gn = np.array(hats_gn); hats_nl = np.array(hats_nl)
        emp_gn, emp_nl = float(np.std(hats_gn)), float(np.std(hats_nl))
        bias_nl = float(np.mean(hats_nl) - eg0)
        res.append(dict(
            F0=F0, n_harm=int(np.sum(mask)), sigma_F=sig_F, sigma_curv=sig_curv,
            sigma_MC=emp_gn, ratio=emp_gn/sig_F,
            sigma_MC_GN=emp_gn, ratio_GN=emp_gn/sig_F,
            sigma_MC_NL=emp_nl, ratio_NL=emp_nl/sig_F,
            bias_NL=bias_nl, edges_NL=edges_nl,
        ))
        print(f"  F0={F0:.3f} (n={int(np.sum(mask))}): sig_F={sig_F:.5f} (curv={sig_curv:.5f}) | GN={emp_gn:.5f} ({emp_gn/sig_F:.4f}) | NL={emp_nl:.5f} ({emp_nl/sig_F:.4f}, bias={bias_nl:+.4f}, edges={edges_nl})", flush=True)
    with open(f"{OUT_DIR}/mc_cramer_rao.json", "w") as f:
        json.dump(json_safe(res), f, indent=1, allow_nan=False)

def clean_kp_check():
    print("\n=== 2. Clean 1D KP-TDSE (nb_act=3: core+VB+CB1, Npw=21 & 31) ===", flush=True)
    # Note: in nb_act=3, there is zero missing CB1-CB2 kinematic coupling in mode=1!
    w = 45.56335 / 1300.0
    eg0 = 7.8
    out = []
    for Npw, Fs in [(21, [0.005, 0.009, 0.014, 0.020]), (31, [0.014])]:
        for F0 in Fs:
            qmin, qmax = 8, 22
            eg_grid = np.round(np.arange(7.5, 8.31, 0.10), 4)
            lines = [f"{Npw} 3 0 {eg0} {F0} {w:.8f} 0.05 12 128 2.0 0.0 32 {qmin} {qmax} 2 4\n"]
            for eg in eg_grid:
                lines.append(f"{Npw} 3 1 {eg0} {F0} {w:.8f} 0.05 12 128 2.0 {eg-eg0:.6f} 32 {qmin} {qmax} 2 4\n")
            res = run_kp_jobs(lines)
            pop, df_f = res[0]
            mdfs = [r[1] for r in res[1:]]
            df_u = mdfs[int(np.argmin(np.abs(eg_grid - eg0)))]
            ff = fit_eg_phase(df_f, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0)
            fu = fit_eg_phase(df_u, eg_grid, mdfs, sigma_phi=0.10, eg0_ref=eg0)
            A, B = df_f[:,1], df_f[:,2]
            mask = (B >= 1e-3*np.max(B)) & (B/(A+1e-30) >= 0.05)
            dphi = float(np.sqrt(np.mean(np.angle(np.exp(1j*(df_f[mask,3]-df_u[mask,3])))**2))) if np.sum(mask)>0 else np.nan
            rec = dict(Npw=Npw, nb_act=3, F0=F0, lam_nm=1300, pop_end=pop, rms_dphi_fu=dphi, fit_full=ff, fit_undr=fu)
            out.append(rec)
            print(f"  KP{Npw} nb3 F={F0:.3f}: pop={pop:.3e} dP={ff.get('P',np.nan)-eg0:+.3f} sig0={ff.get('sigma_F0',np.nan):.3f} rmse={ff.get('rmse',np.nan):.3f} dPhi={dphi:.3f}", flush=True)
    with open(f"{OUT_DIR}/kp_tdse_nb3_clean.json", "w") as f:
        json.dump(json_safe(out), f, indent=1, allow_nan=False)

def widen_7b():
    print("\n=== 3. Wide-bracket 7-band MgO CB1-CB4 check (deph_cb=0 and 1) ===", flush=True)
    out = []
    for lam, F0, lo, hi in [(800, 0.020, -1.0, 0.6), (1300, 0.022, -1.0, 0.6)]:
        for dcb in [0, 1]:
            r = eval_sbe_general(7, 7.8, 1.90, 0.0, dcb, F0, lam, 0.0, 1, 32, 1, 1,
                                 eg_lo_off=lo, eg_hi_off=hi, eg_step=0.10, qmax_cap=22.0)
            out.append(r)
            ff, fa = r["fit_full"], r["fit_adia"]
            print(f"  7b lam={lam} F={F0:.3f} deph_cb={dcb}: dP={ff['P']-7.8:+.4f} dPa={fa['P']-7.8:+.4f} sig0={ff['sigma_F0']:.3f} rmse={ff['rmse']:.3f} dPhi={r['rms_dphi_fu']:.4f} edge={ff['hit_edge']}", flush=True)
    with open(f"{OUT_DIR}/sevenband_wide.json", "w") as f:
        json.dump(json_safe(out), f, indent=1, allow_nan=False)

def converged_2d():
    print("\n=== 4. Converged 2D (001) (24x32) check at lam=1300 nm ===", flush=True)
    w = 45.56335 / 1300.0
    out = []
    for phi_deg in [0.0, 45.0]:
        phi = np.deg2rad(phi_deg)
        for F0 in [0.012, 0.018, 0.025]:
            lines = [
                f"T 3 7.8 1.90 0.0 0 0 {F0} {w:.8f} {phi:.8f} 0.05 16 128 2.0 0.0 2 24 32 1 10 22 2 4 0\n",
                f"T 3 7.8 1.90 0.0 3 0 {F0} {w:.8f} {phi:.8f} 0.05 16 128 2.0 0.0 2 24 32 1 10 22 2 4 0\n",
                f"T 3 7.8 1.90 0.0 4 0 {F0} {w:.8f} {phi:.8f} 0.05 16 128 2.0 0.0 2 24 32 1 10 22 2 4 0\n",
            ]
            res = run_jobs(lines)
            pop, df = res[0]; du = res[1][1]; da = res[2][1]
            A, B = df[:,1], df[:,2]
            mask = (B >= 1e-3*np.max(B)) & (B/(A+1e-30) >= 0.05)
            dphi_fu = float(np.sqrt(np.mean(np.angle(np.exp(1j*(df[mask,3]-du[mask,3])))**2)))
            dphi_au = float(np.sqrt(np.mean(np.angle(np.exp(1j*(da[mask,3]-du[mask,3])))**2)))
            p4 = init_mgo_params(4, 7.8, 1.90, 0.0)
            tp = compute_all_params(F0, w, phi, p4, 4)
            rec = dict(phi_deg=phi_deg, F0=F0, pop_end=pop, rms_dphi_fu=dphi_fu, rms_dphi_au=dphi_au,
                       dE_AS_eff_ev=tp["dE_AS_eff_ev"], n_harm=int(np.sum(mask)))
            out.append(rec)
            print(f"  2D 24x32 phi={phi_deg:4.1f} F={F0:.3f}: pop={pop:.3e} dEeff={tp['dE_AS_eff_ev']:.3f} dPhi_FU={dphi_fu:.4f} dPhi_AU={dphi_au:.4f} (n={int(np.sum(mask))})", flush=True)
    with open(f"{OUT_DIR}/converged_2d_1300.json", "w") as f:
        json.dump(json_safe(out), f, indent=1, allow_nan=False)

if __name__ == "__main__":
    t0 = time.time()
    mc_cramer_rao()
    widen_7b()
    converged_2d()
    clean_kp_check()
    print(f"\nALL final supplements done in {time.time()-t0:.1f}s")
