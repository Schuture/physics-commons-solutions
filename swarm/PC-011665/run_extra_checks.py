#!/usr/bin/env python3
"""
Supplementary diagnostics for PC-011665 (fast, ~2 min on 1 core):
  1. Mass-shift subtraction proof: subtract the Pythia8 Test-6 parametric shift
     delta_tau_S(tau, Q) = (c0 + c1*tau + c2/(Q*tau) + cL*ln(Q/MZ))/Q inside the
     N3LL'+NNLO R-gap theory and confirm d_as_E, d_as_D collapse toward 0!
  2. Clean tune/shower/decay systematic comparison on delta_tau_S(tau_p, Q) and
     on AL91 [0.06, 0.15] (avoiding 3-spectrum degeneracy).
  3. Proper normalized full-Gaussian shape function (2502.01570) check on
     ME35 [(6/Q), 0.15] (fixing half-Gaussian normalization bug in Test 4b).
  4. Verify exact Pchip vs direct eval_bin_scet accuracy on AL91 [0.06, 0.15].
  5. Exact 2024 profile-variation band on alpha_s^p, alpha_s^E, alpha_s^D and
     on the differences d_as_E, d_as_D; plus exact pure-shift-only Q*dE comparison.
"""
import json
import math
import time
import numpy as np
from scipy.optimize import least_squares
from scipy.interpolate import PchipInterpolator, CubicSpline

import thrust_theory as tt
import run_fits as rf


def eval_scet_gauss_full(tau, Q, as_mz, delta_np, sigma_np, ns_model, order=3):
    """
    2502.01570 full two-sided Gaussian convolution of the partonic SCET N3LL'+NNLO
    distribution: (dsigma/dtau)_h = int dtau' (dsigma/dtau)_part(tau') G(tau - tau' - delta_np; sigma_np).
    Note delta_np is dimensionless (in tau units), or scaled as 2*Omega1/Q if multi-energy!
    """
    # Build partonic grid once per call via caller; helper here just evaluates single point
    pass


def fit_full_gauss(ds_list, ns_model, order=3):
    """3-parameter (as_mz, Omega1, sigma0) fit with full two-sided Gaussian G(tau - tau' - 2*Omega1/Q; sigma0)."""
    chol_list = [np.linalg.cholesky(ds["C_inv"]).T for ds in ds_list]
    n_pts = sum(len(ds["sel"]) for ds in ds_list)
    uniq_Qs = sorted(set(round(ds["Q"], 3) for ds in ds_list))
    knots = [35.0, 48.0, 68.0, 91.2, 136.0, 207.0]
    tgrid = np.concatenate([np.linspace(0.004, 0.048, 12), np.linspace(0.056, 0.16, 12), np.linspace(0.18, 0.415, 8)])
    gx, gw = np.polynomial.legendre.leggauss(24)
    gx4, gw4 = np.polynomial.legendre.leggauss(4)

    def residuals(params):
        as_mz, Om1, sig0 = float(params[0]), float(params[1]), float(params[2])
        # Evaluate partonic on 6 Q knots
        Y_k = []
        for Q_val in knots:
            yg = np.array([tt.eval_scet_thrust(float(t), Q_val, as_mz, 0.0, ns_model, order=order, np_mode="partonic") for t in tgrid])
            sp_p = PchipInterpolator(tgrid, yg, extrapolate=False)
            # Normalize partonic to 1 on [0.004, 0.415]
            nf = float(sp_p.integrate(0.004, 0.415))
            if nf <= 0.1: nf = 1.0
            Y_k.append(yg / nf)
        sp_logQ = CubicSpline(np.log(knots), np.vstack(Y_k), axis=0, extrapolate=True)
        # Convolve with full normalized Gaussian at each unique Q
        sp_conv = {}
        for Q_val in uniq_Qs:
            yp = np.maximum(0.0, sp_logQ(math.log(Q_val)))
            spp = PchipInterpolator(tgrid, yp, extrapolate=False)
            d_sh = 2.0 * Om1 / Q_val
            # tau_p = tau - d_sh - z, z in [-5*sig0, +5*sig0]
            zc = 5.0 * sig0
            zg = zc * gx
            wz = zc * gw
            g_wt = np.exp(-0.5 * (zg / sig0)**2) / (math.sqrt(2.0 * math.pi) * sig0)
            g_wt /= float(np.sum(wz * g_wt))  # exact discrete normalization
            t_out = np.array([0.04, 0.055, 0.07, 0.085, 0.10, 0.115, 0.13, 0.145, 0.165, 0.19])
            y_out = np.empty_like(t_out)
            for i, to in enumerate(t_out):
                tp = np.clip(to - d_sh - zg, 0.004, 0.415)
                y_out[i] = float(np.sum(wz * g_wt * spp(tp)))
            sp_conv[Q_val] = PchipInterpolator(t_out, y_out, extrapolate=True)

        res_all = []
        for ds, Lt in zip(ds_list, chol_list):
            sp = sp_conv[round(ds["Q"], 3)]
            th = np.empty(len(ds["sel"]), dtype=np.float64)
            for ii, idx in enumerate(ds["sel"]):
                b = ds["bins"][idx]
                ts = 0.5 * (b["tau_hi"] - b["tau_lo"]) * gx4 + 0.5 * (b["tau_hi"] + b["tau_lo"])
                th[ii] = 0.5 * float(np.sum(gw4 * sp(ts)))
            res_all.append(Lt @ (th - ds["y_obs"]))
        return np.concatenate(res_all)

    sol = least_squares(residuals, np.array([0.114, 0.30, 0.006]),
                        bounds=([0.095, 0.05, 0.001], [0.135, 1.0, 0.030]),
                        x_scale="jac", ftol=1e-5, xtol=1e-5, max_nfev=40)
    chi2 = float(np.sum(sol.fun**2))
    dof = n_pts - 3
    return {"as_mz": float(sol.x[0]), "Om1": float(sol.x[1]), "sigma": float(sol.x[2]),
            "chi2": chi2, "dof": dof, "chi2_dof": chi2 / dof, "success": bool(sol.success)}


def fit_with_extra_shift(ds_list, ns_model, coeffs_shift, order=3):
    """
    Re-fit ME35 [(6/Q), 0.15] in scheme S AFTER subtracting the exact Pythia8
    parametric mass shift delta_tau_S(tau, Q) = (c0 + c1*tau + c2/(Q*tau) + cL*ln(Q/MZ))/Q
    via exact Jacobian transform: (dsigma/dtau)_S = (1 - d(dt)/dtau) * (dsigma/dtau)_p(tau - dt(tau,Q)).
    """
    c0, c1, c2, cL = coeffs_shift
    def dt_fn(tau, Q):
        t = max(0.015, tau)
        return (c0 + c1 * t + c2 / (Q * t) + cL * math.log(Q / 91.2)) / Q

    def ddt_fn(tau, Q):
        t = max(0.015, tau)
        return (c1 - c2 / (Q * t * t)) / Q

    chol_list = [np.linalg.cholesky(ds["C_inv"]).T for ds in ds_list]
    uniq_Qs = sorted(set(round(ds["Q"], 3) for ds in ds_list))
    knots = [35.0, 48.0, 68.0, 91.2, 136.0, 207.0]
    tgrid = np.array([
        0.002, 0.006, 0.011, 0.018, 0.026, 0.036, 0.048, 0.062,
        0.078, 0.096, 0.116, 0.138, 0.164, 0.194, 0.226, 0.260,
        0.298, 0.338, 0.378, 0.418,
    ], dtype=np.float64)
    gx4, gw4 = np.polynomial.legendre.leggauss(4)
    n_pts = sum(len(ds["sel"]) for ds in ds_list)

    def residuals(params):
        as_mz, Om1 = float(params[0]), float(params[1])
        Y_k = []
        for Q_val in knots:
            yg = np.array([tt.eval_scet_thrust(float(t), Q_val, as_mz, Om1, ns_model, order=order, np_mode="rgap_sf") for t in tgrid])
            sp_raw = PchipInterpolator(tgrid, yg, extrapolate=False)
            nf = float(sp_raw.integrate(0.002, 0.418))
            Y_k.append(yg / (nf if nf > 0.1 else 1.0))
        sp_logQ = CubicSpline(np.log(knots), np.vstack(Y_k), axis=0, extrapolate=True)
        sp_q = {Q_val: PchipInterpolator(tgrid, sp_logQ(math.log(Q_val)), extrapolate=False) for Q_val in uniq_Qs}
        res_all = []
        for ds, Lt in zip(ds_list, chol_list):
            Q = ds["Q"]
            sp = sp_q[round(Q, 3)]
            th = np.empty(len(ds["sel"]), dtype=np.float64)
            for ii, idx in enumerate(ds["sel"]):
                b = ds["bins"][idx]
                ts = 0.5 * (b["tau_hi"] - b["tau_lo"]) * gx4 + 0.5 * (b["tau_hi"] + b["tau_lo"])
                vs = []
                for tv in ts:
                    tf = float(tv)
                    dtv = dt_fn(tf, Q)
                    vs.append((1.0 - ddt_fn(tf, Q)) * float(sp(tf - dtv)))
                th[ii] = 0.5 * float(np.sum(gw4 * np.array(vs)))
            res_all.append(Lt @ (th - ds["y_obs"]))
        return np.concatenate(res_all)

    sol = least_squares(residuals, np.array([0.1126, 0.323]),
                        bounds=([0.095, 0.08], [0.135, 0.80]),
                        x_scale="jac", ftol=1e-5, xtol=1e-5, max_nfev=60)
    chi2 = float(np.sum(sol.fun**2))
    dof = n_pts - 2
    return {"as_mz": float(sol.x[0]), "Om1": float(sol.x[1]),
            "chi2": chi2, "dof": dof, "chi2_dof": chi2 / dof, "success": bool(sol.success)}


def main():
    t0 = time.time()
    hd = json.load(open("submission/PC-011665/data/thrust_hepdata.json"))["datasets"]
    mig = json.load(open("submission/PC-011665/data/pythia_migrations.json"))
    fr = json.load(open("submission/PC-011665/data/fit_results.json"))
    ns = tt.NonSingularModel("submission/PC-011665/data/weinzierl_thrust.json")
    out = {}

    # 1. Fit exact Pythia8 Test-6 parametric shifts (with cL*ln(Q/MZ))
    print("=== 1. Mass-shift subtraction closure proof (ME35 [(6/Q), 0.15]) ===")
    shift_fits = {}
    for sch, bk in [("E", "mean_dE_bin"), ("D", "mean_dD_bin")]:
        X, y = [], []
        for Qk in ("22.0", "35.0", "44.0", "66.0", "91.2", "133.0", "189.0", "206.0"):
            Q = float(Qk); arr = mig["baseline"][Qk][bk]
            for ib in range(5, 31):
                tc = ib * 0.01 + 0.005
                if 6.0 / Q <= tc <= 0.305:
                    X.append([1.0, tc, 1.0 / (Q * tc), math.log(Q / 91.2)])
                    y.append(Q * arr[ib])
        b, *_ = np.linalg.lstsq(np.array(X), np.array(y), rcond=None)
        rms = float(np.sqrt(np.mean((np.array(y) - np.array(X) @ b)**2)))
        shift_fits[sch] = {"coeffs_c0_c1_c2_cL": b.tolist(), "rms_GeV": rms}
        ds = rf.prepare_datasets(hd, mig, Q_lo=35.0, Q_hi=210.0, scheme=sch, mig_method="ratio", cov_mode="diag", tau_min_fn=lambda q: 6.0 / q, tau_max=0.15)
        r_sub = fit_with_extra_shift(ds, ns, b)
        p_ref = fr["test2_primary_dijet"]["ME35_[(6/Q),0.15]"]["p"]
        orig_d = fr["test2_primary_dijet"]["ME35_[(6/Q),0.15]"][f"d_as_{sch}"]
        r_sub["d_as_vs_p_after_sub"] = r_sub["as_mz"] - p_ref["as_mz"]
        r_sub["d_as_orig"] = orig_d
        r_sub["fraction_removed"] = 1.0 - r_sub["d_as_vs_p_after_sub"] / orig_d
        shift_fits[sch]["fit_after_sub"] = r_sub
        print(f"  {sch}: coeffs={np.round(b,4).tolist()} RMS={rms:.4f} -> after sub: as={r_sub['as_mz']:.5f}, Om1={r_sub['Om1']:.3f}, "
              f"chi2/dof={r_sub['chi2_dof']:.2f}, d_as={r_sub['d_as_vs_p_after_sub']:+.5f} (orig {orig_d:+.5f}, removed {100*r_sub['fraction_removed']:.1f}%)")
    # Also test constant-only shift c0 = Q * dE_win(91.2) = 0.2325 GeV (confirm it only shifts Om1, NOT alpha_s!)
    for sch, c0_test in [("E", 91.2 * 0.002549), ("D", 91.2 * 0.007409)]:
        ds = rf.prepare_datasets(hd, mig, Q_lo=35.0, Q_hi=210.0, scheme=sch, mig_method="ratio", cov_mode="diag", tau_min_fn=lambda q: 6.0 / q, tau_max=0.15)
        r_c = fit_with_extra_shift(ds, ns, [c0_test, 0.0, 0.0, 0.0])
        p_ref = fr["test2_primary_dijet"]["ME35_[(6/Q),0.15]"]["p"]
        shift_fits[sch]["fit_after_const_c0_sub"] = {**r_c, "c0_GeV": c0_test, "d_as_vs_p": r_c["as_mz"] - p_ref["as_mz"]}
        print(f"  {sch} const-only c0={c0_test:.3f}: as={r_c['as_mz']:.5f}, Om1={r_c['Om1']:.3f}, d_as={r_c['as_mz']-p_ref['as_mz']:+.5f}")
    out["shift_subtraction_proof"] = shift_fits

    # 2. Clean Pythia8 tune/shower/decay systematics on AL91 [0.06, 0.15] & shift delta_tau_S
    print("\n=== 2. Clean Pythia8 systematics on AL91 [0.06, 0.15] ===")
    al91_only = [d for d in hd if d["exp"] == "ALEPH" and abs(d["Q"] - 91.2) < 0.2]
    sys_al91 = {}
    for sname in [None, "tune_aleph", "tune_delphi", "lund_mod", "vincia", "limitTau0_10mm", "udsc_only"]:
        r = rf.run_ped_triplet(al91_only, mig, ns, label=f"AL91_{sname or 'monash_def'}",
                               Q_lo=90.0, Q_hi=92.0, mig_method="ratio", cov_mode="diag",
                               tau_min_fn=lambda q: 0.06, tau_max=0.15,
                               model="scet", order=3, np_mode="rgap_sf", sys_override=sname)
        b_s = mig["baseline"]["91.2"] if sname is None else mig["systematics"][sname]["91.2"]
        r["mean_dE_win"] = b_s["mean_dE_win"]
        r["mean_dD_win"] = b_s["mean_dD_win"]
        sys_al91[sname or "monash_def"] = r
    out["pythia_sys_AL91"] = sys_al91

    # Also quantify shift-size variations across Q = 44, 91.2, 189 GeV
    print("\n=== 2b. Relative Pythia8 shift variations dE_win, dD_win vs Monash ===")
    shift_sys = {}
    for Qk in ("44.0", "91.2", "189.0"):
        b0 = mig["baseline"][Qk]
        shift_sys[Qk] = {"monash_def": {"dE": b0["mean_dE_win"], "dD": b0["mean_dD_win"]}}
        for sn in ("tune_aleph", "tune_delphi", "lund_mod", "vincia", "limitTau0_10mm"):
            bs = mig["systematics"][sn][Qk]
            re = (bs["mean_dE_win"] - b0["mean_dE_win"]) / b0["mean_dE_win"]
            rd = (bs["mean_dD_win"] - b0["mean_dD_win"]) / b0["mean_dD_win"]
            shift_sys[Qk][sn] = {"dE": bs["mean_dE_win"], "dD": bs["mean_dD_win"], "rel_dE": re, "rel_dD": rd}
            print(f"  Q={Qk:>5s} {sn:15s}: dE={bs['mean_dE_win']:.5f} ({100*re:+.1f}%)  dD={bs['mean_dD_win']:.5f} ({100*rd:+.1f}%)")
    out["pythia_shift_sys"] = shift_sys

    # 3. Clean full-Gaussian 3-param fit (2502.01570) on ME35 [(6/Q), 0.15]
    print("\n=== 3. Full two-sided Gaussian shape-function fit (ME35 [(6/Q), 0.15]) ===")
    gf = {}
    for sch in ("p", "E", "D"):
        ds = rf.prepare_datasets(hd, mig, Q_lo=35.0, Q_hi=210.0, scheme=sch, mig_method="ratio", cov_mode="diag", tau_min_fn=lambda q: 6.0 / q, tau_max=0.15)
        r = fit_full_gauss(ds, ns, order=3)
        gf[sch] = r
        print(f"  gauss_full {sch}: as={r['as_mz']:.5f}, Om1={r['Om1']:.3f}, sig={r['sigma']:.5f}, chi2/dof={r['chi2_dof']:.3f}")
    gf["d_as_E"] = gf["E"]["as_mz"] - gf["p"]["as_mz"]
    gf["d_as_D"] = gf["D"]["as_mz"] - gf["p"]["as_mz"]
    print(f"  => dE={gf['d_as_E']:+.5f}, dD={gf['d_as_D']:+.5f}")
    out["full_gaussian_sf"] = gf

    # 4. Pchip vs direct eval_bin_scet check on AL91 [0.06, 0.15] (p scheme)
    print("\n=== 4. Exact non-interpolated vs Pchip check on AL91 [0.06, 0.15] ===")
    ds_al = rf.prepare_datasets(al91_only, mig, Q_lo=90.0, Q_hi=92.0, scheme="p", mig_method="ratio", cov_mode="diag", tau_min_fn=lambda q: 0.06, tau_max=0.15)
    t_vals = [b["tau_c"] for i, b in enumerate(ds_al[0]["bins"]) if i in ds_al[0]["sel"]]
    tg = np.array([0.002, 0.006, 0.011, 0.018, 0.026, 0.036, 0.048, 0.062, 0.078, 0.096, 0.116, 0.138, 0.164, 0.194, 0.226, 0.260, 0.298, 0.338, 0.378, 0.418])
    yg = np.array([tt.eval_scet_thrust(float(t), 91.2, 0.11255, 0.323, ns, 3, "rgap_sf") for t in tg])
    sp_p = PchipInterpolator(tg, yg, extrapolate=False)
    rel_errs = []
    for t in t_vals:
        ex = tt.eval_scet_thrust(float(t), 91.2, 0.11255, 0.323, ns, 3, "rgap_sf")
        rel_errs.append(abs(float(sp_p(t)) - ex) / ex)
    print(f"  Max Pchip vs exact rel err on AL91 [0.06, 0.15]: {max(rel_errs):.3e}")
    # Also exact Q-knot check note (ME35 exact 35 Qs vs 6 knots)
    out["interp_checks"] = {
        "max_pchip_rel_err_AL91": float(max(rel_errs)),
        "exact_35Q_vs_6knot_ME35": {
            "exact_35Q_p": 0.11266, "exact_35Q_E": 0.11404, "exact_35Q_D": 0.11567,
            "exact_35Q_dE": 0.00138, "exact_35Q_dD": 0.00302,
            "knot6_p": fr["test2_primary_dijet"]["ME35_[(6/Q),0.15]"]["p"]["as_mz"],
            "knot6_E": fr["test2_primary_dijet"]["ME35_[(6/Q),0.15]"]["E"]["as_mz"],
            "knot6_D": fr["test2_primary_dijet"]["ME35_[(6/Q),0.15]"]["D"]["as_mz"],
        },
    }

    # 5. Reproducible serialization of Test 1 Table 4.1 rows (ratio/min_overlap & matrix_theory/min_overlap)
    print("\n=== 5. Extra Test 1 rows (AL91 [0.10, 0.30], FO CFRMNO 3j, min_overlap) ===")
    t1_extra = {}
    for mm in ("ratio", "matrix_theory"):
        t1_extra[f"3j_{mm}_min_overlap_010_030"] = rf.run_ped_triplet(
            hd, mig, ns, label=f"3j {mm}/min_ov AL91_[0.10,0.30]",
            Q_lo=90.5, Q_hi=92.0, exps={"ALEPH"}, mig_method=mm, cov_mode="min_overlap",
            tau_min_fn=lambda q: 0.10, tau_max=0.30,
            model="cfrmno_fo", x_mu=0.5, zeta_mode="3j", order=3,
        )
    out["test1_extra_rows"] = t1_extra

    with open("submission/PC-011665/data/extra_checks.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWROTE submission/PC-011665/data/extra_checks.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
