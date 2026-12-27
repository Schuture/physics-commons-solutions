#!/usr/bin/env python3
"""Refit the shift, generator, Gaussian and interpolation checks for PC-011665.

The empirical shift model is a diagnostic of the same generator used to
migrate the data. It is fitted independently of alpha_s and Omega_1.
"""
import json
import math
import time
import numpy as np
from scipy.optimize import least_squares
from scipy.interpolate import PchipInterpolator, CubicSpline

import thrust_theory as tt
import run_fits as rf


DATA = rf.DATA
PRIMARY = "ME35_[(6/Q),0.15]"


def fit_full_gauss(ds_list, ns_model, order=3):
    """3-parameter (as_mz, Omega1, sigma0) fit with full two-sided Gaussian G(tau - tau' - 2*Omega1/Q; sigma0)."""
    chol_list = [np.linalg.cholesky(ds["C_inv"]).T for ds in ds_list]
    n_pts = sum(len(ds["sel"]) for ds in ds_list)
    uniq_Qs, knots = rf.energy_grid(ds_list)
    tgrid = np.concatenate([np.linspace(0.004, 0.048, 12), np.linspace(0.056, 0.16, 12), np.linspace(0.18, 0.415, 8)])
    gx, gw = np.polynomial.legendre.leggauss(24)
    gx4, gw4 = np.polynomial.legendre.leggauss(4)

    def residuals(params):
        as_mz, Om1, sig0 = float(params[0]), float(params[1]), float(params[2])
        # Use the primary fit energy grid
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
            # Cover the low-tau bins at high Q without extrapolation.
            t_out = np.array([0.02, 0.025, 0.030, 0.035, 0.04, 0.055, 0.07, 0.085, 0.10, 0.115, 0.13, 0.145, 0.165, 0.19])
            y_out = np.empty_like(t_out)
            for i, to in enumerate(t_out):
                tp = np.clip(to - d_sh - zg, 0.004, 0.415)
                y_out[i] = float(np.sum(wz * g_wt * spp(tp)))
            sp_conv[Q_val] = PchipInterpolator(t_out, y_out, extrapolate=False)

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
    return {**rf.sample_info(ds_list), "Q_eval_GeV": knots,
            "as_mz": float(sol.x[0]), "Om1": float(sol.x[1]), "sigma": float(sol.x[2]),
            "chi2": chi2, "dof": dof, "chi2_dof": chi2 / dof, "success": bool(sol.success)}


def fit_mean_shift(mig, sch):
    """Unweighted regression on mean MC shifts, as in test 6."""
    X, y = [], []
    energies = (22.0, 35.0, 44.0, 66.0, 91.2, 133.0, 189.0, 206.0)
    for Q in energies:
        arr = mig["baseline"][str(Q)][f"mean_d{sch}_bin"]
        for ib in range(5, 31):
            tc = ib * 0.01 + 0.005
            if 6.0 / Q <= tc <= 0.305:
                X.append([1.0, tc, 1.0 / (Q * tc), math.log(Q / 91.2)])
                y.append(Q * arr[ib])
    X, y = np.array(X), np.array(y)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    rms = float(np.sqrt(np.mean((y - X @ beta)**2)))
    return {"coeffs_c0_c1_c2_cL": beta.tolist(), "rms_GeV": rms,
            "n_points": len(y), "energies_GeV": energies}


def shift_test(hd, mig, ns, baseline, interpolate_Q=True, controls=True, schemes=("E", "D")):
    """Use precisely the same fit, cuts, starting values and grid as the baseline."""
    ref = baseline["p"]
    init = [ref["as_mz"], ref["p2"]]
    shifts = {}
    for sch in schemes:
        reg = fit_mean_shift(mig, sch)
        ds = rf.prepare_datasets(hd, mig, scheme=sch)
        if any(ref[k] != v for k, v in rf.sample_info(ds).items()):
            raise ValueError("Baseline sample changed. Rerun run_fits.py.")
        orig = baseline[f"d_as_{sch}"]
        c0 = 91.2 * mig["baseline"]["91.2"][f"mean_d{sch}_win"]
        cases = {"fit_after_sub": reg["coeffs_c0_c1_c2_cL"]}
        if controls:
            cases["fit_after_const_c0_sub"] = [c0, 0.0, 0.0, 0.0]
            cases["fit_after_zero"] = [0.0] * 4
        for tag, coeffs in cases.items():
            r = rf.fit_datasets(ds, ns, init=init, interpolate_Q=interpolate_Q,
                                shift_coeffs=coeffs)
            if r["Q_eval_GeV"] != ref["Q_eval_GeV"]:
                raise ValueError("Mismatch between baseline and subtraction grids")
            delta = r["as_mz"] - ref["as_mz"]
            if tag == "fit_after_zero" and abs(delta - orig) > 1e-8:
                raise ArithmeticError("Zero-shift control disagrees with original fit")
            # Keep the sign, even if the residual changes sign or grows.
            r["Om1"] = r["p2"]
            r["d_as_orig"] = orig
            r["d_as_vs_p"] = delta
            r["fraction_removed"] = 1.0 - delta / orig
            r["fraction_abs_reduced"] = 1.0 - abs(delta / orig)
            if tag == "fit_after_const_c0_sub":
                r["c0_GeV"] = c0
            reg[tag] = r
            print(f"  {sch} {tag}  n={r['n_pts']}  alpha={r['as_mz']:.7f}  "
                  f"Omega={r['p2']:.5f}  delta={delta:+.7f}  "
                  f"reduction in magnitude={100*r['fraction_abs_reduced']:.2f}%")
        shifts[sch] = reg
    return shifts


def main():
    t0 = time.time()
    hd = json.loads((DATA / "thrust_hepdata.json").read_text())["datasets"]
    mig = json.loads((DATA / "pythia_migrations.json").read_text())
    fr = json.loads((DATA / "fit_results.json").read_text())
    ns = tt.NonSingularModel(DATA / "weinzierl_thrust.json")
    out = {}
    primary = fr["test2_primary_dijet"][PRIMARY]

    print("=== 1. Mass-shift subtraction diagnostic (ME35 [6/Q, 0.15]) ===")
    out["shift_subtraction"] = shift_test(hd, mig, ns, primary)

    # 2. Pythia8 tune/shower/decay systematics on AL91 [0.06, 0.15] & shift delta_tau_S
    print("\n=== 2. Pythia8 systematics on AL91 [0.06, 0.15] ===")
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

    # 3. Full-Gaussian 3-param fit (2502.01570) on ME35 [(6/Q), 0.15]
    print("\n=== 3. Full two-sided Gaussian shape-function fit (ME35 [(6/Q), 0.15]) ===")
    gf = {}
    for sch in ("p", "E", "D"):
        ds = rf.prepare_datasets(hd, mig, Q_lo=35.0, Q_hi=210.0, scheme=sch, mig_method="ratio", cov_mode="diag", tau_min_fn=rf.lower_6Q, tau_max=0.15)
        r = fit_full_gauss(ds, ns, order=3)
        gf[sch] = r
        print(f"  gauss_full {sch}: as={r['as_mz']:.5f}, Om1={r['Om1']:.3f}, sig={r['sigma']:.5f}, chi2/dof={r['chi2_dof']:.3f}")
    gf["d_as_E"] = gf["E"]["as_mz"] - gf["p"]["as_mz"]
    gf["d_as_D"] = gf["D"]["as_mz"] - gf["p"]["as_mz"]
    print(f"  => dE={gf['d_as_E']:+.5f}, dD={gf['d_as_D']:+.5f}")
    out["full_gaussian_sf"] = gf

    # 4. Pchip vs direct density at bin centres on AL91 [0.06, 0.15] (p scheme)
    print("\n=== 4. Pointwise vs Pchip check on AL91 [0.06, 0.15] ===")
    ds_al = rf.prepare_datasets(al91_only, mig, Q_lo=90.0, Q_hi=92.0, scheme="p", mig_method="ratio", cov_mode="diag", tau_min_fn=lambda q: 0.06, tau_max=0.15)
    t_vals = [b["tau_c"] for i, b in enumerate(ds_al[0]["bins"]) if i in ds_al[0]["sel"]]
    tg = rf.SCET_TGRID
    alpha, omega = primary["p"]["as_mz"], primary["p"]["p2"]
    yg = np.array([tt.eval_scet_thrust(t, 91.2, alpha, omega, ns) for t in tg])
    sp_p = PchipInterpolator(tg, yg, extrapolate=False)
    rel_errs = []
    for t in t_vals:
        ex = tt.eval_scet_thrust(t, 91.2, alpha, omega, ns)
        rel_errs.append(abs(float(sp_p(t)) - ex) / ex)
    print(f"  Max Pchip vs direct rel err on AL91 [0.06, 0.15]: {max(rel_errs):.3e}")
    direct = rf.run_ped_triplet(hd, mig, ns, label="All contributing energies",
                                interpolate_Q=False)
    out["interp_checks"] = {
        "max_pchip_rel_err_AL91": float(max(rel_errs)),
        "AL91_centres": t_vals,
        "primary_knots_GeV": primary["p"]["Q_eval_GeV"],
        "direct_Q": direct,
        "direct_minus_interp": {s: direct[s]["as_mz"] - primary[s]["as_mz"] for s in "pED"},
    }
    # Test the E-p diagnostic on the direct grid with its own p and E baseline.
    out["interp_checks"]["direct_shift_E"] = shift_test(
        hd, mig, ns, direct, interpolate_Q=False, controls=False, schemes=("E",)
    )["E"]["fit_after_sub"]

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

    (DATA / "extra_checks.json").write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"\nWROTE data/extra_checks.json in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
