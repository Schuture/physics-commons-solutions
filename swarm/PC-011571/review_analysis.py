#!/usr/bin/env python3
"""Rebuild the review tables using the posted summaries and the saved rerun.

The original per-configuration mode files were not distributed. Original
marginal fits/SEs are inputs. Cumulative regressions, contrasts, the bond
frequency distributions, and the independent subset fits are calculated here.
"""
import os
for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[env] = "1"
import argparse
import json
import math
from pathlib import Path
import numpy as np
import fit_and_plot as fp
import run_dispersion as rd

HERE = Path(__file__).resolve().parent
TEMPS = ("0.50", "0.14", "0.08")
WEIGHTS = ("w_CR_exc", "w_nonPW_band", "w_Aproj_d")
BOOT = 5000
SEED = 11571


def key(tp):
    return "N4000_Tp"+tp


def acoustic_args(s):
    return s["cT"], s["disp_fit"]["0"]["alpha_con"], s["cL"], s["disp_fit"]["1"]["alpha_con"]


def refresh_summary(summary):
    """Migrate a posted summary, preserving the original weighted and linear fits.

    Recompute only the nonlinear continuum column from I_tot, w_grid and
    dispersion parameters. Keep lambda-density fits on their own scale.
    Missing rank diagnostics in the original cannot be filled from a percentile.
    """
    def alpha_fields(fit):
        if fit is None:
            return
        alpha = fit.get("alpha")
        if alpha is not None and np.isfinite(alpha):
            if fit.get("beta") is not None:
                np.testing.assert_allclose(2*alpha-3, fit["beta"])
            fit["se_alpha_iid"] = (alpha-1)/np.sqrt(fit["n"])
        else:
            fit["alpha"] = fit["se_alpha_iid"] = None
        for field in ("beta", "se_beta", "dlogL_4_vs_35"):
            fit.pop(field, None)
        fit.setdefault("max_kth", None)
        fit.setdefault("rank_at_cut", None)

    for en in summary["ensembles"].values():
        alpha_fields(en["blam_fit"])
    for sweep in summary.get("bond_tail_sweep", {}).values():
        for fit in sweep:
            alpha_fields(fit)
    for rec in summary.get("wsf_collapse", {}).values():
        for size, curve in list(rec["curves"].items()):
            start, end = curve["w"][0], curve["w"][-1]
            if start >= end:
                rec.setdefault("excluded", {})[size] = dict(
                    start=start, end=end, reason="grid start at or above sub-acoustic cutoff")
                del rec["curves"][size]
                for field in ("spread_unscaled", "spread_wsf_half", "best_logN_pow", "best_spread"):
                    rec[field] = None
    for s in summary.get("subtraction", {}).values():
        w, total = np.array(s["w_grid"]), np.array(s["I_tot"])
        residual = total - rd.continuum_cdf_2d(w, *acoustic_args(s))
        s["I_ex_nl_cont"] = residual.tolist()
        s["beta_ex_nl_cont"] = rd.fit_excess(w, residual, 1.1*s["wT1"], .85*s["max_om"])["beta"]
    if "N1000_Tp0.50" in summary.get("eh_comparison", {}):
        summary["eh_comparison"]["N1000_Tp0.50"]["note"] = "unpaired slices of 80 vs 79 after dropping s0062"
    summary["notes"] = {
        "null": "Missing, undefined or not fitted.",
        "weighted_fits": "mixed_band is the finite, truncated density fit. upper uses all retained frequencies up to the high cut.",
        "bond": "alpha is the eigenvalue density index. se_alpha_iid assumes independent Pareto draws at fixed cutoff. The original summaries lacked max_kth and rank_at_cut.",
        "wsf_collapse": "A descending grid at N=4000, Tp=0.08 invalidated the cross-size spreads there. The excluded endpoints are recorded.",
        "subtraction": "Linear columns retained. The revised nonlinear continuum uses both dispersion signs and analytic k-space counts."
    }
    return summary


def legacy_nl(w, args):
    """Reproduce the superseded calculation just to isolate the correction."""
    ct, at, cl, al = args
    grid = np.linspace(0, w[-1], 400)
    density = rd.n_ph_nonlinear_2d(grid, ct, max(0., at), cl, max(0., al))
    return np.interp(w, grid, density.cumsum()*(grid[1]-grid[0]))


def acoustic_checks(s):
    """Reconstruct residuals directly from the archived total CDF and elastic data."""
    w, total = np.array(s["w_grid"]), np.array(s["I_tot"])
    ct, at, cl, al = args = acoustic_args(s)
    lo, hi = 1.1*s["wT1"], .85*s["max_om"]
    lin = w**2 / (8*np.pi) * (1/ct**2 + 1/cl**2)
    np.testing.assert_allclose(lin, rd.continuum_cdf_2d(w, ct, 0, cl, 0), atol=2.e-16, rtol=1.e-13)
    for c, a in ((ct, at), (cl, al)):
        k = rd.inverse_dispersion_2d(w, c, a)
        np.testing.assert_allclose(c*k*(1-a*k*k), w, rtol=2.e-14)
    # Check dI/domega independently of the k-space area formula.
    eps = 1.e-6
    deriv = (rd.continuum_cdf_2d(w+eps, *args) - rd.continuum_cdf_2d(w-eps, *args))/(2*eps)
    np.testing.assert_allclose(deriv, rd.n_ph_nonlinear_2d(w, *args), rtol=2.e-8)
    n = s["N"]
    base = {
        "deb_cont": lin, "nl_cont": rd.continuum_cdf_2d(w, *args),
        "deb_disc": rd.discrete_phonon_cdf_2d(w, np.sqrt(n), n, ct, 0., cl, 0., nmax=45),
        "nl_disc": rd.discrete_phonon_cdf_2d(w, np.sqrt(n), n, *args, nmax=45)
    }
    result = dict(nominal_window=[lo, hi])
    for name, background in base.items():
        residual = total - background
        np.testing.assert_allclose(residual, s["I_ex_"+name], rtol=1.e-11, atol=1.e-15)
        result[name] = rd.fit_excess(w, residual, lo, hi)
        np.testing.assert_allclose(result[name]["beta"], s["beta_ex_"+name], atol=1.e-10)
    result["superseded_nl_cont"] = rd.fit_excess(w, total-legacy_nl(w, args), lo, hi)
    result["linear_floor_sweep"] = {
        f"{floor:g}": rd.fit_excess(w, total-lin, lo, hi, floor)
        for floor in (0., 1.e-6, 1.e-5)
    }
    # Same grid, but restrict to the nominal range used in the mixed-mode MLE.
    result["linear_in_mixed_window"] = {
        f"{floor:g}": rd.fit_excess(w, total-lin, s["wT1"], .60, floor)
        for floor in (0., 1.e-6, 1.e-5)
    }
    # No positivity mask shared across methods. These are cumulative diagnostics.
    result["filtered_broad"] = {
        name: rd.fit_excess(w, s[name], lo, hi) for name in ("I_CR", "I_nPW", "I_Ad")
    }
    # Use exactly the abscissae retained in the linear subtraction at each Tp.
    # There is no extra response-dependent cut on the weighted cumulatives here.
    kept = result["deb_cont"]["kept_indices"]
    matched = {}
    for name in ("I_CR", "I_nPW", "I_Ad"):
        y = np.asarray(s[name])[kept]
        if not np.all(y > 0):
            raise ValueError("Weighted CDF vanishes on a requested common abscissa")
        matched[name] = float(np.polyfit(np.log(w[kept]), np.log(y), 1)[0] - 1.)
    result["filtered_on_linear_points"] = matched
    # Retain the actual residual nearest 0.32 so the cancellation is checkable.
    near = int(np.argmin(abs(w-.32)))
    result["near_032"] = dict(omega=w[near], total=total[near], debye=lin[near],
                              residual=total[near]-lin[near])
    return result


def original_analysis(summary):
    table, acoustic, differences = {}, {}, {}
    for tp in TEMPS:
        e = summary["ensembles"][key(tp)]
        s = summary["subtraction"][key(tp)]
        np.testing.assert_allclose([e["wT1"], e["cT"], e["cL"], e["max_om_complete"]],
                                   [s["wT1"], s["cT"], s["cL"], s["max_om"]])
        np.testing.assert_allclose(e["wT1"], 2*np.pi * e["cT"]/np.sqrt(e["N"]))
        np.testing.assert_allclose(e["w_hi_mix"], .6)
        fits = {k: e["weighted_fits"][k]["mixed_band"] for k in WEIGHTS}
        table[tp] = dict(n_cfg=e["n_cfg"], wT1=e["wT1"], e_IS=e["e_IS_mean"],
                         span=[min(x["beta"] for x in fits.values()), max(x["beta"] for x in fits.values())],
                         raw=e["weighted_fits"]["raw_all"]["mixed_band"]["beta"],
                         sub_count=e["raw_sub_wT1"]["0.85wT1"]["n"],
                         fit={k:{**{j: v[j] for j in ("beta", "ci95", "se_boot", "n", "wsum")},
                                 "includes_two":v["ci95"][0] <= 2 <= v["ci95"][1]}
                              for k,v in fits.items()},
                         tail=e["blam_fit"])
        acoustic[tp] = acoustic_checks(s)
    for hot, cold in zip(TEMPS, TEMPS[1:]):
        pair = {}
        for k in WEIGHTS:
            x = table[hot]["fit"][k]
            y = table[cold]["fit"][k]
            diff = y["beta"] - x["beta"]
            se = math.hypot(x["se_boot"], y["se_boot"])
            pair[k] = dict(delta=diff, independent_se=se,
                           approx95=[diff - 1.96*se, diff + 1.96*se],
                           marginal_overlap=max(x["ci95"][0], y["ci95"][0]) <= min(x["ci95"][1], y["ci95"][1]))
        differences[cold+" minus "+hot] = pair
    return dict(original=table, differences=differences, subtraction=acoustic)


def read_tables(folder):
    return {name: np.atleast_1d(np.genfromtxt(folder/(name+".csv"), delimiter=",", names=True))
            for name in ("bond_modes", "harmonic_modes", "minima", "solver_check")}


def by_tp(arr, tp):
    return arr[arr["Tp"] == float(tp)]


def quantiles(values):
    return {name:float(x) for name,x in zip(("p10", "p25", "median", "p75", "p90"),
                                          np.quantile(values, [.1,.25,.5,.75,.9]))}


def cluster_median(bonds, multiplicity):
    """Median pooled over directions after drawing *configurations* with replacement."""
    order = np.argsort(bonds["omega_R"])
    y = bonds["omega_R"][order]
    sample = bonds["sample"][order].astype(int)
    estimates = []
    for block in np.array_split(multiplicity, 10):
        cdf = block[:,sample].cumsum(axis=1)
        n = cdf[:,-1]
        lo = (cdf > ((n-1)//2)[:,None]).argmax(axis=1)
        hi = (cdf > (n//2)[:,None]).argmax(axis=1)
        estimates.extend(((y[lo]+y[hi])/2)[n > 0])
    return np.percentile(estimates, [2.5,97.5]).tolist()


def describe_bonds(b, wT1, draws=None):
    if not len(b):
        return dict(n=0)
    w = b["omega_R"]
    counts = [int((w < wT1).sum()), int(((w >= wT1) & (w <= .6)).sum()), int((w > .6).sum())]
    result = dict(n=len(b), n_cfg=len(np.unique(b["sample"])),
                  omega_R=quantiles(w), lam=quantiles(b["lam"]),
                  sqrt_lambda_times_omega_R=quantiles(w*np.sqrt(b["lam"])),
                  omega_R_counts=counts)
    if draws is not None:
        result["omega_R_median_ci95"] = cluster_median(b, draws)
    for quantity in ("u", "lambda"):
        lo = b[quantity+"_below"]
        mid = b[quantity+"_band"]
        fractions = np.column_stack([lo, mid, 1-lo-mid])
        if np.any(fractions < -1.e-7) or np.any(fractions > 1.0000001):
            raise ValueError("Harmonic projections outside the unit interval")
        result[quantity+"_mean_shares"] = fractions.mean(axis=0).tolist()
    return result


def frequency_checks(rows, orig, draws):
    b, h, m = rows["bond_modes"], rows["harmonic_modes"], rows["minima"]
    n = len(m)
    wT1, cut = orig["wT1"], orig["tail"]["lmin"]
    np.testing.assert_array_equal(m["sample"], np.arange(n))
    np.testing.assert_array_equal(np.unique(h["sample"]), m["sample"])
    np.testing.assert_array_equal(np.unique(b["sample"]), m["sample"])
    if not np.all((m["omega_last"] > .60) & (m["lambda_last"] < min(cut,round(cut,2)))):
        raise ValueError("Spectral truncation crosses an analysis window")
    for j in range(n):
        bj = b[b["sample"] == j]
        hj = h[h["sample"] == j]
        if (not np.all(np.diff(bj["lam"]) <= 0) or not np.all(np.diff(hj["omega"]) >= 0)
                or len(bj) != m["rank"][j] or len(hj) != m["n_modes"][j]):
            raise ValueError("Table rank mismatch")
        np.testing.assert_allclose([bj["lam"][29], bj["lam"][-1], hj["omega"][-1]],
                                   [m["lambda30"][j], m["lambda_last"][j], m["omega_last"][j]])
    selected = b[b["lam"] >= cut]
    shift = m["shift"][selected["sample"].astype(int)]
    ratio = selected["Su2"]/(selected["lam"]*(selected["omega_R"]**2 + shift))
    np.testing.assert_allclose(ratio, 1, atol=0, rtol=1.e-6)
    rel = selected["lam"]/cut
    bins = {}
    for label, low, high in (("1-1.25", 1.,1.25),("1.25-1.5",1.25,1.5),
                              ("1.5-2",1.5,2.),("2+",2.,np.inf)):
        bins[label] = describe_bonds(selected[(rel >= low) & (rel < high)], wT1)
    if sum(v["n"] for v in bins.values()) != len(selected):
        raise ValueError("Cutoff bins do not partition the observations")
    return dict(n_cfg=n, e_IS_mean=m["e_IS"].mean(), max_frms=m["frms"].max(),
                min_last_omega=m["omega_last"].min(), max_H_res=m["max_H_res"].max(),
                max_lambda30=m["lambda30"].max(), rank30_at_cut=int((m["lambda30"]>=cut).sum()),
                highest_rank=int(m["rank"].max()), zero_count=int(m["zero_count"].sum()),
                max_identity_error=float(abs(ratio - 1).max()), max_vector_res=selected["vector_res"].max(),
                cut=cut, base=describe_bonds(selected, wT1, draws),
                rounded=describe_bonds(b[b["lam"] >= round(cut,2)], wT1),
                bins_by_lam_over_cut=bins,
                cutoff_sweep={str(mult): describe_bonds(selected[rel >= mult], wT1)
                              for mult in (1.25,1.5,2.,2.5)})


def band_solve(mean_x, span):
    """Invert the truncated exponential-family moment in x=log(w/w_lo).

    Vectorized over bootstrap samples. Work with t=(beta+1)*span and
    use a series at t=0. Check the bracket, including near beta=-1.
    """
    def g(t):
        small = (np.abs(t) < 1.e-3)
        v = np.where(small, 1., t)
        return np.where(small, .5+t*(1/12 - t*t/720),
                        -1./np.expm1(-v) - 1./v)
    f = mean_x/span
    lo, hi = np.full_like(f, -100.), np.full_like(f, 100.)
    if np.any((f <= g(lo)) | (f >= g(hi))):
        raise ValueError("Insufficient frequency spread")
    for _ in range(50):
        mid = 0.5*(lo+hi)
        lower = g(mid) < f
        lo, hi = np.where(lower, mid, lo), np.where(lower, hi, mid)
    return .5*(lo+hi)/span - 1.


def subset_fit(harmonics, weight, lo, hi, draws):
    """Hold the posted cT, CR coefficients and chosen limits fixed in the bootstrap."""
    w, a, ids = harmonics["omega"], harmonics[weight], harmonics["sample"].astype(int)
    use = (w >= lo) & (w <= hi) & (a > 0)
    num = np.bincount(ids[use], a[use]*np.log(w[use]/lo), minlength=draws.shape[1])
    den = np.bincount(ids[use], a[use], minlength=draws.shape[1])
    total = den.sum()
    means = np.r_[num.sum()/total, (draws @ num)/(draws @ den)]
    beta = band_solve(means, np.log(hi/lo))
    fitted = fp.weighted_csn_mle_band(w, a, lo, hi, n_boot=0)
    np.testing.assert_allclose(beta[0], fitted["beta"], atol=1.e-8)
    return dict(beta=beta[0], ci95=np.percentile(beta[1:], [2.5,97.5]).tolist(),
                wsum=total, n=int(use.sum())), beta[1:]


def prefix_check(tables, original):
    """Track the median frequency and fitted slopes as the first seeds accrue.

    The nested samples share observations and are not independent replicates.
    Keep the original band edges and absolute eigenvalue cuts throughout.
    """
    n = min(len(by_tp(tables["minima"], tp)) for tp in TEMPS)
    checks = []
    for m in sorted(set(range(4, n, 4)) | {n}):
        row = dict(n_cfg=m, by_tp={})
        for tp in TEMPS:
            h = by_tp(tables["harmonic_modes"], tp)
            h = h[h["sample"] < m]
            b = by_tp(tables["bond_modes"], tp)
            b = b[(b["sample"] < m) & (b["lam"] >= original[tp]["tail"]["lmin"])]
            fitted = {wt:fp.weighted_csn_mle_band(h["omega"], h[wt], original[tp]["wT1"],
                                                  .60, n_boot=0) for wt in WEIGHTS}
            row["by_tp"][tp] = dict(n_bond=len(b), median=float(np.median(b["omega_R"])),
                                    beta={wt:fitted[wt]["beta"] for wt in WEIGHTS},
                                    weight_per_sample={wt:fitted[wt]["wsum"]/m for wt in WEIGHTS})
        row["delta_cold"] = {wt:row["by_tp"]["0.08"]["beta"][wt] -
                                row["by_tp"]["0.14"]["beta"][wt] for wt in WEIGHTS}
        checks.append(row)
    return checks


def rerun_analysis(tables, original):
    info = dict(n_boot=BOOT, seed=SEED, frequency={}, fits={}, solver={})
    common = max(r["wT1"] for r in original.values())
    common_cut = max(r["tail"]["lmin"] for r in original.values())
    rng = np.random.default_rng(SEED)
    boot = {}
    for tp in TEMPS:
        rows = {k:by_tp(v,tp) for k,v in tables.items()}
        m = rows["minima"]
        n = len(m)
        if n < 2:
            raise ValueError("Use at least two independent configurations per preparation")
        draws = rng.multinomial(n, np.full(n, 1/n), size=BOOT)
        s = frequency_checks(rows, original[tp], draws)
        b = rows["bond_modes"]
        s["at_common_cut"] = describe_bonds(b[b["lam"] >= common_cut], original[tp]["wT1"])
        info["frequency"][tp] = s
        solver = rows["solver_check"]
        if len(solver) != 1 or solver["n_base"][0] != solver["n_repeat"][0]:
            raise ValueError("Rank change altered directions selected in convergence repeat")
        info["solver"][tp] = {k:float(solver[k][0]) for k in solver.dtype.names if k != "Tp"}
        h = rows["harmonic_modes"]
        for name, lo, hi in (("posted", original[tp]["wT1"], .60), ("common", common, .60),
                              ("common_short", common, .50)):
            rr = info["fits"].setdefault(name, {})
            row = rr[tp] = {"window":[lo,hi]}
            for wt in WEIGHTS:
                row[wt], boot[tp, name, wt] = subset_fit(h, wt, lo, hi, draws)
    for name, rr in info["fits"].items():
        for hot, cold in zip(TEMPS, TEMPS[1:]):
            dif = rr[cold+" minus "+hot] = {}
            for wt in WEIGHTS:
                delta = rr[cold][wt]["beta"]-rr[hot][wt]["beta"]
                boot_delta = boot[cold, name, wt]-boot[hot, name, wt]
                dif[wt] = dict(delta=delta, ci95=np.percentile(boot_delta, [2.5,97.5]).tolist())
    info["nested_samples"] = prefix_check(tables, original)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary", type=Path, default=HERE/"summary_results.json")
    parser.add_argument("--data", type=Path, default=HERE/"data")
    parser.add_argument("--out", type=Path, default=HERE/"review_checks.json")
    parser.add_argument("--refresh-summary", action="store_true",
                        help="Migrate a copy of a pre-revision summary to the revised schema")
    args = parser.parse_args()
    s = json.loads(args.summary.read_text())
    if args.refresh_summary:
        fp.write_summary(refresh_summary(s), args.summary)
    checks = original_analysis(s)
    checks["rerun"] = rerun_analysis(read_tables(args.data), checks["original"])
    args.out.write_text(json.dumps(checks, indent=2, allow_nan=False)+"\n")
    for tp in TEMPS:
        f = checks["rerun"]["frequency"][tp]
        z, a = f["base"], checks["subtraction"][tp]
        print(f"Tp={tp}  original linear={a['deb_cont']['beta']:.4f}  corrected NL={a['nl_cont']['beta']:.4f}  "
              f"rerun n_cfg={f['n_cfg']} n={z['n']}  median={z['omega_R']['median']:.4f}  "
              f"below/in/above={z['omega_R_counts']}")
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
